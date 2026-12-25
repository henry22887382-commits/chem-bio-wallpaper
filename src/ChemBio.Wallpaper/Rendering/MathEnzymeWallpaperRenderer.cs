using System.Diagnostics;
using System.Runtime.InteropServices;
using ChemBio.Core;
using ChemBio.Core.Chemistry;
using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Rendering;

/// <summary>
/// High-efficiency BGRA32 wallpaper renderer (v16) combining:
///  - 3-tier, 10-column v15 visual quality (calm dark-slate microscopy #141A21-#1C242E, vignette #0E1319,
///    translucent cytoplasm alpha 0.16-0.32, physical AB membranes, muted DM/SEC specks, TC+EC outward arcs,
///    CR catalytic core, TM paired template clusters).
///  - v13 lookahead pipeline: LookaheadSnapshotBuffer (~1.6s lead) -> RegionBlockLayout (continuous local
///    microscope viewport, zero representative sampling) -> DynamicCellMotion (separated living migration
///    vs lookahead-verified lysis, toroidal mitosis pairing, boundary hysteresis &amp; damped leash).
/// </summary>
[TreeModule(Priority = 10)]
public sealed class MathEnzymeWallpaperRenderer : IWallpaperRenderer, IBgraFrameProvider
{
    private const int MaxDimension = 16384;
    private const int MaxPolygonVertices = 48;
    private const int MaxMatricesPerOrganism = 12;
    private const int MaxHotspots = 10;
    private const int MaxProfileCacheEntries = 4096;
    private const float SpriteRebuildCooldownSec = 0.9f;

    // E11 background anchors
    private static readonly uint BaseSlateFallback = ColorPaletteMath.PackBgra(20, 26, 33); // #141A21

    // Muted waste particle colors (unobtrusive low-opacity microscopy specks)
    private const int DmR = 114;
    private const int DmG = 98;
    private const int DmB = 84;
    private const int SecR = 168;
    private const int SecG = 142;
    private const int SecB = 96;

    private readonly object _sync = new();
    private PseudoChemistryRules _chemistry = new();
    private readonly LookaheadSnapshotBuffer _lookahead = new();
    private readonly RegionBlockLayout _layout = new();
    private readonly DynamicCellMotion _motion = new();
    private readonly List<FloatingEntity> _renderList = new(RegionBlockLayout.MaxRenderedOrganisms + 24);
    private readonly Dictionary<MacromoleculeMatrix, CachedMacroInfo> _macroCache = new();
    private readonly Stack<uint[]> _spritePool = new(96);

    // Preallocated scratch buffers to avoid per-frame heap allocations.
    private readonly double[] _polyX = new double[MaxPolygonVertices];
    private readonly double[] _polyY = new double[MaxPolygonVertices];
    private readonly double[] _intersectScratch = new double[MaxPolygonVertices];
    private readonly double[] _hotspotX = new double[MaxHotspots];
    private readonly double[] _hotspotY = new double[MaxHotspots];
    private readonly MacroSlot[] _macroSlots = new MacroSlot[MaxMatricesPerOrganism];

    private int[] _fieldR = [];
    private int[] _fieldG = [];
    private int[] _fieldB = [];
    private int _fieldW;
    private int _fieldH;

    private int[] _colLeftIdx = [];
    private int[] _colRightIdx = [];
    private int[] _colFrac256 = [];
    private int[] _rowTopIdx = [];
    private int[] _rowBotIdx = [];
    private int[] _rowFrac256 = [];
    private int[] _vigPullX = [];
    private int[] _vigPullY = [];

    private float _mapViewX0 = float.NaN;
    private float _mapViewY0 = float.NaN;
    private float _mapViewX1 = float.NaN;
    private float _mapViewY1 = float.NaN;

    // Cached static/tick-scoped background chemical field buffer (BGRA32).
    private byte[] _bgFieldBytes = [];
    private bool _bgValid;
    private long _bgCachedTick = -1;
    private int _bgCachedGridW;
    private int _bgCachedGridH;
    private InflowPattern _bgCachedPattern;
    private int _bgCachedHueBucket;
    private int _bgCachedDistBucket;
    private int _bgCachedIntBucket;
    private int _bgCachedHotspots;
    private int _bgCachedViewX0;
    private int _bgCachedViewY0;
    private int _bgCachedViewX1;
    private int _bgCachedViewY1;

    private byte[] _frameBytes = [];
    private float[] _vigX = [];
    private float[] _vigY = [];
    private int _width;
    private int _height;
    private bool _hasFrame;
    private bool _disposed;

    private long _lastRenderTimestamp;
    private long _lastSnapshotTick = -1;
    private long _lastDisplayedTick = -1;
    private long _frameCounter;
    private double _simTimeSec;
    private double _ambientPhase;
    private int _rebakesThisFrame;

    internal readonly record struct RenderDiagnostics(
        long DisplayedTick,
        long LookaheadTick,
        int LookaheadCount,
        int RealInViewportCount,
        int ActiveRenderedCount,
        int Tier0Count,
        int LivingExitCount,
        int LysisExitCount,
        int MigrationInCount,
        int MitosisSpawnCount,
        int RetiringLivingCount,
        int RetiringLysisCount,
        float ViewX0,
        float ViewY0,
        float ViewX1,
        float ViewY1);

    internal RenderDiagnostics GetDiagnostics()
    {
        lock (_sync)
        {
            return new RenderDiagnostics(
                _lastDisplayedTick,
                _lookahead.LastEnqueuedTick,
                _lookahead.Count,
                _motion.RealInViewportCount,
                _motion.ActiveRenderedCount,
                _motion.Tier0Count,
                _motion.LivingExitCount,
                _motion.LysisExitCount,
                _motion.MigrationInCount,
                _motion.MitosisSpawnCount,
                _motion.RetiringLivingCount,
                _motion.RetiringLysisCount,
                _layout.ViewX0,
                _layout.ViewY0,
                _layout.ViewX1,
                _layout.ViewY1);
        }
    }

    internal readonly record struct EntityDiagnostic(
        string OrganismId,
        float X,
        float Y,
        float FadeAlpha,
        float FrameScale,
        float FrameEffOpacity,
        bool IsRetiring,
        bool IsLysisExit,
        bool IsMigratingIn,
        bool IsWrapExit,
        bool SpawnedFromParent,
        bool HasBakedOnce,
        float EntryProgress,
        float ExitProgress);

    internal List<EntityDiagnostic> GetEntityDiagnostics()
    {
        lock (_sync)
        {
            var ents = _motion.Entities;
            var list = new List<EntityDiagnostic>(ents.Count);
            for (int i = 0; i < ents.Count; i++)
            {
                var e = ents[i];
                list.Add(new EntityDiagnostic(
                    e.OrganismId,
                    e.X,
                    e.Y,
                    e.FadeAlpha,
                    e.FrameScale,
                    e.FrameEffOpacity,
                    e.IsRetiring,
                    e.IsLysisExit,
                    e.IsMigratingIn,
                    e.IsWrapExit,
                    e.SpawnedFromParent,
                    e.HasBakedOnce,
                    e.EntryProgress,
                    e.ExitProgress));
            }

            return list;
        }
    }

    public int FrameWidth
    {
        get
        {
            lock (_sync)
            {
                return _disposed ? 0 : _width;
            }
        }
    }

    public int FrameHeight
    {
        get
        {
            lock (_sync)
            {
                return _disposed ? 0 : _height;
            }
        }
    }

    public void Initialize(int width, int height)
    {
        lock (_sync)
        {
            if (_disposed)
            {
                return;
            }

            AllocateOrResetBuffers(width, height);
            _lookahead.Clear();
            _layout.ResetCamera();
            _layout.Resize(_width, _height);
            _motion.Clear(ReturnSpriteBuffer);
            _macroCache.Clear();
            _spritePool.Clear();
            _bgValid = false;
            _lastRenderTimestamp = Stopwatch.GetTimestamp();
            _lastSnapshotTick = -1;
            _lastDisplayedTick = -1;
            _frameCounter = 0;
            _simTimeSec = 0.0;
            _ambientPhase = 0.0;
        }
    }

    public void Resize(int width, int height)
    {
        lock (_sync)
        {
            if (_disposed)
            {
                return;
            }

            int oldW = _width;
            int oldH = _height;
            AllocateOrResetBuffers(width, height);

            if (_width < 40 || _height < 40)
            {
                _lookahead.Clear();
                _layout.ResetCamera();
                _motion.Clear(ReturnSpriteBuffer);
                _bgValid = false;
                return;
            }

            _layout.Resize(_width, _height);
            _motion.OnResize(oldW, oldH, _width, _height);
        }
    }

    public void Render(WorldRenderSnapshot snapshot, EnvironmentPulse pulse, AppSettings settings)
    {
        RenderInternal(snapshot, pulse, settings, deterministicTimeSec: null);
    }

    internal void RenderDeterministic(
        WorldRenderSnapshot snapshot,
        EnvironmentPulse pulse,
        AppSettings settings,
        double timeSec)
    {
        RenderInternal(snapshot, pulse, settings, deterministicTimeSec: timeSec);
    }

    private void RenderInternal(
        WorldRenderSnapshot snapshot,
        EnvironmentPulse pulse,
        AppSettings settings,
        double? deterministicTimeSec)
    {
        ArgumentNullException.ThrowIfNull(snapshot);
        ArgumentNullException.ThrowIfNull(pulse);
        ArgumentNullException.ThrowIfNull(settings);

        lock (_sync)
        {
            if (_disposed || _width <= 0 || _height <= 0 || _frameBytes.Length < ((long)_width * _height * 4L))
            {
                return;
            }

            _frameCounter++;
            _rebakesThisFrame = 0;

            // Draw with the same chemistry knobs the simulation runs with.
            var rules = _chemistry.WithScales(snapshot.BondScale, snapshot.ActivationScale);
            if (!ReferenceEquals(rules, _chemistry))
            {
                _chemistry = rules;
                _macroCache.Clear();
            }

            bool deterministic = deterministicTimeSec.HasValue;
            double dt;
            double timeSec;

            // Detect universe reset (Tick regression) and clear all buffered state to prevent ghosting.
            if (_lookahead.LastEnqueuedTick != long.MinValue && snapshot.Tick < _lookahead.LastEnqueuedTick)
            {
                _lookahead.Clear();
                _layout.ResetCamera();
                _motion.Clear(ReturnSpriteBuffer);
                _bgValid = false;
                _lastSnapshotTick = -1;
                _lastDisplayedTick = -1;
                _simTimeSec = deterministic ? deterministicTimeSec!.Value : 0.0;
            }

            if (deterministic)
            {
                timeSec = deterministicTimeSec!.Value;
                dt = _motion.ComputeDeltaTime((float)timeSec, deterministicOverride: true);
                _simTimeSec = timeSec;
            }
            else
            {
                dt = AdvanceClock(snapshot.Tick);
                _simTimeSec += dt;
                timeSec = _simTimeSec;
                _motion.ComputeDeltaTime((float)timeSec, deterministicOverride: false);
            }

            double intensity = ColorPaletteMath.SanitizeRange(settings.VisualIntensity, 0.20, 1.0, 0.85);
            double hueShift = ColorPaletteMath.SanitizeRange(pulse.DominantHueShift, -180.0, 180.0, 0.0) * 0.28;
            double disturbance = ColorPaletteMath.SanitizeRange(pulse.DisturbanceIntensity, 0.0, 1.5, 0.15);
            double reactionEase = ColorPaletteMath.SanitizeRange(pulse.ReactionEase, 0.2, 2.5, 1.0);
            double diffusionRate = ColorPaletteMath.SanitizeRange(pulse.DiffusionRate, 0.0, 1.0, 0.15);
            int hotspotCount = Math.Clamp(pulse.ActiveHotspotCount, 1, MaxHotspots);

            _ambientPhase = (_ambientPhase + (dt * (0.042 + (diffusionRate * 0.11) + (disturbance * 0.055)))) % 1000.0;
            UpdateHotspots(hotspotCount, pulse.Pattern);

            Span<uint> pixels = MemoryMarshal.Cast<byte, uint>(_frameBytes.AsSpan(0, _width * _height * 4));

            if (_width < 40 || _height < 40)
            {
                _lookahead.Clear();
                _layout.ResetCamera();
                _motion.Clear(ReturnSpriteBuffer);
                _bgValid = false;

                if (_width < 4 || _height < 4)
                {
                    uint tinyColor = ColorPaletteMath.ComputeBackgroundSlate(0.55, intensity);
                    pixels.Fill(tinyColor);
                    ColorPaletteMath.SwapEndianInPlace(pixels);
                    _hasFrame = true;
                    return;
                }
            }

            // Lookahead pipeline: advance ring buffer to obtain delayed display snapshot + future head.
            var (displaySnapNullable, futureSnap) = _lookahead.Advance(snapshot, timeSec, deterministicOverride: deterministic);
            WorldRenderSnapshot displaySnap = displaySnapNullable ?? snapshot;
            _lastDisplayedTick = displaySnap.Tick;

            int gridW = displaySnap.GridWidth > 0 ? displaySnap.GridWidth : 1;
            int gridH = displaySnap.GridHeight > 0 ? displaySnap.GridHeight : 1;

            // Update continuous local microscope viewport + dynamic organism lifecycle BEFORE rendering backdrop.
            _motion.UpdateEcosystem(
                displaySnap,
                futureSnap,
                _layout,
                _lookahead,
                _width,
                _height,
                (float)dt,
                (float)timeSec,
                reactionEase,
                ReturnSpriteBuffer);

            // Pass 1: Smooth organic chemical concentration field cropped to [ViewX0, ViewX1) × [ViewY0, ViewY1).
            RenderSmoothChemicalField(pixels, displaySnap, pulse.Pattern, gridW, gridH, hueShift, disturbance, intensity, hotspotCount);

            // Pass 2: Soft low-opacity environmental drift (DM gray-brown, SEC muted amber, micro-colony halos).
            RenderAmbientParticlesAndColonies(pixels, displaySnap, gridW, gridH, hueShift, intensity);

            // Pass 3: Subtle optical diffusion ripples responding to disturbance / thermal plumes.
            RenderDiffusionRipples(pixels, pulse.Pattern, disturbance, hueShift, intensity, hotspotCount);

            // Pass 4: Translucent cells with physical AB membranes, intracellular DM/SEC specks, and role-driven macromolecules.
            RenderDynamicOrganisms(pixels, timeSec, hueShift, intensity);

            ColorPaletteMath.SwapEndianInPlace(pixels);
            _hasFrame = true;
        }
    }

    public bool TryCopyBgra32(byte[] destination, int strideBytes)
    {
        if (destination is null)
        {
            return false;
        }

        lock (_sync)
        {
            if (_disposed || !_hasFrame || _width <= 0 || _height <= 0)
            {
                return false;
            }

            int rowBytes = _width * 4;
            if (strideBytes < rowBytes)
            {
                return false;
            }

            long requiredBytes = ((long)strideBytes * (_height - 1)) + rowBytes;
            if (destination.Length < requiredBytes)
            {
                return false;
            }

            int internalBytes = _width * _height * 4;
            if (_frameBytes.Length < internalBytes)
            {
                return false;
            }

            if (strideBytes == rowBytes)
            {
                Buffer.BlockCopy(_frameBytes, 0, destination, 0, internalBytes);
                return true;
            }

            for (int y = 0; y < _height; y++)
            {
                Buffer.BlockCopy(_frameBytes, y * rowBytes, destination, y * strideBytes, rowBytes);
            }

            return true;
        }
    }

    public void Dispose()
    {
        lock (_sync)
        {
            if (_disposed)
            {
                return;
            }

            _disposed = true;
            _hasFrame = false;
            _width = 0;
            _height = 0;
            _frameBytes = [];
            _bgFieldBytes = [];
            _bgValid = false;
            _vigX = [];
            _vigY = [];
            _vigPullX = [];
            _vigPullY = [];
            _fieldR = [];
            _fieldG = [];
            _fieldB = [];
            _colLeftIdx = [];
            _colRightIdx = [];
            _colFrac256 = [];
            _rowTopIdx = [];
            _rowBotIdx = [];
            _rowFrac256 = [];
            _fieldW = 0;
            _fieldH = 0;
            _lookahead.Clear();
            _layout.ResetCamera();
            _motion.Clear(ReturnSpriteBuffer);
            _renderList.Clear();
            _macroCache.Clear();
            _spritePool.Clear();
        }
    }

    private void AllocateOrResetBuffers(int rawWidth, int rawHeight)
    {
        int w = Math.Clamp(rawWidth, 1, MaxDimension);
        int h = Math.Clamp(rawHeight, 1, MaxDimension);

        long pixelCount = (long)w * h;
        long totalBytes = pixelCount * 4L;
        if (totalBytes > int.MaxValue)
        {
            double shrink = Math.Sqrt((double)(int.MaxValue / 4) / pixelCount);
            w = Math.Max(1, (int)Math.Floor(w * shrink));
            h = Math.Max(1, (int)Math.Floor(h * shrink));
            totalBytes = (long)w * h * 4L;
        }

        int exactBytes = (int)totalBytes;
        bool dimensionsChanged = w != _width || h != _height || _frameBytes.Length != exactBytes;

        _width = w;
        _height = h;

        if (dimensionsChanged)
        {
            _frameBytes = new byte[exactBytes];
            _bgFieldBytes = new byte[exactBytes];
            _bgValid = false;
            _vigX = BuildVignetteAxis(w);
            _vigY = BuildVignetteAxis(h);
            _vigPullX = new int[w];
            _vigPullY = new int[h];
            for (int x = 0; x < w; x++)
            {
                _vigPullX[x] = (int)((1.0f - _vigX[x]) * 78.0f);
            }

            for (int y = 0; y < h; y++)
            {
                _vigPullY[y] = (int)((1.0f - _vigY[y]) * 90.0f);
            }

            _colLeftIdx = new int[w];
            _colRightIdx = new int[w];
            _colFrac256 = new int[w];
            _rowTopIdx = new int[h];
            _rowBotIdx = new int[h];
            _rowFrac256 = new int[h];
            _fieldW = 0;
            _mapViewX0 = float.NaN;
        }

        Span<uint> pixels = MemoryMarshal.Cast<byte, uint>(_frameBytes.AsSpan(0, exactBytes));
        pixels.Fill(BaseSlateFallback);
        ColorPaletteMath.SwapEndianInPlace(pixels);
        _hasFrame = true;
    }

    private void EnsureFieldBuffersAndMap(int gridW, int gridH)
    {
        int needed = gridW * gridH;
        bool gridChanged = _fieldW != gridW || _fieldH != gridH || _fieldR.Length < needed;
        if (gridChanged)
        {
            _fieldW = gridW;
            _fieldH = gridH;
            _fieldR = new int[needed];
            _fieldG = new int[needed];
            _fieldB = new int[needed];
            _mapViewX0 = float.NaN;
            _bgValid = false;
        }

        float vx0 = _layout.ViewX0;
        float vy0 = _layout.ViewY0;
        float vx1 = _layout.ViewX1;
        float vy1 = _layout.ViewY1;

        bool viewChanged = float.IsNaN(_mapViewX0)
            || MathF.Abs(vx0 - _mapViewX0) > 0.004f
            || MathF.Abs(vy0 - _mapViewY0) > 0.004f
            || MathF.Abs(vx1 - _mapViewX1) > 0.004f
            || MathF.Abs(vy1 - _mapViewY1) > 0.004f;

        if (!viewChanged)
        {
            return;
        }

        _mapViewX0 = vx0;
        _mapViewY0 = vy0;
        _mapViewX1 = vx1;
        _mapViewY1 = vy1;

        double vw = Math.Max(0.5, vx1 - vx0);
        double vh = Math.Max(0.5, vy1 - vy0);
        double invW = 1.0 / Math.Max(1, _width);
        double invH = 1.0 / Math.Max(1, _height);
        int maxX = Math.Max(0, gridW - 1);
        int maxY = Math.Max(0, gridH - 1);

        for (int x = 0; x < _width; x++)
        {
            double gx = vx0 + (((x + 0.5) * invW) * vw) - 0.5;
            if (gx <= 0.0)
            {
                _colLeftIdx[x] = 0;
                _colRightIdx[x] = 0;
                _colFrac256[x] = 0;
            }
            else if (gx >= maxX)
            {
                _colLeftIdx[x] = maxX;
                _colRightIdx[x] = maxX;
                _colFrac256[x] = 0;
            }
            else
            {
                int x0 = (int)gx;
                _colLeftIdx[x] = x0;
                _colRightIdx[x] = x0 + 1;
                _colFrac256[x] = (int)((gx - x0) * 256.0);
            }
        }

        for (int y = 0; y < _height; y++)
        {
            double gy = vy0 + (((y + 0.5) * invH) * vh) - 0.5;
            if (gy <= 0.0)
            {
                _rowTopIdx[y] = 0;
                _rowBotIdx[y] = 0;
                _rowFrac256[y] = 0;
            }
            else if (gy >= maxY)
            {
                _rowTopIdx[y] = maxY;
                _rowBotIdx[y] = maxY;
                _rowFrac256[y] = 0;
            }
            else
            {
                int y0 = (int)gy;
                _rowTopIdx[y] = y0;
                _rowBotIdx[y] = y0 + 1;
                _rowFrac256[y] = (int)((gy - y0) * 256.0);
            }
        }

        _bgValid = false;
    }

    private static float[] BuildVignetteAxis(int length)
    {
        var axis = new float[length];
        if (length <= 1)
        {
            if (length == 1)
            {
                axis[0] = 1f;
            }

            return axis;
        }

        double invSpan = 2.0 / (length - 1);
        for (int i = 0; i < length; i++)
        {
            double d = (i * invSpan) - 1.0;
            axis[i] = (float)Math.Clamp(1.0 - (0.58 * d * d), 0.12, 1.0);
        }

        return axis;
    }

    private double AdvanceClock(long snapshotTick)
    {
        long now = Stopwatch.GetTimestamp();
        double dt = _lastRenderTimestamp > 0
            ? Stopwatch.GetElapsedTime(_lastRenderTimestamp, now).TotalSeconds
            : 0.033;
        _lastRenderTimestamp = now;

        if (!double.IsFinite(dt) || dt < 0.0)
        {
            dt = 0.0;
        }
        else if (dt > 0.25)
        {
            dt = 0.25;
        }

        if (snapshotTick != _lastSnapshotTick && dt < 0.018)
        {
            dt = 0.025;
        }

        _lastSnapshotTick = snapshotTick;
        return dt;
    }

    private void UpdateHotspots(int hotspotCount, InflowPattern pattern)
    {
        double golden = 0.38196601125;
        double speed = pattern == InflowPattern.PulseBurst ? 1.4 : 0.72;

        for (int i = 0; i < hotspotCount; i++)
        {
            double phase = (_ambientPhase * speed) + (i * golden);
            double ax = pattern == InflowPattern.PerimeterFlux ? 0.40 : 0.31;
            double ay = pattern == InflowPattern.PerimeterFlux ? 0.38 : 0.29;
            _hotspotX[i] = (0.5 + (ax * ColorPaletteMath.FastCosTurns(phase + (i * 0.17)))) * _width;
            _hotspotY[i] = (0.5 + (ay * ColorPaletteMath.FastSinTurns((phase * 0.79) + (i * 0.29)))) * _height;
        }
    }

    private void RenderSmoothChemicalField(
        Span<uint> pixels,
        WorldRenderSnapshot snapshot,
        InflowPattern pattern,
        int gridW,
        int gridH,
        double hueShift,
        double disturbance,
        double intensity,
        int hotspotCount)
    {
        EnsureFieldBuffersAndMap(gridW, gridH);

        int hueBucket = (int)Math.Round(hueShift * 2.0);
        int distBucket = (int)Math.Round(disturbance * 10.0);
        int intBucket = (int)Math.Round(intensity * 20.0);
        int vx0B = (int)Math.Round(_layout.ViewX0 * 20.0f);
        int vy0B = (int)Math.Round(_layout.ViewY0 * 20.0f);
        int vx1B = (int)Math.Round(_layout.ViewX1 * 20.0f);
        int vy1B = (int)Math.Round(_layout.ViewY1 * 20.0f);

        bool needsRebuild = !_bgValid
            || _bgCachedTick != snapshot.Tick
            || _bgCachedGridW != gridW
            || _bgCachedGridH != gridH
            || _bgCachedPattern != pattern
            || _bgCachedHueBucket != hueBucket
            || _bgCachedDistBucket != distBucket
            || _bgCachedIntBucket != intBucket
            || _bgCachedHotspots != hotspotCount
            || _bgCachedViewX0 != vx0B
            || _bgCachedViewY0 != vy0B
            || _bgCachedViewX1 != vx1B
            || _bgCachedViewY1 != vy1B;

        if (needsRebuild)
        {
            var cells = snapshot.Cells;
            int cellCount = cells is null ? 0 : Math.Min(cells.Count, gridW * gridH);

            double maxTotal = 16.0;
            double maxEnergy = 18.0;
            for (int i = 0; i < cellCount; i++)
            {
                int tot = cells![i].Molecules.TotalCount;
                if (tot > maxTotal) maxTotal = tot;
                double ed = ColorPaletteMath.SanitizeFinite(cells[i].EnergyDensity, 0.0);
                if (ed > maxEnergy) maxEnergy = ed;
            }

            double invMaxTotal = 1.0 / maxTotal;
            double invMaxEnergy = 1.0 / maxEnergy;

            int gxMin = Math.Clamp((int)MathF.Floor(_layout.ViewX0) - 1, 0, gridW - 1);
            int gxMax = Math.Clamp((int)MathF.Ceiling(_layout.ViewX1), 0, gridW - 1);
            int gyMin = Math.Clamp((int)MathF.Floor(_layout.ViewY0) - 1, 0, gridH - 1);
            int gyMax = Math.Clamp((int)MathF.Ceiling(_layout.ViewY1), 0, gridH - 1);

            for (int gy = gyMin; gy <= gyMax; gy++)
            {
                int rowBase = gy * gridW;
                double ny = (gy + 0.5) / gridH;
                int sampleY = Math.Clamp((int)(_layout.ProjectY(gy + 0.5, _height)), 0, _height - 1);
                float vy = _vigY[sampleY];

                for (int gx = gxMin; gx <= gxMax; gx++)
                {
                    int idx = rowBase + gx;
                    int sampleX = Math.Clamp((int)(_layout.ProjectX(gx + 0.5, _width)), 0, _width - 1);
                    double vig = _vigX[sampleX] * vy;

                    if (idx < cellCount)
                    {
                        GridCellSnapshot cell = cells![idx];
                        MoleculePool mols = cell.Molecules;
                        double total = Math.Max(0, mols.TotalCount);
                        double densityNorm = Math.Clamp(Math.Sqrt(total * invMaxTotal), 0.0, 1.0);
                        double energyNorm = Math.Clamp(Math.Sqrt(Math.Max(0.0, ColorPaletteMath.SanitizeFinite(cell.EnergyDensity)) * invMaxEnergy), 0.0, 1.0);
                        double wave = ComputeFieldWave(pattern, gx, gy, gridW, gridH, sampleX, sampleY, disturbance, hotspotCount);
                        double localHueShift = hueShift + (wave * 8.0 * (0.35 + disturbance));

                        int domIdx = Math.Clamp((int)cell.DominantMolecule, 0, 10);
                        if (domIdx == 0 && total > 0)
                        {
                            domIdx = (int)mols.GetDominantKind();
                        }

                        ColorPaletteMath.ComputeWeightedPoolColor(in mols, domIdx, localHueShift, out double mixHue, out double purity);
                        ColorPaletteMath.ComputeFieldNodeRgb(
                            in mols,
                            domIdx,
                            mixHue,
                            purity,
                            densityNorm,
                            energyNorm,
                            wave,
                            vig,
                            intensity,
                            out _fieldR[idx],
                            out _fieldG[idx],
                            out _fieldB[idx]);
                    }
                    else
                    {
                        ColorPaletteMath.ComputeBackgroundSlateRgb(vig, intensity, out _fieldR[idx], out _fieldG[idx], out _fieldB[idx]);
                    }

                    _ = ny;
                }
            }

            int w = _width;
            int h = _height;
            int[] fieldR = _fieldR;
            int[] fieldG = _fieldG;
            int[] fieldB = _fieldB;
            int[] colLeft = _colLeftIdx;
            int[] colRight = _colRightIdx;
            int[] colFrac = _colFrac256;
            int[] rowTop = _rowTopIdx;
            int[] rowBot = _rowBotIdx;
            int[] rowFrac = _rowFrac256;
            int[] vigPullX = _vigPullX;
            int[] vigPullY = _vigPullY;

            int bands = Math.Clamp(Environment.ProcessorCount, 1, Math.Max(1, h / 16));
            int rowsPerBand = (h + bands - 1) / bands;
            byte[] bgBytes = _bgFieldBytes;

            bool rebuiltThisFrame = needsRebuild;
            Parallel.For(0, bands, band =>
            {
                int yStart = band * rowsPerBand;
                int yEnd = Math.Min(h, yStart + rowsPerBand);
                Span<int> rowR = gridW <= 64 ? stackalloc int[gridW] : new int[gridW];
                Span<int> rowG = gridW <= 64 ? stackalloc int[gridW] : new int[gridW];
                Span<int> rowB = gridW <= 64 ? stackalloc int[gridW] : new int[gridW];

                for (int y = yStart; y < yEnd; y++)
                {
                    int row0 = rowTop[y] * gridW;
                    int row1 = rowBot[y] * gridW;
                    int fy = rowFrac[y];
                    int ify = 256 - fy;
                    int cornerBlendBase = vigPullY[y];

                    for (int gx = gxMin; gx <= gxMax; gx++)
                    {
                        int i0 = row0 + gx;
                        int i1 = row1 + gx;
                        rowR[gx] = ((fieldR[i0] * ify) + (fieldR[i1] * fy)) >> 8;
                        rowG[gx] = ((fieldG[i0] * ify) + (fieldG[i1] * fy)) >> 8;
                        rowB[gx] = ((fieldB[i0] * ify) + (fieldB[i1] * fy)) >> 8;
                    }

                    int rowByteOffset = y * w * 4;
                    int rowByteCount = w * 4;
                    Span<uint> dstRow = MemoryMarshal.Cast<byte, uint>(bgBytes.AsSpan(rowByteOffset, rowByteCount));
                    for (int x = 0; x < w; x++)
                    {
                        int x0 = colLeft[x];
                        int x1 = colRight[x];
                        int fx = colFrac[x];
                        int ifx = 256 - fx;

                        int r = ((rowR[x0] * ifx) + (rowR[x1] * fx)) >> 8;
                        int g = ((rowG[x0] * ifx) + (rowG[x1] * fx)) >> 8;
                        int b = ((rowB[x0] * ifx) + (rowB[x1] * fx)) >> 8;

                        int vigPull = cornerBlendBase + vigPullX[x];
                        if (vigPull > 0)
                        {
                            if (vigPull > 200) vigPull = 200;
                            r += ((14 - r) * vigPull) >> 8;
                            g += ((19 - g) * vigPull) >> 8;
                            b += ((25 - b) * vigPull) >> 8;
                        }

                        dstRow[x] = 0xFF000000u
                            | ((uint)(r < 0 ? 0 : (r > 255 ? 255 : r)) << 16)
                            | ((uint)(g < 0 ? 0 : (g > 255 ? 255 : g)) << 8)
                            | (uint)(b < 0 ? 0 : (b > 255 ? 255 : b));
                    }

                    // Copy hot cache line directly into _frameBytes while still in L1/L2 cache
                    Buffer.BlockCopy(bgBytes, rowByteOffset, _frameBytes, rowByteOffset, rowByteCount);
                }
            });

            _bgCachedTick = snapshot.Tick;
            _bgCachedGridW = gridW;
            _bgCachedGridH = gridH;
            _bgCachedPattern = pattern;
            _bgCachedHueBucket = hueBucket;
            _bgCachedDistBucket = distBucket;
            _bgCachedIntBucket = intBucket;
            _bgCachedHotspots = hotspotCount;
            _bgCachedViewX0 = vx0B;
            _bgCachedViewY0 = vy0B;
            _bgCachedViewX1 = vx1B;
            _bgCachedViewY1 = vy1B;
            _bgValid = true;
            _ = rebuiltThisFrame;
            _ = pixels;
            return;
        }

        _ = pixels;
        Buffer.BlockCopy(_bgFieldBytes, 0, _frameBytes, 0, _width * _height * 4);
    }

    private void RenderAmbientParticlesAndColonies(
        Span<uint> pixels,
        WorldRenderSnapshot snapshot,
        int gridW,
        int gridH,
        double hueShift,
        double intensity)
    {
        var cells = snapshot.Cells;
        if (cells is null || cells.Count == 0 || _width < 32 || _height < 32)
        {
            return;
        }

        int cellCount = Math.Min(cells.Count, gridW * gridH);
        double tileW = _width / Math.Max(0.5, _layout.ViewWidth);
        double tileH = _height / Math.Max(0.5, _layout.ViewHeight);
        double tileMin = Math.Min(tileW, tileH);

        int gxMin = Math.Clamp((int)MathF.Floor(_layout.ViewX0), 0, gridW - 1);
        int gxMax = Math.Clamp((int)MathF.Ceiling(_layout.ViewX1) - 1, 0, gridW - 1);
        int gyMin = Math.Clamp((int)MathF.Floor(_layout.ViewY0), 0, gridH - 1);
        int gyMax = Math.Clamp((int)MathF.Ceiling(_layout.ViewY1) - 1, 0, gridH - 1);

        for (int gy = gyMin; gy <= gyMax; gy++)
        {
            int rowBase = gy * gridW;
            double originY = _layout.ProjectY(gy, _height);

            for (int gx = gxMin; gx <= gxMax; gx++)
            {
                int idx = rowBase + gx;
                if (idx >= cellCount)
                {
                    continue;
                }

                GridCellSnapshot cell = cells[idx];
                double originX = _layout.ProjectX(gx, _width);
                double cx = originX + (tileW * 0.5);
                double cy = originY + (tileH * 0.5);
                double vig = _vigX[Math.Clamp((int)cx, 0, _width - 1)] * _vigY[Math.Clamp((int)cy, 0, _height - 1)];

                if (cell.MicroColonyCount > 0)
                {
                    int dom = Math.Clamp((int)cell.DominantMolecule, 1, 8);
                    ColorPaletteMath.GetChannelPatchRgb(dom, hueShift + 10.0, 0.42, 0.92, out int cr, out int cg, out int cb);
                    int colonyDots = Math.Clamp(cell.MicroColonyCount, 1, 3);
                    for (int k = 0; k < colonyDots; k++)
                    {
                        uint h = MixHash((uint)((idx * 37) + (k * 97) + 13));
                        double ox = (((h & 255) / 255.0) - 0.5) * tileW * 0.76;
                        double oy = ((((h >> 8) & 255) / 255.0) - 0.5) * tileH * 0.76;
                        double driftX = ColorPaletteMath.FastSinTurns((_ambientPhase * 0.35) + (((h >> 16) & 255) / 256.0)) * 4.0;
                        double driftY = ColorPaletteMath.FastCosTurns((_ambientPhase * 0.28) + (((h >> 24) & 255) / 256.0)) * 4.0;
                        double rad = Math.Clamp(tileMin * 0.085, 2.5, 9.0);
                        int alpha = Math.Clamp((int)Math.Round(30 * vig * intensity), 8, 38);
                        if (alpha >= 8)
                        {
                            PixelCanvasPrimitives.FillRadialGlow(pixels, _width, _height, cx + ox + driftX, cy + oy + driftY, rad * 1.65, cr, cg, cb, alpha);
                        }
                    }
                }

                // Low-opacity dark gray-brown DM micro-particles.
                int dmTotal = Math.Max(0, cell.Molecules.DamagedMolecule) + Math.Max(0, cell.DebrisMolecules.DamagedMolecule);
                if (dmTotal > 0)
                {
                    int dmCount = Math.Clamp(1 + (int)(Math.Sqrt(dmTotal) * 0.85), 1, 8);
                    int dmAlpha = Math.Clamp((int)Math.Round((18 + Math.Min(32, dmTotal * 1.4)) * vig * intensity), 10, 48);
                    for (int p = 0; p < dmCount; p++)
                    {
                        uint h = MixHash((uint)((idx * 131) + (p * 53) + 7));
                        double fx = (h & 255) / 255.0;
                        double fy = ((h >> 8) & 255) / 255.0;
                        double phaseOffset = ((h >> 16) & 255) / 256.0;
                        double px = originX + (fx * tileW) + (ColorPaletteMath.FastSinTurns((_ambientPhase * 0.22) + phaseOffset) * 5.0);
                        double py = originY + (fy * tileH) + (ColorPaletteMath.FastCosTurns((_ambientPhase * 0.19) + phaseOffset) * 4.0);
                        PixelCanvasPrimitives.FillMicroSpeckBlended(pixels, _width, _height, px, py, DmR, DmG, DmB, dmAlpha, ((h >> 24) & 3) >= 2);
                    }
                }

                // Low-opacity muted pale amber SEC micro-particles.
                int secTotal = Math.Max(0, cell.Molecules.SpentEnergyCarrier) + Math.Max(0, cell.DebrisMolecules.SpentEnergyCarrier);
                if (secTotal > 0)
                {
                    int secCount = Math.Clamp(1 + (int)(Math.Sqrt(secTotal) * 0.8), 1, 7);
                    int secAlpha = Math.Clamp((int)Math.Round((16 + Math.Min(28, secTotal * 1.3)) * vig * intensity), 8, 42);
                    for (int p = 0; p < secCount; p++)
                    {
                        uint h = MixHash((uint)((idx * 193) + (p * 71) + 29));
                        double fx = (h & 255) / 255.0;
                        double fy = ((h >> 8) & 255) / 255.0;
                        double phaseOffset = ((h >> 16) & 255) / 256.0;
                        double px = originX + (fx * tileW) + (ColorPaletteMath.FastCosTurns((_ambientPhase * 0.25) + phaseOffset) * 5.5);
                        double py = originY + (fy * tileH) + (ColorPaletteMath.FastSinTurns((_ambientPhase * 0.21) + phaseOffset) * 4.5);
                        PixelCanvasPrimitives.FillMicroSpeckBlended(pixels, _width, _height, px, py, SecR, SecG, SecB, secAlpha, ((h >> 24) & 3) >= 2);
                    }
                }
            }
        }
    }

    private double ComputeFieldWave(
        InflowPattern pattern,
        int gx,
        int gy,
        int gridW,
        int gridH,
        int centerX,
        int centerY,
        double disturbance,
        int hotspotCount)
    {
        double nx = (gx + 0.5) / gridW;
        double ny = (gy + 0.5) / gridH;
        double t = _ambientPhase;

        switch (pattern)
        {
            case InflowPattern.ThermalPlume:
                return (0.6 * ColorPaletteMath.FastSinTurns((nx * 1.1) - (ny * 1.4) - (t * 0.85)))
                     + (0.4 * ColorPaletteMath.FastCosTurns((nx * 0.7) + (ny * 0.8) + (t * 0.45)));

            case InflowPattern.PerimeterFlux:
            {
                double edgeDist = Math.Min(Math.Min(nx, 1.0 - nx), Math.Min(ny, 1.0 - ny)) * 2.0;
                return ColorPaletteMath.FastCosTurns((edgeDist * 1.6) + (t * 1.0)) * (0.45 + (0.55 * (1.0 - edgeDist)));
            }

            case InflowPattern.PulseBurst:
            {
                double sum = 0.0;
                double invDiag = 1.0 / Math.Max(1.0, Math.Sqrt((_width * (double)_width) + (_height * (double)_height)));
                int sampleCount = Math.Min(hotspotCount, 4);
                for (int i = 0; i < sampleCount; i++)
                {
                    double dx = centerX - _hotspotX[i];
                    double dy = centerY - _hotspotY[i];
                    double dNorm = Math.Sqrt((dx * dx) + (dy * dy)) * invDiag;
                    sum += ColorPaletteMath.FastSinTurns((dNorm * 5.0) - (t * 1.6) + (i * 0.25)) * Math.Exp(-dNorm * 2.4);
                }

                return Math.Clamp(sum * (0.65 + (0.5 * disturbance)), -1.0, 1.0);
            }

            case InflowPattern.CircadianWave:
                return (ColorPaletteMath.FastSinTurns((nx * 0.85) + (t * 0.4)) * 0.75)
                     + (ColorPaletteMath.FastCosTurns((ny * 0.55) - (t * 0.22)) * 0.25);

            default:
                return 0.45 * ColorPaletteMath.FastSinTurns(((nx + ny) * 0.5) + (t * 0.32));
        }
    }

    private void RenderDiffusionRipples(
        Span<uint> pixels,
        InflowPattern pattern,
        double disturbance,
        double hueShift,
        double intensity,
        int hotspotCount)
    {
        if (_width < 64 || _height < 64)
        {
            return;
        }

        double waveStrength = Math.Clamp(disturbance, 0.05, 1.0);
        double ribbonHue = ColorPaletteMath.NormalizeHue(196.0 + hueShift + (waveStrength * 18.0));
        ColorPaletteMath.HsvToRgb(ribbonHue, 0.30, 0.62, out int rr, out int rg, out int rb);

        int activeRings = Math.Min(hotspotCount, pattern == InflowPattern.PulseBurst ? 4 : 2);
        double maxRadius = Math.Min(_width, _height) * (0.19 + (0.16 * waveStrength));
        int baseRingAlpha = Math.Clamp((int)Math.Round((8.0 + (18.0 * waveStrength)) * intensity), 4, 24);

        for (int i = 0; i < activeRings; i++)
        {
            double hx = _hotspotX[i];
            double hy = _hotspotY[i];
            double localPhase = (_ambientPhase * (0.40 + (0.22 * waveStrength))) + (i * 0.31);
            double waveFrac = localPhase - Math.Floor(localPhase);
            double rad = 18.0 + (waveFrac * maxRadius);
            int fadeAlpha = (int)(baseRingAlpha * (1.0 - waveFrac));
            if (fadeAlpha >= 2)
            {
                PixelCanvasPrimitives.StrokeCircleRingBlended(pixels, _width, _height, hx, hy, rad, 0.9, rr, rg, rb, fadeAlpha);
            }
        }
    }

    private void RenderDynamicOrganisms(
        Span<uint> pixels,
        double timeSec,
        double hueShift,
        double intensity)
    {
        _motion.PrepareRenderList(_renderList);
        if (_renderList.Count == 0)
        {
            return;
        }

        int bakeBudget = DynamicCellMotion.ComputeBakeBudget(_renderList);

        // Pass 4a: Prioritize baking brand-new unbaked cells first so they appear without popping.
        for (int i = 0; i < _renderList.Count && _rebakesThisFrame < bakeBudget; i++)
        {
            var e = _renderList[i];
            if (!e.HasBakedOnce && e.LastOrganism is not null)
            {
                BakeEntitySprite(e, e.LastOrganism, timeSec, hueShift, intensity);
                _rebakesThisFrame++;
            }
        }

        // Pass 4b: Render all organisms back-to-front (re-baking at most remaining budget).
        for (int i = 0; i < _renderList.Count; i++)
        {
            var e = _renderList[i];
            OrganismState? org = e.LastOrganism;
            if (org is null)
            {
                continue;
            }

            double vig = _vigX[Math.Clamp((int)e.X, 0, _width - 1)] * _vigY[Math.Clamp((int)e.Y, 0, _height - 1)];

            ColorMotif motif = org.ActiveProfile is not null
                ? org.ActiveProfile.VisualMotif
                : ColorPaletteMath.DeriveFallbackMotif(org, hueShift);

            double primaryHue = ColorPaletteMath.NormalizeHue(motif.PrimaryHue + (hueShift * 0.55));
            double secondaryHue = ColorPaletteMath.NormalizeHue(motif.SecondaryHue + (hueShift * 0.45));
            double sat = Math.Clamp(ColorPaletteMath.SanitizeRange(motif.Saturation, 0.2, 0.85, 0.48) * 0.68, 0.20, 0.62);
            double bright = Math.Clamp(ColorPaletteMath.SanitizeRange(motif.Brightness, 0.25, 0.90, 0.62) * (0.68 + (0.38 * intensity)), 0.30, 0.84);
            ColorPaletteMath.HsvToRgb(primaryHue, sat, bright, out int pr, out int pg, out int pb);
            ColorPaletteMath.HsvToRgb(secondaryHue, sat * 0.88, Math.Min(0.88, bright + 0.07), out int sr, out int sg, out int sb);
            ColorPaletteMath.GetChannelPatchRgb((int)FunctionalMoleculeKind.AmphiphilicBarrier, hueShift * 0.35, 0.42, 1.38, out int abR, out int abG, out int abB);
            int memR = ((abR * 3) + (pr * 2)) / 5;
            int memG = ((abG * 3) + (pg * 2)) / 5;
            int memB = ((abB * 3) + (pb * 2)) / 5;

            if (!e.IsRetiring && e.HasBakedOnce && _rebakesThisFrame < bakeBudget && (timeSec - e.LastSpriteBakeTimeSec) >= SpriteRebuildCooldownSec)
            {
                SpriteKey desiredKey = ComputeSpriteKey(e, org, primaryHue, intensity);
                if (desiredKey != e.CachedKey || e.SpriteDirty)
                {
                    BakeEntitySprite(e, org, timeSec, hueShift, intensity);
                    _rebakesThisFrame++;
                }
            }

            if (!e.HasBakedOnce || e.SpritePixels.Length == 0)
            {
                continue;
            }

            int drawCx = (int)Math.Round(e.X);
            int drawCy = (int)Math.Round(e.Y);
            float scale = e.FrameScale;
            float effOpacity = e.FrameEffOpacity;

            // Skip completely invisible items
            if (effOpacity <= 0.01f)
            {
                continue;
            }

            // 1. Fast premultiplied BGRA32 blit (1:1 zero-overhead path for steady/living-exit cells)
            if (MathF.Abs(scale - 1f) <= 0.01f)
            {
                int halfSprite = e.SpriteSize >> 1;
                if (effOpacity >= 0.99f)
                {
                    PixelCanvasPrimitives.BlitPremulBgra32(
                        pixels,
                        _width,
                        _height,
                        e.SpritePixels,
                        e.SpriteSize,
                        e.ContentX0,
                        e.ContentY0,
                        e.ContentX1,
                        e.ContentY1,
                        drawCx - halfSprite,
                        drawCy - halfSprite);
                }
                else
                {
                    BlitPremulBgra32Opacity(
                        pixels,
                        _width,
                        _height,
                        e.SpritePixels,
                        e.SpriteSize,
                        e.ContentX0,
                        e.ContentY0,
                        e.ContentX1,
                        e.ContentY1,
                        drawCx - halfSprite,
                        drawCy - halfSprite,
                        Math.Clamp((int)(effOpacity * 256f), 0, 256));
                }
            }
            else
            {
                BlitPremulBgra32ScaledOpacity(
                    pixels,
                    _width,
                    _height,
                    e.SpritePixels,
                    e.SpriteSize,
                    e.ContentX0,
                    e.ContentY0,
                    e.ContentX1,
                    e.ContentY1,
                    e.X,
                    e.Y,
                    scale,
                    effOpacity);
            }

            double effRadius = e.BaseRadius * scale;

            // 2. Dynamic lysis scatter vesicles (ONLY when truly dead/lysing in simulation)
            if (e.IsRetiring && e.IsLysisExit && e.ExitProgress > 0.02f)
            {
                int bubbleCount = 6;
                int bAlpha = Math.Clamp((int)Math.Round(72 * (1f - e.ExitProgress) * vig * intensity), 0, 72);
                if (bAlpha >= 4)
                {
                    for (int b = 0; b < bubbleCount; b++)
                    {
                        float ang = (b * (MathF.PI * 2f / bubbleCount)) + (e.DriftPhase * 0.6f);
                        float spread = e.BaseRadius * (0.85f + (e.ExitProgress * 0.85f));
                        double bx = drawCx + (MathF.Cos(ang) * spread);
                        double by = drawCy + (MathF.Sin(ang) * spread);
                        double br = Math.Clamp(2.0 + (b % 3) * 1.2 + (e.ExitProgress * 2.5), 1.8, 7.5);
                        PixelCanvasPrimitives.StrokeCircleRingBlended(pixels, _width, _height, bx, by, br, 0.9, memR, memG, memB, bAlpha);
                    }
                }

                continue;
            }

            // 3. Dynamic breathing glow pulse driven by SmoothEnergy
            double breathSin = ColorPaletteMath.FastSinTurns(e.VisualPhase);
            double breathPulse = 0.5 + (0.5 * breathSin);
            int breathAlpha = Math.Clamp((int)Math.Round((6 + (16 * breathPulse * (0.4 + e.SmoothEnergy))) * vig * intensity * effOpacity), 0, 26);
            if (breathAlpha >= 5 && effRadius >= 14.0)
            {
                double glowR = effRadius * (0.48 + (0.08 * breathSin));
                PixelCanvasPrimitives.FillRadialGlow(pixels, _width, _height, drawCx, drawCy, glowR, sr, sg, sb, breathAlpha);
            }

            // 4. Intracellular DM & SEC waste micro-particles
            RenderIntracellularWasteSpecks(pixels, org, drawCx, drawCy, effRadius, e.VisualPhase, vig * effOpacity, intensity);

            // 5. Lightweight dynamic TC+EC outward transport pulse arcs
            if (effRadius >= 18.0 && e.TransportCount > 0)
            {
                double hashTurns = (e.IdHash & 255u) / 256.0;
                int tCount = e.TransportCount;
                for (int t = 0; t < tCount; t++)
                {
                    double ecSpeed = 1.0 + Math.Clamp(e.TransportEcEff[t] * 1.6, 0.0, 0.9);
                    double localPhase = (e.VisualPhase * ecSpeed) + (e.TransportSlotIdx[t] * 0.21);
                    double angleTurns = e.TransportAngleBase[t] + hashTurns + (e.VisualPhase * 0.018);
                    double pulseFrac = localPhase - Math.Floor(localPhase);
                    double pulseDist = effRadius * (0.96 + (0.34 * pulseFrac));
                    double px = drawCx + (ColorPaletteMath.FastCosTurns(angleTurns) * pulseDist);
                    double py = drawCy + (ColorPaletteMath.FastSinTurns(angleTurns) * pulseDist);
                    int pulseAlpha = Math.Clamp((int)Math.Round((76 * (1.0 - pulseFrac)) * vig * intensity * effOpacity), 0, 82);
                    if (pulseAlpha >= 4)
                    {
                        PixelCanvasPrimitives.DrawSoftArcBlended(pixels, _width, _height, px, py, 4.0 + (pulseFrac * 5.5), angleTurns, 0.16, 0.9, memR, memG, memB, pulseAlpha, 6);
                    }
                }
            }
        }
    }

    private SpriteKey ComputeSpriteKey(FloatingEntity e, OrganismState org, double primaryHue, double intensity)
    {
        int macroSig = 17;
        if (org.Macromolecules is { Count: > 0 } macros)
        {
            int n = Math.Min(macros.Count, MaxMatricesPerOrganism);
            for (int i = 0; i < n; i++)
            {
                var mat = macros[i];
                if (mat is null || mat.Rows <= 0 || mat.Columns <= 0) continue;
                var info = GetOrEvaluateMacro(mat);
                unchecked
                {
                    macroSig = (macroSig * 31) + (mat.Rows * 17) + mat.Columns;
                    macroSig = (macroSig * 31) + info.CellHash;
                }
            }
        }

        int radiusBucket = Math.Clamp((int)Math.Round(e.BaseRadius * 0.25f), 2, 48);
        int integrityBucket = Math.Clamp((int)Math.Round(e.SmoothIntegrity * 10.0), 0, 10);
        int energyBucket = Math.Clamp((int)Math.Round(e.SmoothEnergy * 4.0), 0, 4);
        int barrierBucket = Math.Clamp(org.MembraneBarrierCount / 4, 0, 6);
        int hueBucket = ((int)Math.Round(primaryHue / 6.0) + 60) % 60;
        int intBucket = Math.Clamp((int)Math.Round(intensity * 10.0), 2, 10);
        return new SpriteKey(radiusBucket, integrityBucket, energyBucket, barrierBucket, macroSig, hueBucket, intBucket, e.Tier);
    }

    private void BakeEntitySprite(
        FloatingEntity e,
        OrganismState org,
        double timeSec,
        double hueShift,
        double intensity)
    {
        ColorMotif motif = org.ActiveProfile is not null
            ? org.ActiveProfile.VisualMotif
            : ColorPaletteMath.DeriveFallbackMotif(org, hueShift);

        double primaryHue = ColorPaletteMath.NormalizeHue(motif.PrimaryHue + (hueShift * 0.55));
        double secondaryHue = ColorPaletteMath.NormalizeHue(motif.SecondaryHue + (hueShift * 0.45));
        double sat = Math.Clamp(ColorPaletteMath.SanitizeRange(motif.Saturation, 0.2, 0.85, 0.48) * 0.68, 0.20, 0.62);
        double bright = Math.Clamp(ColorPaletteMath.SanitizeRange(motif.Brightness, 0.25, 0.90, 0.62) * (0.68 + (0.38 * intensity)), 0.30, 0.84);
        int symOrder = Math.Clamp(motif.SymmetryOrder, 1, 8);
        double spatialFreq = ColorPaletteMath.SanitizeRange(motif.SpatialFrequency, 0.0, 1.0, 0.35);

        int macroCount = CollectMacromolecules(org, out _, out _, out int macroSig);
        int orgHash = unchecked((int)e.IdHash);

        ColorPaletteMath.HsvToRgb(primaryHue, sat, bright, out int pr, out int pg, out int pb);
        ColorPaletteMath.HsvToRgb(secondaryHue, sat * 0.88, Math.Min(0.88, bright + 0.07), out int sr, out int sg, out int sb);
        ColorPaletteMath.GetChannelPatchRgb((int)FunctionalMoleculeKind.AmphiphilicBarrier, hueShift * 0.35, 0.42, 1.38, out int abR, out int abG, out int abB);
        int memR = ((abR * 3) + (pr * 2)) / 5;
        int memG = ((abG * 3) + (pg * 2)) / 5;
        int memB = ((abB * 3) + (pb * 2)) / 5;

        double integrity = e.SmoothIntegrity;
        double membraneFragility = 1.0 - integrity;
        int radiusBucket = Math.Clamp((int)Math.Round(e.BaseRadius * 0.25f), 2, 48);
        double radius = radiusBucket * 4.0;
        double spriteVig = 0.88;

        int padding = (int)Math.Ceiling(radius * 0.40) + 6;
        int spriteSize = Math.Clamp(((int)Math.Ceiling(radius) + padding) * 2, 16, 320);
        int neededPixels = spriteSize * spriteSize;

        uint[] bakeBuf = RentSpriteBuffer(neededPixels);
        Array.Clear(bakeBuf, 0, neededPixels);
        Span<uint> sp = bakeBuf.AsSpan(0, neededPixels);

        double cx = spriteSize * 0.5;
        double cy = spriteSize * 0.5;

        // 1. Subtle bio-luminescent ambient halo behind the cell.
        int auraAlpha = Math.Clamp((int)Math.Round((22 + (24 * e.SmoothEnergy)) * spriteVig * intensity), 8, 48);
        PixelCanvasPrimitives.FillRadialGlowPremul(sp, spriteSize, spriteSize, cx, cy, radius * 1.34, pr, pg, pb, auraAlpha);

        // 2. Smooth organic closed cell contour (36 vertices, zero C-shaped cutouts).
        int vertexCount = BuildOrganicContour(cx, cy, radius, symOrder, spatialFreq, 0.0, orgHash, membraneFragility, 0.0);

        // Translucent cytoplasm fill strictly inside E11 alpha 0.16-0.32 (alpha256 41..82).
        int cytoAlpha = Math.Clamp((int)Math.Round((44 + (32 * integrity) + (6 * e.SmoothEnergy)) * (0.78 + (0.22 * intensity))), 41, 82);
        PixelCanvasPrimitives.FillConvexPolygonPremul(
            sp,
            spriteSize,
            spriteSize,
            _polyX,
            _polyY,
            vertexCount,
            ((pr * 4) + 20) / 5,
            ((pg * 4) + 26) / 5,
            ((pb * 4) + 34) / 5,
            cytoAlpha,
            _intersectScratch);

        // 3. Soft internal cytoplasm fluorescence sheen.
        int sheenAlpha = Math.Clamp((int)Math.Round((18 + (16 * e.SmoothEnergy)) * spriteVig * intensity), 6, 36);
        PixelCanvasPrimitives.FillRadialGlowPremul(sp, spriteSize, spriteSize, cx - (radius * 0.12), cy - (radius * 0.14), radius * 0.78, sr, sg, sb, sheenAlpha);

        // 4. Physical AB Membrane perimeter (intact bilayer vs fragile dashed).
        RenderPhysicalAbMembranePremul(sp, spriteSize, org, cx, cy, radius, vertexCount, integrity, memR, memG, memB, sr, sg, sb, spriteVig, intensity, orgHash);

        // 5. Role-driven macromolecule clusters (and record TC+EC active transport metadata on entity).
        RenderRoleDrivenMacromoleculesPremul(
            sp,
            spriteSize,
            e,
            cx,
            cy,
            radius,
            macroCount,
            hueShift,
            sat,
            spriteVig,
            intensity,
            orgHash,
            memR, memG, memB,
            pr, pg, pb,
            sr, sg, sb);

        int extent = Math.Clamp((int)Math.Ceiling(radius * 1.34) + 3, 2, spriteSize >> 1);
        int half = spriteSize >> 1;
        int minX = Math.Max(0, half - extent);
        int minY = Math.Max(0, half - extent);
        int maxX = Math.Min(spriteSize, half + extent);
        int maxY = Math.Min(spriteSize, half + extent);

        int integrityBucket = Math.Clamp((int)Math.Round(integrity * 10.0), 0, 10);
        int energyBucket = Math.Clamp((int)Math.Round(e.SmoothEnergy * 4.0), 0, 4);
        int barrierBucket = Math.Clamp(org.MembraneBarrierCount / 4, 0, 6);
        int hueBucket = ((int)Math.Round(primaryHue / 6.0) + 60) % 60;
        int intBucket = Math.Clamp((int)Math.Round(intensity * 10.0), 2, 10);

        uint[] oldBuf = e.SpritePixels;
        e.SpritePixels = bakeBuf;
        e.SpriteSize = spriteSize;
        e.CachedKey = new SpriteKey(radiusBucket, integrityBucket, energyBucket, barrierBucket, macroSig, hueBucket, intBucket, e.Tier);
        e.HasBakedOnce = true;
        e.SpriteDirty = false;
        e.LastSpriteBakeTimeSec = timeSec;
        e.ContentX0 = minX;
        e.ContentY0 = minY;
        e.ContentX1 = maxX;
        e.ContentY1 = maxY;

        if (oldBuf.Length > 0)
        {
            ReturnSpriteBuffer(oldBuf);
        }
    }

    private uint[] RentSpriteBuffer(int minLength)
    {
        while (_spritePool.Count > 0)
        {
            uint[] candidate = _spritePool.Pop();
            if (candidate.Length >= minLength)
            {
                return candidate;
            }
        }

        return new uint[minLength];
    }

    private void ReturnSpriteBuffer(uint[] buffer)
    {
        if (buffer.Length > 0 && _spritePool.Count < 160)
        {
            _spritePool.Push(buffer);
        }
    }

    private static void BlitPremulBgra32Opacity(
        Span<uint> dst,
        int dstW,
        int dstH,
        uint[] src,
        int srcStride,
        int srcX0,
        int srcY0,
        int srcX1,
        int srcY1,
        int dstLeft,
        int dstTop,
        int op256)
    {
        if (op256 <= 2)
        {
            return;
        }

        int startX = dstLeft + srcX0;
        int startY = dstTop + srcY0;
        int endX = dstLeft + srcX1;
        int endY = dstTop + srcY1;

        int clipX0 = startX < 0 ? 0 : startX;
        int clipY0 = startY < 0 ? 0 : startY;
        int clipX1 = endX > dstW ? dstW : endX;
        int clipY1 = endY > dstH ? dstH : endY;

        if (clipX0 >= clipX1 || clipY0 >= clipY1)
        {
            return;
        }

        int srcStartX = clipX0 - dstLeft;
        int srcStartY = clipY0 - dstTop;
        int copyW = clipX1 - clipX0;
        uint uop = (uint)op256;

        for (int dy = clipY0, sy = srcStartY; dy < clipY1; dy++, sy++)
        {
            Span<uint> dstSpan = dst.Slice((dy * dstW) + clipX0, copyW);
            ReadOnlySpan<uint> srcSpan = src.AsSpan((sy * srcStride) + srcStartX, copyW);
            for (int i = 0; i < copyW; i++)
            {
                uint sp = srcSpan[i];
                if (sp == 0u)
                {
                    continue;
                }

                uint sa = (((sp >> 24) & 0xFFu) * uop) >> 8;
                if (sa == 0u)
                {
                    continue;
                }

                uint sr = (((sp >> 16) & 0xFFu) * uop) >> 8;
                uint sg = (((sp >> 8) & 0xFFu) * uop) >> 8;
                uint sb = ((sp & 0xFFu) * uop) >> 8;
                dstSpan[i] = ColorPaletteMath.CompositePremulOverOpaque(dstSpan[i], (sa << 24) | (sr << 16) | (sg << 8) | sb);
            }
        }
    }

    private static void BlitPremulBgra32ScaledOpacity(
        Span<uint> dst,
        int dstW,
        int dstH,
        uint[] src,
        int srcStride,
        int srcX0,
        int srcY0,
        int srcX1,
        int srcY1,
        float dstCenterX,
        float dstCenterY,
        float scale,
        float opacity)
    {
        if (scale <= 0.05f || opacity <= 0.01f)
        {
            return;
        }

        float srcHalf = srcStride * 0.5f;
        int drawX0 = Math.Max(0, (int)MathF.Floor(dstCenterX + ((srcX0 - srcHalf) * scale)));
        int drawY0 = Math.Max(0, (int)MathF.Floor(dstCenterY + ((srcY0 - srcHalf) * scale)));
        int drawX1 = Math.Min(dstW, (int)MathF.Ceiling(dstCenterX + ((srcX1 - srcHalf) * scale)));
        int drawY1 = Math.Min(dstH, (int)MathF.Ceiling(dstCenterY + ((srcY1 - srcHalf) * scale)));

        if (drawX0 >= drawX1 || drawY0 >= drawY1)
        {
            return;
        }

        float invScale = 1f / scale;
        int invScaleFp = (int)(invScale * 65536f);
        int op256 = Math.Clamp((int)(opacity * 256f), 0, 256);

        int baseSrcXFp = (int)((((drawX0 - dstCenterX) * invScale) + srcHalf) * 65536f);
        int baseSrcYFp = (int)((((drawY0 - dstCenterY) * invScale) + srcHalf) * 65536f);

        int srcYFp = baseSrcYFp;
        for (int dy = drawY0; dy < drawY1; dy++, srcYFp += invScaleFp)
        {
            int sy = srcYFp >> 16;
            if (sy < srcY0 || sy >= srcY1) continue;

            int srcRow = sy * srcStride;
            Span<uint> dstRow = dst.Slice(dy * dstW, dstW);
            int srcXFp = baseSrcXFp;

            for (int dx = drawX0; dx < drawX1; dx++, srcXFp += invScaleFp)
            {
                int sx = srcXFp >> 16;
                if (sx < srcX0 || sx >= srcX1) continue;

                uint sp = src[srcRow + sx];
                if (sp == 0u) continue;

                if (op256 < 255)
                {
                    uint sa = (((sp >> 24) & 0xFFu) * (uint)op256) >> 8;
                    if (sa == 0u) continue;
                    uint sr = (((sp >> 16) & 0xFFu) * (uint)op256) >> 8;
                    uint sg = (((sp >> 8) & 0xFFu) * (uint)op256) >> 8;
                    uint sb = ((sp & 0xFFu) * (uint)op256) >> 8;
                    sp = (sa << 24) | (sr << 16) | (sg << 8) | sb;
                }

                dstRow[dx] = ColorPaletteMath.CompositePremulOverOpaque(dstRow[dx], sp);
            }
        }
    }

    private int BuildOrganicContour(
        double cx,
        double cy,
        double radius,
        int symOrder,
        double spatialFreq,
        double phase,
        int orgHash,
        double membraneFragility,
        double errJitter)
    {
        const int sides = 36;
        double hashPhase = (orgHash & 255) / 256.0;
        double rotTurns = (phase * 0.018) + hashPhase;
        double cosRot = ColorPaletteMath.FastCosTurns(rotTurns);
        double sinRot = ColorPaletteMath.FastSinTurns(rotTurns);

        int harmA = Math.Clamp(symOrder, 2, 5);
        double ampA = 0.025 + (0.022 * spatialFreq) + (0.048 * membraneFragility);
        double ampB = 0.018 + (0.032 * membraneFragility);
        double drift = phase * (0.28 + (0.35 * membraneFragility));

        for (int i = 0; i < sides; i++)
        {
            double angle = (double)i / sides;
            double mod = 1.0
                + (ampA * ColorPaletteMath.FastSinTurns((angle * harmA) + drift))
                + (ampB * ColorPaletteMath.FastCosTurns((angle * 3.0) - (drift * 0.72) + hashPhase));
            if (errJitter != 0.0)
            {
                mod += errJitter * 0.08 * ColorPaletteMath.FastSinTurns((angle * 7.0) + phase);
            }

            double lx = ColorPaletteMath.FastCosTurns(angle) * radius * mod;
            double ly = ColorPaletteMath.FastSinTurns(angle) * radius * mod;
            _polyX[i] = cx + (lx * cosRot) - (ly * sinRot);
            _polyY[i] = cy + (lx * sinRot) + (ly * cosRot);
        }

        return sides;
    }

    private void RenderPhysicalAbMembranePremul(
        Span<uint> pixels,
        int size,
        OrganismState org,
        double cx,
        double cy,
        double radius,
        int vertexCount,
        double integrity,
        int memR,
        int memG,
        int memB,
        int secR,
        int secG,
        int secB,
        double vig,
        double intensity,
        int orgHash)
    {
        double abFactor = Math.Clamp(org.MembraneBarrierCount / 18.0, 0.35, 1.35);
        double outerHalfThick = Math.Clamp((0.62 + (1.85 * integrity)) * (0.82 + (0.22 * abFactor)), 0.45, 2.8);
        int outerAlpha = Math.Clamp((int)Math.Round((64 + (132 * integrity)) * vig * intensity), 30, 198);
        bool fragile = integrity < 0.65;
        bool veryFragile = integrity < 0.42;

        for (int i = 0; i < vertexCount; i++)
        {
            int next = (i + 1) % vertexCount;
            double x0 = _polyX[i];
            double y0 = _polyY[i];
            double x1 = _polyX[next];
            double y1 = _polyY[next];

            if (fragile)
            {
                uint segHash = MixHash((uint)(orgHash + (i * 37)));
                double keepProb = 0.32 + (0.68 * integrity);
                double roll = (segHash & 255) / 255.0;
                if (roll > keepProb)
                {
                    if (!veryFragile)
                    {
                        PixelCanvasPrimitives.DrawLineAaPremul(pixels, size, size, x0, y0, x1, y1, memR, memG, memB, outerAlpha >> 2);
                    }

                    continue;
                }

                double segScale = veryFragile ? 0.55 + (0.35 * ((segHash >> 8) & 15) / 15.0) : 0.78;
                int segAlpha = (int)(outerAlpha * (0.65 + (0.35 * integrity)));
                double mx = x0 + ((x1 - x0) * segScale);
                double my = y0 + ((y1 - y0) * segScale);
                PixelCanvasPrimitives.DrawThickSegmentButtCapPremul(pixels, size, size, x0, y0, mx, my, outerHalfThick * 0.85, memR, memG, memB, segAlpha);
            }
            else
            {
                double shimmer = 0.90 + (0.10 * ColorPaletteMath.FastSinTurns((double)i / vertexCount * 2.0));
                PixelCanvasPrimitives.DrawThickSegmentButtCapPremul(pixels, size, size, x0, y0, x1, y1, outerHalfThick, memR, memG, memB, (int)(outerAlpha * shimmer));
            }
        }

        if (radius >= 20.0 && integrity >= 0.48)
        {
            double innerScale = 0.90;
            int innerAlpha = Math.Clamp((int)Math.Round(outerAlpha * 0.34 * integrity), 12, 68);
            for (int i = 0; i < vertexCount; i++)
            {
                int next = (i + 1) % vertexCount;
                double ix0 = cx + ((_polyX[i] - cx) * innerScale);
                double iy0 = cy + ((_polyY[i] - cy) * innerScale);
                double ix1 = cx + ((_polyX[next] - cx) * innerScale);
                double iy1 = cy + ((_polyY[next] - cy) * innerScale);
                PixelCanvasPrimitives.DrawLineAaPremul(pixels, size, size, ix0, iy0, ix1, iy1, secR, secG, secB, innerAlpha);
            }
        }
    }

    private void RenderIntracellularWasteSpecks(
        Span<uint> pixels,
        OrganismState org,
        double cx,
        double cy,
        double radius,
        double phase,
        double vig,
        double intensity)
    {
        if (radius < 16.0)
        {
            return;
        }

        int dm = Math.Max(0, org.InternalPool.DamagedMolecule);
        int sec = Math.Max(0, org.InternalPool.SpentEnergyCarrier);
        if (dm == 0 && sec == 0)
        {
            return;
        }

        int orgHash = ColorPaletteMath.StableHash(org.OrganismId);
        if (dm > 0)
        {
            int count = Math.Clamp(1 + (int)(Math.Sqrt(dm) * 0.9), 1, 8);
            int alpha = Math.Clamp((int)Math.Round((28 + Math.Min(36, dm * 2.2)) * vig * intensity), 14, 62);
            for (int i = 0; i < count; i++)
            {
                uint h = MixHash((uint)(orgHash + (i * 79) + 11));
                double angleTurns = ((h & 255) / 256.0) + (phase * 0.04);
                double dist = (0.28 + (0.50 * (((h >> 8) & 255) / 255.0))) * radius;
                double sx = cx + (ColorPaletteMath.FastCosTurns(angleTurns) * dist);
                double sy = cy + (ColorPaletteMath.FastSinTurns(angleTurns) * dist);
                PixelCanvasPrimitives.FillMicroSpeckBlended(pixels, _width, _height, sx, sy, DmR, DmG, DmB, alpha, false);
            }
        }

        if (sec > 0)
        {
            int count = Math.Clamp(1 + (int)(Math.Sqrt(sec) * 0.85), 1, 7);
            int alpha = Math.Clamp((int)Math.Round((24 + Math.Min(32, sec * 2.0)) * vig * intensity), 12, 54);
            for (int i = 0; i < count; i++)
            {
                uint h = MixHash((uint)(orgHash + (i * 103) + 47));
                double angleTurns = ((h & 255) / 256.0) - (phase * 0.05);
                double dist = (0.24 + (0.54 * (((h >> 8) & 255) / 255.0))) * radius;
                double sx = cx + (ColorPaletteMath.FastCosTurns(angleTurns) * dist);
                double sy = cy + (ColorPaletteMath.FastSinTurns(angleTurns) * dist);
                PixelCanvasPrimitives.FillMicroSpeckBlended(pixels, _width, _height, sx, sy, SecR, SecG, SecB, alpha, false);
            }
        }
    }

    private void RenderRoleDrivenMacromoleculesPremul(
        Span<uint> pixels,
        int size,
        FloatingEntity entity,
        double cx,
        double cy,
        double radius,
        int macroCount,
        double hueShift,
        double motifSat,
        double vig,
        double intensity,
        int orgHash,
        int memR,
        int memG,
        int memB,
        int pr,
        int pg,
        int pb,
        int sr,
        int sg,
        int sb)
    {
        entity.TransportCount = 0;

        if (macroCount <= 0)
        {
            PixelCanvasPrimitives.FillRadialGlowPremul(pixels, size, size, cx, cy, radius * 0.42, pr, pg, pb, Math.Clamp((int)(64 * vig * intensity), 16, 78));
            return;
        }

        int membraneTotal = 0;
        int catalyticTotal = 0;
        int replicationTotal = 0;
        int otherTotal = 0;
        for (int i = 0; i < macroCount; i++)
        {
            var prof = _macroSlots[i].Profile;
            if (prof.HasMembraneRole) membraneTotal++;
            else if (prof.HasCatalyticRole) catalyticTotal++;
            else if (prof.HasReplicationRole) replicationTotal++;
            else otherTotal++;
        }

        int memIdx = 0;
        int catIdx = 0;
        int repIdx = 0;
        int othIdx = 0;
        double hashTurns = (orgHash & 255) / 256.0;

        for (int i = 0; i < macroCount; i++)
        {
            MacroSlot slot = _macroSlots[i];
            MacromoleculeMatrix mat = slot.Matrix;
            MacromoleculeProfile prof = slot.Profile;

            double mx;
            double my;
            double angleTurns;
            double baseSize;

            if (prof.HasMembraneRole)
            {
                double baseAngle = (double)memIdx / Math.Max(1, membraneTotal);
                angleTurns = baseAngle + hashTurns;
                memIdx++;
                double anchorR = radius * 0.91;
                mx = cx + (ColorPaletteMath.FastCosTurns(angleTurns) * anchorR);
                my = cy + (ColorPaletteMath.FastSinTurns(angleTurns) * anchorR);
                baseSize = Math.Clamp(radius * 0.22, 4.5, 16.0);

                if (prof.HasActiveTransportDrive && entity.TransportCount < FloatingEntity.MaxTransports)
                {
                    int tc = entity.TransportCount++;
                    entity.TransportAngleBase[tc] = baseAngle;
                    entity.TransportEcEff[tc] = prof.EcEfficiencyBonus;
                    entity.TransportSlotIdx[tc] = i;
                }

                PixelCanvasPrimitives.FillRadialGlowPremul(pixels, size, size, mx, my, baseSize * 1.45, memR, memG, memB, Math.Clamp((int)(46 * vig * intensity), 14, 58));
                DrawRoundedMacromoleculeClusterPremul(pixels, size, mat, mx, my, baseSize, hueShift, motifSat, vig, intensity, memR, memG, memB);
            }
            else if (prof.HasCatalyticRole)
            {
                double coreR = catalyticTotal <= 1 ? 0.0 : radius * 0.30;
                angleTurns = ((double)catIdx / Math.Max(1, catalyticTotal)) + hashTurns;
                catIdx++;
                mx = cx + (ColorPaletteMath.FastCosTurns(angleTurns) * coreR);
                my = cy + (ColorPaletteMath.FastSinTurns(angleTurns) * coreR);
                baseSize = Math.Clamp(radius * 0.25, 5.2, 18.0);

                ColorPaletteMath.GetChannelPatchRgb((int)FunctionalMoleculeKind.CatalyticResidue, hueShift * 0.4, 0.52, 1.48, out int cr, out int cg, out int cb);
                int haloAlpha = Math.Clamp((int)Math.Round((48 + (28 * Math.Clamp(prof.EcEfficiencyBonus, 0.0, 1.0))) * vig * intensity), 16, 82);
                PixelCanvasPrimitives.FillRadialGlowPremul(pixels, size, size, mx, my, baseSize * 1.95, cr, cg, cb, haloAlpha);
                DrawRoundedMacromoleculeClusterPremul(pixels, size, mat, mx, my, baseSize, hueShift, motifSat, vig, intensity, cr, cg, cb);
            }
            else if (prof.HasReplicationRole)
            {
                double orbitR = radius * 0.46;
                angleTurns = ((double)repIdx / Math.Max(1, replicationTotal)) + hashTurns + 0.125;
                repIdx++;
                mx = cx + (ColorPaletteMath.FastCosTurns(angleTurns) * orbitR);
                my = cy + (ColorPaletteMath.FastSinTurns(angleTurns) * orbitR);
                baseSize = Math.Clamp(radius * 0.20, 4.0, 15.0);

                double perpX = -ColorPaletteMath.FastSinTurns(angleTurns) * (baseSize * 0.72);
                double perpY = ColorPaletteMath.FastCosTurns(angleTurns) * (baseSize * 0.72);
                ColorPaletteMath.GetChannelPatchRgb((int)FunctionalMoleculeKind.TemplateMonomer, hueShift * 0.4, 0.46, 1.38, out int tr, out int tg, out int tb);

                PixelCanvasPrimitives.DrawLineAaPremul(pixels, size, size, mx - perpX, my - perpY, mx + perpX, my + perpY, tr, tg, tb, Math.Clamp((int)(72 * vig * intensity), 18, 84));
                PixelCanvasPrimitives.FillRadialGlowPremul(pixels, size, size, mx, my, baseSize * 1.6, tr, tg, tb, Math.Clamp((int)(34 * vig * intensity), 10, 44));
                DrawRoundedMacromoleculeClusterPremul(pixels, size, mat, mx - perpX, my - perpY, baseSize * 0.78, hueShift, motifSat, vig, intensity, tr, tg, tb);
                DrawRoundedMacromoleculeClusterPremul(pixels, size, mat, mx + perpX, my + perpY, baseSize * 0.78, hueShift, motifSat, vig, intensity, tr, tg, tb);
            }
            else
            {
                double orbitR = radius * 0.56;
                angleTurns = ((double)othIdx / Math.Max(1, otherTotal)) + hashTurns + 0.37;
                othIdx++;
                mx = cx + (ColorPaletteMath.FastCosTurns(angleTurns) * orbitR);
                my = cy + (ColorPaletteMath.FastSinTurns(angleTurns) * orbitR);
                baseSize = Math.Clamp(radius * 0.19, 4.0, 14.0);

                PixelCanvasPrimitives.FillRadialGlowPremul(pixels, size, size, mx, my, baseSize * 1.35, sr, sg, sb, Math.Clamp((int)(28 * vig * intensity), 8, 38));
                DrawRoundedMacromoleculeClusterPremul(pixels, size, mat, mx, my, baseSize, hueShift, motifSat, vig, intensity, pr, pg, pb);
            }
        }
    }

    private static void DrawRoundedMacromoleculeClusterPremul(
        Span<uint> pixels,
        int size,
        MacromoleculeMatrix matrix,
        double cx,
        double cy,
        double halfExtent,
        double hueShift,
        double motifSat,
        double vig,
        double intensity,
        int tintR,
        int tintG,
        int tintB)
    {
        if (halfExtent < 3.0)
        {
            PixelCanvasPrimitives.FillDiscPremul(pixels, size, size, cx, cy, Math.Max(1.6, halfExtent), tintR, tintG, tintB, Math.Clamp((int)(145 * vig * intensity), 40, 180));
            return;
        }

        int mRows = matrix.Rows;
        int mCols = matrix.Columns;
        double fullSpan = halfExtent * 2.0;
        double gap = fullSpan / Math.Max(mRows, mCols) >= 5.0 ? 1.0 : 0.4;
        double cellW = (fullSpan - ((mCols - 1) * gap)) / mCols;
        double cellH = (fullSpan - ((mRows - 1) * gap)) / mRows;
        double cellSize = Math.Max(1.2, Math.Min(cellW, cellH));
        double totalW = (mCols * cellSize) + ((mCols - 1) * gap);
        double totalH = (mRows * cellSize) + ((mRows - 1) * gap);

        PixelCanvasPrimitives.FillRoundedRectPremul(
            pixels,
            size,
            size,
            cx,
            cy,
            (totalW * 0.5) + 1.8,
            (totalH * 0.5) + 1.8,
            Math.Min(4.5, halfExtent * 0.5),
            tintR / 4,
            tintG / 4,
            tintB / 4,
            Math.Clamp((int)Math.Round(72 * vig * intensity), 24, 92));

        double startX = cx - (totalW * 0.5) + (cellSize * 0.5);
        double startY = cy - (totalH * 0.5) + (cellSize * 0.5);
        double cellHalf = cellSize * 0.5;
        double cornerRad = Math.Min(cellHalf * 0.72, 3.2);
        int cellAlpha = Math.Clamp((int)Math.Round((146 + (42 * intensity)) * vig), 82, 198);

        for (int r = 0; r < mRows; r++)
        {
            double py = startY + (r * (cellSize + gap));
            for (int c = 0; c < mCols; c++)
            {
                int kind = (int)matrix.GetCell(r, c);
                if (kind == 0)
                {
                    continue;
                }

                double px = startX + (c * (cellSize + gap));
                double shimmer = 0.08 * ColorPaletteMath.FastSinTurns((r * 0.17) + (c * 0.23));
                double bright = (1.38 + shimmer) * (0.76 + (0.34 * intensity));
                ColorPaletteMath.GetChannelPatchRgb(kind, hueShift * 0.35, motifSat + 0.14, bright, out int cr, out int cg, out int cb);
                PixelCanvasPrimitives.FillRoundedRectPremul(pixels, size, size, px, py, cellHalf, cellHalf, cornerRad, cr, cg, cb, cellAlpha);
            }
        }
    }

    private int CollectMacromolecules(OrganismState org, out double sumEcEff, out double sumEcErr, out int signature)
    {
        sumEcEff = 0.0;
        sumEcErr = 0.0;
        int count = 0;
        int sig = 17;

        if (org.Macromolecules is { Count: > 0 } macros)
        {
            for (int i = 0; i < macros.Count && count < MaxMatricesPerOrganism; i++)
            {
                var mat = macros[i];
                if (mat is null || mat.Rows <= 0 || mat.Columns <= 0 || mat.Cells.Length < mat.Rows * mat.Columns)
                {
                    continue;
                }

                var info = GetOrEvaluateMacro(mat);
                _macroSlots[count++] = new MacroSlot(mat, info.Profile);
                sumEcEff += info.Profile.EcEfficiencyBonus;
                sumEcErr += info.Profile.EcErrorRateBonus;

                unchecked
                {
                    sig = (sig * 31) + (mat.Rows * 17) + mat.Columns;
                    sig = (sig * 31) + info.CellHash;
                }
            }
        }

        signature = sig;
        return count;
    }

    private CachedMacroInfo GetOrEvaluateMacro(MacromoleculeMatrix matrix)
    {
        if (_macroCache.TryGetValue(matrix, out var cached))
        {
            return cached;
        }

        if (_macroCache.Count >= MaxProfileCacheEntries)
        {
            _macroCache.Clear();
        }

        var profile = _chemistry.EvaluateMacromolecule(matrix);
        int cellHash = 23;
        unchecked
        {
            var cells = matrix.Cells;
            for (int i = 0; i < cells.Length; i++)
            {
                cellHash = (cellHash * 31) + (int)cells[i];
            }
        }

        var entry = new CachedMacroInfo(profile, cellHash);
        _macroCache[matrix] = entry;
        return entry;
    }

    private static uint MixHash(uint x)
    {
        unchecked
        {
            x ^= x >> 16;
            x *= 0x7FEB352Du;
            x ^= x >> 15;
            x *= 0x846CA68Bu;
            x ^= x >> 16;
            return x;
        }
    }

    private readonly record struct MacroSlot(MacromoleculeMatrix Matrix, MacromoleculeProfile Profile);
    private sealed record CachedMacroInfo(MacromoleculeProfile Profile, int CellHash);
}
