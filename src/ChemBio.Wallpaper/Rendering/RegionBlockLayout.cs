using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Rendering;

/// <summary>
/// Manages the continuous local microscope viewport <c>[ViewX0, ViewX1) × [ViewY0, ViewY1)</c>
/// over the real <c>GridWidth × GridHeight</c> simulation map (E14):
///  - Preserves exact display aspect ratio (16:9 or ultrawide <c>aspect >= 2.5</c>).
///  - Sizes the continuous window from real effective ecological density so it naturally captures
///    ~24-30 real organisms (1080p) or ~32-40 (ultrawide), with smooth hysteresis to prevent zoom jitter.
///  - Anchors on the richest hotspot at cold start and only pans slowly when the field turns sparse.
///  - Assigns visual display tiers (global Tier-0 cap &lt;= 4 at 1080p, &lt;= 6 ultrawide) strictly by
///    real 3-tier organism complexity and energy — never by representative sampling.
/// </summary>
internal sealed class RegionBlockLayout
{
    public const int MaxRegions = 48;
    public const int MaxRenderedOrganisms = 44;
    public const float ExitHysteresisMargin = 0.25f;

    private const float ZoomHysteresisDelaySec = 1.15f;
    private const float PanSparseDelaySec = 2.4f;
    private const float MaxZoomSpeedUnitsPerSec = 1.65f;
    private const float MaxPanSpeedUnitsPerSec = 1.35f;

    public int Cols { get; private set; } = 8;
    public int Rows { get; private set; } = 4;
    public int MaxGlobalTier0 { get; private set; } = 4;

    public int GridWidth { get; private set; } = 28;
    public int GridHeight { get; private set; } = 16;
    public float ViewX0 { get; private set; }
    public float ViewY0 { get; private set; }
    public float ViewX1 { get; private set; } = 28f;
    public float ViewY1 { get; private set; } = 16f;
    public float ViewWidth => MathF.Max(0.5f, ViewX1 - ViewX0);
    public float ViewHeight => MathF.Max(0.5f, ViewY1 - ViewY0);
    public float CenterX => (ViewX0 + ViewX1) * 0.5f;
    public float CenterY => (ViewY0 + ViewY1) * 0.5f;

    public float EffectiveAvgDensity { get; private set; } = 1f;
    public int LastRealInViewportCount { get; private set; }
    public int LastTargetBandLow { get; private set; } = 24;
    public int LastTargetBandHigh { get; private set; } = 30;
    public bool HasInitializedViewport => _initialized;

    private bool _initialized;
    private int _lastGridW;
    private int _lastGridH;
    private float _lastAspect;
    private float _smoothedViewW;
    private float _targetViewW;
    private float _smoothedCenterX;
    private float _smoothedCenterY;
    private float _panTargetX;
    private float _panTargetY;
    private float _outOfBandTimerSec;
    private float _sparseTimerSec;

    private readonly HashSet<string> _speciesScratch = new(32, StringComparer.Ordinal);
    private readonly Dictionary<int, int> _cellCountsScratch = new(256);

    public static (int Cols, int Rows) ComputeGridDimensions(int w, int h)
    {
        float refDim = MathF.Min(w, h);
        if (refDim < 320f) return (3, 2);
        float aspect = w / (float)Math.Max(1, h);
        if (aspect >= 2.5f) return (12, 3);
        return (8, 4);
    }

    public static int ComputeMaxTier0Cells(int w, int h)
    {
        float aspect = w / (float)Math.Max(1, h);
        return aspect >= 2.5f ? 6 : 4;
    }

    public static (int TargetCenter, int BandLow, int BandHigh, int HystLow, int HystHigh, int SparseThreshold)
        ComputeTargetBand(int w, int h)
    {
        float aspect = w / (float)Math.Max(1, h);
        if (aspect >= 2.5f)
        {
            return (36, 32, 40, 30, 42, 13);
        }

        float areaScale = MathF.Sqrt((w * (float)h) / (1920f * 1080f));
        if (areaScale >= 0.85f)
        {
            return (27, 24, 30, 22, 32, 10);
        }

        float clampedScale = Math.Clamp(areaScale, 0.45f, 1.0f);
        int center = Math.Clamp((int)MathF.Round(27f * clampedScale), 10, 27);
        int low = Math.Max(6, center - 3);
        int high = Math.Min(MaxRenderedOrganisms - 2, center + 3);
        int sparse = Math.Max(3, low / 2);
        return (center, low, high, Math.Max(5, low - 2), Math.Min(MaxRenderedOrganisms, high + 2), sparse);
    }

    public static float ComputeTierRadius(float refDim, int w, int h, int tier, int tierRank, uint idHash)
    {
        float jitter = HashToUnitFloat(idHash, 37);
        float maxFit = MathF.Min(w, h) * 0.14f;
        float r = tier switch
        {
            // Hero focal cells (~72-96 px at 1080p, strictly capped globally to 4 / 6)
            0 => tierRank == 0
                ? refDim * (0.072f + (jitter * 0.010f))
                : refDim * (0.058f + (jitter * 0.011f)),
            // Mid cells (~44-58 px at 1080p)
            1 => refDim * (0.041f + (jitter * 0.012f)),
            // Distant small drifting floaters (~26-38 px at 1080p)
            _ => refDim * (0.025f + (jitter * 0.011f))
        };
        return Math.Clamp(r, Math.Min(12f, maxFit), maxFit);
    }

    /// <summary>
    /// Computes biological complexity from the 3-tier, 10-column schema (macromolecules, physical AB membrane,
    /// energy reserve, boundary integrity).
    /// </summary>
    public static float ComputeOrganismComplexity(OrganismState org)
    {
        float score = 0f;
        var macros = org.Macromolecules;
        int macroCount = macros.Count;
        score += macroCount * 4.2f;

        for (int i = 0; i < macroCount; i++)
        {
            var mat = macros[i];
            if (mat is not null)
            {
                score += (mat.Rows * mat.Columns) * 0.40f;
            }
        }

        if (org.MembraneBarrierCount > 0)
        {
            score += MathF.Min(org.MembraneBarrierCount, 48) * 0.10f;
        }

        double energy = double.IsFinite(org.EnergyReserve) ? org.EnergyReserve : 0.0;
        score += (float)Math.Clamp(energy, 0.0, 80.0) * 0.06f;
        score += (float)Math.Clamp(ColorPaletteMath.SanitizeFinite(org.BoundaryIntegrity, 0.5), 0.0, 1.0) * 2.5f;
        return score;
    }

    public void Resize(int w, int h)
    {
        (Cols, Rows) = ComputeGridDimensions(w, h);
        MaxGlobalTier0 = ComputeMaxTier0Cells(w, h);
        var band = ComputeTargetBand(w, h);
        LastTargetBandLow = band.BandLow;
        LastTargetBandHigh = band.BandHigh;
    }

    public void ResetCamera()
    {
        _initialized = false;
        _outOfBandTimerSec = 0f;
        _sparseTimerSec = 0f;
    }

    public float ProjectX(double gridX, int screenW)
    {
        if (!double.IsFinite(gridX)) return screenW * 0.5f;
        float vw = MathF.Max(1e-3f, ViewX1 - ViewX0);
        return (float)(((gridX - ViewX0) / vw) * screenW);
    }

    public float ProjectY(double gridY, int screenH)
    {
        if (!double.IsFinite(gridY)) return screenH * 0.5f;
        float vh = MathF.Max(1e-3f, ViewY1 - ViewY0);
        return (float)(((gridY - ViewY0) / vh) * screenH);
    }

    public bool IsInsideViewport(double gridX, double gridY, float padX = 0f, float padY = 0f)
    {
        return double.IsFinite(gridX) && double.IsFinite(gridY)
            && gridX >= ViewX0 - padX && gridX < ViewX1 + padX
            && gridY >= ViewY0 - padY && gridY < ViewY1 + padY;
    }

    public bool IsInsideViewportForExit(double gridX, double gridY, float margin = ExitHysteresisMargin)
    {
        return IsInsideViewport(gridX, gridY, margin, margin);
    }

    /// <summary>
    /// Updates the continuous rectangular microscope viewport over the real simulation grid.
    /// Cold start locks directly onto the highest-density, most species-rich region sized so the
    /// real count lands in [bandLow, bandHigh]. Subsequent frames hold rock-steady unless hysteresis
    /// thresholds are persistently crossed.
    /// </summary>
    public void UpdateViewport(
        IReadOnlyList<OrganismState> aliveOrgs,
        int gridW,
        int gridH,
        int screenW,
        int screenH,
        float dt)
    {
        int gw = Math.Max(1, gridW);
        int gh = Math.Max(1, gridH);
        GridWidth = gw;
        GridHeight = gh;

        float aspect = Math.Clamp(screenW / (float)Math.Max(1, screenH), 0.5f, 4.5f);
        MaxGlobalTier0 = ComputeMaxTier0Cells(screenW, screenH);
        var (targetCenter, bandLow, bandHigh, hystLow, hystHigh, sparseThreshold) = ComputeTargetBand(screenW, screenH);
        LastTargetBandLow = bandLow;
        LastTargetBandHigh = bandHigh;

        float maxViewW = MathF.Min(gw, gh * aspect);
        float maxViewH = maxViewW / aspect;
        float minViewH = MathF.Min(
            maxViewH,
            aspect >= 2.5f ? MathF.Max(2.2f, gh * 0.13f) : MathF.Max(3.2f, gh * 0.20f));
        float minViewW = MathF.Min(maxViewW, MathF.Max(minViewH * aspect, 4.5f));
        if (minViewW > maxViewW) minViewW = maxViewW;

        bool aspectChanged = _initialized && MathF.Abs(aspect - _lastAspect) > 0.08f;
        bool gridChanged = !_initialized || gw != _lastGridW || gh != _lastGridH;

        float globalDensity = ComputeOccupiedDensity(aliveOrgs, gw, gh);
        if (aliveOrgs.Count == 0)
        {
            if (gridChanged || aspectChanged)
            {
                ApplyClampedBounds(gw * 0.5f, gh * 0.5f, maxViewW, aspect, gw, gh);
                _smoothedViewW = maxViewW;
                _targetViewW = maxViewW;
                _smoothedCenterX = CenterX;
                _smoothedCenterY = CenterY;
                _panTargetX = CenterX;
                _panTargetY = CenterY;
                _lastGridW = gw;
                _lastGridH = gh;
                _lastAspect = aspect;
                _initialized = true;
            }

            LastRealInViewportCount = 0;
            EffectiveAvgDensity = 0f;
            return;
        }

        if (gridChanged || aspectChanged)
        {
            InitializeOnBestHotspot(aliveOrgs, gw, gh, aspect, minViewW, maxViewW, targetCenter, bandLow, bandHigh, globalDensity);
            _lastGridW = gw;
            _lastGridH = gh;
            _lastAspect = aspect;
            _initialized = true;
            _outOfBandTimerSec = 0f;
            _sparseTimerSec = 0f;
            return;
        }

        int inCount = CountInRect(aliveOrgs, ViewX0, ViewY0, ViewX1, ViewY1);
        LastRealInViewportCount = inCount;

        float currentArea = MathF.Max(1f, ViewWidth * ViewHeight);
        float localDensity = inCount / currentArea;
        EffectiveAvgDensity = inCount > 0 ? localDensity : globalDensity;

        // 1. Smooth zoom hysteresis (avoid per-frame pumping)
        bool needZoomIn = inCount > hystHigh && _smoothedViewW > minViewW + 0.05f;
        bool needZoomOut = inCount < hystLow && _smoothedViewW < maxViewW - 0.05f && aliveOrgs.Count > inCount;
        if (needZoomIn || needZoomOut)
        {
            _outOfBandTimerSec += MathF.Max(0f, dt);
            if (_outOfBandTimerSec >= ZoomHysteresisDelaySec)
            {
                float ratio = inCount > 0 ? MathF.Sqrt(targetCenter / (float)inCount) : 1.35f;
                float desired = Math.Clamp(_smoothedViewW * Math.Clamp(ratio, 0.72f, 1.45f), minViewW, maxViewW);
                _targetViewW = desired;
            }
        }
        else
        {
            _outOfBandTimerSec = MathF.Max(0f, _outOfBandTimerSec - (MathF.Max(0f, dt) * 2f));
            _targetViewW = _smoothedViewW;
        }

        if (dt > 0f && MathF.Abs(_targetViewW - _smoothedViewW) > 0.005f)
        {
            float alpha = 1f - MathF.Exp(-dt * 0.65f);
            float step = (_targetViewW - _smoothedViewW) * alpha;
            float maxStep = MaxZoomSpeedUnitsPerSec * dt;
            _smoothedViewW += Math.Clamp(step, -maxStep, maxStep);
            _smoothedViewW = Math.Clamp(_smoothedViewW, minViewW, maxViewW);
        }

        // 2. Smooth slow pan ONLY when viewport stays sparse / nearly empty for a sustained period
        bool isSparse = inCount <= sparseThreshold && aliveOrgs.Count > inCount + 3;
        if (isSparse)
        {
            _sparseTimerSec += MathF.Max(0f, dt);
            if (_sparseTimerSec >= PanSparseDelaySec)
            {
                float probeH = _smoothedViewW / aspect;
                var (bestCx, bestCy) = FindHotspotCenter(
                    aliveOrgs, gw, gh, _smoothedViewW, probeH,
                    preferNearX: _smoothedCenterX, preferNearY: _smoothedCenterY, distanceWeight: 0.45f);
                _panTargetX = bestCx;
                _panTargetY = bestCy;
            }
        }
        else
        {
            _sparseTimerSec = MathF.Max(0f, _sparseTimerSec - (MathF.Max(0f, dt) * 2f));
            _panTargetX = _smoothedCenterX;
            _panTargetY = _smoothedCenterY;
        }

        if (dt > 0f)
        {
            float pdx = _panTargetX - _smoothedCenterX;
            float pdy = _panTargetY - _smoothedCenterY;
            float pDist = MathF.Sqrt((pdx * pdx) + (pdy * pdy));
            if (pDist > 0.005f)
            {
                float pAlpha = 1f - MathF.Exp(-dt * 0.45f);
                float move = Math.Min(pDist * pAlpha, MaxPanSpeedUnitsPerSec * dt);
                _smoothedCenterX += (pdx / pDist) * move;
                _smoothedCenterY += (pdy / pDist) * move;
            }
        }

        ApplyClampedBounds(_smoothedCenterX, _smoothedCenterY, _smoothedViewW, aspect, gw, gh);
        _smoothedCenterX = CenterX;
        _smoothedCenterY = CenterY;
    }

    private void InitializeOnBestHotspot(
        IReadOnlyList<OrganismState> aliveOrgs,
        int gw,
        int gh,
        float aspect,
        float minViewW,
        float maxViewW,
        int targetCenter,
        int bandLow,
        int bandHigh,
        float globalDensity)
    {
        float initialArea = targetCenter / MathF.Max(0.15f, globalDensity);
        float initW = Math.Clamp(MathF.Sqrt(initialArea * aspect), minViewW, maxViewW);
        float initH = initW / aspect;

        var (bestCx, bestCy) = FindHotspotCenter(
            aliveOrgs, gw, gh, initW, initH,
            preferNearX: gw * 0.5f, preferNearY: gh * 0.5f, distanceWeight: 0f);

        // Quick refinement pass (<= 10 iterations) so cold start lands squarely in [bandLow, bandHigh]
        for (int iter = 0; iter < 10; iter++)
        {
            ApplyClampedBounds(bestCx, bestCy, initW, aspect, gw, gh);
            int c = CountInRect(aliveOrgs, ViewX0, ViewY0, ViewX1, ViewY1);
            if (c >= bandLow && c <= bandHigh)
            {
                break;
            }

            if (c > bandHigh && initW > minViewW + 0.05f)
            {
                float ratio = MathF.Sqrt(targetCenter / (float)c);
                float nextW = Math.Clamp(initW * Math.Clamp(ratio, 0.55f, 0.94f), minViewW, maxViewW);
                if (MathF.Abs(nextW - initW) < 0.02f) break;
                initW = nextW;
            }
            else if (c < bandLow && initW < maxViewW - 0.05f && aliveOrgs.Count > c)
            {
                float ratio = c > 0 ? MathF.Sqrt(targetCenter / (float)c) : 1.38f;
                float nextW = Math.Clamp(initW * Math.Clamp(ratio, 1.08f, 1.65f), minViewW, maxViewW);
                if (MathF.Abs(nextW - initW) < 0.02f) break;
                initW = nextW;
            }
            else
            {
                break;
            }

            (bestCx, bestCy) = FindHotspotCenter(
                aliveOrgs, gw, gh, initW, initW / aspect,
                preferNearX: bestCx, preferNearY: bestCy, distanceWeight: 0.05f);
        }

        ApplyClampedBounds(bestCx, bestCy, initW, aspect, gw, gh);
        _smoothedViewW = ViewWidth;
        _targetViewW = ViewWidth;
        _smoothedCenterX = CenterX;
        _smoothedCenterY = CenterY;
        _panTargetX = CenterX;
        _panTargetY = CenterY;

        int finalCount = CountInRect(aliveOrgs, ViewX0, ViewY0, ViewX1, ViewY1);
        LastRealInViewportCount = finalCount;
        EffectiveAvgDensity = finalCount > 0 ? finalCount / MathF.Max(1f, ViewWidth * ViewHeight) : globalDensity;
    }

    private (float BestX, float BestY) FindHotspotCenter(
        IReadOnlyList<OrganismState> aliveOrgs,
        int gw,
        int gh,
        float viewW,
        float viewH,
        float preferNearX,
        float preferNearY,
        float distanceWeight)
    {
        float halfW = viewW * 0.5f;
        float halfH = viewH * 0.5f;
        float minCx = halfW;
        float maxCx = MathF.Max(halfW, gw - halfW);
        float minCy = halfH;
        float maxCy = MathF.Max(halfH, gh - halfH);

        if (maxCx - minCx < 0.05f && maxCy - minCy < 0.05f)
        {
            return (gw * 0.5f, gh * 0.5f);
        }

        int stepsX = Math.Clamp((int)MathF.Ceiling((maxCx - minCx) * 0.85f) + 1, 2, 11);
        int stepsY = Math.Clamp((int)MathF.Ceiling((maxCy - minCy) * 0.85f) + 1, 2, 8);

        float bestScore = float.NegativeInfinity;
        float bestX = Math.Clamp(preferNearX, minCx, maxCx);
        float bestY = Math.Clamp(preferNearY, minCy, maxCy);

        for (int sy = 0; sy < stepsY; sy++)
        {
            float ccy = stepsY == 1 ? minCy : minCy + ((maxCy - minCy) * (sy / (float)(stepsY - 1)));
            float y0 = ccy - halfH;
            float y1 = ccy + halfH;

            for (int sx = 0; sx < stepsX; sx++)
            {
                float ccx = stepsX == 1 ? minCx : minCx + ((maxCx - minCx) * (sx / (float)(stepsX - 1)));
                float x0 = ccx - halfW;
                float x1 = ccx + halfW;

                int count = 0;
                float complexitySum = 0f;
                _speciesScratch.Clear();

                for (int i = 0; i < aliveOrgs.Count; i++)
                {
                    var o = aliveOrgs[i];
                    if (o.PositionX >= x0 && o.PositionX < x1 && o.PositionY >= y0 && o.PositionY < y1)
                    {
                        count++;
                        _speciesScratch.Add(o.SpeciesId ?? string.Empty);
                        complexitySum += ComputeOrganismComplexity(o);
                    }
                }

                if (count == 0) continue;

                float score = (MathF.Min(count, 42) * 1.15f) + (_speciesScratch.Count * 6.5f) + (complexitySum * 0.12f);
                if (distanceWeight > 0f)
                {
                    float dx = ccx - preferNearX;
                    float dy = ccy - preferNearY;
                    score -= MathF.Sqrt((dx * dx) + (dy * dy)) * distanceWeight;
                }

                if (score > bestScore)
                {
                    bestScore = score;
                    bestX = ccx;
                    bestY = ccy;
                }
            }
        }

        return (bestX, bestY);
    }

    private float ComputeOccupiedDensity(IReadOnlyList<OrganismState> aliveOrgs, int gw, int gh)
    {
        if (aliveOrgs.Count == 0) return 0f;
        _cellCountsScratch.Clear();
        for (int i = 0; i < aliveOrgs.Count; i++)
        {
            var o = aliveOrgs[i];
            if (!double.IsFinite(o.PositionX) || !double.IsFinite(o.PositionY)) continue;
            int gx = Math.Clamp((int)Math.Floor(o.PositionX), 0, gw - 1);
            int gy = Math.Clamp((int)Math.Floor(o.PositionY), 0, gh - 1);
            int key = (gy * gw) + gx;
            _cellCountsScratch[key] = _cellCountsScratch.TryGetValue(key, out int c) ? c + 1 : 1;
        }

        int occupied = Math.Max(1, _cellCountsScratch.Count);
        float mapArea = MathF.Max(1f, gw * gh);
        float occD = aliveOrgs.Count / (float)occupied;
        float globD = aliveOrgs.Count / mapArea;
        return MathF.Sqrt(occD * globD);
    }

    private static int CountInRect(IReadOnlyList<OrganismState> orgs, float x0, float y0, float x1, float y1)
    {
        int count = 0;
        for (int i = 0; i < orgs.Count; i++)
        {
            var o = orgs[i];
            if (double.IsFinite(o.PositionX) && double.IsFinite(o.PositionY)
                && o.PositionX >= x0 && o.PositionX < x1
                && o.PositionY >= y0 && o.PositionY < y1)
            {
                count++;
            }
        }

        return count;
    }

    private void ApplyClampedBounds(float centerX, float centerY, float viewW, float aspect, int gw, int gh)
    {
        float maxViewW = MathF.Min(gw, gh * aspect);
        float clampedW = Math.Clamp(viewW, Math.Min(4.5f, maxViewW), maxViewW);
        float clampedH = clampedW / aspect;
        if (clampedH > gh)
        {
            clampedH = gh;
            clampedW = MathF.Min(gw, clampedH * aspect);
        }

        float x0 = Math.Clamp(centerX - (clampedW * 0.5f), 0f, MathF.Max(0f, gw - clampedW));
        float y0 = Math.Clamp(centerY - (clampedH * 0.5f), 0f, MathF.Max(0f, gh - clampedH));

        ViewX0 = x0;
        ViewY0 = y0;
        ViewX1 = x0 + clampedW;
        ViewY1 = y0 + clampedH;
    }

    /// <summary>
    /// Assigns visual depth tiers across active (non-retiring) organisms inside the microscope viewport.
    /// Enforces the global Tier-0 cap (&lt;= 4 at 1080p, &lt;= 6 ultrawide) strictly ranked by real
    /// complexity and energy, with small sticky hysteresis so borderline ties do not flicker.
    /// </summary>
    public void AssignTiersForActive(List<FloatingEntity> active, List<int> orderScratch)
    {
        int n = active.Count;
        if (n == 0) return;

        orderScratch.Clear();
        for (int i = 0; i < n; i++)
        {
            orderScratch.Add(i);
        }

        orderScratch.Sort((ia, ib) =>
        {
            var a = active[ia];
            var b = active[ib];
            float sa = a.ComplexityScore + (a.Tier == 0 ? 1.8f : (a.Tier == 1 ? 0.5f : 0f));
            float sb = b.ComplexityScore + (b.Tier == 0 ? 1.8f : (b.Tier == 1 ? 0.5f : 0f));
            int cmp = sb.CompareTo(sa);
            if (cmp != 0) return cmp;
            return a.IdHash.CompareTo(b.IdHash);
        });

        int tier0Cap = n <= 4
            ? Math.Min(1, n)
            : Math.Min(MaxGlobalTier0, Math.Max(2, n / 6));
        int tier1Cap = (int)MathF.Round((n - tier0Cap) * 0.50f);

        for (int rank = 0; rank < n; rank++)
        {
            var e = active[orderScratch[rank]];
            if (rank < tier0Cap)
            {
                e.Tier = 0;
                e.TierRank = rank;
            }
            else if (rank < tier0Cap + tier1Cap)
            {
                e.Tier = 1;
                e.TierRank = rank - tier0Cap;
            }
            else
            {
                e.Tier = 2;
                e.TierRank = rank - tier0Cap - tier1Cap;
            }
        }
    }

    internal static float HashToUnitFloat(uint hash, int salt)
    {
        unchecked
        {
            uint x = hash ^ ((uint)salt * 0x9E3779B9u);
            x ^= x >> 16;
            x *= 0x7FEB352Du;
            x ^= x >> 15;
            x *= 0x846CA68Bu;
            x ^= x >> 16;
            return (x & 0x00FFFFFFu) / (float)0x01000000u;
        }
    }
}
