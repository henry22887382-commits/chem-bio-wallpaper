using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Rendering;

/// <summary>
/// Sprite cache key aligned to the 3-tier, 10-column v15 visual pipeline.
/// </summary>
internal readonly record struct SpriteKey(
    int RadiusBucket,
    int IntegrityBucket,
    int EnergyBucket,
    int BarrierBucket,
    int MacroSignature,
    int HueBucket,
    int IntensityBucket,
    int TierBucket);

/// <summary>
/// Continuous free-floating state + owned v15 cached premultiplied-BGRA32 base sprite.
/// Tracks real simulation coordinates <c>(SimX, SimY)</c> projected linearly from the active microscope viewport.
/// </summary>
internal sealed class FloatingEntity
{
    public const int MaxTransports = 12;

    public string OrganismId = string.Empty;
    public string SpeciesId = string.Empty;
    public uint IdHash;

    // Real simulation coordinates (grid units) & previous-tick coordinates for true displacement vector
    public double SimX;
    public double SimY;
    public double PrevSimX;
    public double PrevSimY;

    // Exact linear projection onto screen pixels (allowed outside [0, w] × [0, h])
    public float TargetX;
    public float TargetY;
    public float CellOffsetX;
    public float CellOffsetY;

    // Continuous rendered position & kinematics (pixels, px/s, radians, rad/s)
    public float X;
    public float Y;
    public float Vx;
    public float Vy;
    public float Rotation;
    public float RotVel;

    // Scale, hierarchy & depth transparency
    public int Tier; // 0 = Hero (capped globally), 1 = Mid, 2 = Distant Small
    public int TierRank;
    public float BaseRadius;
    public float TargetRadius;
    public float DepthAlpha = 1f;
    public float FadeAlpha = 1f;
    public float ComplexityScore;

    // Smoothed physiological visuals (v15)
    public double SmoothEnergy;
    public double SmoothIntegrity = 0.5;
    public double VisualPhase;

    // Drift personality (gentle local ocean-current wobble)
    public float DriftPhase;
    public float HeadingAngle;
    public float TurnRate;
    public float CruiseSpeed;

    // Lookahead predictive animation states (0..1)
    public float AnticipatedLysis;
    public float AnticipatedSplit;
    public float SplitAngle;
    public float AnticipatedEvolve;

    // Real dynamic entry / exit states (E14 & E15)
    public float EntryProgress = 1f;
    public float ExitProgress;
    public bool IsLysisExit;        // true = genuinely dead in simulation -> expand 1.0->1.18, bubbles, fade out
    public bool IsMigratingIn;      // true = swam in from outside viewport -> full size & opacity
    public bool SpawnedFromParent;  // true = mitosis daughter -> pop out from parent & grow 0.42->1.0
    public bool IsSporeEmergence;   // true = spontaneous birth deep inside viewport
    public bool IsWrapExit;         // true = crossed toroidal wrap boundary -> swim off crossed edge cleanly
    public float ExitDirX;
    public float ExitDirY;

    // Lifecycle
    public bool IsRetiring;
    public bool IsActive;
    public OrganismState? LastOrganism;

    // Cached v15 premultiplied BGRA32 sprite (E15: preserved until new sprite finishes baking)
    public uint[] SpritePixels = [];
    public int SpriteSize;
    public int ContentX0;
    public int ContentY0;
    public int ContentX1;
    public int ContentY1;
    public SpriteKey CachedKey;
    public bool HasBakedOnce;
    public bool SpriteDirty = true;
    public double LastSpriteBakeTimeSec = -10.0;

    // Precomputed active transport pulse metadata (zero per-frame matrix traversal)
    public int TransportCount;
    public readonly double[] TransportAngleBase = new double[MaxTransports];
    public readonly double[] TransportEcEff = new double[MaxTransports];
    public readonly int[] TransportSlotIdx = new int[MaxTransports];

    // Per-frame transform cache for exact alignment between sprite blit & dynamic overlays
    public float FrameScale = 1f;
    public float FrameEffOpacity = 1f;
}

/// <summary>
/// Manages real-organism viewport projection (zero representative sampling!), sticky lifecycle tracking,
/// true lookahead-verified lysis vs living border migration, parent-daughter mitosis pop-out with toroidal wrap,
/// gentle local ocean-current drift + anti-overlap, global Tier-0 cap, and cached v15 sprite baking budget.
/// </summary>
internal sealed class DynamicCellMotion
{
    private const int MaxPoolEntities = 96; // headroom for briefly exiting cells alongside <= 44 active
    private const int MaxSpriteRebuildsPerFrame = 2;
    private const int MaxConcurrentRetiringSlow = 12;
    private const float MaxLysisSpeedMultiplier = 1.35f;
    private const float FadeInDurationSec = 1.0f;
    private const float SporeFadeInDurationSec = 1.45f;
    private const float FadeOutDurationSec = 1.5f;
    private const float EntrySwimDurationSec = 1.35f;
    private const float FixedSubStepSec = 1f / 30f;
    private const float SameSpeciesParentMaxDistSqGrid = 3.24f; // 1.8^2
    private const float AnySpeciesParentMaxDistSqGrid = 2.25f;  // 1.5^2

    internal static double ToroidalDelta(double from, double to, int size)
    {
        double d = to - from;
        if (size <= 0 || !double.IsFinite(d)) return d;
        double half = size * 0.5;
        if (d > half) d -= size;
        else if (d < -half) d += size;
        return d;
    }

    private readonly List<FloatingEntity> _entities = new(MaxPoolEntities);
    private readonly List<int> _drawOrder = new(MaxPoolEntities);
    private readonly List<FloatingEntity> _activeScratch = new(RegionBlockLayout.MaxRenderedOrganisms);
    private readonly List<int> _tierOrderScratch = new(RegionBlockLayout.MaxRenderedOrganisms);
    private readonly List<int> _retiringLysisIndices = new(16);
    private readonly List<OrganismState> _aliveList = new(256);
    private readonly List<OrganismState> _candidateList = new(64);
    private readonly Dictionary<string, OrganismState> _aliveById = new(256, StringComparer.Ordinal);
    private readonly Dictionary<string, FloatingEntity> _activeById = new(RegionBlockLayout.MaxRenderedOrganisms, StringComparer.Ordinal);
    private readonly HashSet<string> _prevDisplayAliveIds = new(256, StringComparer.Ordinal);
    private readonly HashSet<string> _renderedIds = new(RegionBlockLayout.MaxRenderedOrganisms, StringComparer.Ordinal);

    private bool _needsInitialRelax = true;
    private bool _hasPhysicsTime;
    private float _physicsTimeSec;
    private long _lastProcessedTick = long.MinValue;
    private int _gridWidth = 28;
    private int _gridHeight = 16;

    // Internal telemetry counters for verification & diagnostics
    public int LivingExitCount { get; private set; }
    public int LysisExitCount { get; private set; }
    public int MigrationInCount { get; private set; }
    public int MitosisSpawnCount { get; private set; }
    public int RealInViewportCount { get; private set; }
    public int ActiveRenderedCount { get; private set; }
    public int Tier0Count { get; private set; }
    public int RetiringLivingCount { get; private set; }
    public int RetiringLysisCount { get; private set; }

    public IReadOnlyList<FloatingEntity> Entities => _entities;

    public void OnResize(int oldW, int oldH, int newW, int newH)
    {
        for (int i = 0; i < _entities.Count; i++)
        {
            var e = _entities[i];
            if (_hasPhysicsTime && oldW >= 40 && oldH >= 40)
            {
                e.X = (e.X / oldW) * newW;
                e.Y = (e.Y / oldH) * newH;
            }

            e.SpriteDirty = true;
        }

        _needsInitialRelax = true;
    }

    public void Clear(Action<uint[]>? returnSprite = null)
    {
        if (returnSprite is not null)
        {
            for (int i = 0; i < _entities.Count; i++)
            {
                var buf = _entities[i].SpritePixels;
                if (buf.Length > 0)
                {
                    returnSprite(buf);
                    _entities[i].SpritePixels = [];
                }
            }
        }

        _entities.Clear();
        _drawOrder.Clear();
        _activeScratch.Clear();
        _tierOrderScratch.Clear();
        _retiringLysisIndices.Clear();
        _aliveList.Clear();
        _candidateList.Clear();
        _aliveById.Clear();
        _activeById.Clear();
        _prevDisplayAliveIds.Clear();
        _renderedIds.Clear();
        _lastProcessedTick = long.MinValue;
        _hasPhysicsTime = false;
        _physicsTimeSec = 0f;
        _needsInitialRelax = true;
        ActiveRenderedCount = 0;
        RealInViewportCount = 0;
        Tier0Count = 0;
        RetiringLivingCount = 0;
        RetiringLysisCount = 0;
    }

    public float ComputeDeltaTime(float timeSec, bool deterministicOverride)
    {
        if (!_hasPhysicsTime)
        {
            _hasPhysicsTime = true;
            _physicsTimeSec = timeSec;
            return 0f;
        }

        if (timeSec < _physicsTimeSec - 1e-4f)
        {
            _physicsTimeSec = timeSec;
            return 0f;
        }

        float dt = timeSec - _physicsTimeSec;
        _physicsTimeSec = timeSec;

        return deterministicOverride
            ? Math.Clamp(dt, 0f, 30f)
            : Math.Clamp(dt, 0f, 0.25f);
    }

    public void UpdateEcosystem(
        WorldRenderSnapshot? snapshot,
        WorldRenderSnapshot? futureSnapshot,
        RegionBlockLayout layout,
        LookaheadSnapshotBuffer lookahead,
        int w,
        int h,
        float dtTotal,
        float timeSec,
        double reactionEase,
        Action<uint[]>? returnSprite = null)
    {
        _aliveById.Clear();
        _aliveList.Clear();
        _activeById.Clear();
        _renderedIds.Clear();
        _candidateList.Clear();

        int gridW = snapshot?.GridWidth > 0 ? snapshot.GridWidth : _gridWidth;
        int gridH = snapshot?.GridHeight > 0 ? snapshot.GridHeight : _gridHeight;
        _gridWidth = gridW;
        _gridHeight = gridH;

        var organisms = snapshot?.Organisms;
        if (organisms is { Count: > 0 })
        {
            for (int i = 0; i < organisms.Count; i++)
            {
                var org = organisms[i];
                if (org is not null && !string.IsNullOrEmpty(org.OrganismId) && _aliveById.TryAdd(org.OrganismId, org))
                {
                    _aliveList.Add(org);
                }
            }
        }

        long snapTick = snapshot?.Tick ?? long.MinValue;
        bool tickAdvanced = snapshot is not null && snapTick != _lastProcessedTick;

        // 1. Update continuous local microscope viewport BEFORE organism matching & backdrop cropping
        layout.UpdateViewport(_aliveList, gridW, gridH, w, h, dtTotal);

        // Lookahead index computed upfront so leaving organisms are accurately classified as living exit vs lysis
        var futureById = lookahead.GetFutureOrganismIndex(snapshot, futureSnapshot);
        var newFutureOrgs = lookahead.GetNewFutureOrganisms(futureSnapshot, _aliveById, futureById is not null);

        bool isColdPopulation = _entities.Count == 0 && _aliveList.Count > 0;
        float cellPxX = w / MathF.Max(1f, layout.ViewWidth);
        float cellPxY = h / MathF.Max(1f, layout.ViewHeight);
        float avgCellPx = (cellPxX + cellPxY) * 0.5f;
        double statLerp = dtTotal <= 0f ? 0.0 : 1.0 - Math.Exp(-dtTotal * 3.2);

        // 2. Track existing entities: keep ALL living in-viewport organisms sticky (no representative swapping!)
        int activeCount = 0;
        for (int i = 0; i < _entities.Count; i++)
        {
            var e = _entities[i];
            if (e.IsRetiring && e.IsWrapExit)
            {
                continue;
            }

            bool aliveNow = _aliveById.TryGetValue(e.OrganismId, out var living);

            if (!aliveNow)
            {
                if (e.IsRetiring && !e.IsLysisExit)
                {
                    // Avoid turning an already-emigrating living exit into premature lysis unless still deep inside
                    bool stillDeepInside = e.X >= w * 0.08f && e.X <= w * 0.92f
                                        && e.Y >= h * 0.08f && e.Y <= h * 0.92f;
                    bool absentInFuture = futureById is null || !futureById.ContainsKey(e.OrganismId);
                    if (stillDeepInside && absentInFuture)
                    {
                        BeginLysisExit(e);
                        LysisExitCount++;
                    }

                    continue;
                }

                // Truly absent from displaySnap -> dead -> lysis animation
                if (!e.IsRetiring || !e.IsLysisExit)
                {
                    BeginLysisExit(e);
                    LysisExitCount++;
                }

                continue;
            }

            double newSimX = double.IsFinite(living!.PositionX) ? living.PositionX : e.SimX;
            double newSimY = double.IsFinite(living.PositionY) ? living.PositionY : e.SimY;

            // Detect toroidal WrapCoord jump across more than half the simulation map:
            // exit cleanly off the crossed edge instead of dragging across the entire screen!
            if (tickAdvanced && !e.IsRetiring)
            {
                bool wrappedX = gridW >= 4 && Math.Abs(newSimX - e.SimX) > gridW * 0.5;
                bool wrappedY = gridH >= 4 && Math.Abs(newSimY - e.SimY) > gridH * 0.5;
                if (wrappedX || wrappedY)
                {
                    BeginWrapExit(e, e.SimX, e.SimY, newSimX, newSimY, gridW, gridH);
                    LivingExitCount++;
                    continue;
                }
            }

            if (tickAdvanced)
            {
                e.PrevSimX = e.SimX;
                e.PrevSimY = e.SimY;
            }

            e.SimX = newSimX;
            e.SimY = newSimY;
            e.LastOrganism = living;
            e.TargetX = layout.ProjectX(e.SimX, w);
            e.TargetY = layout.ProjectY(e.SimY, h);
            e.SpeciesId = living.SpeciesId ?? string.Empty;
            e.ComplexityScore = RegionBlockLayout.ComputeOrganismComplexity(living);
            UpdateLocalCellOffset(e, avgCellPx);

            double energyNorm = Math.Clamp(Math.Max(0.0, ColorPaletteMath.SanitizeFinite(living.EnergyReserve)) / 24.0, 0.0, 1.0);
            double integrity = Math.Clamp(ColorPaletteMath.SanitizeFinite(living.BoundaryIntegrity, 0.5), 0.0, 1.0);
            e.SmoothEnergy += (energyNorm - e.SmoothEnergy) * statLerp;
            e.SmoothIntegrity += (integrity - e.SmoothIntegrity) * statLerp;
            double pulseFreq = (0.34 + (0.55 * e.SmoothEnergy)) * (0.62 + (0.40 * reactionEase));
            e.VisualPhase = (e.VisualPhase + (dtTotal * pulseFreq)) % 1000.0;

            // Strict inner bounds (0.0 margin) for entering/re-entering; hysteresis margin (0.25) for staying active
            bool insideStrict = layout.IsInsideViewport(e.SimX, e.SimY);
            bool insideForExit = layout.IsInsideViewportForExit(e.SimX, e.SimY);
            if (e.IsRetiring ? insideStrict : insideForExit)
            {
                if (e.IsRetiring && !e.IsLysisExit)
                {
                    e.IsRetiring = false;
                    e.IsActive = true;
                    e.ExitProgress = 0f;
                    e.FadeAlpha = 1f;
                }

                if (!e.IsRetiring)
                {
                    e.IsActive = true;
                    _activeById[e.OrganismId] = e;
                    _renderedIds.Add(e.OrganismId);
                    activeCount++;
                }
            }
            else if (!e.IsRetiring)
            {
                OrganismState? futureOrg = null;
                bool futureKnown = futureById is not null;
                bool aliveInFuture = !futureKnown || futureById!.TryGetValue(e.OrganismId, out futureOrg);

                if (!aliveInFuture)
                {
                    float jitterMargin = RegionBlockLayout.ExitHysteresisMargin + 0.5f;
                    bool nearBorderJitter = layout.IsInsideViewport(e.SimX, e.SimY, jitterMargin, jitterMargin);
                    if (nearBorderJitter)
                    {
                        BeginLysisExit(e);
                        LysisExitCount++;
                    }
                    else
                    {
                        BeginLivingExit(e, living, futureOrg, layout, w, h);
                        LivingExitCount++;
                    }
                }
                else
                {
                    BeginLivingExit(e, living, futureOrg, layout, w, h);
                    LivingExitCount++;
                }
            }
            else if (!e.IsLysisExit)
            {
                OrganismState? futureOrg = null;
                if (futureById is not null) futureById.TryGetValue(e.OrganismId, out futureOrg);
                UpdateLivingExitDirection(e, living, futureOrg, layout, w, h);
            }
        }

        // 3. Collect ALL real organisms inside [viewX0, viewX1) × [viewY0, viewY1)
        int realInViewport = 0;
        for (int i = 0; i < _aliveList.Count; i++)
        {
            var org = _aliveList[i];
            if (!layout.IsInsideViewport(org.PositionX, org.PositionY)) continue;
            realInViewport++;
            if (!_renderedIds.Contains(org.OrganismId))
            {
                _candidateList.Add(org);
            }
        }

        RealInViewportCount = realInViewport;

        int remainingSlots = Math.Max(0, RegionBlockLayout.MaxRenderedOrganisms - activeCount);
        if (_candidateList.Count > remainingSlots && remainingSlots > 0)
        {
            float cx = layout.CenterX;
            float cy = layout.CenterY;
            _candidateList.Sort((a, b) =>
            {
                double dax = a.PositionX - cx;
                double day = a.PositionY - cy;
                double dbx = b.PositionX - cx;
                double dby = b.PositionY - cy;
                int cmp = ((dax * dax) + (day * day)).CompareTo((dbx * dbx) + (dby * dby));
                if (cmp != 0) return cmp;
                return string.CompareOrdinal(a.OrganismId, b.OrganismId);
            });
        }

        int spawnCount = Math.Min(remainingSlots, _candidateList.Count);
        for (int i = 0; i < spawnCount && _entities.Count < MaxPoolEntities; i++)
        {
            var org = _candidateList[i];
            float comp = RegionBlockLayout.ComputeOrganismComplexity(org);
            var spawned = CreateEntity(org, comp, layout, w, h, avgCellPx, initiallyVisible: isColdPopulation);
            _entities.Add(spawned);
            _activeById[org.OrganismId] = spawned;
            _renderedIds.Add(org.OrganismId);
            activeCount++;
        }

        // 4. Build active list & assign visual depth tiers (global Tier-0 cap <= 4 / 6)
        _activeScratch.Clear();
        for (int i = 0; i < _entities.Count; i++)
        {
            var e = _entities[i];
            if (!e.IsRetiring && e.IsActive)
            {
                _activeScratch.Add(e);
            }
        }

        layout.AssignTiersForActive(_activeScratch, _tierOrderScratch);
        ActiveRenderedCount = _activeScratch.Count;

        float refDim = MathF.Min(w, h);
        int tier0Count = 0;
        for (int i = 0; i < _activeScratch.Count; i++)
        {
            var e = _activeScratch[i];
            if (e.Tier == 0) tier0Count++;

            float targetRad = RegionBlockLayout.ComputeTierRadius(refDim, w, h, e.Tier, e.TierRank, e.IdHash);
            // Modulate gently by energy and macromolecule count (keeping v15 organic size feel)
            int macroCount = e.LastOrganism?.Macromolecules.Count ?? 0;
            float sizeMod = 0.86f + ((float)e.SmoothEnergy * 0.14f) + (0.018f * Math.Min(macroCount, 6));
            e.TargetRadius = Math.Clamp(targetRad * sizeMod, 10f, MathF.Min(w, h) * 0.13f);
            e.DepthAlpha = ComputeDepthAlpha(e.Tier, e.TierRank, e.IdHash);

            if (e.BaseRadius <= 1f)
            {
                e.BaseRadius = e.TargetRadius;
                if (isColdPopulation)
                {
                    e.FadeAlpha = 1f;
                    e.EntryProgress = 1f;
                }
                else
                {
                    ApplyDynamicEntry(e, layout, w, h);
                }
            }
        }

        Tier0Count = tier0Count;

        // 5. Initial anti-overlap relaxation on cold start or resize
        if (_needsInitialRelax && _activeScratch.Count > 0)
        {
            RelaxAllEntities(avgCellPx, iterations: 10);
            _needsInitialRelax = false;
        }

        // 6. Step continuous physics in fixed sub-steps
        if (dtTotal > 0f)
        {
            float remaining = dtTotal;
            int maxSteps = Math.Min(600, Math.Max(1, (int)MathF.Ceiling(remaining / FixedSubStepSec)));
            for (int step = 0; step < maxSteps && remaining > 1e-4f; step++)
            {
                float subDt = MathF.Min(FixedSubStepSec, remaining);
                StepPhysics(w, h, avgCellPx, subDt, timeSec - remaining + subDt);
                remaining -= subDt;
            }
        }

        // 7. Reclaim finished retiring entities (return cached sprite buffer to pool!)
        int retLiving = 0;
        int retLysis = 0;
        for (int i = _entities.Count - 1; i >= 0; i--)
        {
            var e = _entities[i];
            if (!e.IsRetiring) continue;

            if (e.IsLysisExit)
            {
                if (e.FadeAlpha <= 0.005f || e.ExitProgress >= 1f)
                {
                    if (e.SpritePixels.Length > 0)
                    {
                        returnSprite?.Invoke(e.SpritePixels);
                        e.SpritePixels = [];
                    }

                    _entities.RemoveAt(i);
                }
                else
                {
                    retLysis++;
                }
            }
            else
            {
                float exitMargin = MathF.Max(e.BaseRadius, 24f) * 1.45f + 28f;
                if (e.X < -exitMargin || e.X > w + exitMargin || e.Y < -exitMargin || e.Y > h + exitMargin)
                {
                    if (e.SpritePixels.Length > 0)
                    {
                        returnSprite?.Invoke(e.SpritePixels);
                        e.SpritePixels = [];
                    }

                    _entities.RemoveAt(i);
                }
                else
                {
                    retLiving++;
                }
            }
        }

        RetiringLivingCount = retLiving;
        RetiringLysisCount = retLysis;

        // 8. Lookahead predictive cues + radius smoothing
        for (int i = 0; i < _entities.Count; i++)
        {
            var e = _entities[i];
            if (e.IsRetiring)
            {
                if (e.IsLysisExit)
                {
                    e.AnticipatedLysis = MathF.Min(1f, e.AnticipatedLysis + Math.Max(0.02f, dtTotal * 0.9f));
                }
                else
                {
                    // Living exiting cell MUST never telegraph lysis or fade!
                    e.AnticipatedLysis = 0f;
                    e.FadeAlpha = 1f;
                }

                continue;
            }

            if (!_aliveById.TryGetValue(e.OrganismId, out var org)) continue;

            LookaheadSnapshotBuffer.EvaluatePredictiveCues(e, org, futureById, newFutureOrgs, dtTotal, gridW, gridH);

            if (MathF.Abs(e.TargetRadius - e.BaseRadius) > 4f)
            {
                e.BaseRadius += (e.TargetRadius - e.BaseRadius) * (isColdPopulation ? 1f : 0.15f);
            }
            else if (e.BaseRadius <= 1f)
            {
                e.BaseRadius = e.TargetRadius;
            }
        }

        // Update previous-tick alive set only when snapshot tick genuinely advances
        if (tickAdvanced)
        {
            _prevDisplayAliveIds.Clear();
            for (int i = 0; i < _aliveList.Count; i++)
            {
                _prevDisplayAliveIds.Add(_aliveList[i].OrganismId);
            }

            _lastProcessedTick = snapTick;
        }
    }

    /// <summary>
    /// Sorts visible entities back-to-front and computes per-frame scale and opacity transforms.
    /// Guarantees living exits keep exact 1.0 scale and 1.0 fade opacity!
    /// </summary>
    public void PrepareRenderList(List<FloatingEntity> renderList)
    {
        _drawOrder.Clear();
        for (int i = 0; i < _entities.Count; i++)
        {
            var e = _entities[i];
            float lysisAlpha = e.IsRetiring && !e.IsLysisExit ? 1f : (1f - (e.AnticipatedLysis * 0.42f));
            float effOpacity = Math.Clamp(e.FadeAlpha * e.DepthAlpha * lysisAlpha, 0f, 1f);
            bool needsInitialBake = !e.HasBakedOnce && !e.IsRetiring;
            if ((effOpacity > 0.01f || needsInitialBake) && e.BaseRadius >= 8f && e.LastOrganism is not null)
            {
                _drawOrder.Add(i);
            }
        }

        _drawOrder.Sort((ia, ib) =>
        {
            var a = _entities[ia];
            var b = _entities[ib];
            int tierCmp = b.Tier.CompareTo(a.Tier);
            if (tierCmp != 0) return tierCmp;
            int alphaCmp = a.DepthAlpha.CompareTo(b.DepthAlpha);
            if (alphaCmp != 0) return alphaCmp;
            int radCmp = a.BaseRadius.CompareTo(b.BaseRadius);
            if (radCmp != 0) return radCmp;
            return a.IdHash.CompareTo(b.IdHash);
        });

        renderList.Clear();
        for (int k = 0; k < _drawOrder.Count; k++)
        {
            var e = _entities[_drawOrder[k]];
            float entryEase = e.EntryProgress < 1f
                ? (1f - ((1f - e.EntryProgress) * (1f - e.EntryProgress) * (1f - e.EntryProgress)))
                : 1f;

            float entryScale;
            if (e.IsMigratingIn)
            {
                entryScale = 1f; // Full normal size swimming in from viewport edge!
            }
            else if (e.SpawnedFromParent)
            {
                entryScale = 0.42f + (entryEase * 0.58f); // Mitosis daughter growth: 0.42 -> 1.0
            }
            else if (e.IsSporeEmergence)
            {
                entryScale = 0.30f + (entryEase * 0.70f); // Gentle spore germination: 0.30 -> 1.0
            }
            else
            {
                entryScale = 1f;
            }

            // ONLY real lysis gently expands (1.0 -> 1.18); living exits keep exact 1.0 scale!
            float exitScale = e.IsRetiring && e.IsLysisExit
                ? (1f + (e.ExitProgress * 0.18f))
                : 1f;

            float lysisAlpha = e.IsRetiring && !e.IsLysisExit ? 1f : (1f - (e.AnticipatedLysis * 0.42f));
            e.FrameScale = entryScale * exitScale;
            e.FrameEffOpacity = Math.Clamp(e.FadeAlpha * e.DepthAlpha * lysisAlpha, 0f, 1f);
            renderList.Add(e);
        }
    }

    public static int ComputeBakeBudget(List<FloatingEntity> renderList)
    {
        for (int i = 0; i < renderList.Count; i++)
        {
            if (renderList[i].HasBakedOnce)
            {
                return MaxSpriteRebuildsPerFrame;
            }
        }

        return renderList.Count; // Cold burst on frame 0
    }

    private static void BeginWrapExit(
        FloatingEntity e,
        double oldSimX,
        double oldSimY,
        double newSimX,
        double newSimY,
        int gridW,
        int gridH)
    {
        e.IsRetiring = true;
        e.IsActive = false;
        e.IsLysisExit = false;
        e.IsMigratingIn = false;
        e.IsWrapExit = true;
        e.FadeAlpha = 1f;
        e.AnticipatedLysis = 0f;
        e.ExitProgress = 0f;

        float dx = 0f;
        float dy = 0f;
        if (gridW >= 4 && Math.Abs(newSimX - oldSimX) > gridW * 0.5)
        {
            dx = newSimX < oldSimX ? 1f : -1f;
        }

        if (gridH >= 4 && Math.Abs(newSimY - oldSimY) > gridH * 0.5)
        {
            dy = newSimY < oldSimY ? 1f : -1f;
        }

        float len = MathF.Sqrt((dx * dx) + (dy * dy));
        if (len > 1e-4f)
        {
            e.ExitDirX = dx / len;
            e.ExitDirY = dy / len;
        }
        else
        {
            e.ExitDirX = 1f;
            e.ExitDirY = 0f;
        }
    }

    private static void BeginLysisExit(FloatingEntity e)
    {
        e.IsRetiring = true;
        e.IsActive = false;
        e.IsLysisExit = true;
        e.IsMigratingIn = false;
        float vLen = MathF.Sqrt((e.Vx * e.Vx) + (e.Vy * e.Vy));
        if (vLen > 0.5f)
        {
            e.ExitDirX = e.Vx / vLen;
            e.ExitDirY = e.Vy / vLen;
        }
        else
        {
            e.ExitDirX = MathF.Cos(e.HeadingAngle);
            e.ExitDirY = MathF.Sin(e.HeadingAngle);
        }
    }

    private static void BeginLivingExit(
        FloatingEntity e,
        OrganismState living,
        OrganismState? futureOrg,
        RegionBlockLayout layout,
        int w,
        int h)
    {
        e.IsRetiring = true;
        e.IsActive = false;
        e.IsLysisExit = false;
        e.IsMigratingIn = false;
        e.FadeAlpha = 1f;
        e.AnticipatedLysis = 0f;
        e.ExitProgress = 0f;
        UpdateLivingExitDirection(e, living, futureOrg, layout, w, h);
    }

    private static void UpdateLivingExitDirection(
        FloatingEntity e,
        OrganismState living,
        OrganismState? futureOrg,
        RegionBlockLayout layout,
        int w,
        int h)
    {
        float dx = 0f;
        float dy = 0f;

        if (futureOrg is not null && double.IsFinite(futureOrg.PositionX) && double.IsFinite(futureOrg.PositionY))
        {
            dx = layout.ProjectX(futureOrg.PositionX, w) - e.X;
            dy = layout.ProjectY(futureOrg.PositionY, h) - e.Y;
        }

        if ((dx * dx) + (dy * dy) < 16f)
        {
            double sdx = living.PositionX - e.PrevSimX;
            double sdy = living.PositionY - e.PrevSimY;
            if (double.IsFinite(sdx) && double.IsFinite(sdy) && ((sdx * sdx) + (sdy * sdy)) > 0.01)
            {
                dx = (float)(sdx / MathF.Max(1e-3f, layout.ViewWidth) * w);
                dy = (float)(sdy / MathF.Max(1e-3f, layout.ViewHeight) * h);
            }
        }

        if ((dx * dx) + (dy * dy) < 16f)
        {
            dx = e.TargetX - (w * 0.5f);
            dy = e.TargetY - (h * 0.5f);
        }

        if (living.PositionX < layout.ViewX0 && dx > -0.1f) dx = -MathF.Max(1f, MathF.Abs(dx));
        else if (living.PositionX >= layout.ViewX1 && dx < 0.1f) dx = MathF.Max(1f, MathF.Abs(dx));
        if (living.PositionY < layout.ViewY0 && dy > -0.1f) dy = -MathF.Max(1f, MathF.Abs(dy));
        else if (living.PositionY >= layout.ViewY1 && dy < 0.1f) dy = MathF.Max(1f, MathF.Abs(dy));

        float len = MathF.Sqrt((dx * dx) + (dy * dy));
        if (len > 1e-4f)
        {
            e.ExitDirX = dx / len;
            e.ExitDirY = dy / len;
        }
        else
        {
            e.ExitDirX = 1f;
            e.ExitDirY = 0f;
        }
    }

    private void ApplyDynamicEntry(FloatingEntity spawned, RegionBlockLayout layout, int w, int h)
    {
        spawned.EntryProgress = 0f;
        bool wasAlivePreviously = _prevDisplayAliveIds.Contains(spawned.OrganismId);

        // 1. Real mitosis birth (supports toroidal wrap + mutated/speciated division)
        if (!wasAlivePreviously)
        {
            FloatingEntity? sameSpeciesParent = null;
            double bestSameDistSq = SameSpeciesParentMaxDistSqGrid;
            FloatingEntity? anyNeighborParent = null;
            double bestAnyDistSq = AnySpeciesParentMaxDistSqGrid;

            for (int pi = 0; pi < _entities.Count; pi++)
            {
                var pe = _entities[pi];
                if (ReferenceEquals(pe, spawned) || pe.IsRetiring) continue;

                double pdx = ToroidalDelta(pe.SimX, spawned.SimX, _gridWidth);
                double pdy = ToroidalDelta(pe.SimY, spawned.SimY, _gridHeight);
                if (!double.IsFinite(pdx) || !double.IsFinite(pdy)) continue;
                double pds = (pdx * pdx) + (pdy * pdy);

                bool sameSpecies = string.Equals(pe.SpeciesId, spawned.SpeciesId, StringComparison.Ordinal);
                if (sameSpecies && pds <= bestSameDistSq)
                {
                    bestSameDistSq = pds;
                    sameSpeciesParent = pe;
                }
                else if (!sameSpecies && pds <= bestAnyDistSq)
                {
                    bestAnyDistSq = pds;
                    anyNeighborParent = pe;
                }
            }

            var parent = sameSpeciesParent ?? anyNeighborParent;
            if (parent is not null)
            {
                double tdx = ToroidalDelta(parent.SimX, spawned.SimX, _gridWidth);
                double tdy = ToroidalDelta(parent.SimY, spawned.SimY, _gridHeight);
                float ejectAngle;
                if (sameSpeciesParent is not null && parent.AnticipatedSplit > 0.05f)
                {
                    ejectAngle = parent.SplitAngle;
                }
                else if (double.IsFinite(tdx) && double.IsFinite(tdy) && ((tdx * tdx) + (tdy * tdy)) > 1e-4)
                {
                    ejectAngle = MathF.Atan2((float)tdy, (float)tdx);
                }
                else
                {
                    ejectAngle = RegionBlockLayout.HashToUnitFloat(spawned.IdHash, 71) * MathF.PI * 2f;
                }

                float sepDist = MathF.Max(14f, parent.BaseRadius * 0.45f);
                spawned.X = parent.X + (MathF.Cos(ejectAngle) * sepDist);
                spawned.Y = parent.Y + (MathF.Sin(ejectAngle) * sepDist);
                spawned.Vx = parent.Vx + (MathF.Cos(ejectAngle) * 34f);
                spawned.Vy = parent.Vy + (MathF.Sin(ejectAngle) * 34f);
                parent.Vx -= MathF.Cos(ejectAngle) * 16f;
                parent.Vy -= MathF.Sin(ejectAngle) * 16f;
                parent.AnticipatedSplit = 0f;

                spawned.SpawnedFromParent = true;
                spawned.IsMigratingIn = false;
                spawned.IsSporeEmergence = false;
                spawned.FadeAlpha = 0.25f;
                MitosisSpawnCount++;
                return;
            }
        }

        // 2. Living migration swimming in from outside the viewport border
        float dLeft = (float)(spawned.SimX - layout.ViewX0);
        float dRight = (float)(layout.ViewX1 - spawned.SimX);
        float dTop = (float)(spawned.SimY - layout.ViewY0);
        float dBottom = (float)(layout.ViewY1 - spawned.SimY);
        float minEdgeDist = MathF.Min(MathF.Min(dLeft, dRight), MathF.Min(dTop, dBottom));

        if (wasAlivePreviously || minEdgeDist <= 1.6f)
        {
            float entryMargin = (spawned.BaseRadius * 1.18f) + 16f;
            float goalX = spawned.TargetX + spawned.CellOffsetX;
            float goalY = spawned.TargetY + spawned.CellOffsetY;

            spawned.IsMigratingIn = true;
            spawned.SpawnedFromParent = false;
            spawned.IsSporeEmergence = false;
            spawned.FadeAlpha = 1f; // Full opacity & normal size!

            if (dLeft <= dRight && dLeft <= dTop && dLeft <= dBottom)
            {
                spawned.X = -entryMargin;
                spawned.Y = Math.Clamp(goalY, 0f, h);
            }
            else if (dRight <= dTop && dRight <= dBottom)
            {
                spawned.X = w + entryMargin;
                spawned.Y = Math.Clamp(goalY, 0f, h);
            }
            else if (dTop <= dBottom)
            {
                spawned.X = Math.Clamp(goalX, 0f, w);
                spawned.Y = -entryMargin;
            }
            else
            {
                spawned.X = Math.Clamp(goalX, 0f, w);
                spawned.Y = h + entryMargin;
            }

            float inDx = goalX - spawned.X;
            float inDy = goalY - spawned.Y;
            float inLen = MathF.Sqrt((inDx * inDx) + (inDy * inDy));
            if (inLen > 1e-3f)
            {
                float speed = MathF.Max(42f, spawned.CruiseSpeed * 3.2f);
                spawned.Vx = (inDx / inLen) * speed;
                spawned.Vy = (inDy / inLen) * speed;
            }

            MigrationInCount++;
            return;
        }

        // 3. Spore germination / spontaneous emergence deep inside viewport
        spawned.IsSporeEmergence = true;
        spawned.IsMigratingIn = false;
        spawned.SpawnedFromParent = false;
        spawned.FadeAlpha = 0f;
        spawned.X = spawned.TargetX + spawned.CellOffsetX;
        spawned.Y = spawned.TargetY + spawned.CellOffsetY;
    }

    private static void UpdateLocalCellOffset(FloatingEntity e, float avgCellPx)
    {
        float ang = RegionBlockLayout.HashToUnitFloat(e.IdHash, 53) * MathF.PI * 2f;
        float r = MathF.Min(avgCellPx * 0.28f, 34f) * (0.25f + (RegionBlockLayout.HashToUnitFloat(e.IdHash, 59) * 0.75f));
        e.CellOffsetX = MathF.Cos(ang) * r;
        e.CellOffsetY = MathF.Sin(ang) * r;
    }

    private static float ComputeDepthAlpha(int tier, int tierRank, uint idHash)
    {
        float depthJitter = RegionBlockLayout.HashToUnitFloat(idHash, 41);
        return tier switch
        {
            0 => tierRank == 0 ? 1.00f : 0.985f,
            1 => 0.935f + (depthJitter * 0.035f),
            _ => 0.86f + (depthJitter * 0.055f)
        };
    }

    private static FloatingEntity CreateEntity(
        OrganismState org,
        float complexity,
        RegionBlockLayout layout,
        int w,
        int h,
        float avgCellPx,
        bool initiallyVisible)
    {
        uint idHash = unchecked((uint)ColorPaletteMath.StableHash(org.OrganismId));
        double simX = double.IsFinite(org.PositionX) ? org.PositionX : layout.CenterX;
        double simY = double.IsFinite(org.PositionY) ? org.PositionY : layout.CenterY;
        float targetX = layout.ProjectX(simX, w);
        float targetY = layout.ProjectY(simY, h);

        float speedJitter = RegionBlockLayout.HashToUnitFloat(idHash, 97);
        float cruiseSpeed = 4.6f + (speedJitter * 3.8f);

        float heading = RegionBlockLayout.HashToUnitFloat(idHash, 101) * MathF.PI * 2f;
        float turnSign = RegionBlockLayout.HashToUnitFloat(idHash, 103) >= 0.5f ? 1f : -1f;
        float turnRate = turnSign * (0.045f + (RegionBlockLayout.HashToUnitFloat(idHash, 107) * 0.055f));

        float rotSign = RegionBlockLayout.HashToUnitFloat(idHash, 109) >= 0.5f ? 1f : -1f;
        float rotVel = rotSign * (0.024f + (RegionBlockLayout.HashToUnitFloat(idHash, 131) * 0.024f));

        double energyNorm = Math.Clamp(Math.Max(0.0, ColorPaletteMath.SanitizeFinite(org.EnergyReserve)) / 24.0, 0.0, 1.0);
        double integrity = Math.Clamp(ColorPaletteMath.SanitizeFinite(org.BoundaryIntegrity, 0.5), 0.0, 1.0);

        var e = new FloatingEntity
        {
            OrganismId = org.OrganismId,
            SpeciesId = org.SpeciesId ?? string.Empty,
            IdHash = idHash,
            SimX = simX,
            SimY = simY,
            PrevSimX = simX,
            PrevSimY = simY,
            TargetX = targetX,
            TargetY = targetY,
            X = targetX,
            Y = targetY,
            Vx = MathF.Cos(heading) * cruiseSpeed,
            Vy = MathF.Sin(heading) * cruiseSpeed,
            Rotation = (RegionBlockLayout.HashToUnitFloat(idHash, 9) - 0.5f) * MathF.PI * 2f,
            RotVel = rotVel,
            Tier = 1,
            TierRank = 0,
            BaseRadius = 0f,
            TargetRadius = 0f,
            DepthAlpha = 0.95f,
            FadeAlpha = initiallyVisible ? 0.25f : 0f,
            ComplexityScore = complexity,
            SmoothEnergy = energyNorm,
            SmoothIntegrity = integrity,
            VisualPhase = (idHash & 1023u) / 1024.0,
            DriftPhase = RegionBlockLayout.HashToUnitFloat(idHash, 137) * MathF.PI * 2f,
            HeadingAngle = heading,
            TurnRate = turnRate,
            CruiseSpeed = cruiseSpeed,
            IsRetiring = false,
            IsActive = true,
            LastOrganism = org
        };

        UpdateLocalCellOffset(e, avgCellPx);
        e.X = targetX + e.CellOffsetX;
        e.Y = targetY + e.CellOffsetY;
        return e;
    }

    private void RelaxAllEntities(float avgCellPx, int iterations)
    {
        int n = _activeScratch.Count;
        if (n <= 1) return;

        float maxDrift = MathF.Max(avgCellPx * 0.72f, 72f);

        for (int iter = 0; iter < iterations; iter++)
        {
            for (int i = 0; i < n; i++)
            {
                var a = _activeScratch[i];
                float goalX = a.TargetX + a.CellOffsetX;
                float goalY = a.TargetY + a.CellOffsetY;
                float pushX = (goalX - a.X) * 0.10f;
                float pushY = (goalY - a.Y) * 0.10f;

                for (int j = 0; j < n; j++)
                {
                    if (i == j) continue;
                    var b = _activeScratch[j];

                    float dx = a.X - b.X;
                    float dy = a.Y - b.Y;
                    float distSq = (dx * dx) + (dy * dy);
                    float minSep = (a.BaseRadius + b.BaseRadius) * 1.10f;

                    if (distSq < 1e-3f)
                    {
                        float ang = (((i * 7) + (j * 13)) * 0.87f) + 0.35f;
                        pushX += MathF.Cos(ang) * 16f;
                        pushY += MathF.Sin(ang) * 16f;
                        continue;
                    }

                    float dist = MathF.Sqrt(distSq);
                    if (dist < minSep)
                    {
                        float nx = dx / dist;
                        float ny = dy / dist;
                        float overlap = (minSep - dist) * 0.38f;
                        float wRatio = b.BaseRadius / MathF.Max(1f, a.BaseRadius + b.BaseRadius);
                        pushX += nx * overlap * (0.45f + (wRatio * 0.55f));
                        pushY += ny * overlap * (0.45f + (wRatio * 0.55f));
                    }
                }

                a.X += Math.Clamp(pushX, -18f, 18f);
                a.Y += Math.Clamp(pushY, -18f, 18f);

                float ldx = a.X - a.TargetX;
                float ldy = a.Y - a.TargetY;
                float lDistSq = (ldx * ldx) + (ldy * ldy);
                if (lDistSq > maxDrift * maxDrift)
                {
                    float inv = maxDrift / MathF.Sqrt(lDistSq);
                    a.X = a.TargetX + (ldx * inv);
                    a.Y = a.TargetY + (ldy * inv);
                }
            }
        }
    }

    private void StepPhysics(int w, int h, float avgCellPx, float dt, float timeSec)
    {
        if (dt <= 0f) return;

        float refDim = MathF.Max(1f, MathF.Min(w, h));
        float invRef = 1f / refDim;
        float dragBlend = 1f - MathF.Exp(-dt * 2.2f);
        float maxDrift = MathF.Max(avgCellPx * 0.78f, 80f);
        int count = _entities.Count;

        // Only accelerate convergence for excessive concurrent LYSIS exits; NEVER accelerate/fade living exits!
        _retiringLysisIndices.Clear();
        for (int i = 0; i < count; i++)
        {
            if (_entities[i].IsRetiring && _entities[i].IsLysisExit)
            {
                _retiringLysisIndices.Add(i);
            }
        }

        int retireLysisCount = _retiringLysisIndices.Count;
        int acceleratedCount = retireLysisCount > MaxConcurrentRetiringSlow
            ? retireLysisCount - MaxConcurrentRetiringSlow
            : 0;
        if (acceleratedCount > 0)
        {
            _retiringLysisIndices.Sort((ia, ib) => _entities[ia].FadeAlpha.CompareTo(_entities[ib].FadeAlpha));
        }

        float baseFadeOutStep = dt / FadeOutDurationSec;
        float baseFadeInStep = dt / FadeInDurationSec;
        float sporeFadeInStep = dt / SporeFadeInDurationSec;
        float baseEntryStep = dt / EntrySwimDurationSec;

        for (int i = 0; i < count; i++)
        {
            var e = _entities[i];

            if (e.IsRetiring)
            {
                if (e.IsLysisExit)
                {
                    float fadeSpeedMul = 1f;
                    if (acceleratedCount > 0)
                    {
                        for (int ri = 0; ri < acceleratedCount; ri++)
                        {
                            if (_retiringLysisIndices[ri] == i)
                            {
                                float excessRatio = Math.Clamp((acceleratedCount - ri) / 8f, 0f, 1f);
                                fadeSpeedMul = 1f + (excessRatio * (MaxLysisSpeedMultiplier - 1f));
                                break;
                            }
                        }
                    }

                    float fadeStep = baseFadeOutStep * fadeSpeedMul;
                    e.FadeAlpha = MathF.Max(0f, e.FadeAlpha - fadeStep);
                    e.ExitProgress = MathF.Min(1f, e.ExitProgress + fadeStep);

                    float lysisSpeed = 16f;
                    float blend = MathF.Min(1f, dt * 2.0f);
                    e.Vx += ((e.ExitDirX * lysisSpeed) - e.Vx) * blend;
                    e.Vy += ((e.ExitDirY * lysisSpeed) - e.Vy) * blend;
                }
                else
                {
                    // Living migration exit: stay FULL size & FULL opacity, swim cleanly past screen border!
                    e.FadeAlpha = 1f;
                    e.AnticipatedLysis = 0f;
                    float exitSpeed = MathF.Max(52f, e.CruiseSpeed * 5.2f);
                    float blend = MathF.Min(1f, dt * 3.0f);
                    e.Vx += ((e.ExitDirX * exitSpeed) - e.Vx) * blend;
                    e.Vy += ((e.ExitDirY * exitSpeed) - e.Vy) * blend;
                }

                continue;
            }

            // Freeze fade/entry progress while queued for initial sprite bake (E15)
            if (e.HasBakedOnce)
            {
                if (!e.IsMigratingIn && e.FadeAlpha < 1f)
                {
                    float step = e.IsSporeEmergence ? sporeFadeInStep : baseFadeInStep;
                    e.FadeAlpha = MathF.Min(1f, e.FadeAlpha + step);
                }

                if (e.EntryProgress < 1f)
                {
                    e.EntryProgress = MathF.Min(1f, e.EntryProgress + baseEntryStep);
                }
            }
            else if (e.IsMigratingIn)
            {
                continue;
            }

            float goalX = e.TargetX + e.CellOffsetX;
            float goalY = e.TargetY + e.CellOffsetY;
            float pullDx = goalX - e.X;
            float pullDy = goalY - e.Y;
            float pullDist = MathF.Sqrt((pullDx * pullDx) + (pullDy * pullDy));

            if (e.IsMigratingIn)
            {
                e.FadeAlpha = 1f;
                float swimSpeed = Math.Clamp(pullDist * 1.45f, 44f, 180f);
                if (pullDist > 1e-2f)
                {
                    float tx = (pullDx / pullDist) * swimSpeed;
                    float ty = (pullDy / pullDist) * swimSpeed;
                    e.Vx += (tx - e.Vx) * MathF.Min(1f, dt * 3.2f);
                    e.Vy += (ty - e.Vy) * MathF.Min(1f, dt * 3.2f);
                }

                if (pullDist < MathF.Max(22f, e.BaseRadius * 0.45f) && e.EntryProgress >= 0.4f)
                {
                    e.IsMigratingIn = false;
                }

                continue;
            }

            // Gentle ambient ocean-current wobble around real simulation position
            float nx = e.X * invRef;
            float ny = e.Y * invRef;
            float flowX = MathF.Sin((ny * 2.4f) + (timeSec * 0.085f) + (e.DriftPhase * 0.15f))
                        + (0.40f * MathF.Cos((nx * 2.0f) - (timeSec * 0.068f)));
            float flowY = MathF.Cos((nx * 2.2f) + (timeSec * 0.075f) - (e.DriftPhase * 0.12f))
                        + (0.40f * MathF.Sin((ny * 2.6f) - (timeSec * 0.058f)));

            e.HeadingAngle += e.TurnRate * dt;
            float desiredVx = ((MathF.Cos(e.HeadingAngle) * 0.45f) + (flowX * 0.55f)) * e.CruiseSpeed;
            float desiredVy = ((MathF.Sin(e.HeadingAngle) * 0.45f) + (flowY * 0.55f)) * e.CruiseSpeed;

            // Smooth spring toward real projected (PositionX, PositionY)
            desiredVx += Math.Clamp(pullDx * 1.15f, -72f, 72f);
            desiredVy += Math.Clamp(pullDy * 1.15f, -72f, 72f);

            e.Vx += (desiredVx - e.Vx) * dragBlend;
            e.Vy += (desiredVy - e.Vy) * dragBlend;
        }

        // Pairwise anti-overlap repulsion between active baked cells
        for (int i = 0; i < count; i++)
        {
            var a = _entities[i];
            if (!a.HasBakedOnce || a.FadeAlpha <= 0.05f || (a.IsRetiring && !a.IsLysisExit)) continue;
            for (int j = i + 1; j < count; j++)
            {
                var b = _entities[j];
                if (!b.HasBakedOnce || b.FadeAlpha <= 0.05f || (b.IsRetiring && !b.IsLysisExit)) continue;

                float dx = a.X - b.X;
                float dy = a.Y - b.Y;
                float minSep = (a.BaseRadius + b.BaseRadius) * 1.12f;
                float distSq = (dx * dx) + (dy * dy);
                if (distSq >= minSep * minSep) continue;

                float dist = distSq > 1e-4f ? MathF.Sqrt(distSq) : 0.01f;
                float nx = dx / dist;
                float ny = dy / dist;
                float pen = Math.Clamp((minSep - dist) / minSep, 0f, 1f);
                float force = pen * pen * 56f * dt;

                float massA = a.BaseRadius * a.BaseRadius;
                float massB = b.BaseRadius * b.BaseRadius;
                float invSum = 1f / MathF.Max(1f, massA + massB);
                float shareA = massB * invSum;
                float shareB = massA * invSum;

                a.Vx += nx * force * shareA * 2f;
                a.Vy += ny * force * shareA * 2f;
                b.Vx -= nx * force * shareB * 2f;
                b.Vy -= ny * force * shareB * 2f;

                float tightSep = (a.BaseRadius + b.BaseRadius) * 1.06f;
                if (dist < tightSep)
                {
                    float corr = (tightSep - dist) * 0.24f;
                    a.X += nx * corr * shareA * 2f;
                    a.Y += ny * corr * shareA * 2f;
                    b.X -= nx * corr * shareB * 2f;
                    b.Y -= ny * corr * shareB * 2f;
                }
            }
        }

        // Integrate velocities & continuous slow rotation (NO clamping to viewport for migrants/exits!)
        for (int i = 0; i < count; i++)
        {
            var e = _entities[i];
            if (!e.IsRetiring && !e.HasBakedOnce && e.IsMigratingIn)
            {
                continue;
            }

            float maxSpeed = (e.IsRetiring && !e.IsLysisExit) || e.IsMigratingIn ? 200f : 145f;
            float speedSq = (e.Vx * e.Vx) + (e.Vy * e.Vy);
            if (speedSq > maxSpeed * maxSpeed)
            {
                float inv = maxSpeed / MathF.Sqrt(speedSq);
                e.Vx *= inv;
                e.Vy *= inv;
            }

            if (!float.IsFinite(e.Vx)) e.Vx = 0f;
            if (!float.IsFinite(e.Vy)) e.Vy = 0f;

            e.X += e.Vx * dt;
            e.Y += e.Vy * dt;
            e.Rotation += e.RotVel * dt;

            if (e.Rotation > MathF.PI * 2f) e.Rotation -= MathF.PI * 2f;
            else if (e.Rotation < -MathF.PI * 2f) e.Rotation += MathF.PI * 2f;

            if (!float.IsFinite(e.X)) e.X = w * 0.5f;
            if (!float.IsFinite(e.Y)) e.Y = h * 0.5f;

            // Soft damped leash keeps steady in-viewport cells close to their true simulation (PositionX, PositionY)
            if (!e.IsRetiring && !e.IsMigratingIn)
            {
                float ldx = e.X - e.TargetX;
                float ldy = e.Y - e.TargetY;
                float lDistSq = (ldx * ldx) + (ldy * ldy);
                if (lDistSq > maxDrift * maxDrift)
                {
                    float lDist = MathF.Sqrt(lDistSq);
                    float desiredX = e.TargetX + ((ldx / lDist) * maxDrift);
                    float desiredY = e.TargetY + ((ldy / lDist) * maxDrift);
                    float leashAlpha = 1f - MathF.Exp(-dt * 4.5f);
                    e.X += (desiredX - e.X) * leashAlpha;
                    e.Y += (desiredY - e.Y) * leashAlpha;
                }
            }
        }
    }
}
