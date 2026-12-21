using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Rendering;

/// <summary>
/// Bounded ring-buffer of recent world snapshots providing ~1.6s lookahead telemetry so floating cells
/// can smoothly telegraph upcoming lysis, mitosis/division, and macromolecule evolution before they occur,
/// and cleanly separate genuine death/lysis from living border migration.
/// </summary>
internal sealed class LookaheadSnapshotBuffer
{
    public const int MaxSnapshots = 48;
    public const float LeadTimeSec = 1.6f;
    public const double MinSampleIntervalSec = 0.06;

    private sealed class Entry
    {
        public readonly WorldRenderSnapshot Snapshot;
        public readonly double EnqueuedTimeSec;
        public readonly Dictionary<string, OrganismState> ById;

        public Entry(WorldRenderSnapshot snapshot, double enqueuedTimeSec)
        {
            Snapshot = snapshot;
            EnqueuedTimeSec = enqueuedTimeSec;
            ById = new Dictionary<string, OrganismState>(Math.Max(8, snapshot.Organisms?.Count ?? 0), StringComparer.Ordinal);
            if (snapshot.Organisms is { Count: > 0 })
            {
                for (int i = 0; i < snapshot.Organisms.Count; i++)
                {
                    var o = snapshot.Organisms[i];
                    if (o is not null && !string.IsNullOrEmpty(o.OrganismId))
                    {
                        ById.TryAdd(o.OrganismId, o);
                    }
                }
            }
        }
    }

    private readonly Queue<Entry> _queue = new(MaxSnapshots);
    private readonly Dictionary<string, OrganismState> _futureIndexScratch = new(96, StringComparer.Ordinal);
    private readonly List<OrganismState> _newFutureOrgsScratch = new(32);
    private long _lastEnqueuedTick = long.MinValue;
    private double _lastSampleTimeSec = -10.0;
    private WorldRenderSnapshot? _lastDisplayed;
    private WorldRenderSnapshot? _lastFuture;
    private Entry? _lastFutureEntry;

    public long LastEnqueuedTick => _lastEnqueuedTick;
    public int Count => _queue.Count;

    /// <summary>
    /// Clears all buffered snapshots and scratch lookup tables (used on universe reset or tiny-viewport teardown).
    /// </summary>
    public void Clear()
    {
        _queue.Clear();
        _futureIndexScratch.Clear();
        _newFutureOrgsScratch.Clear();
        _lastEnqueuedTick = long.MinValue;
        _lastSampleTimeSec = -10.0;
        _lastDisplayed = null;
        _lastFuture = null;
        _lastFutureEntry = null;
    }

    /// <summary>
    /// Feeds a new snapshot into the lookahead queue and returns the delayed display snapshot
    /// alongside the latest future head snapshot. Frame 0 displays immediately with zero blank delay.
    /// Automatically clears buffered history when incoming <c>Tick</c> regresses (universe reset).
    /// </summary>
    public (WorldRenderSnapshot? Display, WorldRenderSnapshot? Future) Advance(
        WorldRenderSnapshot? incoming,
        double timeSec,
        bool deterministicOverride)
    {
        if (incoming is not null)
        {
            if (_lastEnqueuedTick != long.MinValue && incoming.Tick < _lastEnqueuedTick)
            {
                Clear();
            }

            bool shouldEnqueue = incoming.Tick != _lastEnqueuedTick || _queue.Count == 0;
            if (shouldEnqueue && (deterministicOverride || _queue.Count < 2 || (timeSec - _lastSampleTimeSec) >= MinSampleIntervalSec))
            {
                if (_queue.Count >= MaxSnapshots)
                {
                    _lastDisplayed = _queue.Dequeue().Snapshot;
                }

                var entry = new Entry(incoming, timeSec);
                _queue.Enqueue(entry);
                _lastEnqueuedTick = incoming.Tick;
                _lastSampleTimeSec = timeSec;
                _lastFutureEntry = entry;
            }

            _lastFuture = incoming;
        }

        if (_queue.Count == 0)
        {
            return (incoming, incoming);
        }

        while (_queue.Count > 1)
        {
            var oldest = _queue.Peek();
            double age = timeSec - oldest.EnqueuedTimeSec;
            if (age >= LeadTimeSec || _queue.Count >= MaxSnapshots - 1)
            {
                _lastDisplayed = _queue.Dequeue().Snapshot;
            }
            else
            {
                break;
            }
        }

        var display = _lastDisplayed ?? _queue.Peek().Snapshot;
        var future = _lastFuture ?? display;
        return (display, future);
    }

    /// <summary>
    /// Builds (or reuses) a lookup dictionary for organisms present in the future snapshot head.
    /// Returns null when no future snapshot ahead of <paramref name="currentSnapshot"/> is available.
    /// </summary>
    public Dictionary<string, OrganismState>? GetFutureOrganismIndex(
        WorldRenderSnapshot? currentSnapshot,
        WorldRenderSnapshot? futureSnapshot)
    {
        if (futureSnapshot is null || currentSnapshot is null || futureSnapshot.Tick <= currentSnapshot.Tick)
        {
            return null;
        }

        if (futureSnapshot.Organisms is not { Count: > 0 })
        {
            return null;
        }

        if (_lastFutureEntry is not null && ReferenceEquals(_lastFutureEntry.Snapshot, futureSnapshot))
        {
            return _lastFutureEntry.ById;
        }

        _futureIndexScratch.Clear();
        var organisms = futureSnapshot.Organisms;
        for (int i = 0; i < organisms.Count; i++)
        {
            var fo = organisms[i];
            if (fo is not null && !string.IsNullOrEmpty(fo.OrganismId))
            {
                _futureIndexScratch.TryAdd(fo.OrganismId, fo);
            }
        }

        return _futureIndexScratch;
    }

    /// <summary>
    /// Pre-collects organisms present in <paramref name="futureSnapshot"/> that are absent from
    /// <paramref name="aliveById"/> so split-prediction checks only scan newly appearing organisms.
    /// </summary>
    public List<OrganismState>? GetNewFutureOrganisms(
        WorldRenderSnapshot? futureSnapshot,
        Dictionary<string, OrganismState> aliveById,
        bool hasFutureIndex)
    {
        if (!hasFutureIndex || futureSnapshot?.Organisms is not { Count: > 0 } futureOrgs)
        {
            return null;
        }

        _newFutureOrgsScratch.Clear();
        for (int i = 0; i < futureOrgs.Count; i++)
        {
            var fo = futureOrgs[i];
            if (fo is null || string.IsNullOrEmpty(fo.OrganismId) || aliveById.ContainsKey(fo.OrganismId))
            {
                continue;
            }

            _newFutureOrgsScratch.Add(fo);
        }

        return _newFutureOrgsScratch;
    }

    /// <summary>
    /// Updates predictive lookahead animation cues (lysis fade/vesicles, mitosis elongation/seam,
    /// macromolecule evolution pulse) on a single entity.
    /// </summary>
    public static void EvaluatePredictiveCues(
        FloatingEntity e,
        OrganismState org,
        Dictionary<string, OrganismState>? futureById,
        List<OrganismState>? newFutureOrgs,
        float dtTotal,
        int gridW = 0,
        int gridH = 0)
    {
        if (futureById is null)
        {
            float decay = Math.Max(0.03f, dtTotal);
            e.AnticipatedLysis = MathF.Max(0f, e.AnticipatedLysis - decay);
            e.AnticipatedSplit = MathF.Max(0f, e.AnticipatedSplit - decay);
            e.AnticipatedEvolve = MathF.Max(0f, e.AnticipatedEvolve - decay);
            return;
        }

        if (!futureById.TryGetValue(e.OrganismId, out var futureOrg))
        {
            // Absent in future -> smoothly telegraph lysis before disappearing
            e.AnticipatedLysis = MathF.Min(1f, e.AnticipatedLysis + Math.Max(0.03f, dtTotal * 0.8f));
        }
        else
        {
            e.AnticipatedLysis = MathF.Max(0f, e.AnticipatedLysis - Math.Max(0.04f, dtTotal * 1.2f));
            if (futureOrg.Macromolecules.Count != org.Macromolecules.Count)
            {
                e.AnticipatedEvolve = MathF.Min(1f, e.AnticipatedEvolve + Math.Max(0.04f, dtTotal * 0.9f));
            }
            else
            {
                e.AnticipatedEvolve = MathF.Max(0f, e.AnticipatedEvolve - Math.Max(0.04f, dtTotal * 1.1f));
            }
        }

        bool splitFound = false;
        if (newFutureOrgs is { Count: > 0 })
        {
            for (int fi = 0; fi < newFutureOrgs.Count; fi++)
            {
                var fo = newFutureOrgs[fi];
                if (!string.Equals(fo.SpeciesId, org.SpeciesId, StringComparison.Ordinal))
                {
                    continue;
                }

                double ddx = DynamicCellMotion.ToroidalDelta(org.PositionX, fo.PositionX, gridW);
                double ddy = DynamicCellMotion.ToroidalDelta(org.PositionY, fo.PositionY, gridH);
                if (double.IsFinite(ddx) && double.IsFinite(ddy) && ((ddx * ddx) + (ddy * ddy)) <= 6.25)
                {
                    e.SplitAngle = MathF.Atan2((float)ddy, (float)ddx);
                    e.AnticipatedSplit = MathF.Min(1f, e.AnticipatedSplit + Math.Max(0.04f, dtTotal * 0.95f));
                    splitFound = true;
                    break;
                }
            }
        }

        if (!splitFound)
        {
            e.AnticipatedSplit = MathF.Max(0f, e.AnticipatedSplit - Math.Max(0.04f, dtTotal * 1.4f));
        }
    }
}
