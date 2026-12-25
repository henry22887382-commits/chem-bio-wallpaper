using System.Text.Json;
using ChemBio.Core.Chemistry;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.World;

/// <summary>
/// 3-tier open-chemostat 2D spatial world simulation:
///   Cell (OrganismState) -> Macromolecules (List&lt;MacromoleculeMatrix&gt;) -> MoleculePool (10 kinds: 1..8 + DM + SEC).
/// Features strict molecule conservation (Diff == 0), physical AB membrane wear splitting DM 1/2 inside / 1/2 outside,
/// DM/SEC osmotic pressure, TC-gated permeability, TC+EC active waste efflux powered by EC -> SEC,
/// EC efficiency/error modulation on catalysis and replication, and zero reliance on Organs during simulation.
/// </summary>
[TreeModule(Priority = 10)]
public sealed class EvolutionWorldSimulation : IWorldSimulation
{
    private const int SnapshotVersion = 6;
    private const int MaxRecentEvents = 64;
    private const int MaxKnownSpecies = 5_000;
    private const int MemorySafetyMaxMacromolecules = 24;
    private const int MinMutationDim = 2;
    private const int MaxMutationDim = 6;
    private const int MinStarterMacromolecules = 2;
    private const int MaxStarterMacromolecules = 5;
    private const int MinStarterMatrixDim = 2;
    private const int MaxStarterMatrixDim = 4;
    private const int MaxStarterSampleAttempts = 512;
    // Numeric safety ceilings for tunable parameters: keep products finite and molecule counts inside int range.
    private const double MaxParameterMagnitude = 1e9;
    private const double MaxRateMagnitude = 1e3;
    private static readonly SimulationParameters Defaults = new();
    // Generic physical constants for E17 symmetric transport, stochastic diffusion, and saturation.
    private const double FreeDiffusionCoupling = 0.5;          // 1D Fick pairwise step stability factor (prevents overshoot)
    private const double PassiveFluxScale = 0.5;               // Discrete-tick symmetric membrane relaxation factor

    private static readonly (int Dx, int Dy)[] CardinalDirs =
    [
        (-1, 0),
        (1, 0),
        (0, -1),
        (0, 1)
    ];

    private static readonly (int Dx, int Dy)[] MooreDirs =
    [
        (-1, 0),
        (1, 0),
        (0, -1),
        (0, 1),
        (-1, -1),
        (1, -1),
        (-1, 1),
        (1, 1)
    ];

    private static readonly JsonSerializerOptions WriteJsonOptions = new()
    {
        WriteIndented = false
    };

    private static readonly JsonSerializerOptions ReadJsonOptions = new()
    {
        PropertyNameCaseInsensitive = true
    };

    private struct CellState
    {
        public MoleculePool FreeMolecules;
        public MoleculePool ColonyMolecules;
        public int MicroColonyCount;
    }

    private sealed class CellMetrics
    {
        public readonly double[] GatePermeability = new double[WorldBiochemistryHelper.TotalMoleculeKindCount];
        public bool HasMembraneRole;
        public int TransmembraneCarrierCount;
        public bool HasActiveTransportDrive;
        public double ActiveTransportEcEfficiency;
        public double ActiveTransportEcErrorRate;
        public bool HasCatalyticRole;
        public bool HasReplicationRole;
        public double ReplicationEcEfficiency;
        public double ReplicationEcErrorRate;
        public double AbProtectionFactor;
        public double HcDestructionFactor;
        public double AlGateSensitivity;
        public double Containment;
        public double SelectiveExchange;
        public double EnergyHarvestDrive;
        public double ReplicationThroughput;
        public double MotilityDrive;
        public double ExternalHydrolysis;
        public double MeanStability;
        public double MembranePermeability;
    }

    private SimulationParameters _parameters = new();
    private IChemistryRules _chemistry = new PseudoChemistryRules();
    private WorldRng _rng = new(42);

    private CellState[] _cells = [];
    private int[] _cellHead = [];
    private int[] _cellCount = [];
    private int[] _orgNext = [];
    private int[] _shuffledOrgIndices = [];

    private readonly List<OrganismState> _organisms = [];
    private readonly List<EvolutionEventRecord> _recentEvents = [];
    private readonly Dictionary<string, string> _knownSpecies = new(StringComparer.Ordinal);

    private long _tick;
    private long _initialMolecules;
    private long _cumulativeInflowMolecules;
    private long _cumulativeOutflowMolecules;
    private double _baselineFreePerCell;
    private double _environmentDensityRatio = 1.0;
    private double _currentOutflowRate;
    private double _plumePhase;
    private int _nextOrganismSeq = 1;
    private int _nextSpeciesSeq = 1;
    private int _gridWidth = 16;
    private int _gridHeight = 9;

    // Counters since the last reset or load; not saved.
    /// <summary>Macromolecules taken apart by bond decay.</summary>
    public long DisassemblyCount { get; private set; }

    /// <summary>Macromolecules taken apart by the HC path.</summary>
    public long HcDisassemblyCount { get; private set; }

    public long DivisionCount { get; private set; }

    /// <summary>AB molecules lost from membranes by wear.</summary>
    public long MembraneWearLossCount { get; private set; }

    public void Initialize(SimulationParameters parameters, IChemistryRules chemistry)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        ArgumentNullException.ThrowIfNull(chemistry);

        _parameters = NormalizeParameters(parameters);
        _chemistry = chemistry;
        ApplyChemistryScales();
        ResetInternal();
    }

    public void Reset(SimulationParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        _parameters = NormalizeParameters(parameters);
        ApplyChemistryScales();
        ResetInternal();
    }

    private void ApplyChemistryScales()
    {
        if (_chemistry is PseudoChemistryRules rules)
        {
            _chemistry = rules.WithScales(_parameters.BondScale, _parameters.ActivationScale);
        }
    }

    public void Step(EnvironmentPulse pulse)
    {
        ArgumentNullException.ThrowIfNull(pulse);

        if (_cells.Length == 0)
        {
            ResetInternal();
        }

        _tick++;
        double disturbance = ReadDisturbance(pulse);
        _plumePhase += 0.065 + (0.045 * disturbance);

        InjectEnvironmentalInflow(pulse);
        ApplyGlobalOutflow();
        DiffuseMolecules(pulse);
        StepOrganisms(pulse);
        ManageColonies(pulse);
    }

    public WorldRenderSnapshot GetRenderSnapshot()
    {
        int w = _gridWidth;
        int h = _gridHeight;
        var cellSnapshots = new GridCellSnapshot[_cells.Length];

        for (int y = 0; y < h; y++)
        {
            int rowOffset = y * w;
            for (int x = 0; x < w; x++)
            {
                int idx = rowOffset + x;
                ref readonly var cell = ref _cells[idx];
                double energyDensity = WorldBiochemistryHelper.ComputeCellEnergyDensity(cell.FreeMolecules, _chemistry);

                cellSnapshots[idx] = new GridCellSnapshot(
                    x,
                    y,
                    cell.FreeMolecules,
                    0.0,
                    MoleculePool.Empty,
                    cell.MicroColonyCount,
                    cell.FreeMolecules.GetDominantKind(),
                    energyDensity);
            }
        }

        // Keep lightweight read-only Organs projection stats synchronized for legacy renderers.
        for (int i = 0; i < _organisms.Count; i++)
        {
            var org = _organisms[i];
            if (org.Organs.Count == 0 && org.Macromolecules.Count > 0)
            {
                WorldBiochemistryHelper.SyncCompatOrgansProjection(org, _chemistry);
            }
            else if (org.Organs.Count > 0)
            {
                var proj = org.Organs[0];
                proj.Integrity = Math.Clamp(org.BoundaryIntegrity, 0.0, 1.0);
                proj.StoredEnergy = ComputePhysicalEnergyProjection(org);
                proj.IsActive = org.BoundaryIntegrity >= WorldBiochemistryHelper.MinMatrixStability;
            }
        }

        var speciesSummaries = BuildSpeciesSummaries();
        var stats = GetStats();

        return new WorldRenderSnapshot(
            _tick,
            w,
            h,
            cellSnapshots,
            _organisms.ToList(),
            speciesSummaries,
            _recentEvents.ToList(),
            stats)
        {
            BondScale = _parameters.BondScale,
            ActivationScale = _parameters.ActivationScale
        };
    }

    public WorldStats GetStats()
    {
        var breakdown = MoleculePool.Empty;
        int totalColonies = 0;

        for (int i = 0; i < _cells.Length; i++)
        {
            breakdown += _cells[i].FreeMolecules;
            breakdown += _cells[i].ColonyMolecules;
            totalColonies += _cells[i].MicroColonyCount;
        }

        long totalMacromolecules = 0;
        long totalOrgans = 0;
        var speciesIds = new HashSet<string>(StringComparer.Ordinal);

        for (int i = 0; i < _organisms.Count; i++)
        {
            var org = _organisms[i];
            speciesIds.Add(org.SpeciesId);
            breakdown += org.ComputeTotalMoleculeInventory();
            totalMacromolecules += org.Macromolecules.Count;
            totalOrgans += org.Organs.Count;
        }

        long expected = _initialMolecules + _cumulativeInflowMolecules - _cumulativeOutflowMolecules;

        return new WorldStats(
            Tick: _tick,
            TotalMolecules: breakdown.TotalCount,
            TotalMacromolecules: totalMacromolecules,
            TotalOrgans: totalOrgans,
            TotalDebris: 0.0,
            TotalMicroColonies: totalColonies,
            ActiveOrganismCount: _organisms.Count,
            DistinctSpeciesCount: speciesIds.Count,
            ExpectedConservedMolecules: expected,
            TotalMoleculeBreakdown: breakdown,
            CumulativeInflowMolecules: _cumulativeInflowMolecules,
            CumulativeOutflowMolecules: _cumulativeOutflowMolecules,
            EnvironmentDensityRatio: _environmentDensityRatio,
            CurrentInflowScale: 1.0,
            CurrentOutflowRate: _currentOutflowRate);
    }

    public string ExportSnapshotJson()
    {
        var cells = new WorldCellDto[_cells.Length];
        for (int i = 0; i < _cells.Length; i++)
        {
            cells[i] = new WorldCellDto
            {
                FreeMolecules = _cells[i].FreeMolecules,
                DebrisMolecules = MoleculePool.Empty,
                ColonyMolecules = _cells[i].ColonyMolecules,
                MicroColonyCount = _cells[i].MicroColonyCount
            };
        }

        var orgDtos = new WorldOrganismDto[_organisms.Count];
        for (int i = 0; i < _organisms.Count; i++)
        {
            var org = _organisms[i];
            orgDtos[i] = new WorldOrganismDto
            {
                OrganismId = org.OrganismId,
                SpeciesId = org.SpeciesId,
                SpeciesName = org.SpeciesName,
                GridX = org.GridX,
                GridY = org.GridY,
                PositionX = org.PositionX,
                PositionY = org.PositionY,
                EnergyReserve = ComputePhysicalEnergyProjection(org),
                BoundaryIntegrity = org.BoundaryIntegrity,
                AgeTicks = org.AgeTicks,
                Generation = org.Generation,
                InternalPool = org.InternalPool,
                MembraneBarrierCount = org.MembraneBarrierCount,
                Macromolecules = org.Macromolecules.ToArray()
            };
        }

        var knownSpecies = new KnownSpeciesEntry[_knownSpecies.Count];
        int sIdx = 0;
        foreach (var kv in _knownSpecies)
        {
            knownSpecies[sIdx++] = new KnownSpeciesEntry(kv.Key, kv.Value);
        }

        var dto = new WorldSnapshotDto
        {
            Version = SnapshotVersion,
            Parameters = _parameters,
            Tick = _tick,
            InitialMolecules = _initialMolecules,
            CumulativeInflowMolecules = _cumulativeInflowMolecules,
            CumulativeOutflowMolecules = _cumulativeOutflowMolecules,
            EnvironmentDensityRatio = _environmentDensityRatio,
            CurrentInflowScale = 1.0,
            CurrentOutflowRate = _currentOutflowRate,
            BaselineFreePerCell = _baselineFreePerCell,
            RngState = _rng.State,
            NextOrganismSeq = _nextOrganismSeq,
            NextSpeciesSeq = _nextSpeciesSeq,
            PlumePhase = _plumePhase,
            Cells = cells,
            Organisms = orgDtos,
            RecentEvents = _recentEvents.ToArray(),
            KnownSpecies = knownSpecies
        };

        return JsonSerializer.Serialize(dto, WriteJsonOptions);
    }

    public void ImportSnapshotJson(string json)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(json);
        WorldSnapshotDto? dto;
        try
        {
            dto = JsonSerializer.Deserialize<WorldSnapshotDto>(json, ReadJsonOptions);
        }
        catch (JsonException)
        {
            ResetInternal();
            return;
        }

        if (dto is null)
        {
            throw new InvalidOperationException("Failed to deserialize world snapshot.");
        }

        _parameters = NormalizeParameters(dto.Parameters ?? new SimulationParameters());
        ApplyChemistryScales();
        _gridWidth = _parameters.GridWidth;
        _gridHeight = _parameters.GridHeight;

        // Clean reset on legacy snapshot versions (< 6) or missing 3-tier fields.
        if (dto.Version < SnapshotVersion || dto.Organisms is null || dto.Cells is null)
        {
            ResetInternal();
            return;
        }

        int expectedCells = _gridWidth * _gridHeight;
        int cellCount = dto.Cells.Length;
        if (cellCount <= 0 || cellCount != expectedCells)
        {
            ResetInternal();
            return;
        }

        for (int i = 0; i < dto.Organisms.Length; i++)
        {
            var src = dto.Organisms[i];
            if (src is null || src.MembraneBarrierCount is null || src.Macromolecules is null)
            {
                ResetInternal();
                return;
            }
        }

        _cells = new CellState[cellCount];
        for (int i = 0; i < cellCount; i++)
        {
            var src = dto.Cells[i];
            _cells[i] = new CellState
            {
                // Older saves kept lysis debris apart; it is ordinary free molecules now.
                FreeMolecules = WorldBiochemistryHelper.ClampNonNegative(src.FreeMolecules)
                    + WorldBiochemistryHelper.ClampNonNegative(src.DebrisMolecules),
                ColonyMolecules = WorldBiochemistryHelper.ClampNonNegative(src.ColonyMolecules),
                MicroColonyCount = Math.Max(0, src.MicroColonyCount)
            };
        }

        EnsureSpatialBuffers(cellCount);

        _organisms.Clear();
        DisassemblyCount = 0;
        HcDisassemblyCount = 0;
        DivisionCount = 0;
        MembraneWearLossCount = 0;
        int maxOrgSeq = Math.Max(1, dto.NextOrganismSeq);
        for (int i = 0; i < dto.Organisms.Length; i++)
        {
            var src = dto.Organisms[i];
            var macros = new List<MacromoleculeMatrix>(src.Macromolecules!.Length);
            var released = MoleculePool.Empty;
            for (int m = 0; m < src.Macromolecules.Length; m++)
            {
                if (src.Macromolecules[m] is not null)
                {
                    released += AddFragments(macros, src.Macromolecules[m]);
                }
            }

            int membraneCount = Math.Max(0, src.MembraneBarrierCount!.Value);

            var org = new OrganismState
            {
                OrganismId = src.OrganismId,
                SpeciesId = src.SpeciesId,
                SpeciesName = src.SpeciesName,
                GridX = WrapCoord(src.GridX, _gridWidth),
                GridY = WrapCoord(src.GridY, _gridHeight),
                PositionX = Math.Clamp(src.PositionX, 0.0, _gridWidth),
                PositionY = Math.Clamp(src.PositionY, 0.0, _gridHeight),
                AgeTicks = Math.Max(0, src.AgeTicks),
                Generation = Math.Max(1, src.Generation),
                InternalPool = WorldBiochemistryHelper.ClampNonNegative(src.InternalPool) + released,
                MembraneBarrierCount = membraneCount,
                Macromolecules = macros
            };
            org.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(org);

            WorldBiochemistryHelper.ReevaluateOrganismChemistry(org, _chemistry);

            org.EnergyReserve = ComputePhysicalEnergyProjection(org);
            _organisms.Add(org);

            if (TryParseSuffixSeq(org.OrganismId, out int parsedSeq) && parsedSeq + 1 > maxOrgSeq)
            {
                maxOrgSeq = parsedSeq + 1;
            }
        }

        _recentEvents.Clear();
        if (dto.RecentEvents is not null)
        {
            int start = Math.Max(0, dto.RecentEvents.Length - MaxRecentEvents);
            for (int i = start; i < dto.RecentEvents.Length; i++)
            {
                if (dto.RecentEvents[i] is not null)
                {
                    _recentEvents.Add(dto.RecentEvents[i]);
                }
            }
        }

        _knownSpecies.Clear();
        int maxSpeciesSeq = Math.Max(1, dto.NextSpeciesSeq);
        if (dto.KnownSpecies is not null)
        {
            for (int i = 0; i < dto.KnownSpecies.Length; i++)
            {
                var entry = dto.KnownSpecies[i];
                if (!string.IsNullOrWhiteSpace(entry.GenomeSignature) && !string.IsNullOrWhiteSpace(entry.SpeciesId))
                {
                    _knownSpecies[entry.GenomeSignature] = entry.SpeciesId;
                    if (TryParseSpeciesSeq(entry.SpeciesId, out int spSeq) && spSeq + 1 > maxSpeciesSeq)
                    {
                        maxSpeciesSeq = spSeq + 1;
                    }
                }
            }
        }

        for (int i = 0; i < _organisms.Count; i++)
        {
            string sig = WorldBiochemistryHelper.ComputeGenomeSignature(_organisms[i].Macromolecules);
            _knownSpecies.TryAdd(sig, _organisms[i].SpeciesId);
        }

        _tick = Math.Max(0, dto.Tick);
        _initialMolecules = dto.InitialMolecules;
        _cumulativeInflowMolecules = Math.Max(0, dto.CumulativeInflowMolecules);
        _cumulativeOutflowMolecules = Math.Max(0, dto.CumulativeOutflowMolecules);
        _baselineFreePerCell = NonNegative(dto.BaselineFreePerCell, 0.0);
        _environmentDensityRatio = NonNegative(dto.EnvironmentDensityRatio, 1.0);
        _currentOutflowRate = Sanitize(dto.CurrentOutflowRate, 0.0, 1.0, 0.0);
        _plumePhase = double.IsFinite(dto.PlumePhase) ? dto.PlumePhase : 0.0;
        _nextOrganismSeq = maxOrgSeq;
        _nextSpeciesSeq = maxSpeciesSeq;
        _rng = dto.RngState != 0 ? new WorldRng(dto.RngState) : new WorldRng(_parameters.RandomSeed ^ (int)(_tick & 0x7FFFFFFF));
    }

    private void ResetInternal()
    {
        _gridWidth = _parameters.GridWidth;
        _gridHeight = _parameters.GridHeight;
        _tick = 0;
        _cumulativeInflowMolecules = 0;
        _cumulativeOutflowMolecules = 0;
        _plumePhase = 0.0;
        DisassemblyCount = 0;
        HcDisassemblyCount = 0;
        DivisionCount = 0;
        MembraneWearLossCount = 0;
        _nextOrganismSeq = 1;
        _nextSpeciesSeq = 1;
        _organisms.Clear();
        _recentEvents.Clear();
        _knownSpecies.Clear();
        _rng = new WorldRng(_parameters.RandomSeed);

        int count = _gridWidth * _gridHeight;
        _cells = new CellState[count];
        EnsureSpatialBuffers(count);

        double baselineScale = Math.Max(0.0, _parameters.BaselineFreeScale);
        double gradientStrength = Math.Max(0.0, _parameters.SpatialGradientStrength);

        for (int y = 0; y < _gridHeight; y++)
        {
            double ny = _gridHeight > 1 ? (double)y / (_gridHeight - 1) : 0.5;
            for (int x = 0; x < _gridWidth; x++)
            {
                int idx = (y * _gridWidth) + x;
                bool seedColony = ((x + y * 3) % 5) == 0;
                double cellFreeScale = baselineScale;
                if (gradientStrength > 0.0)
                {
                    double nx = _gridWidth > 1 ? (double)x / (_gridWidth - 1) : 0.5;
                    double spatialWave = Math.Sin((nx * Math.PI * 2.0) + (ny * Math.PI * 2.0));
                    cellFreeScale *= Math.Max(0.0, 1.0 + (gradientStrength * spatialWave));
                }

                var free = new MoleculePool(
                    AmphiphilicBarrier: _rng.StochasticRound((7 + _rng.NextInt(3)) * cellFreeScale),
                    CatalyticResidue: _rng.StochasticRound((6 + _rng.NextInt(3)) * cellFreeScale),
                    EnergyCarrier: _rng.StochasticRound((7 + _rng.NextInt(3)) * cellFreeScale),
                    TemplateMonomer: _rng.StochasticRound((6 + _rng.NextInt(3)) * cellFreeScale),
                    RedoxMediator: _rng.StochasticRound((6 + _rng.NextInt(3)) * cellFreeScale),
                    AllostericLigand: _rng.StochasticRound((5 + _rng.NextInt(3)) * cellFreeScale),
                    TransmembraneCarrier: _rng.StochasticRound((5 + _rng.NextInt(2)) * cellFreeScale),
                    HydrolyticCleaver: _rng.StochasticRound((4 + _rng.NextInt(2)) * cellFreeScale));

                var colony = seedColony
                    ? new MoleculePool(1, 1, 1, 1, 1, 1, 0, 0)
                    : MoleculePool.Empty;

                _cells[idx] = new CellState
                {
                    FreeMolecules = free,
                    ColonyMolecules = colony,
                    MicroColonyCount = seedColony ? 1 : 0
                };
            }
        }

        SeedInitialOrganisms();
        _initialMolecules = ComputeCurrentTotalMolecules();

        long freeSum = ComputeTotalFreeMolecules();
        double meanFree = freeSum / (double)Math.Max(1, _cells.Length);
        _baselineFreePerCell = meanFree;
        _environmentDensityRatio = DensityRatio(meanFree);
        _currentOutflowRate = OutflowFraction(meanFree);
    }

    private void SeedInitialOrganisms()
    {
        int seedCount = Math.Clamp(_parameters.CarryingCapacity / 10, 4, Math.Min(16, Math.Max(4, _cells.Length / 16)));
        var seededLineages = new HashSet<string>(StringComparer.Ordinal);

        int cols = Math.Max(2, (int)Math.Ceiling(Math.Sqrt(seedCount * ((double)_gridWidth / Math.Max(1, _gridHeight)))));
        int rows = Math.Max(2, (int)Math.Ceiling((double)seedCount / cols));

        for (int i = 0; i < seedCount; i++)
        {
            int gxCell = i % cols;
            int gyCell = i / cols;
            int x = Math.Clamp((int)Math.Round(((gxCell + 0.5) / cols) * (_gridWidth - 1)), 0, _gridWidth - 1);
            int y = Math.Clamp((int)Math.Round(((gyCell + 0.5) / rows) * (_gridHeight - 1)), 0, _gridHeight - 1);

            var macros = GenerateStarterMacromolecules();
            string signature = WorldBiochemistryHelper.ComputeGenomeSignature(macros);
            string speciesId = GetOrRegisterSpecies(signature, out _);
            seededLineages.Add(speciesId);
            string speciesName = WorldBiochemistryHelper.BuildDynamicSpeciesName(
                ExtractSpeciesSeqOrFallback(speciesId),
                macros,
                _chemistry);

            var starterPool = new MoleculePool(4, 3, 4, 3, 3, 3, 2, 2);
            int initialMembraneAb = starterPool.TotalCount + WorldBiochemistryHelper.ComputeMacromoleculeMoleculeCount(macros);
            var org = new OrganismState
            {
                OrganismId = $"org-{_nextOrganismSeq++}",
                SpeciesId = speciesId,
                SpeciesName = speciesName,
                GridX = x,
                GridY = y,
                PositionX = x + 0.5,
                PositionY = y + 0.5,
                MembraneBarrierCount = initialMembraneAb,
                AgeTicks = _rng.NextInt(10),
                Generation = 1,
                InternalPool = starterPool,
                Macromolecules = macros
            };
            org.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(org);

            WorldBiochemistryHelper.ReevaluateOrganismChemistry(org, _chemistry);
            org.EnergyReserve = ComputePhysicalEnergyProjection(org);
            _organisms.Add(org);
        }

        RecordEvent("Seed", _organisms[0].SpeciesId, $"Seeded {_organisms.Count} 3-tier autopoietic cells across {seededLineages.Count} lineages.");
    }

    private List<MacromoleculeMatrix> GenerateStarterMacromolecules()
    {
        // Fix the random macromolecule count per organism before rejection sampling so 2..5 stays unbiased.
        int macroCount = _rng.NextInt(MinStarterMacromolecules, MaxStarterMacromolecules + 1);
        List<MacromoleculeMatrix>? lastCandidate = null;

        for (int attempt = 0; attempt < MaxStarterSampleAttempts; attempt++)
        {
            var candidate = new List<MacromoleculeMatrix>(macroCount);
            for (int m = 0; m < macroCount; m++)
            {
                AddFragments(candidate, CreateRandomStarterMacromolecule());
            }

            if (TryEvaluateStarterViability(candidate, out bool hasMembrane, out bool hasActiveTransport, out bool hasCatalytic, out bool hasReplication) &&
                hasMembrane && hasActiveTransport && hasCatalytic && hasReplication)
            {
                return candidate;
            }

            lastCandidate = candidate;
        }

        var repaired = new List<MacromoleculeMatrix>();
        foreach (var matrix in RepairStarterMacromoleculesMinimally(lastCandidate!))
        {
            AddFragments(repaired, matrix);
        }

        return repaired;
    }

    private MacromoleculeMatrix CreateRandomStarterMacromolecule()
    {
        for (int attempt = 0; attempt < 16; attempt++)
        {
            int rows = _rng.NextInt(MinStarterMatrixDim, MaxStarterMatrixDim + 1);
            int cols = _rng.NextInt(MinStarterMatrixDim, MaxStarterMatrixDim + 1);
            var cells = new FunctionalMoleculeKind[rows * cols];

            for (int i = 0; i < cells.Length; i++)
            {
                cells[i] = PickKindOrGap();
            }

            var matrix = new MacromoleculeMatrix(rows, cols, cells);
            if (matrix.SplitFragments().Count > 0 &&
                _chemistry.EvaluateMacromolecule(matrix).Stability >= WorldBiochemistryHelper.MinMatrixStability)
            {
                return matrix;
            }
        }

        int fallbackRows = _rng.NextInt(MinStarterMatrixDim, MaxStarterMatrixDim + 1);
        int fallbackCols = _rng.NextInt(MinStarterMatrixDim, MaxStarterMatrixDim + 1);
        var fallbackCells = new FunctionalMoleculeKind[fallbackRows * fallbackCols];
        for (int i = 0; i < fallbackCells.Length; i++)
        {
            fallbackCells[i] = (FunctionalMoleculeKind)_rng.NextInt(1, WorldBiochemistryHelper.FunctionalMoleculeKindCount + 1);
        }

        return new MacromoleculeMatrix(fallbackRows, fallbackCols, fallbackCells);
    }

    private bool TryEvaluateStarterViability(
        IReadOnlyList<MacromoleculeMatrix> macros,
        out bool hasMembrane,
        out bool hasActiveTransport,
        out bool hasCatalytic,
        out bool hasReplication)
    {
        hasMembrane = false;
        hasActiveTransport = false;
        hasCatalytic = false;
        hasReplication = false;
        bool allStable = true;

        for (int i = 0; i < macros.Count; i++)
        {
            var profile = _chemistry.EvaluateMacromolecule(macros[i]);
            if (profile.Stability < WorldBiochemistryHelper.MinMatrixStability)
            {
                allStable = false;
            }

            if (profile.HasMembraneRole) hasMembrane = true;
            if (profile.HasActiveTransportDrive) hasActiveTransport = true;
            if (profile.HasCatalyticRole) hasCatalytic = true;
            if (profile.HasReplicationRole) hasReplication = true;
        }

        return allStable;
    }

    private List<MacromoleculeMatrix> RepairStarterMacromoleculesMinimally(List<MacromoleculeMatrix> macros)
    {
        for (int pass = 0; pass < 16; pass++)
        {
            bool allStable = TryEvaluateStarterViability(
                macros,
                out bool hasMembrane,
                out bool hasActiveTransport,
                out bool hasCatalytic,
                out bool hasReplication);
            if (allStable && hasMembrane && hasActiveTransport && hasCatalytic && hasReplication)
            {
                return macros;
            }

            int membraneIdx = _rng.NextInt(macros.Count);
            if (!hasMembrane || !hasActiveTransport)
            {
                macros[membraneIdx] = InjectAdjacentPair(
                    macros[membraneIdx],
                    FunctionalMoleculeKind.TransmembraneCarrier,
                    FunctionalMoleculeKind.EnergyCarrier);
            }

            if (!hasReplication)
            {
                int replIdx = macros.Count > 1
                    ? (membraneIdx + 1 + _rng.NextInt(macros.Count - 1)) % macros.Count
                    : 0;
                macros[replIdx] = InjectAdjacentPair(
                    macros[replIdx],
                    FunctionalMoleculeKind.TemplateMonomer,
                    FunctionalMoleculeKind.TemplateMonomer);
            }

            if (!hasCatalytic)
            {
                int catIdx = macros.Count > 2
                    ? (membraneIdx + 2 + _rng.NextInt(macros.Count - 2)) % macros.Count
                    : _rng.NextInt(macros.Count);
                FunctionalMoleculeKind partner = _rng.NextInt(3) switch
                {
                    0 => FunctionalMoleculeKind.EnergyCarrier,
                    1 => FunctionalMoleculeKind.RedoxMediator,
                    _ => FunctionalMoleculeKind.AllostericLigand
                };
                macros[catIdx] = InjectAdjacentPair(
                    macros[catIdx],
                    FunctionalMoleculeKind.CatalyticResidue,
                    partner);
            }
        }

        return macros;
    }

    private MacromoleculeMatrix InjectAdjacentPair(
        MacromoleculeMatrix source,
        FunctionalMoleculeKind first,
        FunctionalMoleculeKind second)
    {
        var cells = (FunctionalMoleculeKind[])source.Cells.Clone();
        int rows = source.Rows;
        int cols = source.Columns;
        int r = _rng.NextInt(rows);
        int c = _rng.NextInt(cols);

        Span<int> dirOrder = stackalloc int[4] { 0, 1, 2, 3 };
        _rng.Shuffle(dirOrder);

        for (int i = 0; i < 4; i++)
        {
            var (dx, dy) = CardinalDirs[dirOrder[i]];
            int nr = r + dy;
            int nc = c + dx;
            if ((uint)nr < (uint)rows && (uint)nc < (uint)cols)
            {
                cells[(r * cols) + c] = first;
                cells[(nr * cols) + nc] = second;
                return new MacromoleculeMatrix(rows, cols, cells);
            }
        }

        return new MacromoleculeMatrix(rows, cols, cells);
    }

    private void InjectEnvironmentalInflow(EnvironmentPulse pulse)
    {
        double baselineFreeScale = Math.Max(0.0, _parameters.BaselineFreeScale);
        double scale = Math.Max(0.0, _parameters.InflowMultiplier * baselineFreeScale);
        if (scale <= 0.0 || pulse.MoleculeInflow.TotalCount <= 0)
        {
            return;
        }

        int hotspots = Math.Clamp(pulse.ActiveHotspotCount, 1, Math.Max(1, _cells.Length));

        int halfW = Math.Max(1, _gridWidth / 2);
        int halfH = Math.Max(1, _gridHeight / 2);
        int quadrantOffset = (int)(_tick & 3);

        for (int h = 0; h < hotspots; h++)
        {
            int quadrant = (h + quadrantOffset) & 3;
            var (x, y) = SelectInflowCoordinate(pulse.Pattern, quadrant, h, hotspots, halfW, halfH);
            int idx = (y * _gridWidth) + x;

            var packet = ScaleAndBiasPacket(pulse.MoleculeInflow, scale, x, y);
            if (packet.TotalCount <= 0)
            {
                continue;
            }

            _cells[idx].FreeMolecules += packet;
            _cumulativeInflowMolecules += packet.TotalCount;
        }
    }

    private (int X, int Y) SelectInflowCoordinate(
        InflowPattern pattern,
        int quadrant,
        int spotIndex,
        int totalSpots,
        int halfW,
        int halfH)
    {
        int qxMin = (quadrant & 1) == 0 ? 0 : halfW;
        int qxMax = (quadrant & 1) == 0 ? halfW : _gridWidth;
        int qyMin = (quadrant & 2) == 0 ? 0 : halfH;
        int qyMax = (quadrant & 2) == 0 ? halfH : _gridHeight;

        if (qxMax <= qxMin) { qxMin = 0; qxMax = _gridWidth; }
        if (qyMax <= qyMin) { qyMin = 0; qyMax = _gridHeight; }

        switch (pattern)
        {
            case InflowPattern.ThermalPlume:
            {
                double angle = _plumePhase + ((quadrant * Math.PI) * 0.5) + (spotIndex * 0.61803398875 * Math.PI);
                double cx = 0.5 * (qxMin + qxMax - 1);
                double cy = 0.5 * (qyMin + qyMax - 1);
                double rx = Math.Max(1.0, (qxMax - qxMin) * 0.36);
                double ry = Math.Max(1.0, (qyMax - qyMin) * 0.36);
                int px = Math.Clamp((int)Math.Round(cx + (Math.Cos(angle) * rx)), qxMin, qxMax - 1);
                int py = Math.Clamp((int)Math.Round(cy + (Math.Sin(angle * 1.13) * ry)), qyMin, qyMax - 1);
                return (px, py);
            }

            case InflowPattern.PerimeterFlux:
            {
                int edge = (spotIndex + (int)(_tick & 3)) & 3;
                return edge switch
                {
                    0 => (_rng.NextInt(_gridWidth), 0),
                    1 => (_rng.NextInt(_gridWidth), _gridHeight - 1),
                    2 => (0, _rng.NextInt(_gridHeight)),
                    _ => (_gridWidth - 1, _rng.NextInt(_gridHeight))
                };
            }

            case InflowPattern.PulseBurst:
                return (_rng.NextInt(qxMin, qxMax), _rng.NextInt(qyMin, qyMax));

            case InflowPattern.CircadianWave:
            {
                double wave = 0.5 + (0.5 * Math.Sin((_plumePhase * 0.7) + ((2.0 * Math.PI * spotIndex) / Math.Max(1, totalSpots))));
                int x = Math.Clamp((int)Math.Round(qxMin + ((qxMax - qxMin - 1) * wave)), qxMin, qxMax - 1);
                int y = _rng.NextInt(qyMin, qyMax);
                return (x, y);
            }

            default:
                return (_rng.NextInt(qxMin, qxMax), _rng.NextInt(qyMin, qyMax));
        }
    }

    private MoleculePool ScaleAndBiasPacket(MoleculePool baseInflow, double factor, int x, int y)
    {
        double nx = _gridWidth > 1 ? (double)x / (_gridWidth - 1) : 0.5;
        double ny = _gridHeight > 1 ? (double)y / (_gridHeight - 1) : 0.5;
        double gradientStrength = Math.Max(0.0, _parameters.SpatialGradientStrength);

        // Strict rule: environment inflow ONLY replenishes functional molecules 1..8, NEVER prints DM (9) or SEC (10).
        var scaled = MoleculePool.Empty;
        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            double phaseOffset = (k - 1) * (2.0 * Math.PI / WorldBiochemistryHelper.FunctionalMoleculeKindCount);
            double wave = Math.Sin((nx * Math.PI * 2.0) + (ny * Math.PI * 2.0) + _plumePhase + phaseOffset);
            double weight = Math.Max(0.0, 1.0 + (gradientStrength * wave));
            int amount = _rng.StochasticRound(baseInflow.GetCount(kind) * factor * weight);
            if (amount > 0)
            {
                scaled = scaled.WithCount(kind, amount);
            }
        }

        return scaled;
    }

    // Fraction of a cell's molecules washed out in one tick; rises with local concentration only.
    private double OutflowFraction(double localConcentration)
    {
        double load = _parameters.OutflowRate * Math.Max(0.0, localConcentration);
        return load / (1.0 + load);
    }

    private double DensityRatio(double meanFree) =>
        _baselineFreePerCell > 0.0 ? meanFree / _baselineFreePerCell : 0.0;

    private void ApplyGlobalOutflow()
    {
        long freeSum = 0;
        bool reverse = (_tick & 1) == 1;
        int len = _cells.Length;
        for (int step = 0; step < len; step++)
        {
            int i = reverse ? (len - 1 - step) : step;
            ref var cell = ref _cells[i];
            int localFree = cell.FreeMolecules.TotalCount;
            freeSum += localFree;

            cell.FreeMolecules = WashOut(cell.FreeMolecules, OutflowFraction(localFree));
        }

        double meanFree = freeSum / (double)Math.Max(1, len);
        _environmentDensityRatio = DensityRatio(meanFree);
        _currentOutflowRate = OutflowFraction(meanFree);
    }

    private MoleculePool WashOut(MoleculePool pool, double fraction)
    {
        if (fraction <= 0.0 || pool.TotalCount <= 0)
        {
            return pool;
        }

        var updated = pool;
        for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int count = updated.GetCount(kind);
            if (count <= 0)
            {
                continue;
            }

            int remove = Math.Min(count, _rng.StochasticRound(count * fraction));
            if (remove > 0)
            {
                updated = updated.AddCount(kind, -remove);
                _cumulativeOutflowMolecules += remove;
            }
        }

        return updated;
    }

    private void DiffuseMolecules(EnvironmentPulse pulse)
    {
        if (_cells.Length <= 1)
        {
            return;
        }

        double rawRate = DiffusionRate(pulse);
        if (rawRate <= 0.0)
        {
            return;
        }

        // Sub-step so that rate * FreeDiffusionCoupling never passes pairwise equalization.
        int subSteps = Math.Max(1, (int)Math.Ceiling(rawRate));
        double subRate = rawRate / subSteps;

        for (int step = 0; step < subSteps; step++)
        {
            long parity = _tick + step;
            bool yFirst = (parity & 1) == 1;
            bool revX = (parity & 2) != 0;
            bool revY = (parity & 4) != 0;

            if (yFirst)
            {
                DiffuseAxis(vertical: true, subRate, revX, revY);
                DiffuseAxis(vertical: false, subRate, revX, revY);
            }
            else
            {
                DiffuseAxis(vertical: false, subRate, revX, revY);
                DiffuseAxis(vertical: true, subRate, revX, revY);
            }
        }
    }

    // Ambient diffusion scales the base rate; the ceiling only bounds the sub-step loop.
    private double DiffusionRate(EnvironmentPulse pulse) =>
        Math.Min(MaxRateMagnitude, _parameters.BaseDiffusionRate * (1.0 + NonNegative(pulse.DiffusionRate, 0.0)));

    private void DiffuseAxis(bool vertical, double rate, bool revX, bool revY)
    {
        int w = _gridWidth;
        int h = _gridHeight;

        for (int yi = 0; yi < h; yi++)
        {
            int y = revY ? (h - 1 - yi) : yi;
            for (int xi = 0; xi < w; xi++)
            {
                int x = revX ? (w - 1 - xi) : xi;
                int idx = (y * w) + x;
                int nIdx = vertical
                    ? (((y + 1) % h) * w) + x
                    : (y * w) + ((x + 1) % w);

                if (idx == nIdx)
                {
                    continue;
                }

                ref var a = ref _cells[idx];
                ref var b = ref _cells[nIdx];
                if (a.FreeMolecules.TotalCount == 0 && b.FreeMolecules.TotalCount == 0)
                {
                    continue;
                }

                // Diffusion covers ALL 10 kinds (1..8 + DM + SEC) symmetrically with no deadzone.
                for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int ca = a.FreeMolecules.GetCount(kind);
                    int cb = b.FreeMolecules.GetCount(kind);
                    int diff = ca - cb;
                    if (diff == 0)
                    {
                        continue;
                    }

                    int adiff = Math.Abs(diff);
                    int cap = adiff == 1 ? 1 : adiff / 2;
                    int transfer = Math.Min(cap, _rng.StochasticRound(adiff * rate * FreeDiffusionCoupling));
                    if (transfer > 0)
                    {
                        if (diff > 0)
                        {
                            a.FreeMolecules = a.FreeMolecules.AddCount(kind, -transfer);
                            b.FreeMolecules = b.FreeMolecules.AddCount(kind, transfer);
                        }
                        else
                        {
                            b.FreeMolecules = b.FreeMolecules.AddCount(kind, -transfer);
                            a.FreeMolecules = a.FreeMolecules.AddCount(kind, transfer);
                        }
                    }
                }
            }
        }
    }

    private void StepOrganisms(EnvironmentPulse pulse)
    {
        int initialCount = _organisms.Count;
        if (initialCount == 0)
        {
            return;
        }

        RebuildSpatialIndex();

        if (_shuffledOrgIndices.Length < initialCount)
        {
            _shuffledOrgIndices = new int[Math.Max(initialCount, _shuffledOrgIndices.Length * 2)];
        }

        for (int i = 0; i < initialCount; i++)
        {
            _shuffledOrgIndices[i] = i;
        }

        _rng.Shuffle(_shuffledOrgIndices.AsSpan(0, initialCount));

        double reactionEase = NonNegative(pulse.ReactionEase, 1.0);
        double disturbance = ReadDisturbance(pulse);

        var deadFlags = new bool[initialCount];
        var newborns = new List<OrganismState>();
        Span<int> dirOrder = stackalloc int[4];

        for (int s = 0; s < initialCount; s++)
        {
            int idx = _shuffledOrgIndices[s];
            if (deadFlags[idx])
            {
                continue;
            }

            var org = _organisms[idx];
            org.AgeTicks++;

            int cellIdx = GetCellIndex(org.GridX, org.GridY);
            var metrics = ComputeCellMetrics(org);

            // 1. Organisms in the same cell share the same resource (no SpeciesId comparison).
            int sameCellCount = CountAliveInCell(cellIdx, deadFlags);

            // 2. Transmembrane exchange: passive Fick (1..10), TC GatePermeability[10], active uptake (1..8),
            //    and TC+EC active waste efflux of DM/SEC (clearing osmotic pressure).
            ApplyMembraneExchange(org, ref _cells[cellIdx], metrics, out double osmoticPressure);

            // 3. Environmental free energy capture.
            HarvestEnvironmentalEnergy(org, ref _cells[cellIdx], metrics, reactionEase, sameCellCount);

            // 4. Direct macromolecule catalysis (HasCatalyticRole == true, scaled by 1 + EcEfficiencyBonus).
            //    Never spontaneously degrades structural EC inside macromolecules!
            ExecuteMacromoleculeReactions(org, ref _cells[cellIdx], metrics, reactionEase);

            // 5. HC destruction check against AB protection (may cleave free EC -> SEC or disassemble macro -> DM).
            ApplyHcDestruction(org, metrics);

            // Bonds of exposed molecules give way with time; the macromolecule then comes apart whole.
            if (ApplyDisassembly(org, reactionEase))
            {
                metrics = ComputeCellMetrics(org);
            }

            // 6. Physical basal maintenance (EC -> SEC) & physical membrane AB wear (1/2 DM inside, 1/2 DM outside) + real AB repair.
            double macroMolCount = WorldBiochemistryHelper.ComputeMacromoleculeMoleculeCount(org.Macromolecules);
            double rawDisturbance = disturbance * _parameters.DisturbanceSensitivity;
            double abAttenuation = 1.0 / (1.0 + Math.Max(0.0, metrics.AbProtectionFactor));

            // Basal metabolic EC -> SEC turnover (strictly conserved; no parallel energy-reserve death ledger).
            double basalEcCost = _parameters.MaintenancePerMolecule * macroMolCount;
            int basalEcCycles = Math.Min(org.InternalPool.EnergyCarrier, _rng.StochasticRound(basalEcCost));
            if (basalEcCycles > 0)
            {
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -basalEcCycles);
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, basalEcCycles);
            }

            // Wear = MembraneWearRate * e^(stress - E * B) * AB protection: E is the AB-AB bond strength and
            // B = M / (M + N) now, so a thin membrane holds its molecules less and calm water still wears it.
            // Lost AB -> 1/2 DM in, 1/2 DM out.
            double membraneBond = _parameters.BondScale * _chemistry.GetInteraction(
                FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.AmphiphilicBarrier).BondAffinity;
            double expectedAbLoss = _parameters.MembraneWearRate > 0.0
                ? _parameters.MembraneWearRate
                    * Math.Exp(rawDisturbance + osmoticPressure - (membraneBond * WorldBiochemistryHelper.ComputeBoundaryIntegrity(org)))
                    * abAttenuation
                : 0.0;
            int abLoss = expectedAbLoss > 0.0
                ? _rng.StochasticRound(Math.Min(expectedAbLoss, org.MembraneBarrierCount))
                : 0;
            MembraneWearLossCount += abLoss;
            ApplyMembraneBarrierLoss(org, ref _cells[cellIdx], abLoss);

            // Real AB membrane repair from InternalPool.AmphiphilicBarrier, powered strictly by physical EC -> SEC (no free repair).
            int repairCycles = Math.Min(org.InternalPool.EnergyCarrier, org.InternalPool.AmphiphilicBarrier);
            if (repairCycles > 0)
            {
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -repairCycles);
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, repairCycles);
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, -repairCycles);
                org.MembraneBarrierCount += repairCycles;
            }

            org.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(org);

            // 7. Continuous receptor-mediated hydrolytic cleavage (no binary deadzone, no SpeciesId, no free energy).
            if (org.BoundaryIntegrity > 0.0 && metrics.ExternalHydrolysis > 0.0)
            {
                PerformInterSpeciesCleavage(org, idx, deadFlags, metrics);
            }

            // 8. Lysis check: physical AB membrane exhausted, or all macromolecules disassembled.
            if (org.Macromolecules.Count == 0 || org.MembraneBarrierCount <= 0)
            {
                string lysisReason = org.Macromolecules.Count == 0
                    ? "complete macromolecule disassembly"
                    : (osmoticPressure > rawDisturbance
                        ? "osmotic pressure membrane rupture"
                        : (rawDisturbance > 0.0 ? "disturbance-induced membrane rupture" : "membrane rupture"));
                LyseOrganism(org, ref _cells[cellIdx], lysisReason);
                deadFlags[idx] = true;
                continue;
            }

            // 9. Chemotactic move with shuffled cardinal directions (zero left bias).
            PerformChemotacticMove(org, idx, deadFlags, metrics, dirOrder);

            // 10. Division driven by HasReplicationRole (TM) + EcEfficiencyBonus / EcErrorRateBonus.
            TryDivide(org, deadFlags, newborns, metrics, dirOrder);

            // Read-only physical energy projection for UI / snapshot compatibility.
            org.EnergyReserve = ComputePhysicalEnergyProjection(org);
        }

        for (int i = initialCount - 1; i >= 0; i--)
        {
            if (deadFlags[i])
            {
                _organisms.RemoveAt(i);
            }
        }

        if (newborns.Count > 0)
        {
            _organisms.AddRange(newborns);
        }
    }

    private void ApplyMembraneBarrierLoss(OrganismState org, ref CellState cell, int requestedLoss)
    {
        if (requestedLoss <= 0 || org.MembraneBarrierCount <= 0)
        {
            return;
        }

        int loss = Math.Min(requestedLoss, org.MembraneBarrierCount);
        org.MembraneBarrierCount -= loss;

        // Strictly 1/2 DM into InternalPool, 1/2 DM into cell.FreeMolecules (odd remainder unbiased).
        int inCount = loss / 2;
        int outCount = loss / 2;
        if ((loss & 1) == 1)
        {
            if (_rng.NextDouble() < 0.5) inCount++;
            else outCount++;
        }

        if (inCount > 0)
        {
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.DamagedMolecule, inCount);
        }

        if (outCount > 0)
        {
            cell.FreeMolecules = cell.FreeMolecules.AddCount(FunctionalMoleculeKind.DamagedMolecule, outCount);
        }
    }

    private void ApplyMembraneExchange(
        OrganismState org,
        ref CellState cell,
        CellMetrics metrics,
        out double osmoticPressure)
    {
        double containment = Math.Max(0.0, metrics.Containment);
        int activeBudget = (metrics.HasMembraneRole && metrics.HasActiveTransportDrive && metrics.TransmembraneCarrierCount > 0)
            ? (int)Math.Round(metrics.TransmembraneCarrierCount * (1.0 + Math.Max(0.0, metrics.ActiveTransportEcEfficiency)))
            : 0;
        int activeUsed = 0;

        var free = cell.FreeMolecules;
        var internalPool = org.InternalPool;

        // Without a membrane role the passive rate is k = h * min(U, 1) + (1 - h) * e^(-G * (1 - aff(AB, kind))),
        // h = e^(-M / N) being the bare share: M membrane molecules over the N molecules they enclose, as they are now.
        Span<double> barrierRates = stackalloc double[WorldBiochemistryHelper.TotalMoleculeKindCount];
        if (!metrics.HasMembraneRole)
        {
            int enclosed = internalPool.TotalCount + WorldBiochemistryHelper.ComputeMacromoleculeMoleculeCount(org.Macromolecules);
            double bare = org.MembraneBarrierCount <= 0
                ? 1.0
                : (enclosed <= 0 ? 0.0 : Math.Exp(-org.MembraneBarrierCount / (double)enclosed));
            double open = bare * Math.Min(_parameters.UnsealedMembranePermeability, 1.0);
            for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
            {
                double affinity = _chemistry.GetInteraction(
                    FunctionalMoleculeKind.AmphiphilicBarrier, (FunctionalMoleculeKind)k).BondAffinity;
                barrierRates[k - 1] = Math.Clamp(
                    open + ((1.0 - bare) * Math.Exp(-_parameters.MembraneBarrierHeight * (1.0 - affinity))),
                    0.0,
                    1.0);
            }
        }

        // Symmetric passive Fick diffusion across ALL 10 molecule kinds (no bias, no deadzone, no anti-leak lock).
        for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            double passiveRate;
            if (metrics.HasMembraneRole)
            {
                double gatePerm = Math.Clamp(metrics.GatePermeability[k - 1], 0.0, 1.0);
                passiveRate = Math.Clamp(gatePerm / (1.0 + containment), 0.0, 1.0);
            }
            else
            {
                passiveRate = barrierRates[k - 1];
            }

            int cExt = free.GetCount(kind);
            int cInt = internalPool.GetCount(kind);
            double grad = cExt - cInt;

            if (grad != 0.0)
            {
                int avail = grad > 0.0 ? cExt : cInt;
                if (avail > 0)
                {
                    int absGrad = (int)Math.Abs(grad);
                    int maxMove = Math.Min(avail, absGrad == 1 ? 1 : absGrad / 2);
                    int flux = Math.Min(maxMove, _rng.StochasticRound(absGrad * passiveRate * PassiveFluxScale));
                    if (flux > 0)
                    {
                        if (grad > 0.0)
                        {
                            free = free.AddCount(kind, -flux);
                            internalPool = internalPool.AddCount(kind, flux);
                        }
                        else
                        {
                            internalPool = internalPool.AddCount(kind, -flux);
                            free = free.AddCount(kind, flux);
                        }
                    }
                }
            }
        }

        // Active transport (TC+EC): strictly driven by GatePermeability[0..9] x source concentration and real EC -> SEC.
        double transportCostScale = Math.Max(0.0, _parameters.ActiveTransportCostScale);
        if (activeBudget > 0 && internalPool.EnergyCarrier > 0)
        {
            Span<double> weights = stackalloc double[WorldBiochemistryHelper.TotalMoleculeKindCount];
            while (activeUsed < activeBudget && internalPool.EnergyCarrier > 0)
            {
                double totalWeight = 0.0;
                for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int cExt = free.GetCount(kind);
                    double gate = Math.Clamp(metrics.GatePermeability[k - 1], 0.0, 1.0);
                    double w = cExt > 0 ? cExt * gate : 0.0;
                    weights[k - 1] = w;
                    totalWeight += w;
                }

                if (totalWeight <= 0.0)
                {
                    break;
                }

                var pickedKind = PickWeightedKind(weights, totalWeight);
                if (pickedKind == FunctionalMoleculeKind.None || free.GetCount(pickedKind) <= 0)
                {
                    break;
                }

                bool againstGradient = free.GetCount(pickedKind) <= internalPool.GetCount(pickedKind);
                if (againstGradient)
                {
                    int ecCost = _rng.StochasticRound(transportCostScale);
                    if (ecCost > internalPool.EnergyCarrier)
                    {
                        break;
                    }

                    if (ecCost > 0)
                    {
                        internalPool = internalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -ecCost);
                        internalPool = internalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, ecCost);
                    }
                }

                free = free.AddCount(pickedKind, -1);
                internalPool = internalPool.AddCount(pickedKind, 1);
                activeUsed++;
            }
        }

        // Active efflux (TC+EC): strictly fueled by physical EC -> SEC, weighted by GatePermeability and stability (no hardcoded DM/SEC).
        if (activeBudget > 0 && internalPool.EnergyCarrier > 0 && internalPool.TotalCount > 0)
        {
            var defs = _chemistry.MoleculeDefinitions;
            Span<double> exportWeights = stackalloc double[WorldBiochemistryHelper.TotalMoleculeKindCount];
            int pumped = 0;
            double rawErr = Math.Max(0.0, metrics.ActiveTransportEcErrorRate);
            double errProb = rawErr / (1.0 + rawErr);

            while (pumped < activeBudget && internalPool.EnergyCarrier > 0)
            {
                int effluxEcCost = _rng.StochasticRound(transportCostScale);
                if (effluxEcCost > internalPool.EnergyCarrier)
                {
                    break;
                }

                // Consume physical EC -> SEC first so efflux is strictly fueled by real carriers.
                if (effluxEcCost > 0)
                {
                    internalPool = internalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -effluxEcCost);
                    internalPool = internalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, effluxEcCost);
                }

                double totalWeight = 0.0;
                for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int count = internalPool.GetCount(kind);
                    if (count <= 0)
                    {
                        exportWeights[k - 1] = 0.0;
                        continue;
                    }

                    double gate = Math.Clamp(metrics.GatePermeability[k - 1], 0.0, 1.0);
                    double degSens = defs.TryGetValue(kind, out var def) ? def.DegradationSensitivity : 0.0;
                    double w = count * gate * Math.Max(0.0, 1.0 - degSens);
                    exportWeights[k - 1] = w;
                    totalWeight += w;
                }

                if (totalWeight <= 0.0)
                {
                    // Refund unused fuel cycle (strictly conserved).
                    if (effluxEcCost > 0)
                    {
                        internalPool = internalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, -effluxEcCost);
                        internalPool = internalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, effluxEcCost);
                    }
                    break;
                }

                var exportKind = PickWeightedKind(exportWeights, totalWeight);
                if (exportKind == FunctionalMoleculeKind.None || internalPool.GetCount(exportKind) <= 0)
                {
                    if (effluxEcCost > 0)
                    {
                        internalPool = internalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, -effluxEcCost);
                        internalPool = internalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, effluxEcCost);
                    }
                    break;
                }

                internalPool = internalPool.AddCount(exportKind, -1);
                free = free.AddCount(exportKind, 1);
                pumped++;

                // Smooth error rate: accidental co-export of another internal molecule (strictly conserved).
                if (errProb > 0.0 && _rng.NextDouble() < errProb)
                {
                    var misKind = PickExtractableMolecule(internalPool);
                    if (misKind != FunctionalMoleculeKind.None && internalPool.GetCount(misKind) > 0)
                    {
                        internalPool = internalPool.AddCount(misKind, -1);
                        free = free.AddCount(misKind, 1);
                    }
                }
            }
        }

        // Continuous osmotic pressure derived from (internalTotal - externalTotal), normalized by cell structural scale.
        int internalTotal = internalPool.TotalCount;
        int externalTotal = free.TotalCount;
        double normScale = Math.Max(1.0, org.MembraneBarrierCount + WorldBiochemistryHelper.ComputeMacromoleculeMoleculeCount(org.Macromolecules));
        osmoticPressure = internalTotal > externalTotal
            ? ((internalTotal - externalTotal) / normScale) * _parameters.OsmoticCoefficient
            : 0.0;

        // Smooth physical pressure-relief extrusion when internal pressure exceeds external (strictly conserved).
        if (osmoticPressure > 0.0 && internalTotal > 0)
        {
            double reliefProb = osmoticPressure / (1.0 + osmoticPressure);
            if (_rng.NextDouble() < reliefProb)
            {
                var extruded = PickExtractableMolecule(internalPool);
                // Pressure still has to get the molecule through the membrane.
                if (extruded != FunctionalMoleculeKind.None &&
                    (metrics.HasMembraneRole || _rng.NextDouble() < barrierRates[(int)extruded - 1]))
                {
                    internalPool = internalPool.AddCount(extruded, -1);
                    free = free.AddCount(extruded, 1);
                }
            }
        }

        cell.FreeMolecules = free;
        org.InternalPool = internalPool;
    }

    private FunctionalMoleculeKind PickWeightedKind(ReadOnlySpan<double> weights, double totalWeight)
    {
        if (totalWeight <= 0.0)
        {
            return FunctionalMoleculeKind.None;
        }

        double roll = _rng.NextDouble() * totalWeight;
        double accum = 0.0;
        for (int i = 0; i < weights.Length; i++)
        {
            if (weights[i] <= 0.0)
            {
                continue;
            }

            accum += weights[i];
            if (roll <= accum)
            {
                return (FunctionalMoleculeKind)(i + 1);
            }
        }

        for (int i = weights.Length - 1; i >= 0; i--)
        {
            if (weights[i] > 0.0)
            {
                return (FunctionalMoleculeKind)(i + 1);
            }
        }

        return FunctionalMoleculeKind.None;
    }

    private double ComputePhysicalEnergyProjection(OrganismState org)
    {
        double poolEnergy = WorldBiochemistryHelper.ComputeCellEnergyDensity(org.InternalPool, _chemistry);
        double abEnergy = _chemistry.MoleculeDefinitions.TryGetValue(FunctionalMoleculeKind.AmphiphilicBarrier, out var abDef)
            ? org.MembraneBarrierCount * abDef.BaseEnergyContent
            : 0.0;
        return Math.Max(0.0, poolEnergy + abEnergy);
    }

    private void HarvestEnvironmentalEnergy(
        OrganismState org,
        ref CellState cell,
        CellMetrics metrics,
        double reactionEase,
        int sameCellCount)
    {
        // Environmental free energy cannot appear out of thin air: it couples to real SEC -> EC recharging
        // driven by ambient reactionEase, free energy density, and catalytic/redox capacity.
        if (org.InternalPool.SpentEnergyCarrier <= 0 || metrics.EnergyHarvestDrive <= 0.0)
        {
            return;
        }

        double cellEnergy = WorldBiochemistryHelper.ComputeCellEnergyDensity(cell.FreeMolecules, _chemistry);
        double densityTerm = cellEnergy / (1.0 + cellEnergy);
        double drive = (_parameters.EnvironmentalChargeRate * reactionEase * metrics.EnergyHarvestDrive * densityTerm * (1.0 + metrics.MeanStability)) / Math.Max(1, sameCellCount);
        double chargeProb = drive / (1.0 + drive);

        if (_rng.NextDouble() < chargeProb)
        {
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, -1);
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, 1);
        }
    }

    private void ExecuteMacromoleculeReactions(
        OrganismState org,
        ref CellState cell,
        CellMetrics metrics,
        double reactionEase)
    {
        _ = metrics;
        double baseScale = _parameters.BaseReactionRate;
        double ecRiskRewardScale = Math.Max(0.0, _parameters.EcRiskRewardScale);
        double cellEnergy = WorldBiochemistryHelper.ComputeCellEnergyDensity(cell.FreeMolecules, _chemistry);
        double ambientEnergyDensityTerm = cellEnergy / (1.0 + cellEnergy);

        for (int m = 0; m < org.Macromolecules.Count; m++)
        {
            var profile = _chemistry.EvaluateMacromolecule(org.Macromolecules[m]);
            if (!profile.HasCatalyticRole)
            {
                continue;
            }

            double ecSpeedBoost = 1.0 + (Math.Max(0.0, profile.EcEfficiencyBonus) * ecRiskRewardScale);
            double rawErr = Math.Max(0.0, profile.EcErrorRateBonus) * ecRiskRewardScale;
            double errorChance = rawErr / (1.0 + rawErr);
            var reactions = profile.Reactions;

            for (int r = 0; r < reactions.Count; r++)
            {
                var rx = reactions[r];
                if (!org.InternalPool.ContainsAtLeast(rx.Inputs))
                {
                    continue;
                }

                bool isRechargeReaction = rx.Inputs.SpentEnergyCarrier > 0 && rx.Outputs.EnergyCarrier > 0 && rx.EnergyDelta < 0.0;
                bool consumeCoupledEc = false;
                if (rx.EnergyDelta < 0.0 && !isRechargeReaction)
                {
                    if (rx.Inputs.EnergyCarrier == 0 && org.InternalPool.EnergyCarrier > 0)
                    {
                        consumeCoupledEc = true;
                    }
                    else if (rx.Inputs.EnergyCarrier == 0)
                    {
                        continue;
                    }
                }

                // Arrhenius factor on the reaction's own activation barrier.
                double rawDrive = Math.Max(
                    0.0,
                    (baseScale + rx.BaseRate) * reactionEase * ecSpeedBoost * Math.Exp(-rx.ActivationThreshold));
                double fireChance = rawDrive / (1.0 + rawDrive);
                if (isRechargeReaction)
                {
                    fireChance *= ambientEnergyDensityTerm;
                }

                if (fireChance <= 0.0 || _rng.NextDouble() >= fireChance)
                {
                    continue;
                }

                // Strict molecule conservation + exact second-law EnergyDelta (never spontaneously degrades structural EC).
                var nextPool = (org.InternalPool - rx.Inputs) + rx.Outputs;
                if (consumeCoupledEc)
                {
                    nextPool = nextPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -1);
                    nextPool = nextPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, 1);
                }

                // Optional EC error rate: divert 1 free EC -> SEC or 1 functional output -> DM (strictly conserved).
                if (errorChance > 0.0 && _rng.NextDouble() < errorChance)
                {
                    if (rx.Inputs.EnergyCarrier > 0 && nextPool.EnergyCarrier > 0)
                    {
                        nextPool = nextPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -1);
                        nextPool = nextPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, 1);
                    }
                    else
                    {
                        var mis = PickRandomFunctionalMolecule(rx.Outputs);
                        if (mis != FunctionalMoleculeKind.None && nextPool.GetCount(mis) > 0)
                        {
                            nextPool = nextPool.AddCount(mis, -1);
                            nextPool = nextPool.AddCount(FunctionalMoleculeKind.DamagedMolecule, 1);
                        }
                    }
                }

                org.InternalPool = nextPool;
            }
        }
    }

    private void ApplyHcDestruction(OrganismState org, CellMetrics metrics)
    {
        if (metrics.HcDestructionFactor <= 0.0)
        {
            return;
        }

        // The barrier shields only as far as it covers the cell.
        double protection = metrics.AbProtectionFactor * org.BoundaryIntegrity;
        double netHazard = metrics.HcDestructionFactor - protection;
        if (netHazard <= 0.0)
        {
            return;
        }

        // Unshielded HC can cleave free EC -> SEC (strictly conserved, smooth saturation).
        if (org.InternalPool.EnergyCarrier > 0 && _rng.NextDouble() < (netHazard / (1.0 + netHazard)))
        {
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -1);
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, 1);
        }

        // Disassemble 1 macromolecule back into InternalPool.DM (no last-macromolecule immunity; strictly conserved).
        if (org.Macromolecules.Count == 0)
        {
            return;
        }

        int victimIdx = _rng.NextInt(org.Macromolecules.Count);
        var victim = org.Macromolecules[victimIdx];
        // The more stable the bonds of the picked macromolecule, the harder it is to cut.
        double disasmDrive = netHazard * (1.0 - _chemistry.EvaluateMacromolecule(victim).Stability);
        if (_rng.NextDouble() < (disasmDrive / (1.0 + disasmDrive)))
        {
            int totalMol = victim.GetMoleculeCost().TotalCount;
            org.Macromolecules.RemoveAt(victimIdx);
            HcDisassemblyCount++;
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.DamagedMolecule, totalMol);
            WorldBiochemistryHelper.ReevaluateOrganismChemistry(org, _chemistry);
        }
    }

    // Each macromolecule is rolled once per tick and comes apart whole, the way it was assembled.
    // Every bond adds k = BondBreakRate * ReactionEase * d * e * exp(-ActivationScale * Eb), and P = 1 - exp(-sum k):
    // d is the mean degradation sensitivity of its two ends, e the share of them on the outside, and Eb the same
    // barrier a reaction has to cross (bond strength lowered by the structure's mean catalytic lowering).
    private bool ApplyDisassembly(OrganismState org, double reactionEase)
    {
        double drive = _parameters.BondBreakRate * reactionEase;
        if (!(drive > 0.0))
        {
            return false;
        }

        var released = MoleculePool.Empty;
        int kept = 0;
        for (int m = 0; m < org.Macromolecules.Count; m++)
        {
            var matrix = org.Macromolecules[m];
            double hazard = drive * ComputeBondExposure(matrix);
            if (hazard > 0.0 && _rng.NextDouble() < 1.0 - Math.Exp(-hazard))
            {
                released += DegradeMolecules(matrix);
                DisassemblyCount++;
            }
            else
            {
                org.Macromolecules[kept++] = matrix;
            }
        }

        if (kept == org.Macromolecules.Count)
        {
            return false;
        }

        org.Macromolecules.RemoveRange(kept, org.Macromolecules.Count - kept);
        org.InternalPool += released;
        WorldBiochemistryHelper.ReevaluateOrganismChemistry(org, _chemistry);
        return true;
    }

    // Sum over bonds of d * e * exp(-ActivationScale * Eb).
    private double ComputeBondExposure(MacromoleculeMatrix matrix)
    {
        var cells = matrix.Cells;
        int rows = matrix.Rows;
        int cols = matrix.Columns;

        double loweringSum = 0.0;
        int bonds = 0;
        for (int i = 0; i < cells.Length; i++)
        {
            if (cells[i] == FunctionalMoleculeKind.None)
            {
                continue;
            }

            if ((i % cols) + 1 < cols && cells[i + 1] != FunctionalMoleculeKind.None)
            {
                loweringSum += _chemistry.GetInteraction(cells[i], cells[i + 1]).ActivationLowering;
                bonds++;
            }

            if (i + cols < cells.Length && cells[i + cols] != FunctionalMoleculeKind.None)
            {
                loweringSum += _chemistry.GetInteraction(cells[i], cells[i + cols]).ActivationLowering;
                bonds++;
            }
        }

        if (bonds == 0)
        {
            return 0.0;
        }

        double barrierScale = _parameters.ActivationScale * _parameters.BondScale * (1.0 - (loweringSum / bonds));
        var defs = _chemistry.MoleculeDefinitions;
        double sum = 0.0;

        for (int i = 0; i < cells.Length; i++)
        {
            if (cells[i] == FunctionalMoleculeKind.None)
            {
                continue;
            }

            if ((i % cols) + 1 < cols && cells[i + 1] != FunctionalMoleculeKind.None)
            {
                AddBond(i, i + 1);
            }

            if (i + cols < cells.Length && cells[i + cols] != FunctionalMoleculeKind.None)
            {
                AddBond(i, i + cols);
            }
        }

        return sum;

        void AddBond(int a, int b)
        {
            double exposed = ((IsOuter(a) ? 1.0 : 0.0) + (IsOuter(b) ? 1.0 : 0.0)) * 0.5;
            if (exposed <= 0.0)
            {
                return;
            }

            var kindA = matrix.Cells[a];
            var kindB = matrix.Cells[b];
            double sensitivity = 0.5 * (
                (defs.TryGetValue(kindA, out var da) ? da.DegradationSensitivity : 0.0) +
                (defs.TryGetValue(kindB, out var db) ? db.DegradationSensitivity : 0.0));
            double affinity = _chemistry.GetInteraction(kindA, kindB).BondAffinity;
            sum += sensitivity * exposed * Math.Exp(-barrierScale * affinity);
        }

        // Touches a gap or the frame edge.
        bool IsOuter(int i)
        {
            int r = i / cols;
            int c = i % cols;
            var all = matrix.Cells;
            return r == 0 || r == rows - 1 || c == 0 || c == cols - 1 ||
                all[i - 1] == FunctionalMoleculeKind.None || all[i + 1] == FunctionalMoleculeKind.None ||
                all[i - cols] == FunctionalMoleculeKind.None || all[i + cols] == FunctionalMoleculeKind.None;
        }
    }

    // What a dismantled macromolecule leaves: each molecule turns into DM by its own degradation sensitivity.
    private MoleculePool DegradeMolecules(MacromoleculeMatrix matrix)
    {
        var defs = _chemistry.MoleculeDefinitions;
        var released = MoleculePool.Empty;
        var cells = matrix.Cells;

        for (int i = 0; i < cells.Length; i++)
        {
            if (cells[i] == FunctionalMoleculeKind.None)
            {
                continue;
            }

            double sensitivity = defs.TryGetValue(cells[i], out var def) ? def.DegradationSensitivity : 0.0;
            released = released.AddCount(
                _rng.NextDouble() < sensitivity ? FunctionalMoleculeKind.DamagedMolecule : cells[i],
                1);
        }

        return released;
    }

    // Adds the connected pieces of a matrix and returns the molecules that belong to none of them.
    private static MoleculePool AddFragments(List<MacromoleculeMatrix> into, MacromoleculeMatrix matrix)
    {
        var loose = matrix.GetMoleculeCost();
        foreach (var fragment in matrix.SplitFragments())
        {
            into.Add(fragment);
            loose -= fragment.GetMoleculeCost();
        }

        return loose;
    }

    // Draw over the functional kinds (weight 1 each) and the gap (weight GapWeight).
    private FunctionalMoleculeKind PickKindOrGap()
    {
        double gap = _parameters.GapWeight;
        double roll = _rng.NextDouble() * (WorldBiochemistryHelper.FunctionalMoleculeKindCount + gap);
        return roll < gap
            ? FunctionalMoleculeKind.None
            : (FunctionalMoleculeKind)Math.Min(1 + (int)(roll - gap), WorldBiochemistryHelper.FunctionalMoleculeKindCount);
    }

    // Pool draw where the gap weighs GapWeight times one average kind (pool total / number of kinds).
    private FunctionalMoleculeKind PickMoleculeOrGap(MoleculePool pool)
    {
        int total = pool.TotalCount;
        if (total <= 0)
        {
            return FunctionalMoleculeKind.None;
        }

        double gap = _parameters.GapWeight * total / WorldBiochemistryHelper.TotalMoleculeKindCount;
        return _rng.NextDouble() * (total + gap) < gap
            ? FunctionalMoleculeKind.None
            : PickExtractableMolecule(pool);
    }

    private void PerformInterSpeciesCleavage(
        OrganismState attacker,
        int attackerIdx,
        bool[] deadFlags,
        CellMetrics attackerMetrics)
    {
        // Attack probability is continuous in BoundaryIntegrity * ExternalHydrolysis (zero deadzone).
        double externalHydrolysis = attackerMetrics.ExternalHydrolysis;
        double attackDrive = attacker.BoundaryIntegrity * externalHydrolysis;
        double attackChance = attackDrive / (1.0 + attackDrive);
        if (_rng.NextDouble() > attackChance)
        {
            return;
        }

        // Attack requires real physical EC -> SEC fuel (no abstract EnergyReserve attack fuel).
        if (attacker.InternalPool.EnergyCarrier <= 0)
        {
            return;
        }

        int targetIdx = FindCleavageTarget(attacker, attackerIdx, deadFlags);
        if (targetIdx < 0)
        {
            return;
        }

        var target = _organisms[targetIdx];
        var targetMetrics = ComputeCellMetrics(target);

        // Continuous biochemical receptor recognition from AlGateSensitivity and membrane compatibility (no binary AL switch).
        double compat = WorldBiochemistryHelper.ComputeMembraneCompatibility(attacker, target, _chemistry);
        double attackerGate = attackerMetrics.AlGateSensitivity;
        double spareChance = attackerGate * (compat * compat);
        if (_rng.NextDouble() < spareChance)
        {
            return;
        }

        // Consume real EC -> SEC to drive cleavage.
        attacker.InternalPool = attacker.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -1);
        attacker.InternalPool = attacker.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, 1);

        if (_rng.NextDouble() < (1.0 - attackerGate))
        {
            int aCellIdx = GetCellIndex(attacker.GridX, attacker.GridY);
            ApplyMembraneBarrierLoss(attacker, ref _cells[aCellIdx], 1);
        }

        // Continuous extraction amount (no binary >= 0.48 step).
        int desiredExtract = _rng.StochasticRound(1.0 + externalHydrolysis);
        int extracted = 0;

        for (int n = 0; n < desiredExtract; n++)
        {
            var kind = PickExtractableMolecule(target.InternalPool);
            if (kind == FunctionalMoleculeKind.None)
            {
                break;
            }

            target.InternalPool = target.InternalPool.AddCount(kind, -1);
            attacker.InternalPool = attacker.InternalPool.AddCount(kind, 1);
            extracted++;
        }

        // Hydrolytic damage physically wears target membrane AB into 1/2 DM inside + 1/2 DM outside.
        double targetDefense = targetMetrics.Containment * target.BoundaryIntegrity;
        int tCellIdx = GetCellIndex(target.GridX, target.GridY);
        int barrierDamage = Math.Max(1, _rng.StochasticRound((1.0 + externalHydrolysis) / (1.0 + targetDefense)));
        ApplyMembraneBarrierLoss(target, ref _cells[tCellIdx], barrierDamage);
        target.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(target);

        if (extracted > 0)
        {
            RecordEvent(
                "Cleavage",
                attacker.SpeciesId,
                $"{attacker.OrganismId} cleaved {extracted} mol from {target.OrganismId} (compat={compat:F2}, dmg={barrierDamage}).");
        }
    }

    private int FindCleavageTarget(OrganismState attacker, int attackerIdx, bool[] deadFlags)
    {
        int centerCell = GetCellIndex(attacker.GridX, attacker.GridY);
        int candidate = FindCandidateInCell(centerCell, attackerIdx, deadFlags);
        if (candidate >= 0)
        {
            return candidate;
        }

        Span<int> dirs = stackalloc int[4] { 0, 1, 2, 3 };
        _rng.Shuffle(dirs);
        for (int d = 0; d < 4; d++)
        {
            var (dx, dy) = CardinalDirs[dirs[d]];
            int nx = WrapCoord(attacker.GridX + dx, _gridWidth);
            int ny = WrapCoord(attacker.GridY + dy, _gridHeight);
            candidate = FindCandidateInCell((ny * _gridWidth) + nx, attackerIdx, deadFlags);
            if (candidate >= 0)
            {
                return candidate;
            }
        }

        return -1;
    }

    private int FindCandidateInCell(int cellIdx, int attackerIdx, bool[] deadFlags)
    {
        int head = _cellHead[cellIdx];
        int chosen = -1;
        int seen = 0;

        while (head >= 0)
        {
            if (head != attackerIdx && !deadFlags[head] && _organisms[head].InternalPool.TotalCount > 0)
            {
                seen++;
                if (_rng.NextInt(seen) == 0)
                {
                    chosen = head;
                }
            }

            head = _orgNext[head];
        }

        return chosen;
    }

    private FunctionalMoleculeKind PickExtractableMolecule(MoleculePool pool)
    {
        int total = pool.TotalCount;
        if (total <= 0)
        {
            return FunctionalMoleculeKind.None;
        }

        int roll = _rng.NextInt(total);
        int accum = 0;
        for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int count = pool.GetCount(kind);
            if (count <= 0)
            {
                continue;
            }

            accum += count;
            if (roll < accum)
            {
                return kind;
            }
        }

        return pool.GetDominantKind();
    }

    private FunctionalMoleculeKind PickRandomFunctionalMolecule(MoleculePool pool)
    {
        int total = 0;
        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount; k++)
        {
            total += pool.GetCount((FunctionalMoleculeKind)k);
        }

        if (total <= 0)
        {
            return FunctionalMoleculeKind.None;
        }

        int roll = _rng.NextInt(total);
        int accum = 0;
        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int count = pool.GetCount(kind);
            if (count <= 0)
            {
                continue;
            }

            accum += count;
            if (roll < accum)
            {
                return kind;
            }
        }

        return FunctionalMoleculeKind.None;
    }

    private void PerformChemotacticMove(
        OrganismState org,
        int orgIdx,
        bool[] deadFlags,
        CellMetrics metrics,
        Span<int> dirOrder)
    {
        double motilityDrive = Math.Max(0.0, metrics.MotilityDrive);
        int currentCell = GetCellIndex(org.GridX, org.GridY);

        // Active chemotactic motility requires real motility drive AND real EC -> SEC fuel.
        if (motilityDrive > 0.0 && org.InternalPool.EnergyCarrier > 0)
        {
            double moveChance = motilityDrive / (1.0 + motilityDrive);
            if (_rng.NextDouble() > moveChance)
            {
                return;
            }

            dirOrder[0] = 0;
            dirOrder[1] = 1;
            dirOrder[2] = 2;
            dirOrder[3] = 3;
            _rng.Shuffle(dirOrder);

            double bestScore = ScoreChemotaxisCell(org, metrics, currentCell, isCurrent: true);
            int bestX = org.GridX;
            int bestY = org.GridY;
            int bestCell = currentCell;
            int ties = 1;

            for (int i = 0; i < 4; i++)
            {
                var (dx, dy) = CardinalDirs[dirOrder[i]];
                int nx = WrapCoord(org.GridX + dx, _gridWidth);
                int ny = WrapCoord(org.GridY + dy, _gridHeight);
                int nCell = (ny * _gridWidth) + nx;

                double score = ScoreChemotaxisCell(org, metrics, nCell, isCurrent: false);
                // Equal scores are chosen among uniformly.
                if (score > bestScore)
                {
                    ties = 1;
                }
                else if (score != bestScore || _rng.NextInt(++ties) != 0)
                {
                    continue;
                }

                {
                    bestScore = score;
                    bestX = nx;
                    bestY = ny;
                    bestCell = nCell;
                }
            }

            if (bestCell != currentCell)
            {
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -1);
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, 1);
                MoveOrganismCellIndex(orgIdx, currentCell, bestCell, deadFlags);
                org.GridX = bestX;
                org.GridY = bestY;
                org.PositionX = bestX + 0.5;
                org.PositionY = bestY + 0.5;
            }

            return;
        }

        // Without active motility drive or EC, only weak unbiased Brownian thermal drift occurs.
        if (_rng.NextDouble() < _parameters.BrownianDriftProbability)
        {
            var (dx, dy) = CardinalDirs[_rng.NextInt(4)];
            int nx = WrapCoord(org.GridX + dx, _gridWidth);
            int ny = WrapCoord(org.GridY + dy, _gridHeight);
            int nCell = (ny * _gridWidth) + nx;
            MoveOrganismCellIndex(orgIdx, currentCell, nCell, deadFlags);
            org.GridX = nx;
            org.GridY = ny;
            org.PositionX = nx + 0.5;
            org.PositionY = ny + 0.5;
        }
    }

    private double ScoreChemotaxisCell(OrganismState org, CellMetrics metrics, int cellIdx, bool isCurrent)
    {
        ref readonly var cell = ref _cells[cellIdx];
        double sensorScore = 0.0;
        int sharers = _cellCount[cellIdx] + (isCurrent ? 0 : 1);

        // Sense ALL 10 molecules solely through membrane GatePermeability[0..9] and concentration gradient.
        for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            double gate = Math.Clamp(metrics.GatePermeability[k - 1], 0.0, 1.0);
            if (gate <= 0.0)
            {
                continue;
            }

            int ext = cell.FreeMolecules.GetCount(kind);
            int internalCount = org.InternalPool.GetCount(kind);
            sensorScore += gate * (((double)ext / Math.Max(1, sharers)) - internalCount);
        }

        return sensorScore;
    }

    private void TryDivide(
        OrganismState org,
        bool[] deadFlags,
        List<OrganismState> newborns,
        CellMetrics metrics,
        Span<int> dirOrder)
    {
        _ = deadFlags;
        int memorySafetyPopLimit = Math.Max(2048, _parameters.CarryingCapacity);
        if (_organisms.Count + newborns.Count >= memorySafetyPopLimit)
        {
            return;
        }

        if (org.InternalPool.EnergyCarrier < 1)
        {
            return;
        }

        // Template-driven division requires HasReplicationRole (TM pairing). No floor probability when absent.
        if (!metrics.HasReplicationRole || metrics.ReplicationThroughput <= 0.0)
        {
            return;
        }

        double divDrive = metrics.ReplicationThroughput * (1.0 + Math.Max(0.0, metrics.ReplicationEcEfficiency));
        double divChance = divDrive / (1.0 + divDrive);
        if (_rng.NextDouble() > divChance)
        {
            return;
        }

        var (daughterMacros, mutationEventKind, mutationNote) = BuildDaughterMacromolecules(org, metrics);
        var macroCost = WorldBiochemistryHelper.ComputeMacromoleculesCost(daughterMacros);

        // Division consumes 1 EC -> SEC per daughter macromolecule (strictly conserved).
        int divisionEcCost = Math.Max(1, daughterMacros.Count);
        bool hasEnoughEc = org.InternalPool.EnergyCarrier >= divisionEcCost;
        var fueledPool = hasEnoughEc
            ? org.InternalPool
                .AddCount(FunctionalMoleculeKind.EnergyCarrier, -divisionEcCost)
                .AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, divisionEcCost)
            : org.InternalPool;

        if (!hasEnoughEc || !fueledPool.ContainsAtLeast(macroCost))
        {
            daughterMacros = new List<MacromoleculeMatrix>(org.Macromolecules);
            mutationEventKind = null;
            mutationNote = null;
            macroCost = WorldBiochemistryHelper.ComputeMacromoleculesCost(daughterMacros);
            divisionEcCost = Math.Max(1, daughterMacros.Count);
            if (org.InternalPool.EnergyCarrier < divisionEcCost)
            {
                return;
            }

            fueledPool = org.InternalPool
                .AddCount(FunctionalMoleculeKind.EnergyCarrier, -divisionEcCost)
                .AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, divisionEcCost);

            if (!fueledPool.ContainsAtLeast(macroCost))
            {
                return;
            }
        }

        var remainingAfterMacros = fueledPool - macroCost;
        // Proportionally split all molecules (including HC, DM, SEC) from parent InternalPool with strict conservation.
        var daughterPool = MoleculePool.Empty;
        for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int avail = remainingAfterMacros.GetCount(kind);
            if (avail <= 0)
            {
                continue;
            }

            int share = avail / 2;
            if ((avail & 1) == 1 && _rng.NextDouble() < 0.5)
            {
                share++;
            }

            if (share > 0)
            {
                daughterPool = daughterPool.WithCount(kind, share);
            }
        }

        var leftover = remainingAfterMacros - daughterPool;
        // Real physical AB membrane split between parent and daughter.
        // Halved between parent and daughter; an odd molecule stays with the parent.
        int daughterMembraneFromParent = org.MembraneBarrierCount / 2;
        if (daughterMembraneFromParent <= 0)
        {
            return;
        }

        // Strict conservation across all pools and physical membrane AB (including divisionEcCost EC -> SEC division drive).
        org.InternalPool = leftover;
        org.MembraneBarrierCount -= daughterMembraneFromParent;
        org.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(org);
        org.EnergyReserve = ComputePhysicalEnergyProjection(org);

        var (nx, ny) = ChooseDivisionTargetCell(org.GridX, org.GridY, dirOrder);

        string genomeSignature = WorldBiochemistryHelper.ComputeGenomeSignature(daughterMacros);
        string speciesId = GetOrRegisterSpecies(genomeSignature, out bool isNewSpecies);
        string speciesName = WorldBiochemistryHelper.BuildDynamicSpeciesName(
            ExtractSpeciesSeqOrFallback(speciesId),
            daughterMacros,
            _chemistry);

        var daughter = new OrganismState
        {
            OrganismId = $"org-{_nextOrganismSeq++}",
            SpeciesId = speciesId,
            SpeciesName = speciesName,
            GridX = nx,
            GridY = ny,
            PositionX = nx + 0.5,
            PositionY = ny + 0.5,
            MembraneBarrierCount = daughterMembraneFromParent,
            AgeTicks = 0,
            Generation = org.Generation + 1,
            InternalPool = daughterPool,
            Macromolecules = daughterMacros
        };
        daughter.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(daughter);

        WorldBiochemistryHelper.ReevaluateOrganismChemistry(daughter, _chemistry);
        daughter.EnergyReserve = ComputePhysicalEnergyProjection(daughter);
        newborns.Add(daughter);
        DivisionCount++;

        int targetCell = (ny * _gridWidth) + nx;
        _cellCount[targetCell]++;

        if (mutationEventKind == "MacroGain")
        {
            RecordEvent("MacroGain", speciesId, $"{org.OrganismId} -> {daughter.OrganismId} gained macromolecule ({daughterMacros.Count}M): {mutationNote}");
        }
        else if (isNewSpecies)
        {
            RecordEvent("Speciation", speciesId, $"{org.OrganismId} speciated into {daughter.OrganismId} ({speciesId}, {daughterMacros.Count}M, Gen {daughter.Generation}).");
        }
        else if (mutationEventKind == "Mutation")
        {
            RecordEvent("Mutation", speciesId, $"{org.OrganismId} -> {daughter.OrganismId} mutated: {mutationNote}");
        }
        else
        {
            RecordEvent("Division", speciesId, $"{org.OrganismId} divided into {daughter.OrganismId} (Gen {daughter.Generation}, {daughterMacros.Count}M).");
        }
    }

    private (int X, int Y) ChooseDivisionTargetCell(int px, int py, Span<int> dirOrder)
    {
        Span<int> mooreOrder = stackalloc int[8] { 0, 1, 2, 3, 4, 5, 6, 7 };
        _rng.Shuffle(mooreOrder);

        int parentCell = (py * _gridWidth) + px;
        int bestX = px;
        int bestY = py;
        int bestCount = _cellCount[parentCell] + 1;

        dirOrder[0] = 0; dirOrder[1] = 1; dirOrder[2] = 2; dirOrder[3] = 3;
        _rng.Shuffle(dirOrder);

        for (int i = 0; i < 4; i++)
        {
            var (dx, dy) = CardinalDirs[dirOrder[i]];
            int nx = WrapCoord(px + dx, _gridWidth);
            int ny = WrapCoord(py + dy, _gridHeight);
            int c = _cellCount[(ny * _gridWidth) + nx];
            if (c < bestCount)
            {
                bestCount = c;
                bestX = nx;
                bestY = ny;
                if (bestCount == 0)
                {
                    return (bestX, bestY);
                }
            }
        }

        for (int i = 0; i < 8; i++)
        {
            var (dx, dy) = MooreDirs[mooreOrder[i]];
            int nx = WrapCoord(px + dx, _gridWidth);
            int ny = WrapCoord(py + dy, _gridHeight);
            int c = _cellCount[(ny * _gridWidth) + nx];
            if (c < bestCount)
            {
                bestCount = c;
                bestX = nx;
                bestY = ny;
                if (bestCount == 0)
                {
                    return (bestX, bestY);
                }
            }
        }

        return (bestX, bestY);
    }

    private (List<MacromoleculeMatrix> Macros, string? EventKind, string? Note) BuildDaughterMacromolecules(
        OrganismState parent,
        CellMetrics metrics)
    {
        var clones = new List<MacromoleculeMatrix>(parent.Macromolecules);
        // Spontaneous mutation and the divider's own error are independent events.
        double errorOdds = Math.Max(0.0, metrics.ReplicationEcErrorRate);
        double errorChance = errorOdds / (1.0 + errorOdds);
        double mutChance = 1.0 - ((1.0 - _parameters.MutationChance) * (1.0 - errorChance));
        if (_rng.NextDouble() >= mutChance || clones.Count == 0)
        {
            return (clones, null, null);
        }

        // Mutation type (gain, point, resize) is unbiased.
        int mutationType = _rng.NextInt(3);

        if (clones.Count < MemorySafetyMaxMacromolecules && mutationType == 0 && RollAssembly(parent, metrics))
        {
            var newMacro = TrySynthesizeAuxiliaryMacromolecule(parent.InternalPool);
            if (newMacro is not null)
            {
                clones.Add(newMacro);
                return (clones, "MacroGain", $"{newMacro.Rows}x{newMacro.Columns}");
            }
        }

        int matIdx = _rng.NextInt(clones.Count);
        var sourceMat = clones[matIdx];
        MacromoleculeMatrix? candidate = mutationType == 2
            ? TryResizeMatrix(sourceMat)
            : TryPointMutateMatrix(sourceMat);

        if (candidate is null)
        {
            return (clones, null, null);
        }

        var fragments = candidate.SplitFragments();
        if (fragments.Count == 0 ||
            clones.Count - 1 + fragments.Count > MemorySafetyMaxMacromolecules ||
            !fragments.All(f => _chemistry.IsValidMutation(sourceMat, f, out _)))
        {
            return (clones, null, null);
        }

        clones.RemoveAt(matIdx);
        clones.InsertRange(matIdx, fragments);
        return (clones, "Mutation", $"M{matIdx} {candidate.Rows}x{candidate.Columns}");
    }

    // More cleaving, catalytic and redox molecules in the parent make an assembly more likely.
    private bool RollAssembly(OrganismState parent, CellMetrics metrics)
    {
        var pool = parent.InternalPool;
        double n = (double)pool.HydrolyticCleaver + pool.CatalyticResidue + pool.RedoxMediator;
        double x = _parameters.AssemblyRate * n * (1.0 + metrics.HcDestructionFactor);
        return _rng.NextDouble() < (x / (1.0 + x));
    }

    private MacromoleculeMatrix? TrySynthesizeAuxiliaryMacromolecule(MoleculePool availablePool)
    {
        // One random assembly of the smallest matrix per gain event; an unstable one just does not form.
        var cells = new FunctionalMoleculeKind[MinMutationDim * MinMutationDim];
        var remaining = availablePool;
        for (int c = 0; c < cells.Length; c++)
        {
            cells[c] = PickMoleculeOrGap(remaining);
            remaining = remaining.AddCount(cells[c], -1);
        }

        // A 2x2 draw holds at most one connected piece.
        var fragments = new MacromoleculeMatrix(MinMutationDim, MinMutationDim, cells).SplitFragments();
        return fragments.Count == 1 &&
            _chemistry.EvaluateMacromolecule(fragments[0]).Stability >= WorldBiochemistryHelper.MinMatrixStability
            ? fragments[0]
            : null;
    }

    private MacromoleculeMatrix? TryPointMutateMatrix(MacromoleculeMatrix source)
    {
        var cells = (FunctionalMoleculeKind[])source.Cells.Clone();
        int idx = _rng.NextInt(cells.Length);
        var current = cells[idx];
        var next = PickKindOrGap();
        if (next == current)
        {
            next = (FunctionalMoleculeKind)(((int)current + 1) % (WorldBiochemistryHelper.FunctionalMoleculeKindCount + 1));
        }

        cells[idx] = next;
        return new MacromoleculeMatrix(source.Rows, source.Columns, cells);
    }

    private MacromoleculeMatrix? TryResizeMatrix(MacromoleculeMatrix source)
    {
        bool grow = _rng.NextDouble() < 0.5;
        int newRows = source.Rows;
        int newCols = source.Columns;

        if (_rng.NextDouble() < 0.5)
        {
            // A fragment may be thinner than the usual minimum; shrinking never widens it.
            newRows = Math.Clamp(source.Rows + (grow ? 1 : -1), Math.Min(MinMutationDim, source.Rows), Math.Max(MaxMutationDim, source.Rows));
        }
        else
        {
            newCols = Math.Clamp(source.Columns + (grow ? 1 : -1), Math.Min(MinMutationDim, source.Columns), Math.Max(MaxMutationDim, source.Columns));
        }

        if (newRows == source.Rows && newCols == source.Columns)
        {
            return TryPointMutateMatrix(source);
        }

        var cells = new FunctionalMoleculeKind[newRows * newCols];
        for (int r = 0; r < newRows; r++)
        {
            for (int c = 0; c < newCols; c++)
            {
                if (r < source.Rows && c < source.Columns)
                {
                    cells[(r * newCols) + c] = source.GetCell(r, c);
                }
                else
                {
                    cells[(r * newCols) + c] = PickKindOrGap();
                }
            }
        }

        return new MacromoleculeMatrix(newRows, newCols, cells);
    }

    private void ManageColonies(EnvironmentPulse pulse)
    {
        RebuildSpatialIndex();

        double disturbance = ReadDisturbance(pulse);
        int cellCount = _cells.Length;
        int startOffset = _rng.NextInt(cellCount);
        int germLimit = Math.Max(2048, _parameters.CarryingCapacity);
        int germinatedThisTick = 0;
        int maxGermPerTick = Math.Max(1, cellCount / 400);
        double germinationChance = _parameters.GerminationChance;
        double colonyChance = _parameters.MicroColonyChance;

        for (int s = 0; s < cellCount; s++)
        {
            int i = (startOffset + s) % cellCount;
            ref var cell = ref _cells[i];

            // 1. Micro-colony self-assembly in uninhabited nutrient-rich cells (only draws functional 1..8).
            bool cellEmpty = _cellCount[i] == 0;
            if (cellEmpty && cell.MicroColonyCount < 4 && cell.FreeMolecules.TotalCount >= 24 && _rng.NextDouble() < colonyChance)
            {
                var (packet, remainingFree) = DrawColonyPacketFromFree(cell.FreeMolecules);
                if (packet.TotalCount >= 4)
                {
                    cell.FreeMolecules = remainingFree;
                    cell.ColonyMolecules += packet;
                    cell.MicroColonyCount++;
                }
            }
            else if (cell.MicroColonyCount > 0 && _rng.NextDouble() < colonyChance * disturbance)
            {
                DissolveOneColonyPacket(ref cell);
            }

            // 2. Continuous micro-colony germination in empty ecological zones.
            if (germinatedThisTick < maxGermPerTick &&
                _organisms.Count < germLimit &&
                cell.MicroColonyCount >= 2 &&
                IsCellAndNeighborsEmpty(i) &&
                germinationChance > 0.0 &&
                _rng.NextDouble() < germinationChance)
            {
                if (TryGerminateFromCell(i, ref cell))
                {
                    germinatedThisTick++;
                    _cellCount[i]++;
                }
            }
        }
    }

    private static (MoleculePool Packet, MoleculePool RemainingFree) DrawColonyPacketFromFree(MoleculePool free)
    {
        var packet = MoleculePool.Empty;
        var remaining = free;
        int taken = 0;

        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount && taken < 6; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            if (remaining.GetCount(kind) >= 3)
            {
                remaining = remaining.AddCount(kind, -1);
                packet = packet.AddCount(kind, 1);
                taken++;
            }
        }

        return (packet, remaining);
    }

    private static void DissolveOneColonyPacket(ref CellState cell)
    {
        int total = cell.ColonyMolecules.TotalCount;
        if (total <= 0)
        {
            cell.MicroColonyCount = 0;
            return;
        }

        int releaseTarget = Math.Min(total, Math.Max(1, total / Math.Max(1, cell.MicroColonyCount)));
        int released = 0;

        for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount && released < releaseTarget; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int avail = cell.ColonyMolecules.GetCount(kind);
            if (avail > 0)
            {
                int take = Math.Min(avail, releaseTarget - released);
                cell.ColonyMolecules = cell.ColonyMolecules.AddCount(kind, -take);
                cell.FreeMolecules = cell.FreeMolecules.AddCount(kind, take);
                released += take;
            }
        }

        cell.MicroColonyCount = Math.Max(0, cell.MicroColonyCount - 1);
    }

    private bool IsCellAndNeighborsEmpty(int cellIdx)
    {
        if (_cellCount[cellIdx] > 0)
        {
            return false;
        }

        int x = cellIdx % _gridWidth;
        int y = cellIdx / _gridWidth;

        for (int d = 0; d < 4; d++)
        {
            var (dx, dy) = CardinalDirs[d];
            int nx = WrapCoord(x + dx, _gridWidth);
            int ny = WrapCoord(y + dy, _gridHeight);
            if (_cellCount[(ny * _gridWidth) + nx] > 0)
            {
                return false;
            }
        }

        return true;
    }

    private bool TryGerminateFromCell(int cellIdx, ref CellState cell)
    {
        var available = cell.ColonyMolecules + cell.FreeMolecules;
        if (available.TotalCount < 14)
        {
            return false;
        }

        var matrix = TryBuildGerminatedMatrix(available);
        if (matrix is null)
        {
            return false;
        }

        var macroCost = matrix.GetMoleculeCost();
        var leftover = available - macroCost;
        if (leftover.AmphiphilicBarrier < 1)
        {
            return false;
        }

        // Keep one AB aside for the membrane, fill the starter pool, then top the membrane up to N.
        leftover = leftover.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, -1);
        if (leftover.TotalCount < 5)
        {
            return false;
        }

        var starterPool = MoleculePool.Empty;
        int starterTarget = Math.Min(6, leftover.TotalCount);
        int picked = 0;
        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount && picked < starterTarget; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            if (leftover.GetCount(kind) > 0)
            {
                starterPool = starterPool.AddCount(kind, 1);
                leftover = leftover.AddCount(kind, -1);
                picked++;
            }
        }

        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount && picked < starterTarget; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int avail = leftover.GetCount(kind);
            if (avail > 0)
            {
                int take = Math.Min(avail, starterTarget - picked);
                starterPool = starterPool.AddCount(kind, take);
                leftover = leftover.AddCount(kind, -take);
                picked += take;
            }
        }

        int insideCount = macroCost.TotalCount + starterPool.TotalCount;
        int membraneAb = 1 + Math.Min(insideCount - 1, leftover.AmphiphilicBarrier);
        var totalCost = macroCost + starterPool;
        totalCost = totalCost.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, membraneAb);
        if (!available.ContainsAtLeast(totalCost))
        {
            return false;
        }

        var fromColony = WorldBiochemistryHelper.MinPool(totalCost, cell.ColonyMolecules);
        var fromFree = totalCost - fromColony;
        cell.ColonyMolecules -= fromColony;
        cell.FreeMolecules -= fromFree;
        cell.MicroColonyCount = Math.Max(0, Math.Min(cell.MicroColonyCount - 2, cell.ColonyMolecules.TotalCount / 3));

        int x = cellIdx % _gridWidth;
        int y = cellIdx / _gridWidth;
        var macros = new List<MacromoleculeMatrix>(1) { matrix };

        string sig = WorldBiochemistryHelper.ComputeGenomeSignature(macros);
        string speciesId = GetOrRegisterSpecies(sig, out _);
        string speciesName = WorldBiochemistryHelper.BuildDynamicSpeciesName(
            ExtractSpeciesSeqOrFallback(speciesId),
            macros,
            _chemistry);

        var org = new OrganismState
        {
            OrganismId = $"org-{_nextOrganismSeq++}",
            SpeciesId = speciesId,
            SpeciesName = speciesName,
            GridX = x,
            GridY = y,
            PositionX = x + 0.5,
            PositionY = y + 0.5,
            MembraneBarrierCount = membraneAb,
            AgeTicks = 0,
            Generation = 1,
            InternalPool = starterPool,
            Macromolecules = macros
        };
        org.BoundaryIntegrity = WorldBiochemistryHelper.ComputeBoundaryIntegrity(org);

        WorldBiochemistryHelper.ReevaluateOrganismChemistry(org, _chemistry);
        org.EnergyReserve = ComputePhysicalEnergyProjection(org);
        _organisms.Add(org);
        RecordEvent("SporeRegeneration", speciesId, $"{org.OrganismId} ({speciesId}) emerged via empty-zone micro-colony germination at ({x},{y}) using {totalCost.TotalCount} conserved mol.");
        return true;
    }

    private MacromoleculeMatrix? TryBuildGerminatedMatrix(MoleculePool available)
    {
        var choices = new List<FunctionalMoleculeKind>(8);
        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            if (available.GetCount(kind) > 0)
            {
                choices.Add(kind);
            }
        }

        if (choices.Count == 0)
        {
            return null;
        }

        for (int attempt = 0; attempt < 10; attempt++)
        {
            var remaining = available;
            var cells = new FunctionalMoleculeKind[4];
            bool ok = true;

            for (int c = 0; c < 4; c++)
            {
                var picked = FunctionalMoleculeKind.None;
                bool drawn = false;
                for (int tries = 0; tries < 6; tries++)
                {
                    // Every available kind weighs 1 and the gap weighs GapWeight.
                    double roll = _rng.NextDouble() * (choices.Count + _parameters.GapWeight);
                    var cand = roll < choices.Count ? choices[(int)roll] : FunctionalMoleculeKind.None;
                    if (cand == FunctionalMoleculeKind.None || remaining.GetCount(cand) > 0)
                    {
                        picked = cand;
                        drawn = true;
                        break;
                    }
                }

                if (!drawn)
                {
                    picked = remaining.GetDominantKind();
                    if (picked == FunctionalMoleculeKind.None || (int)picked > WorldBiochemistryHelper.FunctionalMoleculeKindCount)
                    {
                        ok = false;
                        break;
                    }
                }

                cells[c] = picked;
                remaining = remaining.AddCount(picked, -1);
            }

            if (!ok)
            {
                return null;
            }

            var fragments = new MacromoleculeMatrix(2, 2, cells).SplitFragments();
            if (fragments.Count == 1 &&
                _chemistry.EvaluateMacromolecule(fragments[0]).Stability >= WorldBiochemistryHelper.MinMatrixStability)
            {
                return fragments[0];
            }
        }

        return null;
    }

    private void LyseOrganism(OrganismState org, ref CellState cell, string reason)
    {
        var returned = org.ComputeTotalMoleculeInventory();
        cell.FreeMolecules += returned;
        RecordEvent("Lysis", org.SpeciesId, $"{org.OrganismId} lysed at age {org.AgeTicks} ({reason}); returned {returned.TotalCount} mol to the cell.");
    }

    private int CountAliveInCell(int cellIdx, bool[] deadFlags)
    {
        int count = 0;
        for (int head = _cellHead[cellIdx]; head >= 0; head = _orgNext[head])
        {
            if (!deadFlags[head])
            {
                count++;
            }
        }

        return count;
    }

    private CellMetrics ComputeCellMetrics(OrganismState org)
    {
        var metrics = new CellMetrics();
        int count = org.Macromolecules.Count;
        if (count == 0)
        {
            Array.Fill(metrics.GatePermeability, _parameters.UnsealedMembranePermeability);
            metrics.MembranePermeability = _parameters.UnsealedMembranePermeability;
            return metrics;
        }

        double stabilitySum = 0.0;
        double abProtMax = 0.0;
        double maxHc = 0.0;
        double alGateSum = 0.0;
        int memCount = 0;
        int replCount = 0;
        double tcPermSum = 0.0;
        double energyDriveMax = 0.0;
        double ecRiskRewardScale = Math.Max(0.0, _parameters.EcRiskRewardScale);

        for (int i = 0; i < count; i++)
        {
            var p = _chemistry.EvaluateMacromolecule(org.Macromolecules[i]);
            double ecEfficiency = Math.Max(0.0, p.EcEfficiencyBonus) * ecRiskRewardScale;
            double ecErrorRate = Math.Max(0.0, p.EcErrorRateBonus) * ecRiskRewardScale;
            stabilitySum += p.Stability;
            if (p.AbProtectionFactor > abProtMax) abProtMax = p.AbProtectionFactor;
            if (p.HcDestructionFactor > maxHc) maxHc = p.HcDestructionFactor;

            if (p.HasMembraneRole)
            {
                memCount++;
                alGateSum += p.AlGateSensitivity;
                tcPermSum += p.Permeability;
                if (p.GatePermeability is { Length: >= WorldBiochemistryHelper.TotalMoleculeKindCount } gp)
                {
                    for (int k = 0; k < WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                    {
                        metrics.GatePermeability[k] += Math.Clamp(gp[k], 0.0, 1.0);
                    }
                }
                else
                {
                    for (int k = 0; k < WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                    {
                        metrics.GatePermeability[k] += Math.Clamp(p.Permeability, 0.0, 1.0);
                    }
                }

                if (p.HasActiveTransportDrive)
                {
                    metrics.HasActiveTransportDrive = true;
                    metrics.TransmembraneCarrierCount += p.SynthesisCost.TransmembraneCarrier;
                    metrics.ActiveTransportEcEfficiency += ecEfficiency;
                    metrics.ActiveTransportEcErrorRate = Math.Max(metrics.ActiveTransportEcErrorRate, ecErrorRate);
                }
            }

            if (p.HasCatalyticRole)
            {
                metrics.HasCatalyticRole = true;
                double localEnergy = ecEfficiency + (p.Reactions.Count > 0 ? p.Stability : 0.0);
                if (localEnergy > energyDriveMax) energyDriveMax = localEnergy;
            }

            if (p.HasReplicationRole)
            {
                replCount++;
                metrics.HasReplicationRole = true;
                metrics.ReplicationEcEfficiency += ecEfficiency;
                metrics.ReplicationEcErrorRate = Math.Max(metrics.ReplicationEcErrorRate, ecErrorRate);
                metrics.ReplicationThroughput += Math.Clamp(p.Stability + ecEfficiency, 0.0, 1.0);
            }

            if (p.HasActiveTransportDrive)
            {
                metrics.MotilityDrive += Math.Clamp(p.Permeability + ecEfficiency, 0.0, 1.0);
            }

            metrics.ExternalHydrolysis = Math.Max(metrics.ExternalHydrolysis, Math.Clamp(p.HcDestructionFactor, 0.0, 1.0));
        }

        double invCount = 1.0 / count;
        metrics.MeanStability = Math.Clamp(stabilitySum * invCount, 0.0, 1.0);
        metrics.HasMembraneRole = memCount > 0;
        metrics.MembranePermeability = memCount > 0
            ? Math.Clamp(tcPermSum / memCount, 0.0, 1.0)
            : _parameters.UnsealedMembranePermeability;
        metrics.AbProtectionFactor = Math.Clamp(abProtMax, 0.0, 1.0);
        metrics.HcDestructionFactor = Math.Clamp(maxHc, 0.0, 1.0);
        metrics.AlGateSensitivity = memCount > 0 ? Math.Clamp(alGateSum / memCount, 0.0, 1.0) : 0.0;

        if (memCount > 0)
        {
            double invMem = 1.0 / memCount;
            for (int k = 0; k < WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
            {
                metrics.GatePermeability[k] = Math.Clamp(metrics.GatePermeability[k] * invMem, 0.0, 1.0);
            }
        }
        else
        {
            Array.Fill(metrics.GatePermeability, _parameters.UnsealedMembranePermeability);
        }

        metrics.Containment = memCount > 0
            ? Math.Clamp((metrics.AbProtectionFactor + (1.0 - metrics.MembranePermeability)) / 2.0, 0.0, 1.0)
            : 0.0;
        metrics.SelectiveExchange = (memCount > 0 && metrics.HasActiveTransportDrive)
            ? Math.Clamp(metrics.AlGateSensitivity, 0.0, 1.0)
            : 0.0;
        metrics.EnergyHarvestDrive = metrics.HasCatalyticRole
            ? Math.Max(0.0, energyDriveMax)
            : 0.0;
        metrics.ReplicationThroughput = replCount > 0
            ? Math.Clamp(metrics.ReplicationThroughput / replCount, 0.0, 1.0)
            : 0.0;
        metrics.MotilityDrive = Math.Clamp(metrics.MotilityDrive * invCount, 0.0, 1.0);
        return metrics;
    }

    private void RebuildSpatialIndex()
    {
        EnsureSpatialBuffers(_cells.Length);
        Array.Fill(_cellHead, -1);
        Array.Clear(_cellCount);

        int n = _organisms.Count;
        if (_orgNext.Length < n)
        {
            _orgNext = new int[Math.Max(n, _orgNext.Length * 2)];
        }

        for (int i = 0; i < n; i++)
        {
            var org = _organisms[i];
            int gx = WrapCoord(org.GridX, _gridWidth);
            int gy = WrapCoord(org.GridY, _gridHeight);
            org.GridX = gx;
            org.GridY = gy;

            int cellIdx = (gy * _gridWidth) + gx;
            _orgNext[i] = _cellHead[cellIdx];
            _cellHead[cellIdx] = i;
            _cellCount[cellIdx]++;
        }
    }

    private void MoveOrganismCellIndex(int orgIdx, int oldCell, int newCell, bool[] deadFlags)
    {
        _ = deadFlags;
        if (oldCell == newCell)
        {
            return;
        }

        int prev = -1;
        int cur = _cellHead[oldCell];
        while (cur >= 0)
        {
            if (cur == orgIdx)
            {
                if (prev < 0) _cellHead[oldCell] = _orgNext[cur];
                else _orgNext[prev] = _orgNext[cur];
                _cellCount[oldCell] = Math.Max(0, _cellCount[oldCell] - 1);
                break;
            }

            prev = cur;
            cur = _orgNext[cur];
        }

        _orgNext[orgIdx] = _cellHead[newCell];
        _cellHead[newCell] = orgIdx;
        _cellCount[newCell]++;
    }

    private void EnsureSpatialBuffers(int cellCount)
    {
        if (_cellHead.Length != cellCount)
        {
            _cellHead = new int[cellCount];
            _cellCount = new int[cellCount];
        }

        if (_orgNext.Length < Math.Max(64, _parameters.CarryingCapacity))
        {
            _orgNext = new int[Math.Max(64, _parameters.CarryingCapacity * 2)];
        }
    }

    private string GetOrRegisterSpecies(string genomeSignature, out bool isNew)
    {
        if (_knownSpecies.TryGetValue(genomeSignature, out string? existing))
        {
            isNew = false;
            return existing;
        }

        string id = WorldBiochemistryHelper.BuildSpeciesId(_nextSpeciesSeq++, genomeSignature);
        if (_knownSpecies.Count >= MaxKnownSpecies)
        {
            PruneKnownSpecies();
        }

        _knownSpecies[genomeSignature] = id;
        isNew = true;
        return id;
    }

    private void PruneKnownSpecies()
    {
        var active = new HashSet<string>(StringComparer.Ordinal);
        for (int i = 0; i < _organisms.Count; i++)
        {
            active.Add(_organisms[i].SpeciesId);
        }

        var toRemove = new List<string>();
        foreach (var kv in _knownSpecies)
        {
            if (!active.Contains(kv.Value))
            {
                toRemove.Add(kv.Key);
                if (toRemove.Count >= _knownSpecies.Count / 2)
                {
                    break;
                }
            }
        }

        for (int i = 0; i < toRemove.Count; i++)
        {
            _knownSpecies.Remove(toRemove[i]);
        }
    }

    private List<DominantSpeciesSummary> BuildSpeciesSummaries()
    {
        if (_organisms.Count == 0)
        {
            return [];
        }

        var fallbackMotif = new ColorMotif(165, 220, 0.65, 0.65, 2, 0.4, PatternMode.SymmetricRing);
        return _organisms
            .GroupBy(static o => o.SpeciesId)
            .Select(g =>
            {
                var first = g.First();
                int count = 0;
                double eSum = 0.0;
                double bSum = 0.0;
                foreach (var x in g)
                {
                    count++;
                    eSum += ComputePhysicalEnergyProjection(x);
                    bSum += x.BoundaryIntegrity;
                }

                return new DominantSpeciesSummary(
                    g.Key,
                    first.SpeciesName,
                    count,
                    eSum / count,
                    bSum / count,
                    first.ActiveProfile?.VisualMotif ?? fallbackMotif);
            })
            .OrderByDescending(static s => s.PopulationCount)
            .ThenBy(static s => s.SpeciesId, StringComparer.Ordinal)
            .ToList();
    }

    private long ComputeTotalFreeMolecules()
    {
        long total = 0;
        for (int i = 0; i < _cells.Length; i++)
        {
            total += _cells[i].FreeMolecules.TotalCount;
        }

        return total;
    }

    private long ComputeCurrentTotalMolecules()
    {
        long total = 0;
        for (int i = 0; i < _cells.Length; i++)
        {
            total += _cells[i].FreeMolecules.TotalCount;
            total += _cells[i].ColonyMolecules.TotalCount;
        }

        for (int i = 0; i < _organisms.Count; i++)
        {
            total += _organisms[i].ComputeTotalMoleculeInventory().TotalCount;
        }

        return total;
    }

    private int GetCellIndex(int x, int y) =>
        (WrapCoord(y, _gridHeight) * _gridWidth) + WrapCoord(x, _gridWidth);

    private static int WrapCoord(int coord, int size)
    {
        if (size <= 1) return 0;
        int m = coord % size;
        return m < 0 ? m + size : m;
    }

    private void RecordEvent(string kind, string speciesId, string summary)
    {
        _recentEvents.Add(new EvolutionEventRecord(_tick, kind, speciesId, summary));
        if (_recentEvents.Count > MaxRecentEvents)
        {
            _recentEvents.RemoveAt(0);
        }
    }

    private static SimulationParameters NormalizeParameters(SimulationParameters p)
    {
        return p with
        {
            GridWidth = Math.Clamp(p.GridWidth, 4, 128),
            GridHeight = Math.Clamp(p.GridHeight, 4, 128),
            BaseReactionRate = Sanitize(p.BaseReactionRate, 0.05, 1.0, 0.25),
            BaseDiffusionRate = Sanitize(p.BaseDiffusionRate, 0.0, 0.6, 0.15),
            MutationChance = Sanitize(p.MutationChance, 0.0, 1.0, Defaults.MutationChance),
            InflowMultiplier = Sanitize(p.InflowMultiplier, 0.05, 6.0, 1.0),
            DisturbanceSensitivity = Sanitize(p.DisturbanceSensitivity, 0.0, 2.0, 0.5),
            CarryingCapacity = Math.Clamp(p.CarryingCapacity, 4, 2048),
            BaselineFreeScale = Sanitize(p.BaselineFreeScale, 0.0, 10.0, 1.0),
            GerminationChance = Sanitize(p.GerminationChance, 0.0, 1.0, Defaults.GerminationChance),
            MicroColonyChance = Sanitize(p.MicroColonyChance, 0.0, 1.0, Defaults.MicroColonyChance),
            MembraneWearRate = Sanitize(p.MembraneWearRate, 0.0, MaxRateMagnitude, Defaults.MembraneWearRate),
            OsmoticCoefficient = Sanitize(p.OsmoticCoefficient, 0.0, MaxRateMagnitude, Defaults.OsmoticCoefficient),
            ActiveTransportCostScale = Sanitize(p.ActiveTransportCostScale, 0.0, 10.0, 1.0),
            MaintenancePerMolecule = Sanitize(p.MaintenancePerMolecule, 0.0, MaxRateMagnitude, Defaults.MaintenancePerMolecule),
            OutflowRate = Sanitize(p.OutflowRate, 0.0, MaxRateMagnitude, Defaults.OutflowRate),
            SpatialGradientStrength = Sanitize(p.SpatialGradientStrength, 0.0, 5.0, 0.0),
            EcRiskRewardScale = Sanitize(p.EcRiskRewardScale, 0.0, 10.0, 1.0),
            BrownianDriftProbability = NonNegative(p.BrownianDriftProbability, Defaults.BrownianDriftProbability),
            EnvironmentalChargeRate = NonNegative(p.EnvironmentalChargeRate, Defaults.EnvironmentalChargeRate),
            UnsealedMembranePermeability = NonNegative(p.UnsealedMembranePermeability, Defaults.UnsealedMembranePermeability),
            AssemblyRate = NonNegative(p.AssemblyRate, Defaults.AssemblyRate),
            BondBreakRate = NonNegative(p.BondBreakRate, Defaults.BondBreakRate),
            MembraneBarrierHeight = NonNegative(p.MembraneBarrierHeight, Defaults.MembraneBarrierHeight),
            GapWeight = NonNegative(p.GapWeight, Defaults.GapWeight),
            BondScale = NonNegative(p.BondScale, Defaults.BondScale),
            ActivationScale = NonNegative(p.ActivationScale, Defaults.ActivationScale)
        };
    }

    // Environment change magnitude: no lower bound assumed, zero when the environment is calm.
    private static double ReadDisturbance(EnvironmentPulse pulse) =>
        NonNegative(pulse.DisturbanceIntensity, 0.0);

    private static double Sanitize(double value, double min, double max, double fallback) =>
        double.IsFinite(value) ? Math.Clamp(value, min, max) : fallback;

    private static double NonNegative(double value, double fallback) =>
        Sanitize(value, 0.0, MaxParameterMagnitude, fallback);

    private static bool TryParseSuffixSeq(string id, out int seq)
    {
        seq = 0;
        int dash = id.LastIndexOf('-');
        return dash >= 0 && int.TryParse(id.AsSpan(dash + 1), out seq);
    }

    private static bool TryParseSpeciesSeq(string speciesId, out int seq)
    {
        seq = 0;
        if (!speciesId.StartsWith("sp-", StringComparison.Ordinal))
        {
            return false;
        }

        int secondDash = speciesId.IndexOf('-', 3);
        return secondDash > 3 && int.TryParse(speciesId.AsSpan(3, secondDash - 3), out seq);
    }

    private int ExtractSpeciesSeqOrFallback(string speciesId) =>
        TryParseSpeciesSeq(speciesId, out int seq) ? seq : _nextSpeciesSeq;
}
