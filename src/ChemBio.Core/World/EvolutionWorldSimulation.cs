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
    private const double StarterEmptyCellProbability = 0.08;
    private const int MaxStarterSampleAttempts = 512;
    private const double OutflowDensityThreshold = 0.45;
    private const double MinInflowScale = 0.08;
    private const double MaxInflowScale = 1.65;
    private const double MaxOutflowRate = 0.28;
    // Generic physical constants for E17 symmetric transport, stochastic diffusion, and saturation.
    private const double FreeDiffusionCoupling = 0.5;          // 1D Fick pairwise step stability factor (prevents overshoot)
    private const double PassiveFluxScale = 0.5;               // Discrete-tick symmetric membrane relaxation factor
    private const double UnsealedMembranePermeability = 1.0;   // Free-solution permeability with no membrane role
    private const double BrownianDriftProbability = 0.02;      // Weak unbiased thermal drift when motility drive or EC is absent
    private const double EnvironmentalChargeRate = 0.05;       // Ambient free-energy coupling probability for SEC -> EC recharge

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
        public MoleculePool DebrisMolecules;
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
    private readonly Dictionary<string, long> _attackCooldownUntil = new(StringComparer.Ordinal);

    private long _tick;
    private long _initialMolecules;
    private long _cumulativeInflowMolecules;
    private long _cumulativeOutflowMolecules;
    private double _baselineFreePerCell = 64.0;
    private double _environmentDensityRatio = 1.0;
    private double _currentInflowScale = 1.0;
    private double _currentOutflowRate;
    private double _plumePhase;
    private int _nextOrganismSeq = 1;
    private int _nextSpeciesSeq = 1;
    private int _gridWidth = 16;
    private int _gridHeight = 9;

    public void Initialize(SimulationParameters parameters, IChemistryRules chemistry)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        ArgumentNullException.ThrowIfNull(chemistry);

        _parameters = NormalizeParameters(parameters);
        _chemistry = chemistry;
        ResetInternal();
    }

    public void Reset(SimulationParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        _parameters = NormalizeParameters(parameters);
        ResetInternal();
    }

    public void Step(EnvironmentPulse pulse)
    {
        ArgumentNullException.ThrowIfNull(pulse);

        if (_cells.Length == 0)
        {
            ResetInternal();
        }

        _tick++;
        double disturbance = Sanitize(pulse.DisturbanceIntensity, 0.0, 1.5, 0.2);
        _plumePhase += 0.065 + (0.045 * disturbance);

        UpdateGlobalGradientFeedback(pulse);
        InjectEnvironmentalInflow(pulse);
        ApplyGlobalOutflow(pulse);
        DiffuseMolecules(pulse);
        StepOrganisms(pulse);
        RecycleDebrisAndManageColonies(pulse);

        if ((_tick & 63) == 0 && _attackCooldownUntil.Count > Math.Max(64, _organisms.Count * 2))
        {
            PruneAttackCooldowns();
        }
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
                double debrisMass = cell.DebrisMolecules.TotalCount;
                double energyDensity = WorldBiochemistryHelper.ComputeCellEnergyDensity(cell.FreeMolecules, _chemistry);

                cellSnapshots[idx] = new GridCellSnapshot(
                    x,
                    y,
                    cell.FreeMolecules,
                    debrisMass,
                    cell.DebrisMolecules,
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
            stats);
    }

    public WorldStats GetStats()
    {
        var breakdown = MoleculePool.Empty;
        double totalDebris = 0.0;
        int totalColonies = 0;

        for (int i = 0; i < _cells.Length; i++)
        {
            breakdown += _cells[i].FreeMolecules;
            breakdown += _cells[i].DebrisMolecules;
            breakdown += _cells[i].ColonyMolecules;
            totalDebris += _cells[i].DebrisMolecules.TotalCount;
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
            TotalDebris: totalDebris,
            TotalMicroColonies: totalColonies,
            ActiveOrganismCount: _organisms.Count,
            DistinctSpeciesCount: speciesIds.Count,
            ExpectedConservedMolecules: expected,
            TotalMoleculeBreakdown: breakdown,
            CumulativeInflowMolecules: _cumulativeInflowMolecules,
            CumulativeOutflowMolecules: _cumulativeOutflowMolecules,
            EnvironmentDensityRatio: _environmentDensityRatio,
            CurrentInflowScale: _currentInflowScale,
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
                DebrisMolecules = _cells[i].DebrisMolecules,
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

        var cooldowns = new AttackCooldownEntry[_attackCooldownUntil.Count];
        int cIdx = 0;
        foreach (var kv in _attackCooldownUntil)
        {
            cooldowns[cIdx++] = new AttackCooldownEntry(kv.Key, kv.Value);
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
            CurrentInflowScale = _currentInflowScale,
            CurrentOutflowRate = _currentOutflowRate,
            BaselineFreePerCell = _baselineFreePerCell,
            RngState = _rng.State,
            NextOrganismSeq = _nextOrganismSeq,
            NextSpeciesSeq = _nextSpeciesSeq,
            PlumePhase = _plumePhase,
            Cells = cells,
            Organisms = orgDtos,
            RecentEvents = _recentEvents.ToArray(),
            KnownSpecies = knownSpecies,
            AttackCooldowns = cooldowns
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
                FreeMolecules = WorldBiochemistryHelper.ClampNonNegative(src.FreeMolecules),
                DebrisMolecules = WorldBiochemistryHelper.ClampNonNegative(src.DebrisMolecules),
                ColonyMolecules = WorldBiochemistryHelper.ClampNonNegative(src.ColonyMolecules),
                MicroColonyCount = Math.Max(0, src.MicroColonyCount)
            };
        }

        EnsureSpatialBuffers(cellCount);

        _organisms.Clear();
        int maxOrgSeq = Math.Max(1, dto.NextOrganismSeq);
        for (int i = 0; i < dto.Organisms.Length; i++)
        {
            var src = dto.Organisms[i];
            var macros = new List<MacromoleculeMatrix>(src.Macromolecules!.Length);
            for (int m = 0; m < src.Macromolecules.Length; m++)
            {
                if (src.Macromolecules[m] is not null)
                {
                    macros.Add(src.Macromolecules[m]);
                }
            }

            int reqBarrier = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(macros.Count);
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
                InternalPool = WorldBiochemistryHelper.ClampNonNegative(src.InternalPool),
                MembraneBarrierCount = membraneCount,
                BoundaryIntegrity = Math.Clamp((double)membraneCount / Math.Max(1, reqBarrier), 0.0, 1.0),
                Macromolecules = macros
            };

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

        _attackCooldownUntil.Clear();
        if (dto.AttackCooldowns is not null)
        {
            for (int i = 0; i < dto.AttackCooldowns.Length; i++)
            {
                var entry = dto.AttackCooldowns[i];
                if (!string.IsNullOrWhiteSpace(entry.OrganismId))
                {
                    _attackCooldownUntil[entry.OrganismId] = entry.CooldownUntilTick;
                }
            }
        }

        _tick = Math.Max(0, dto.Tick);
        _initialMolecules = dto.InitialMolecules;
        _cumulativeInflowMolecules = Math.Max(0, dto.CumulativeInflowMolecules);
        _cumulativeOutflowMolecules = Math.Max(0, dto.CumulativeOutflowMolecules);
        _baselineFreePerCell = double.IsFinite(dto.BaselineFreePerCell) && dto.BaselineFreePerCell > 4.0
            ? dto.BaselineFreePerCell
            : 64.0 * Math.Max(0.0, _parameters.BaselineFreeScale);
        _environmentDensityRatio = double.IsFinite(dto.EnvironmentDensityRatio) ? Math.Clamp(dto.EnvironmentDensityRatio, 0.0, 4.0) : 1.0;
        _currentInflowScale = double.IsFinite(dto.CurrentInflowScale) ? Math.Clamp(dto.CurrentInflowScale, MinInflowScale, MaxInflowScale) : 1.0;
        _currentOutflowRate = double.IsFinite(dto.CurrentOutflowRate) ? Math.Clamp(dto.CurrentOutflowRate, 0.0, MaxOutflowRate) : 0.0;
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
        _nextOrganismSeq = 1;
        _nextSpeciesSeq = 1;
        _organisms.Clear();
        _recentEvents.Clear();
        _knownSpecies.Clear();
        _attackCooldownUntil.Clear();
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
                    cellFreeScale *= Math.Max(0.0, 1.0 + (gradientStrength * 0.5 * spatialWave));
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
                    DebrisMolecules = MoleculePool.Empty,
                    ColonyMolecules = colony,
                    MicroColonyCount = seedColony ? 1 : 0
                };
            }
        }

        _baselineFreePerCell = 64.0 * baselineScale;
        SeedInitialOrganisms();
        _initialMolecules = ComputeCurrentTotalMolecules();

        long freeSum = ComputeTotalFreeMolecules();
        double meanFree = freeSum / (double)Math.Max(1, _cells.Length);
        _environmentDensityRatio = meanFree / Math.Max(8.0, _baselineFreePerCell);
        _currentInflowScale = ComputeTargetInflowScale(_environmentDensityRatio);
        _currentOutflowRate = ComputeTargetOutflowRate(_environmentDensityRatio, 0.2);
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

            int initialMembraneAb = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(macros.Count);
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
                BoundaryIntegrity = 1.0,
                AgeTicks = _rng.NextInt(10),
                Generation = 1,
                InternalPool = new MoleculePool(4, 3, 4, 3, 3, 3, 2, 2),
                Macromolecules = macros
            };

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
                candidate.Add(CreateRandomStarterMacromolecule());
            }

            if (TryEvaluateStarterViability(candidate, out bool hasMembrane, out bool hasActiveTransport, out bool hasCatalytic, out bool hasReplication) &&
                hasMembrane && hasActiveTransport && hasCatalytic && hasReplication)
            {
                return candidate;
            }

            lastCandidate = candidate;
        }

        return RepairStarterMacromoleculesMinimally(lastCandidate!);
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
                cells[i] = _rng.NextDouble() < StarterEmptyCellProbability
                    ? FunctionalMoleculeKind.None
                    : (FunctionalMoleculeKind)_rng.NextInt(1, WorldBiochemistryHelper.FunctionalMoleculeKindCount + 1);
            }

            var matrix = new MacromoleculeMatrix(rows, cols, cells);
            if (matrix.GetMoleculeCost().TotalCount >= 2 &&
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

    private void UpdateGlobalGradientFeedback(EnvironmentPulse pulse)
    {
        long freeSum = ComputeTotalFreeMolecules();
        double meanFree = freeSum / (double)Math.Max(1, _cells.Length);
        double densityRatio = Math.Clamp(meanFree / Math.Max(8.0, _baselineFreePerCell), 0.0, 4.0);
        double disturbance = Sanitize(pulse.DisturbanceIntensity, 0.0, 1.5, 0.2);

        double targetInflowScale = ComputeTargetInflowScale(densityRatio);
        double targetOutflowRate = ComputeTargetOutflowRate(densityRatio, disturbance);

        _environmentDensityRatio = densityRatio;
        _currentInflowScale = Math.Clamp((0.85 * _currentInflowScale) + (0.15 * targetInflowScale), MinInflowScale, MaxInflowScale);
        _currentOutflowRate = Math.Clamp((0.80 * _currentOutflowRate) + (0.20 * targetOutflowRate), 0.0, MaxOutflowRate);
    }

    private static double ComputeTargetInflowScale(double densityRatio) =>
        Math.Clamp(1.65 - (0.78 * densityRatio) - (0.15 * Math.Max(0.0, densityRatio - 1.0)), MinInflowScale, MaxInflowScale);

    private static double ComputeTargetOutflowRate(double densityRatio, double disturbance)
    {
        double excess = densityRatio - OutflowDensityThreshold;
        if (excess <= 0.0)
        {
            return 0.0;
        }

        return Math.Clamp(
            (excess * 0.018) + (excess * excess * 0.012) + (excess * disturbance * 0.015),
            0.0,
            MaxOutflowRate);
    }

    private void InjectEnvironmentalInflow(EnvironmentPulse pulse)
    {
        double baselineFreeScale = Math.Max(0.0, _parameters.BaselineFreeScale);
        double scale = Math.Max(0.0, _parameters.InflowMultiplier * baselineFreeScale * _currentInflowScale);
        if (scale <= 1e-6 || pulse.MoleculeInflow.TotalCount <= 0)
        {
            return;
        }

        int baseHotspots = Math.Clamp(pulse.ActiveHotspotCount, 1, Math.Max(1, _cells.Length));
        int effectiveHotspots = _cells.Length >= 16 ? Math.Max(4, baseHotspots) : baseHotspots;
        double perSpotFactor = scale * ((double)baseHotspots / effectiveHotspots);

        int halfW = Math.Max(1, _gridWidth / 2);
        int halfH = Math.Max(1, _gridHeight / 2);
        int quadrantOffset = (int)(_tick & 3);

        for (int h = 0; h < effectiveHotspots; h++)
        {
            int quadrant = (h + quadrantOffset) & 3;
            var (x, y) = SelectInflowCoordinate(pulse.Pattern, quadrant, h, effectiveHotspots, halfW, halfH);
            int idx = (y * _gridWidth) + x;

            var packet = ScaleAndBiasPacket(pulse.MoleculeInflow, perSpotFactor, x, y);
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
        double spatialBias = gradientStrength > 0.0
            ? gradientStrength * 0.5 * Math.Sin((nx * Math.PI * 2.0) + (ny * Math.PI * 2.0) + (_plumePhase * 0.25))
            : 0.0;

        // Strict rule: environment inflow ONLY replenishes functional molecules 1..8, NEVER prints DM (9) or SEC (10).
        var scaled = MoleculePool.Empty;
        for (int k = 1; k <= WorldBiochemistryHelper.FunctionalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            double phaseOffset = (k - 1) * (2.0 * Math.PI / WorldBiochemistryHelper.FunctionalMoleculeKindCount);
            double wave = Math.Sin((nx * Math.PI * 2.0) + (ny * Math.PI * 2.0) + (_plumePhase * 0.45) + phaseOffset);
            double weight = Math.Max(0.0, 1.0 + (0.22 * wave) + spatialBias);
            int amount = _rng.StochasticRound(baseInflow.GetCount(kind) * factor * weight);
            if (amount > 0)
            {
                scaled = scaled.WithCount(kind, amount);
            }
        }

        return scaled;
    }

    private void ApplyGlobalOutflow(EnvironmentPulse pulse)
    {
        double rate = _currentOutflowRate;
        if (rate <= 1e-6)
        {
            return;
        }

        double disturbance = Sanitize(pulse.DisturbanceIntensity, 0.0, 1.5, 0.2);
        double debrisWashFactor = Math.Clamp(rate * (0.20 + (0.45 * disturbance)), 0.0, 0.15);

        bool reverse = (_tick & 1) == 1;
        int len = _cells.Length;
        for (int step = 0; step < len; step++)
        {
            int i = reverse ? (len - 1 - step) : step;
            ref var cell = ref _cells[i];

            if (cell.FreeMolecules.TotalCount > 0)
            {
                var updated = cell.FreeMolecules;
                for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int count = updated.GetCount(kind);
                    if (count <= 0)
                    {
                        continue;
                    }

                    int remove = _rng.StochasticRound(count * rate);
                    if (remove > count) remove = count;
                    if (remove > 0)
                    {
                        updated = updated.AddCount(kind, -remove);
                        _cumulativeOutflowMolecules += remove;
                    }
                }

                cell.FreeMolecules = updated;
            }

            if (debrisWashFactor > 0.0 && cell.DebrisMolecules.TotalCount > 0)
            {
                var updated = cell.DebrisMolecules;
                for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int count = updated.GetCount(kind);
                    if (count <= 0)
                    {
                        continue;
                    }

                    int remove = _rng.StochasticRound(count * debrisWashFactor);
                    if (remove > count) remove = count;
                    if (remove > 0)
                    {
                        updated = updated.AddCount(kind, -remove);
                        _cumulativeOutflowMolecules += remove;
                    }
                }

                cell.DebrisMolecules = updated;
            }
        }
    }

    private void DiffuseMolecules(EnvironmentPulse pulse)
    {
        if (_cells.Length <= 1)
        {
            return;
        }

        double rawRate = Math.Max(
            0.0,
            _parameters.BaseDiffusionRate + (Sanitize(pulse.DiffusionRate, 0.0, 1.0, 0.15) * 0.28));
        if (rawRate <= 0.001)
        {
            return;
        }

        // CFL sub-stepping instead of hard clamping diffusion rate at 0.48.
        int subSteps = Math.Max(1, (int)Math.Ceiling(rawRate / 0.40));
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

        double reactionEase = Sanitize(pulse.ReactionEase, 0.25, 2.2, 1.0);
        double disturbance = Sanitize(pulse.DisturbanceIntensity, 0.0, 1.5, 0.2);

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

            // 1. Local spatial & biochemical crowding counts (no SpeciesId comparison).
            ComputeLocalCrowding(org, idx, deadFlags, out int sameCellCount, out int localTotalCount, out double localSimilarCount);

            // 2. Transmembrane exchange: passive Fick (1..10), TC GatePermeability[10], active uptake (1..8),
            //    and TC+EC active waste efflux of DM/SEC (clearing osmotic pressure).
            ApplyMembraneExchange(org, ref _cells[cellIdx], metrics, out double osmoticPressure);

            // 3. Environmental free energy capture.
            HarvestEnvironmentalEnergy(org, ref _cells[cellIdx], metrics, reactionEase, localTotalCount, localSimilarCount);

            // 4. Direct macromolecule catalysis (HasCatalyticRole == true, scaled by 1 + EcEfficiencyBonus).
            //    Never spontaneously degrades structural EC inside macromolecules!
            ExecuteMacromoleculeReactions(org, ref _cells[cellIdx], metrics, reactionEase);

            // 5. HC destruction check against AB protection (may cleave free EC -> SEC or disassemble macro -> DM).
            ApplyHcDestruction(org, metrics);

            // 6. Physical basal maintenance (EC -> SEC) & physical membrane AB wear (1/2 DM inside, 1/2 DM outside) + real AB repair.
            int macroCount = Math.Max(1, org.Macromolecules.Count);
            double macroMolCount = WorldBiochemistryHelper.ComputeMacromoleculeMoleculeCount(org.Macromolecules);
            double upkeepScale = Math.Max(0.0, _parameters.UpkeepScale);
            double upkeepDiscount = Math.Clamp(0.24 * metrics.MeanStability, 0.0, 0.35);

            double agingStress = (org.AgeTicks / 240.0) + (org.InternalPool.DamagedMolecule * 0.08);
            double senescenceWear = 0.5 * (agingStress / (agingStress + 3.0));
            double crowdingWear = Math.Max(0, sameCellCount - 1) * 0.08;

            double rawDisturbance = disturbance * _parameters.DisturbanceSensitivity;
            double abAttenuation = 1.0 / (1.0 + Math.Max(0.0, metrics.AbProtectionFactor));

            // Basal metabolic EC -> SEC turnover (strictly conserved; no parallel energy-reserve death ledger).
            double basalEcCost = ((0.06 + (macroCount * 0.03) + (macroMolCount * 0.003)) * upkeepScale * (1.0 - upkeepDiscount))
                + (0.12 * (agingStress / (agingStress + 2.5)))
                + (Math.Max(0, sameCellCount - 1) * 0.04);
            int basalEcCycles = Math.Min(org.InternalPool.EnergyCarrier, _rng.StochasticRound(basalEcCost));
            if (basalEcCycles > 0)
            {
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -basalEcCycles);
                org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, basalEcCycles);
            }

            // Physical membrane AB loss = disturbance * f(macromoleculeCount, osmoticPressure) -> 1/2 DM in, 1/2 DM out.
            double macroSizeFactor = 0.65 + (0.28 * macroCount);
            double osmoticFactor = 1.0 + (2.2 * osmoticPressure);
            double abShield = abAttenuation;
            double membraneWearScale = Math.Max(0.0, _parameters.MembraneWearScale);
            double expectedAbLoss = membraneWearScale * (
                (rawDisturbance * 0.55 * macroSizeFactor * osmoticFactor * abShield)
                + (osmoticPressure * 0.35)
                + senescenceWear
                + crowdingWear);

            int abLoss = _rng.StochasticRound(expectedAbLoss);
            ApplyMembraneBarrierLoss(org, ref _cells[cellIdx], abLoss);

            // Real AB membrane repair from InternalPool.AmphiphilicBarrier, powered strictly by physical EC -> SEC (no free repair).
            int requiredBarrier = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(org.Macromolecules.Count);
            if (org.MembraneBarrierCount < requiredBarrier && org.InternalPool.AmphiphilicBarrier > 0 && org.InternalPool.EnergyCarrier > 0)
            {
                int maxRepair = Math.Min(org.InternalPool.AmphiphilicBarrier, requiredBarrier - org.MembraneBarrierCount);
                int repairCycles = Math.Min(org.InternalPool.EnergyCarrier, maxRepair);
                if (repairCycles > 0)
                {
                    org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -repairCycles);
                    org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, repairCycles);
                    org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, -repairCycles);
                    org.MembraneBarrierCount += repairCycles;
                }
            }

            org.BoundaryIntegrity = Math.Clamp((double)org.MembraneBarrierCount / Math.Max(1, requiredBarrier), 0.0, 1.0);

            // 7. Continuous receptor-mediated hydrolytic cleavage (no binary deadzone, no SpeciesId, no free energy).
            if (org.BoundaryIntegrity > 0.0 && metrics.ExternalHydrolysis > 0.0)
            {
                PerformInterSpeciesCleavage(org, idx, deadFlags, metrics);
            }

            // 8. Lysis check: physical AB membrane exhausted, below minimum viable threshold, or all macromolecules disassembled.
            int minBarrier = WorldBiochemistryHelper.ComputeMinMembraneBarrier(org.Macromolecules.Count);
            if (org.Macromolecules.Count == 0 || org.MembraneBarrierCount <= 0 || org.MembraneBarrierCount < minBarrier)
            {
                string lysisReason = org.Macromolecules.Count == 0
                    ? "complete macromolecule disassembly"
                    : (osmoticPressure > 0.35
                        ? "osmotic pressure membrane rupture"
                        : (rawDisturbance > 0.35 ? "disturbance-induced membrane rupture" : "membrane rupture"));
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
                // No membrane role: physical leakage approaches free bidirectional exchange as AB barrier drops.
                double barrierRatio = Math.Clamp(org.BoundaryIntegrity, 0.0, 1.0);
                passiveRate = Math.Clamp(UnsealedMembranePermeability / (1.0 + barrierRatio), 0.0, 1.0);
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
        double osmoticScale = Math.Max(0.0, _parameters.OsmoticPressureScale);
        osmoticPressure = internalTotal > externalTotal
            ? ((internalTotal - externalTotal) / normScale) * osmoticScale
            : 0.0;

        // Smooth physical pressure-relief extrusion when internal pressure exceeds external (strictly conserved).
        if (osmoticPressure > 0.0 && internalTotal > 0)
        {
            double reliefProb = osmoticPressure / (1.0 + osmoticPressure);
            if (_rng.NextDouble() < reliefProb)
            {
                var extruded = PickExtractableMolecule(internalPool);
                if (extruded != FunctionalMoleculeKind.None)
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
        int localTotalCount,
        double localSimilarCount)
    {
        // Environmental free energy cannot appear out of thin air: it couples to real SEC -> EC recharging
        // driven by ambient reactionEase, free energy density, and catalytic/redox capacity.
        if (org.InternalPool.SpentEnergyCarrier <= 0 || metrics.EnergyHarvestDrive <= 0.0)
        {
            return;
        }

        double cellEnergy = WorldBiochemistryHelper.ComputeCellEnergyDensity(cell.FreeMolecules, _chemistry);
        double densityTerm = cellEnergy / (1.0 + cellEnergy);
        double competitorDivisor = Math.Max(1.0, localTotalCount + (0.40 * localSimilarCount));
        double drive = (EnvironmentalChargeRate * reactionEase * metrics.EnergyHarvestDrive * densityTerm * (1.0 + metrics.MeanStability)) / competitorDivisor;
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
        double baseScale = Math.Clamp(_parameters.BaseReactionRate, 0.05, 1.0);
        double easeFactor = Math.Clamp(0.45 + (0.55 * reactionEase), 0.35, 1.45);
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

                double rawDrive = Math.Max(
                    0.0,
                    ((baseScale * 1.15) + (rx.BaseRate * 0.70)) * easeFactor * ecSpeedBoost * (1.15 - (0.50 * rx.ActivationThreshold)));
                double fireChance = rawDrive / (rawDrive + 0.55);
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

        double protection = metrics.AbProtectionFactor * (0.5 + (0.5 * org.BoundaryIntegrity));
        double netHazard = Math.Max(0.0, metrics.HcDestructionFactor - protection);
        if (netHazard <= 0.01)
        {
            return;
        }

        // Unshielded HC can cleave free EC -> SEC (strictly conserved, smooth saturation).
        double ecCleaveDrive = netHazard * 0.25;
        if (org.InternalPool.EnergyCarrier > 0 && _rng.NextDouble() < (ecCleaveDrive / (1.0 + ecCleaveDrive)))
        {
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.EnergyCarrier, -1);
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.SpentEnergyCarrier, 1);
        }

        // Disassemble 1 macromolecule back into InternalPool.DM (no last-macromolecule immunity; strictly conserved).
        double disasmDrive = netHazard * 0.02;
        if (org.Macromolecules.Count > 0 && _rng.NextDouble() < (disasmDrive / (1.0 + disasmDrive)))
        {
            int victimIdx = _rng.NextInt(org.Macromolecules.Count);
            var victim = org.Macromolecules[victimIdx];
            int totalMol = victim.GetMoleculeCost().TotalCount;
            org.Macromolecules.RemoveAt(victimIdx);
            org.InternalPool = org.InternalPool.AddCount(FunctionalMoleculeKind.DamagedMolecule, totalMol);
            WorldBiochemistryHelper.ReevaluateOrganismChemistry(org, _chemistry);
        }
    }

    private void PerformInterSpeciesCleavage(
        OrganismState attacker,
        int attackerIdx,
        bool[] deadFlags,
        CellMetrics attackerMetrics)
    {
        if (_attackCooldownUntil.TryGetValue(attacker.OrganismId, out long readyTick) && _tick < readyTick)
        {
            return;
        }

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
        double targetGate = targetMetrics.AlGateSensitivity;
        double spareChance = attackerGate * (0.35 + (0.65 * targetGate)) * (compat * compat);
        if (_rng.NextDouble() < spareChance)
        {
            return;
        }

        double abortChance = (1.0 - attackerGate) * 0.45;
        if (_rng.NextDouble() < abortChance)
        {
            _attackCooldownUntil[attacker.OrganismId] = _tick + 6;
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
        double targetDefense = targetMetrics.Containment * (0.55 + (0.45 * target.BoundaryIntegrity));
        int tCellIdx = GetCellIndex(target.GridX, target.GridY);
        int barrierDamage = Math.Max(1, _rng.StochasticRound((1.0 + externalHydrolysis) / (1.0 + targetDefense)));
        ApplyMembraneBarrierLoss(target, ref _cells[tCellIdx], barrierDamage);
        int tReq = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(target.Macromolecules.Count);
        target.BoundaryIntegrity = Math.Clamp((double)target.MembraneBarrierCount / Math.Max(1, tReq), 0.0, 1.0);

        _attackCooldownUntil[attacker.OrganismId] = _tick + 3 + (int)Math.Round(3.0 * (1.0 - attackerGate));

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

            for (int i = 0; i < 4; i++)
            {
                var (dx, dy) = CardinalDirs[dirOrder[i]];
                int nx = WrapCoord(org.GridX + dx, _gridWidth);
                int ny = WrapCoord(org.GridY + dy, _gridHeight);
                int nCell = (ny * _gridWidth) + nx;

                double score = ScoreChemotaxisCell(org, metrics, nCell, isCurrent: false);
                if (score > bestScore)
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
        if (_rng.NextDouble() < BrownianDriftProbability)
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
            sensorScore += gate * (ext - internalCount);
        }

        int crowding = _cellCount[cellIdx] - (isCurrent ? 1 : 0);
        double crowdPenalty = Math.Max(0, crowding) * 2.4;
        return sensorScore - crowdPenalty + (_rng.NextDouble() * 0.45);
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

        if (org.AgeTicks < 4 || org.BoundaryIntegrity < 0.55 || org.InternalPool.EnergyCarrier < 1)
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

        var (daughterMacros, mutationEventKind, mutationNote) = BuildDaughterMacromolecules(org, metrics.ReplicationEcErrorRate);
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
        if (remainingAfterMacros.TotalCount < 8)
        {
            return;
        }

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
        if (daughterPool.TotalCount < 4 || leftover.TotalCount < 4)
        {
            return;
        }

        // Real physical AB membrane split between parent and daughter.
        int parentMinBarrier = WorldBiochemistryHelper.ComputeMinMembraneBarrier(org.Macromolecules.Count);
        int daughterMinBarrier = WorldBiochemistryHelper.ComputeMinMembraneBarrier(daughterMacros.Count);
        int spareParentBarrier = Math.Max(0, org.MembraneBarrierCount - parentMinBarrier);
        int daughterMembraneFromParent = Math.Min(spareParentBarrier, Math.Max(daughterMinBarrier, org.MembraneBarrierCount / 2));
        if (daughterMembraneFromParent < daughterMinBarrier)
        {
            return;
        }

        // Strict conservation across all pools and physical membrane AB (including divisionEcCost EC -> SEC division drive).
        org.InternalPool = leftover;
        org.MembraneBarrierCount -= daughterMembraneFromParent;
        int parentReqBarrier = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(org.Macromolecules.Count);
        org.BoundaryIntegrity = Math.Clamp((double)org.MembraneBarrierCount / Math.Max(1, parentReqBarrier), 0.0, 1.0);
        org.EnergyReserve = ComputePhysicalEnergyProjection(org);

        var (nx, ny) = ChooseDivisionTargetCell(org.GridX, org.GridY, dirOrder);

        string genomeSignature = WorldBiochemistryHelper.ComputeGenomeSignature(daughterMacros);
        string speciesId = GetOrRegisterSpecies(genomeSignature, out bool isNewSpecies);
        string speciesName = WorldBiochemistryHelper.BuildDynamicSpeciesName(
            ExtractSpeciesSeqOrFallback(speciesId),
            daughterMacros,
            _chemistry);

        int daughterReqBarrier = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(daughterMacros.Count);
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
            BoundaryIntegrity = Math.Clamp((double)daughterMembraneFromParent / Math.Max(1, daughterReqBarrier), 0.0, 1.0),
            AgeTicks = 0,
            Generation = org.Generation + 1,
            InternalPool = daughterPool,
            Macromolecules = daughterMacros
        };

        WorldBiochemistryHelper.ReevaluateOrganismChemistry(daughter, _chemistry);
        daughter.EnergyReserve = ComputePhysicalEnergyProjection(daughter);
        newborns.Add(daughter);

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
        double replicationEcErrorRate)
    {
        var clones = new List<MacromoleculeMatrix>(parent.Macromolecules);
        double rawMut = Math.Max(0.0, (_parameters.MutationRate * 2.2) + replicationEcErrorRate);
        double mutChance = rawMut <= 0.0 ? 0.0 : (rawMut / (rawMut + 0.8));
        if (_rng.NextDouble() > mutChance || clones.Count == 0)
        {
            return (clones, null, null);
        }

        double roll = _rng.NextDouble();

        if (clones.Count < MemorySafetyMaxMacromolecules && roll < 0.25)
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
        MacromoleculeMatrix? candidate = roll > 0.80
            ? TryResizeMatrix(sourceMat)
            : TryPointMutateMatrix(sourceMat);

        if (candidate is null || !_chemistry.IsValidMutation(sourceMat, candidate, out _))
        {
            return (clones, null, null);
        }

        clones[matIdx] = candidate;
        return (clones, "Mutation", $"M{matIdx} {candidate.Rows}x{candidate.Columns}");
    }

    private MacromoleculeMatrix? TrySynthesizeAuxiliaryMacromolecule(MoleculePool availablePool)
    {
        if (availablePool.TotalCount < 4)
        {
            return null;
        }

        for (int attempt = 0; attempt < 6; attempt++)
        {
            var remaining = availablePool;
            var cells = new FunctionalMoleculeKind[4];
            bool ok = true;

            for (int c = 0; c < 4; c++)
            {
                var picked = PickExtractableMolecule(remaining);
                if (picked == FunctionalMoleculeKind.None)
                {
                    ok = false;
                    break;
                }

                cells[c] = picked;
                remaining = remaining.AddCount(picked, -1);
            }

            if (!ok)
            {
                continue;
            }

            var matrix = new MacromoleculeMatrix(2, 2, cells);
            var profile = _chemistry.EvaluateMacromolecule(matrix);
            if (profile.Stability >= WorldBiochemistryHelper.MinMatrixStability)
            {
                return matrix;
            }
        }

        return null;
    }

    private MacromoleculeMatrix? TryPointMutateMatrix(MacromoleculeMatrix source)
    {
        var cells = (FunctionalMoleculeKind[])source.Cells.Clone();
        int idx = _rng.NextInt(cells.Length);
        var current = cells[idx];
        var next = (FunctionalMoleculeKind)_rng.NextInt(1, WorldBiochemistryHelper.FunctionalMoleculeKindCount + 1);
        if (next == current)
        {
            next = (FunctionalMoleculeKind)(((int)current % WorldBiochemistryHelper.FunctionalMoleculeKindCount) + 1);
        }

        cells[idx] = next;
        return new MacromoleculeMatrix(source.Rows, source.Columns, cells);
    }

    private MacromoleculeMatrix? TryResizeMatrix(MacromoleculeMatrix source)
    {
        double area = source.Rows * source.Columns;
        double growProb = 1.0 / (1.0 + (area / 12.0));
        bool grow = _rng.NextDouble() < growProb;
        int newRows = source.Rows;
        int newCols = source.Columns;

        if (_rng.NextDouble() < 0.5)
        {
            newRows = Math.Clamp(source.Rows + (grow ? 1 : -1), MinMutationDim, MaxMutationDim);
        }
        else
        {
            newCols = Math.Clamp(source.Columns + (grow ? 1 : -1), MinMutationDim, MaxMutationDim);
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
                    cells[(r * newCols) + c] = (FunctionalMoleculeKind)_rng.NextInt(1, WorldBiochemistryHelper.FunctionalMoleculeKindCount + 1);
                }
            }
        }

        return new MacromoleculeMatrix(newRows, newCols, cells);
    }

    private void RecycleDebrisAndManageColonies(EnvironmentPulse pulse)
    {
        RebuildSpatialIndex();

        double disturbance = Sanitize(pulse.DisturbanceIntensity, 0.0, 1.5, 0.2);
        int cellCount = _cells.Length;
        int startOffset = _rng.NextInt(cellCount);
        int germLimit = Math.Max(2048, _parameters.CarryingCapacity);
        int germinatedThisTick = 0;
        int maxGermPerTick = Math.Max(1, cellCount / 400);
        double sporeGerminationScale = Math.Max(0.0, _parameters.SporeGerminationScale);
        double germinationChance = Math.Clamp(0.09 * sporeGerminationScale, 0.0, 1.0);

        for (int s = 0; s < cellCount; s++)
        {
            int i = (startOffset + s) % cellCount;
            ref var cell = ref _cells[i];

            // 1. Recycle debris back to free molecules across ALL 10 kinds (1..8 + DM + SEC).
            if (cell.DebrisMolecules.TotalCount > 0)
            {
                var debris = cell.DebrisMolecules;
                var free = cell.FreeMolecules;
                for (int k = 1; k <= WorldBiochemistryHelper.TotalMoleculeKindCount; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int d = debris.GetCount(kind);
                    if (d <= 0)
                    {
                        continue;
                    }

                    int recover = Math.Max(1, d / 4);
                    debris = debris.AddCount(kind, -recover);
                    free = free.AddCount(kind, recover);
                }

                cell.DebrisMolecules = debris;
                cell.FreeMolecules = free;
            }

            // 2. Micro-colony self-assembly in uninhabited nutrient-rich cells (only draws functional 1..8).
            bool cellEmpty = _cellCount[i] == 0;
            if (cellEmpty && cell.MicroColonyCount < 4 && cell.FreeMolecules.TotalCount >= 24 && _rng.NextDouble() < 0.045)
            {
                var (packet, remainingFree) = DrawColonyPacketFromFree(cell.FreeMolecules);
                if (packet.TotalCount >= 4)
                {
                    cell.FreeMolecules = remainingFree;
                    cell.ColonyMolecules += packet;
                    cell.MicroColonyCount++;
                }
            }
            else if (cell.MicroColonyCount > 0 && disturbance > 0.65 && _rng.NextDouble() < 0.03)
            {
                DissolveOneColonyPacket(ref cell);
            }

            // 3. Continuous micro-colony germination in empty ecological zones.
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
        int reqMembrane = WorldBiochemistryHelper.ComputeMinMembraneBarrier(1) + 2; // starter physical AB membrane
        int membraneAb = Math.Min(reqMembrane, leftover.AmphiphilicBarrier);
        if (membraneAb < WorldBiochemistryHelper.ComputeMinMembraneBarrier(1))
        {
            return false;
        }

        leftover = leftover.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, -membraneAb);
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

        int fullReq = WorldBiochemistryHelper.ComputeRequiredMembraneBarrier(1);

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
            BoundaryIntegrity = Math.Clamp((double)membraneAb / Math.Max(1, fullReq), 0.0, 1.0),
            AgeTicks = 0,
            Generation = 1,
            InternalPool = starterPool,
            Macromolecules = macros
        };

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
                for (int tries = 0; tries < 6; tries++)
                {
                    var cand = choices[_rng.NextInt(choices.Count)];
                    if (remaining.GetCount(cand) > 0)
                    {
                        picked = cand;
                        break;
                    }
                }

                if (picked == FunctionalMoleculeKind.None)
                {
                    picked = remaining.GetDominantKind();
                }

                if (picked == FunctionalMoleculeKind.None || (int)picked > WorldBiochemistryHelper.FunctionalMoleculeKindCount)
                {
                    ok = false;
                    break;
                }

                cells[c] = picked;
                remaining = remaining.AddCount(picked, -1);
            }

            if (!ok)
            {
                return null;
            }

            var mat = new MacromoleculeMatrix(2, 2, cells);
            var profile = _chemistry.EvaluateMacromolecule(mat);
            if (profile.Stability >= WorldBiochemistryHelper.MinMatrixStability)
            {
                return mat;
            }
        }

        return null;
    }

    private void LyseOrganism(OrganismState org, ref CellState cell, string reason)
    {
        var returned = org.ComputeTotalMoleculeInventory();
        cell.DebrisMolecules += returned;
        _attackCooldownUntil.Remove(org.OrganismId);
        RecordEvent("Lysis", org.SpeciesId, $"{org.OrganismId} lysed at age {org.AgeTicks} ({reason}); returned {returned.TotalCount} mol to debris.");
    }

    private void ComputeLocalCrowding(
        OrganismState org,
        int selfIdx,
        bool[] deadFlags,
        out int sameCellCount,
        out int localTotalCount,
        out double localSimilarCount)
    {
        sameCellCount = 0;
        localTotalCount = 0;
        localSimilarCount = 0;

        int cx = org.GridX;
        int cy = org.GridY;
        AccumulateCellCrowding((cy * _gridWidth) + cx, org, selfIdx, deadFlags, isSelfCell: true, ref sameCellCount, ref localTotalCount, ref localSimilarCount);

        for (int d = 0; d < 4; d++)
        {
            var (dx, dy) = CardinalDirs[d];
            int nx = WrapCoord(cx + dx, _gridWidth);
            int ny = WrapCoord(cy + dy, _gridHeight);
            AccumulateCellCrowding((ny * _gridWidth) + nx, org, selfIdx, deadFlags, isSelfCell: false, ref sameCellCount, ref localTotalCount, ref localSimilarCount);
        }

        if (localTotalCount < 1)
        {
            localTotalCount = 1;
        }
    }

    private void AccumulateCellCrowding(
        int cellIdx,
        OrganismState self,
        int selfIdx,
        bool[] deadFlags,
        bool isSelfCell,
        ref int sameCellCount,
        ref int localTotalCount,
        ref double localSimilarCount)
    {
        int head = _cellHead[cellIdx];
        while (head >= 0)
        {
            if (!deadFlags[head])
            {
                localTotalCount++;
                if (isSelfCell)
                {
                    sameCellCount++;
                }

                if (head != selfIdx)
                {
                    double compat = WorldBiochemistryHelper.ComputeMembraneCompatibility(self, _organisms[head], _chemistry);
                    localSimilarCount += compat * compat;
                }
            }

            head = _orgNext[head];
        }
    }

    private CellMetrics ComputeCellMetrics(OrganismState org)
    {
        var metrics = new CellMetrics();
        int count = org.Macromolecules.Count;
        if (count == 0)
        {
            Array.Fill(metrics.GatePermeability, UnsealedMembranePermeability);
            metrics.MembranePermeability = UnsealedMembranePermeability;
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
        double energyDriveSum = 0.0;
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
                energyDriveSum += localEnergy;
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
            : UnsealedMembranePermeability;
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
            Array.Fill(metrics.GatePermeability, UnsealedMembranePermeability);
        }

        metrics.Containment = memCount > 0
            ? Math.Clamp((0.5 * metrics.AbProtectionFactor) + (0.5 * (1.0 - metrics.MembranePermeability)), 0.0, 1.0)
            : 0.0;
        metrics.SelectiveExchange = (memCount > 0 && metrics.HasActiveTransportDrive)
            ? Math.Clamp(metrics.AlGateSensitivity, 0.0, 1.0)
            : 0.0;
        metrics.EnergyHarvestDrive = metrics.HasCatalyticRole
            ? Math.Max(0.0, energyDriveMax + (0.20 * energyDriveSum * invCount))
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

    private void PruneAttackCooldowns()
    {
        var expired = new List<string>();
        foreach (var kv in _attackCooldownUntil)
        {
            if (kv.Value <= _tick)
            {
                expired.Add(kv.Key);
            }
        }

        for (int i = 0; i < expired.Count; i++)
        {
            _attackCooldownUntil.Remove(expired[i]);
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
            total += _cells[i].DebrisMolecules.TotalCount;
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

    private static SimulationParameters NormalizeParameters(SimulationParameters p) => p with
    {
        GridWidth = Math.Clamp(p.GridWidth, 4, 128),
        GridHeight = Math.Clamp(p.GridHeight, 4, 128),
        BaseReactionRate = Sanitize(p.BaseReactionRate, 0.05, 1.0, 0.25),
        BaseDiffusionRate = Sanitize(p.BaseDiffusionRate, 0.0, 0.6, 0.15),
        MutationRate = Sanitize(p.MutationRate, 0.0, 0.4, 0.04),
        InflowMultiplier = Sanitize(p.InflowMultiplier, 0.05, 6.0, 1.0),
        DisturbanceSensitivity = Sanitize(p.DisturbanceSensitivity, 0.0, 2.0, 0.5),
        CarryingCapacity = Math.Clamp(p.CarryingCapacity, 4, 2048),
        BaselineFreeScale = Sanitize(p.BaselineFreeScale, 0.0, 10.0, 1.0),
        SporeGerminationScale = Sanitize(p.SporeGerminationScale, 0.0, 10.0, 1.0),
        MembraneWearScale = Sanitize(p.MembraneWearScale, 0.0, 10.0, 1.0),
        OsmoticPressureScale = Sanitize(p.OsmoticPressureScale, 0.0, 10.0, 1.0),
        ActiveTransportCostScale = Sanitize(p.ActiveTransportCostScale, 0.0, 10.0, 1.0),
        UpkeepScale = Sanitize(p.UpkeepScale, 0.0, 10.0, 1.0),
        SpatialGradientStrength = Sanitize(p.SpatialGradientStrength, 0.0, 5.0, 0.0),
        EcRiskRewardScale = Sanitize(p.EcRiskRewardScale, 0.0, 10.0, 1.0)
    };

    private static double Sanitize(double value, double min, double max, double fallback) =>
        double.IsFinite(value) ? Math.Clamp(value, min, max) : fallback;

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
