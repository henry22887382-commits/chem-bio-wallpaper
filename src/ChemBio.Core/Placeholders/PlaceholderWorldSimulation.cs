using System.Text.Json;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.Placeholders;

[TreeModule(Priority = 1)]
public sealed class PlaceholderWorldSimulation : IWorldSimulation
{
    private sealed class CellState
    {
        public MoleculePool Molecules { get; set; }
        public MoleculePool DebrisMolecules { get; set; }
        public int MicroColonyCount { get; set; }
    }

    private sealed class SnapshotDto
    {
        public required SimulationParameters Parameters { get; init; }
        public long Tick { get; init; }
        public long InitialMolecules { get; init; }
        public long CumulativeInflowMolecules { get; init; }
        public required CellDto[] Cells { get; init; }
        public required OrganismState[] Organisms { get; init; }
        public required EvolutionEventRecord[] RecentEvents { get; init; }
    }

    private sealed record CellDto(MoleculePool Molecules, MoleculePool DebrisMolecules, int MicroColonyCount);

    private static readonly JsonSerializerOptions JsonOptions = new()
    {
        WriteIndented = false
    };

    private SimulationParameters _parameters = new();
    private IChemistryRules _chemistry = new PlaceholderChemistryRules();
    private CellState[] _cells = [];
    private readonly List<OrganismState> _organisms = [];
    private readonly List<EvolutionEventRecord> _recentEvents = [];
    private Random _rng = new(42);
    private long _tick;
    private long _initialMolecules;
    private long _cumulativeInflowMolecules;
    private int _nextOrganismSeq = 1;

    public void Initialize(SimulationParameters parameters, IChemistryRules chemistry)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        ArgumentNullException.ThrowIfNull(chemistry);

        _parameters = parameters;
        _chemistry = chemistry;
        ResetInternal();
    }

    public void Reset(SimulationParameters parameters)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        _parameters = parameters;
        ResetInternal();
    }

    public void Step(EnvironmentPulse pulse)
    {
        ArgumentNullException.ThrowIfNull(pulse);

        _tick++;

        InjectEnvironmentalInflow(pulse);
        DiffuseMolecules(pulse);
        StepOrganisms(pulse);
        RecycleDebris();
    }

    public WorldRenderSnapshot GetRenderSnapshot()
    {
        int w = _parameters.GridWidth;
        int h = _parameters.GridHeight;
        var cellSnapshots = new GridCellSnapshot[_cells.Length];

        for (int y = 0; y < h; y++)
        {
            for (int x = 0; x < w; x++)
            {
                int idx = (y * w) + x;
                var cell = _cells[idx];
                double debrisMass = cell.DebrisMolecules.TotalCount;
                double energyDensity = (cell.Molecules.EnergyCarrier * 3.4) + (cell.Molecules.RedoxMediator * 2.1);

                cellSnapshots[idx] = new GridCellSnapshot(
                    x,
                    y,
                    cell.Molecules,
                    debrisMass,
                    cell.DebrisMolecules,
                    cell.MicroColonyCount,
                    cell.Molecules.GetDominantKind(),
                    energyDensity);
            }
        }

        var speciesSummaries = _organisms
            .GroupBy(o => o.SpeciesId)
            .Select(g =>
            {
                var first = g.First();
                var motif = first.ActiveProfile?.VisualMotif ?? new ColorMotif(160, 210, 0.7, 0.7, 2, 0.4, PatternMode.SymmetricRing);
                return new DominantSpeciesSummary(
                    g.Key,
                    first.SpeciesName,
                    g.Count(),
                    g.Average(x => x.EnergyReserve),
                    g.Average(x => x.BoundaryIntegrity),
                    motif);
            })
            .OrderByDescending(s => s.PopulationCount)
            .ToList();

        return new WorldRenderSnapshot(
            _tick,
            w,
            h,
            cellSnapshots,
            _organisms.ToList(),
            speciesSummaries,
            _recentEvents.ToList(),
            GetStats());
    }

    public WorldStats GetStats()
    {
        var breakdown = MoleculePool.Empty;
        double totalDebris = 0;
        int totalColonies = 0;

        for (int i = 0; i < _cells.Length; i++)
        {
            breakdown += _cells[i].Molecules;
            breakdown += _cells[i].DebrisMolecules;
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
            totalOrgans += org.Organs.Count;
            for (int j = 0; j < org.Organs.Count; j++)
            {
                totalMacromolecules += org.Organs[j].Blueprint.Macromolecules.Count;
            }
        }

        long expected = _initialMolecules + _cumulativeInflowMolecules;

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
            TotalMoleculeBreakdown: breakdown);
    }

    public string ExportSnapshotJson()
    {
        var dto = new SnapshotDto
        {
            Parameters = _parameters,
            Tick = _tick,
            InitialMolecules = _initialMolecules,
            CumulativeInflowMolecules = _cumulativeInflowMolecules,
            Cells = _cells.Select(c => new CellDto(c.Molecules, c.DebrisMolecules, c.MicroColonyCount)).ToArray(),
            Organisms = _organisms.ToArray(),
            RecentEvents = _recentEvents.ToArray()
        };

        return JsonSerializer.Serialize(dto, JsonOptions);
    }

    public void ImportSnapshotJson(string json)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(json);
        var dto = JsonSerializer.Deserialize<SnapshotDto>(json, JsonOptions)
            ?? throw new InvalidOperationException("Failed to deserialize world snapshot.");

        _parameters = dto.Parameters;
        _tick = dto.Tick;
        _initialMolecules = dto.InitialMolecules;
        _cumulativeInflowMolecules = dto.CumulativeInflowMolecules;
        _cells = dto.Cells
            .Select(c => new CellState
            {
                Molecules = c.Molecules,
                DebrisMolecules = c.DebrisMolecules,
                MicroColonyCount = c.MicroColonyCount
            })
            .ToArray();

        _organisms.Clear();
        _organisms.AddRange(dto.Organisms);

        _recentEvents.Clear();
        _recentEvents.AddRange(dto.RecentEvents);
    }

    private void ResetInternal()
    {
        _tick = 0;
        _cumulativeInflowMolecules = 0;
        _nextOrganismSeq = 1;
        _organisms.Clear();
        _recentEvents.Clear();
        _rng = new Random(_parameters.RandomSeed);

        int count = Math.Max(1, _parameters.GridWidth * _parameters.GridHeight);
        _cells = new CellState[count];
        for (int i = 0; i < count; i++)
        {
            _cells[i] = new CellState
            {
                Molecules = new MoleculePool(
                    AmphiphilicBarrier: 6,
                    CatalyticResidue: 4,
                    EnergyCarrier: 5,
                    TemplateMonomer: 4,
                    RedoxMediator: 4,
                    AllostericLigand: 4,
                    TransmembraneCarrier: 3,
                    HydrolyticCleaver: 2),
                DebrisMolecules = MoleculePool.Empty,
                MicroColonyCount = i % 5 == 0 ? 1 : 0
            };
        }

        SeedInitialOrganisms();
        _initialMolecules = ComputeCurrentTotalMolecules();
    }

    private void SeedInitialOrganisms()
    {
        var matrixSeal = new MacromoleculeMatrix(3, 3,
        [
            FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.TransmembraneCarrier, FunctionalMoleculeKind.AmphiphilicBarrier,
            FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.AmphiphilicBarrier,
            FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.AmphiphilicBarrier
        ]);

        var matrixCore = new MacromoleculeMatrix(3, 3,
        [
            FunctionalMoleculeKind.RedoxMediator, FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.CatalyticResidue,
            FunctionalMoleculeKind.AllostericLigand, FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.TemplateMonomer,
            FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.RedoxMediator, FunctionalMoleculeKind.HydrolyticCleaver
        ]);

        var organA = _chemistry.AssembleOrgan("organ-envelope", [matrixSeal]);
        var organB = _chemistry.AssembleOrgan("organ-metabolic-core", [matrixCore]);
        var primaryProfile = _chemistry.EvaluateMacromolecule(matrixCore);

        int seedCount = Math.Min(4, Math.Max(1, _parameters.CarryingCapacity / 8));
        for (int i = 0; i < seedCount; i++)
        {
            int gx = (i * 3 + 1) % _parameters.GridWidth;
            int gy = (i * 2 + 1) % _parameters.GridHeight;

            var organism = new OrganismState
            {
                OrganismId = $"org-{_nextOrganismSeq++}",
                SpeciesId = i % 2 == 0 ? "sp-autopoietic-alpha" : "sp-autopoietic-beta",
                SpeciesName = i % 2 == 0 ? "Autopoietic-Lineage-Alpha" : "Autopoietic-Lineage-Beta",
                GridX = gx,
                GridY = gy,
                PositionX = gx + 0.5,
                PositionY = gy + 0.5,
                EnergyReserve = 12.0,
                BoundaryIntegrity = 1.0,
                AgeTicks = 0,
                Generation = 1,
                InternalPool = new MoleculePool(4, 3, 4, 3, 3, 3, 2, 1),
                Organs =
                [
                    new OrganInstance { Blueprint = organA, Integrity = 1.0, StoredEnergy = 3.0, IsActive = true },
                    new OrganInstance { Blueprint = organB, Integrity = 1.0, StoredEnergy = 4.0, IsActive = true }
                ],
                ActiveProfile = primaryProfile
            };

            _organisms.Add(organism);
        }

        RecordEvent("Seed", "sp-autopoietic-alpha", $"Seeded {_organisms.Count} autopoietic protocells.");
    }

    private void InjectEnvironmentalInflow(EnvironmentPulse pulse)
    {
        int hotspots = Math.Clamp(pulse.ActiveHotspotCount, 1, _cells.Length);
        int factor = Math.Max(1, (int)Math.Round(_parameters.InflowMultiplier));
        var perHotspot = pulse.MoleculeInflow * factor;

        for (int h = 0; h < hotspots; h++)
        {
            int idx = _rng.Next(_cells.Length);
            _cells[idx].Molecules += perHotspot;
            _cumulativeInflowMolecules += perHotspot.TotalCount;
        }
    }

    private void DiffuseMolecules(EnvironmentPulse pulse)
    {
        if (_cells.Length <= 1) return;

        int w = _parameters.GridWidth;
        int h = _parameters.GridHeight;
        double rate = Math.Clamp(_parameters.BaseDiffusionRate + pulse.DiffusionRate * 0.25, 0.0, 0.5);
        if (rate <= 0.0) return;

        for (int y = 0; y < h; y++)
        {
            for (int x = 0; x < w; x++)
            {
                int idx = (y * w) + x;
                int nx = (x + 1) % w;
                int nIdx = (y * w) + nx;

                for (int k = 1; k <= 10; k++)
                {
                    var kind = (FunctionalMoleculeKind)k;
                    int c1 = _cells[idx].Molecules.GetCount(kind);
                    int c2 = _cells[nIdx].Molecules.GetCount(kind);
                    int diff = c1 - c2;
                    if (diff >= 2)
                    {
                        int transfer = Math.Max(1, (int)(diff * rate * 0.5));
                        transfer = Math.Min(transfer, diff / 2);
                        _cells[idx].Molecules = _cells[idx].Molecules.AddCount(kind, -transfer);
                        _cells[nIdx].Molecules = _cells[nIdx].Molecules.AddCount(kind, transfer);
                    }
                }
            }
        }
    }

    private void StepOrganisms(EnvironmentPulse pulse)
    {
        var newborns = new List<OrganismState>();
        var deadIndices = new List<int>();

        for (int i = 0; i < _organisms.Count; i++)
        {
            var org = _organisms[i];
            org.AgeTicks++;

            int cellIdx = (Math.Clamp(org.GridY, 0, _parameters.GridHeight - 1) * _parameters.GridWidth) +
                          Math.Clamp(org.GridX, 0, _parameters.GridWidth - 1);
            var cell = _cells[cellIdx];

            // Selective uptake of free molecules from current grid cell
            for (int k = 1; k <= 10; k++)
            {
                var kind = (FunctionalMoleculeKind)k;
                int available = cell.Molecules.GetCount(kind);
                if (available > 0)
                {
                    int take = Math.Min(1, available);
                    cell.Molecules = cell.Molecules.AddCount(kind, -take);
                    org.InternalPool = org.InternalPool.AddCount(kind, take);
                }
            }

            // Execute organ coupled reactions strictly conserving molecule counts
            for (int o = 0; o < org.Organs.Count; o++)
            {
                var organ = org.Organs[o];
                if (!organ.IsActive) continue;

                foreach (var rx in organ.Blueprint.NetReactions)
                {
                    if (org.InternalPool.ContainsAtLeast(rx.Inputs))
                    {
                        org.InternalPool = (org.InternalPool - rx.Inputs) + rx.Outputs;
                        org.EnergyReserve += rx.EnergyDelta * pulse.ReactionEase;
                    }
                }
            }

            double containment = org.Organs.Count > 0
                ? org.Organs.Average(x => x.Blueprint.Capabilities.Containment)
                : 0.2;

            double stress = pulse.DisturbanceIntensity * _parameters.DisturbanceSensitivity * (1.0 - containment * 0.7);
            org.EnergyReserve -= 0.45 + stress * 0.5;
            org.BoundaryIntegrity = Math.Clamp(org.BoundaryIntegrity + (containment * 0.04) - stress * 0.08, 0.0, 1.0);

            if (org.BoundaryIntegrity <= 0.05 || org.EnergyReserve <= -5.0)
            {
                // Autopoietic lysis: return 100% of internal + organ molecules to grid debris
                var totalReturned = org.ComputeTotalMoleculeInventory();
                cell.DebrisMolecules += totalReturned;
                deadIndices.Add(i);
                RecordEvent("Lysis", org.SpeciesId, $"{org.OrganismId} lysed; returned {totalReturned.TotalCount} molecules.");
                continue;
            }

            // Division check: daughter organs + daughter pool must come strictly from parent's InternalPool
            if (_organisms.Count + newborns.Count < _parameters.CarryingCapacity &&
                org.EnergyReserve >= 16.0 &&
                org.AgeTicks >= 5)
            {
                var organCost = MoleculePool.Empty;
                for (int o = 0; o < org.Organs.Count; o++)
                {
                    foreach (var m in org.Organs[o].Blueprint.Macromolecules)
                    {
                        organCost += m.GetMoleculeCost();
                    }
                }

                var minDaughterPool = new MoleculePool(2, 1, 2, 1, 1, 1, 1, 0);
                var requiredFromParent = organCost + minDaughterPool;

                if (org.InternalPool.ContainsAtLeast(requiredFromParent))
                {
                    org.InternalPool -= requiredFromParent;
                    org.EnergyReserve *= 0.5;

                    int dx = _rng.Next(-1, 2);
                    int dy = _rng.Next(-1, 2);
                    int nx = (org.GridX + dx + _parameters.GridWidth) % _parameters.GridWidth;
                    int ny = (org.GridY + dy + _parameters.GridHeight) % _parameters.GridHeight;

                    var daughterOrgans = org.Organs
                        .Select(o => new OrganInstance
                        {
                            Blueprint = o.Blueprint,
                            Integrity = 1.0,
                            StoredEnergy = 2.0,
                            IsActive = true
                        })
                        .ToList();

                    var daughter = new OrganismState
                    {
                        OrganismId = $"org-{_nextOrganismSeq++}",
                        SpeciesId = org.SpeciesId,
                        SpeciesName = org.SpeciesName,
                        GridX = nx,
                        GridY = ny,
                        PositionX = nx + 0.5,
                        PositionY = ny + 0.5,
                        EnergyReserve = org.EnergyReserve,
                        BoundaryIntegrity = 0.95,
                        AgeTicks = 0,
                        Generation = org.Generation + 1,
                        InternalPool = minDaughterPool,
                        Organs = daughterOrgans,
                        ActiveProfile = org.ActiveProfile
                    };

                    newborns.Add(daughter);
                    RecordEvent("Division", daughter.SpeciesId, $"{org.OrganismId} divided into {daughter.OrganismId} (Gen {daughter.Generation}).");
                }
            }
        }

        for (int i = deadIndices.Count - 1; i >= 0; i--)
        {
            _organisms.RemoveAt(deadIndices[i]);
        }

        if (newborns.Count > 0)
        {
            _organisms.AddRange(newborns);
        }
    }

    private void RecycleDebris()
    {
        for (int i = 0; i < _cells.Length; i++)
        {
            var cell = _cells[i];
            if (cell.DebrisMolecules.TotalCount == 0) continue;

            for (int k = 1; k <= 10; k++)
            {
                var kind = (FunctionalMoleculeKind)k;
                int debris = cell.DebrisMolecules.GetCount(kind);
                if (debris > 0)
                {
                    int recover = Math.Max(1, debris / 4);
                    cell.DebrisMolecules = cell.DebrisMolecules.AddCount(kind, -recover);
                    cell.Molecules = cell.Molecules.AddCount(kind, recover);
                }
            }
        }
    }

    private long ComputeCurrentTotalMolecules()
    {
        long total = 0;
        for (int i = 0; i < _cells.Length; i++)
        {
            total += _cells[i].Molecules.TotalCount;
            total += _cells[i].DebrisMolecules.TotalCount;
        }

        for (int i = 0; i < _organisms.Count; i++)
        {
            total += _organisms[i].ComputeTotalMoleculeInventory().TotalCount;
        }

        return total;
    }

    private void RecordEvent(string kind, string speciesId, string summary)
    {
        _recentEvents.Add(new EvolutionEventRecord(_tick, kind, speciesId, summary));
        if (_recentEvents.Count > 32)
        {
            _recentEvents.RemoveAt(0);
        }
    }
}
