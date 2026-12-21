using System.Text.Json.Serialization;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.World;

internal sealed class WorldSnapshotDto
{
    public int Version { get; init; } = 6;
    public required SimulationParameters Parameters { get; init; }
    public long Tick { get; init; }
    public long InitialMolecules { get; init; }
    public long CumulativeInflowMolecules { get; init; }
    public long CumulativeOutflowMolecules { get; init; }
    public double EnvironmentDensityRatio { get; init; } = 1.0;
    public double CurrentInflowScale { get; init; } = 1.0;
    public double CurrentOutflowRate { get; init; }
    public double BaselineFreePerCell { get; init; }
    public ulong RngState { get; init; }
    public int NextOrganismSeq { get; init; } = 1;
    public int NextSpeciesSeq { get; init; } = 1;
    public double PlumePhase { get; init; }
    public required WorldCellDto[] Cells { get; init; }
    public required WorldOrganismDto[] Organisms { get; init; }
    public EvolutionEventRecord[]? RecentEvents { get; init; }
    public KnownSpeciesEntry[]? KnownSpecies { get; init; }
    public AttackCooldownEntry[]? AttackCooldowns { get; init; }
}

internal sealed class WorldOrganismDto
{
    public required string OrganismId { get; init; }
    public required string SpeciesId { get; init; }
    public required string SpeciesName { get; init; }
    public int GridX { get; init; }
    public int GridY { get; init; }
    public double PositionX { get; init; }
    public double PositionY { get; init; }
    public double EnergyReserve { get; init; }
    public double BoundaryIntegrity { get; init; }
    public int AgeTicks { get; init; }
    public int Generation { get; init; }
    public MoleculePool InternalPool { get; init; }
    public int? MembraneBarrierCount { get; init; }
    public MacromoleculeMatrix[]? Macromolecules { get; init; }
}

internal sealed class WorldCellDto
{
    public MoleculePool FreeMolecules { get; init; }
    public MoleculePool DebrisMolecules { get; init; }
    public MoleculePool ColonyMolecules { get; init; }
    public int MicroColonyCount { get; init; }
}

internal sealed record KnownSpeciesEntry(
    string GenomeSignature,
    string SpeciesId);

internal sealed record AttackCooldownEntry(
    string OrganismId,
    long CooldownUntilTick);
