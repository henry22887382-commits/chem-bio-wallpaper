namespace ChemBio.Core.Contracts;

public sealed record SimulationParameters
{
    public int GridWidth { get; init; } = 16;
    public int GridHeight { get; init; } = 9;
    public double BaseReactionRate { get; init; } = 0.25;
    public double BaseDiffusionRate { get; init; } = 0.15;
    public double MutationRate { get; init; } = 0.04;
    public double InflowMultiplier { get; init; } = 1.0;
    public double DisturbanceSensitivity { get; init; } = 0.5;
    public int CarryingCapacity { get; init; } = 64;
    public int RandomSeed { get; init; } = 42;
    public double BaselineFreeScale { get; init; } = 1.0;
    public double SporeGerminationScale { get; init; } = 1.0;
    public double MembraneWearScale { get; init; } = 1.0;
    public double OsmoticPressureScale { get; init; } = 1.0;
    public double ActiveTransportCostScale { get; init; } = 1.0;
    public double UpkeepScale { get; init; } = 1.0;
    public double SpatialGradientStrength { get; init; } = 0.0;
    public double EcRiskRewardScale { get; init; } = 1.0;
}

public readonly record struct GridCellSnapshot(
    int X,
    int Y,
    MoleculePool Molecules,
    double DebrisMass,
    MoleculePool DebrisMolecules,
    int MicroColonyCount,
    FunctionalMoleculeKind DominantMolecule,
    double EnergyDensity);

public sealed record DominantSpeciesSummary(
    string SpeciesId,
    string SpeciesName,
    int PopulationCount,
    double AverageEnergyReserve,
    double AverageBoundaryIntegrity,
    ColorMotif RepresentativeMotif);

public sealed record EvolutionEventRecord(
    long Tick,
    string EventKind,
    string SpeciesId,
    string Summary);

public sealed record WorldStats(
    long Tick,
    long TotalMolecules,
    long TotalMacromolecules,
    long TotalOrgans,
    double TotalDebris,
    int TotalMicroColonies,
    int ActiveOrganismCount,
    int DistinctSpeciesCount,
    long ExpectedConservedMolecules,
    MoleculePool TotalMoleculeBreakdown,
    long CumulativeInflowMolecules = 0,
    long CumulativeOutflowMolecules = 0,
    double EnvironmentDensityRatio = 1.0,
    double CurrentInflowScale = 1.0,
    double CurrentOutflowRate = 0.0);

public sealed record WorldRenderSnapshot(
    long Tick,
    int GridWidth,
    int GridHeight,
    IReadOnlyList<GridCellSnapshot> Cells,
    IReadOnlyList<OrganismState> Organisms,
    IReadOnlyList<DominantSpeciesSummary> DominantSpecies,
    IReadOnlyList<EvolutionEventRecord> RecentEvents,
    WorldStats Stats);

public interface IWorldSimulation
{
    void Initialize(SimulationParameters parameters, IChemistryRules chemistry);
    void Step(EnvironmentPulse pulse);
    WorldRenderSnapshot GetRenderSnapshot();
    WorldStats GetStats();
    string ExportSnapshotJson();
    void ImportSnapshotJson(string json);
    void Reset(SimulationParameters parameters);
}
