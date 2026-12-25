namespace ChemBio.Core.Contracts;

public sealed record SimulationParameters
{
    public int GridWidth { get; init; } = 16;
    public int GridHeight { get; init; } = 9;
    public double BaseReactionRate { get; init; } = 0.25;
    public double BaseDiffusionRate { get; init; } = 0.15;
    public double MutationChance { get; init; } = 0.04;
    public double InflowMultiplier { get; init; } = 1.0;
    public double DisturbanceSensitivity { get; init; } = 0.5;
    public int CarryingCapacity { get; init; } = 64;
    public int RandomSeed { get; init; } = 42;
    public double BaselineFreeScale { get; init; } = 1.0;
    public double GerminationChance { get; init; } = 0.09;
    public double MicroColonyChance { get; init; } = 0.045;
    public double MembraneWearRate { get; init; } = 0.05;
    public double OsmoticCoefficient { get; init; } = 1.0;
    public double ActiveTransportCostScale { get; init; } = 1.0;
    public double MaintenancePerMolecule { get; init; } = 0.02;
    public double OutflowRate { get; init; } = 0.0002;
    public double SpatialGradientStrength { get; init; } = 0.0;
    public double EcRiskRewardScale { get; init; } = 1.0;
    public double BrownianDriftProbability { get; init; } = 0.02;
    public double EnvironmentalChargeRate { get; init; } = 0.05;
    public double UnsealedMembranePermeability { get; init; } = 1.0;
    // k in the macromolecule assembly odds x = k * (HC + CR + RM of the parent) * (1 + parent cutting strength).
    public double AssemblyRate { get; init; } = 1.0;
    // Rate of bond decay: each exposed bond of a macromolecule adds k = rate * ReactionEase * d * e * exp(-barrier).
    public double BondBreakRate { get; init; } = 0.05;
    // G in the passive rate e^(-G * (1 - affinity to AB)) across the covered part of a membrane without carriers.
    public double MembraneBarrierHeight { get; init; } = 10.0;
    // Weight of the empty gap when a matrix position is drawn, in units of one molecule kind (0 = never a gap).
    public double GapWeight { get; init; } = 1.0;
    // Chemistry knobs: bond energy scale and activation energy scale of the pseudo-chemistry rules.
    public double BondScale { get; init; } = 1.0;
    public double ActivationScale { get; init; } = 1.0;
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
    WorldStats Stats)
{
    // Chemistry knobs the simulation is running with, so views evaluate macromolecules the same way.
    public double BondScale { get; init; } = 1.0;
    public double ActivationScale { get; init; } = 1.0;
}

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
