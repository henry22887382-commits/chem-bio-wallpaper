using System.Globalization;
using ChemBio.Core.Contracts;

namespace ChemBio.Optimizer.Search;

internal readonly record struct ContinuousDimensionSpec(
    string Name,
    double Min,
    double Max,
    double Step,
    int HaltonPrime,
    Func<SimulationParameters, double> Getter,
    Func<SimulationParameters, double, SimulationParameters> Setter,
    bool IsLog = false);

internal static class ParameterSpace15D
{
    public const int CarryingCapacityFuse = 2048;

    public const int MinGridWidth = 16;
    public const int MaxGridWidth = 44;
    public const int MinGridHeight = 9;
    public const int MaxGridHeight = 24;

    public static readonly (int Width, int Height)[] Stage1GridCandidates =
    [
        (16, 9),
        (18, 10),
        (20, 12),
        (22, 12),
        (24, 14),
        (26, 15),
        (28, 16),
        (30, 17),
        (32, 18),
        (36, 20),
        (40, 22),
        (44, 24),
        (32, 14),
        (38, 16),
        (24, 18),
        (30, 21),
        (36, 24)
    ];

    private static readonly SimulationParameters Defaults = new();

    // Ranges are centred on the contract defaults: log dimensions span default/factor .. default*factor.
    public static readonly ContinuousDimensionSpec[] ContinuousDimensions =
    [
        LogDim("BaseReactionRate", 4, 5, p => p.BaseReactionRate, (p, v) => p with { BaseReactionRate = v }),
        LinearDim("BaseDiffusionRate", 0.00, 0.30, 0.005, 7, p => p.BaseDiffusionRate, (p, v) => p with { BaseDiffusionRate = v }),
        LogDim("MutationChance", 4, 11, p => p.MutationChance, (p, v) => p with { MutationChance = v }),
        LogDim("InflowMultiplier", 2, 13, p => p.InflowMultiplier, (p, v) => p with { InflowMultiplier = v }),
        LogDim("DisturbanceSensitivity", 4, 17, p => p.DisturbanceSensitivity, (p, v) => p with { DisturbanceSensitivity = v }),
        LogDim("BaselineFreeScale", 2, 19, p => p.BaselineFreeScale, (p, v) => p with { BaselineFreeScale = v }),
        LogDim("GerminationChance", 4, 23, p => p.GerminationChance, (p, v) => p with { GerminationChance = v }),
        LogDim("MicroColonyChance", 4, 29, p => p.MicroColonyChance, (p, v) => p with { MicroColonyChance = v }),
        LogRange("MembraneWearRate", 1e-4, 0.5, 31, p => p.MembraneWearRate, (p, v) => p with { MembraneWearRate = v }),
        LogDim("OsmoticCoefficient", 4, 37, p => p.OsmoticCoefficient, (p, v) => p with { OsmoticCoefficient = v }),
        LogDim("ActiveTransportCostScale", 4, 41, p => p.ActiveTransportCostScale, (p, v) => p with { ActiveTransportCostScale = v }),
        LogDim("MaintenancePerMolecule", 4, 43, p => p.MaintenancePerMolecule, (p, v) => p with { MaintenancePerMolecule = v }),
        LogDim("OutflowRate", 10, 47, p => p.OutflowRate, (p, v) => p with { OutflowRate = v }),
        LinearDim("SpatialGradientStrength", 0.00, 1.00, 0.01, 53, p => p.SpatialGradientStrength, (p, v) => p with { SpatialGradientStrength = v }),
        LogDim("EcRiskRewardScale", 4, 59, p => p.EcRiskRewardScale, (p, v) => p with { EcRiskRewardScale = v }),
        LogDim("BrownianDriftProbability", 4, 61, p => p.BrownianDriftProbability, (p, v) => p with { BrownianDriftProbability = v }),
        LogDim("EnvironmentalChargeRate", 4, 67, p => p.EnvironmentalChargeRate, (p, v) => p with { EnvironmentalChargeRate = v }),
        LogDim("UnsealedMembranePermeability", 2, 71, p => p.UnsealedMembranePermeability, (p, v) => p with { UnsealedMembranePermeability = v }),
        LogDim("AssemblyRate", 4, 73, p => p.AssemblyRate, (p, v) => p with { AssemblyRate = v }),
        LogDim("BondScale", 4, 79, p => p.BondScale, (p, v) => p with { BondScale = v }),
        LogDim("ActivationScale", 4, 83, p => p.ActivationScale, (p, v) => p with { ActivationScale = v }),
        LogRange("BondBreakRate", 1e-6, 0.2, 89, p => p.BondBreakRate, (p, v) => p with { BondBreakRate = v }),
        LogDim("MembraneBarrierHeight", 4, 97, p => p.MembraneBarrierHeight, (p, v) => p with { MembraneBarrierHeight = v }),
        LogDim("GapWeight", 8, 101, p => p.GapWeight, (p, v) => p with { GapWeight = v })
    ];

    private static ContinuousDimensionSpec LinearDim(
        string name, double min, double max, double step, int prime,
        Func<SimulationParameters, double> getter,
        Func<SimulationParameters, double, SimulationParameters> setter) =>
        new(name, min, max, step, prime, getter, setter);

    // For log dimensions Step is measured in ln-space (1% of the range).
    private static ContinuousDimensionSpec LogDim(
        string name, double factor, int prime,
        Func<SimulationParameters, double> getter,
        Func<SimulationParameters, double, SimulationParameters> setter)
    {
        double center = getter(Defaults);
        return LogRange(name, center / factor, center * factor, prime, getter, setter);
    }

    private static ContinuousDimensionSpec LogRange(
        string name, double min, double max, int prime,
        Func<SimulationParameters, double> getter,
        Func<SimulationParameters, double, SimulationParameters> setter) =>
        new(name, min, max, Math.Log(max / min) / 100.0, prime, getter, setter, IsLog: true);

    /// <summary>Maps a parameter value to the search coordinate (ln for log dimensions).</summary>
    public static double ToCoord(ContinuousDimensionSpec dim, double value) =>
        dim.IsLog ? Math.Log(Math.Max(value, dim.Min)) : value;

    public static double FromCoord(ContinuousDimensionSpec dim, double coord) =>
        SnapToStep(dim, dim.IsLog ? Math.Exp(coord) : coord);

    /// <summary>Value at fraction u (0..1) of the dimension's search range.</summary>
    public static double AtFraction(ContinuousDimensionSpec dim, double u)
    {
        double lo = ToCoord(dim, dim.Min);
        double hi = ToCoord(dim, dim.Max);
        return FromCoord(dim, lo + ((hi - lo) * u));
    }

    public static double SnapToStep(ContinuousDimensionSpec dim, double value)
    {
        double clamped = Math.Clamp(value, dim.Min, dim.Max);
        if (dim.IsLog)
        {
            // Three significant digits, so small values never collapse to zero.
            double sig = double.Parse(clamped.ToString("G3", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
            return Math.Clamp(sig, dim.Min, dim.Max);
        }

        double stepped = Math.Round(clamped / dim.Step, MidpointRounding.AwayFromZero) * dim.Step;
        double rounded = Math.Round(stepped, Decimals(dim), MidpointRounding.AwayFromZero);
        return Math.Clamp(rounded, dim.Min, dim.Max);
    }

    public static int Decimals(ContinuousDimensionSpec dim) =>
        Math.Max(0, (int)Math.Ceiling(-Math.Log10(dim.Step) - 1e-9));

    public static string Format(ContinuousDimensionSpec dim, double value) =>
        value.ToString(dim.IsLog ? "G3" : "F" + Decimals(dim), CultureInfo.InvariantCulture);

    public static string FormatAll(SimulationParameters p) =>
        $"Grid={p.GridWidth}x{p.GridHeight} Cap={p.CarryingCapacity} Seed={p.RandomSeed} " +
        string.Join(' ', ContinuousDimensions.Select(d => $"{d.Name}={Format(d, d.Getter(p))}"));

    public static SimulationParameters SnapAll(SimulationParameters p)
    {
        var result = p with
        {
            GridWidth = Math.Clamp(p.GridWidth, MinGridWidth, MaxGridWidth),
            GridHeight = Math.Clamp(p.GridHeight, MinGridHeight, MaxGridHeight),
            CarryingCapacity = CarryingCapacityFuse
        };

        foreach (var dim in ContinuousDimensions)
        {
            result = dim.Setter(result, SnapToStep(dim, dim.Getter(result)));
        }

        return result;
    }

    public static SimulationParameters Interpolate(
        SimulationParameters a,
        SimulationParameters b,
        double alpha,
        int seed,
        bool chooseGridFromA)
    {
        double t = Math.Clamp(alpha, 0.0, 1.0);
        int w = chooseGridFromA
            ? a.GridWidth
            : (int)Math.Round(a.GridWidth + ((b.GridWidth - a.GridWidth) * t), MidpointRounding.AwayFromZero);
        int h = chooseGridFromA
            ? a.GridHeight
            : (int)Math.Round(a.GridHeight + ((b.GridHeight - a.GridHeight) * t), MidpointRounding.AwayFromZero);

        var result = new SimulationParameters
        {
            GridWidth = Math.Clamp(w, MinGridWidth, MaxGridWidth),
            GridHeight = Math.Clamp(h, MinGridHeight, MaxGridHeight),
            CarryingCapacity = CarryingCapacityFuse,
            RandomSeed = seed
        };

        foreach (var dim in ContinuousDimensions)
        {
            double va = dim.Getter(a);
            double vb = dim.Getter(b);
            double ca = ToCoord(dim, va);
            double cb = ToCoord(dim, vb);
            result = dim.Setter(result, FromCoord(dim, ca + ((cb - ca) * t)));
        }

        return result;
    }

    public static SimulationParameters PerturbLocal(
        SimulationParameters center,
        double fraction,
        Random rng,
        int seed,
        bool allowGridJitter)
    {
        int w = center.GridWidth;
        int h = center.GridHeight;
        if (allowGridJitter)
        {
            w = Math.Clamp(w + rng.Next(-2, 3), MinGridWidth, MaxGridWidth);
            h = Math.Clamp(h + rng.Next(-1, 2), MinGridHeight, MaxGridHeight);
        }

        var result = center with
        {
            GridWidth = w,
            GridHeight = h,
            CarryingCapacity = CarryingCapacityFuse,
            RandomSeed = seed
        };

        foreach (var dim in ContinuousDimensions)
        {
            double span = ToCoord(dim, dim.Max) - ToCoord(dim, dim.Min);
            double tri = (rng.NextDouble() + rng.NextDouble()) - 1.0; // [-1, 1]
            double next = ToCoord(dim, dim.Getter(result)) + (tri * span * fraction);
            result = dim.Setter(result, FromCoord(dim, next));
        }

        return result;
    }
}
