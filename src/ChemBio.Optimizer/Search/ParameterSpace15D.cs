using ChemBio.Core.Contracts;

namespace ChemBio.Optimizer.Search;

internal readonly record struct ContinuousDimensionSpec(
    string Name,
    double Min,
    double Max,
    int HaltonPrime,
    Func<SimulationParameters, double> Getter,
    Func<SimulationParameters, double, SimulationParameters> Setter);

internal static class ParameterSpace15D
{
    public const int CarryingCapacityFuse = 2048;

    public const int MinGridWidth = 20;
    public const int MaxGridWidth = 44;
    public const int MinGridHeight = 12;
    public const int MaxGridHeight = 24;

    public static readonly (int Width, int Height)[] Stage1GridCandidates =
    [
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

    public static readonly ContinuousDimensionSpec[] ContinuousDimensions =
    [
        new("BaseReactionRate", 0.05, 1.20, 5, p => p.BaseReactionRate, (p, v) => p with { BaseReactionRate = v }),
        new("BaseDiffusionRate", 0.05, 1.20, 7, p => p.BaseDiffusionRate, (p, v) => p with { BaseDiffusionRate = v }),
        new("MutationRate", 0.01, 0.25, 11, p => p.MutationRate, (p, v) => p with { MutationRate = v }),
        new("InflowMultiplier", 0.30, 2.50, 13, p => p.InflowMultiplier, (p, v) => p with { InflowMultiplier = v }),
        new("DisturbanceSensitivity", 0.10, 1.80, 17, p => p.DisturbanceSensitivity, (p, v) => p with { DisturbanceSensitivity = v }),
        new("BaselineFreeScale", 0.40, 2.20, 19, p => p.BaselineFreeScale, (p, v) => p with { BaselineFreeScale = v }),
        new("SporeGerminationScale", 0.20, 2.50, 23, p => p.SporeGerminationScale, (p, v) => p with { SporeGerminationScale = v }),
        new("MembraneWearScale", 0.20, 2.20, 29, p => p.MembraneWearScale, (p, v) => p with { MembraneWearScale = v }),
        new("OsmoticPressureScale", 0.20, 2.20, 31, p => p.OsmoticPressureScale, (p, v) => p with { OsmoticPressureScale = v }),
        new("ActiveTransportCostScale", 0.20, 2.00, 37, p => p.ActiveTransportCostScale, (p, v) => p with { ActiveTransportCostScale = v }),
        new("UpkeepScale", 0.20, 2.00, 41, p => p.UpkeepScale, (p, v) => p with { UpkeepScale = v }),
        new("SpatialGradientStrength", 0.00, 1.00, 43, p => p.SpatialGradientStrength, (p, v) => p with { SpatialGradientStrength = v }),
        new("EcRiskRewardScale", 0.30, 2.50, 47, p => p.EcRiskRewardScale, (p, v) => p with { EcRiskRewardScale = v })
    ];

    public static double SnapToGrid01(double value, double min, double max)
    {
        double clamped = Math.Clamp(value, min, max);
        double rounded = Math.Round(clamped, 2, MidpointRounding.AwayFromZero);
        return Math.Clamp(rounded, min, max);
    }

    public static SimulationParameters SnapAllToGrid01(SimulationParameters p)
    {
        var result = p with
        {
            GridWidth = Math.Clamp(p.GridWidth, MinGridWidth, MaxGridWidth),
            GridHeight = Math.Clamp(p.GridHeight, MinGridHeight, MaxGridHeight),
            CarryingCapacity = CarryingCapacityFuse
        };

        foreach (var dim in ContinuousDimensions)
        {
            double v = SnapToGrid01(dim.Getter(result), dim.Min, dim.Max);
            result = dim.Setter(result, v);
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
            double interp = va + ((vb - va) * t);
            result = dim.Setter(result, SnapToGrid01(interp, dim.Min, dim.Max));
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
            double span = dim.Max - dim.Min;
            double tri = (rng.NextDouble() + rng.NextDouble()) - 1.0; // [-1, 1]
            double next = dim.Getter(result) + (tri * span * fraction);
            result = dim.Setter(result, SnapToGrid01(next, dim.Min, dim.Max));
        }

        return result;
    }
}
