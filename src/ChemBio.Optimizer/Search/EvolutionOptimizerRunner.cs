using ChemBio.Core;
using ChemBio.Core.Contracts;

namespace ChemBio.Optimizer.Search;

internal sealed record TwoPassOptimizationResult(
    OptimizationResult Optimization,
    TrialEvaluation Pass1Best,
    int Pass1Trials,
    int Pass1Ticks,
    int Pass1ConservedCount,
    TrialEvaluation Pass2Best,
    int Pass2Trials,
    int Pass2Ticks,
    int Pass2ConservedCount);

[TreeModule(Priority = 10)]
public sealed class EvolutionOptimizerRunner : IOptimizerRunner
{
    public const int DefaultCarryingCapacity = 2048;
    public const double MinReactionRate = 0.0625;
    public const double MaxReactionRate = 1.00;
    public const double MinDiffusionRate = 0.00;
    public const double MaxDiffusionRate = 0.30;
    public const double MinMutationChance = 0.01;
    public const double MaxMutationChance = 0.16;
    public const double MinInflowMultiplier = 0.50;
    public const double MaxInflowMultiplier = 2.00;
    public const double MinDisturbanceSensitivity = 0.125;
    public const double MaxDisturbanceSensitivity = 2.00;

    private static readonly (int Width, int Height)[] GridScaleCandidates =
    [
        (20, 11),
        (24, 14),
        (28, 16),
        (32, 18)
    ];

    public OptimizationResult RunOptimization(
        SimulationParameters seedParameters,
        IChemistryRules chemistry,
        int trials,
        int ticksPerTrial)
    {
        ArgumentNullException.ThrowIfNull(seedParameters);
        ArgumentNullException.ThrowIfNull(chemistry);

        int safeTrials = Math.Max(1, trials);
        int safeTicks = Math.Max(1, ticksPerTrial);

        // Keep --smoke / small budgets exact single-pass so EvaluatedTrials == trials.
        if (safeTrials <= 8)
        {
            var trajectory = WorkloadTrajectoryGenerator.GenerateTrajectory(safeTicks, seedParameters.RandomSeed);
            var candidates = BuildPass1Candidates(seedParameters, safeTrials);
            var evaluations = EvaluateBatch(candidates, chemistry, trajectory);
            var (best, conservedCount) = SelectBestAndCountConserved(evaluations);
            RequireSurvivor(best, evaluations);
            string summary = BuildSinglePassSummary(best, safeTrials, safeTicks, conservedCount);

            return new OptimizationResult(
                BestParameters: best.Parameters,
                FitnessScore: best.FitnessScore,
                EvaluatedTrials: safeTrials,
                TotalTicksSimulated: safeTrials * safeTicks,
                FinalStats: best.FinalStats,
                Summary: summary);
        }

        int pass2Trials = Math.Max(8, safeTrials / 3);
        int pass2Ticks = Math.Max(safeTicks, (int)Math.Round(safeTicks * 1.5));
        return RunTwoPassOptimization(seedParameters, chemistry, safeTrials, safeTicks, pass2Trials, pass2Ticks).Optimization;
    }

    internal TwoPassOptimizationResult RunTwoPassOptimization(
        SimulationParameters seedParameters,
        IChemistryRules chemistry,
        int pass1Trials,
        int pass1Ticks,
        int pass2Trials,
        int pass2Ticks)
    {
        ArgumentNullException.ThrowIfNull(seedParameters);
        ArgumentNullException.ThrowIfNull(chemistry);

        int safeP1Trials = Math.Max(1, pass1Trials);
        int safeP1Ticks = Math.Max(1, pass1Ticks);
        int safeP2Trials = Math.Max(1, pass2Trials);
        int safeP2Ticks = Math.Max(1, pass2Ticks);

        // Pass 1: Broad Halton quasi-random + jitter search.
        var p1Trajectory = WorkloadTrajectoryGenerator.GenerateTrajectory(safeP1Ticks, seedParameters.RandomSeed);
        var p1Candidates = BuildPass1Candidates(seedParameters, safeP1Trials);
        var p1Evaluations = EvaluateBatch(p1Candidates, chemistry, p1Trajectory);
        var (p1Best, p1Conserved) = SelectBestAndCountConserved(p1Evaluations);
        RequireSurvivor(p1Best, p1Evaluations);

        var elites = p1Evaluations
            .Where(e => !e.Eliminated)
            .OrderByDescending(e => e.Conserved)
            .ThenByDescending(e => e.FitnessScore)
            .ThenBy(e => e.TrialIndex)
            .Take(Math.Min(6, p1Evaluations.Length))
            .Select(e => e.Parameters)
            .ToArray();

        // Pass 2: Local interpolation + small perturbation refinement around top-6 elites.
        var p2Trajectory = WorkloadTrajectoryGenerator.GenerateTrajectory(safeP2Ticks, unchecked(seedParameters.RandomSeed ^ 0x2F6E2B1));
        var p2Candidates = BuildPass2Candidates(elites, safeP2Trials, seedParameters.RandomSeed);
        var p2Evaluations = EvaluateBatch(p2Candidates, chemistry, p2Trajectory);
        var (p2Best, p2Conserved) = SelectBestAndCountConserved(p2Evaluations);
        RequireSurvivor(p2Best, p2Evaluations);

        string summary = BuildTwoPassSummary(
            p1Best, safeP1Trials, safeP1Ticks, p1Conserved,
            p2Best, safeP2Trials, safeP2Ticks, p2Conserved);

        var optimization = new OptimizationResult(
            BestParameters: p2Best.Parameters,
            FitnessScore: p2Best.FitnessScore,
            EvaluatedTrials: safeP1Trials + safeP2Trials,
            TotalTicksSimulated: (safeP1Trials * safeP1Ticks) + (safeP2Trials * safeP2Ticks),
            FinalStats: p2Best.FinalStats,
            Summary: summary);

        return new TwoPassOptimizationResult(
            Optimization: optimization,
            Pass1Best: p1Best,
            Pass1Trials: safeP1Trials,
            Pass1Ticks: safeP1Ticks,
            Pass1ConservedCount: p1Conserved,
            Pass2Best: p2Best,
            Pass2Trials: safeP2Trials,
            Pass2Ticks: safeP2Ticks,
            Pass2ConservedCount: p2Conserved);
    }

    private static TrialEvaluation[] EvaluateBatch(
        SimulationParameters[] candidates,
        IChemistryRules chemistry,
        IReadOnlyList<WorkloadStep> trajectory)
    {
        var evaluations = new TrialEvaluation[candidates.Length];
        Parallel.For(0, candidates.Length, t =>
        {
            evaluations[t] = TrialEvaluator.Evaluate(t, candidates[t], chemistry, trajectory);
        });
        return evaluations;
    }

    private static (TrialEvaluation Best, int ConservedCount) SelectBestAndCountConserved(
        TrialEvaluation[] evaluations)
    {
        var best = evaluations[0];
        int conservedCount = evaluations[0].Conserved ? 1 : 0;

        for (int i = 1; i < evaluations.Length; i++)
        {
            var current = evaluations[i];
            if (current.Conserved) conservedCount++;
            if (IsBetterTrial(current, best)) best = current;
        }

        return (best, conservedCount);
    }

    private static SimulationParameters[] BuildPass1Candidates(
        SimulationParameters seedParameters,
        int totalTrials)
    {
        var candidates = new SimulationParameters[totalTrials];
        candidates[0] = seedParameters with { CarryingCapacity = DefaultCarryingCapacity };

        for (int t = 1; t < totalTrials; t++)
        {
            int trialSeed = DeriveTrialSeed(seedParameters.RandomSeed, t);
            var rng = new Random(trialSeed);

            double uGrid = BlendSample(Halton(t, 2), rng.NextDouble(), 0.25);
            double uReact = BlendSample(Halton(t, 3), rng.NextDouble(), 0.22);
            double uDiff = BlendSample(Halton(t, 5), rng.NextDouble(), 0.22);
            double uMut = BlendSample(Halton(t, 7), rng.NextDouble(), 0.22);
            double uInflow = BlendSample(Halton(t, 11), rng.NextDouble(), 0.22);
            double uDisturb = BlendSample(Halton(t, 13), rng.NextDouble(), 0.22);

            int gridIdx = (t <= GridScaleCandidates.Length)
                ? (t - 1)
                : Math.Clamp((int)Math.Floor(uGrid * GridScaleCandidates.Length), 0, GridScaleCandidates.Length - 1);
            var (gridW, gridH) = GridScaleCandidates[gridIdx];

            candidates[t] = seedParameters with
            {
                GridWidth = gridW,
                GridHeight = gridH,
                BaseReactionRate = RoundTo(Lerp(MinReactionRate, MaxReactionRate, uReact), 4),
                BaseDiffusionRate = RoundTo(Lerp(MinDiffusionRate, MaxDiffusionRate, uDiff), 4),
                MutationChance = RoundTo(Lerp(MinMutationChance, MaxMutationChance, uMut), 4),
                InflowMultiplier = RoundTo(Lerp(MinInflowMultiplier, MaxInflowMultiplier, uInflow), 4),
                DisturbanceSensitivity = RoundTo(Lerp(MinDisturbanceSensitivity, MaxDisturbanceSensitivity, uDisturb), 4),
                CarryingCapacity = DefaultCarryingCapacity,
                RandomSeed = trialSeed
            };
        }

        return candidates;
    }

    private static SimulationParameters[] BuildPass2Candidates(
        SimulationParameters[] elites,
        int totalTrials,
        int baseSeed)
    {
        var candidates = new SimulationParameters[totalTrials];
        int eliteCount = Math.Max(1, elites.Length);

        for (int t = 0; t < totalTrials; t++)
        {
            if (t == 0)
            {
                candidates[t] = elites[0] with { CarryingCapacity = DefaultCarryingCapacity };
                continue;
            }

            int trialSeed = DeriveTrialSeed(unchecked(baseSeed ^ 0x4B1D5E37), t + 10_000);
            var rng = new Random(trialSeed);

            // Preserve top elites verbatim in early slots, then interpolate + perturb.
            if (t < Math.Min(eliteCount, 3))
            {
                candidates[t] = elites[t] with { CarryingCapacity = DefaultCarryingCapacity };
                continue;
            }

            int idxA = rng.Next(eliteCount);
            int idxB = rng.Next(eliteCount);
            if (eliteCount > 1 && idxB == idxA) idxB = (idxA + 1) % eliteCount;

            var a = elites[idxA];
            var b = elites[idxB];
            double alpha = 0.15 + (rng.NextDouble() * 0.70);
            double jitterScale = t < totalTrials / 2 ? 0.10 : 0.05;

            var gridOwner = rng.NextDouble() < alpha ? a : b;

            candidates[t] = gridOwner with
            {
                GridWidth = gridOwner.GridWidth,
                GridHeight = gridOwner.GridHeight,
                BaseReactionRate = PerturbClamp(Lerp(a.BaseReactionRate, b.BaseReactionRate, alpha), MinReactionRate, MaxReactionRate, jitterScale, rng),
                BaseDiffusionRate = PerturbClamp(Lerp(a.BaseDiffusionRate, b.BaseDiffusionRate, alpha), MinDiffusionRate, MaxDiffusionRate, jitterScale, rng),
                MutationChance = PerturbClamp(Lerp(a.MutationChance, b.MutationChance, alpha), MinMutationChance, MaxMutationChance, jitterScale, rng),
                InflowMultiplier = PerturbClamp(Lerp(a.InflowMultiplier, b.InflowMultiplier, alpha), MinInflowMultiplier, MaxInflowMultiplier, jitterScale, rng),
                DisturbanceSensitivity = PerturbClamp(Lerp(a.DisturbanceSensitivity, b.DisturbanceSensitivity, alpha), MinDisturbanceSensitivity, MaxDisturbanceSensitivity, jitterScale, rng),
                CarryingCapacity = DefaultCarryingCapacity,
                RandomSeed = trialSeed
            };
        }

        return candidates;
    }

    private static double PerturbClamp(double center, double min, double max, double fraction, Random rng)
    {
        double span = max - min;
        double triNoise = (rng.NextDouble() + rng.NextDouble()) - 1.0; // [-1, 1]
        return RoundTo(Math.Clamp(center + (triNoise * span * fraction), min, max), 4);
    }

    private static bool IsBetterTrial(TrialEvaluation candidate, TrialEvaluation currentBest)
    {
        if (candidate.Eliminated != currentBest.Eliminated) return currentBest.Eliminated;
        if (candidate.Conserved != currentBest.Conserved) return candidate.Conserved;
        if (candidate.FitnessScore > currentBest.FitnessScore + 1e-9) return true;
        if (Math.Abs(candidate.FitnessScore - currentBest.FitnessScore) <= 1e-9) return candidate.TrialIndex < currentBest.TrialIndex;
        return false;
    }

    private static void RequireSurvivor(TrialEvaluation best, TrialEvaluation[] evaluations)
    {
        if (!best.Eliminated) return;
        throw new InvalidOperationException(
            $"全部 {evaluations.Length} 組候選都撞到族群上限而淘汰（撐最久撞在第 {evaluations.Max(e => e.CapHitTick)} 步），沒有最佳解。");
    }

    private static string BuildSinglePassSummary(
        TrialEvaluation best,
        int trials,
        int ticksPerTrial,
        int conservedCount)
    {
        var p = best.Parameters;
        var s = best.FinalStats;
        return
            $"單階段尋優 {trials}×{ticksPerTrial}（守恆 {conservedCount}/{trials}，Conserved={best.Conserved}）｜" +
            $"Grid={p.GridWidth}x{p.GridHeight} Cap={p.CarryingCapacity} React={p.BaseReactionRate:F4} Diff={p.BaseDiffusionRate:F4} Mut={p.MutationChance:F4} Inflow={p.InflowMultiplier:F4} Disturb={p.DisturbanceSensitivity:F4}｜" +
            $"存活={s.ActiveOrganismCount} 物種={s.DistinctSpeciesCount}(累積={best.ObservedUniqueSpeciesCount}/峰={best.PeakSpeciesCount}) Gen={best.MaxGeneration}(均={best.MeanGeneration:F2}) 大分子/細胞={best.FinalAvgMacromoleculesPerCell:F2}｜" +
            $"總分={best.FitnessScore:F2}/400 [平衡={best.BalanceScore:F1} 分工={best.SpecializationScore:F1} 廢物與膜={best.WasteMembraneScore:F1} 漂移適應={best.DriftShockScore:F1}]" +
            Environment.NewLine +
            $"全部參數：{ParameterSpace15D.FormatAll(p)}";
    }

    private static string BuildTwoPassSummary(
        TrialEvaluation p1, int p1Trials, int p1Ticks, int p1Conserved,
        TrialEvaluation p2, int p2Trials, int p2Ticks, int p2Conserved)
    {
        var p = p2.Parameters;
        var s = p2.FinalStats;
        return
            $"Pass1={p1Trials}×{p1Ticks}(守恆 {p1Conserved}/{p1Trials}) 總分={p1.FitnessScore:F2} [平衡={p1.BalanceScore:F1}, 分工={p1.SpecializationScore:F1}, 廢物與膜={p1.WasteMembraneScore:F1}, 漂移={p1.DriftShockScore:F1}]" +
            Environment.NewLine +
            $"Pass2={p2Trials}×{p2Ticks}(守恆 {p2Conserved}/{p2Trials}) 總分={p2.FitnessScore:F2} [平衡={p2.BalanceScore:F1}, 分工={p2.SpecializationScore:F1}, 廢物與膜={p2.WasteMembraneScore:F1}, 漂移={p2.DriftShockScore:F1}]" +
            Environment.NewLine +
            $"進步幅度：總分={p2.FitnessScore - p1.FitnessScore:+0.00;-0.00;0.00} [平衡={p2.BalanceScore - p1.BalanceScore:+0.0;-0.0;0.0}, 分工={p2.SpecializationScore - p1.SpecializationScore:+0.0;-0.0;0.0}, 廢物與膜={p2.WasteMembraneScore - p1.WasteMembraneScore:+0.0;-0.0;0.0}, 漂移={p2.DriftShockScore - p1.DriftShockScore:+0.0;-0.0;0.0}]" +
            Environment.NewLine +
            $"最佳參數：Grid={p.GridWidth}x{p.GridHeight} Cap={p.CarryingCapacity} React={p.BaseReactionRate:F4} Diff={p.BaseDiffusionRate:F4} Mut={p.MutationChance:F4} Inflow={p.InflowMultiplier:F4} Disturb={p.DisturbanceSensitivity:F4} Seed={p.RandomSeed}" +
            Environment.NewLine +
            $"全部參數：{ParameterSpace15D.FormatAll(p)}" +
            Environment.NewLine +
            $"期末狀態：存活={s.ActiveOrganismCount}(峰={p2.PeakOrganismCount}) 物種={s.DistinctSpeciesCount}(累積={p2.ObservedUniqueSpeciesCount}/峰={p2.PeakSpeciesCount}) Gen={p2.MaxGeneration}(均={p2.MeanGeneration:F2}) 每細胞大分子={p2.FinalAvgMacromoleculesPerCell:F2}(均={p2.MeanMacromoleculesPerCell:F2}) 膜AB={p2.FinalAvgMembraneAb:F2} 完整度={p2.FinalAvgBoundaryIntegrity:F3}" +
            Environment.NewLine +
            $"角色比例：CR={p2.RoleCrRatio:P1} TC={p2.RoleTcRatio:P1} TM={p2.RoleTmRatio:P1} TC+EC主動排廢={p2.RoleActiveTransportRatio:P1}" +
            Environment.NewLine +
            $"廢物分佈(期末/峰值)：DM 胞內={p2.FinalIntracellularDm}/{p2.PeakIntracellularDm} 環境={p2.FinalEnvironmentDm}/{p2.PeakEnvironmentDm}；SEC 胞內={p2.FinalIntracellularSec}/{p2.PeakIntracellularSec} 環境={p2.FinalEnvironmentSec}/{p2.PeakEnvironmentSec}";
    }

    private static int DeriveTrialSeed(int baseSeed, int trialIndex)
    {
        unchecked
        {
            uint x = (uint)baseSeed ^ ((uint)trialIndex * 0x9E3779B9u);
            x ^= x >> 16;
            x *= 0x85EBCA6Bu;
            x ^= x >> 13;
            x *= 0xC2B2AE35u;
            x ^= x >> 16;
            return (int)(x & 0x7FFFFFFFu);
        }
    }

    private static double Halton(int index, int primeBase)
    {
        double f = 1.0;
        double r = 0.0;
        int i = index;
        while (i > 0)
        {
            f /= primeBase;
            r += f * (i % primeBase);
            i /= primeBase;
        }

        return r;
    }

    private static double BlendSample(double quasi, double jitter, double jitterWeight) =>
        Math.Clamp((quasi * (1.0 - jitterWeight)) + (jitter * jitterWeight), 0.0, 1.0);

    private static double Lerp(double min, double max, double t) =>
        min + ((max - min) * Math.Clamp(t, 0.0, 1.0));

    private static double RoundTo(double value, int digits) =>
        Math.Round(value, digits, MidpointRounding.AwayFromZero);
}
