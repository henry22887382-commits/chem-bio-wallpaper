using System.Diagnostics;
using System.Text;
using System.Text.Json;
using ChemBio.Core.Contracts;

namespace ChemBio.Optimizer.Search;

public sealed record Stage15DSummary(
    string Name,
    int EvaluatedCandidates,
    int TicksPerEval,
    int SeedsPerEval,
    int ConservedCount,
    double BestScore,
    double BalanceScore,
    double SpecializationScore,
    double WasteMembraneScore,
    double DriftShockScore,
    double ElapsedSeconds);

public sealed record ValidationSeedReport(
    int TrajectorySeed,
    int Ticks,
    bool Conserved,
    long MaxConservedDiff,
    double FitnessScore,
    double BalanceScore,
    double SpecializationScore,
    double WasteMembraneScore,
    double DriftShockScore,
    int ActiveOrganisms,
    int DistinctSpecies,
    int PeakSpecies,
    int ObservedUniqueSpecies,
    int MaxGeneration,
    double MeanGeneration,
    double FinalAvgMacrosPerCell,
    double MeanMacrosPerCell,
    double FinalMultiMacroRatio,
    double MeanMultiMacroRatio,
    double RoleCrRatio,
    double RoleTcRatio,
    double RoleTmRatio,
    double RoleActiveTransportRatio,
    double FinalAvgMembraneAb,
    double FinalAvgIntegrity,
    long FinalIntraDm,
    long FinalEnvDm,
    long FinalIntraSec,
    long FinalEnvSec,
    long PeakIntraDm,
    long PeakEnvDm,
    long PeakIntraSec,
    long PeakEnvSec,
    double HeritableRatio = 0.0,
    double FinalHeritableRatio = 0.0,
    double PersistentSpeciesRatio = 0.0,
    double WasteShareMid = 0.0,
    double WasteShareEnd = 0.0,
    double DeltaWaste = 0.0,
    double MeanSpatialStructureScore = 0.0);

public sealed record Full15DOptimizationReport(
    SimulationParameters BestParameters,
    double BestSearchScore,
    double TotalElapsedSeconds,
    bool AllValidationConserved,
    long MaxValidationDiff,
    IReadOnlyList<Stage15DSummary> Stages,
    IReadOnlyList<ValidationSeedReport> ValidationReports,
    double MeanValidationFitness,
    double MeanValidationBalance,
    double MeanValidationSpecialization,
    double MeanValidationWasteMembrane,
    double MeanValidationDriftShock,
    double MeanValidationMultiMacroRatio,
    string FormattedReport);

public static class Full15DOptimizer
{
    private static readonly double[] Stage3StepSchedule = [0.20, 0.08, 0.03, 0.01];
    private static readonly double[] Stage2Alphas = [0.25, 0.50, 0.75];

    public static Full15DOptimizationReport Run(
        SimulationParameters seedParameters,
        IChemistryRules chemistry,
        double maxMinutes = 24.0,
        int stage1Candidates = 384,
        int stage1Ticks = 280,
        int stage2Ticks = 420,
        int stage2SeedCount = 3,
        int stage3Ticks = 420,
        int stage3SeedCount = 4,
        int validationTicks = 600,
        int validationSeedCount = 6,
        Action<string>? log = null)
    {
        ArgumentNullException.ThrowIfNull(seedParameters);
        ArgumentNullException.ThrowIfNull(chemistry);

        var sw = Stopwatch.StartNew();
        TimeSpan totalBudget = TimeSpan.FromMinutes(Math.Clamp(maxMinutes, 1.0, 27.5));
        TimeSpan validationReserve = TimeSpan.FromMinutes(Math.Min(3.0, maxMinutes * 0.15));
        TimeSpan searchDeadline = totalBudget - validationReserve;
        if (searchDeadline < TimeSpan.FromSeconds(30))
        {
            searchDeadline = totalBudget;
        }

        var stages = new List<Stage15DSummary>();
        int baseSeed = seedParameters.RandomSeed;

        void Log(string msg) => log?.Invoke($"[{sw.Elapsed:mm\\:ss}] {msg}");

        // ============================================================
        // STAGE 1: Broad 15D Quasi-Random (Halton + Jitter) Exploration
        // ============================================================
        var s1Watch = Stopwatch.StartNew();
        int s1Seed = baseSeed;
        var s1Traj = WorkloadTrajectoryGenerator.GenerateTrajectory(stage1Ticks, s1Seed);
        var s1Candidates = BuildStage1Candidates(seedParameters, Math.Max(16, stage1Candidates));
        Log($"Stage 1 start: {s1Candidates.Length} candidates x {stage1Ticks} ticks (15D Halton + jitter)");

        var s1Evals = EvaluateSingleTrajectory(s1Candidates, chemistry, s1Traj);
        var s1Sorted = s1Evals
            .OrderByDescending(e => e.Conserved)
            .ThenByDescending(e => e.FitnessScore)
            .ThenBy(e => e.TrialIndex)
            .ToArray();

        int s1Conserved = s1Evals.Count(e => e.Conserved);
        var s1Best = s1Sorted[0];
        s1Watch.Stop();
        stages.Add(new Stage15DSummary(
            "Stage1-Broad15D",
            s1Candidates.Length,
            stage1Ticks,
            1,
            s1Conserved,
            s1Best.FitnessScore,
            s1Best.BalanceScore,
            s1Best.SpecializationScore,
            s1Best.WasteMembraneScore,
            s1Best.DriftShockScore,
            s1Watch.Elapsed.TotalSeconds));

        Log($"Stage 1 done: conserved={s1Conserved}/{s1Candidates.Length}, best={s1Best.FitnessScore:F2} [Bal={s1Best.BalanceScore:F1} Spec={s1Best.SpecializationScore:F1} WM={s1Best.WasteMembraneScore:F1} DS={s1Best.DriftShockScore:F1}]");

        var top16 = s1Sorted
            .Take(Math.Min(24, s1Sorted.Length))
            .Select(e => ParameterSpace15D.SnapAllToGrid01(e.Parameters))
            .ToArray();

        // ============================================================
        // STAGE 2: Long-Horizon Re-eval + Pairwise Linear Interpolation
        // ============================================================
        var s2Watch = Stopwatch.StartNew();
        int s2SeedN = Math.Max(2, stage2SeedCount);
        int[] s2Seeds = Enumerable.Range(0, s2SeedN)
            .Select(i => DeriveSeed(unchecked(baseSeed ^ 0x2F6E2B1), i + 101))
            .ToArray();
        var s2Trajs = s2Seeds.Select(s => WorkloadTrajectoryGenerator.GenerateTrajectory(stage2Ticks, s)).ToArray();

        // 2a: Re-evaluate Top 16 on 2 long-horizon seeds
        Log($"Stage 2a start: re-evaluating Top {top16.Length} on {stage2Ticks} ticks x {s2Trajs.Length} seeds");
        var top16Multi = EvaluateMultiTrajectory(top16, chemistry, s2Trajs);
        var top16Ranked = top16Multi
            .OrderByDescending(e => e.AllConserved)
            .ThenByDescending(e => e.MeanFitness)
            .ToArray();

        var s2Elites = top16Ranked.Take(Math.Min(8, top16Ranked.Length)).Select(e => e.Parameters).ToArray();
        var s2Best = top16Ranked[0];

        int s2TotalEvaluated = top16.Length;
        int s2ConservedCount = top16Multi.Count(e => e.AllConserved);

        // 2b: Pairwise linear interpolation (alpha = 0.25, 0.50, 0.75) + local perturbations + grid tweaks
        if (sw.Elapsed < searchDeadline)
        {
            var s2Candidates = BuildStage2InterpolationCandidates(s2Elites, baseSeed);
            Log($"Stage 2b start: {s2Candidates.Length} interp/perturb candidates x {stage2Ticks} ticks x {s2Trajs.Length} seeds");
            var s2bMulti = EvaluateMultiTrajectory(s2Candidates, chemistry, s2Trajs);
            s2TotalEvaluated += s2Candidates.Length;
            s2ConservedCount += s2bMulti.Count(e => e.AllConserved);

            var s2bBest = s2bMulti
                .OrderByDescending(e => e.AllConserved)
                .ThenByDescending(e => e.MeanFitness)
                .First();

            if (IsBetterMulti(s2bBest, s2Best))
            {
                s2Best = s2bBest;
            }
        }

        s2Watch.Stop();
        stages.Add(new Stage15DSummary(
            "Stage2-Interp",
            s2TotalEvaluated,
            stage2Ticks,
            s2Trajs.Length,
            s2ConservedCount,
            s2Best.MeanFitness,
            s2Best.MeanBalance,
            s2Best.MeanSpecialization,
            s2Best.MeanWasteMembrane,
            s2Best.MeanDriftShock,
            s2Watch.Elapsed.TotalSeconds));

        Log($"Stage 2 done: evaluated={s2TotalEvaluated}, conserved={s2ConservedCount}/{s2TotalEvaluated}, best={s2Best.MeanFitness:F2} [Bal={s2Best.MeanBalance:F1} Spec={s2Best.MeanSpecialization:F1} WM={s2Best.MeanWasteMembrane:F1} DS={s2Best.MeanDriftShock:F1}] Grid={s2Best.Parameters.GridWidth}x{s2Best.Parameters.GridHeight}");

        // ============================================================
        // STAGE 3: 0.01-Grid Coordinate Refinement + 3-Point Parabolic Interp
        // ============================================================
        var s3Watch = Stopwatch.StartNew();
        int s3SeedN = Math.Max(2, stage3SeedCount);
        int[] s3Seeds = Enumerable.Range(0, s3SeedN)
            .Select(i => DeriveSeed(unchecked(baseSeed ^ 0x2F6E2B1), i + 101))
            .ToArray();
        var s3Trajs = (stage3Ticks == stage2Ticks && s3SeedN == s2SeedN)
            ? s2Trajs
            : s3Seeds.Select(s => WorkloadTrajectoryGenerator.GenerateTrajectory(stage3Ticks, s)).ToArray();

        var currentBest = s2Best.Parameters;
        var currentEval = EvaluateMultiTrajectory([currentBest], chemistry, s3Trajs)[0];
        int s3Evaluated = 1;
        int s3Conserved = currentEval.AllConserved ? 1 : 0;

        // Track already-evaluated points so we never waste time re-evaluating identical snapped 0.01 configs
        var evalCache = new Dictionary<string, MultiEval>(StringComparer.Ordinal)
        {
            [BuildParamKey(currentBest)] = currentEval
        };

        MultiEval EvalCached(SimulationParameters p)
        {
            var snapped = ParameterSpace15D.SnapAllToGrid01(p);
            string key = BuildParamKey(snapped);
            if (evalCache.TryGetValue(key, out var cached))
            {
                return cached;
            }

            var res = EvaluateMultiTrajectory([snapped], chemistry, s3Trajs)[0];
            evalCache[key] = res;
            s3Evaluated++;
            if (res.AllConserved) s3Conserved++;
            return res;
        }

        List<MultiEval> EvalBatchCached(IEnumerable<SimulationParameters> items)
        {
            var uniqueNew = new List<SimulationParameters>();
            var uniqueKeys = new HashSet<string>(StringComparer.Ordinal);
            var results = new List<MultiEval>();

            foreach (var raw in items)
            {
                var snapped = ParameterSpace15D.SnapAllToGrid01(raw);
                string key = BuildParamKey(snapped);
                if (evalCache.TryGetValue(key, out var cached))
                {
                    results.Add(cached);
                }
                else if (uniqueKeys.Add(key))
                {
                    uniqueNew.Add(snapped);
                }
            }

            if (uniqueNew.Count > 0)
            {
                var batchRes = EvaluateMultiTrajectory(uniqueNew.ToArray(), chemistry, s3Trajs);
                for (int i = 0; i < uniqueNew.Count; i++)
                {
                    string key = BuildParamKey(uniqueNew[i]);
                    evalCache[key] = batchRes[i];
                    s3Evaluated++;
                    if (batchRes[i].AllConserved) s3Conserved++;
                    results.Add(batchRes[i]);
                }
            }

            return results;
        }

        bool budgetHit = false;
        foreach (double step in Stage3StepSchedule)
        {
            if (sw.Elapsed >= searchDeadline)
            {
                budgetHit = true;
                Log($"Stage 3 stopping before step={step:F2} due to time budget.");
                break;
            }

            int improvementsInPass = 0;
            Log($"Stage 3 pass step={step:F2} (current={currentEval.MeanFitness:F2})");

            foreach (var dim in ParameterSpace15D.ContinuousDimensions)
            {
                if (sw.Elapsed >= searchDeadline)
                {
                    budgetHit = true;
                    break;
                }

                double xC = dim.Getter(currentBest);
                double xL = ParameterSpace15D.SnapToGrid01(xC - step, dim.Min, dim.Max);
                double xR = ParameterSpace15D.SnapToGrid01(xC + step, dim.Min, dim.Max);

                var probeList = new List<SimulationParameters>(4);
                bool hasL = Math.Abs(xL - xC) >= 0.005;
                bool hasR = Math.Abs(xR - xC) >= 0.005;
                if (hasL) probeList.Add(dim.Setter(currentBest, xL));
                if (hasR) probeList.Add(dim.Setter(currentBest, xR));

                // On wider steps, also sample ±step/2 in the same parallel batch to saturate all CPU cores
                if (step >= 0.04)
                {
                    double xLm = ParameterSpace15D.SnapToGrid01(xC - (step * 0.5), dim.Min, dim.Max);
                    double xRm = ParameterSpace15D.SnapToGrid01(xC + (step * 0.5), dim.Min, dim.Max);
                    if (Math.Abs(xLm - xC) >= 0.005 && Math.Abs(xLm - xL) >= 0.005) probeList.Add(dim.Setter(currentBest, xLm));
                    if (Math.Abs(xRm - xC) >= 0.005 && Math.Abs(xRm - xR) >= 0.005) probeList.Add(dim.Setter(currentBest, xRm));
                }

                if (probeList.Count == 0) continue;

                var batchResults = EvalBatchCached(probeList);
                MultiEval? evalL = hasL ? evalCache[BuildParamKey(ParameterSpace15D.SnapAllToGrid01(dim.Setter(currentBest, xL)))] : null;
                MultiEval? evalR = hasR ? evalCache[BuildParamKey(ParameterSpace15D.SnapAllToGrid01(dim.Setter(currentBest, xR)))] : null;

                var bestLocal = currentEval;
                foreach (var br in batchResults)
                {
                    if (IsBetterMulti(br, bestLocal)) bestLocal = br;
                }

                // 3-point parabolic interpolation snapped to 0.01 grid
                if (evalL is { AllConserved: true } && evalR is { AllConserved: true } && currentEval.AllConserved)
                {
                    double fL = evalL.MeanFitness;
                    double fC = currentEval.MeanFitness;
                    double fR = evalR.MeanFitness;
                    double denom = fL - (2.0 * fC) + fR;
                    if (denom < -1e-5)
                    {
                        double hLeft = xC - xL;
                        double hRight = xR - xC;
                        double hAvg = 0.5 * (hLeft + hRight);
                        double delta = 0.5 * hAvg * (fL - fR) / (-denom);
                        double xStar = ParameterSpace15D.SnapToGrid01(xC + Math.Clamp(delta, -hLeft, hRight), dim.Min, dim.Max);
                        if (Math.Abs(xStar - xC) >= 0.005 &&
                            Math.Abs(xStar - xL) >= 0.005 &&
                            Math.Abs(xStar - xR) >= 0.005 &&
                            sw.Elapsed < searchDeadline)
                        {
                            var evalStar = EvalCached(dim.Setter(currentBest, xStar));
                            if (IsBetterMulti(evalStar, bestLocal))
                            {
                                bestLocal = evalStar;
                            }
                        }
                    }
                    else if (Math.Abs(step - 0.01) > 1e-4 && (evalL.MeanFitness > fC || evalR.MeanFitness > fC))
                    {
                        // Linear midpoint interpolation toward the better side snapped to 0.01
                        double target = evalR.MeanFitness >= evalL.MeanFitness ? xR : xL;
                        double xMid = ParameterSpace15D.SnapToGrid01(0.5 * (xC + target), dim.Min, dim.Max);
                        if (Math.Abs(xMid - xC) >= 0.005 &&
                            Math.Abs(xMid - target) >= 0.005 &&
                            sw.Elapsed < searchDeadline)
                        {
                            var evalMid = EvalCached(dim.Setter(currentBest, xMid));
                            if (IsBetterMulti(evalMid, bestLocal))
                            {
                                bestLocal = evalMid;
                            }
                        }
                    }
                }

                if (bestLocal.AllConserved && bestLocal.MeanFitness > currentEval.MeanFitness + 1e-4)
                {
                    double oldVal = dim.Getter(currentBest);
                    double newVal = dim.Getter(bestLocal.Parameters);
                    double gain = bestLocal.MeanFitness - currentEval.MeanFitness;
                    currentBest = bestLocal.Parameters;
                    currentEval = bestLocal;
                    improvementsInPass++;
                    Log($"  [step={step:F2}] {dim.Name}: {oldVal:F2} -> {newVal:F2} (+{gain:F2}, score={currentEval.MeanFitness:F2})");
                }
            }

            if (budgetHit) break;

            // Optional discrete grid check after coarse/fine passes
            if (step is 0.08 or 0.01 && sw.Elapsed < searchDeadline)
            {
                var gridCandidates = BuildGridNeighbors(currentBest, step == 0.08 ? 2 : 1);
                var gridResults = EvalBatchCached(gridCandidates);
                var bestGrid = gridResults
                    .OrderByDescending(e => e.AllConserved)
                    .ThenByDescending(e => e.MeanFitness)
                    .FirstOrDefault();
                if (bestGrid is not null && bestGrid.AllConserved && bestGrid.MeanFitness > currentEval.MeanFitness + 1e-4)
                {
                    double gain = bestGrid.MeanFitness - currentEval.MeanFitness;
                    Log($"  [grid] {currentBest.GridWidth}x{currentBest.GridHeight} -> {bestGrid.Parameters.GridWidth}x{bestGrid.Parameters.GridHeight} (+{gain:F2}, score={bestGrid.MeanFitness:F2})");
                    currentBest = bestGrid.Parameters;
                    currentEval = bestGrid;
                    improvementsInPass++;
                }
            }

            Log($"Stage 3 pass step={step:F2} finished: improvements={improvementsInPass}, best={currentEval.MeanFitness:F2}");
        }

        s3Watch.Stop();
        stages.Add(new Stage15DSummary(
            "Stage3-Grid01Refine",
            s3Evaluated,
            stage3Ticks,
            s3Trajs.Length,
            s3Conserved,
            currentEval.MeanFitness,
            currentEval.MeanBalance,
            currentEval.MeanSpecialization,
            currentEval.MeanWasteMembrane,
            currentEval.MeanDriftShock,
            s3Watch.Elapsed.TotalSeconds));

        // Ensure final parameters are strictly snapped to 0.01 grid
        var finalParams = ParameterSpace15D.SnapAllToGrid01(currentBest);

        // ============================================================
        // FINAL VALIDATION: Multi-Seed Long-Horizon Verification
        // ============================================================
        int vCount = Math.Max(1, validationSeedCount);
        int[] valSeeds = Enumerable.Range(0, vCount)
            .Select(i => DeriveSeed(unchecked(baseSeed ^ 0x517CC1B7), i + 777))
            .ToArray();

        Log($"Final validation start: {valSeeds.Length} seeds x {validationTicks} ticks (0.01-rounded params)");
        var valReports = new ValidationSeedReport[valSeeds.Length];
        Parallel.For(0, valSeeds.Length, i =>
        {
            var traj = WorkloadTrajectoryGenerator.GenerateTrajectory(validationTicks, valSeeds[i]);
            var eval = TrialEvaluator.Evaluate(i, finalParams, chemistry, traj);
            var s = eval.FinalStats;
            valReports[i] = new ValidationSeedReport(
                TrajectorySeed: valSeeds[i],
                Ticks: validationTicks,
                Conserved: eval.Conserved,
                MaxConservedDiff: eval.MaxConservedDiff,
                FitnessScore: eval.FitnessScore,
                BalanceScore: eval.BalanceScore,
                SpecializationScore: eval.SpecializationScore,
                WasteMembraneScore: eval.WasteMembraneScore,
                DriftShockScore: eval.DriftShockScore,
                ActiveOrganisms: s.ActiveOrganismCount,
                DistinctSpecies: s.DistinctSpeciesCount,
                PeakSpecies: eval.PeakSpeciesCount,
                ObservedUniqueSpecies: eval.ObservedUniqueSpeciesCount,
                MaxGeneration: eval.MaxGeneration,
                MeanGeneration: eval.MeanGeneration,
                FinalAvgMacrosPerCell: eval.FinalAvgMacromoleculesPerCell,
                MeanMacrosPerCell: eval.MeanMacromoleculesPerCell,
                FinalMultiMacroRatio: eval.FinalMultiMacroRatio,
                MeanMultiMacroRatio: eval.MeanMultiMacroRatio,
                RoleCrRatio: eval.RoleCrRatio,
                RoleTcRatio: eval.RoleTcRatio,
                RoleTmRatio: eval.RoleTmRatio,
                RoleActiveTransportRatio: eval.RoleActiveTransportRatio,
                FinalAvgMembraneAb: eval.FinalAvgMembraneAb,
                FinalAvgIntegrity: eval.FinalAvgBoundaryIntegrity,
                FinalIntraDm: eval.FinalIntracellularDm,
                FinalEnvDm: eval.FinalEnvironmentDm,
                FinalIntraSec: eval.FinalIntracellularSec,
                FinalEnvSec: eval.FinalEnvironmentSec,
                PeakIntraDm: eval.PeakIntracellularDm,
                PeakEnvDm: eval.PeakEnvironmentDm,
                PeakIntraSec: eval.PeakIntracellularSec,
                PeakEnvSec: eval.PeakEnvironmentSec,
                HeritableRatio: eval.HeritableRatio,
                FinalHeritableRatio: eval.FinalHeritableRatio,
                PersistentSpeciesRatio: eval.PersistentSpeciesRatio,
                WasteShareMid: eval.WasteShareMid,
                WasteShareEnd: eval.WasteShareEnd,
                DeltaWaste: eval.DeltaWaste,
                MeanSpatialStructureScore: eval.MeanSpatialStructureScore);
        });

        sw.Stop();
        bool allConserved = valReports.All(r => r.Conserved && r.MaxConservedDiff == 0);
        long maxDiff = valReports.Max(r => r.MaxConservedDiff);

        double meanFit = valReports.Average(r => r.FitnessScore);
        double meanBal = valReports.Average(r => r.BalanceScore);
        double meanSpec = valReports.Average(r => r.SpecializationScore);
        double meanWm = valReports.Average(r => r.WasteMembraneScore);
        double meanDs = valReports.Average(r => r.DriftShockScore);
        double meanMultiMacro = valReports.Average(r => r.MeanMultiMacroRatio);

        string formatted = BuildFormattedReport(
            finalParams, currentEval.MeanFitness, sw.Elapsed.TotalSeconds,
            allConserved, maxDiff, stages, valReports,
            meanFit, meanBal, meanSpec, meanWm, meanDs, meanMultiMacro);

        Log($"Done in {sw.Elapsed.TotalSeconds:F1}s | AllConserved={allConserved} MaxDiff={maxDiff} | MeanValFitness={meanFit:F2}/400");

        return new Full15DOptimizationReport(
            BestParameters: finalParams,
            BestSearchScore: currentEval.MeanFitness,
            TotalElapsedSeconds: sw.Elapsed.TotalSeconds,
            AllValidationConserved: allConserved,
            MaxValidationDiff: maxDiff,
            Stages: stages,
            ValidationReports: valReports,
            MeanValidationFitness: meanFit,
            MeanValidationBalance: meanBal,
            MeanValidationSpecialization: meanSpec,
            MeanValidationWasteMembrane: meanWm,
            MeanValidationDriftShock: meanDs,
            MeanValidationMultiMacroRatio: meanMultiMacro,
            FormattedReport: formatted);
    }

    public static void WriteBestParamsJson(string path, SimulationParameters parameters)
    {
        var snapped = ParameterSpace15D.SnapAllToGrid01(parameters);
        var payload = new Dictionary<string, object>
        {
            ["GridWidth"] = snapped.GridWidth,
            ["GridHeight"] = snapped.GridHeight,
            ["BaseReactionRate"] = snapped.BaseReactionRate,
            ["BaseDiffusionRate"] = snapped.BaseDiffusionRate,
            ["MutationRate"] = snapped.MutationRate,
            ["InflowMultiplier"] = snapped.InflowMultiplier,
            ["DisturbanceSensitivity"] = snapped.DisturbanceSensitivity,
            ["CarryingCapacity"] = snapped.CarryingCapacity,
            ["RandomSeed"] = snapped.RandomSeed,
            ["BaselineFreeScale"] = snapped.BaselineFreeScale,
            ["SporeGerminationScale"] = snapped.SporeGerminationScale,
            ["MembraneWearScale"] = snapped.MembraneWearScale,
            ["OsmoticPressureScale"] = snapped.OsmoticPressureScale,
            ["ActiveTransportCostScale"] = snapped.ActiveTransportCostScale,
            ["UpkeepScale"] = snapped.UpkeepScale,
            ["SpatialGradientStrength"] = snapped.SpatialGradientStrength,
            ["EcRiskRewardScale"] = snapped.EcRiskRewardScale
        };

        var options = new JsonSerializerOptions { WriteIndented = true };
        string json = JsonSerializer.Serialize(payload, options) + Environment.NewLine;
        File.WriteAllText(path, json, new UTF8Encoding(false));
    }

    private sealed record MultiEval(
        SimulationParameters Parameters,
        bool AllConserved,
        long MaxConservedDiff,
        double MeanFitness,
        double MeanBalance,
        double MeanSpecialization,
        double MeanWasteMembrane,
        double MeanDriftShock);

    private static bool IsBetterMulti(MultiEval candidate, MultiEval currentBest)
    {
        if (candidate.AllConserved != currentBest.AllConserved) return candidate.AllConserved;
        return candidate.MeanFitness > currentBest.MeanFitness + 1e-6;
    }

    private static TrialEvaluation[] EvaluateSingleTrajectory(
        SimulationParameters[] candidates,
        IChemistryRules chemistry,
        IReadOnlyList<WorkloadStep> trajectory)
    {
        var results = new TrialEvaluation[candidates.Length];
        Parallel.For(0, candidates.Length, i =>
        {
            results[i] = TrialEvaluator.Evaluate(i, candidates[i], chemistry, trajectory);
        });
        return results;
    }

    private static MultiEval[] EvaluateMultiTrajectory(
        SimulationParameters[] candidates,
        IChemistryRules chemistry,
        IReadOnlyList<WorkloadStep>[] trajectories)
    {
        int n = candidates.Length;
        int m = trajectories.Length;
        var flatResults = new TrialEvaluation[n * m];

        Parallel.For(0, n * m, idx =>
        {
            int cIdx = idx / m;
            int tIdx = idx % m;
            flatResults[idx] = TrialEvaluator.Evaluate(cIdx, candidates[cIdx], chemistry, trajectories[tIdx]);
        });

        var aggregated = new MultiEval[n];
        for (int c = 0; c < n; c++)
        {
            bool allConserved = true;
            long maxDiff = 0;
            double fitSum = 0, balSum = 0, specSum = 0, wmSum = 0, dsSum = 0;
            for (int t = 0; t < m; t++)
            {
                var r = flatResults[(c * m) + t];
                if (!r.Conserved) allConserved = false;
                if (r.MaxConservedDiff > maxDiff) maxDiff = r.MaxConservedDiff;
                fitSum += r.FitnessScore;
                balSum += r.BalanceScore;
                specSum += r.SpecializationScore;
                wmSum += r.WasteMembraneScore;
                dsSum += r.DriftShockScore;
            }

            aggregated[c] = new MultiEval(
                candidates[c],
                allConserved,
                maxDiff,
                fitSum / m,
                balSum / m,
                specSum / m,
                wmSum / m,
                dsSum / m);
        }

        return aggregated;
    }

    private static SimulationParameters[] BuildStage1Candidates(SimulationParameters seedParameters, int total)
    {
        var list = new SimulationParameters[total];
        list[0] = ParameterSpace15D.SnapAllToGrid01(seedParameters);

        var gridCands = ParameterSpace15D.Stage1GridCandidates;
        for (int t = 1; t < total; t++)
        {
            int trialSeed = DeriveSeed(seedParameters.RandomSeed, t);
            var rng = new Random(trialSeed);

            int gridIdx = (t <= gridCands.Length)
                ? (t - 1)
                : Math.Clamp((int)Math.Floor(Blend(Halton(t, 2), rng.NextDouble(), 0.25) * gridCands.Length), 0, gridCands.Length - 1);
            var (w, h) = gridCands[gridIdx];

            // Slight independent width/height exploration after the first sweep
            if (t > gridCands.Length && rng.NextDouble() < 0.35)
            {
                w = Math.Clamp(w + rng.Next(-2, 3), ParameterSpace15D.MinGridWidth, ParameterSpace15D.MaxGridWidth);
                h = Math.Clamp(h + rng.Next(-1, 2), ParameterSpace15D.MinGridHeight, ParameterSpace15D.MaxGridHeight);
            }

            var p = new SimulationParameters
            {
                GridWidth = w,
                GridHeight = h,
                CarryingCapacity = ParameterSpace15D.CarryingCapacityFuse,
                RandomSeed = trialSeed
            };

            foreach (var dim in ParameterSpace15D.ContinuousDimensions)
            {
                double u = Blend(Halton(t, dim.HaltonPrime), rng.NextDouble(), 0.20);
                double val = dim.Min + ((dim.Max - dim.Min) * u);
                p = dim.Setter(p, ParameterSpace15D.SnapToGrid01(val, dim.Min, dim.Max));
            }

            list[t] = p;
        }

        return list;
    }

    private static SimulationParameters[] BuildStage2InterpolationCandidates(SimulationParameters[] elites, int baseSeed)
    {
        var list = new List<SimulationParameters>(96);
        int seq = 0;

        // Systematic pairwise linear interpolation among top 5 elites at alpha = 0.25, 0.50, 0.75
        int topN = Math.Min(5, elites.Length);
        for (int i = 0; i < topN; i++)
        {
            for (int j = i + 1; j < topN; j++)
            {
                foreach (double alpha in Stage2Alphas)
                {
                    int seed = DeriveSeed(unchecked(baseSeed ^ 0x4B1D5E37), ++seq);
                    list.Add(ParameterSpace15D.Interpolate(elites[i], elites[j], alpha, seed, chooseGridFromA: alpha < 0.5));
                }
            }
        }

        // Local perturbations around top 3 elites
        for (int i = 0; i < Math.Min(3, elites.Length); i++)
        {
            for (int k = 0; k < 8; k++)
            {
                int seed = DeriveSeed(unchecked(baseSeed ^ 0x7F4A7C15), ++seq);
                var rng = new Random(seed);
                double frac = k < 4 ? 0.08 : 0.04;
                list.Add(ParameterSpace15D.PerturbLocal(elites[i], frac, rng, seed, allowGridJitter: k % 2 == 0));
            }
        }

        // Discrete grid neighbors around top 1 elite
        list.AddRange(BuildGridNeighbors(elites[0], radius: 2));

        // Deduplicate
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var unique = new List<SimulationParameters>(list.Count);
        foreach (var p in list)
        {
            var snapped = ParameterSpace15D.SnapAllToGrid01(p);
            if (seen.Add(BuildParamKey(snapped)))
            {
                unique.Add(snapped);
            }
        }

        return unique.ToArray();
    }

    private static List<SimulationParameters> BuildGridNeighbors(SimulationParameters center, int radius)
    {
        var list = new List<SimulationParameters>();
        int[] dws = radius >= 2 ? [-2, -1, 0, 1, 2] : [-1, 0, 1];
        int[] dhs = [-1, 0, 1];
        foreach (int dw in dws)
        {
            foreach (int dh in dhs)
            {
                if (dw == 0 && dh == 0) continue;
                int w = Math.Clamp(center.GridWidth + dw, ParameterSpace15D.MinGridWidth, ParameterSpace15D.MaxGridWidth);
                int h = Math.Clamp(center.GridHeight + dh, ParameterSpace15D.MinGridHeight, ParameterSpace15D.MaxGridHeight);
                if (w != center.GridWidth || h != center.GridHeight)
                {
                    list.Add(center with { GridWidth = w, GridHeight = h });
                }
            }
        }

        return list;
    }

    private static string BuildParamKey(SimulationParameters p)
    {
        var sb = new StringBuilder(128);
        sb.Append(p.GridWidth).Append('x').Append(p.GridHeight);
        foreach (var dim in ParameterSpace15D.ContinuousDimensions)
        {
            sb.Append('|').Append(dim.Getter(p).ToString("F2"));
        }
        return sb.ToString();
    }

    private static string BuildFormattedReport(
        SimulationParameters p,
        double searchBestScore,
        double elapsedSec,
        bool allConserved,
        long maxDiff,
        List<Stage15DSummary> stages,
        ValidationSeedReport[] vals,
        double meanFit,
        double meanBal,
        double meanSpec,
        double meanWm,
        double meanDs,
        double meanMultiMacro)
    {
        var sb = new StringBuilder();
        sb.AppendLine($"=== 15D Full Optimization Report (Elapsed={elapsedSec:F1}s, AllConserved={allConserved}, MaxDiff={maxDiff}) ===");
        foreach (var st in stages)
        {
            sb.AppendLine(
                $"  [{st.Name}] Eval={st.EvaluatedCandidates} ({st.TicksPerEval}t x {st.SeedsPerEval}s) Conserved={st.ConservedCount}/{st.EvaluatedCandidates} " +
                $"Best={st.BestScore:F2}/400 [Bal={st.BalanceScore:F1} Spec={st.SpecializationScore:F1} WM={st.WasteMembraneScore:F1} DS={st.DriftShockScore:F1}] ({st.ElapsedSeconds:F1}s)");
        }

        sb.AppendLine($"  SearchBest={searchBestScore:F2}/400 | ValidationMean({vals.Length} seeds x {vals[0].Ticks}t)={meanFit:F2}/400 [Bal={meanBal:F1} Spec={meanSpec:F1} WM={meanWm:F1} DS={meanDs:F1}] ObsMultiMacro={meanMultiMacro:P1}");
        sb.AppendLine(
            $"  ValidationOpenEndedMeans: Hered={vals.Average(v => v.HeritableRatio):P1}(End={vals.Average(v => v.FinalHeritableRatio):P1}) " +
            $"MeanGen={vals.Average(v => v.MeanGeneration):F2} Persist={vals.Average(v => v.PersistentSpeciesRatio):P1} " +
            $"dWaste={vals.Average(v => v.DeltaWaste):P2} Struct={vals.Average(v => v.MeanSpatialStructureScore):F3}");
        foreach (var v in vals)
        {
            sb.AppendLine(
                $"  ValSeed={v.TrajectorySeed} Conserved={v.Conserved} MaxDiff={v.MaxConservedDiff} Score={v.FitnessScore:F2} [Bal={v.BalanceScore:F1} Spec={v.SpecializationScore:F1} WM={v.WasteMembraneScore:F1} DS={v.DriftShockScore:F1}] " +
                $"Org={v.ActiveOrganisms} Sp={v.DistinctSpecies}(Uniq={v.ObservedUniqueSpecies}/Pk={v.PeakSpecies}) " +
                $"Hered={v.HeritableRatio:P1}(End={v.FinalHeritableRatio:P1}) Gen={v.MaxGeneration}(Avg={v.MeanGeneration:F2}) Persist={v.PersistentSpeciesRatio:P1} " +
                $"dWaste={v.DeltaWaste:P2}(mid={v.WasteShareMid:P2}->end={v.WasteShareEnd:P2}) Struct={v.MeanSpatialStructureScore:F3} | " +
                $"Obs[Mac/Cell={v.FinalAvgMacrosPerCell:F2}(Avg={v.MeanMacrosPerCell:F2}) MultiMac={v.FinalMultiMacroRatio:P1}(Avg={v.MeanMultiMacroRatio:P1}) " +
                $"CR={v.RoleCrRatio:P1} TC={v.RoleTcRatio:P1} TM={v.RoleTmRatio:P1} AT={v.RoleActiveTransportRatio:P1} " +
                $"MemAB={v.FinalAvgMembraneAb:F2} Int={v.FinalAvgIntegrity:F3} " +
                $"DM(in/env)={v.FinalIntraDm}/{v.FinalEnvDm}(pk {v.PeakIntraDm}/{v.PeakEnvDm}) SEC(in/env)={v.FinalIntraSec}/{v.FinalEnvSec}(pk {v.PeakIntraSec}/{v.PeakEnvSec})]");
        }

        sb.AppendLine($"  FinalParams(0.01): Grid={p.GridWidth}x{p.GridHeight} Cap={p.CarryingCapacity} Seed={p.RandomSeed}");
        foreach (var dim in ParameterSpace15D.ContinuousDimensions)
        {
            sb.AppendLine($"    {dim.Name} = {dim.Getter(p):F2}");
        }

        return sb.ToString();
    }

    private static int DeriveSeed(int baseSeed, int index)
    {
        unchecked
        {
            uint x = (uint)baseSeed ^ ((uint)index * 0x9E3779B9u);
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

    private static double Blend(double quasi, double jitter, double jitterWeight) =>
        Math.Clamp((quasi * (1.0 - jitterWeight)) + (jitter * jitterWeight), 0.0, 1.0);
}
