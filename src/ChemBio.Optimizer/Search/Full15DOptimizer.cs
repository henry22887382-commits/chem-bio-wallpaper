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
    bool Calm = false,
    double HeritableRatio = 0.0,
    double FinalHeritableRatio = 0.0,
    double PersistentSpeciesRatio = 0.0,
    double WasteShareMid = 0.0,
    double WasteShareEnd = 0.0,
    double DeltaWaste = 0.0,
    double MeanSpatialStructureScore = 0.0,
    int CapHitTick = 0);

// BestParameters is null when every parameter set was eliminated by the population cap.
public sealed record Full15DOptimizationReport(
    SimulationParameters? BestParameters,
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
    string FormattedReport,
    IReadOnlyList<ValidationSeedReport> BaselineValidationReports,
    double BaselineMeanValidationFitness,
    bool KeptBaseline,
    int EliminatedSets,
    int TotalSets,
    int LongestCapHitTick);

public static class Full15DOptimizer
{
    private static readonly int[] Stage3StepSchedule = [20, 8, 3, 1]; // multiples of each dimension's Step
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
        Action<string>? log = null,
        IReadOnlyList<SimulationParameters>? extraStarts = null)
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
        var ledger = new CapLedger();
        int baseSeed = seedParameters.RandomSeed;

        void Log(string msg) => log?.Invoke($"[{sw.Elapsed:mm\\:ss}] {msg}");

        // ============================================================
        // STAGE 1: Broad Quasi-Random (Halton + Jitter) Exploration
        // ============================================================
        var s1Watch = Stopwatch.StartNew();
        int s1Seed = baseSeed;
        var s1Traj = WorkloadTrajectoryGenerator.GenerateTrajectory(stage1Ticks, s1Seed);
        var starts = (extraStarts ?? []).Select(ParameterSpace15D.SnapAll).ToArray();
        SimulationParameters[] s1Candidates = [.. BuildStage1Candidates(seedParameters, Math.Max(16, stage1Candidates)), .. starts];
        Log($"Stage 1 start: {s1Candidates.Length} candidates x {stage1Ticks} ticks ({ParameterSpace15D.ContinuousDimensions.Length}D Halton + jitter)");

        var s1Evals = EvaluateSingleTrajectory(s1Candidates, chemistry, s1Traj, ledger);
        var s1Sorted = s1Evals
            .OrderByDescending(e => !ledger.IsOut(e.Parameters))
            .ThenByDescending(e => e.Conserved)
            .ThenByDescending(e => e.FitnessScore)
            .ThenBy(e => e.TrialIndex)
            .ToArray();

        int s1Conserved = s1Evals.Count(e => e.Conserved);
        var s1Best = s1Sorted[0];
        s1Watch.Stop();
        stages.Add(new Stage15DSummary(
            "Stage1-Broad",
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
            .Where(e => !ledger.IsOut(e.Parameters))
            .Take(Math.Min(24, s1Sorted.Length))
            .Select(e => ParameterSpace15D.SnapAll(e.Parameters))
            .ToArray();

        // The incoming parameters stay a candidate even if Stage 1 ranked them low, unless they hit the cap.
        var baseline = ParameterSpace15D.SnapAll(seedParameters);
        if (!top16.Contains(baseline) && !ledger.IsOut(baseline))
        {
            top16 = [.. top16, baseline];
        }

        foreach (var start in starts)
        {
            if (!top16.Contains(start) && !ledger.IsOut(start)) top16 = [.. top16, start];
        }

        if (top16.Length == 0) return NoWinner(seedParameters, sw, stages, ledger, Log);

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
        var top16Multi = EvaluateMultiTrajectory(top16, chemistry, s2Trajs, ledger);
        var top16Ranked = top16Multi
            .Where(e => !e.Eliminated)
            .OrderByDescending(e => e.AllConserved)
            .ThenByDescending(e => e.MeanFitness)
            .ToArray();

        if (top16Ranked.Length == 0) return NoWinner(seedParameters, sw, stages, ledger, Log);

        var s2Elites = top16Ranked.Take(Math.Min(8, top16Ranked.Length)).Select(e => e.Parameters).ToArray();
        var s2Best = top16Ranked[0];
        var s2Pool = new List<MultiEval>(top16Ranked);

        int s2TotalEvaluated = top16.Length;
        int s2ConservedCount = top16Multi.Count(e => e.AllConserved);

        // 2b: Pairwise linear interpolation (alpha = 0.25, 0.50, 0.75) + local perturbations + grid tweaks
        if (sw.Elapsed < searchDeadline)
        {
            var s2Candidates = BuildStage2InterpolationCandidates(s2Elites, baseSeed);
            Log($"Stage 2b start: {s2Candidates.Length} interp/perturb candidates x {stage2Ticks} ticks x {s2Trajs.Length} seeds");
            var s2bMulti = EvaluateMultiTrajectory(s2Candidates, chemistry, s2Trajs, ledger);
            s2Pool.AddRange(s2bMulti);
            s2TotalEvaluated += s2Candidates.Length;
            s2ConservedCount += s2bMulti.Count(e => e.AllConserved);

            var s2bBest = s2bMulti
                .OrderByDescending(e => e.Eligible)
                .ThenByDescending(e => e.AllConserved)
                .ThenByDescending(e => e.MeanFitness)
                .First();

            if (IsBetterMulti(s2bBest, s2Best))
            {
                s2Best = s2bBest;
            }
        }

        var s2Ranked = s2Pool
            .Where(e => e.Eligible && !ledger.IsOut(e.Parameters))
            .OrderByDescending(e => e.MeanFitness)
            .ToArray();
        if (s2Ranked.Length > 0) s2Best = s2Ranked[0];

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
        // STAGE 3: Per-dimension step-grid Coordinate Refinement + 3-Point Parabolic Interp
        // ============================================================
        var s3Watch = Stopwatch.StartNew();
        int s3SeedN = Math.Max(2, stage3SeedCount);
        int[] s3Seeds = Enumerable.Range(0, s3SeedN)
            .Select(i => DeriveSeed(unchecked(baseSeed ^ 0x2F6E2B1), i + 101))
            .ToArray();
        var s3Trajs = (stage3Ticks == stage2Ticks && s3SeedN == s2SeedN)
            ? s2Trajs
            : s3Seeds.Select(s => WorkloadTrajectoryGenerator.GenerateTrajectory(stage3Ticks, s)).ToArray();

        // Start from the best Stage 2 survivor that also survives every Stage 3 seed.
        // Track already-evaluated points so we never waste time re-evaluating identical snapped configs
        var evalCache = new Dictionary<string, MultiEval>(StringComparer.Ordinal);
        MultiEval? startEval = null;
        int s3Evaluated = 0;
        int s3Conserved = 0;
        foreach (var batch in s2Ranked.Select(e => e.Parameters).Distinct().Chunk(8))
        {
            var res = EvaluateMultiTrajectory(batch, chemistry, s3Trajs, ledger);
            foreach (var r in res)
            {
                evalCache[BuildParamKey(r.Parameters)] = r;
                s3Evaluated++;
                if (r.AllConserved) s3Conserved++;
            }

            startEval = res.FirstOrDefault(r => r.Eligible);
            if (startEval is not null) break;
        }

        if (startEval is null) return NoWinner(seedParameters, sw, stages, ledger, Log);

        var currentBest = startEval.Parameters;
        var currentEval = startEval;

        MultiEval EvalCached(SimulationParameters p)
        {
            var snapped = ParameterSpace15D.SnapAll(p);
            string key = BuildParamKey(snapped);
            if (evalCache.TryGetValue(key, out var cached))
            {
                return cached;
            }

            var res = EvaluateMultiTrajectory([snapped], chemistry, s3Trajs, ledger)[0];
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
                var snapped = ParameterSpace15D.SnapAll(raw);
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
                var batchRes = EvaluateMultiTrajectory(uniqueNew.ToArray(), chemistry, s3Trajs, ledger);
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
        foreach (int step in Stage3StepSchedule)
        {
            if (sw.Elapsed >= searchDeadline)
            {
                budgetHit = true;
                Log($"Stage 3 stopping before step={step}x due to time budget.");
                break;
            }

            int improvementsInPass = 0;
            Log($"Stage 3 pass step={step}x (current={currentEval.MeanFitness:F2})");

            foreach (var dim in ParameterSpace15D.ContinuousDimensions)
            {
                if (sw.Elapsed >= searchDeadline)
                {
                    budgetHit = true;
                    break;
                }

                // All step arithmetic is done in search coordinates (ln for log dimensions).
                double xC = ParameterSpace15D.ToCoord(dim, dim.Getter(currentBest));
                double delta0 = step * dim.Step;
                double tol = 0.5 * dim.Step;
                double vL = ParameterSpace15D.FromCoord(dim, xC - delta0);
                double vR = ParameterSpace15D.FromCoord(dim, xC + delta0);
                double xL = ParameterSpace15D.ToCoord(dim, vL);
                double xR = ParameterSpace15D.ToCoord(dim, vR);

                var probeList = new List<SimulationParameters>(4);
                bool hasL = Math.Abs(xL - xC) >= tol;
                bool hasR = Math.Abs(xR - xC) >= tol;
                if (hasL) probeList.Add(dim.Setter(currentBest, vL));
                if (hasR) probeList.Add(dim.Setter(currentBest, vR));

                // On wider steps, also sample ±step/2 in the same parallel batch to saturate all CPU cores
                if (step >= 4)
                {
                    double vLm = ParameterSpace15D.FromCoord(dim, xC - (delta0 * 0.5));
                    double vRm = ParameterSpace15D.FromCoord(dim, xC + (delta0 * 0.5));
                    double xLm = ParameterSpace15D.ToCoord(dim, vLm);
                    double xRm = ParameterSpace15D.ToCoord(dim, vRm);
                    if (Math.Abs(xLm - xC) >= tol && Math.Abs(xLm - xL) >= tol) probeList.Add(dim.Setter(currentBest, vLm));
                    if (Math.Abs(xRm - xC) >= tol && Math.Abs(xRm - xR) >= tol) probeList.Add(dim.Setter(currentBest, vRm));
                }

                if (probeList.Count == 0) continue;

                var batchResults = EvalBatchCached(probeList);
                MultiEval? evalL = hasL ? evalCache[BuildParamKey(ParameterSpace15D.SnapAll(dim.Setter(currentBest, vL)))] : null;
                MultiEval? evalR = hasR ? evalCache[BuildParamKey(ParameterSpace15D.SnapAll(dim.Setter(currentBest, vR)))] : null;

                var bestLocal = currentEval;
                foreach (var br in batchResults)
                {
                    if (IsBetterMulti(br, bestLocal)) bestLocal = br;
                }

                // 3-point parabolic interpolation snapped to the step grid
                if (evalL is { Eligible: true } && evalR is { Eligible: true } && currentEval.Eligible)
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
                        double vStar = ParameterSpace15D.FromCoord(dim, xC + Math.Clamp(delta, -hLeft, hRight));
                        double xStar = ParameterSpace15D.ToCoord(dim, vStar);
                        if (Math.Abs(xStar - xC) >= tol &&
                            Math.Abs(xStar - xL) >= tol &&
                            Math.Abs(xStar - xR) >= tol &&
                            sw.Elapsed < searchDeadline)
                        {
                            var evalStar = EvalCached(dim.Setter(currentBest, vStar));
                            if (IsBetterMulti(evalStar, bestLocal))
                            {
                                bestLocal = evalStar;
                            }
                        }
                    }
                    else if (step != 1 && (evalL.MeanFitness > fC || evalR.MeanFitness > fC))
                    {
                        // Linear midpoint interpolation toward the better side snapped to the step grid
                        double target = evalR.MeanFitness >= evalL.MeanFitness ? xR : xL;
                        double vMid = ParameterSpace15D.FromCoord(dim, 0.5 * (xC + target));
                        double xMid = ParameterSpace15D.ToCoord(dim, vMid);
                        if (Math.Abs(xMid - xC) >= tol &&
                            Math.Abs(xMid - target) >= tol &&
                            sw.Elapsed < searchDeadline)
                        {
                            var evalMid = EvalCached(dim.Setter(currentBest, vMid));
                            if (IsBetterMulti(evalMid, bestLocal))
                            {
                                bestLocal = evalMid;
                            }
                        }
                    }
                }

                if (bestLocal.Eligible && bestLocal.MeanFitness > currentEval.MeanFitness + 1e-4)
                {
                    double oldVal = dim.Getter(currentBest);
                    double newVal = dim.Getter(bestLocal.Parameters);
                    double gain = bestLocal.MeanFitness - currentEval.MeanFitness;
                    currentBest = bestLocal.Parameters;
                    currentEval = bestLocal;
                    improvementsInPass++;
                    Log($"  [step={step}x] {dim.Name}: {ParameterSpace15D.Format(dim, oldVal)} -> {ParameterSpace15D.Format(dim, newVal)} (+{gain:F2}, score={currentEval.MeanFitness:F2})");
                }
            }

            if (budgetHit) break;

            // Optional discrete grid check after coarse/fine passes
            if (step is 8 or 1 && sw.Elapsed < searchDeadline)
            {
                var gridCandidates = BuildGridNeighbors(currentBest, step == 8 ? 2 : 1);
                var gridResults = EvalBatchCached(gridCandidates);
                var bestGrid = gridResults
                    .OrderByDescending(e => e.Eligible)
                    .ThenByDescending(e => e.MeanFitness)
                    .FirstOrDefault();
                if (bestGrid is not null && bestGrid.Eligible && bestGrid.MeanFitness > currentEval.MeanFitness + 1e-4)
                {
                    double gain = bestGrid.MeanFitness - currentEval.MeanFitness;
                    Log($"  [grid] {currentBest.GridWidth}x{currentBest.GridHeight} -> {bestGrid.Parameters.GridWidth}x{bestGrid.Parameters.GridHeight} (+{gain:F2}, score={bestGrid.MeanFitness:F2})");
                    currentBest = bestGrid.Parameters;
                    currentEval = bestGrid;
                    improvementsInPass++;
                }
            }

            Log($"Stage 3 pass step={step}x finished: improvements={improvementsInPass}, best={currentEval.MeanFitness:F2}");
        }

        s3Watch.Stop();
        stages.Add(new Stage15DSummary(
            "Stage3-StepRefine",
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

        // Ensure final parameters are strictly snapped to the step grid
        var finalParams = ParameterSpace15D.SnapAll(currentBest);

        // ============================================================
        // FINAL VALIDATION: Multi-Seed Long-Horizon Verification
        // ============================================================
        int vCount = Math.Max(1, validationSeedCount);
        int[] valSeeds = Enumerable.Range(0, vCount)
            .Select(i => DeriveSeed(unchecked(baseSeed ^ 0x517CC1B7), i + 777))
            .ToArray();

        Log($"Final validation start: {valSeeds.Length} seeds x {validationTicks} ticks (step-rounded params)");

        bool Passes(SimulationParameters p, ValidationSeedReport[] reports)
        {
            foreach (var r in reports)
            {
                ledger.Record(p, r.CapHitTick);
            }

            return !ledger.IsOut(p) && reports.All(r => r.Conserved && r.MaxConservedDiff == 0);
        }

        var baselineReports = Validate(baseline, chemistry, valSeeds, validationTicks);
        bool baselineOk = Passes(baseline, baselineReports);

        // Try survivors from best to worst until one also survives validation (within the time budget).
        ValidationSeedReport[]? valReports = null;
        var finalists = evalCache.Values
            .Where(e => e.Eligible)
            .OrderByDescending(e => e.MeanFitness)
            .Select(e => ParameterSpace15D.SnapAll(e.Parameters))
            .Prepend(finalParams)
            .Distinct()
            .ToArray();
        foreach (var finalist in finalists)
        {
            if (ledger.IsOut(finalist)) continue;
            var reports = Validate(finalist, chemistry, valSeeds, validationTicks);
            if (Passes(finalist, reports))
            {
                finalParams = finalist;
                valReports = reports;
                break;
            }

            if (sw.Elapsed >= totalBudget) break;
        }

        // Never write a result that validates worse than the incoming parameters on the same seeds.
        baselineOk = baselineOk && !ledger.IsOut(baseline);
        if (valReports is null && !baselineOk) return NoWinner(seedParameters, sw, stages, ledger, Log);
        double? candidateMean = valReports?.Average(r => r.FitnessScore);
        double baselineMean = baselineReports.Average(r => r.FitnessScore);
        bool keptBaseline = baselineOk && (candidateMean is null || candidateMean < baselineMean);
        Log($"Validation: candidate={candidateMean?.ToString("F2") ?? "eliminated"} baseline={baselineMean:F2} (eligible={baselineOk}) keptBaseline={keptBaseline}");
        if (keptBaseline || valReports is null)
        {
            finalParams = baseline;
            valReports = baselineReports;
        }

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
        formatted += $"  {ledger.Summary}{Environment.NewLine}";
        Log(ledger.Summary);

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
            FormattedReport: formatted,
            BaselineValidationReports: baselineReports,
            BaselineMeanValidationFitness: baselineMean,
            KeptBaseline: keptBaseline,
            EliminatedSets: ledger.Eliminated,
            TotalSets: ledger.Total,
            LongestCapHitTick: ledger.LongestHitTick);
    }

    private static Full15DOptimizationReport NoWinner(
        SimulationParameters seedParameters,
        Stopwatch sw,
        List<Stage15DSummary> stages,
        CapLedger ledger,
        Action<string> log)
    {
        sw.Stop();
        string text = $"沒有任何一組通過族群上限，不產生最佳解。{ledger.Summary}";
        log(text);
        return new Full15DOptimizationReport(
            BestParameters: null,
            BestSearchScore: TrialEvaluator.NonConservedPenaltyScore,
            TotalElapsedSeconds: sw.Elapsed.TotalSeconds,
            AllValidationConserved: false,
            MaxValidationDiff: 0,
            Stages: stages,
            ValidationReports: [],
            MeanValidationFitness: 0,
            MeanValidationBalance: 0,
            MeanValidationSpecialization: 0,
            MeanValidationWasteMembrane: 0,
            MeanValidationDriftShock: 0,
            MeanValidationMultiMacroRatio: 0,
            FormattedReport: text,
            BaselineValidationReports: [],
            BaselineMeanValidationFitness: 0,
            KeptBaseline: false,
            EliminatedSets: ledger.Eliminated,
            TotalSets: ledger.Total,
            LongestCapHitTick: ledger.LongestHitTick);
    }

    // Parameter sets (seed ignored) that reached the population cap in any trial are out for the whole run.
    private sealed class CapLedger
    {
        private readonly HashSet<string> _seen = new(StringComparer.Ordinal);
        private readonly Dictionary<string, int> _firstHit = new(StringComparer.Ordinal);

        public int Total => _seen.Count;
        public int Eliminated => _firstHit.Count;
        public int LongestHitTick => _firstHit.Count == 0 ? 0 : _firstHit.Values.Max();
        public string Summary => $"族群上限淘汰 {Eliminated}/{Total} 組，撐最久的淘汰組撞在第 {LongestHitTick} 步。";

        private static string Key(SimulationParameters p) => BuildParamKey(ParameterSpace15D.SnapAll(p));

        public void Record(SimulationParameters p, int capHitTick)
        {
            string key = Key(p);
            _seen.Add(key);
            if (capHitTick > 0 && (!_firstHit.TryGetValue(key, out int tick) || capHitTick < tick))
            {
                _firstHit[key] = capHitTick;
            }
        }

        public bool IsOut(SimulationParameters p) => _firstHit.ContainsKey(Key(p));
    }

    private static ValidationSeedReport[] Validate(
        SimulationParameters parameters,
        IChemistryRules chemistry,
        int[] valSeeds,
        int validationTicks)
    {
        // Every seed is run twice: turbulent first, then calm (disturbance = 0).
        int n = valSeeds.Length;
        var reports = new ValidationSeedReport[n * 2];
        Parallel.For(0, n * 2, i =>
        {
            bool calm = i >= n;
            int valSeed = valSeeds[i % n];
            var traj = WorkloadTrajectoryGenerator.GenerateTrajectory(validationTicks, valSeed, calm);
            var eval = TrialEvaluator.Evaluate(i, parameters, chemistry, traj);
            var s = eval.FinalStats;
            reports[i] = new ValidationSeedReport(
                TrajectorySeed: valSeed,
                Calm: calm,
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
                MeanSpatialStructureScore: eval.MeanSpatialStructureScore,
                CapHitTick: eval.CapHitTick);
        });
        return reports;
    }

    public static void WriteBestParamsJson(string path, SimulationParameters parameters)
    {
        var snapped = ParameterSpace15D.SnapAll(parameters);
        var options = new JsonSerializerOptions { WriteIndented = true };
        string json = JsonSerializer.Serialize(snapped, options) + Environment.NewLine;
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
        double MeanDriftShock,
        bool Eliminated)
    {
        public bool Eligible => AllConserved && !Eliminated;
    }

    private static bool IsBetterMulti(MultiEval candidate, MultiEval currentBest)
    {
        if (candidate.Eligible != currentBest.Eligible) return candidate.Eligible;
        return candidate.MeanFitness > currentBest.MeanFitness + 1e-6;
    }

    private static TrialEvaluation[] EvaluateSingleTrajectory(
        SimulationParameters[] candidates,
        IChemistryRules chemistry,
        IReadOnlyList<WorkloadStep> trajectory,
        CapLedger ledger)
    {
        var results = new TrialEvaluation[candidates.Length];
        Parallel.For(0, candidates.Length, i =>
        {
            results[i] = TrialEvaluator.Evaluate(i, candidates[i], chemistry, trajectory);
        });
        foreach (var r in results)
        {
            ledger.Record(r.Parameters, r.CapHitTick);
        }

        return results;
    }

    private static MultiEval[] EvaluateMultiTrajectory(
        SimulationParameters[] candidates,
        IChemistryRules chemistry,
        IReadOnlyList<WorkloadStep>[] trajectories,
        CapLedger ledger)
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

        foreach (var r in flatResults)
        {
            ledger.Record(r.Parameters, r.CapHitTick);
        }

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
                dsSum / m,
                ledger.IsOut(candidates[c]));
        }

        return aggregated;
    }

    private static SimulationParameters[] BuildStage1Candidates(SimulationParameters seedParameters, int total)
    {
        var list = new SimulationParameters[total];
        list[0] = ParameterSpace15D.SnapAll(seedParameters);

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
                p = dim.Setter(p, ParameterSpace15D.AtFraction(dim, u));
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
            var snapped = ParameterSpace15D.SnapAll(p);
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
            sb.Append('|').Append(ParameterSpace15D.Format(dim, dim.Getter(p)));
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
        sb.AppendLine($"=== {ParameterSpace15D.ContinuousDimensions.Length}D Full Optimization Report (Elapsed={elapsedSec:F1}s, AllConserved={allConserved}, MaxDiff={maxDiff}) ===");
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
                $"  ValSeed={v.TrajectorySeed} Calm={v.Calm} Conserved={v.Conserved} MaxDiff={v.MaxConservedDiff} Score={v.FitnessScore:F2} [Bal={v.BalanceScore:F1} Spec={v.SpecializationScore:F1} WM={v.WasteMembraneScore:F1} DS={v.DriftShockScore:F1}] " +
                $"Org={v.ActiveOrganisms} Sp={v.DistinctSpecies}(Uniq={v.ObservedUniqueSpecies}/Pk={v.PeakSpecies}) " +
                $"Hered={v.HeritableRatio:P1}(End={v.FinalHeritableRatio:P1}) Gen={v.MaxGeneration}(Avg={v.MeanGeneration:F2}) Persist={v.PersistentSpeciesRatio:P1} " +
                $"dWaste={v.DeltaWaste:P2}(mid={v.WasteShareMid:P2}->end={v.WasteShareEnd:P2}) Struct={v.MeanSpatialStructureScore:F3} | " +
                $"Obs[Mac/Cell={v.FinalAvgMacrosPerCell:F2}(Avg={v.MeanMacrosPerCell:F2}) MultiMac={v.FinalMultiMacroRatio:P1}(Avg={v.MeanMultiMacroRatio:P1}) " +
                $"CR={v.RoleCrRatio:P1} TC={v.RoleTcRatio:P1} TM={v.RoleTmRatio:P1} AT={v.RoleActiveTransportRatio:P1} " +
                $"MemAB={v.FinalAvgMembraneAb:F2} Int={v.FinalAvgIntegrity:F3} " +
                $"DM(in/env)={v.FinalIntraDm}/{v.FinalEnvDm}(pk {v.PeakIntraDm}/{v.PeakEnvDm}) SEC(in/env)={v.FinalIntraSec}/{v.FinalEnvSec}(pk {v.PeakIntraSec}/{v.PeakEnvSec})]");
        }

        sb.AppendLine($"  FinalParams: Grid={p.GridWidth}x{p.GridHeight} Cap={p.CarryingCapacity} Seed={p.RandomSeed}");
        foreach (var dim in ParameterSpace15D.ContinuousDimensions)
        {
            sb.AppendLine($"    {dim.Name} = {ParameterSpace15D.Format(dim, dim.Getter(p))}");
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
