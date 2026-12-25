using ChemBio.Core;
using ChemBio.Core.Chemistry;
using ChemBio.Core.Contracts;
using ChemBio.Core.Placeholders;

namespace ChemBio.Optimizer.Search;

internal sealed record TrialEvaluation(
    int TrialIndex,
    SimulationParameters Parameters,
    bool Conserved,
    double FitnessScore,
    double BalanceScore,
    double SpecializationScore,
    double WasteMembraneScore,
    double DriftShockScore,
    int MaxGeneration,
    double MeanGeneration,
    int PeakSpeciesCount,
    int ObservedUniqueSpeciesCount,
    int PeakOrganismCount,
    double FinalAvgMacromoleculesPerCell,
    double MeanMacromoleculesPerCell,
    double FinalMultiMacroRatio,
    double MeanMultiMacroRatio,
    double RoleCrRatio,
    double RoleTcRatio,
    double RoleTmRatio,
    double RoleActiveTransportRatio,
    double FinalAvgMembraneAb,
    double FinalAvgBoundaryIntegrity,
    long FinalIntracellularDm,
    long FinalEnvironmentDm,
    long FinalIntracellularSec,
    long FinalEnvironmentSec,
    long PeakIntracellularDm,
    long PeakEnvironmentDm,
    long PeakIntracellularSec,
    long PeakEnvironmentSec,
    long MaxConservedDiff,
    WorldStats FinalStats,
    double HeritableRatio = 0.0,
    double FinalHeritableRatio = 0.0,
    double PersistentSpeciesRatio = 0.0,
    double WasteShareMid = 0.0,
    double WasteShareEnd = 0.0,
    double DeltaWaste = 0.0,
    double MeanSpatialStructureScore = 0.0,
    double MeanTurnoverRate = 0.0,
    double MeanNewSpeciesRate = 0.0,
    double MultiSnapshotSpeciesRatio = 0.0,
    double MeanIntegrity = 0.0,
    double SelectionAdvantageScore = 0.0,
    double SelectionIntegrityAdvantage = 0.0,
    double SelectionEnergyAdvantage = 0.0,
    double SelectionSurvivalAdvantage = 0.0,
    int CapHitTick = 0)
{
    // Tick (1-based) at which the memory-safety population cap was reached; such a trial is discarded.
    public bool Eliminated => CapHitTick > 0;
    public bool Eligible => Conserved && !Eliminated;
}

internal static class TrialEvaluator
{
    public const double NonConservedPenaltyScore = -1_000_000_000.0;
    private const int PhaseCount = 5;
    private const int MoleculeKindCount = 10;

    public static TrialEvaluation Evaluate(
        int trialIndex,
        SimulationParameters candidate,
        IChemistryRules chemistry,
        IReadOnlyList<WorkloadStep> trajectory)
    {
        var sim = ModuleResolver.Resolve<IWorldSimulation, PlaceholderWorldSimulation>(
            typeof(TrialEvaluator).Assembly,
            typeof(IWorldSimulation).Assembly);

        // Score with the same chemistry knobs the candidate's simulation runs with.
        if (chemistry is PseudoChemistryRules rules)
        {
            chemistry = rules.WithScales(candidate.BondScale, candidate.ActivationScale);
        }

        sim.Initialize(candidate, chemistry);

        int totalTicks = trajectory.Count;
        int snapshotStride = Math.Max(1, totalTicks / 16);
        int midTick = totalTicks / 2;
        int windowHalf = Math.Max(1, totalTicks / 40);

        var phaseAccumulators = new PhaseAccumulator[PhaseCount];
        for (int p = 0; p < PhaseCount; p++)
        {
            phaseAccumulators[p] = new PhaseAccumulator();
        }

        // Observation-only sets (not included in fitness score).
        var observedSpecies = new HashSet<string>(StringComparer.Ordinal);
        string? lastDominantSpecies = null;
        int dominantTurnovers = 0;

        // Multi-tick lineage persistence & anti-noise tracking (adjacent snapshots).
        HashSet<string>? prevSnapshotSpecies = null;
        Dictionary<string, int> speciesSnapshotAppearances = new(StringComparer.Ordinal);
        double persistentSpeciesRatioSum = 0.0;
        double newSpeciesRateSum = 0.0;
        int persistentSpeciesTransitions = 0;

        // Organism turnover & differential survival tracking (Gen >= 2 vs Gen 1).
        HashSet<string>? prevOrganismIds = null;
        HashSet<string>? prevGen2Ids = null;
        HashSet<string>? prevGen1Ids = null;
        double turnoverSum = 0.0;
        int turnoverTransitions = 0;
        double survivalAdvSum = 0.0;
        int survivalAdvSamples = 0;
        double integrityAdvSum = 0.0;
        double energyAdvSum = 0.0;
        int traitAdvSamples = 0;

        long popSum = 0;
        int aliveTicks = 0;
        int explosionTicks = 0;
        double headroomSum = 0.0;
        int peakSpecies = 0;
        int peakOrganisms = 0;

        int maxGeneration = 1;
        double generationSum = 0.0;
        int generationSamples = 0;

        double heritableRatioSum = 0.0;
        double finalHeritableRatio = 0.0;

        // Observation-only macromolecule & role sums.
        double macroPerOrgSum = 0.0;
        double multiMacroRatioSum = 0.0;
        double crRatioSum = 0.0;
        double tcRatioSum = 0.0;
        double tmRatioSum = 0.0;
        double activeTransportRatioSum = 0.0;
        double membraneAbSum = 0.0;
        double integritySumAll = 0.0;

        double spatialUnimodalSum = 0.0;

        double finalAvgIntegrity = 0.0;
        double finalAvgMacros = 0.0;
        double finalMultiMacroRatio = 0.0;
        double finalAvgMembraneAb = 0.0;
        long maxConservedDiff = 0;
        double finalCrRatio = 0.0;
        double finalTcRatio = 0.0;
        double finalTmRatio = 0.0;
        double finalActiveTransportRatio = 0.0;

        long finalIntraDm = 0;
        long finalEnvDm = 0;
        long finalIntraSec = 0;
        long finalEnvSec = 0;
        long peakIntraDm = 0;
        long peakEnvDm = 0;
        long peakIntraSec = 0;
        long peakEnvSec = 0;

        // Second-half waste share tracking: wasteShare(t) = (DM(t) + SEC(t)) / TotalMolecules(t).
        double wasteMidSum = 0.0;
        int wasteMidCount = 0;
        double wasteEndSum = 0.0;
        int wasteEndCount = 0;
        double wasteSecondHalfSum = 0.0;
        int wasteSecondHalfCount = 0;
        int endWindowStart = Math.Max(midTick, totalTicks - Math.Max(1, windowHalf * 2));

        int snapshotCount = 0;

        double meanBaselinePopSum = 0.0;
        int nonShockBaselineCount = 0;
        double shockTickPopSum = 0.0;
        int shockTickCount = 0;
        int shockTickMinPop = int.MaxValue;

        double capacity = Math.Max(1.0, candidate.CarryingCapacity);
        int explosionThreshold = Math.Max(1, (int)Math.Ceiling(capacity * 0.88));

        WorldStats? latestStats = null;
        // Same memory-safety cap as EvolutionWorldSimulation.TryDivide.
        int memorySafetyPopLimit = Math.Max(ParameterSpace15D.CarryingCapacityFuse, candidate.CarryingCapacity);
        int previousCount = 0;

        for (int i = 0; i < totalTicks; i++)
        {
            var step = trajectory[i];
            sim.Step(step.Pulse);
            var stats = sim.GetStats();
            latestStats = stats;

            long tickDiff = Math.Abs(stats.TotalMolecules - stats.ExpectedConservedMolecules);
            if (tickDiff > maxConservedDiff) maxConservedDiff = tickDiff;
            if (!IsConservedStats(stats))
            {
                return BuildNonConservedResult(trialIndex, candidate, stats, maxConservedDiff);
            }

            if (ReachedPopulationCap(sim, stats.ActiveOrganismCount, previousCount, memorySafetyPopLimit))
            {
                return BuildNonConservedResult(trialIndex, candidate, stats, maxConservedDiff)
                    with { Conserved = true, CapHitTick = i + 1 };
            }

            previousCount = stats.ActiveOrganismCount;

            int phaseIdx = (int)step.Phase;
            var phaseAcc = phaseAccumulators[phaseIdx];
            phaseAcc.AddStatsSample(stats);

            var pool = stats.TotalMoleculeBreakdown;
            double totalMol = Math.Max(1.0, stats.TotalMolecules);
            double tickWasteShare = Math.Clamp((pool.DamagedMolecule + pool.SpentEnergyCarrier) / totalMol, 0.0, 1.0);

            if (i >= midTick)
            {
                wasteSecondHalfSum += tickWasteShare;
                wasteSecondHalfCount++;
            }

            if (Math.Abs(i - midTick) <= windowHalf)
            {
                wasteMidSum += tickWasteShare;
                wasteMidCount++;
            }

            if (i >= endWindowStart)
            {
                wasteEndSum += tickWasteShare;
                wasteEndCount++;
            }

            int orgCount = stats.ActiveOrganismCount;
            popSum += orgCount;

            if (orgCount > 0)
            {
                aliveTicks++;
            }

            double saturationRatio = orgCount / capacity;
            headroomSum += 1.0 - Math.Clamp((saturationRatio - 0.80) / 0.20, 0.0, 1.0);

            if (orgCount >= explosionThreshold)
            {
                explosionTicks++;
            }

            if (step.IsJumpShock)
            {
                shockTickPopSum += orgCount;
                shockTickCount++;
                if (orgCount < shockTickMinPop) shockTickMinPop = orgCount;
            }
            else if (step.Phase != WorkloadPhase.ExtremeShock)
            {
                meanBaselinePopSum += orgCount;
                nonShockBaselineCount++;
            }

            if (orgCount > peakOrganisms) peakOrganisms = orgCount;
            if (stats.DistinctSpeciesCount > peakSpecies) peakSpecies = stats.DistinctSpeciesCount;

            bool isPhaseBoundary = i == totalTicks - 1 || trajectory[i + 1].Phase != step.Phase;
            if (i == 0 || isPhaseBoundary || (i % snapshotStride == 0))
            {
                var snapshot = sim.GetRenderSnapshot();
                long snapDiff = Math.Abs(snapshot.Stats.TotalMolecules - snapshot.Stats.ExpectedConservedMolecules);
                if (snapDiff > maxConservedDiff) maxConservedDiff = snapDiff;
                if (!IsConservedSnapshot(snapshot))
                {
                    return BuildNonConservedResult(trialIndex, candidate, snapshot.Stats, maxConservedDiff);
                }

                snapshotCount++;
                var snapMetrics = AnalyzeSnapshot(
                    snapshot,
                    chemistry,
                    phaseAcc,
                    observedSpecies,
                    ref lastDominantSpecies,
                    ref dominantTurnovers,
                    ref maxGeneration,
                    ref generationSum,
                    ref generationSamples,
                    out var currentSpeciesSet,
                    out var currentOrganismIds,
                    out var currentGen2Ids,
                    out var currentGen1Ids);

                foreach (var sp in currentSpeciesSet)
                {
                    speciesSnapshotAppearances.TryGetValue(sp, out int appCount);
                    speciesSnapshotAppearances[sp] = appCount + 1;
                }

                // Multi-tick lineage persistence & anti-noise new species churn rate.
                if (prevSnapshotSpecies is not null)
                {
                    persistentSpeciesTransitions++;
                    if (currentSpeciesSet.Count > 0)
                    {
                        int persisted = 0;
                        int newSpecies = 0;
                        foreach (var sp in currentSpeciesSet)
                        {
                            if (prevSnapshotSpecies.Contains(sp))
                            {
                                persisted++;
                            }
                            else
                            {
                                newSpecies++;
                            }
                        }

                        persistentSpeciesRatioSum += (double)persisted / currentSpeciesSet.Count;
                        newSpeciesRateSum += (double)newSpecies / currentSpeciesSet.Count;
                    }
                }

                prevSnapshotSpecies = currentSpeciesSet;

                // Organism death/replacement turnover rate between adjacent snapshots.
                if (prevOrganismIds is not null && prevOrganismIds.Count > 0)
                {
                    turnoverTransitions++;
                    int survived = 0;
                    foreach (var id in prevOrganismIds)
                    {
                        if (currentOrganismIds.Contains(id))
                        {
                            survived++;
                        }
                    }

                    double turnover = 1.0 - ((double)survived / prevOrganismIds.Count);
                    turnoverSum += Math.Clamp(turnover, 0.0, 1.0);
                }

                // Differential survival advantage: Gen >= 2 lineages vs Gen 1 random germinations.
                if (prevGen2Ids is not null && prevGen1Ids is not null &&
                    prevGen2Ids.Count > 0 && prevGen1Ids.Count > 0)
                {
                    int gen2Survived = 0;
                    foreach (var id in prevGen2Ids)
                    {
                        if (currentOrganismIds.Contains(id)) gen2Survived++;
                    }

                    int gen1Survived = 0;
                    foreach (var id in prevGen1Ids)
                    {
                        if (currentOrganismIds.Contains(id)) gen1Survived++;
                    }

                    double sGen2 = (double)gen2Survived / prevGen2Ids.Count;
                    double sGen1 = (double)gen1Survived / prevGen1Ids.Count;
                    survivalAdvSum += sGen2 - sGen1;
                    survivalAdvSamples++;
                }

                if (snapMetrics.HasBothCohorts)
                {
                    integrityAdvSum += snapMetrics.Gen2AvgIntegrity - snapMetrics.Gen1AvgIntegrity;
                    double denomE = snapMetrics.Gen2AvgEnergy + snapMetrics.Gen1AvgEnergy + 1.0;
                    energyAdvSum += (snapMetrics.Gen2AvgEnergy - snapMetrics.Gen1AvgEnergy) / denomE;
                    traitAdvSamples++;
                }

                prevOrganismIds = currentOrganismIds;
                prevGen2Ids = currentGen2Ids;
                prevGen1Ids = currentGen1Ids;

                heritableRatioSum += snapMetrics.HeritableRatio;
                spatialUnimodalSum += 4.0 * snapMetrics.CellEntropy * (1.0 - snapMetrics.CellEntropy);

                macroPerOrgSum += snapMetrics.AvgMacromolecules;
                multiMacroRatioSum += snapMetrics.MultiMacroRatio;
                crRatioSum += snapMetrics.CrRatio;
                tcRatioSum += snapMetrics.TcRatio;
                tmRatioSum += snapMetrics.TmRatio;
                activeTransportRatioSum += snapMetrics.ActiveTransportRatio;
                membraneAbSum += snapMetrics.AvgMembraneAb;
                integritySumAll += snapMetrics.AvgIntegrity;

                if (snapMetrics.IntraDm > peakIntraDm) peakIntraDm = snapMetrics.IntraDm;
                if (snapMetrics.EnvDm > peakEnvDm) peakEnvDm = snapMetrics.EnvDm;
                if (snapMetrics.IntraSec > peakIntraSec) peakIntraSec = snapMetrics.IntraSec;
                if (snapMetrics.EnvSec > peakEnvSec) peakEnvSec = snapMetrics.EnvSec;

                if (i == totalTicks - 1)
                {
                    finalAvgIntegrity = snapMetrics.AvgIntegrity;
                    finalAvgMacros = snapMetrics.AvgMacromolecules;
                    finalMultiMacroRatio = snapMetrics.MultiMacroRatio;
                    finalAvgMembraneAb = snapMetrics.AvgMembraneAb;
                    finalCrRatio = snapMetrics.CrRatio;
                    finalTcRatio = snapMetrics.TcRatio;
                    finalTmRatio = snapMetrics.TmRatio;
                    finalActiveTransportRatio = snapMetrics.ActiveTransportRatio;
                    finalIntraDm = snapMetrics.IntraDm;
                    finalEnvDm = snapMetrics.EnvDm;
                    finalIntraSec = snapMetrics.IntraSec;
                    finalEnvSec = snapMetrics.EnvSec;
                    finalHeritableRatio = snapMetrics.HeritableRatio;
                }
            }
        }

        var finalStats = latestStats ?? sim.GetStats();
        long finalDiff = Math.Abs(finalStats.TotalMolecules - finalStats.ExpectedConservedMolecules);
        if (finalDiff > maxConservedDiff) maxConservedDiff = finalDiff;
        if (!IsConservedStats(finalStats))
        {
            return BuildNonConservedResult(trialIndex, candidate, finalStats, maxConservedDiff);
        }

        int tickDenom = Math.Max(1, totalTicks);
        int snapDenom = Math.Max(1, snapshotCount);

        double survivalRate = (double)aliveTicks / tickDenom;
        double meanHeadroom = headroomSum / tickDenom;
        double explosionRate = (double)explosionTicks / tickDenom;
        double meanPop = (double)popSum / tickDenom;

        double meanHeritableRatio = heritableRatioSum / snapDenom;
        double persistentSpeciesRatio = persistentSpeciesTransitions > 0
            ? persistentSpeciesRatioSum / persistentSpeciesTransitions
            : 0.0;
        double meanNewSpeciesRate = persistentSpeciesTransitions > 0
            ? newSpeciesRateSum / persistentSpeciesTransitions
            : 0.0;
        int multiSnapshotSpeciesCount = 0;
        foreach (var kvp in speciesSnapshotAppearances)
        {
            if (kvp.Value >= 2) multiSnapshotSpeciesCount++;
        }

        double multiSnapshotSpeciesRatio = observedSpecies.Count > 0
            ? (double)multiSnapshotSpeciesCount / observedSpecies.Count
            : 0.0;

        double meanTurnoverRate = turnoverTransitions > 0
            ? turnoverSum / turnoverTransitions
            : 0.0;
        double meanIntegrityAdv = traitAdvSamples > 0 ? integrityAdvSum / traitAdvSamples : 0.0;
        double meanEnergyAdv = traitAdvSamples > 0 ? energyAdvSum / traitAdvSamples : 0.0;
        double meanSurvivalAdv = survivalAdvSamples > 0 ? survivalAdvSum / survivalAdvSamples : 0.0;

        double selectionAdvantageScore = ComputeSelectionAdvantageScore(
            traitAdvSamples > 0,
            survivalAdvSamples > 0,
            meanIntegrityAdv,
            meanEnergyAdv,
            meanSurvivalAdv,
            integritySumAll / snapDenom);

        double meanGeneration = generationSamples > 0 ? generationSum / generationSamples : 1.0;

        double meanMacrosPerOrg = macroPerOrgSum / snapDenom;
        double meanMultiMacroRatio = multiMacroRatioSum / snapDenom;
        double meanMembraneAb = membraneAbSum / snapDenom;
        double meanIntegrity = integritySumAll / snapDenom;
        double meanSpatialUnimodal = spatialUnimodalSum / snapDenom;

        double wasteShareMid = wasteMidCount > 0 ? wasteMidSum / wasteMidCount : 0.0;
        double wasteShareEnd = wasteEndCount > 0 ? wasteEndSum / wasteEndCount : wasteShareMid;
        double meanWasteSecondHalf = wasteSecondHalfCount > 0 ? wasteSecondHalfSum / wasteSecondHalfCount : wasteShareEnd;
        double deltaWaste = Math.Max(0.0, wasteShareEnd - wasteShareMid);

        double gridArea = Math.Max(1.0, candidate.GridWidth * candidate.GridHeight);

        // 1. BalanceScore (0-100): non-extinction + real environmental elimination pressure (anti-paradise explosion).
        double balanceScore = ComputeBalanceScore(
            survivalRate,
            meanHeadroom,
            explosionRate,
            meanPop,
            gridArea,
            meanTurnoverRate,
            finalStats.ActiveOrganismCount);

        // 2. SpecializationScore (0-100): heredity + lineage persistence + anti-noise + selection advantage.
        double specializationScore = ComputeHeredityScore(
            meanHeritableRatio,
            finalHeritableRatio,
            meanGeneration,
            persistentSpeciesRatio,
            multiSnapshotSpeciesRatio,
            meanNewSpeciesRate,
            selectionAdvantageScore,
            finalStats.ActiveOrganismCount);

        // 3. WasteMembraneScore (0-100): waste homeostasis + unimodal membrane wear/repair pressure.
        double wasteMembraneScore = ComputeWasteHomeostasisScore(
            deltaWaste,
            meanWasteSecondHalf,
            meanIntegrity,
            meanMembraneAb,
            finalStats.ActiveOrganismCount);

        // 4. DriftShockScore (0-100): unimodal spatial entropy 4*H*(1-H) + finite recoverable phase response.
        double meanBaselinePop = nonShockBaselineCount > 0 ? meanBaselinePopSum / nonShockBaselineCount : meanPop;
        double meanShockPop = shockTickCount > 0 ? shockTickPopSum / shockTickCount : meanPop;
        int minShockPop = shockTickCount > 0 ? shockTickMinPop : finalStats.ActiveOrganismCount;

        double driftShockScore = ComputeNonTrivialDynamicsScore(
            meanSpatialUnimodal,
            phaseAccumulators,
            meanBaselinePop,
            meanShockPop,
            minShockPop,
            shockTickCount > 0,
            candidate.CarryingCapacity,
            survivalRate,
            finalStats.ActiveOrganismCount);

        double totalFitness = Sanitize(balanceScore + specializationScore + wasteMembraneScore + driftShockScore);

        return new TrialEvaluation(
            TrialIndex: trialIndex,
            Parameters: candidate,
            Conserved: true,
            FitnessScore: totalFitness,
            BalanceScore: Sanitize(balanceScore),
            SpecializationScore: Sanitize(specializationScore),
            WasteMembraneScore: Sanitize(wasteMembraneScore),
            DriftShockScore: Sanitize(driftShockScore),
            MaxGeneration: maxGeneration,
            MeanGeneration: Sanitize(meanGeneration),
            PeakSpeciesCount: peakSpecies,
            ObservedUniqueSpeciesCount: observedSpecies.Count,
            PeakOrganismCount: peakOrganisms,
            FinalAvgMacromoleculesPerCell: Sanitize(finalAvgMacros),
            MeanMacromoleculesPerCell: Sanitize(meanMacrosPerOrg),
            FinalMultiMacroRatio: Sanitize(finalMultiMacroRatio),
            MeanMultiMacroRatio: Sanitize(meanMultiMacroRatio),
            RoleCrRatio: Sanitize(finalCrRatio),
            RoleTcRatio: Sanitize(finalTcRatio),
            RoleTmRatio: Sanitize(finalTmRatio),
            RoleActiveTransportRatio: Sanitize(finalActiveTransportRatio),
            FinalAvgMembraneAb: Sanitize(finalAvgMembraneAb),
            FinalAvgBoundaryIntegrity: Sanitize(finalAvgIntegrity),
            FinalIntracellularDm: finalIntraDm,
            FinalEnvironmentDm: finalEnvDm,
            FinalIntracellularSec: finalIntraSec,
            FinalEnvironmentSec: finalEnvSec,
            PeakIntracellularDm: peakIntraDm,
            PeakEnvironmentDm: peakEnvDm,
            PeakIntracellularSec: peakIntraSec,
            PeakEnvironmentSec: peakEnvSec,
            MaxConservedDiff: maxConservedDiff,
            FinalStats: finalStats,
            HeritableRatio: Sanitize(meanHeritableRatio),
            FinalHeritableRatio: Sanitize(finalHeritableRatio),
            PersistentSpeciesRatio: Sanitize(persistentSpeciesRatio),
            WasteShareMid: Sanitize(wasteShareMid),
            WasteShareEnd: Sanitize(wasteShareEnd),
            DeltaWaste: Sanitize(deltaWaste),
            MeanSpatialStructureScore: Sanitize(meanSpatialUnimodal),
            MeanTurnoverRate: Sanitize(meanTurnoverRate),
            MeanNewSpeciesRate: Sanitize(meanNewSpeciesRate),
            MultiSnapshotSpeciesRatio: Sanitize(multiSnapshotSpeciesRatio),
            MeanIntegrity: Sanitize(meanIntegrity),
            SelectionAdvantageScore: Sanitize(selectionAdvantageScore),
            SelectionIntegrityAdvantage: Sanitize(meanIntegrityAdv),
            SelectionEnergyAdvantage: Sanitize(meanEnergyAdv),
            SelectionSurvivalAdvantage: Sanitize(meanSurvivalAdv));
    }

    private static bool IsConservedStats(WorldStats stats)
    {
        if (stats.TotalMolecules != stats.ExpectedConservedMolecules ||
            stats.TotalMolecules <= 0 ||
            stats.ExpectedConservedMolecules <= 0)
        {
            return false;
        }

        if (!double.IsFinite(stats.TotalDebris) ||
            !double.IsFinite(stats.EnvironmentDensityRatio) ||
            !double.IsFinite(stats.CurrentInflowScale) ||
            !double.IsFinite(stats.CurrentOutflowRate))
        {
            return false;
        }

        return IsNonNegativePool(stats.TotalMoleculeBreakdown);
    }

    private static bool IsConservedSnapshot(WorldRenderSnapshot snapshot)
    {
        if (!IsConservedStats(snapshot.Stats))
        {
            return false;
        }

        var cells = snapshot.Cells;
        for (int i = 0; i < cells.Count; i++)
        {
            var c = cells[i];
            if (!double.IsFinite(c.DebrisMass) || !double.IsFinite(c.EnergyDensity))
            {
                return false;
            }

            if (!IsNonNegativePool(c.Molecules) || !IsNonNegativePool(c.DebrisMolecules))
            {
                return false;
            }
        }

        var orgs = snapshot.Organisms;
        for (int i = 0; i < orgs.Count; i++)
        {
            var o = orgs[i];
            if (!double.IsFinite(o.EnergyReserve) ||
                !double.IsFinite(o.BoundaryIntegrity) ||
                !double.IsFinite(o.PositionX) ||
                !double.IsFinite(o.PositionY) ||
                o.MembraneBarrierCount < 0)
            {
                return false;
            }

            if (!IsNonNegativePool(o.InternalPool))
            {
                return false;
            }
        }

        return true;
    }

    private static bool IsNonNegativePool(MoleculePool pool)
    {
        for (int k = 1; k <= MoleculeKindCount; k++)
        {
            if (pool.GetCount((FunctionalMoleculeKind)k) < 0)
            {
                return false;
            }
        }

        return true;
    }

    // TryDivide counts cells that died earlier in the same tick until they are removed, so the cap can refuse
    // divisions while the end-of-tick count stays just below it: previous count + this tick's daughters.
    private static bool ReachedPopulationCap(IWorldSimulation sim, int count, int previousCount, int limit)
    {
        if (count >= limit) return true;
        if (previousCount * 2L < limit) return false; // each cell divides at most once per tick

        int daughters = sim.GetRenderSnapshot().Organisms.Count(o => o.AgeTicks == 0 && o.Generation > 1);
        return previousCount + daughters >= limit;
    }

    private static TrialEvaluation BuildNonConservedResult(
        int trialIndex,
        SimulationParameters candidate,
        WorldStats stats,
        long maxConservedDiff) =>
        new(
            TrialIndex: trialIndex,
            Parameters: candidate,
            Conserved: false,
            FitnessScore: NonConservedPenaltyScore,
            BalanceScore: 0.0,
            SpecializationScore: 0.0,
            WasteMembraneScore: 0.0,
            DriftShockScore: 0.0,
            MaxGeneration: 0,
            MeanGeneration: 0.0,
            PeakSpeciesCount: stats.DistinctSpeciesCount,
            ObservedUniqueSpeciesCount: stats.DistinctSpeciesCount,
            PeakOrganismCount: stats.ActiveOrganismCount,
            FinalAvgMacromoleculesPerCell: 0.0,
            MeanMacromoleculesPerCell: 0.0,
            FinalMultiMacroRatio: 0.0,
            MeanMultiMacroRatio: 0.0,
            RoleCrRatio: 0.0,
            RoleTcRatio: 0.0,
            RoleTmRatio: 0.0,
            RoleActiveTransportRatio: 0.0,
            FinalAvgMembraneAb: 0.0,
            FinalAvgBoundaryIntegrity: 0.0,
            FinalIntracellularDm: 0,
            FinalEnvironmentDm: 0,
            FinalIntracellularSec: 0,
            FinalEnvironmentSec: 0,
            PeakIntracellularDm: 0,
            PeakEnvironmentDm: 0,
            PeakIntracellularSec: 0,
            PeakEnvironmentSec: 0,
            MaxConservedDiff: maxConservedDiff,
            FinalStats: stats);

    private readonly record struct SnapshotMetrics(
        double AvgIntegrity,
        double AvgEnergy,
        double AvgMacromolecules,
        double MultiMacroRatio,
        double AvgMembraneAb,
        double CrRatio,
        double TcRatio,
        double TmRatio,
        double ActiveTransportRatio,
        double HeritableRatio,
        double CellEntropy,
        long IntraDm,
        long EnvDm,
        long IntraSec,
        long EnvSec,
        bool HasBothCohorts,
        double Gen2AvgIntegrity,
        double Gen1AvgIntegrity,
        double Gen2AvgEnergy,
        double Gen1AvgEnergy);

    private static SnapshotMetrics AnalyzeSnapshot(
        WorldRenderSnapshot snapshot,
        IChemistryRules chemistry,
        PhaseAccumulator phaseAcc,
        HashSet<string> observedSpecies,
        ref string? lastDominantSpecies,
        ref int dominantTurnovers,
        ref int maxGeneration,
        ref double generationSum,
        ref int generationSamples,
        out HashSet<string> currentSpeciesSet,
        out HashSet<string> currentOrganismIds,
        out HashSet<string> currentGen2Ids,
        out HashSet<string> currentGen1Ids)
    {
        currentSpeciesSet = new HashSet<string>(StringComparer.Ordinal);
        currentOrganismIds = new HashSet<string>(StringComparer.Ordinal);
        currentGen2Ids = new HashSet<string>(StringComparer.Ordinal);
        currentGen1Ids = new HashSet<string>(StringComparer.Ordinal);

        if (snapshot.DominantSpecies.Count > 0)
        {
            string currentDominant = snapshot.DominantSpecies[0].SpeciesId;
            if (lastDominantSpecies is not null &&
                !string.Equals(lastDominantSpecies, currentDominant, StringComparison.Ordinal))
            {
                dominantTurnovers++;
            }

            lastDominantSpecies = currentDominant;
        }

        double cellEntropy = ComputeCellDominantEntropy(snapshot.Cells);
        phaseAcc.AddCellEntropy(cellEntropy);

        long envDm = 0;
        long envSec = 0;
        var cells = snapshot.Cells;
        for (int i = 0; i < cells.Count; i++)
        {
            envDm += cells[i].Molecules.DamagedMolecule + cells[i].DebrisMolecules.DamagedMolecule;
            envSec += cells[i].Molecules.SpentEnergyCarrier + cells[i].DebrisMolecules.SpentEnergyCarrier;
        }

        var orgs = snapshot.Organisms;
        int count = orgs.Count;
        if (count == 0)
        {
            return new SnapshotMetrics(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, cellEntropy, 0, envDm, 0, envSec, false, 0, 0, 0, 0);
        }

        double integritySum = 0.0;
        double energySum = 0.0;
        double membraneAbSum = 0.0;
        long totalMacros = 0;
        int multiMacroCells = 0;
        int crCells = 0;
        int tcCells = 0;
        int tmCells = 0;
        int activeTransportCells = 0;
        int heritableCount = 0;
        int gen1Count = 0;
        double gen2IntegritySum = 0.0;
        double gen1IntegritySum = 0.0;
        double gen2EnergySum = 0.0;
        double gen1EnergySum = 0.0;
        long intraDm = 0;
        long intraSec = 0;

        for (int i = 0; i < count; i++)
        {
            var org = orgs[i];
            observedSpecies.Add(org.SpeciesId);
            currentSpeciesSet.Add(org.SpeciesId);
            currentOrganismIds.Add(org.OrganismId);

            double orgIntegrity = Sanitize(org.BoundaryIntegrity);
            double orgEnergy = Sanitize(org.EnergyReserve);
            integritySum += orgIntegrity;
            energySum += orgEnergy;
            membraneAbSum += org.MembraneBarrierCount;
            intraDm += org.InternalPool.DamagedMolecule;
            intraSec += org.InternalPool.SpentEnergyCarrier;

            int gen = Math.Max(1, org.Generation);
            if (gen > maxGeneration) maxGeneration = gen;
            if (gen >= 2)
            {
                heritableCount++;
                currentGen2Ids.Add(org.OrganismId);
                gen2IntegritySum += orgIntegrity;
                gen2EnergySum += orgEnergy;
            }
            else
            {
                gen1Count++;
                currentGen1Ids.Add(org.OrganismId);
                gen1IntegritySum += orgIntegrity;
                gen1EnergySum += orgEnergy;
            }

            generationSum += gen;
            generationSamples++;

            // Observation-only macromolecule & functional role counts (NOT used in score).
            bool hasCr = false;
            bool hasTc = false;
            bool hasTm = false;
            bool hasActiveTransport = false;
            int orgMacroCount = 0;

            if (org.Macromolecules.Count > 0)
            {
                orgMacroCount = org.Macromolecules.Count;
                totalMacros += orgMacroCount;
                for (int m = 0; m < org.Macromolecules.Count; m++)
                {
                    var profile = chemistry.EvaluateMacromolecule(org.Macromolecules[m]);
                    if (profile.HasCatalyticRole) hasCr = true;
                    if (profile.HasMembraneRole) hasTc = true;
                    if (profile.HasReplicationRole) hasTm = true;
                    if (profile.HasActiveTransportDrive) hasActiveTransport = true;
                }
            }
            else if (org.Organs.Count > 0)
            {
                for (int g = 0; g < org.Organs.Count; g++)
                {
                    var mats = org.Organs[g].Blueprint.Macromolecules;
                    orgMacroCount += mats.Count;
                    totalMacros += mats.Count;
                    for (int m = 0; m < mats.Count; m++)
                    {
                        var profile = chemistry.EvaluateMacromolecule(mats[m]);
                        if (profile.HasCatalyticRole) hasCr = true;
                        if (profile.HasMembraneRole) hasTc = true;
                        if (profile.HasReplicationRole) hasTm = true;
                        if (profile.HasActiveTransportDrive) hasActiveTransport = true;
                    }
                }
            }

            if (orgMacroCount >= 2) multiMacroCells++;
            if (hasCr) crCells++;
            if (hasTc) tcCells++;
            if (hasTm) tmCells++;
            if (hasActiveTransport) activeTransportCells++;
        }

        double avgEnergy = energySum / count;
        double avgIntegrity = integritySum / count;
        phaseAcc.AddOrganismEnergy(avgEnergy);
        phaseAcc.AddOrganismIntegrity(avgIntegrity);

        bool hasBothCohorts = heritableCount > 0 && gen1Count > 0;
        return new SnapshotMetrics(
            AvgIntegrity: avgIntegrity,
            AvgEnergy: avgEnergy,
            AvgMacromolecules: (double)totalMacros / count,
            MultiMacroRatio: (double)multiMacroCells / count,
            AvgMembraneAb: membraneAbSum / count,
            CrRatio: (double)crCells / count,
            TcRatio: (double)tcCells / count,
            TmRatio: (double)tmCells / count,
            ActiveTransportRatio: (double)activeTransportCells / count,
            HeritableRatio: (double)heritableCount / count,
            CellEntropy: cellEntropy,
            IntraDm: intraDm,
            EnvDm: envDm,
            IntraSec: intraSec,
            EnvSec: envSec,
            HasBothCohorts: hasBothCohorts,
            Gen2AvgIntegrity: heritableCount > 0 ? gen2IntegritySum / heritableCount : 0.0,
            Gen1AvgIntegrity: gen1Count > 0 ? gen1IntegritySum / gen1Count : 0.0,
            Gen2AvgEnergy: heritableCount > 0 ? gen2EnergySum / heritableCount : 0.0,
            Gen1AvgEnergy: gen1Count > 0 ? gen1EnergySum / gen1Count : 0.0);
    }

    private static double ComputeCellDominantEntropy(IReadOnlyList<GridCellSnapshot> cells)
    {
        if (cells.Count == 0)
        {
            return 0.0;
        }

        Span<int> counts = stackalloc int[MoleculeKindCount + 1];
        int total = 0;
        for (int i = 0; i < cells.Count; i++)
        {
            int idx = (int)cells[i].DominantMolecule;
            if ((uint)idx >= 1 && (uint)idx <= MoleculeKindCount)
            {
                counts[idx]++;
                total++;
            }
        }

        if (total == 0)
        {
            return 0.0;
        }

        double entropy = 0.0;
        for (int k = 1; k <= MoleculeKindCount; k++)
        {
            if (counts[k] > 0)
            {
                double p = (double)counts[k] / total;
                entropy -= p * Math.Log(p);
            }
        }

        return Math.Clamp(entropy / Math.Log(MoleculeKindCount), 0.0, 1.0);
    }

    private static double ComputeBalanceScore(
        double survivalRate,
        double meanHeadroom,
        double explosionRate,
        double meanPop,
        double gridArea,
        double meanTurnoverRate,
        int finalOrganisms)
    {
        double antiExplosion = Math.Clamp(1.0 - (explosionRate * 1.8), 0.0, 1.0);
        // Penalize paradise crowding far above natural grid-area carrying density.
        double densityPerCell = meanPop / Math.Max(1.0, gridArea);
        double naturalDensity = BandedUnimodal(densityPerCell, lowIdeal: 0.12, highIdeal: 0.65, falloffLow: 0.10, falloffHigh: 0.70);
        double capacitySafety = (0.45 * meanHeadroom) + (0.30 * antiExplosion) + (0.25 * naturalDensity);

        // Unimodal organism death/replacement turnover: penalize immortal paradise (≈0) and mass collapse (≈1).
        double turnoverScore = BandedUnimodal(meanTurnoverRate, lowIdeal: 0.15, highIdeal: 0.55, falloffLow: 0.15, falloffHigh: 0.35);

        double endViability = finalOrganisms > 0 ? 1.0 : 0.0;
        double raw = (survivalRate * 35.0)
                   + (capacitySafety * 25.0)
                   + (turnoverScore * 25.0)
                   + (endViability * 15.0);

        if (finalOrganisms == 0)
        {
            raw *= 0.15;
        }

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double ComputeSelectionAdvantageScore(
        bool hasTraitSamples,
        bool hasSurvivalSamples,
        double meanIntegrityAdv,
        double meanEnergyAdv,
        double meanSurvivalAdv,
        double fallbackIntegrity)
    {
        double scoreSum = 0.0;
        double weightSum = 0.0;

        if (hasTraitSamples)
        {
            double traitAdv = (0.55 * meanIntegrityAdv) + (0.45 * meanEnergyAdv);
            double traitScore = 0.5 + (0.5 * Math.Tanh(traitAdv * 4.0));
            scoreSum += traitScore * 0.55;
            weightSum += 0.55;
        }

        if (hasSurvivalSamples)
        {
            double survScore = 0.5 + (0.5 * Math.Tanh(meanSurvivalAdv * 3.0));
            scoreSum += survScore * 0.45;
            weightSum += 0.45;
        }

        if (weightSum > 0.0)
        {
            return Math.Clamp(scoreSum / weightSum, 0.0, 1.0);
        }

        // If no snapshot had both cohorts side-by-side, return a modest neutral value rather than a free 1.0.
        return 0.45 * Math.Clamp(fallbackIntegrity, 0.0, 1.0);
    }

    private static double ComputeHeredityScore(
        double meanHeritableRatio,
        double finalHeritableRatio,
        double meanGeneration,
        double persistentSpeciesRatio,
        double multiSnapshotSpeciesRatio,
        double meanNewSpeciesRate,
        double selectionAdvantageScore,
        int finalOrganisms)
    {
        double heritablePart = (0.60 * Math.Clamp(meanHeritableRatio, 0.0, 1.0))
                             + (0.40 * Math.Clamp(finalHeritableRatio, 0.0, 1.0));

        // Smooth saturating curve on meanGeneration - 1 (immune to single lucky maxGeneration outlier).
        double g = Math.Max(0.0, meanGeneration - 1.0);
        double genCurve = g / (g + 3.0);

        // Anti-noise SNR: reward lineages that survive across multiple snapshots, penalize ephemeral mutation spam.
        double persistence = Math.Clamp(persistentSpeciesRatio, 0.0, 1.0);
        double multiSnap = Math.Clamp(multiSnapshotSpeciesRatio, 0.0, 1.0);
        double churnPenalty = Math.Clamp(1.0 - (Math.Max(0.0, meanNewSpeciesRate - 0.35) / 0.65), 0.0, 1.0);
        double antiNoise = (0.40 * persistence) + (0.40 * multiSnap) + (0.20 * churnPenalty);

        double raw = (heritablePart * 20.0)
                   + (genCurve * 20.0)
                   + (antiNoise * 35.0)
                   + (Math.Clamp(selectionAdvantageScore, 0.0, 1.0) * 25.0);

        if (finalOrganisms == 0)
        {
            raw *= 0.25;
        }

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double ComputeWasteHomeostasisScore(
        double deltaWaste,
        double meanWasteSecondHalf,
        double meanIntegrity,
        double meanMembraneAb,
        int finalOrganisms)
    {
        // Penalize monotonic net waste accumulation in second half: deltaWaste = max(0, end - mid).
        double nonAccumScore = 1.0 / (1.0 + (20.0 * Math.Max(0.0, deltaWaste)));

        // Smoothly keep waste below suffocation level (no free full marks plateau).
        double lowWasteScore = Math.Clamp(1.0 - (meanWasteSecondHalf / 0.55), 0.0, 1.0);

        // Real membrane wear/repair dynamics: penalize both near-zero wear paradise (0.98-1.0) and collapse (<0.30).
        double integrityPressure = BandedUnimodal(meanIntegrity, lowIdeal: 0.60, highIdeal: 0.90, falloffLow: 0.35, falloffHigh: 0.10);
        double membraneDynamic = meanMembraneAb > 0.0
            ? Math.Clamp(meanMembraneAb / (meanMembraneAb + 2.0), 0.0, 1.0)
            : 0.0;

        double viabilityGuard = finalOrganisms > 0 ? 1.0 : 0.25;
        double raw = ((nonAccumScore * 35.0)
                    + (lowWasteScore * 20.0)
                    + (integrityPressure * 35.0)
                    + (membraneDynamic * 10.0)) * viabilityGuard;

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double ComputeNonTrivialDynamicsScore(
        double meanSpatialUnimodal,
        PhaseAccumulator[] phases,
        double meanBaselinePop,
        double meanShockPop,
        int minShockPop,
        bool hadJumpShocks,
        int carryingCapacity,
        double survivalRate,
        int finalOrganisms)
    {
        // 1. Unimodal spatial composition entropy: 4 * H * (1 - H).
        double spatialStructure = Math.Clamp(meanSpatialUnimodal, 0.0, 1.0);

        // 2. Finite, non-zero dynamic response across environment phase switches.
        var activePhases = new List<PhaseAccumulator>(PhaseCount);
        for (int p = 0; p < PhaseCount; p++)
        {
            if (phases[p].StatsSamples > 0)
            {
                activePhases.Add(phases[p]);
            }
        }

        double phaseResponse = 0.0;
        if (activePhases.Count >= 2)
        {
            double popSpread = ComputePhaseSpread(activePhases, p => p.MeanOrganisms / Math.Max(1.0, carryingCapacity));
            double energySpread = ComputePhaseSpread(activePhases, p => p.EnergySamples > 0 ? p.MeanEnergy / 20.0 : 0.0);
            double wasteSpread = ComputePhaseSpread(activePhases, p => p.MeanWasteShare);
            double molSpread = ComputeMoleculeDistributionSpread(activePhases);
            double integritySpread = ComputePhaseSpread(activePhases, p => p.IntegritySamples > 0 ? p.MeanIntegrity : 0.0);

            phaseResponse =
                (0.20 * UnimodalResponse(popSpread, halfScale: 0.05)) +
                (0.20 * UnimodalResponse(energySpread, halfScale: 0.08)) +
                (0.20 * UnimodalResponse(wasteSpread, halfScale: 0.04)) +
                (0.20 * UnimodalResponse(molSpread, halfScale: 0.04)) +
                (0.20 * UnimodalResponse(integritySpread, halfScale: 0.05));
        }

        // 3. Recoverability after environmental shocks.
        var preShock = phases[(int)WorkloadPhase.NetworkMultitask];
        var shock = phases[(int)WorkloadPhase.ExtremeShock];
        var recovery = phases[(int)WorkloadPhase.NightBatteryRecovery];

        double baseline = Math.Max(1.0, meanBaselinePop);
        double retention;
        if (hadJumpShocks)
        {
            double jumpRet = Math.Clamp(meanShockPop / baseline, 0.0, 1.0);
            double minRet = Math.Clamp(minShockPop / baseline, 0.0, 1.0);
            retention = (0.60 * jumpRet) + (0.40 * minRet);
        }
        else if (shock.StatsSamples > 0)
        {
            double prePop = preShock.StatsSamples > 0 ? Math.Max(1.0, preShock.MeanOrganisms) : Math.Max(1.0, shock.MeanOrganisms);
            retention = Math.Clamp(shock.MinOrganisms / prePop, 0.0, 1.0);
        }
        else
        {
            retention = survivalRate;
        }

        double rebound;
        if (shock.StatsSamples > 0 && recovery.StatsSamples > 0)
        {
            double stayedAlive = recovery.MinOrganisms > 0 ? 0.50 : 0.0;
            double recovered = recovery.MeanOrganisms >= shock.MinOrganisms ? 0.50 : 0.0;
            rebound = stayedAlive + recovered;
        }
        else
        {
            rebound = finalOrganisms > 0 ? 1.0 : 0.0;
        }

        double recoverability = (0.50 * retention) + (0.50 * rebound);

        double viabilityGuard = finalOrganisms > 0 ? 1.0 : 0.25;
        double raw = ((spatialStructure * 30.0)
                    + (phaseResponse * 40.0)
                    + (recoverability * 30.0)) * viabilityGuard;

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double BandedUnimodal(
        double x,
        double lowIdeal,
        double highIdeal,
        double falloffLow,
        double falloffHigh)
    {
        if (!double.IsFinite(x)) return 0.0;
        if (x >= lowIdeal && x <= highIdeal) return 1.0;
        if (x < lowIdeal)
        {
            double t = Math.Clamp((lowIdeal - x) / Math.Max(1e-6, falloffLow), 0.0, 1.0);
            return Math.Max(0.0, 1.0 - (t * t));
        }
        else
        {
            double t = Math.Clamp((x - highIdeal) / Math.Max(1e-6, falloffHigh), 0.0, 1.0);
            return Math.Max(0.0, 1.0 - (t * t));
        }
    }

    /// <summary>
    /// Smooth unimodal response: 0 at frozen stillness (x=0), peaks at 1 when x == halfScale,
    /// gently decays toward 0 for extreme chaotic blow-ups.
    /// </summary>
    private static double UnimodalResponse(double x, double halfScale)
    {
        if (x <= 0.0 || !double.IsFinite(x)) return 0.0;
        double u = x / (x + Math.Max(1e-6, halfScale));
        return Math.Clamp(4.0 * u * (1.0 - u), 0.0, 1.0);
    }

    private static double ComputePhaseSpread(
        List<PhaseAccumulator> phases,
        Func<PhaseAccumulator, double> selector)
    {
        int n = phases.Count;
        double sum = 0.0;
        for (int i = 0; i < n; i++) sum += selector(phases[i]);
        double mean = sum / n;
        double sqDiff = 0.0;
        for (int i = 0; i < n; i++)
        {
            double diff = selector(phases[i]) - mean;
            sqDiff += diff * diff;
        }

        return Math.Sqrt(sqDiff / n);
    }

    private static double ComputeMoleculeDistributionSpread(List<PhaseAccumulator> phases)
    {
        int n = phases.Count;
        var centroid = new double[MoleculeKindCount];
        var vectors = new double[n][];

        for (int i = 0; i < n; i++)
        {
            vectors[i] = phases[i].GetMeanMoleculeShares();
            for (int k = 0; k < MoleculeKindCount; k++) centroid[k] += vectors[i][k];
        }

        for (int k = 0; k < MoleculeKindCount; k++) centroid[k] /= n;

        double sqDist = 0.0;
        for (int i = 0; i < n; i++)
        {
            double d = 0.0;
            for (int k = 0; k < MoleculeKindCount; k++)
            {
                double diff = vectors[i][k] - centroid[k];
                d += diff * diff;
            }

            sqDist += d;
        }

        return Math.Sqrt(sqDist / n);
    }

    private static double Sanitize(double value) =>
        double.IsFinite(value) ? value : 0.0;

    private sealed class PhaseAccumulator
    {
        private readonly double[] _moleculeShareSums = new double[MoleculeKindCount];
        private double _organismSum;
        private double _wasteShareSum;
        private double _energySum;
        private double _integritySum;
        private double _cellEntropySum;

        public int StatsSamples { get; private set; }
        public int MinOrganisms { get; private set; } = int.MaxValue;
        public int EnergySamples { get; private set; }
        public int IntegritySamples { get; private set; }
        public int CellEntropySamples { get; private set; }

        public double MeanOrganisms => StatsSamples > 0 ? _organismSum / StatsSamples : 0.0;
        public double MeanWasteShare => StatsSamples > 0 ? _wasteShareSum / StatsSamples : 0.0;
        public double MeanEnergy => EnergySamples > 0 ? _energySum / EnergySamples : 0.0;
        public double MeanIntegrity => IntegritySamples > 0 ? _integritySum / IntegritySamples : 0.0;

        public void AddStatsSample(WorldStats stats)
        {
            StatsSamples++;
            _organismSum += stats.ActiveOrganismCount;

            if (stats.ActiveOrganismCount < MinOrganisms)
            {
                MinOrganisms = stats.ActiveOrganismCount;
            }

            var pool = stats.TotalMoleculeBreakdown;
            double poolTotal = Math.Max(1.0, pool.TotalCount);
            double waste = pool.DamagedMolecule + pool.SpentEnergyCarrier;
            _wasteShareSum += Math.Clamp(waste / poolTotal, 0.0, 1.0);

            for (int k = 1; k <= MoleculeKindCount; k++)
            {
                _moleculeShareSums[k - 1] += pool.GetCount((FunctionalMoleculeKind)k) / poolTotal;
            }
        }

        public void AddOrganismEnergy(double avgEnergy)
        {
            EnergySamples++;
            _energySum += Sanitize(avgEnergy);
        }

        public void AddOrganismIntegrity(double avgIntegrity)
        {
            IntegritySamples++;
            _integritySum += Sanitize(avgIntegrity);
        }

        public void AddCellEntropy(double entropy)
        {
            CellEntropySamples++;
            _cellEntropySum += Sanitize(entropy);
        }

        public double[] GetMeanMoleculeShares()
        {
            var result = new double[MoleculeKindCount];
            if (StatsSamples == 0) return result;
            for (int k = 0; k < MoleculeKindCount; k++) result[k] = _moleculeShareSums[k] / StatsSamples;
            return result;
        }
    }
}
