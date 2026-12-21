using ChemBio.Core;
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
    WorldStats FinalStats);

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

        sim.Initialize(candidate, chemistry);

        int totalTicks = trajectory.Count;
        int snapshotStride = Math.Max(1, totalTicks / 16);
        int tailStart = (int)Math.Floor(totalTicks * 0.75);

        var phaseAccumulators = new PhaseAccumulator[PhaseCount];
        for (int p = 0; p < PhaseCount; p++)
        {
            phaseAccumulators[p] = new PhaseAccumulator();
        }

        var observedSpecies = new HashSet<string>(StringComparer.Ordinal);
        var observedMacroSigs = new HashSet<string>(StringComparer.Ordinal);
        string? lastDominantSpecies = null;
        int dominantTurnovers = 0;
        int speciesStepIncreases = 0;
        int prevSpeciesCount = 0;

        long popSum = 0;
        double popSqSum = 0.0;
        long tailPopSum = 0;
        double tailPopSqSum = 0.0;
        int tailCount = 0;
        int aliveTicks = 0;
        int healthyBandTicks = 0;
        int explosionTicks = 0;
        int peakSpecies = 0;
        int peakOrganisms = 0;

        int maxGeneration = 1;
        double generationSum = 0.0;
        int generationSamples = 0;

        double macroPerOrgSum = 0.0;
        double crRatioSum = 0.0;
        double tcRatioSum = 0.0;
        double tmRatioSum = 0.0;
        double activeTransportRatioSum = 0.0;
        double membraneAbSum = 0.0;
        double integritySumAll = 0.0;

        double finalAvgIntegrity = 0.0;
        double finalAvgEnergy = 0.0;
        double finalAvgMacros = 0.0;
        double finalAvgMembraneAb = 0.0;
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

        double dmRatioSum = 0.0;
        double secRatioSum = 0.0;
        int dmExchangeTicks = 0;
        int secExchangeTicks = 0;
        int snapshotCount = 0;

        int shockTickPopSum = 0;
        int shockTickCount = 0;
        int shockTickMinPop = int.MaxValue;
        int nonShockBaselinePopSum = 0;
        int nonShockBaselineCount = 0;

        int healthyMin = 3;
        int healthyMax = Math.Max(12, (int)Math.Floor(candidate.CarryingCapacity * 0.72));
        int explosionThreshold = Math.Max(healthyMax + 1, (int)Math.Ceiling(candidate.CarryingCapacity * 0.88));

        WorldStats? latestStats = null;

        for (int i = 0; i < totalTicks; i++)
        {
            var step = trajectory[i];
            sim.Step(step.Pulse);
            var stats = sim.GetStats();
            latestStats = stats;

            if (!IsConservedStats(stats))
            {
                return BuildNonConservedResult(trialIndex, candidate, stats);
            }

            int phaseIdx = (int)step.Phase;
            var phaseAcc = phaseAccumulators[phaseIdx];
            phaseAcc.AddStatsSample(stats);

            int orgCount = stats.ActiveOrganismCount;
            popSum += orgCount;
            popSqSum += (double)orgCount * orgCount;

            if (i >= tailStart)
            {
                tailPopSum += orgCount;
                tailPopSqSum += (double)orgCount * orgCount;
                tailCount++;
            }

            if (orgCount > 0)
            {
                aliveTicks++;
            }

            if (orgCount >= healthyMin && orgCount <= healthyMax)
            {
                healthyBandTicks++;
            }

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
                nonShockBaselinePopSum += orgCount;
                nonShockBaselineCount++;
            }

            if (orgCount > peakOrganisms) peakOrganisms = orgCount;
            if (stats.DistinctSpeciesCount > peakSpecies) peakSpecies = stats.DistinctSpeciesCount;
            if (i > 0 && stats.DistinctSpeciesCount > prevSpeciesCount) speciesStepIncreases++;
            prevSpeciesCount = stats.DistinctSpeciesCount;

            bool isPhaseBoundary = i == totalTicks - 1 || trajectory[i + 1].Phase != step.Phase;
            if (i == 0 || isPhaseBoundary || (i % snapshotStride == 0))
            {
                var snapshot = sim.GetRenderSnapshot();
                if (!IsConservedSnapshot(snapshot))
                {
                    return BuildNonConservedResult(trialIndex, candidate, snapshot.Stats);
                }

                snapshotCount++;
                var snapMetrics = AnalyzeSnapshot(
                    snapshot,
                    chemistry,
                    phaseAcc,
                    observedSpecies,
                    observedMacroSigs,
                    ref lastDominantSpecies,
                    ref dominantTurnovers,
                    ref maxGeneration,
                    ref generationSum,
                    ref generationSamples);

                macroPerOrgSum += snapMetrics.AvgMacromolecules;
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

                if (snapMetrics.IntraDm > 0 && snapMetrics.EnvDm > 0) dmExchangeTicks++;
                if (snapMetrics.IntraSec > 0 && snapMetrics.EnvSec > 0) secExchangeTicks++;

                double dmTotal = snapMetrics.IntraDm + snapMetrics.EnvDm;
                double secTotal = snapMetrics.IntraSec + snapMetrics.EnvSec;
                double worldMol = Math.Max(1.0, snapshot.Stats.TotalMolecules);
                dmRatioSum += dmTotal / worldMol;
                secRatioSum += secTotal / worldMol;

                if (i == totalTicks - 1)
                {
                    finalAvgIntegrity = snapMetrics.AvgIntegrity;
                    finalAvgEnergy = snapMetrics.AvgEnergy;
                    finalAvgMacros = snapMetrics.AvgMacromolecules;
                    finalAvgMembraneAb = snapMetrics.AvgMembraneAb;
                    finalCrRatio = snapMetrics.CrRatio;
                    finalTcRatio = snapMetrics.TcRatio;
                    finalTmRatio = snapMetrics.TmRatio;
                    finalActiveTransportRatio = snapMetrics.ActiveTransportRatio;
                    finalIntraDm = snapMetrics.IntraDm;
                    finalEnvDm = snapMetrics.EnvDm;
                    finalIntraSec = snapMetrics.IntraSec;
                    finalEnvSec = snapMetrics.EnvSec;
                }
            }
        }

        var finalStats = latestStats ?? sim.GetStats();
        if (!IsConservedStats(finalStats))
        {
            return BuildNonConservedResult(trialIndex, candidate, finalStats);
        }

        int snapDenom = Math.Max(1, snapshotCount);
        double survivalRate = (double)aliveTicks / Math.Max(1, totalTicks);
        double meanPop = (double)popSum / Math.Max(1, totalTicks);
        double tailMeanPop = tailCount > 0 ? (double)tailPopSum / tailCount : meanPop;
        double tailVar = tailCount > 0
            ? Math.Max(0.0, (tailPopSqSum / tailCount) - (tailMeanPop * tailMeanPop))
            : 0.0;
        double tailCv = tailMeanPop > 1e-6 ? Math.Sqrt(tailVar) / tailMeanPop : 0.0;

        double balanceScore = ComputeBalanceScore(
            survivalRate,
            (double)healthyBandTicks / Math.Max(1, totalTicks),
            (double)explosionTicks / Math.Max(1, totalTicks),
            tailMeanPop,
            tailCv,
            finalStats.ActiveOrganismCount,
            candidate.CarryingCapacity,
            finalAvgIntegrity,
            finalAvgEnergy);

        double meanMacrosPerOrg = macroPerOrgSum / snapDenom;
        double meanCrRatio = crRatioSum / snapDenom;
        double meanTcRatio = tcRatioSum / snapDenom;
        double meanTmRatio = tmRatioSum / snapDenom;
        double meanAtRatio = activeTransportRatioSum / snapDenom;
        double meanGeneration = generationSamples > 0 ? generationSum / generationSamples : 1.0;

        double specializationScore = ComputeSpecializationScore(
            observedSpecies.Count,
            peakSpecies,
            finalStats.DistinctSpeciesCount,
            observedMacroSigs.Count,
            meanMacrosPerOrg,
            meanCrRatio,
            meanTcRatio,
            meanTmRatio,
            meanAtRatio,
            maxGeneration,
            meanGeneration);

        double meanMembraneAb = membraneAbSum / snapDenom;
        double meanIntegrity = integritySumAll / snapDenom;
        double dmExchangeRate = (double)dmExchangeTicks / snapDenom;
        double secExchangeRate = (double)secExchangeTicks / snapDenom;
        double meanDmShare = dmRatioSum / snapDenom;
        double meanSecShare = secRatioSum / snapDenom;

        double wasteMembraneScore = ComputeWasteMembraneScore(
            dmExchangeRate,
            secExchangeRate,
            meanDmShare,
            meanSecShare,
            finalIntraDm,
            finalEnvDm,
            finalIntraSec,
            finalEnvSec,
            peakIntraDm,
            peakEnvDm,
            peakIntraSec,
            peakEnvSec,
            meanAtRatio,
            meanMembraneAb,
            meanIntegrity,
            finalStats.ActiveOrganismCount);

        double meanBaselinePop = nonShockBaselineCount > 0 ? (double)nonShockBaselinePopSum / nonShockBaselineCount : meanPop;
        double meanShockPop = shockTickCount > 0 ? (double)shockTickPopSum / shockTickCount : meanPop;
        int minShockPop = shockTickCount > 0 ? shockTickMinPop : finalStats.ActiveOrganismCount;

        double driftShockScore = ComputeDriftShockScore(
            phaseAccumulators,
            meanBaselinePop,
            meanShockPop,
            minShockPop,
            shockTickCount > 0,
            speciesStepIncreases,
            dominantTurnovers,
            candidate.CarryingCapacity,
            candidate.GridWidth * candidate.GridHeight,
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
            FinalStats: finalStats);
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

    private static TrialEvaluation BuildNonConservedResult(
        int trialIndex,
        SimulationParameters candidate,
        WorldStats stats) =>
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
            FinalStats: stats);

    private readonly record struct SnapshotMetrics(
        double AvgIntegrity,
        double AvgEnergy,
        double AvgMacromolecules,
        double AvgMembraneAb,
        double CrRatio,
        double TcRatio,
        double TmRatio,
        double ActiveTransportRatio,
        long IntraDm,
        long EnvDm,
        long IntraSec,
        long EnvSec);

    private static SnapshotMetrics AnalyzeSnapshot(
        WorldRenderSnapshot snapshot,
        IChemistryRules chemistry,
        PhaseAccumulator phaseAcc,
        HashSet<string> observedSpecies,
        HashSet<string> observedMacroSigs,
        ref string? lastDominantSpecies,
        ref int dominantTurnovers,
        ref int maxGeneration,
        ref double generationSum,
        ref int generationSamples)
    {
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
            return new SnapshotMetrics(0, 0, 0, 0, 0, 0, 0, 0, 0, envDm, 0, envSec);
        }

        double integritySum = 0.0;
        double energySum = 0.0;
        double membraneAbSum = 0.0;
        long totalMacros = 0;
        int crCells = 0;
        int tcCells = 0;
        int tmCells = 0;
        int activeTransportCells = 0;
        long intraDm = 0;
        long intraSec = 0;

        for (int i = 0; i < count; i++)
        {
            var org = orgs[i];
            observedSpecies.Add(org.SpeciesId);
            integritySum += Sanitize(org.BoundaryIntegrity);
            energySum += Sanitize(org.EnergyReserve);
            membraneAbSum += org.MembraneBarrierCount;
            intraDm += org.InternalPool.DamagedMolecule;
            intraSec += org.InternalPool.SpentEnergyCarrier;

            if (org.Generation > maxGeneration) maxGeneration = org.Generation;
            generationSum += Math.Max(1, org.Generation);
            generationSamples++;

            bool hasCr = false;
            bool hasTc = false;
            bool hasTm = false;
            bool hasActiveTransport = false;

            if (org.Macromolecules.Count > 0)
            {
                totalMacros += org.Macromolecules.Count;
                for (int m = 0; m < org.Macromolecules.Count; m++)
                {
                    var matrix = org.Macromolecules[m];
                    var profile = chemistry.EvaluateMacromolecule(matrix);
                    observedMacroSigs.Add(profile.MatrixSignature);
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
                    totalMacros += mats.Count;
                    for (int m = 0; m < mats.Count; m++)
                    {
                        var profile = chemistry.EvaluateMacromolecule(mats[m]);
                        observedMacroSigs.Add(profile.MatrixSignature);
                        if (profile.HasCatalyticRole) hasCr = true;
                        if (profile.HasMembraneRole) hasTc = true;
                        if (profile.HasReplicationRole) hasTm = true;
                        if (profile.HasActiveTransportDrive) hasActiveTransport = true;
                    }
                }
            }

            if (hasCr) crCells++;
            if (hasTc) tcCells++;
            if (hasTm) tmCells++;
            if (hasActiveTransport) activeTransportCells++;
        }

        double avgEnergy = energySum / count;
        phaseAcc.AddOrganismEnergy(avgEnergy);

        return new SnapshotMetrics(
            AvgIntegrity: integritySum / count,
            AvgEnergy: avgEnergy,
            AvgMacromolecules: (double)totalMacros / count,
            AvgMembraneAb: membraneAbSum / count,
            CrRatio: (double)crCells / count,
            TcRatio: (double)tcCells / count,
            TmRatio: (double)tmCells / count,
            ActiveTransportRatio: (double)activeTransportCells / count,
            IntraDm: intraDm,
            EnvDm: envDm,
            IntraSec: intraSec,
            EnvSec: envSec);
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

        return entropy / Math.Log(MoleculeKindCount);
    }

    private static double ComputeBalanceScore(
        double survivalRate,
        double healthyBandRate,
        double explosionRate,
        double tailMeanPop,
        double tailCv,
        int finalOrganisms,
        int carryingCapacity,
        double finalAvgIntegrity,
        double finalAvgEnergy)
    {
        double targetPop = Math.Max(8.0, Math.Min(carryingCapacity * 0.25, 220.0));
        double finalViability = finalOrganisms <= 0
            ? 0.0
            : Math.Clamp(finalOrganisms / Math.Max(6.0, targetPop * 0.45), 0.10, 1.0);
        double tailStability = tailMeanPop <= 0.0
            ? 0.0
            : Math.Clamp(1.0 - (Math.Abs(tailCv - 0.18) / 0.45), 0.0, 1.0);
        double antiExplosion = Math.Clamp(1.0 - (explosionRate * 1.4), 0.0, 1.0);
        double energyHealth = Math.Clamp((finalAvgEnergy + 2.0) / 18.0, 0.0, 1.0);
        double integrityHealth = Math.Clamp(finalAvgIntegrity, 0.0, 1.0);

        double raw = (survivalRate * 28.0)
                   + (healthyBandRate * 18.0)
                   + (tailStability * 18.0)
                   + (antiExplosion * 16.0)
                   + (finalViability * 12.0)
                   + (0.5 * (energyHealth + integrityHealth) * 8.0);

        if (finalOrganisms == 0)
        {
            raw *= 0.15;
        }

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double ComputeSpecializationScore(
        int observedUniqueSpecies,
        int peakSpecies,
        int finalSpecies,
        int observedUniqueMacroSigs,
        double meanMacrosPerOrg,
        double meanCrRatio,
        double meanTcRatio,
        double meanTmRatio,
        double meanActiveTransportRatio,
        int maxGeneration,
        double meanGeneration)
    {
        double speciesScore = Math.Clamp(
            (0.45 * Math.Log2(1.0 + observedUniqueSpecies) / Math.Log2(1.0 + 20.0)) +
            (0.30 * Math.Log2(1.0 + peakSpecies) / Math.Log2(1.0 + 12.0)) +
            (0.25 * Math.Log2(1.0 + finalSpecies) / Math.Log2(1.0 + 10.0)),
            0.0,
            1.0);

        // Sweet spot for average macromolecules per cell (2.0..8.0) + unique matrix topologies.
        double macroCountQuality = meanMacrosPerOrg <= 0.0
            ? 0.0
            : Math.Clamp(meanMacrosPerOrg / 4.5, 0.0, 1.0);
        double macroSigDiversity = Math.Clamp(
            Math.Log2(1.0 + observedUniqueMacroSigs) / Math.Log2(1.0 + 36.0),
            0.0,
            1.0);
        double macroDepthScore = (0.55 * macroCountQuality) + (0.45 * macroSigDiversity);

        // Role coverage across all 4 required functional tiers: CR, TC, TM, TC+EC.
        double rolePresence =
            (meanCrRatio > 0.02 ? 0.25 : 0.0) +
            (meanTcRatio > 0.02 ? 0.25 : 0.0) +
            (meanTmRatio > 0.02 ? 0.25 : 0.0) +
            (meanActiveTransportRatio > 0.02 ? 0.25 : 0.0);
        double roleStrength = Math.Clamp(
            (0.25 * Math.Min(1.0, meanCrRatio / 0.50)) +
            (0.25 * Math.Min(1.0, meanTcRatio / 0.50)) +
            (0.25 * Math.Min(1.0, meanTmRatio / 0.50)) +
            (0.25 * Math.Min(1.0, meanActiveTransportRatio / 0.35)),
            0.0,
            1.0);
        double roleScore = (0.45 * rolePresence) + (0.55 * roleStrength);

        double genAdvance = Math.Max(0.0, maxGeneration - 1.0) + (0.6 * Math.Max(0.0, meanGeneration - 1.0));
        double genScore = 1.0 - Math.Exp(-genAdvance / 6.0);

        double raw = (speciesScore * 24.0)
                   + (macroDepthScore * 24.0)
                   + (roleScore * 32.0)
                   + (genScore * 20.0);

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double ComputeWasteMembraneScore(
        double dmExchangeRate,
        double secExchangeRate,
        double meanDmShare,
        double meanSecShare,
        long finalIntraDm,
        long finalEnvDm,
        long finalIntraSec,
        long finalEnvSec,
        long peakIntraDm,
        long peakEnvDm,
        long peakIntraSec,
        long peakEnvSec,
        double meanActiveTransportRatio,
        double meanMembraneAb,
        double meanIntegrity,
        int finalOrganisms)
    {
        // Real DM production & exchange (avoid 0 fake and avoid toxic runaway).
        double dmProduced = (peakIntraDm > 0 ? 0.5 : 0.0) + (peakEnvDm > 0 ? 0.5 : 0.0);
        double dmBalance = (finalIntraDm + finalEnvDm) > 0
            ? Math.Clamp((double)finalEnvDm / Math.Max(1.0, finalIntraDm + finalEnvDm), 0.0, 1.0)
            : 0.0;
        double dmConcentrationHealth = meanDmShare <= 0.0
            ? 0.0
            : (meanDmShare <= 0.25 ? Math.Clamp(meanDmShare / 0.06, 0.0, 1.0) : Math.Clamp(1.0 - ((meanDmShare - 0.25) / 0.35), 0.2, 1.0));
        double dmScore = (0.35 * dmExchangeRate) + (0.25 * dmProduced) + (0.20 * dmBalance) + (0.20 * dmConcentrationHealth);

        // Real SEC production & exchange.
        double secProduced = (peakIntraSec > 0 ? 0.5 : 0.0) + (peakEnvSec > 0 ? 0.5 : 0.0);
        double secBalance = (finalIntraSec + finalEnvSec) > 0
            ? Math.Clamp((double)finalEnvSec / Math.Max(1.0, finalIntraSec + finalEnvSec), 0.0, 1.0)
            : 0.0;
        double secConcentrationHealth = meanSecShare <= 0.0
            ? 0.0
            : (meanSecShare <= 0.25 ? Math.Clamp(meanSecShare / 0.04, 0.0, 1.0) : Math.Clamp(1.0 - ((meanSecShare - 0.25) / 0.35), 0.2, 1.0));
        double secScore = (0.35 * secExchangeRate) + (0.25 * secProduced) + (0.20 * secBalance) + (0.20 * secConcentrationHealth);

        // Active efflux drive (TC+EC).
        double activeEffluxScore = Math.Clamp(meanActiveTransportRatio / 0.40, 0.0, 1.0);

        // Membrane AB health.
        double abCountHealth = meanMembraneAb <= 0.0
            ? 0.0
            : Math.Clamp(meanMembraneAb / 6.0, 0.0, 1.0);
        double integrityScore = Math.Clamp(meanIntegrity, 0.0, 1.0);
        double membraneScore = (0.45 * abCountHealth) + (0.55 * integrityScore);

        double viabilityGuard = finalOrganisms > 0 ? 1.0 : 0.25;
        double raw = ((dmScore * 28.0)
                    + (secScore * 28.0)
                    + (activeEffluxScore * 16.0)
                    + (membraneScore * 28.0)) * viabilityGuard;

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double ComputeDriftShockScore(
        PhaseAccumulator[] phases,
        double meanBaselinePop,
        double meanShockPop,
        int minShockPop,
        bool hadJumpShocks,
        int speciesStepIncreases,
        int dominantTurnovers,
        int carryingCapacity,
        int gridCells,
        double survivalRate,
        int finalOrganisms)
    {
        var preShock = phases[(int)WorkloadPhase.NetworkMultitask];
        var shock = phases[(int)WorkloadPhase.ExtremeShock];
        var recovery = phases[(int)WorkloadPhase.NightBatteryRecovery];

        double baseline = Math.Max(1.0, meanBaselinePop);
        double retention;
        if (hadJumpShocks)
        {
            double jumpRetention = Math.Clamp(meanShockPop / baseline, 0.0, 1.0);
            double minRetention = Math.Clamp(minShockPop / baseline, 0.0, 1.0);
            retention = (0.60 * jumpRetention) + (0.40 * minRetention);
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

        double rebound = 0.0;
        if (shock.StatsSamples > 0 && recovery.StatsSamples > 0)
        {
            double prePop = preShock.StatsSamples > 0 ? Math.Max(1.0, preShock.MeanOrganisms) : Math.Max(1.0, shock.MeanOrganisms);
            double popRebound = recovery.MeanOrganisms >= shock.MinOrganisms
                ? Math.Clamp((recovery.MeanOrganisms - shock.MinOrganisms) / Math.Max(2.0, prePop * 0.45), 0.0, 1.0)
                : 0.0;
            double speciesRebound = recovery.MeanSpecies >= shock.MeanSpecies
                ? Math.Clamp((recovery.MeanSpecies - shock.MeanSpecies + 0.5) / 2.5, 0.0, 1.0)
                : 0.0;
            double maintenance = recovery.MinOrganisms > 0 ? 0.35 : 0.0;
            rebound = Math.Clamp((0.40 * popRebound) + (0.25 * speciesRebound) + maintenance, 0.0, 1.0);
        }
        else
        {
            rebound = finalOrganisms > 0 ? 0.65 : 0.0;
        }

        var activePhases = new List<PhaseAccumulator>(PhaseCount);
        for (int p = 0; p < PhaseCount; p++)
        {
            if (phases[p].StatsSamples > 0)
            {
                activePhases.Add(phases[p]);
            }
        }

        double responsiveness = 0.0;
        if (activePhases.Count >= 2)
        {
            double popSpread = ComputePhaseSpread(activePhases, p => p.MeanOrganisms / Math.Max(1.0, carryingCapacity));
            double colonySpread = ComputePhaseSpread(activePhases, p => p.MeanColonies / Math.Max(1.0, gridCells));
            double energySpread = ComputePhaseSpread(activePhases, p => p.EnergySamples > 0 ? p.MeanEnergy / 20.0 : 0.0);
            double wasteSpread = ComputePhaseSpread(activePhases, p => p.MeanWasteShare);
            double entropySpread = ComputePhaseSpread(activePhases, p => p.CellEntropySamples > 0 ? p.MeanCellEntropy : 0.0);
            double molSpread = ComputeMoleculeDistributionSpread(activePhases);

            responsiveness =
                (0.24 * CurveResponse(popSpread, ideal: 0.06, ceiling: 0.35)) +
                (0.22 * CurveResponse(energySpread, ideal: 0.12, ceiling: 0.50)) +
                (0.14 * CurveResponse(colonySpread, ideal: 0.04, ceiling: 0.30)) +
                (0.20 * CurveResponse(molSpread, ideal: 0.03, ceiling: 0.18)) +
                (0.10 * CurveResponse(wasteSpread, ideal: 0.02, ceiling: 0.18)) +
                (0.10 * CurveResponse(entropySpread, ideal: 0.04, ceiling: 0.25));
        }

        double adaptabilityBonus = Math.Clamp(
            (0.60 * Math.Min(1.0, speciesStepIncreases / 6.0)) +
            (0.40 * Math.Min(1.0, dominantTurnovers / 3.0)),
            0.0,
            1.0);

        double viabilityGuard = Math.Clamp(survivalRate * (finalOrganisms > 0 ? 1.0 : 0.25), 0.10, 1.0);
        double raw = ((retention * 30.0)
                    + (rebound * 30.0)
                    + (responsiveness * 25.0)
                    + (adaptabilityBonus * 15.0)) * viabilityGuard;

        return Math.Clamp(raw, 0.0, 100.0);
    }

    private static double CurveResponse(double spread, double ideal, double ceiling)
    {
        if (spread <= 1e-6) return 0.0;
        if (spread <= ideal) return Math.Clamp(spread / ideal, 0.0, 1.0);
        double excess = (spread - ideal) / Math.Max(1e-6, ceiling - ideal);
        return Math.Clamp(1.0 - (0.35 * excess), 0.35, 1.0);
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
        private double _speciesSum;
        private double _colonySum;
        private double _wasteShareSum;
        private double _energySum;
        private double _cellEntropySum;

        public int StatsSamples { get; private set; }
        public int MinOrganisms { get; private set; } = int.MaxValue;
        public int EnergySamples { get; private set; }
        public int CellEntropySamples { get; private set; }

        public double MeanOrganisms => StatsSamples > 0 ? _organismSum / StatsSamples : 0.0;
        public double MeanSpecies => StatsSamples > 0 ? _speciesSum / StatsSamples : 0.0;
        public double MeanColonies => StatsSamples > 0 ? _colonySum / StatsSamples : 0.0;
        public double MeanWasteShare => StatsSamples > 0 ? _wasteShareSum / StatsSamples : 0.0;
        public double MeanEnergy => EnergySamples > 0 ? _energySum / EnergySamples : 0.0;
        public double MeanCellEntropy => CellEntropySamples > 0 ? _cellEntropySum / CellEntropySamples : 0.0;

        public void AddStatsSample(WorldStats stats)
        {
            StatsSamples++;
            _organismSum += stats.ActiveOrganismCount;
            _speciesSum += stats.DistinctSpeciesCount;
            _colonySum += stats.TotalMicroColonies;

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
