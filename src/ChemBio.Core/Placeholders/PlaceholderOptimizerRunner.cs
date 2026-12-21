using ChemBio.Core.Contracts;

namespace ChemBio.Core.Placeholders;

[TreeModule(Priority = 1)]
public sealed class PlaceholderOptimizerRunner : IOptimizerRunner
{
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

        var telemetryReader = new PlaceholderTelemetryReader();
        var mapper = new PlaceholderEnvironmentMapper();
        var hw = telemetryReader.ReadHardwareProfile();
        var sample = telemetryReader.ReadTelemetry();
        var pulse = mapper.MapToEnvironmentPulse(hw, sample);

        var bestParams = seedParameters;
        double bestScore = double.NegativeInfinity;
        WorldStats? bestStats = null;

        for (int t = 0; t < safeTrials; t++)
        {
            var candidate = seedParameters with
            {
                RandomSeed = seedParameters.RandomSeed + t,
                BaseReactionRate = Math.Clamp(seedParameters.BaseReactionRate + (t * 0.03), 0.05, 0.95)
            };

            var sim = new PlaceholderWorldSimulation();
            sim.Initialize(candidate, chemistry);

            for (int step = 0; step < safeTicks; step++)
            {
                sim.Step(pulse);
            }

            var stats = sim.GetStats();
            bool conserved = stats.TotalMolecules == stats.ExpectedConservedMolecules;
            double score = (stats.ActiveOrganismCount * 10.0)
                         + (stats.DistinctSpeciesCount * 25.0)
                         + (conserved ? 100.0 : -1000.0);

            if (score > bestScore)
            {
                bestScore = score;
                bestParams = candidate;
                bestStats = stats;
            }
        }

        var finalStats = bestStats ?? new WorldStats(0, 0, 0, 0, 0, 0, 0, 0, 0, MoleculePool.Empty);
        return new OptimizationResult(
            BestParameters: bestParams,
            FitnessScore: bestScore,
            EvaluatedTrials: safeTrials,
            TotalTicksSimulated: safeTrials * safeTicks,
            FinalStats: finalStats,
            Summary: $"Evaluated {safeTrials} trial(s) x {safeTicks} ticks; best fitness={bestScore:F2}, organisms={finalStats.ActiveOrganismCount}, conserved={finalStats.TotalMolecules == finalStats.ExpectedConservedMolecules}.");
    }
}
