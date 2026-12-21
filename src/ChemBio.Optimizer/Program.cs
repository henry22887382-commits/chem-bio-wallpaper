using ChemBio.Core;
using ChemBio.Core.Contracts;
using ChemBio.Core.Placeholders;

namespace ChemBio.Optimizer;

internal static class Program
{
    private static int Main(string[] args)
    {
        bool smoke = args.Any(a => string.Equals(a, "--smoke", StringComparison.OrdinalIgnoreCase));

        var chemistry = ModuleResolver.Resolve<IChemistryRules, PlaceholderChemistryRules>(typeof(Program).Assembly);
        var optimizer = ModuleResolver.Resolve<IOptimizerRunner, PlaceholderOptimizerRunner>(typeof(Program).Assembly);

        var seed = new SimulationParameters();
        int trials = smoke ? 3 : 8;
        int ticksPerTrial = smoke ? 12 : 40;

        var result = optimizer.RunOptimization(seed, chemistry, trials, ticksPerTrial);
        var stats = result.FinalStats;
        bool conserved = stats.TotalMolecules == stats.ExpectedConservedMolecules;

        Console.WriteLine(
            $"[Optimizer {(smoke ? "--smoke" : "run")}] Trials={result.EvaluatedTrials}, Ticks={result.TotalTicksSimulated}, " +
            $"Fitness={result.FitnessScore:F2}, Molecules={stats.TotalMolecules}/{stats.ExpectedConservedMolecules}, " +
            $"Macromolecules={stats.TotalMacromolecules}, Organs={stats.TotalOrgans}, Organisms={stats.ActiveOrganismCount}, Conserved={conserved}");
        Console.WriteLine(result.Summary);

        return conserved && result.EvaluatedTrials == trials ? 0 : 1;
    }
}
