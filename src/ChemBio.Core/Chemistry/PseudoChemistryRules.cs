using System.Collections.Concurrent;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.Chemistry;

/// <summary>
/// Four-layer pseudo-chemistry rules implementation:
/// 1) 8 functional molecule categories &amp; symmetric 8x8 interaction table,
/// 2) 2D n x m macromolecule topology analysis with strict molecule and energy conservation,
/// 3) catalog-free coupled organ pipeline assembly and validation,
/// 4) bounded mutation legality checks.
/// </summary>
[TreeModule(Priority = 10)]
public sealed class PseudoChemistryRules : IChemistryRules
{
    // Cut fragments can be a single row or column, but never a single molecule.
    private const int MinMutationDimension = 1;
    private const int MinMacromoleculeSize = 2;
    internal const int MaxMutationDimension = 6;
    private const int MaxCacheEntries = 65_536;
    // No structural minimum thresholds; the names stay for existing references.
    internal const double MinMatrixStability = 0.0;
    internal const double MinOrganMeanStability = 0.0;
    internal const double MinPipelineCoupling = 0.0;

    private readonly ConcurrentDictionary<string, EvaluatedMacromoleculeData> _evaluationCache = new(StringComparer.Ordinal);
    private readonly double _bondScale;
    private readonly double _activationScale;

    public PseudoChemistryRules()
        : this(1.0, 1.0)
    {
    }

    /// <param name="bondScale">How firm a bond is.</param>
    /// <param name="activationScale">How hard a reaction is to start.</param>
    public PseudoChemistryRules(double bondScale = 1.0, double activationScale = 1.0)
    {
        _bondScale = SanitizeScale(bondScale);
        _activationScale = SanitizeScale(activationScale);
    }

    /// <summary>Rules running with the given scales; returns this instance when they already match.</summary>
    public PseudoChemistryRules WithScales(double bondScale, double activationScale) =>
        SanitizeScale(bondScale) == _bondScale && SanitizeScale(activationScale) == _activationScale
            ? this
            : new PseudoChemistryRules(bondScale, activationScale);

    // NaN or infinity falls back to the default; a negative scale means zero.
    private static double SanitizeScale(double scale) =>
        double.IsFinite(scale) ? Math.Max(0.0, scale) : 1.0;

    public IReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> MoleculeDefinitions =>
        MoleculeBiochemistryTable.Definitions;

    public MoleculeInteraction GetInteraction(FunctionalMoleculeKind a, FunctionalMoleculeKind b) =>
        MoleculeBiochemistryTable.GetInteraction(a, b);

    public MacromoleculeProfile EvaluateMacromolecule(MacromoleculeMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        return EvaluateInternal(matrix).Profile;
    }

    public OrganBlueprint AssembleOrgan(string organId, IReadOnlyList<MacromoleculeMatrix> matrices)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(organId);
        ArgumentNullException.ThrowIfNull(matrices);

        if (matrices.Count == 0)
        {
            return new OrganBlueprint(
                organId,
                Label: "Empty-Unbound-Pipeline",
                Macromolecules: Array.Empty<MacromoleculeMatrix>(),
                Capabilities: default,
                NetReactions: Array.Empty<ReactionEquation>());
        }

        var copiedMatrices = new MacromoleculeMatrix[matrices.Count];
        var evaluated = new List<EvaluatedMacromoleculeData>(matrices.Count);
        var netReactions = new List<ReactionEquation>();

        double containmentSum = 0.0;
        double exchangeSum = 0.0;
        double energyGenSum = 0.0;
        double biosynthesisSum = 0.0;
        double replicationSum = 0.0;
        double motilitySum = 0.0;
        double hydrolysisSum = 0.0;
        int validCount = 0;

        for (int i = 0; i < matrices.Count; i++)
        {
            var matrix = matrices[i] ?? throw new ArgumentException($"Matrix at index {i} cannot be null.", nameof(matrices));
            copiedMatrices[i] = matrix;

            var data = EvaluateInternal(matrix);
            evaluated.Add(data);
            netReactions.AddRange(data.Profile.Reactions);

            if (data.Profile.SynthesisCost.TotalCount == 0)
            {
                continue;
            }

            validCount++;
            var (containment, exchange, energyGen, biosynthesis, replication, motility, hydrolysis) =
                ComputeMatrixCapabilities(data);

            containmentSum += containment;
            exchangeSum += exchange;
            energyGenSum += energyGen;
            biosynthesisSum += biosynthesis;
            replicationSum += replication;
            motilitySum += motility;
            hydrolysisSum += hydrolysis;
        }

        double couplingScore = validCount == 0 ? 0.0 : ComputeOrganPipelineCoupling(evaluated);
        double denom = Math.Max(1, validCount);

        var capabilities = new OrganCapabilityProfile(
            Containment: ClampUnit(containmentSum / denom),
            SelectiveExchange: ClampUnit(exchangeSum / denom),
            EnergyGeneration: ClampUnit(energyGenSum / denom),
            Biosynthesis: ClampUnit(biosynthesisSum / denom),
            ReplicationThroughput: ClampUnit(replicationSum / denom),
            MotilityDrive: ClampUnit(motilitySum / denom),
            ExternalHydrolysis: ClampUnit(hydrolysisSum / denom),
            PipelineCouplingScore: couplingScore);

        string label = BuildDynamicCapabilityLabel(capabilities);

        return new OrganBlueprint(
            organId,
            label,
            Array.AsReadOnly(copiedMatrices),
            capabilities,
            netReactions.AsReadOnly());
    }

    public bool ValidateOrganCoupling(OrganBlueprint organ, out string? reason)
    {
        ArgumentNullException.ThrowIfNull(organ);

        if (organ.Macromolecules is null || organ.Macromolecules.Count == 0)
        {
            reason = "Organ must contain at least one macromolecule matrix.";
            return false;
        }

        if (organ.NetReactions is null || organ.NetReactions.Count == 0)
        {
            reason = "Organ produces no reaction equations.";
            return false;
        }

        double stabilitySum = 0.0;
        for (int i = 0; i < organ.Macromolecules.Count; i++)
        {
            var matrix = organ.Macromolecules[i];
            if (matrix is null)
            {
                reason = $"Organ matrix at index {i} is null.";
                return false;
            }

            var profile = EvaluateInternal(matrix).Profile;
            if (profile.SynthesisCost.TotalCount == 0)
            {
                reason = $"Organ matrix at index {i} is completely empty.";
                return false;
            }

            if (profile.Stability < MinMatrixStability)
            {
                reason = $"Organ matrix at index {i} undergoes repulsive dissociation (Stability={profile.Stability:F2} < {MinMatrixStability:F2}).";
                return false;
            }

            stabilitySum += profile.Stability;
        }

        double meanStability = stabilitySum / organ.Macromolecules.Count;
        if (meanStability < MinOrganMeanStability)
        {
            reason = $"Organ mean stability ({meanStability:F2}) is below minimum threshold ({MinOrganMeanStability:F2}).";
            return false;
        }

        if (!double.IsFinite(organ.Capabilities.PipelineCouplingScore) ||
            organ.Capabilities.PipelineCouplingScore < MinPipelineCoupling)
        {
            reason = $"Pipeline coupling score ({organ.Capabilities.PipelineCouplingScore:F2}) is too low for sustained reaction flux.";
            return false;
        }

        reason = null;
        return true;
    }

    public bool IsValidMutation(MacromoleculeMatrix source, MacromoleculeMatrix candidate, out string? reason)
    {
        ArgumentNullException.ThrowIfNull(source);
        ArgumentNullException.ThrowIfNull(candidate);

        if (candidate.Rows < MinMutationDimension || candidate.Rows > MaxMutationDimension ||
            candidate.Columns < MinMutationDimension || candidate.Columns > MaxMutationDimension)
        {
            reason = $"Candidate matrix dimensions ({candidate.Rows}x{candidate.Columns}) must stay within {MinMutationDimension}..{MaxMutationDimension}.";
            return false;
        }

        for (int i = 0; i < candidate.Cells.Length; i++)
        {
            byte value = (byte)candidate.Cells[i];
            if (value > MoleculeBiochemistryTable.FunctionalCategoryCount)
            {
                reason = $"Candidate matrix contains invalid or non-functional molecule value {value} at cell {i}. Mutations only allow functional categories (0..{MoleculeBiochemistryTable.FunctionalCategoryCount}).";
                return false;
            }
        }

        var profile = EvaluateInternal(candidate).Profile;
        if (profile.SynthesisCost.TotalCount < MinMacromoleculeSize)
        {
            reason = "Candidate matrix needs at least two molecules.";
            return false;
        }

        if (profile.Stability < MinMatrixStability)
        {
            reason = $"Candidate matrix falls below minimum chemical bonding stability ({profile.Stability:F2} < {MinMatrixStability:F2}).";
            return false;
        }

        reason = null;
        return true;
    }

    private EvaluatedMacromoleculeData EvaluateInternal(MacromoleculeMatrix matrix)
    {
        string signature = matrix.ComputeSignature();
        if (_evaluationCache.TryGetValue(signature, out var cached))
        {
            return cached;
        }

        var computed = MacromoleculeTopologyAnalyzer.Analyze(matrix, _bondScale, _activationScale);
        if (_evaluationCache.Count < MaxCacheEntries)
        {
            return _evaluationCache.GetOrAdd(signature, computed);
        }

        return computed;
    }

    private static (
        double Containment,
        double SelectiveExchange,
        double EnergyGeneration,
        double Biosynthesis,
        double ReplicationThroughput,
        double MotilityDrive,
        double ExternalHydrolysis) ComputeMatrixCapabilities(EvaluatedMacromoleculeData data)
    {
        var profile = data.Profile;
        var topology = data.Topology;
        double bonds = Math.Max(1.0, topology.BondCount);

        // Each capability is the coupling strength per bond of the bonds that perform it.
        double containment = profile.Stability * (1.0 - profile.Permeability);

        double selectiveExchange = 0.0;
        if (profile.GatePermeability is { Length: > 0 } gate)
        {
            for (int i = 0; i < gate.Length; i++)
            {
                selectiveExchange += gate[i];
            }

            selectiveExchange /= gate.Length;
        }

        double energyGeneration = (topology.RedoxCoupleStrength + topology.EnergyTransferStrength) / bonds;
        double biosynthesis = topology.ActiveSiteStrength / bonds;
        double replicationThroughput = topology.TemplatePairingStrength / bonds;
        double motilityDrive = topology.PolarityGradient;
        double externalHydrolysis = topology.CleavageStressStrength / bonds;

        return (
            ClampUnit(containment),
            ClampUnit(selectiveExchange),
            ClampUnit(energyGeneration),
            ClampUnit(biosynthesis),
            ClampUnit(replicationThroughput),
            ClampUnit(motilityDrive),
            ClampUnit(externalHydrolysis));
    }

    private static double ComputeOrganPipelineCoupling(IReadOnlyList<EvaluatedMacromoleculeData> evaluated)
    {
        if (evaluated.Count == 1)
        {
            return ComputeSingleMatrixSelfCoupling(evaluated[0].Profile);
        }

        double sequentialSum = 0.0;
        int pairs = evaluated.Count - 1;
        for (int i = 0; i < pairs; i++)
        {
            sequentialSum += ComputeDirectedPipelineCoupling(evaluated[i].Profile, evaluated[i + 1].Profile);
        }

        return ClampUnit(sequentialSum / pairs);
    }

    private static double ComputeSingleMatrixSelfCoupling(MacromoleculeProfile profile)
    {
        return ComputeDirectedPipelineCoupling(profile, profile);
    }

    private static double ComputeDirectedPipelineCoupling(MacromoleculeProfile upstream, MacromoleculeProfile downstream)
    {
        var outReactions = upstream.Reactions;
        var inReactions = downstream.Reactions;
        if (outReactions.Count == 0 || inReactions.Count == 0)
        {
            return 0.0;
        }

        double scoreSum = 0.0;
        int totalPairs = outReactions.Count * inReactions.Count;

        for (int i = 0; i < outReactions.Count; i++)
        {
            for (int j = 0; j < inReactions.Count; j++)
            {
                scoreSum += ScoreReactionHandoff(outReactions[i], inReactions[j]);
            }
        }

        return ClampUnit(scoreSum / totalPairs);
    }

    // Share of the downstream reaction's input molecules that the upstream reaction puts out.
    private static double ScoreReactionHandoff(ReactionEquation upstream, ReactionEquation downstream)
    {
        int supplied = 0;
        for (int i = 1; i <= MoleculeBiochemistryTable.CategoryCount; i++)
        {
            var kind = (FunctionalMoleculeKind)i;
            supplied += Math.Min(upstream.Outputs.GetCount(kind), downstream.Inputs.GetCount(kind));
        }

        return (double)supplied / downstream.Inputs.TotalCount;
    }

    private static string BuildDynamicCapabilityLabel(OrganCapabilityProfile cap)
    {
        ReadOnlySpan<(string Axis, double Score)> axes =
        [
            ("Seal", cap.Containment),
            ("Exchange", cap.SelectiveExchange),
            ("Energetic", cap.EnergyGeneration),
            ("Catalytic", cap.Biosynthesis),
            ("Template", cap.ReplicationThroughput),
            ("GradientFlux", cap.MotilityDrive),
            ("Hydrolytic", cap.ExternalHydrolysis)
        ];

        var ranked = new List<(string Axis, double Score)>(axes.Length);
        for (int i = 0; i < axes.Length; i++)
        {
            if (axes[i].Score >= 0.28)
            {
                ranked.Add(axes[i]);
            }
        }

        ranked.Sort(static (a, b) =>
        {
            int cmp = b.Score.CompareTo(a.Score);
            return cmp != 0 ? cmp : string.CompareOrdinal(a.Axis, b.Axis);
        });

        string couplingTag = cap.PipelineCouplingScore >= 0.65 ? "Coupled"
            : cap.PipelineCouplingScore >= 0.35 ? "Linked"
            : "Loose";

        if (ranked.Count == 0)
        {
            return $"Minimal-{couplingTag}";
        }

        int take = Math.Min(3, ranked.Count);
        var parts = new string[take + 1];
        for (int i = 0; i < take; i++)
        {
            parts[i] = ranked[i].Axis;
        }

        parts[take] = couplingTag;
        return string.Join('-', parts);
    }

    /// <summary>
    /// Smooth diminishing-returns saturation curve x / (x + k) mapped to [0, 1).
    /// Returns 0 for non-positive or non-finite inputs.
    /// </summary>
    internal static double SmoothSaturate(double value, double halfSaturation)
    {
        if (!double.IsFinite(value) || value <= 0.0)
        {
            return 0.0;
        }

        return value / (value + halfSaturation);
    }

    private static double ClampUnit(double value) =>
        double.IsFinite(value) ? Math.Clamp(value, 0.0, 1.0) : 0.0;
}
