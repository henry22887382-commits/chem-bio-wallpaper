using ChemBio.Core.Contracts;

namespace ChemBio.Core.Placeholders;

[TreeModule(Priority = 1)]
public sealed class PlaceholderChemistryRules : IChemistryRules
{
    private readonly IReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> _definitions;

    public PlaceholderChemistryRules()
    {
        _definitions = new Dictionary<FunctionalMoleculeKind, FunctionalMoleculeDef>
        {
            [FunctionalMoleculeKind.AmphiphilicBarrier] = new(
                FunctionalMoleculeKind.AmphiphilicBarrier, "AB", "雙親隔室脂類",
                Polarity: -0.65, ChargeBias: 0.05, BondValence: 4, BaseEnergyContent: 1.2, DegradationSensitivity: 0.15),
            [FunctionalMoleculeKind.CatalyticResidue] = new(
                FunctionalMoleculeKind.CatalyticResidue, "CR", "催化活性殘基",
                Polarity: 0.45, ChargeBias: 0.35, BondValence: 4, BaseEnergyContent: 1.0, DegradationSensitivity: 0.25),
            [FunctionalMoleculeKind.EnergyCarrier] = new(
                FunctionalMoleculeKind.EnergyCarrier, "EC", "高能鍵載體",
                Polarity: 0.70, ChargeBias: -0.45, BondValence: 3, BaseEnergyContent: 3.4, DegradationSensitivity: 0.55),
            [FunctionalMoleculeKind.TemplateMonomer] = new(
                FunctionalMoleculeKind.TemplateMonomer, "TM", "互補模板單體",
                Polarity: 0.35, ChargeBias: -0.15, BondValence: 3, BaseEnergyContent: 1.5, DegradationSensitivity: 0.30),
            [FunctionalMoleculeKind.RedoxMediator] = new(
                FunctionalMoleculeKind.RedoxMediator, "RM", "氧化還原載體",
                Polarity: 0.15, ChargeBias: 0.65, BondValence: 3, BaseEnergyContent: 2.1, DegradationSensitivity: 0.35),
            [FunctionalMoleculeKind.AllostericLigand] = new(
                FunctionalMoleculeKind.AllostericLigand, "AL", "異位調節分子",
                Polarity: 0.25, ChargeBias: 0.10, BondValence: 2, BaseEnergyContent: 1.3, DegradationSensitivity: 0.40),
            [FunctionalMoleculeKind.TransmembraneCarrier] = new(
                FunctionalMoleculeKind.TransmembraneCarrier, "TC", "跨膜運輸載體",
                Polarity: -0.10, ChargeBias: 0.20, BondValence: 4, BaseEnergyContent: 1.6, DegradationSensitivity: 0.22),
            [FunctionalMoleculeKind.HydrolyticCleaver] = new(
                FunctionalMoleculeKind.HydrolyticCleaver, "HC", "水解斷鍵基團",
                Polarity: 0.80, ChargeBias: -0.60, BondValence: 2, BaseEnergyContent: 1.8, DegradationSensitivity: 0.45),
            [FunctionalMoleculeKind.DamagedMolecule] = new(
                FunctionalMoleculeKind.DamagedMolecule, "DM", "受損廢物分子",
                Polarity: 0.05, ChargeBias: 0.0, BondValence: 0, BaseEnergyContent: 0.0, DegradationSensitivity: 0.0),
            [FunctionalMoleculeKind.SpentEnergyCarrier] = new(
                FunctionalMoleculeKind.SpentEnergyCarrier, "SEC", "失活能量載體",
                Polarity: 0.55, ChargeBias: -0.20, BondValence: 2, BaseEnergyContent: 0.4, DegradationSensitivity: 0.10)
        };
    }

    public IReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> MoleculeDefinitions => _definitions;

    public MoleculeInteraction GetInteraction(FunctionalMoleculeKind a, FunctionalMoleculeKind b)
    {
        if (a == FunctionalMoleculeKind.None || b == FunctionalMoleculeKind.None)
        {
            return new MoleculeInteraction(a, b, 0.0, CouplingMode.None, 0.0, 0.0);
        }

        var (x, y) = (byte)a <= (byte)b ? (a, b) : (b, a);

        return (x, y) switch
        {
            (FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.AmphiphilicBarrier) =>
                new(a, b, 0.92, CouplingMode.StructuralSeal, 0.90, 0.05),
            (FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.TransmembraneCarrier) =>
                new(a, b, 0.84, CouplingMode.StructuralSeal, 0.78, 0.12),
            (FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.EnergyCarrier) =>
                new(a, b, 0.78, CouplingMode.EnergyTransfer, 0.86, 0.35),
            (FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.TemplateMonomer) =>
                new(a, b, 0.74, CouplingMode.ActiveSite, 0.80, 0.32),
            (FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.RedoxMediator) =>
                new(a, b, 0.76, CouplingMode.RedoxCouple, 0.82, 0.30),
            (FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.RedoxMediator) =>
                new(a, b, 0.81, CouplingMode.RedoxCouple, 0.88, 0.28),
            (FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.TransmembraneCarrier) =>
                new(a, b, 0.72, CouplingMode.EnergyTransfer, 0.75, 0.22),
            (FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.TemplateMonomer) =>
                new(a, b, 0.85, CouplingMode.TemplatePairing, 0.88, 0.24),
            (FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.AllostericLigand) =>
                new(a, b, 0.68, CouplingMode.RegulatoryGate, 0.74, 0.20),
            (FunctionalMoleculeKind.HydrolyticCleaver, FunctionalMoleculeKind.AmphiphilicBarrier) =>
                new(a, b, 0.32, CouplingMode.CleavageStress, 0.65, 0.15),
            (FunctionalMoleculeKind.HydrolyticCleaver, FunctionalMoleculeKind.CatalyticResidue) =>
                new(a, b, 0.58, CouplingMode.ActiveSite, 0.70, 0.26),
            _ => ComputeDefaultInteraction(a, b)
        };
    }

    public MacromoleculeProfile EvaluateMacromolecule(MacromoleculeMatrix matrix)
    {
        ArgumentNullException.ThrowIfNull(matrix);

        var cost = matrix.GetMoleculeCost();
        int nonEmptyCount = cost.TotalCount;
        if (nonEmptyCount == 0)
        {
            return new MacromoleculeProfile(
                matrix.ComputeSignature(),
                MoleculePool.Empty,
                0.0,
                1.0,
                [],
                new ColorMotif(0, 0, 0, 0.1, 1, 0, PatternMode.IrregularPatch));
        }

        double affinitySum = 0.0;
        int bondCount = 0;
        int perimeterOccupied = 0;
        int perimeterSealed = 0;
        int transitions = 0;

        int activeSites = 0;
        int energyTransfers = 0;
        int templatePairs = 0;
        int redoxCouples = 0;
        int regulatoryGates = 0;
        int cleavageContacts = 0;
        int transportContacts = 0;

        for (int r = 0; r < matrix.Rows; r++)
        {
            for (int c = 0; c < matrix.Columns; c++)
            {
                var cell = matrix.GetCell(r, c);
                if (cell == FunctionalMoleculeKind.None)
                {
                    continue;
                }

                bool isPerimeter = r == 0 || r == matrix.Rows - 1 || c == 0 || c == matrix.Columns - 1;
                if (isPerimeter)
                {
                    perimeterOccupied++;
                    if (cell is FunctionalMoleculeKind.AmphiphilicBarrier or FunctionalMoleculeKind.TransmembraneCarrier)
                    {
                        perimeterSealed++;
                    }

                    if (cell == FunctionalMoleculeKind.TransmembraneCarrier)
                    {
                        transportContacts++;
                    }
                }

                if (c + 1 < matrix.Columns)
                {
                    var right = matrix.GetCell(r, c + 1);
                    if (right != cell) transitions++;
                    AccumulateNeighbor(cell, right);
                }

                if (r + 1 < matrix.Rows)
                {
                    var down = matrix.GetCell(r + 1, c);
                    if (down != cell) transitions++;
                    AccumulateNeighbor(cell, down);
                }
            }
        }

        void AccumulateNeighbor(FunctionalMoleculeKind u, FunctionalMoleculeKind v)
        {
            if (u == FunctionalMoleculeKind.None || v == FunctionalMoleculeKind.None) return;

            var inter = GetInteraction(u, v);
            affinitySum += inter.BondAffinity;
            bondCount++;

            switch (inter.CouplingMode)
            {
                case CouplingMode.ActiveSite: activeSites++; break;
                case CouplingMode.EnergyTransfer: energyTransfers++; break;
                case CouplingMode.TemplatePairing: templatePairs++; break;
                case CouplingMode.RedoxCouple: redoxCouples++; break;
                case CouplingMode.RegulatoryGate: regulatoryGates++; break;
                case CouplingMode.CleavageStress: cleavageContacts++; break;
                case CouplingMode.StructuralSeal when
                    u == FunctionalMoleculeKind.TransmembraneCarrier || v == FunctionalMoleculeKind.TransmembraneCarrier:
                    transportContacts++;
                    break;
            }
        }

        double meanAffinity = bondCount > 0 ? affinitySum / bondCount : 0.25;
        double perimeterSealRatio = perimeterOccupied > 0 ? (double)perimeterSealed / perimeterOccupied : 0.0;
        double cleavagePenalty = Math.Min(0.45, cleavageContacts * 0.06);
        double stability = Math.Clamp(0.25 + (meanAffinity * 0.55) + (perimeterSealRatio * 0.30) - cleavagePenalty, 0.05, 0.99);
        double permeability = Math.Clamp(0.60 - (perimeterSealRatio * 0.45) + (transportContacts * 0.08), 0.05, 0.98);

        var reactions = new List<ReactionEquation>();

        if (redoxCouples > 0 || cost.RedoxMediator > 0)
        {
            var inputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.RedoxMediator, 1).WithCount(FunctionalMoleculeKind.AllostericLigand, 1);
            var outputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.EnergyCarrier, 1).WithCount(FunctionalMoleculeKind.RedoxMediator, 1);
            reactions.Add(new ReactionEquation(
                inputs,
                outputs,
                EnergyDelta: 1.8 + redoxCouples * 0.4,
                BaseRate: 0.22 + redoxCouples * 0.05,
                ActivationThreshold: Math.Max(0.15, 0.55 - activeSites * 0.07)));
        }

        if (activeSites > 0 || energyTransfers > 0)
        {
            var inputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.EnergyCarrier, 1).WithCount(FunctionalMoleculeKind.CatalyticResidue, 1);
            var outputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.AmphiphilicBarrier, 1).WithCount(FunctionalMoleculeKind.CatalyticResidue, 1);
            reactions.Add(new ReactionEquation(
                inputs,
                outputs,
                EnergyDelta: -0.6,
                BaseRate: 0.18 + (activeSites + energyTransfers) * 0.04,
                ActivationThreshold: Math.Max(0.10, 0.50 - regulatoryGates * 0.05)));
        }

        if (templatePairs > 0 || cost.TemplateMonomer >= 2)
        {
            var inputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.EnergyCarrier, 1).WithCount(FunctionalMoleculeKind.AllostericLigand, 1);
            var outputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.TemplateMonomer, 1).WithCount(FunctionalMoleculeKind.CatalyticResidue, 1);
            reactions.Add(new ReactionEquation(
                inputs,
                outputs,
                EnergyDelta: -0.8,
                BaseRate: 0.14 + templatePairs * 0.05,
                ActivationThreshold: Math.Max(0.15, 0.62 - activeSites * 0.06)));
        }

        if (cleavageContacts > 0 || cost.HydrolyticCleaver > 0)
        {
            var inputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.HydrolyticCleaver, 1).WithCount(FunctionalMoleculeKind.AmphiphilicBarrier, 1);
            var outputs = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.HydrolyticCleaver, 1).WithCount(FunctionalMoleculeKind.AllostericLigand, 1);
            reactions.Add(new ReactionEquation(
                inputs,
                outputs,
                EnergyDelta: 1.1 + cleavageContacts * 0.25,
                BaseRate: 0.16 + cleavageContacts * 0.04,
                ActivationThreshold: 0.35));
        }

        if (reactions.Count == 0)
        {
            var dominant = cost.GetDominantKind();
            var fallbackIn = MoleculePool.Empty.WithCount(dominant, 1);
            var fallbackOut = MoleculePool.Empty.WithCount(FunctionalMoleculeKind.AllostericLigand, 1);
            reactions.Add(new ReactionEquation(fallbackIn, fallbackOut, 0.2, 0.10, 0.45));
        }

        var motif = ComputeVisualMotif(matrix, cost, transitions, perimeterSealRatio, stability);
        double[]? gatePermeability = null;
        bool hasActiveTransportDrive = false;
        if (cost.TransmembraneCarrier > 0)
        {
            gatePermeability = new double[10];
            for (int k = 0; k < 10; k++)
            {
                gatePermeability[k] = 0.0;
            }

            int[] dr = [-1, 1, 0, 0];
            int[] dc = [0, 0, -1, 1];
            for (int r = 0; r < matrix.Rows; r++)
            {
                for (int c = 0; c < matrix.Columns; c++)
                {
                    if (matrix.GetCell(r, c) != FunctionalMoleculeKind.TransmembraneCarrier) continue;
                    for (int d = 0; d < 4; d++)
                    {
                        int nr = r + dr[d];
                        int nc = c + dc[d];
                        if ((uint)nr >= (uint)matrix.Rows || (uint)nc >= (uint)matrix.Columns) continue;
                        var neighbor = matrix.GetCell(nr, nc);
                        if (neighbor == FunctionalMoleculeKind.None) continue;
                        gatePermeability[(int)neighbor - 1] += 1.0;
                        if (neighbor == FunctionalMoleculeKind.EnergyCarrier)
                        {
                            hasActiveTransportDrive = true;
                        }
                    }
                }
            }

            for (int k = 0; k < 10; k++)
            {
                gatePermeability[k] = Math.Clamp(gatePermeability[k] / Math.Max(1.0, cost.TransmembraneCarrier * 2.0), 0.0, 1.0);
            }
        }

        double denom = Math.Max(1.0, nonEmptyCount);
        return new MacromoleculeProfile(
            matrix.ComputeSignature(),
            cost,
            stability,
            permeability,
            reactions,
            motif,
            GatePermeability: gatePermeability,
            HasCatalyticRole: cost.CatalyticResidue > 0 && (activeSites > 0 || energyTransfers > 0 || redoxCouples > 0 || regulatoryGates > 0),
            HasMembraneRole: cost.TransmembraneCarrier > 0,
            HasReplicationRole: cost.TemplateMonomer > 0,
            HasActiveTransportDrive: hasActiveTransportDrive,
            EcEfficiencyBonus: cost.EnergyCarrier / denom,
            EcErrorRateBonus: cost.EnergyCarrier / denom,
            AbProtectionFactor: cost.AmphiphilicBarrier / denom,
            HcDestructionFactor: cost.HydrolyticCleaver / denom,
            AlGateSensitivity: cost.AllostericLigand / denom);
    }

    public OrganBlueprint AssembleOrgan(string organId, IReadOnlyList<MacromoleculeMatrix> matrices)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(organId);
        ArgumentNullException.ThrowIfNull(matrices);

        var profiles = new List<MacromoleculeProfile>(matrices.Count);
        var netReactions = new List<ReactionEquation>();

        double containment = 0;
        double selectiveExchange = 0;
        double energyGen = 0;
        double biosynthesis = 0;
        double replication = 0;
        double motility = 0;
        double hydrolysis = 0;

        for (int i = 0; i < matrices.Count; i++)
        {
            var profile = EvaluateMacromolecule(matrices[i]);
            profiles.Add(profile);
            netReactions.AddRange(profile.Reactions);

            var cost = profile.SynthesisCost;
            double weight = Math.Max(1.0, cost.TotalCount);

            containment += profile.Stability * ((cost.AmphiphilicBarrier + 0.5) / weight);
            selectiveExchange += profile.Permeability * ((cost.TransmembraneCarrier + 0.3) / weight);
            energyGen += ((cost.RedoxMediator + cost.EnergyCarrier * 0.5) / weight) * (1.0 + profile.Stability * 0.5);
            biosynthesis += ((cost.CatalyticResidue + cost.AllostericLigand * 0.5) / weight);
            replication += ((cost.TemplateMonomer + cost.CatalyticResidue * 0.25) / weight);
            motility += ((cost.EnergyCarrier * 0.4 + cost.TransmembraneCarrier * 0.3) / weight);
            hydrolysis += ((cost.HydrolyticCleaver) / weight);
        }

        double couplingSum = 0.0;
        int pairs = Math.Max(1, profiles.Count - 1);
        for (int i = 0; i < profiles.Count - 1; i++)
        {
            couplingSum += ComputePipelineCoupling(profiles[i], profiles[i + 1]);
        }

        double couplingScore = profiles.Count <= 1
            ? 0.55
            : Math.Clamp(couplingSum / pairs, 0.1, 1.0);

        int count = Math.Max(1, profiles.Count);
        var capabilities = new OrganCapabilityProfile(
            Containment: Math.Clamp(containment / count, 0.0, 1.0),
            SelectiveExchange: Math.Clamp(selectiveExchange / count, 0.0, 1.0),
            EnergyGeneration: Math.Clamp(energyGen / count, 0.0, 1.0),
            Biosynthesis: Math.Clamp(biosynthesis / count, 0.0, 1.0),
            ReplicationThroughput: Math.Clamp(replication / count, 0.0, 1.0),
            MotilityDrive: Math.Clamp(motility / count, 0.0, 1.0),
            ExternalHydrolysis: Math.Clamp(hydrolysis / count, 0.0, 1.0),
            PipelineCouplingScore: couplingScore);

        string label = BuildDescriptivePipelineLabel(capabilities);

        return new OrganBlueprint(
            organId,
            label,
            matrices,
            capabilities,
            netReactions);
    }

    public bool ValidateOrganCoupling(OrganBlueprint organ, out string? reason)
    {
        ArgumentNullException.ThrowIfNull(organ);

        if (organ.Macromolecules.Count == 0)
        {
            reason = "Organ must contain at least one macromolecule matrix.";
            return false;
        }

        if (organ.Capabilities.PipelineCouplingScore <= 0.05)
        {
            reason = "Pipeline coupling score is too low for sustained reaction flux.";
            return false;
        }

        if (organ.NetReactions.Count == 0)
        {
            reason = "Organ produces no reaction equations.";
            return false;
        }

        reason = null;
        return true;
    }

    public bool IsValidMutation(MacromoleculeMatrix source, MacromoleculeMatrix candidate, out string? reason)
    {
        ArgumentNullException.ThrowIfNull(source);
        ArgumentNullException.ThrowIfNull(candidate);

        if (candidate.Rows > 12 || candidate.Columns > 12)
        {
            reason = "Candidate matrix exceeds maximum allowed dimensions (12x12).";
            return false;
        }

        if (candidate.GetMoleculeCost().TotalCount == 0)
        {
            reason = "Candidate matrix cannot be completely empty.";
            return false;
        }

        reason = null;
        return true;
    }

    private MoleculeInteraction ComputeDefaultInteraction(FunctionalMoleculeKind a, FunctionalMoleculeKind b)
    {
        var defA = _definitions[a];
        var defB = _definitions[b];

        double polarityMatch = 1.0 - Math.Abs(defA.Polarity - defB.Polarity) * 0.4;
        double chargeComp = 1.0 + Math.Max(0.0, -defA.ChargeBias * defB.ChargeBias) * 0.35;
        double affinity = Math.Clamp(0.45 * polarityMatch * chargeComp, 0.15, 0.85);
        return new MoleculeInteraction(a, b, affinity, CouplingMode.StructuralSeal, affinity * 0.8, 0.08);
    }

    private ColorMotif ComputeVisualMotif(
        MacromoleculeMatrix matrix,
        MoleculePool cost,
        int transitions,
        double perimeterSealRatio,
        double stability)
    {
        double weightedPolarity = 0;
        double weightedCharge = 0;
        int total = Math.Max(1, cost.TotalCount);

        for (int i = 1; i <= 10; i++)
        {
            var kind = (FunctionalMoleculeKind)i;
            int cnt = cost.GetCount(kind);
            if (cnt == 0) continue;
            var def = _definitions[kind];
            weightedPolarity += def.Polarity * cnt;
            weightedCharge += def.ChargeBias * cnt;
        }

        weightedPolarity /= total;
        weightedCharge /= total;

        double primaryHue = ((weightedPolarity + 1.0) * 145.0 + (weightedCharge + 1.0) * 35.0) % 360.0;
        double secondaryHue = (primaryHue + 65.0 + perimeterSealRatio * 90.0) % 360.0;
        double saturation = Math.Clamp(0.45 + stability * 0.45, 0.2, 0.95);
        double brightness = Math.Clamp(0.40 + (cost.EnergyCarrier / (double)total) * 0.50, 0.25, 0.95);

        int sym = 1;
        if (IsHorizontallySymmetric(matrix)) sym *= 2;
        if (IsVerticallySymmetric(matrix)) sym *= 2;

        double maxEdges = Math.Max(1.0, (matrix.Rows * (matrix.Columns - 1)) + ((matrix.Rows - 1) * matrix.Columns));
        double spatialFrequency = Math.Clamp(transitions / maxEdges, 0.0, 1.0);

        PatternMode mode = perimeterSealRatio > 0.65 ? PatternMode.SymmetricRing
            : sym >= 4 ? PatternMode.RadialCluster
            : spatialFrequency > 0.65 ? PatternMode.AlternatingLattice
            : Math.Abs(weightedPolarity) > 0.35 ? PatternMode.PolarGradient
            : PatternMode.ChainMotif;

        return new ColorMotif(primaryHue, secondaryHue, saturation, brightness, sym, spatialFrequency, mode);
    }

    private static bool IsHorizontallySymmetric(MacromoleculeMatrix m)
    {
        for (int r = 0; r < m.Rows; r++)
        {
            for (int c = 0; c < m.Columns / 2; c++)
            {
                if (m.GetCell(r, c) != m.GetCell(r, m.Columns - 1 - c)) return false;
            }
        }

        return true;
    }

    private static bool IsVerticallySymmetric(MacromoleculeMatrix m)
    {
        for (int r = 0; r < m.Rows / 2; r++)
        {
            for (int c = 0; c < m.Columns; c++)
            {
                if (m.GetCell(r, c) != m.GetCell(m.Rows - 1 - r, c)) return false;
            }
        }

        return true;
    }

    private static double ComputePipelineCoupling(MacromoleculeProfile upstream, MacromoleculeProfile downstream)
    {
        int matched = 0;
        int total = 0;

        foreach (var outRx in upstream.Reactions)
        {
            foreach (var inRx in downstream.Reactions)
            {
                total++;
                for (int i = 1; i <= 10; i++)
                {
                    var kind = (FunctionalMoleculeKind)i;
                    if (outRx.Outputs.GetCount(kind) > 0 && inRx.Inputs.GetCount(kind) > 0)
                    {
                        matched++;
                        break;
                    }
                }
            }
        }

        return total == 0 ? 0.35 : Math.Clamp(0.35 + (0.65 * matched / total), 0.1, 1.0);
    }

    private static string BuildDescriptivePipelineLabel(OrganCapabilityProfile cap)
    {
        var tags = new List<string>(3);
        if (cap.Containment >= 0.35) tags.Add("Compartment-Seal");
        if (cap.EnergyGeneration >= 0.35) tags.Add("Redox-Energetic");
        if (cap.Biosynthesis >= 0.30) tags.Add("Biosynthetic");
        if (cap.ReplicationThroughput >= 0.30) tags.Add("Template-Replicative");
        if (cap.SelectiveExchange >= 0.30) tags.Add("Transport-Gated");
        if (cap.ExternalHydrolysis >= 0.25) tags.Add("Hydrolytic");

        return tags.Count == 0
            ? "Minimal-Coupled-Pipeline"
            : string.Join('-', tags.Take(3));
    }
}
