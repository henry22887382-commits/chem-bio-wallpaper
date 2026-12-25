using System.Collections.ObjectModel;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.Chemistry;

internal sealed record TopologyMetrics(
    int BondCount,
    int TotalPossibleBonds,
    int Transitions,
    int SymmetryOrder,
    double SpatialFrequency,
    double PerimeterSealRatio,
    double PolarityGradient,
    double MeanAffinity,
    double MeanActivationLowering,
    int ActiveSiteCount,
    int EnergyTransferCount,
    int TemplatePairingCount,
    int RedoxCoupleCount,
    int RegulatoryGateCount,
    int CleavageStressCount,
    int TransportBridgeCount,
    int StructuralSealCount,
    double ActiveSiteStrength,
    double EnergyTransferStrength,
    double TemplatePairingStrength,
    double RedoxCoupleStrength,
    double RegulatoryGateStrength,
    double CleavageStressStrength,
    double StructuralSealStrength);

internal sealed record EvaluatedMacromoleculeData(
    MacromoleculeProfile Profile,
    TopologyMetrics Topology);

/// <summary>
/// Evaluates 2D n x m macromolecule matrix topology to derive physicochemical stability,
/// permeability, visual motifs, and thermodynamically constrained conserved reactions.
/// </summary>
internal static class MacromoleculeTopologyAnalyzer
{
    public const double MinDissipationLoss = 0.0;
    private const double EnergyTolerance = 1e-9;
    private const double InterfacePolarityMargin = 0.5;
    // Reference maximum covalent valence from MoleculeBiochemistryTable (AB/CR/TC = 4).
    private const double MaxBondValence = 4.0;

    public static EvaluatedMacromoleculeData Analyze(MacromoleculeMatrix matrix, double bondScale = 1.0, double activationScale = 1.0)
    {
        string signature = matrix.ComputeSignature();
        var cost = matrix.GetMoleculeCost();
        int nonEmptyCount = cost.TotalCount;

        if (nonEmptyCount == 0)
        {
            var emptyProfile = new MacromoleculeProfile(
                signature,
                MoleculePool.Empty,
                Stability: 0.0,
                Permeability: 1.0,
                Reactions: Array.Empty<ReactionEquation>(),
                VisualMotif: new ColorMotif(0.0, 0.0, 0.0, 0.1, 1, 0.0, PatternMode.IrregularPatch));

            var emptyTopology = new TopologyMetrics(
                0, ComputeTotalPossibleBonds(matrix.Rows, matrix.Columns), 0, 1, 0.0, 0.0, 0.0, 0.0, 0.0,
                0, 0, 0, 0, 0, 0, 0, 0,
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);

            return new EvaluatedMacromoleculeData(emptyProfile, emptyTopology);
        }

        int rows = matrix.Rows;
        int cols = matrix.Columns;
        int totalPossibleBonds = ComputeTotalPossibleBonds(rows, cols);

        int bondCount = 0;
        int transitions = 0;
        double affinitySum = 0.0;
        double activationLoweringSum = 0.0;

        int perimeterCells = 0;
        int perimeterOccupied = 0;
        double perimeterHydrophobicSeal = 0.0;
        double perimeterChannelWeight = 0.0;
        int interiorOccupied = 0;
        int transportBridgeCount = 0;

        var adjacentBondCounts = new int[MoleculeBiochemistryTable.CategoryCount + 1, MoleculeBiochemistryTable.CategoryCount + 1];
        double ecBondCouplingStrength = 0.0;

        int structuralSealCount = 0;
        int activeSiteCount = 0;
        int energyTransferCount = 0;
        int templatePairingCount = 0;
        int redoxCoupleCount = 0;
        int regulatoryGateCount = 0;
        int cleavageStressCount = 0;

        double structuralSealStrength = 0.0;
        double activeSiteStrength = 0.0;
        double energyTransferStrength = 0.0;
        double templatePairingStrength = 0.0;
        double redoxCoupleStrength = 0.0;
        double regulatoryGateStrength = 0.0;
        double cleavageStressStrength = 0.0;

        double rowWeightedPolaritySum = 0.0;
        double colWeightedPolaritySum = 0.0;
        double perimeterPolaritySum = 0.0;
        double interiorPolaritySum = 0.0;
        double totalPolaritySum = 0.0;
        double totalChargeSum = 0.0;
        double totalEnergySum = 0.0;

        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                bool isPerimeter = r == 0 || r == rows - 1 || c == 0 || c == cols - 1;
                if (isPerimeter)
                {
                    perimeterCells++;
                }

                var cell = matrix.GetCell(r, c);
                bool hasCell = cell != FunctionalMoleculeKind.None;

                if (c + 1 < cols)
                {
                    var right = matrix.GetCell(r, c + 1);
                    if (right != cell)
                    {
                        transitions++;
                    }

                    if (hasCell && right != FunctionalMoleculeKind.None)
                    {
                        AccumulateEdge(cell, right);
                    }
                }

                if (r + 1 < rows)
                {
                    var down = matrix.GetCell(r + 1, c);
                    if (down != cell)
                    {
                        transitions++;
                    }

                    if (hasCell && down != FunctionalMoleculeKind.None)
                    {
                        AccumulateEdge(cell, down);
                    }
                }

                if (!hasCell)
                {
                    continue;
                }

                var def = MoleculeBiochemistryTable.GetDefinition(cell);
                totalPolaritySum += def.Polarity;
                totalChargeSum += def.ChargeBias;
                totalEnergySum += def.BaseEnergyContent;

                double normR = rows > 1 ? ((2.0 * r) / (rows - 1)) - 1.0 : 0.0;
                double normC = cols > 1 ? ((2.0 * c) / (cols - 1)) - 1.0 : 0.0;
                rowWeightedPolaritySum += def.Polarity * normR;
                colWeightedPolaritySum += def.Polarity * normC;

                if (isPerimeter)
                {
                    perimeterOccupied++;
                    perimeterPolaritySum += def.Polarity;
                    double valenceRatio = def.BondValence / MaxBondValence;
                    double resilience = 1.0 - def.DegradationSensitivity;
                    if (def.Polarity < 0.0)
                    {
                        perimeterHydrophobicSeal += (-def.Polarity) * valenceRatio * resilience;
                        perimeterChannelWeight += (1.0 - Math.Abs(def.Polarity)) * valenceRatio * resilience;
                    }
                }
                else
                {
                    interiorOccupied++;
                    interiorPolaritySum += def.Polarity;
                }
            }
        }

        void AccumulateEdge(FunctionalMoleculeKind u, FunctionalMoleculeKind v)
        {
            var interaction = MoleculeBiochemistryTable.GetInteraction(u, v);
            bondCount++;
            affinitySum += interaction.BondAffinity;
            activationLoweringSum += interaction.ActivationLowering;

            int lo = Math.Min((int)u, (int)v);
            int hi = Math.Max((int)u, (int)v);
            adjacentBondCounts[lo, hi]++;

            if (interaction.CouplingMode != CouplingMode.None &&
                (u == FunctionalMoleculeKind.EnergyCarrier || v == FunctionalMoleculeKind.EnergyCarrier))
            {
                ecBondCouplingStrength += interaction.CouplingStrength;
            }

            switch (interaction.CouplingMode)
            {
                case CouplingMode.StructuralSeal:
                    structuralSealCount++;
                    structuralSealStrength += interaction.CouplingStrength;
                    break;
                case CouplingMode.ActiveSite:
                    activeSiteCount++;
                    activeSiteStrength += interaction.CouplingStrength;
                    break;
                case CouplingMode.EnergyTransfer:
                    energyTransferCount++;
                    energyTransferStrength += interaction.CouplingStrength;
                    break;
                case CouplingMode.TemplatePairing:
                    templatePairingCount++;
                    templatePairingStrength += interaction.CouplingStrength;
                    break;
                case CouplingMode.RedoxCouple:
                    redoxCoupleCount++;
                    redoxCoupleStrength += interaction.CouplingStrength;
                    break;
                case CouplingMode.RegulatoryGate:
                    regulatoryGateCount++;
                    regulatoryGateStrength += interaction.CouplingStrength;
                    break;
                case CouplingMode.CleavageStress:
                    cleavageStressCount++;
                    cleavageStressStrength += interaction.CouplingStrength;
                    break;
            }

            if (interaction.CouplingMode is not (CouplingMode.CleavageStress or CouplingMode.None) &&
                (IsCarrierInterface(MoleculeBiochemistryTable.GetDefinition(u)) ||
                 IsCarrierInterface(MoleculeBiochemistryTable.GetDefinition(v))))
            {
                transportBridgeCount++;
            }
        }

        int symmetryOrder = ComputeSymmetryOrder(matrix);
        double spatialFrequency = totalPossibleBonds > 0
            ? Math.Clamp((double)transitions / totalPossibleBonds, 0.0, 1.0)
            : 0.0;

        double meanAffinity = bondCount > 0 ? affinitySum / bondCount : 0.0;
        double meanActivationLowering = bondCount > 0 ? activationLoweringSum / bondCount : 0.0;
        double meanPolarity = totalPolaritySum / nonEmptyCount;
        double meanCharge = totalChargeSum / nonEmptyCount;
        double meanEnergy = totalEnergySum / nonEmptyCount;

        double perimeterSealRatio = perimeterOccupied > 0
            ? Math.Clamp((perimeterHydrophobicSeal + perimeterChannelWeight) / perimeterOccupied, 0.0, 1.0)
            : 0.0;
        double abSealRatio = perimeterOccupied > 0
            ? Math.Clamp(perimeterHydrophobicSeal / perimeterOccupied, 0.0, 1.0)
            : 0.0;
        double tcPerimeterRatio = perimeterOccupied > 0
            ? Math.Clamp(perimeterChannelWeight / perimeterOccupied, 0.0, 1.0)
            : 0.0;
        double occupancyRatio = (double)nonEmptyCount / (rows * cols);

        double radialGradient = (perimeterOccupied > 0 && interiorOccupied > 0)
            ? Math.Abs((interiorPolaritySum / interiorOccupied) - (perimeterPolaritySum / perimeterOccupied))
            : 0.0;
        double linearGradient = Math.Sqrt(
            Math.Pow(rowWeightedPolaritySum / nonEmptyCount, 2) +
            Math.Pow(colWeightedPolaritySum / nonEmptyCount, 2));
        double polarityGradient = Math.Clamp(Math.Sqrt((linearGradient * linearGradient) + (radialGradient * radialGradient)), 0.0, 1.0);

        // Stability: total bond energy relative to the activation difficulty of the molecules it holds.
        // Cut or damaged structures have fewer bonds; no separate penalty.
        double stability = PseudoChemistryRules.SmoothSaturate(
            bondScale * affinitySum,
            activationScale * nonEmptyCount);

        // Permeability: share of the perimeter that hydrophobic barrier molecules do not seal.
        double permeability = 1.0 - Math.Clamp(perimeterHydrophobicSeal / perimeterCells, 0.0, 1.0);

        var topology = new TopologyMetrics(
            bondCount,
            totalPossibleBonds,
            transitions,
            symmetryOrder,
            spatialFrequency,
            perimeterSealRatio,
            polarityGradient,
            meanAffinity,
            meanActivationLowering,
            activeSiteCount,
            energyTransferCount,
            templatePairingCount,
            redoxCoupleCount,
            regulatoryGateCount,
            cleavageStressCount,
            transportBridgeCount,
            structuralSealCount,
            activeSiteStrength,
            energyTransferStrength,
            templatePairingStrength,
            redoxCoupleStrength,
            regulatoryGateStrength,
            cleavageStressStrength,
            structuralSealStrength);

        var reactions = DeriveConservedReactions(adjacentBondCounts, topology, bondScale, activationScale);
        var (hasMembraneRole, hasActiveTransportDrive, gatePermeability, tcAlBonus, tcHcBonus) =
            AnalyzeTransmembraneGating(matrix, cost);

        var ecDef = MoleculeBiochemistryTable.GetDefinition(FunctionalMoleculeKind.EnergyCarrier);
        var abDef = MoleculeBiochemistryTable.GetDefinition(FunctionalMoleculeKind.AmphiphilicBarrier);

        bool hasCatalyticRole = cost.CatalyticResidue > 0 && reactions.Count > 0;
        bool hasReplicationRole = cost.TemplateMonomer > 0 && topology.TemplatePairingCount > 0;

        // EC dual positioning on macromolecules: derived strictly from actual adjacent EC bond coupling,
        // without spontaneously decaying into SEC.
        double ecSaturation = PseudoChemistryRules.SmoothSaturate(ecBondCouplingStrength, ecDef.BaseEnergyContent);
        double ecEfficiencyBonus = ecSaturation;
        double ecErrorRateBonus = ecDef.DegradationSensitivity * ecSaturation;

        // AB protection requires actual structural seal bonds, scaled by seal coupling strength and AB valence.
        double abProtectionFactor = cost.AmphiphilicBarrier > 0 && topology.StructuralSealStrength > 0.0
            ? PseudoChemistryRules.SmoothSaturate(
                topology.StructuralSealStrength + (perimeterSealRatio * topology.StructuralSealCount),
                abDef.BondValence)
            : 0.0;

        // Smooth saturation curves naturally converging in [0, 1) without artificial hard caps.
        double hcDestructionFactor = PseudoChemistryRules.SmoothSaturate(topology.CleavageStressStrength + tcHcBonus, 1.0);
        double alGateSensitivity = PseudoChemistryRules.SmoothSaturate(topology.RegulatoryGateStrength + tcAlBonus, 1.0);

        var motif = ComputeColorMotif(
            cost,
            nonEmptyCount,
            occupancyRatio,
            meanPolarity,
            meanCharge,
            meanEnergy,
            stability,
            topology);

        var profile = new MacromoleculeProfile(
            signature,
            cost,
            stability,
            permeability,
            reactions,
            motif,
            GatePermeability: gatePermeability,
            HasCatalyticRole: hasCatalyticRole,
            HasMembraneRole: hasMembraneRole,
            HasReplicationRole: hasReplicationRole,
            HasActiveTransportDrive: hasActiveTransportDrive,
            EcEfficiencyBonus: ecEfficiencyBonus,
            EcErrorRateBonus: ecErrorRateBonus,
            AbProtectionFactor: abProtectionFactor,
            HcDestructionFactor: hcDestructionFactor,
            AlGateSensitivity: alGateSensitivity);

        return new EvaluatedMacromoleculeData(profile, topology);
    }

    private static ReadOnlyCollection<ReactionEquation> DeriveConservedReactions(
        int[,] adjacentBondCounts,
        TopologyMetrics topology,
        double bondScale,
        double activationScale)
    {
        var reactions = new List<ReactionEquation>(10);

        int GetPairCount(FunctionalMoleculeKind a, FunctionalMoleculeKind b)
        {
            int lo = Math.Min((int)a, (int)b);
            int hi = Math.Max((int)a, (int)b);
            return adjacentBondCounts[lo, hi];
        }

        double GetPairStrength(FunctionalMoleculeKind a, FunctionalMoleculeKind b) =>
            GetPairCount(a, b) * MoleculeBiochemistryTable.GetInteraction(a, b).CouplingStrength;

        // One rule for every reaction a + b -> c + d:
        //   barrier   = bond energy holding the reactant pair, lowered by the structure's catalytic bonds
        //   delta     = (E_in - E_out) - barrier          (the barrier is released as heat)
        //   threshold = uphill energy gap + barrier
        //   rate      = coupling strength of the reactive bonds per bond in the structure
        void Derive(
            FunctionalMoleculeKind a,
            FunctionalMoleculeKind b,
            FunctionalMoleculeKind c,
            FunctionalMoleculeKind d,
            double reactiveStrength)
        {
            var inputs = MoleculePool.Empty.WithCount(a, 1).WithCount(b, 1);
            var outputs = MoleculePool.Empty.WithCount(c, 1).WithCount(d, 1);
            double gap = MoleculeBiochemistryTable.ComputePoolEnergy(inputs)
                - MoleculeBiochemistryTable.ComputePoolEnergy(outputs);
            double barrier = bondScale
                * MoleculeBiochemistryTable.GetInteraction(a, b).BondAffinity
                * (1.0 - topology.MeanActivationLowering);
            double threshold = activationScale * (Math.Max(0.0, -gap) + barrier);
            double rate = reactiveStrength / topology.BondCount;
            AddConservedReaction(reactions, inputs, outputs, gap - barrier, rate, threshold);
        }

        void DeriveIfAdjacent(
            FunctionalMoleculeKind a,
            FunctionalMoleculeKind b,
            FunctionalMoleculeKind c,
            FunctionalMoleculeKind d)
        {
            if (GetPairCount(a, b) > 0)
            {
                Derive(a, b, c, d, GetPairStrength(a, b));
            }
        }

        const FunctionalMoleculeKind AB = FunctionalMoleculeKind.AmphiphilicBarrier;
        const FunctionalMoleculeKind CR = FunctionalMoleculeKind.CatalyticResidue;
        const FunctionalMoleculeKind EC = FunctionalMoleculeKind.EnergyCarrier;
        const FunctionalMoleculeKind TM = FunctionalMoleculeKind.TemplateMonomer;
        const FunctionalMoleculeKind RM = FunctionalMoleculeKind.RedoxMediator;
        const FunctionalMoleculeKind AL = FunctionalMoleculeKind.AllostericLigand;
        const FunctionalMoleculeKind TC = FunctionalMoleculeKind.TransmembraneCarrier;
        const FunctionalMoleculeKind HC = FunctionalMoleculeKind.HydrolyticCleaver;
        const FunctionalMoleculeKind DM = FunctionalMoleculeKind.DamagedMolecule;
        const FunctionalMoleculeKind SEC = FunctionalMoleculeKind.SpentEnergyCarrier;

        // 1. Redox-coupled SEC recharging: SEC + RM -> EC + RM (endergonic; never a perpetual motion machine).
        // Derived only when RM is actually adjacent to a distinct reactive partner (CR/EC/SEC/AL/TC).
        if (GetPairCount(RM, CR) + GetPairCount(RM, EC) + GetPairCount(RM, SEC) + GetPairCount(RM, AL) + GetPairCount(RM, TC) > 0)
        {
            Derive(SEC, RM, EC, RM,
                GetPairStrength(RM, CR) + GetPairStrength(RM, EC) + GetPairStrength(RM, SEC) +
                GetPairStrength(RM, AL) + GetPairStrength(RM, TC));
        }

        // Every remaining reaction strictly requires its exact reactant pair (u, v) to be physically adjacent.
        DeriveIfAdjacent(CR, EC, AB, SEC); // 2a. EC-powered catalytic barrier synthesis
        DeriveIfAdjacent(CR, AL, AB, CR);  // 2b. EC-independent barrier synthesis
        DeriveIfAdjacent(RM, AL, TM, CR);  // 3a. EC-independent template monomer synthesis
        DeriveIfAdjacent(EC, AL, TM, SEC); // 3b. EC-accelerated template monomer synthesis
        DeriveIfAdjacent(AB, HC, DM, HC);  // 4a. Hydrolytic cleavage of barrier
        DeriveIfAdjacent(EC, HC, SEC, HC); // 4b. Hydrolytic discharge of energy carrier
        DeriveIfAdjacent(TC, AL, RM, TC);  // 5. Membrane-coupled redox priming
        DeriveIfAdjacent(TM, AL, AB, AL);  // 6. Allosterically gated structural conversion
        DeriveIfAdjacent(TM, HC, DM, HC);  // 7. Salvage cleavage of template monomer

        // No fallback unimolecular isomerization: single-species or uncoupled matrices return [].
        return reactions.AsReadOnly();
    }

    private static (
        bool HasMembraneRole,
        bool HasActiveTransportDrive,
        double[]? GatePermeability,
        double AlGateBonus,
        double HcDestructionBonus) AnalyzeTransmembraneGating(
        MacromoleculeMatrix matrix,
        MoleculePool cost)
    {
        if (cost.TransmembraneCarrier <= 0)
        {
            return (false, false, null, 0.0, 0.0);
        }

        var gate = new double[MoleculeBiochemistryTable.CategoryCount];
        bool hasActiveTransportDrive = false;
        double alGateBonus = 0.0;
        double hcDestructionBonus = 0.0;

        int rows = matrix.Rows;
        int cols = matrix.Columns;
        var visitedNeighbor = new bool[rows * cols];

        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                if (matrix.GetCell(r, c) != FunctionalMoleculeKind.TransmembraneCarrier)
                {
                    continue;
                }

                ApplyNeighborEffect(r - 1, c);
                ApplyNeighborEffect(r + 1, c);
                ApplyNeighborEffect(r, c - 1);
                ApplyNeighborEffect(r, c + 1);
            }
        }

        void ApplyNeighborEffect(int nr, int nc)
        {
            if ((uint)nr >= (uint)rows || (uint)nc >= (uint)cols)
            {
                return;
            }

            int idx = (nr * cols) + nc;
            if (visitedNeighbor[idx])
            {
                return;
            }

            var neighbor = matrix.GetCell(nr, nc);
            if (neighbor == FunctionalMoleculeKind.None)
            {
                return;
            }

            visitedNeighbor[idx] = true;

            var adjustment = MoleculeBiochemistryTable.GetGateAdjustment(neighbor);
            if (adjustment.EnablesActiveTransportDrive)
            {
                hasActiveTransportDrive = true;
            }

            alGateBonus += adjustment.AlGateSensitivityDelta;
            hcDestructionBonus += adjustment.HcDestructionDelta;
            adjustment.ApplyTo(gate);
        }

        for (int i = 0; i < gate.Length; i++)
        {
            gate[i] = Math.Clamp(gate[i], 0.0, 1.0);
        }

        return (true, hasActiveTransportDrive, gate, alGateBonus, hcDestructionBonus);
    }

    private static bool IsCarrierInterface(FunctionalMoleculeDef def) =>
        def.Polarity <= 0.0 &&
        def.BondValence >= MaxBondValence &&
        (1.0 - Math.Abs(def.Polarity)) > InterfacePolarityMargin;

    private static void AddConservedReaction(
        List<ReactionEquation> reactions,
        MoleculePool inputs,
        MoleculePool outputs,
        double energyDelta,
        double baseRate,
        double activationThreshold)
    {
        MoleculeBiochemistryTable.ValidateNonNegativePool(inputs, nameof(inputs));
        MoleculeBiochemistryTable.ValidateNonNegativePool(outputs, nameof(outputs));

        if (inputs.TotalCount <= 0 || inputs.TotalCount != outputs.TotalCount || inputs == outputs)
        {
            throw new InvalidOperationException(
                $"Reaction violates molecule conservation: Inputs={inputs.TotalCount}, Outputs={outputs.TotalCount}, Identical={inputs == outputs}.");
        }

        double eIn = MoleculeBiochemistryTable.ComputePoolEnergy(inputs);
        double eOut = MoleculeBiochemistryTable.ComputePoolEnergy(outputs);
        double maxAllowedDelta = eIn - eOut;

        if (!double.IsFinite(energyDelta) || energyDelta > maxAllowedDelta + EnergyTolerance)
        {
            throw new InvalidOperationException(
                $"Reaction violates second-law energy conservation: EnergyDelta={energyDelta:F6}, E_in={eIn:F4}, E_out={eOut:F4}, MaxAllowed={maxAllowedDelta:F6}.");
        }

        if (!double.IsFinite(baseRate) || baseRate <= 0.0)
        {
            throw new InvalidOperationException($"Reaction base rate must be finite and positive, got {baseRate}.");
        }

        if (!double.IsFinite(activationThreshold) || activationThreshold < 0.0)
        {
            throw new InvalidOperationException($"Reaction activation threshold must be finite and non-negative, got {activationThreshold}.");
        }

        reactions.Add(new ReactionEquation(inputs, outputs, energyDelta, baseRate, activationThreshold));
    }

    private static ColorMotif ComputeColorMotif(
        MoleculePool cost,
        int nonEmptyCount,
        double occupancyRatio,
        double meanPolarity,
        double meanCharge,
        double meanEnergy,
        double stability,
        TopologyMetrics topology)
    {
        double entropy = 0.0;
        for (int i = 1; i <= MoleculeBiochemistryTable.CategoryCount; i++)
        {
            int count = cost.GetCount((FunctionalMoleculeKind)i);
            if (count == 0)
            {
                continue;
            }

            double p = (double)count / nonEmptyCount;
            entropy -= p * Math.Log(p);
        }

        double normalizedDiversity = entropy / Math.Log(MoleculeBiochemistryTable.CategoryCount);
        double primaryHue = NormalizeHue(((meanPolarity + 1.0) * 145.0) + ((meanCharge + 1.0) * 42.0));
        double secondaryOffset = 50.0 + (topology.PerimeterSealRatio * 75.0) + (topology.SpatialFrequency * 55.0);
        double secondaryHue = NormalizeHue(primaryHue + secondaryOffset);

        double saturation = Math.Clamp(0.32 + (stability * 0.42) + (normalizedDiversity * 0.22), 0.25, 0.96);
        double normalizedEnergy = Math.Clamp((meanEnergy - 1.0) / 2.5, 0.0, 1.0);
        double energyCarrierShare = (double)cost.EnergyCarrier / nonEmptyCount;
        double brightness = Math.Clamp(0.34 + (normalizedEnergy * 0.36) + (energyCarrierShare * 0.24), 0.30, 0.95);

        PatternMode mode = (topology.PerimeterSealRatio >= 0.65 && topology.SymmetryOrder >= 2)
            ? PatternMode.SymmetricRing
            : topology.SymmetryOrder >= 4
                ? PatternMode.RadialCluster
                : topology.SpatialFrequency >= 0.62
                    ? PatternMode.AlternatingLattice
                    : Math.Abs(meanPolarity) >= 0.32 || topology.PolarityGradient >= 0.48
                        ? PatternMode.PolarGradient
                        : occupancyRatio >= 0.55
                            ? PatternMode.ChainMotif
                            : PatternMode.IrregularPatch;

        return new ColorMotif(
            primaryHue,
            secondaryHue,
            saturation,
            brightness,
            topology.SymmetryOrder,
            topology.SpatialFrequency,
            mode);
    }

    private static int ComputeTotalPossibleBonds(int rows, int cols) =>
        (rows * (cols - 1)) + ((rows - 1) * cols);

    private static int ComputeSymmetryOrder(MacromoleculeMatrix matrix)
    {
        int rows = matrix.Rows;
        int cols = matrix.Columns;
        if (rows == 1 && cols == 1)
        {
            return 1;
        }

        bool horizontal = true;
        for (int r = 0; r < rows && horizontal; r++)
        {
            for (int c = 0; c < cols / 2; c++)
            {
                if (matrix.GetCell(r, c) != matrix.GetCell(r, cols - 1 - c))
                {
                    horizontal = false;
                    break;
                }
            }
        }

        bool vertical = true;
        for (int r = 0; r < rows / 2 && vertical; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                if (matrix.GetCell(r, c) != matrix.GetCell(rows - 1 - r, c))
                {
                    vertical = false;
                    break;
                }
            }
        }

        if (horizontal && vertical)
        {
            if (rows == cols && IsRot90Symmetric(matrix))
            {
                return 8;
            }

            return 4;
        }

        if (horizontal || vertical || IsRot180Symmetric(matrix))
        {
            return 2;
        }

        return 1;
    }

    private static bool IsRot90Symmetric(MacromoleculeMatrix matrix)
    {
        int n = matrix.Rows;
        for (int r = 0; r < n; r++)
        {
            for (int c = 0; c < n; c++)
            {
                if (matrix.GetCell(r, c) != matrix.GetCell(c, n - 1 - r))
                {
                    return false;
                }
            }
        }

        return true;
    }

    private static bool IsRot180Symmetric(MacromoleculeMatrix matrix)
    {
        int rows = matrix.Rows;
        int cols = matrix.Columns;
        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                if (matrix.GetCell(r, c) != matrix.GetCell(rows - 1 - r, cols - 1 - c))
                {
                    return false;
                }
            }
        }

        return true;
    }

    private static double NormalizeHue(double hue)
    {
        double wrapped = hue % 360.0;
        return wrapped < 0.0 ? wrapped + 360.0 : wrapped;
    }
}
