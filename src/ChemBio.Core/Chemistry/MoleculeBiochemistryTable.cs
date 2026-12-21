using System.Collections.ObjectModel;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.Chemistry;

/// <summary>
/// Biochemical property catalog and complete 10x10 symmetric pairwise interaction table
/// for the functional molecule categories (1..8) and low-energy waste/spent carriers (9..10).
/// </summary>
internal static class MoleculeBiochemistryTable
{
    public const int FunctionalCategoryCount = 8;
    public const int CategoryCount = 10;

    private static readonly FunctionalMoleculeDef[] DefinitionsByIndex = BuildDefinitionsArray();
    private static readonly ReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> ReadOnlyDefinitions = BuildDefinitionsDictionary();
    private static readonly MoleculeInteraction[,] Interactions = BuildInteractionTable();
    private static readonly GateNeighborAdjustment[] GateAdjustmentsByIndex = BuildGateAdjustmentsArray();

    public static IReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> Definitions => ReadOnlyDefinitions;

    public static FunctionalMoleculeDef GetDefinition(FunctionalMoleculeKind kind)
    {
        int index = (int)kind;
        if (index is < 1 or > CategoryCount)
        {
            throw new ArgumentOutOfRangeException(nameof(kind), kind, "Expected a valid non-empty functional molecule category (1..10).");
        }

        return DefinitionsByIndex[index];
    }

    public static MoleculeInteraction GetInteraction(FunctionalMoleculeKind a, FunctionalMoleculeKind b)
    {
        int ia = (int)a;
        int ib = (int)b;
        if (ia is < 1 or > CategoryCount || ib is < 1 or > CategoryCount)
        {
            return new MoleculeInteraction(a, b, 0.0, CouplingMode.None, 0.0, 0.0);
        }

        return Interactions[ia, ib];
    }

    /// <summary>
    /// Returns the transmembrane gating adjustment contributed by a 4-neighbor molecule
    /// adjacent to a <see cref="FunctionalMoleculeKind.TransmembraneCarrier"/> cell.
    /// </summary>
    public static GateNeighborAdjustment GetGateAdjustment(FunctionalMoleculeKind neighbor)
    {
        int index = (int)neighbor;
        if (index is < 1 or > CategoryCount)
        {
            return GateNeighborAdjustment.None;
        }

        return GateAdjustmentsByIndex[index];
    }

    /// <summary>
    /// Computes the total basal chemical energy content of a molecule pool.
    /// Serves as the state function ensuring zero closed-cycle energy gain.
    /// </summary>
    public static double ComputePoolEnergy(MoleculePool pool) =>
        (pool.AmphiphilicBarrier * DefinitionsByIndex[(int)FunctionalMoleculeKind.AmphiphilicBarrier].BaseEnergyContent) +
        (pool.CatalyticResidue * DefinitionsByIndex[(int)FunctionalMoleculeKind.CatalyticResidue].BaseEnergyContent) +
        (pool.EnergyCarrier * DefinitionsByIndex[(int)FunctionalMoleculeKind.EnergyCarrier].BaseEnergyContent) +
        (pool.TemplateMonomer * DefinitionsByIndex[(int)FunctionalMoleculeKind.TemplateMonomer].BaseEnergyContent) +
        (pool.RedoxMediator * DefinitionsByIndex[(int)FunctionalMoleculeKind.RedoxMediator].BaseEnergyContent) +
        (pool.AllostericLigand * DefinitionsByIndex[(int)FunctionalMoleculeKind.AllostericLigand].BaseEnergyContent) +
        (pool.TransmembraneCarrier * DefinitionsByIndex[(int)FunctionalMoleculeKind.TransmembraneCarrier].BaseEnergyContent) +
        (pool.HydrolyticCleaver * DefinitionsByIndex[(int)FunctionalMoleculeKind.HydrolyticCleaver].BaseEnergyContent) +
        (pool.DamagedMolecule * DefinitionsByIndex[(int)FunctionalMoleculeKind.DamagedMolecule].BaseEnergyContent) +
        (pool.SpentEnergyCarrier * DefinitionsByIndex[(int)FunctionalMoleculeKind.SpentEnergyCarrier].BaseEnergyContent);

    public static void ValidateNonNegativePool(MoleculePool pool, string paramName)
    {
        if (pool.AmphiphilicBarrier < 0 ||
            pool.CatalyticResidue < 0 ||
            pool.EnergyCarrier < 0 ||
            pool.TemplateMonomer < 0 ||
            pool.RedoxMediator < 0 ||
            pool.AllostericLigand < 0 ||
            pool.TransmembraneCarrier < 0 ||
            pool.HydrolyticCleaver < 0 ||
            pool.DamagedMolecule < 0 ||
            pool.SpentEnergyCarrier < 0)
        {
            throw new InvalidOperationException($"Molecule pool '{paramName}' cannot contain negative counts.");
        }
    }

    private static FunctionalMoleculeDef[] BuildDefinitionsArray()
    {
        var arr = new FunctionalMoleculeDef[CategoryCount + 1];
        arr[(int)FunctionalMoleculeKind.AmphiphilicBarrier] = new(
            FunctionalMoleculeKind.AmphiphilicBarrier,
            Symbol: "AB",
            DisplayName: "雙親隔室脂類",
            Polarity: -0.65,
            ChargeBias: 0.05,
            BondValence: 4,
            BaseEnergyContent: 1.20,
            DegradationSensitivity: 0.15);

        arr[(int)FunctionalMoleculeKind.CatalyticResidue] = new(
            FunctionalMoleculeKind.CatalyticResidue,
            Symbol: "CR",
            DisplayName: "催化活性殘基",
            Polarity: 0.45,
            ChargeBias: 0.35,
            BondValence: 4,
            BaseEnergyContent: 1.00,
            DegradationSensitivity: 0.25);

        arr[(int)FunctionalMoleculeKind.EnergyCarrier] = new(
            FunctionalMoleculeKind.EnergyCarrier,
            Symbol: "EC",
            DisplayName: "高能鍵載體",
            Polarity: 0.70,
            ChargeBias: -0.45,
            BondValence: 3,
            BaseEnergyContent: 3.50,
            DegradationSensitivity: 0.55);

        arr[(int)FunctionalMoleculeKind.TemplateMonomer] = new(
            FunctionalMoleculeKind.TemplateMonomer,
            Symbol: "TM",
            DisplayName: "互補模板單體",
            Polarity: 0.35,
            ChargeBias: -0.15,
            BondValence: 3,
            BaseEnergyContent: 1.55,
            DegradationSensitivity: 0.30);

        arr[(int)FunctionalMoleculeKind.RedoxMediator] = new(
            FunctionalMoleculeKind.RedoxMediator,
            Symbol: "RM",
            DisplayName: "氧化還原載體",
            Polarity: 0.15,
            ChargeBias: 0.65,
            BondValence: 3,
            BaseEnergyContent: 2.25,
            DegradationSensitivity: 0.35);

        arr[(int)FunctionalMoleculeKind.AllostericLigand] = new(
            FunctionalMoleculeKind.AllostericLigand,
            Symbol: "AL",
            DisplayName: "異位調節分子",
            Polarity: 0.25,
            ChargeBias: 0.10,
            BondValence: 2,
            BaseEnergyContent: 1.30,
            DegradationSensitivity: 0.40);

        arr[(int)FunctionalMoleculeKind.TransmembraneCarrier] = new(
            FunctionalMoleculeKind.TransmembraneCarrier,
            Symbol: "TC",
            DisplayName: "跨膜運輸載體",
            Polarity: -0.10,
            ChargeBias: 0.20,
            BondValence: 4,
            BaseEnergyContent: 1.65,
            DegradationSensitivity: 0.22);

        arr[(int)FunctionalMoleculeKind.HydrolyticCleaver] = new(
            FunctionalMoleculeKind.HydrolyticCleaver,
            Symbol: "HC",
            DisplayName: "水解斷鍵基團",
            Polarity: 0.80,
            ChargeBias: -0.60,
            BondValence: 2,
            BaseEnergyContent: 1.85,
            DegradationSensitivity: 0.45);

        arr[(int)FunctionalMoleculeKind.DamagedMolecule] = new(
            FunctionalMoleculeKind.DamagedMolecule,
            Symbol: "DM",
            DisplayName: "受損分子",
            Polarity: 0.05,
            ChargeBias: 0.00,
            BondValence: 1,
            BaseEnergyContent: 0.60,
            DegradationSensitivity: 0.05);

        arr[(int)FunctionalMoleculeKind.SpentEnergyCarrier] = new(
            FunctionalMoleculeKind.SpentEnergyCarrier,
            Symbol: "SEC",
            DisplayName: "失活高能載體",
            Polarity: 0.55,
            ChargeBias: -0.20,
            BondValence: 2,
            BaseEnergyContent: 1.10,
            DegradationSensitivity: 0.15);

        return arr;
    }

    private static ReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> BuildDefinitionsDictionary()
    {
        var dict = new Dictionary<FunctionalMoleculeKind, FunctionalMoleculeDef>(CategoryCount);
        for (int i = 1; i <= CategoryCount; i++)
        {
            var def = DefinitionsByIndex[i];
            dict[def.Kind] = def;
        }

        return new ReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef>(dict);
    }

    private static MoleculeInteraction[,] BuildInteractionTable()
    {
        var table = new MoleculeInteraction[CategoryCount + 1, CategoryCount + 1];

        void Register(
            FunctionalMoleculeKind a,
            FunctionalMoleculeKind b,
            double affinity,
            CouplingMode mode,
            double strength,
            double activationLowering)
        {
            int ia = (int)a;
            int ib = (int)b;
            table[ia, ib] = new MoleculeInteraction(a, b, affinity, mode, strength, activationLowering);
            if (ia != ib)
            {
                table[ib, ia] = new MoleculeInteraction(b, a, affinity, mode, strength, activationLowering);
            }
        }

        // AmphiphilicBarrier (AB) pairs: hydrophobic self-assembly & transmembrane insertion
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.AmphiphilicBarrier, 0.94, CouplingMode.StructuralSeal, 0.92, 0.06);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.CatalyticResidue, 0.58, CouplingMode.ActiveSite, 0.60, 0.18);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.EnergyCarrier, 0.34, CouplingMode.EnergyTransfer, 0.42, 0.10);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.TemplateMonomer, 0.46, CouplingMode.StructuralSeal, 0.44, 0.08);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.RedoxMediator, 0.42, CouplingMode.RedoxCouple, 0.48, 0.12);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.AllostericLigand, 0.49, CouplingMode.RegulatoryGate, 0.52, 0.11);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.TransmembraneCarrier, 0.88, CouplingMode.StructuralSeal, 0.84, 0.14);
        Register(FunctionalMoleculeKind.AmphiphilicBarrier, FunctionalMoleculeKind.HydrolyticCleaver, 0.28, CouplingMode.CleavageStress, 0.72, 0.16);

        // CatalyticResidue (CR) pairs: active-site catalysis, energy coupling, allosteric gating
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.CatalyticResidue, 0.66, CouplingMode.ActiveSite, 0.76, 0.28);
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.EnergyCarrier, 0.82, CouplingMode.EnergyTransfer, 0.88, 0.36);
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.TemplateMonomer, 0.78, CouplingMode.ActiveSite, 0.84, 0.34);
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.RedoxMediator, 0.80, CouplingMode.RedoxCouple, 0.86, 0.32);
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.AllostericLigand, 0.74, CouplingMode.RegulatoryGate, 0.82, 0.26);
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.TransmembraneCarrier, 0.67, CouplingMode.ActiveSite, 0.70, 0.22);
        Register(FunctionalMoleculeKind.CatalyticResidue, FunctionalMoleculeKind.HydrolyticCleaver, 0.60, CouplingMode.ActiveSite, 0.74, 0.28);

        // EnergyCarrier (EC) pairs: electrostatic repulsion with like charges, strong redox complementarity
        Register(FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.EnergyCarrier, 0.26, CouplingMode.EnergyTransfer, 0.35, 0.05);
        Register(FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.TemplateMonomer, 0.70, CouplingMode.EnergyTransfer, 0.78, 0.26);
        Register(FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.RedoxMediator, 0.86, CouplingMode.RedoxCouple, 0.90, 0.31);
        Register(FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.AllostericLigand, 0.64, CouplingMode.RegulatoryGate, 0.72, 0.20);
        Register(FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.TransmembraneCarrier, 0.76, CouplingMode.EnergyTransfer, 0.80, 0.25);
        Register(FunctionalMoleculeKind.EnergyCarrier, FunctionalMoleculeKind.HydrolyticCleaver, 0.24, CouplingMode.CleavageStress, 0.68, 0.19);

        // TemplateMonomer (TM) pairs: complementary pairing and strand gating
        Register(FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.TemplateMonomer, 0.88, CouplingMode.TemplatePairing, 0.90, 0.27);
        Register(FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.RedoxMediator, 0.56, CouplingMode.RedoxCouple, 0.54, 0.15);
        Register(FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.AllostericLigand, 0.65, CouplingMode.RegulatoryGate, 0.68, 0.21);
        Register(FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.TransmembraneCarrier, 0.52, CouplingMode.StructuralSeal, 0.48, 0.12);
        Register(FunctionalMoleculeKind.TemplateMonomer, FunctionalMoleculeKind.HydrolyticCleaver, 0.30, CouplingMode.CleavageStress, 0.66, 0.18);

        // RedoxMediator (RM) pairs: electron transfer relays vs oxidative cleavage stress
        Register(FunctionalMoleculeKind.RedoxMediator, FunctionalMoleculeKind.RedoxMediator, 0.38, CouplingMode.RedoxCouple, 0.58, 0.14);
        Register(FunctionalMoleculeKind.RedoxMediator, FunctionalMoleculeKind.AllostericLigand, 0.62, CouplingMode.RegulatoryGate, 0.66, 0.18);
        Register(FunctionalMoleculeKind.RedoxMediator, FunctionalMoleculeKind.TransmembraneCarrier, 0.72, CouplingMode.RedoxCouple, 0.76, 0.22);
        Register(FunctionalMoleculeKind.RedoxMediator, FunctionalMoleculeKind.HydrolyticCleaver, 0.35, CouplingMode.CleavageStress, 0.62, 0.16);

        // AllostericLigand (AL) pairs: conformational switching and channel gating
        Register(FunctionalMoleculeKind.AllostericLigand, FunctionalMoleculeKind.AllostericLigand, 0.60, CouplingMode.RegulatoryGate, 0.64, 0.16);
        Register(FunctionalMoleculeKind.AllostericLigand, FunctionalMoleculeKind.TransmembraneCarrier, 0.74, CouplingMode.RegulatoryGate, 0.78, 0.24);
        Register(FunctionalMoleculeKind.AllostericLigand, FunctionalMoleculeKind.HydrolyticCleaver, 0.48, CouplingMode.RegulatoryGate, 0.58, 0.15);

        // TransmembraneCarrier (TC) pairs: oligomeric pore assembly vs hydrolytic attack
        Register(FunctionalMoleculeKind.TransmembraneCarrier, FunctionalMoleculeKind.TransmembraneCarrier, 0.80, CouplingMode.StructuralSeal, 0.78, 0.14);
        Register(FunctionalMoleculeKind.TransmembraneCarrier, FunctionalMoleculeKind.HydrolyticCleaver, 0.33, CouplingMode.CleavageStress, 0.64, 0.17);

        // HydrolyticCleaver (HC) self-pair: strong electrostatic repulsion and cleavage stress
        Register(FunctionalMoleculeKind.HydrolyticCleaver, FunctionalMoleculeKind.HydrolyticCleaver, 0.20, CouplingMode.CleavageStress, 0.78, 0.20);

        // DamagedMolecule (DM) pairs: inert low-affinity waste, cannot directly assemble macromolecules
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.AmphiphilicBarrier, 0.12, CouplingMode.None, 0.08, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.CatalyticResidue, 0.14, CouplingMode.None, 0.08, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.EnergyCarrier, 0.10, CouplingMode.None, 0.06, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.TemplateMonomer, 0.12, CouplingMode.None, 0.07, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.RedoxMediator, 0.11, CouplingMode.None, 0.06, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.AllostericLigand, 0.15, CouplingMode.None, 0.08, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.TransmembraneCarrier, 0.13, CouplingMode.None, 0.08, 0.00);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.HydrolyticCleaver, 0.22, CouplingMode.CleavageStress, 0.25, 0.05);
        Register(FunctionalMoleculeKind.DamagedMolecule, FunctionalMoleculeKind.DamagedMolecule, 0.10, CouplingMode.None, 0.05, 0.00);

        // SpentEnergyCarrier (SEC) pairs: strong RedoxCouple with RM for recharging back to EC
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.AmphiphilicBarrier, 0.28, CouplingMode.None, 0.20, 0.04);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.CatalyticResidue, 0.58, CouplingMode.ActiveSite, 0.62, 0.20);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.EnergyCarrier, 0.30, CouplingMode.EnergyTransfer, 0.34, 0.06);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.TemplateMonomer, 0.36, CouplingMode.None, 0.26, 0.06);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.RedoxMediator, 0.82, CouplingMode.RedoxCouple, 0.86, 0.30);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.AllostericLigand, 0.45, CouplingMode.RegulatoryGate, 0.48, 0.10);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.TransmembraneCarrier, 0.62, CouplingMode.EnergyTransfer, 0.64, 0.18);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.HydrolyticCleaver, 0.22, CouplingMode.CleavageStress, 0.40, 0.08);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.DamagedMolecule, 0.10, CouplingMode.None, 0.06, 0.00);
        Register(FunctionalMoleculeKind.SpentEnergyCarrier, FunctionalMoleculeKind.SpentEnergyCarrier, 0.20, CouplingMode.None, 0.12, 0.00);

        return table;
    }

    // Unified physicochemical scaling constants for transmembrane gate adjustments.
    // Applied uniformly across all 10 molecule categories using existing table properties.
    private const double GateSealScale = 0.25;
    private const double GateSelectivityScale = 0.25;
    private const double GateCouplingScale = 0.18;

    private static GateNeighborAdjustment[] BuildGateAdjustmentsArray()
    {
        var arr = new GateNeighborAdjustment[CategoryCount + 1];
        arr[0] = GateNeighborAdjustment.None;

        // Derive every neighbor molecule's gating adjustment uniformly from MoleculeBiochemistryTable
        // definitions (Polarity, DegradationSensitivity) and pairwise Interactions (BondAffinity,
        // CouplingMode, CouplingStrength).
        for (int n = 1; n <= CategoryCount; n++)
        {
            var neighborKind = (FunctionalMoleculeKind)n;
            var neighborDef = DefinitionsByIndex[n];
            var tcInteraction = Interactions[(int)FunctionalMoleculeKind.TransmembraneCarrier, n];

            // Hydrophobic structural-seal neighbors reduce passive leakage across all categories.
            double globalDelta = tcInteraction.CouplingMode == CouplingMode.StructuralSeal
                ? -Math.Max(0.0, -neighborDef.Polarity) * tcInteraction.CouplingStrength * GateSealScale
                : 0.0;

            // Only direct EC adjacency enables active transport drive.
            bool enablesActiveDrive = neighborKind == FunctionalMoleculeKind.EnergyCarrier;

            // Regulatory-gate and cleavage-stress coupling drive AL sensitivity and HC lysis bonuses.
            double alSensitivityDelta = tcInteraction.CouplingMode == CouplingMode.RegulatoryGate
                ? tcInteraction.CouplingStrength * GateCouplingScale
                : 0.0;
            double hcDestructionDelta = tcInteraction.CouplingMode == CouplingMode.CleavageStress
                ? tcInteraction.CouplingStrength * GateCouplingScale
                : 0.0;

            var categoryDeltas = new (FunctionalMoleculeKind Kind, double Delta)[CategoryCount];
            for (int t = 1; t <= CategoryCount; t++)
            {
                var targetKind = (FunctionalMoleculeKind)t;
                var targetDef = DefinitionsByIndex[t];
                var pair = Interactions[n, t];

                // Polarity spans [-1, 1] (total width 2.0); closer polarity yields stronger passage compatibility.
                double polarityCompat = 1.0 - Math.Min(1.0, Math.Abs(neighborDef.Polarity - targetDef.Polarity) * 0.5);
                double couplingWeight = 0.5 + (0.5 * tcInteraction.CouplingStrength);
                double selectivePassage = pair.BondAffinity * polarityCompat * couplingWeight;

                // Cleavage-stress neighbors introduce non-selective leakage scaled by target lability.
                double cleavageLeak = tcInteraction.CouplingMode == CouplingMode.CleavageStress
                    ? tcInteraction.CouplingStrength * targetDef.DegradationSensitivity
                    : 0.0;

                double delta = GateSelectivityScale * (selectivePassage + cleavageLeak);
                categoryDeltas[t - 1] = (targetKind, delta);
            }

            arr[n] = new GateNeighborAdjustment(
                GlobalPermeabilityDelta: globalDelta,
                EnablesActiveTransportDrive: enablesActiveDrive,
                AlGateSensitivityDelta: alSensitivityDelta,
                HcDestructionDelta: hcDestructionDelta,
                CategoryDeltas: categoryDeltas);
        }

        return arr;
    }
}

internal readonly struct GateNeighborAdjustment
{
    public static readonly GateNeighborAdjustment None = new(0.0, false, 0.0, 0.0, null);

    private readonly double _globalPermeabilityDelta;
    private readonly (FunctionalMoleculeKind Kind, double Delta)[]? _categoryDeltas;

    public GateNeighborAdjustment(
        double GlobalPermeabilityDelta,
        bool EnablesActiveTransportDrive,
        double AlGateSensitivityDelta,
        double HcDestructionDelta,
        (FunctionalMoleculeKind Kind, double Delta)[]? CategoryDeltas)
    {
        _globalPermeabilityDelta = GlobalPermeabilityDelta;
        this.EnablesActiveTransportDrive = EnablesActiveTransportDrive;
        this.AlGateSensitivityDelta = AlGateSensitivityDelta;
        this.HcDestructionDelta = HcDestructionDelta;
        _categoryDeltas = CategoryDeltas;
    }

    public bool EnablesActiveTransportDrive { get; }
    public double AlGateSensitivityDelta { get; }
    public double HcDestructionDelta { get; }

    public void ApplyTo(Span<double> gate)
    {
        if (_globalPermeabilityDelta != 0.0)
        {
            for (int i = 0; i < gate.Length; i++)
            {
                gate[i] += _globalPermeabilityDelta;
            }
        }

        if (_categoryDeltas is null)
        {
            return;
        }

        for (int i = 0; i < _categoryDeltas.Length; i++)
        {
            var (kind, delta) = _categoryDeltas[i];
            int idx = (int)kind - 1;
            if ((uint)idx < (uint)gate.Length)
            {
                gate[idx] += delta;
            }
        }
    }
}
