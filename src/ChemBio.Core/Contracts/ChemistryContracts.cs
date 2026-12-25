using System.Text;
using System.Text.Json.Serialization;

namespace ChemBio.Core.Contracts;

/// <summary>
/// Layer 1: Biochemical functional molecule categories forming the fundamental matter units.
/// </summary>
public enum FunctionalMoleculeKind : byte
{
    None = 0,
    AmphiphilicBarrier = 1,
    CatalyticResidue = 2,
    EnergyCarrier = 3,
    TemplateMonomer = 4,
    RedoxMediator = 5,
    AllostericLigand = 6,
    TransmembraneCarrier = 7,
    HydrolyticCleaver = 8,
    DamagedMolecule = 9,
    SpentEnergyCarrier = 10
}

/// <summary>
/// Zero-allocation value-type counter for the 10 functional molecule categories.
/// </summary>
public readonly record struct MoleculePool(
    int AmphiphilicBarrier,
    int CatalyticResidue,
    int EnergyCarrier,
    int TemplateMonomer,
    int RedoxMediator,
    int AllostericLigand,
    int TransmembraneCarrier,
    int HydrolyticCleaver,
    int DamagedMolecule = 0,
    int SpentEnergyCarrier = 0)
{
    public static MoleculePool Empty => default;

    [JsonIgnore]
    public int TotalCount =>
        AmphiphilicBarrier +
        CatalyticResidue +
        EnergyCarrier +
        TemplateMonomer +
        RedoxMediator +
        AllostericLigand +
        TransmembraneCarrier +
        HydrolyticCleaver +
        DamagedMolecule +
        SpentEnergyCarrier;

    public int GetCount(FunctionalMoleculeKind kind) => kind switch
    {
        FunctionalMoleculeKind.AmphiphilicBarrier => AmphiphilicBarrier,
        FunctionalMoleculeKind.CatalyticResidue => CatalyticResidue,
        FunctionalMoleculeKind.EnergyCarrier => EnergyCarrier,
        FunctionalMoleculeKind.TemplateMonomer => TemplateMonomer,
        FunctionalMoleculeKind.RedoxMediator => RedoxMediator,
        FunctionalMoleculeKind.AllostericLigand => AllostericLigand,
        FunctionalMoleculeKind.TransmembraneCarrier => TransmembraneCarrier,
        FunctionalMoleculeKind.HydrolyticCleaver => HydrolyticCleaver,
        FunctionalMoleculeKind.DamagedMolecule => DamagedMolecule,
        FunctionalMoleculeKind.SpentEnergyCarrier => SpentEnergyCarrier,
        _ => 0
    };

    public MoleculePool WithCount(FunctionalMoleculeKind kind, int count) => kind switch
    {
        FunctionalMoleculeKind.AmphiphilicBarrier => this with { AmphiphilicBarrier = count },
        FunctionalMoleculeKind.CatalyticResidue => this with { CatalyticResidue = count },
        FunctionalMoleculeKind.EnergyCarrier => this with { EnergyCarrier = count },
        FunctionalMoleculeKind.TemplateMonomer => this with { TemplateMonomer = count },
        FunctionalMoleculeKind.RedoxMediator => this with { RedoxMediator = count },
        FunctionalMoleculeKind.AllostericLigand => this with { AllostericLigand = count },
        FunctionalMoleculeKind.TransmembraneCarrier => this with { TransmembraneCarrier = count },
        FunctionalMoleculeKind.HydrolyticCleaver => this with { HydrolyticCleaver = count },
        FunctionalMoleculeKind.DamagedMolecule => this with { DamagedMolecule = count },
        FunctionalMoleculeKind.SpentEnergyCarrier => this with { SpentEnergyCarrier = count },
        _ => this
    };

    public MoleculePool AddCount(FunctionalMoleculeKind kind, int delta) =>
        WithCount(kind, GetCount(kind) + delta);

    public bool ContainsAtLeast(MoleculePool required) =>
        AmphiphilicBarrier >= required.AmphiphilicBarrier &&
        CatalyticResidue >= required.CatalyticResidue &&
        EnergyCarrier >= required.EnergyCarrier &&
        TemplateMonomer >= required.TemplateMonomer &&
        RedoxMediator >= required.RedoxMediator &&
        AllostericLigand >= required.AllostericLigand &&
        TransmembraneCarrier >= required.TransmembraneCarrier &&
        HydrolyticCleaver >= required.HydrolyticCleaver &&
        DamagedMolecule >= required.DamagedMolecule &&
        SpentEnergyCarrier >= required.SpentEnergyCarrier;

    public FunctionalMoleculeKind GetDominantKind()
    {
        FunctionalMoleculeKind best = FunctionalMoleculeKind.None;
        int bestCount = 0;

        for (int i = 1; i <= 10; i++)
        {
            var kind = (FunctionalMoleculeKind)i;
            int count = GetCount(kind);
            if (count > bestCount)
            {
                bestCount = count;
                best = kind;
            }
        }

        return best;
    }

    public static MoleculePool operator +(MoleculePool a, MoleculePool b) => new(
        a.AmphiphilicBarrier + b.AmphiphilicBarrier,
        a.CatalyticResidue + b.CatalyticResidue,
        a.EnergyCarrier + b.EnergyCarrier,
        a.TemplateMonomer + b.TemplateMonomer,
        a.RedoxMediator + b.RedoxMediator,
        a.AllostericLigand + b.AllostericLigand,
        a.TransmembraneCarrier + b.TransmembraneCarrier,
        a.HydrolyticCleaver + b.HydrolyticCleaver,
        a.DamagedMolecule + b.DamagedMolecule,
        a.SpentEnergyCarrier + b.SpentEnergyCarrier);

    public static MoleculePool operator -(MoleculePool a, MoleculePool b) => new(
        a.AmphiphilicBarrier - b.AmphiphilicBarrier,
        a.CatalyticResidue - b.CatalyticResidue,
        a.EnergyCarrier - b.EnergyCarrier,
        a.TemplateMonomer - b.TemplateMonomer,
        a.RedoxMediator - b.RedoxMediator,
        a.AllostericLigand - b.AllostericLigand,
        a.TransmembraneCarrier - b.TransmembraneCarrier,
        a.HydrolyticCleaver - b.HydrolyticCleaver,
        a.DamagedMolecule - b.DamagedMolecule,
        a.SpentEnergyCarrier - b.SpentEnergyCarrier);

    public static MoleculePool operator *(MoleculePool a, int factor) => new(
        a.AmphiphilicBarrier * factor,
        a.CatalyticResidue * factor,
        a.EnergyCarrier * factor,
        a.TemplateMonomer * factor,
        a.RedoxMediator * factor,
        a.AllostericLigand * factor,
        a.TransmembraneCarrier * factor,
        a.HydrolyticCleaver * factor,
        a.DamagedMolecule * factor,
        a.SpentEnergyCarrier * factor);

    public static MoleculePool operator *(int factor, MoleculePool a) => a * factor;
}

/// <summary>
/// Static biochemical property definition of a functional molecule category.
/// </summary>
public sealed record FunctionalMoleculeDef(
    FunctionalMoleculeKind Kind,
    string Symbol,
    string DisplayName,
    double Polarity,
    double ChargeBias,
    int BondValence,
    double BaseEnergyContent,
    double DegradationSensitivity);

public enum CouplingMode : byte
{
    None = 0,
    StructuralSeal = 1,
    ActiveSite = 2,
    EnergyTransfer = 3,
    TemplatePairing = 4,
    RedoxCouple = 5,
    RegulatoryGate = 6,
    CleavageStress = 7
}

/// <summary>
/// Pairwise adjacency interaction between two functional molecule categories inside a macromolecule matrix.
/// </summary>
public sealed record MoleculeInteraction(
    FunctionalMoleculeKind MoleculeA,
    FunctionalMoleculeKind MoleculeB,
    double BondAffinity,
    CouplingMode CouplingMode,
    double CouplingStrength,
    double ActivationLowering);

/// <summary>
/// Layer 2: 2D n x m matrix representation of a macromolecule whose topology drives reactions and stability.
/// </summary>
public sealed class MacromoleculeMatrix
{
    public int Rows { get; }
    public int Columns { get; }
    public FunctionalMoleculeKind[] Cells { get; }

    [JsonConstructor]
    public MacromoleculeMatrix(int rows, int columns, FunctionalMoleculeKind[] cells)
    {
        if (rows <= 0) throw new ArgumentOutOfRangeException(nameof(rows), "Rows must be positive.");
        if (columns <= 0) throw new ArgumentOutOfRangeException(nameof(columns), "Columns must be positive.");
        ArgumentNullException.ThrowIfNull(cells);
        if (cells.Length != rows * columns)
        {
            throw new ArgumentException($"Expected {rows * columns} cells for {rows}x{columns} matrix, got {cells.Length}.", nameof(cells));
        }

        Rows = rows;
        Columns = columns;
        Cells = (FunctionalMoleculeKind[])cells.Clone();
    }

    public FunctionalMoleculeKind GetCell(int row, int column)
    {
        if ((uint)row >= (uint)Rows) throw new ArgumentOutOfRangeException(nameof(row));
        if ((uint)column >= (uint)Columns) throw new ArgumentOutOfRangeException(nameof(column));
        return Cells[(row * Columns) + column];
    }

    public string ComputeSignature()
    {
        var sb = new StringBuilder(Rows * Columns + 8);
        sb.Append(Rows).Append('x').Append(Columns).Append(':');
        for (int i = 0; i < Cells.Length; i++)
        {
            sb.Append((byte)Cells[i]);
        }

        return sb.ToString();
    }

    public MoleculePool GetMoleculeCost()
    {
        var pool = MoleculePool.Empty;
        for (int i = 0; i < Cells.Length; i++)
        {
            if (Cells[i] != FunctionalMoleculeKind.None)
            {
                pool = pool.AddCount(Cells[i], 1);
            }
        }

        return pool;
    }

    /// <summary>
    /// The 4-connected pieces holding at least two molecules, each cropped to its own frame.
    /// Molecules outside every piece are loose; returns this instance when nothing changes.
    /// </summary>
    public IReadOnlyList<MacromoleculeMatrix> SplitFragments()
    {
        var pieces = new List<MacromoleculeMatrix>(1);
        var seen = new bool[Cells.Length];
        var members = new List<int>(Cells.Length);

        for (int start = 0; start < Cells.Length; start++)
        {
            if (seen[start] || Cells[start] == FunctionalMoleculeKind.None)
            {
                continue;
            }

            members.Clear();
            members.Add(start);
            seen[start] = true;
            int minR = start / Columns, maxR = minR;
            int minC = start % Columns, maxC = minC;

            for (int n = 0; n < members.Count; n++)
            {
                int r = members[n] / Columns;
                int c = members[n] % Columns;
                minR = Math.Min(minR, r);
                maxR = Math.Max(maxR, r);
                minC = Math.Min(minC, c);
                maxC = Math.Max(maxC, c);
                Visit(r - 1, c);
                Visit(r + 1, c);
                Visit(r, c - 1);
                Visit(r, c + 1);
            }

            if (members.Count < 2)
            {
                continue;
            }

            int rows = maxR - minR + 1;
            int cols = maxC - minC + 1;
            if (rows == Rows && cols == Columns && members.Count == GetMoleculeCost().TotalCount)
            {
                return [this];
            }

            var cropped = new FunctionalMoleculeKind[rows * cols];
            foreach (int i in members)
            {
                cropped[(((i / Columns) - minR) * cols) + (i % Columns) - minC] = Cells[i];
            }

            pieces.Add(new MacromoleculeMatrix(rows, cols, cropped));
        }

        return pieces;

        void Visit(int r, int c)
        {
            if ((uint)r >= (uint)Rows || (uint)c >= (uint)Columns)
            {
                return;
            }

            int i = (r * Columns) + c;
            if (!seen[i] && Cells[i] != FunctionalMoleculeKind.None)
            {
                seen[i] = true;
                members.Add(i);
            }
        }
    }
}

/// <summary>
/// Biochemical reaction equation derived directly from the 2D macromolecule topology.
/// </summary>
public sealed record ReactionEquation(
    MoleculePool Inputs,
    MoleculePool Outputs,
    double EnergyDelta,
    double BaseRate,
    double ActivationThreshold);

public enum PatternMode : byte
{
    SymmetricRing = 0,
    RadialCluster = 1,
    AlternatingLattice = 2,
    PolarGradient = 3,
    ChainMotif = 4,
    IrregularPatch = 5
}

public readonly record struct ColorMotif(
    double PrimaryHue,
    double SecondaryHue,
    double Saturation,
    double Brightness,
    int SymmetryOrder,
    double SpatialFrequency,
    PatternMode PatternMode);

public sealed record MacromoleculeProfile(
    string MatrixSignature,
    MoleculePool SynthesisCost,
    double Stability,
    double Permeability,
    IReadOnlyList<ReactionEquation> Reactions,
    ColorMotif VisualMotif,
    double[]? GatePermeability = null,
    bool HasCatalyticRole = false,
    bool HasMembraneRole = false,
    bool HasReplicationRole = false,
    bool HasActiveTransportDrive = false,
    double EcEfficiencyBonus = 0.0,
    double EcErrorRateBonus = 0.0,
    double AbProtectionFactor = 0.0,
    double HcDestructionFactor = 0.0,
    double AlGateSensitivity = 0.0);

/// <summary>
/// Layer 3: Continuous physiological capability vector of a coupled macromolecular reaction pipeline.
/// </summary>
public readonly record struct OrganCapabilityProfile(
    double Containment,
    double SelectiveExchange,
    double EnergyGeneration,
    double Biosynthesis,
    double ReplicationThroughput,
    double MotilityDrive,
    double ExternalHydrolysis,
    double PipelineCouplingScore);

public sealed record OrganBlueprint(
    string OrganId,
    string Label,
    IReadOnlyList<MacromoleculeMatrix> Macromolecules,
    OrganCapabilityProfile Capabilities,
    IReadOnlyList<ReactionEquation> NetReactions);

public sealed class OrganInstance
{
    public required OrganBlueprint Blueprint { get; init; }
    public double Integrity { get; set; }
    public double StoredEnergy { get; set; }
    public bool IsActive { get; set; }
}

/// <summary>
/// Layer 4: Autopoietic organism blueprint and mutable state with strict functional molecule conservation.
/// </summary>
public sealed record OrganismBlueprint(
    string SpeciesId,
    string SpeciesName,
    IReadOnlyList<OrganBlueprint> Organs,
    MacromoleculeProfile PrimaryProfile);

public sealed class OrganismState
{
    public required string OrganismId { get; init; }
    public required string SpeciesId { get; init; }
    public required string SpeciesName { get; init; }
    public int GridX { get; set; }
    public int GridY { get; set; }
    public double PositionX { get; set; }
    public double PositionY { get; set; }
    public double EnergyReserve { get; set; }
    public double BoundaryIntegrity { get; set; }
    public int AgeTicks { get; set; }
    public int Generation { get; set; }
    public MoleculePool InternalPool { get; set; }
    /// <summary>
    /// Actual physical AB molecules forming this cell's membrane barrier.
    /// Included in <see cref="ComputeTotalMoleculeInventory"/> under <see cref="FunctionalMoleculeKind.AmphiphilicBarrier"/>.
    /// </summary>
    public int MembraneBarrierCount { get; set; }
    /// <summary>
    /// Direct 3-tier macromolecule ownership (no organ shell required for simulation).
    /// </summary>
    public List<MacromoleculeMatrix> Macromolecules { get; init; } = [];
    /// <summary>
    /// Backward-compatibility projection for legacy UI layers (avoid double counting when <see cref="Macromolecules"/> is populated).
    /// </summary>
    public List<OrganInstance> Organs { get; init; } = [];
    public MacromoleculeProfile? ActiveProfile { get; set; }

    public MoleculePool ComputeTotalMoleculeInventory()
    {
        var total = InternalPool;
        if (MembraneBarrierCount != 0)
        {
            total = total.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, MembraneBarrierCount);
        }

        if (Macromolecules.Count > 0)
        {
            for (int i = 0; i < Macromolecules.Count; i++)
            {
                total += Macromolecules[i].GetMoleculeCost();
            }
        }
        else
        {
            for (int i = 0; i < Organs.Count; i++)
            {
                var matrices = Organs[i].Blueprint.Macromolecules;
                for (int j = 0; j < matrices.Count; j++)
                {
                    total += matrices[j].GetMoleculeCost();
                }
            }
        }

        return total;
    }
}

public interface IChemistryRules
{
    IReadOnlyDictionary<FunctionalMoleculeKind, FunctionalMoleculeDef> MoleculeDefinitions { get; }
    MoleculeInteraction GetInteraction(FunctionalMoleculeKind a, FunctionalMoleculeKind b);
    MacromoleculeProfile EvaluateMacromolecule(MacromoleculeMatrix matrix);
    OrganBlueprint AssembleOrgan(string organId, IReadOnlyList<MacromoleculeMatrix> matrices);
    bool ValidateOrganCoupling(OrganBlueprint organ, out string? reason);
    bool IsValidMutation(MacromoleculeMatrix source, MacromoleculeMatrix candidate, out string? reason);
}
