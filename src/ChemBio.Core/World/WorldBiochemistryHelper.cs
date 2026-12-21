using System.Text;
using ChemBio.Core.Contracts;

namespace ChemBio.Core.World;

/// <summary>
/// Pure 3-tier biochemical, conservation, compatibility, and naming utilities for the world simulation.
/// Operates strictly on Cell -> Macromolecules -> MoleculePool (10 kinds).
/// Never reads Organs as simulation truth and never compares SpeciesId strings.
/// </summary>
internal static class WorldBiochemistryHelper
{
    public const int FunctionalMoleculeKindCount = 8;
    public const int TotalMoleculeKindCount = 10;
    public const int MoleculeKindCount = FunctionalMoleculeKindCount;
    public const double MinMatrixStability = 0.15;

    public static int ComputeRequiredMembraneBarrier(int macromoleculeCount) =>
        Math.Max(6, Math.Max(1, macromoleculeCount) * 5);

    public static int ComputeMinMembraneBarrier(int macromoleculeCount) =>
        Math.Max(2, ComputeRequiredMembraneBarrier(macromoleculeCount) / 4);

    public static MoleculePool ComputeMacromoleculesCost(IReadOnlyList<MacromoleculeMatrix> macros)
    {
        var total = MoleculePool.Empty;
        for (int i = 0; i < macros.Count; i++)
        {
            total += macros[i].GetMoleculeCost();
        }

        return total;
    }

    public static int ComputeMacromoleculeMoleculeCount(IReadOnlyList<MacromoleculeMatrix> macros)
    {
        int total = 0;
        for (int i = 0; i < macros.Count; i++)
        {
            total += macros[i].GetMoleculeCost().TotalCount;
        }

        return total;
    }

    public static double ComputeMaxEnergyReserve(OrganismState org)
    {
        int macroMoleculeCount = ComputeMacromoleculeMoleculeCount(org.Macromolecules);
        return 24.0 + (org.Macromolecules.Count * 12.0) + (macroMoleculeCount * 1.1);
    }

    public static MoleculePool ClampNonNegative(MoleculePool pool) => new(
        Math.Max(0, pool.AmphiphilicBarrier),
        Math.Max(0, pool.CatalyticResidue),
        Math.Max(0, pool.EnergyCarrier),
        Math.Max(0, pool.TemplateMonomer),
        Math.Max(0, pool.RedoxMediator),
        Math.Max(0, pool.AllostericLigand),
        Math.Max(0, pool.TransmembraneCarrier),
        Math.Max(0, pool.HydrolyticCleaver),
        Math.Max(0, pool.DamagedMolecule),
        Math.Max(0, pool.SpentEnergyCarrier));

    public static MoleculePool MinPool(MoleculePool a, MoleculePool b) => new(
        Math.Min(a.AmphiphilicBarrier, b.AmphiphilicBarrier),
        Math.Min(a.CatalyticResidue, b.CatalyticResidue),
        Math.Min(a.EnergyCarrier, b.EnergyCarrier),
        Math.Min(a.TemplateMonomer, b.TemplateMonomer),
        Math.Min(a.RedoxMediator, b.RedoxMediator),
        Math.Min(a.AllostericLigand, b.AllostericLigand),
        Math.Min(a.TransmembraneCarrier, b.TransmembraneCarrier),
        Math.Min(a.HydrolyticCleaver, b.HydrolyticCleaver),
        Math.Min(a.DamagedMolecule, b.DamagedMolecule),
        Math.Min(a.SpentEnergyCarrier, b.SpentEnergyCarrier));

    public static bool HasAllostericReceptorInMacromolecules(IReadOnlyList<MacromoleculeMatrix> macros)
    {
        for (int i = 0; i < macros.Count; i++)
        {
            var cells = macros[i].Cells;
            for (int j = 0; j < cells.Length; j++)
            {
                if (cells[j] == FunctionalMoleculeKind.AllostericLigand)
                {
                    return true;
                }
            }
        }

        return false;
    }

    public static double ComputeCellEnergyDensity(MoleculePool free, IChemistryRules chemistry)
    {
        double density = 0.0;
        var defs = chemistry.MoleculeDefinitions;
        for (int k = 1; k <= TotalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            int count = free.GetCount(kind);
            if (count <= 0)
            {
                continue;
            }

            double e = defs.TryGetValue(kind, out var def) ? def.BaseEnergyContent : 0.0;
            density += count * e;
        }

        return density;
    }

    public static double ComputeMembraneCompatibility(
        OrganismState a,
        OrganismState b,
        IChemistryRules chemistry)
    {
        if (a.Macromolecules.Count == 0 || b.Macromolecules.Count == 0)
        {
            return 0.0;
        }

        double primarySim = ComputeMatrixSimilarity(a.Macromolecules[0], b.Macromolecules[0], chemistry);
        if (a.Macromolecules.Count == 1 && b.Macromolecules.Count == 1)
        {
            return primarySim;
        }

        double compSim = ComputeCompositionSimilarity(
            ComputeMacromoleculesCost(a.Macromolecules),
            ComputeMacromoleculesCost(b.Macromolecules));
        return Math.Clamp((0.82 * primarySim) + (0.18 * compSim), 0.0, 1.0);
    }

    public static double ComputeMatrixSimilarity(
        MacromoleculeMatrix a,
        MacromoleculeMatrix b,
        IChemistryRules chemistry)
    {
        int minRows = Math.Min(a.Rows, b.Rows);
        int minCols = Math.Min(a.Columns, b.Columns);
        int maxArea = Math.Max(a.Rows * a.Columns, b.Rows * b.Columns);
        int minArea = a.Rows * a.Columns == maxArea ? b.Rows * b.Columns : a.Rows * a.Columns;

        if (maxArea <= 0)
        {
            return 0.0;
        }

        double bestPositionalScore = ComputeOverlapScore(a, b, minRows, minCols, chemistry, mirrorH: false, mirrorV: false);
        if (a.Rows == b.Rows && a.Columns == b.Columns)
        {
            double mh = ComputeOverlapScore(a, b, minRows, minCols, chemistry, mirrorH: true, mirrorV: false);
            if (mh > bestPositionalScore) bestPositionalScore = mh;
            double mv = ComputeOverlapScore(a, b, minRows, minCols, chemistry, mirrorH: false, mirrorV: true);
            if (mv > bestPositionalScore) bestPositionalScore = mv;
        }

        double normalizedOverlap = bestPositionalScore / (minRows * minCols);
        double sizeFactor = 0.55 + (0.45 * ((double)minArea / maxArea));
        double compSim = ComputeCompositionSimilarity(a.GetMoleculeCost(), b.GetMoleculeCost());

        return Math.Clamp((0.72 * normalizedOverlap * sizeFactor) + (0.28 * compSim), 0.0, 1.0);
    }

    private static double ComputeOverlapScore(
        MacromoleculeMatrix a,
        MacromoleculeMatrix b,
        int rows,
        int cols,
        IChemistryRules chemistry,
        bool mirrorH,
        bool mirrorV)
    {
        double score = 0.0;
        var defs = chemistry.MoleculeDefinitions;

        for (int r = 0; r < rows; r++)
        {
            int br = mirrorV ? (rows - 1 - r) : r;
            for (int c = 0; c < cols; c++)
            {
                int bc = mirrorH ? (cols - 1 - c) : c;
                var ka = a.GetCell(r, c);
                var kb = b.GetCell(br, bc);

                if (ka == kb)
                {
                    score += 1.0;
                }
                else if (ka != FunctionalMoleculeKind.None && kb != FunctionalMoleculeKind.None)
                {
                    double proximity = 0.25;
                    if (defs.TryGetValue(ka, out var da) && defs.TryGetValue(kb, out var db))
                    {
                        double dp = Math.Abs(da.Polarity - db.Polarity) * 0.5;
                        double dc = Math.Abs(da.ChargeBias - db.ChargeBias) * 0.5;
                        proximity = Math.Clamp(1.0 - (0.55 * dp + 0.45 * dc), 0.0, 1.0);
                    }

                    score += 0.22 + (0.36 * proximity);
                }
            }
        }

        return score;
    }

    public static double ComputeCompositionSimilarity(MoleculePool a, MoleculePool b)
    {
        double dot = 0.0;
        double normA = 0.0;
        double normB = 0.0;

        for (int k = 1; k <= FunctionalMoleculeKindCount; k++)
        {
            var kind = (FunctionalMoleculeKind)k;
            double va = a.GetCount(kind);
            double vb = b.GetCount(kind);
            dot += va * vb;
            normA += va * va;
            normB += vb * vb;
        }

        double denom = Math.Sqrt(normA * normB);
        return denom <= 1e-9 ? 0.0 : Math.Clamp(dot / denom, 0.0, 1.0);
    }

    public static string ComputeGenomeSignature(IReadOnlyList<MacromoleculeMatrix> macros)
    {
        var sb = new StringBuilder(64);
        for (int i = 0; i < macros.Count; i++)
        {
            if (i > 0)
            {
                sb.Append('|');
            }

            sb.Append(macros[i].ComputeSignature());
        }

        return sb.ToString();
    }

    public static string ComputeShortHash(string text)
    {
        uint hash = 2166136261U;
        for (int i = 0; i < text.Length; i++)
        {
            hash ^= text[i];
            hash *= 16777619U;
        }

        return (hash & 0xFFFFFFU).ToString("X6");
    }

    public static string BuildSpeciesId(int seq, string genomeSignature) =>
        $"sp-{seq:D4}-{ComputeShortHash(genomeSignature)}";

    public static string BuildDynamicSpeciesName(int seq, IReadOnlyList<MacromoleculeMatrix> macros, IChemistryRules chemistry)
    {
        if (macros.Count == 0)
        {
            return $"Lineage-Minimal-{seq:D4}";
        }

        double seal = 0.0, gate = 0.0, cat = 0.0, repl = 0.0, ener = 0.0, lytic = 0.0;
        for (int i = 0; i < macros.Count; i++)
        {
            var p = chemistry.EvaluateMacromolecule(macros[i]);
            if (p.HasMembraneRole) gate += 1.0;
            if (p.HasCatalyticRole) cat += 1.0;
            if (p.HasReplicationRole) repl += 1.0;
            seal += p.AbProtectionFactor + (1.0 - p.Permeability) * 0.5;
            ener += p.EcEfficiencyBonus + (p.HasActiveTransportDrive ? 0.5 : 0.0);
            lytic += p.HcDestructionFactor;
        }

        ReadOnlySpan<(string Tag, double Val)> axes =
        [
            ("Seal", seal),
            ("Gate", gate),
            ("Cat", cat),
            ("Templ", repl),
            ("Drive", ener),
            ("Lytic", lytic)
        ];

        string first = "Core";
        double best1 = -1.0;
        string second = "Mix";
        double best2 = -1.0;

        for (int i = 0; i < axes.Length; i++)
        {
            if (axes[i].Val > best1)
            {
                second = first;
                best2 = best1;
                first = axes[i].Tag;
                best1 = axes[i].Val;
            }
            else if (axes[i].Val > best2)
            {
                second = axes[i].Tag;
                best2 = axes[i].Val;
            }
        }

        return $"Lineage-{first}-{second}-{macros.Count}M-{seq:D3}";
    }

    public static void ReevaluateOrganismChemistry(OrganismState org, IChemistryRules chemistry)
    {
        if (org.Macromolecules.Count > 0)
        {
            double bestScore = -1.0;
            MacromoleculeProfile? bestProfile = null;
            for (int i = 0; i < org.Macromolecules.Count; i++)
            {
                var p = chemistry.EvaluateMacromolecule(org.Macromolecules[i]);
                double score = (p.Reactions.Count * 2.0)
                               + (p.HasCatalyticRole ? 1.5 : 0.0)
                               + (p.HasReplicationRole ? 1.5 : 0.0)
                               + (p.HasMembraneRole ? 1.0 : 0.0)
                               + p.Stability
                               + Math.Max(0.0, p.EcEfficiencyBonus);
                if (score > bestScore)
                {
                    bestScore = score;
                    bestProfile = p;
                }
            }

            org.ActiveProfile = bestProfile;
        }
        else
        {
            org.ActiveProfile = null;
        }

        SyncCompatOrgansProjection(org, chemistry);
    }

    /// <summary>
    /// Lightweight read-only compatibility projection for legacy renderer/lab/optimizer views.
    /// Simulation logic never reads OrganismState.Organs, and ComputeTotalMoleculeInventory()
    /// skips Organs whenever Macromolecules.Count > 0 to guarantee zero double counting.
    /// </summary>
    public static void SyncCompatOrgansProjection(OrganismState org, IChemistryRules chemistry)
    {
        org.Organs.Clear();
        if (org.Macromolecules.Count == 0)
        {
            return;
        }

        var blueprint = chemistry.AssembleOrgan("compat-cell", org.Macromolecules);
        org.Organs.Add(new OrganInstance
        {
            Blueprint = blueprint,
            Integrity = Math.Clamp(org.BoundaryIntegrity, 0.0, 1.0),
            StoredEnergy = Math.Max(0.0, org.EnergyReserve),
            IsActive = org.BoundaryIntegrity >= MinMatrixStability
        });
    }
}
