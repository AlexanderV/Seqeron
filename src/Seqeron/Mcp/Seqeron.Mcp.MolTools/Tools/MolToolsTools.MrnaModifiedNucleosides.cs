using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// Modified nucleosides of mRNA (MRNA-MODNUC-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaModifiedNucleosides

    private static ModifiedNucleoside ParseNucleoside(string? name) => (name ?? "pseudouridine").Trim().ToLowerInvariant() switch
    {
        "pseudouridine" or "psi" or "p" or "" => ModifiedNucleoside.Pseudouridine,
        "m1psi" or "n1-methylpseudouridine" or "n1methylpseudouridine" => ModifiedNucleoside.N1MethylPseudouridine,
        "m5c" or "5-methylcytidine" or "5methylcytidine" => ModifiedNucleoside.FiveMethylcytidine,
        "5mou" or "5-methoxyuridine" or "5methoxyuridine" => ModifiedNucleoside.FiveMethoxyuridine,
        _ => throw new System.ArgumentException($"Unknown nucleoside '{name}'. Expected: pseudouridine | m1psi | m5c | 5mou.", nameof(name)),
    };

    private static List<NucleosideModification> PsiSites(IEnumerable<int>? positions) =>
        (positions ?? Array.Empty<int>()).Select(p => new NucleosideModification(p, ModifiedNucleoside.Pseudouridine)).ToList();

    [McpServerTool(Name = "mrna_modified_substitute", Title = "MolTools — Modified Nucleoside Substitution Sites", ReadOnly = true), Description("Chooses the positions of an mRNA at which a modified nucleoside replaces its parent base: pseudouridine, m1Psi and 5moU replace U, m5C replaces C. fraction = 1 is full substitution (Kariko 2008), 0.25/0.5 are partial (Miles 2026); count = round-half-away(fraction x N), positions drawn by a seeded shuffle and returned in increasing order (0-based). Also returns the ViennaRNA-style text (P = Psi, 1 = m1Psi, ? = m5C; none for 5moU). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static ModifiedSitesResult mrna_modified_substitute(
        [Description("RNA sequence (DNA T read as U; case-insensitive).")] string rna,
        [Description("Nucleoside: pseudouridine | m1psi | m5c | 5mou (default pseudouridine).")] string nucleoside = "pseudouridine",
        [Description("Fraction of the parent bases to modify, 0..1 (default 1 = full substitution).")] double fraction = 1.0,
        [Description("Seed of the partial-substitution shuffle (default 0).")] int seed = 0)
    {
        RequireNotEmpty(rna, nameof(rna), "RNA");
        var n = ParseNucleoside(nucleoside);
        var mods = MrnaModifiedNucleosides.Substitute(rna, n, fraction, seed);
        string? text = n == ModifiedNucleoside.FiveMethoxyuridine ? null : MrnaModifiedNucleosides.ToModifiedString(rna, mods);
        return new ModifiedSitesResult(n.ToString(), MrnaModifiedNucleosides.ParentBase(n), mods.Select(m => m.Position).ToList(), text, mods.Count);
    }

    [McpServerTool(Name = "mrna_modified_free_energy", Title = "MolTools — Free Energy of a Structure with Pseudouridine", ReadOnly = true), Description("Free energy of an RNA secondary structure with pseudouridine (Psi): the Turner 2004 energy (Psi read as U) with every stack that contains a Psi-A pair next to a Watson-Crick pair replaced by its Hudson, Bloomingdale & Znosko 2013 Table 3 value and every helix end facing a loop (exterior, multi, hairpin, interior except 1x1, bulge > 1) closed by Psi-A charged 0.31 instead of 0.45 kcal/mol (37 C only). Un-parameterised Psi contexts keep the Turner value and are counted. Give dot_bracket, or omit it to evaluate the repository MFE structure of the unmodified sequence (an upper bound of the modified MFE). m1Psi, m5C and 5moU are refused (no opened experimental parameters). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static ModifiedFreeEnergyResult mrna_modified_free_energy(
        [Description("RNA sequence (DNA T read as U; case-insensitive).")] string rna,
        [Description("Pseudouridine positions, 0-based, each a U; omit for full substitution (every U).")] int[]? psi_positions = null,
        [Description("Dot-bracket structure ('(', ')', '.') of the same length; omit to use the MFE structure.")] string? dot_bracket = null,
        [Description("Nucleoside: pseudouridine (default); m1psi, m5c, 5mou are refused.")] string nucleoside = "pseudouridine")
    {
        RequireNotEmpty(rna, nameof(rna), "RNA");
        var n = ParseNucleoside(nucleoside);
        var mods = psi_positions is null
            ? MrnaModifiedNucleosides.Substitute(rna, n)
            : psi_positions.Select(p => new NucleosideModification(p, n)).ToList();
        string structure = string.IsNullOrEmpty(dot_bracket)
            ? RnaSecondaryStructure.CalculateMfeStructure(rna).DotBracket
            : dot_bracket;
        var r = MrnaModifiedNucleosides.CalculateFreeEnergy(rna, structure, mods);
        return new ModifiedFreeEnergyResult(structure, r.Unmodified, r.Delta, r.Modified, r.ReplacedStacks, r.ReplacedTerminals, r.UnparameterisedStacks);
    }

    [McpServerTool(Name = "mrna_modified_duplex_free_energy", Title = "MolTools — Duplex Free Energy with Pseudouridine", ReadOnly = true), Description("Predicted dG37 (kcal/mol) of a perfect RNA duplex (top strand 5'->3' with its complement) with pseudouridine at the given positions: Hudson, Bloomingdale & Znosko 2013 Eq. 5 = 4.09 + sum of nearest-neighbour stacks (Psi-A from Table 3, Watson-Crick from Turner 2004/Xia 1998) + end penalties (0.31 terminal Psi-A, 0.45 terminal U-A). Reproduces the 24 published predictions within 0.011. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static DuplexFreeEnergyResult mrna_modified_duplex_free_energy(
        [Description("Top strand 5'->3' (A, C, G, U/T; at least 2 nt).")] string top_strand,
        [Description("Pseudouridine positions, 0-based, each a U; omit for the unmodified duplex.")] int[]? psi_positions = null)
    {
        RequireNotEmpty(top_strand, nameof(top_strand), "Top strand");
        var mods = PsiSites(psi_positions);
        double dg = MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top_strand, mods);
        return new DuplexFreeEnergyResult(top_strand.ToUpperInvariant().Replace('T', 'U'), dg, mods.Count);
    }

    #endregion
}
