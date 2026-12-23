using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// Joint codon / secondary-structure design tools (MRNA-CODON-STRUCT-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaCodonStructure

    [McpServerTool(Name = "mrna_codon_design", Title = "MolTools — Joint Codon and Structure Design of a Coding Sequence (LinearDesign class)", ReadOnly = true), Description("Designs the coding sequence of a protein that minimises MFE - lambda * sum ln w(codon) over every synonymous codon choice together with its secondary structure (Zhang et al. 2023, Nature 621:396, eq. 5): the synonymous codings form a lattice (automaton, at most two states per position) and Zuker-style folding is run over it (lattice parsing). Energy: Turner 2004 without dangling ends (ViennaRNA dangles = 0, as in the paper); w = f / f_max within the synonymous family of the codon-usage table (stop codons form a family); CAI = geometric mean of w over ALL codons including Met, Trp and the stop. beam_size null = exact (optimal, dense O(n^2) memory, coding sequence limited to 4000 nt = 1333 codons); beam_size b keeps the top b items per right end (Supp. Fig. 3-4; never better than exact, faster search). lambda 0 = stability only, larger = more codon-optimised, negative favours rare codons. leader_unpaired applies the paper's 5' leader step (first 15 nt chosen to be as unpaired as possible; slow, refolds every leader coding). Not implemented: the 33-bp helix limit, alternative genetic codes, adjacent-codon and restriction-site constraints. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaJointDesignResult mrna_codon_design(
        [Description("Protein, one-letter, case-insensitive: 20 amino acids and optionally a trailing '*' (stop codon).")] string protein,
        [Description("Expression host codon usage: preset id (EColiK12 | Yeast | Human) or inline custom table of all 64 RNA codons with positive frequencies.")] CodonUsageTableInput target_organism,
        [Description("Weight lambda of the codon-adaptation term (finite; default 0 = minimum free energy only).")] double lambda = 0.0,
        [Description("Beam size (>= 1) or null for the exact search.")] int? beam_size = null,
        [Description("Apply the 5' leader step (first 15 nt as unpaired as possible); default false.")] bool leader_unpaired = false)
    {
        RequireNotEmpty(protein, nameof(protein), "Protein");
        var table = ResolveCodonUsageTable(target_organism);
        var r = MrnaCodonStructure.Design(protein, table, lambda, beam_size, default, leader_unpaired);
        return new MrnaJointDesignResult(r.Protein, r.Sequence, r.Structure, r.Mfe, r.Cai, r.SumLogAdaptiveness, r.Objective, r.Lambda, r.BeamSize);
    }

    [McpServerTool(Name = "mrna_codon_mfe", Title = "MolTools — Dangle-Free Minimum Free Energy (Turner 2004, ViennaRNA dangles = 0)", ReadOnly = true), Description("Minimum free energy (kcal/mol, rounded to 0.01) of an RNA sequence under the Turner 2004 nearest-neighbour model WITHOUT dangling ends (ViennaRNA dangles = 0, the energy model of Zhang et al. 2023 LinearDesign); differs from the default dangles = 2 energy. Exact Zuker recursion, O(n^3) time, O(n^2) memory, at most 6000 nt. T is read as U; case-insensitive; the empty sequence gives 0. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaMfeNoDanglesResult mrna_codon_mfe(
        [Description("RNA (or DNA, T read as U) sequence, A/C/G/U/T, at most 6000 nt.")] string sequence)
    {
        if (sequence is null)
            throw new System.ArgumentException("Sequence cannot be null.", nameof(sequence));
        return new MrnaMfeNoDanglesResult(MrnaCodonStructure.CalculateMfeNoDangles(sequence), sequence.Length);
    }

    [McpServerTool(Name = "mrna_codon_score", Title = "MolTools — Joint Design Objective of a Coding Sequence (MFE, CAI, MFE - lambda * sum ln w)", ReadOnly = true), Description("Scores a given coding sequence with the LinearDesign objective (Zhang et al. 2023, eq. 3 and 5): dangle-free Turner 2004 MFE (kcal/mol), sum of ln w over all codons, CAI = exp(mean ln w) over ALL codons including Met, Trp and the stop codon (w = f / f_max within the synonymous family of the table; differs from the Sharp-Li / CodonW CAI of cai_from_organism_table, which excludes them), and objective = MFE - lambda * sum ln w. Coding sequence of at most 6000 nt, length a multiple of 3, DNA or RNA. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaCodonScoreResult mrna_codon_score(
        [Description("Coding sequence (DNA or RNA; T read as U), length a multiple of 3, at most 6000 nt.")] string coding_sequence,
        [Description("Codon usage: preset id (EColiK12 | Yeast | Human) or inline custom table of all 64 RNA codons with positive frequencies.")] CodonUsageTableInput target_organism,
        [Description("Weight lambda of the codon-adaptation term (finite; default 0).")] double lambda = 0.0)
    {
        RequireNotEmpty(coding_sequence, nameof(coding_sequence), "Coding sequence");
        var table = ResolveCodonUsageTable(target_organism);
        double sum = MrnaCodonStructure.CalculateSumLogAdaptiveness(coding_sequence, table);
        double cai = MrnaCodonStructure.CalculateCai(coding_sequence, table);
        double mfe = MrnaCodonStructure.CalculateMfeNoDangles(coding_sequence);
        if (!double.IsFinite(lambda))
            throw new System.ArgumentOutOfRangeException(nameof(lambda), lambda, "lambda must be finite.");
        double objective = mfe - lambda * sum;
        return new MrnaCodonScoreResult(mfe, cai, sum, objective, lambda, coding_sequence.Length / 3);
    }

    [McpServerTool(Name = "mrna_codon_count_codings", Title = "MolTools — Number of Synonymous Codings of a Protein (log10)", ReadOnly = true), Description("log10 of the number of mRNA coding sequences that encode a protein under the standard genetic code: the sum over residues of log10 of the codon degeneracy (A, G, P, T, V 4; C, D, E, F, H, K, N, Q, Y 2; I and the stop '*' 3; L, R, S 6; M, W 1; Zhang et al. 2023: 2.4 x 10^632 for the SARS-CoV-2 spike with its stop codon, log10 = 632.373). Protein one-letter, case-insensitive, 20 amino acids and '*'. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaCodingCountResult mrna_codon_count_codings(
        [Description("Protein, one-letter, case-insensitive (20 amino acids and '*').")] string protein)
    {
        if (protein is null)
            throw new System.ArgumentException("Protein cannot be null.", nameof(protein));
        return new MrnaCodingCountResult(MrnaCodonStructure.CountSynonymousCodingsLog10(protein), protein.Length);
    }

    #endregion
}
