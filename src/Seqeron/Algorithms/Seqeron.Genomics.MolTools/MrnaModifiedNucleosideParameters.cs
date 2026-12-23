namespace Seqeron.Genomics.MolTools;

/// <summary>
/// Nearest-neighbour parameters of pseudouridine (Psi) - adenosine pairs, Hudson GA, Bloomingdale RJ, Znosko BM (2013)
/// RNA 19:1474-1482, Table 3 (doi:10.1261/rna.039610.113, PMC3851715), dG37 in kcal/mol at 37 C (310.15 K).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Key format <c>XY/X'Y'</c> = 5'-XY-3' over 3'-X'Y'-5' (the same convention as
/// <see cref="Turner2004Parameters.StackingEnergies"/>) with <c>P</c> = Psi, e.g. <c>"AP/UA"</c>. A doublet read from the
/// other strand is the same parameter. Only these eight Psi-A doublets and the terminal Psi-A term are published;
/// m1Psi, m5C and 5moU have no opened experimental nearest-neighbour set and are not parameterised here.
/// </remarks>
public static class MrnaModifiedNucleosideParameters
{
    /// <summary>The eight Psi-A stacking free energies dG37 (kcal/mol) of Hudson et al. 2013, Table 3.</summary>
    public static readonly IReadOnlyDictionary<string, double> PseudouridineStackEnergies = new Dictionary<string, double>
    {
        { "AP/UA", -2.80 },
        { "CP/GA", -2.77 },
        { "GP/CA", -3.29 },
        { "UP/AA", -1.62 },
        { "PA/AU", -2.10 },
        { "PC/AG", -2.49 },
        { "PG/AC", -2.20 },
        { "PU/AA", -2.74 },
    };

    /// <summary>Terminal Psi-A pair penalty dG37 = +0.31 kcal/mol (Hudson et al. 2013, Table 3), replacing the 0.45 of a terminal U-A pair.</summary>
    public static readonly double PseudouridineTerminalPenalty = 0.31;

    /// <summary>Initiation term of the duplex nearest-neighbour prediction, 4.09 kcal/mol (Hudson et al. 2013, Methods, Eq. 5; Xia et al. 1998).</summary>
    internal const double DuplexInitiation = 4.09;
}
