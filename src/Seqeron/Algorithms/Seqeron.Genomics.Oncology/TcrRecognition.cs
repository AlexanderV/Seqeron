using System.Collections.ObjectModel;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// TCR-recognition features of a peptide-MHC class I complex (NEO-TCR-001, gap-analysis item 51): the Calis et al. (2013)
/// position-weighted immunogenicity score (log-enrichment of the residue x importance of its position, anchor positions
/// masked), the per-length position-importance table, and the mutant-versus-wild-type comparison of the TCR-facing
/// positions. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Model (Calis 2013, Suppl. Table S1, formula 1): S(H,L) = sum over p of E[aa(L,p)] x I[p] x M(H,p), where E is the natural
/// log of the amino-acid frequency ratio in immunogenic versus non-immunogenic non-anchor positions, I the Kullback-Leibler
/// importance of position p (P3 .10, P4 .31, P5 .30, P6 .29, P7 .26, P8 .18; P1, P2, P9 not estimable = 0) and M = 0 at the
/// anchor positions of the HLA molecule. Constants, the length rule for L != 9, the default mask (P1, P2, C-terminus) and the
/// 45 allele masks are those of the original IEDB Class I Immunogenicity tool 3.0
/// (https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz). The model was fitted on 9-mers
/// (600 immunogenic and 181 non-immunogenic peptides); cross-validated AUC is about 0.65, so the score is a weak ranking
/// feature and never a decision rule. Lengths other than 9 follow the tool's convention (extra central positions weighted
/// 0.30; 8-mers N-terminus aligned), which is not a published result. Source: Calis JJA et al. (2013) PLoS Comput Biol
/// 9(10):e1003266, https://doi.org/10.1371/journal.pcbi.1003266.
/// </remarks>
public static class TcrRecognition
{
    /// <summary>Shortest accepted peptide (class I presented-peptide window; ASSUMPTION 1 of NEO-TCR-001).</summary>
    public const int MinPeptideLength = 8;

    /// <summary>Longest accepted peptide (class I presented-peptide window; ASSUMPTION 1 of NEO-TCR-001).</summary>
    public const int MaxPeptideLength = 14;

    private const string Alphabet = "ACDEFGHIKLMNPQRSTVWY";
    private const double ExtraCentralPositionImportance = 0.30; // IEDB tool 3.0: pepweight = I[:5] + (L-9) x [0.30] + I[5:]

    private static readonly double[] NineMerImportance = { 0.00, 0.00, 0.10, 0.31, 0.30, 0.29, 0.26, 0.18, 0.00 };

    /// <summary>
    /// Log-enrichment scores E of the 20 amino acids (Calis 2013 Suppl. Table S1, left; identical to the IEDB tool's
    /// <c>immunoscale</c>), key = upper-case one-letter code. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static IReadOnlyDictionary<char, double> LogEnrichmentScores { get; } = new ReadOnlyDictionary<char, double>(
        new Dictionary<char, double>
        {
            ['A'] = 0.127, ['C'] = -0.175, ['D'] = 0.072, ['E'] = 0.325, ['F'] = 0.380,
            ['G'] = 0.110, ['H'] = 0.105, ['I'] = 0.432, ['K'] = -0.700, ['L'] = -0.036,
            ['M'] = -0.570, ['N'] = -0.021, ['P'] = -0.036, ['Q'] = -0.376, ['R'] = 0.168,
            ['S'] = -0.537, ['T'] = 0.126, ['V'] = 0.134, ['W'] = 0.719, ['Y'] = -0.012,
        });

    /// <summary>
    /// Position importance (Kullback-Leibler divergence) of a 9-mer, P1..P9: { 0, 0, .10, .31, .30, .29, .26, .18, 0 }
    /// (Calis 2013 Table 2 / Suppl. Table S1, right; NA = 0). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static IReadOnlyList<double> NineMerPositionImportance { get; } = Array.AsReadOnly((double[])NineMerImportance.Clone());

    /// <summary>
    /// The 45 allele-specific anchor masks (1-based absolute positions) of the IEDB Class I Immunogenicity tool 3.0, key as
    /// printed by the tool (for example "HLA-A0201", "H-2-Kb"). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static IReadOnlyDictionary<string, IReadOnlyList<int>> AlleleAnchorPositions { get; } = BuildAlleleTable();

    private static ReadOnlyDictionary<string, IReadOnlyList<int>> BuildAlleleTable()
    {
        var masks = new (string Allele, int[] Mask)[]
        {
            ("H-2-Db", new[] { 2, 5, 9 }), ("H-2-Dd", new[] { 2, 3, 5 }), ("H-2-Kb", new[] { 2, 3, 9 }),
            ("H-2-Kd", new[] { 2, 5, 9 }), ("H-2-Kk", new[] { 2, 8, 9 }), ("H-2-Ld", new[] { 2, 5, 9 }),
            ("HLA-A0101", new[] { 2, 3, 9 }), ("HLA-A0201", new[] { 1, 2, 9 }), ("HLA-A0202", new[] { 1, 2, 9 }),
            ("HLA-A0203", new[] { 1, 2, 9 }), ("HLA-A0206", new[] { 1, 2, 9 }), ("HLA-A0211", new[] { 1, 2, 9 }),
            ("HLA-A0301", new[] { 1, 2, 9 }), ("HLA-A1101", new[] { 1, 2, 9 }), ("HLA-A2301", new[] { 2, 7, 9 }),
            ("HLA-A2402", new[] { 2, 7, 9 }), ("HLA-A2601", new[] { 1, 2, 9 }), ("HLA-A2902", new[] { 2, 7, 9 }),
            ("HLA-A3001", new[] { 1, 3, 9 }), ("HLA-A3002", new[] { 2, 7, 9 }), ("HLA-A3101", new[] { 1, 2, 9 }),
            ("HLA-A3201", new[] { 1, 2, 9 }), ("HLA-A3301", new[] { 1, 2, 9 }), ("HLA-A6801", new[] { 1, 2, 9 }),
            ("HLA-A6802", new[] { 1, 2, 9 }), ("HLA-A6901", new[] { 1, 2, 9 }), ("HLA-B0702", new[] { 1, 2, 9 }),
            ("HLA-B0801", new[] { 2, 5, 9 }), ("HLA-B1501", new[] { 1, 2, 9 }), ("HLA-B1502", new[] { 1, 2, 9 }),
            ("HLA-B1801", new[] { 1, 2, 9 }), ("HLA-B2705", new[] { 2, 3, 9 }), ("HLA-B3501", new[] { 1, 2, 9 }),
            ("HLA-B3901", new[] { 1, 2, 9 }), ("HLA-B4001", new[] { 1, 2, 9 }), ("HLA-B4002", new[] { 1, 2, 9 }),
            ("HLA-B4402", new[] { 2, 3, 9 }), ("HLA-B4403", new[] { 2, 3, 9 }), ("HLA-B4501", new[] { 1, 2, 9 }),
            ("HLA-B4601", new[] { 1, 2, 9 }), ("HLA-B5101", new[] { 1, 2, 9 }), ("HLA-B5301", new[] { 1, 2, 9 }),
            ("HLA-B5401", new[] { 1, 2, 9 }), ("HLA-B5701", new[] { 1, 2, 9 }), ("HLA-B5801", new[] { 1, 2, 9 }),
        };
        var dict = new Dictionary<string, IReadOnlyList<int>>(masks.Length, StringComparer.Ordinal);
        foreach (var (allele, mask) in masks)
            dict[allele] = Array.AsReadOnly(mask);
        return new ReadOnlyDictionary<string, IReadOnlyList<int>>(dict);
    }

    /// <summary>
    /// Position importance I_p for a peptide of the given length, index 0 = P1 (IEDB tool 3.0 length rule): L &lt;= 9 takes the
    /// first L weights of the 9-mer vector; L &gt; 9 is I[P1..P5], then (L-9) extra positions of 0.30, then the last four weights
    /// aligned to the C-terminus. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Length outside 8-14.</exception>
    public static IReadOnlyList<double> GetPositionImportance(int peptideLength)
    {
        ValidateLength(peptideLength);
        return Array.AsReadOnly(Weights(peptideLength));
    }

    /// <summary>
    /// Default anchor positions (1-based) of the IEDB tool: P1, P2 and the C-terminus. Research-grade, alpha, not for
    /// clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Length outside 8-14.</exception>
    public static IReadOnlyList<int> GetDefaultAnchorPositions(int peptideLength)
    {
        ValidateLength(peptideLength);
        return Array.AsReadOnly(new[] { 1, 2, peptideLength });
    }

    /// <summary>
    /// Looks an allele up in <see cref="AlleleAnchorPositions"/> after stripping '*' and ':' (IEDB tool convention); the
    /// lookup is case-sensitive as in the tool. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static bool TryGetAlleleAnchorPositions(string allele, out IReadOnlyList<int> anchorPositions)
    {
        ArgumentNullException.ThrowIfNull(allele);
        string key = allele.Replace("*", string.Empty, StringComparison.Ordinal).Replace(":", string.Empty, StringComparison.Ordinal);
        if (AlleleAnchorPositions.TryGetValue(key, out var mask))
        {
            anchorPositions = mask;
            return true;
        }
        anchorPositions = Array.Empty<int>();
        return false;
    }

    /// <summary>
    /// Calis 2013 immunogenicity score with the default anchor mask (P1, P2, C-terminus). Positive = more like immunogenic
    /// peptides; a weak ranking feature (AUC about 0.65), not a probability. Research-grade, alpha, not for clinical or
    /// diagnostic use.
    /// </summary>
    public static double CalculateImmunogenicityScore(string peptide)
    {
        string p = NormalizePeptide(peptide);
        return Sum(p, DefaultMask(p.Length));
    }

    /// <summary>
    /// Immunogenicity score with explicit 1-based masked positions, which replace the default mask completely (the tool's
    /// <c>--custom_mask</c>). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static double CalculateImmunogenicityScore(string peptide, IReadOnlyCollection<int> maskedPositions)
    {
        string p = NormalizePeptide(peptide);
        return Sum(p, ValidateMask(maskedPositions, p.Length));
    }

    /// <summary>
    /// Immunogenicity score with the allele-specific anchor mask of the IEDB tool (absolute positions: the mask of a
    /// 10-mer masks P9, not the C-terminus). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentException">Unknown allele.</exception>
    public static double CalculateImmunogenicityScore(string peptide, string allele)
    {
        string p = NormalizePeptide(peptide);
        return Sum(p, ValidateMask(AlleleMask(allele), p.Length));
    }

    /// <summary>One residue of a peptide: importance, log enrichment and contribution to the score.</summary>
    public readonly record struct TcrFacingPosition(int Position, char Residue, double Importance, double LogEnrichment,
                                                    bool IsMasked, double Contribution);

    /// <summary>
    /// Itemised score: one row per residue (1-based position), Contribution = IsMasked ? 0 : Importance x LogEnrichment;
    /// the contributions sum to <see cref="CalculateImmunogenicityScore(string, IReadOnlyCollection{int})"/>. A null mask
    /// selects the default anchors. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static IReadOnlyList<TcrFacingPosition> GetPositionContributions(string peptide, IReadOnlyCollection<int>? maskedPositions = null)
    {
        string p = NormalizePeptide(peptide);
        return Itemise(p, maskedPositions is null ? DefaultMask(p.Length) : ValidateMask(maskedPositions, p.Length));
    }

    /// <summary>One substituted position of a mutant-versus-wild-type comparison.</summary>
    public readonly record struct TcrSubstitution(int Position, char WildTypeResidue, char MutantResidue,
                                                  double Importance, bool IsScoredPosition, double ScoreDelta);

    /// <summary>Scores of both peptides, their difference and the substituted positions.</summary>
    public readonly record struct TcrSubstitutionAnalysis(double WildTypeScore, double MutantScore, double DeltaScore,
                                                          IReadOnlyList<TcrSubstitution> Substitutions);

    /// <summary>
    /// Compares equal-length wild-type and mutant peptides. IsScoredPosition = !masked and Importance &gt; 0;
    /// ScoreDelta_p = Importance_p x (E[mutant] - E[wild type]) at scored positions, else 0; DeltaScore = MutantScore -
    /// WildTypeScore. Derived arithmetic of the published score (no threshold is shipped). A null mask selects the default
    /// anchors. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentException">Peptides of different length.</exception>
    public static TcrSubstitutionAnalysis AnalyzeSubstitution(string wildTypePeptide, string mutantPeptide,
                                                              IReadOnlyCollection<int>? maskedPositions = null)
    {
        string wt = NormalizePeptide(wildTypePeptide);
        string mut = NormalizePeptide(mutantPeptide);
        RequireEqualLength(wt, mut);
        return Analyze(wt, mut, maskedPositions is null ? DefaultMask(wt.Length) : ValidateMask(maskedPositions, wt.Length));
    }

    /// <summary>
    /// <see cref="AnalyzeSubstitution(string, string, IReadOnlyCollection{int}?)"/> with the allele-specific anchor mask.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <exception cref="ArgumentException">Peptides of different length or unknown allele.</exception>
    public static TcrSubstitutionAnalysis AnalyzeSubstitution(string wildTypePeptide, string mutantPeptide, string allele)
    {
        string wt = NormalizePeptide(wildTypePeptide);
        string mut = NormalizePeptide(mutantPeptide);
        RequireEqualLength(wt, mut);
        return Analyze(wt, mut, ValidateMask(AlleleMask(allele), wt.Length));
    }

    #region Helpers

    private static TcrSubstitutionAnalysis Analyze(string wt, string mut, HashSet<int> mask)
    {
        double[] w = Weights(wt.Length);
        var subs = new List<TcrSubstitution>();
        for (int i = 0; i < wt.Length; i++)
        {
            if (wt[i] == mut[i]) continue;
            bool scored = !mask.Contains(i + 1) && w[i] > 0;
            double delta = scored ? w[i] * (LogEnrichmentScores[mut[i]] - LogEnrichmentScores[wt[i]]) : 0.0;
            subs.Add(new TcrSubstitution(i + 1, wt[i], mut[i], w[i], scored, delta));
        }
        double s1 = Sum(wt, mask);
        double s2 = Sum(mut, mask);
        return new TcrSubstitutionAnalysis(s1, s2, s2 - s1, subs.AsReadOnly());
    }

    private static List<TcrFacingPosition> Itemise(string p, HashSet<int> mask)
    {
        double[] w = Weights(p.Length);
        var rows = new List<TcrFacingPosition>(p.Length);
        for (int i = 0; i < p.Length; i++)
        {
            double e = LogEnrichmentScores[p[i]];
            bool masked = mask.Contains(i + 1);
            rows.Add(new TcrFacingPosition(i + 1, p[i], w[i], e, masked, masked ? 0.0 : w[i] * e));
        }
        return rows;
    }

    private static double Sum(string p, HashSet<int> mask)
    {
        double[] w = Weights(p.Length);
        double s = 0;
        for (int i = 0; i < p.Length; i++)
            if (!mask.Contains(i + 1))
                s += w[i] * LogEnrichmentScores[p[i]];
        return s;
    }

    private static double[] Weights(int length)
    {
        if (length <= 9)
            return NineMerImportance.Take(length).ToArray();
        var w = new List<double>(length);
        w.AddRange(NineMerImportance.Take(5));
        for (int i = 0; i < length - 9; i++) w.Add(ExtraCentralPositionImportance);
        w.AddRange(NineMerImportance.Skip(5));
        return w.ToArray();
    }

    private static HashSet<int> DefaultMask(int length) => new() { 1, 2, length };

    private static IReadOnlyCollection<int> AlleleMask(string allele)
    {
        if (!TryGetAlleleAnchorPositions(allele, out var mask))
            throw new ArgumentException($"Allele {allele} is not available.", nameof(allele));
        return (IReadOnlyCollection<int>)mask;
    }

    private static HashSet<int> ValidateMask(IReadOnlyCollection<int> positions, int length)
    {
        ArgumentNullException.ThrowIfNull(positions);
        foreach (int pos in positions)
            if (pos < 1 || pos > length)
                throw new ArgumentOutOfRangeException(nameof(positions), pos, $"Masked position must be within 1..{length}.");
        return new HashSet<int>(positions);
    }

    private static void RequireEqualLength(string wt, string mut)
    {
        if (wt.Length != mut.Length)
            throw new ArgumentException("Wild-type and mutant peptides must have the same length.", nameof(mut));
    }

    private static void ValidateLength(int length)
    {
        if (length < MinPeptideLength || length > MaxPeptideLength)
            throw new ArgumentOutOfRangeException(nameof(length), length,
                $"Peptide length must be within {MinPeptideLength}..{MaxPeptideLength}.");
    }

    private static string NormalizePeptide(string peptide)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        if (peptide.Length == 0)
            throw new ArgumentException("Peptide must not be empty.", nameof(peptide));
        string p = peptide.ToUpperInvariant();
        for (int i = 0; i < p.Length; i++)
            if (!Alphabet.Contains(p[i]))
                throw new ArgumentException($"Peptide '{peptide}' contains an invalid character '{p[i]}' at position {i + 1}.", nameof(peptide));
        ValidateLength(p.Length);
        return p;
    }

    #endregion
}
