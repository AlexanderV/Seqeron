using System.Collections.ObjectModel;
using System.Text;

namespace Seqeron.Genomics.MolTools;

/// <summary>
/// Class of an epitope linker / spacer.
/// </summary>
public enum LinkerClass
{
    /// <summary>Gly/Ser flexible linker (Chen 2013; pVACvector; Aguilar-Gurrieri 2023).</summary>
    Flexible,
    /// <summary>Rigid alpha-helical linker EAAAK (Arai 2001 via Chen 2013).</summary>
    Rigid,
    /// <summary>Proteasomal cleavage-directing spacer (Schubert 2016; Aguilar-Gurrieri 2023).</summary>
    CleavageDirecting,
    /// <summary>Helper-epitope spacer that disrupts junctional epitopes (pVACvector; Invencao 2021).</summary>
    HelperEpitopeSpacer,
    /// <summary>Optimised spacer designed for a specific string-of-beads construct (Schubert 2016 Fig. 2).</summary>
    DesignedSpacer,
    /// <summary>Spacer candidate tested by pVACvector with no class stated by the source.</summary>
    Candidate,
}

/// <summary>
/// A catalogued epitope linker. <paramref name="Source"/> is the citation of an opened source.
/// </summary>
public sealed record EpitopeLinker(string Sequence, LinkerClass Class, string Source);

/// <summary>
/// A polyepitope string-of-beads construct. Spans are 0-based, end-exclusive; a "no spacer" junction has an empty span.
/// </summary>
public sealed record LinkedConstruct(
    string Sequence,
    IReadOnlyList<(int Start, int End)> EpitopeSpans,
    IReadOnlyList<(int Start, int End)> LinkerSpans);

/// <summary>
/// Epitope linker library and polyepitope junction assembly for mRNA string-of-beads vaccines.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <para>N epitopes are joined by N-1 spacers, a spacer of length 0 being legal; neo-epitopes are the windows of
/// e_i + s_ij + e_j that span a junction (Schubert &amp; Kohlbacher 2016, Genome Med 8:9, doi:10.1186/s13073-016-0263-6).</para>
/// <para>The pVACvector default spacer list (with "None" = no spacer) is taken from pVACtools
/// <c>run_argument_parser.py</c> (https://github.com/griffithlab/pVACtools). Flexible (GGGGS)n and rigid A(EAAAK)nA
/// linkers follow Chen, Zaro and Shen 2013, Adv Drug Deliv Rev 65:1357 (Arai 2001 via Chen). Alanine-based and Gly-Ser
/// spacers follow Aguilar-Gurrieri 2023, Cancer Immunol Immunother (doi:10.1007/s00262-023-03409-3).</para>
/// <para>Spacer optimisation and cleavage/immunogenicity scoring are out of scope (they need predictors).
/// KK and HEYGAGVV are deliberately absent: no opened source.</para>
/// </remarks>
public static class MrnaLinkerLibrary
{
    private const string StandardAminoAcids = "ACDEFGHIKLMNPQRSTVWY";
    private const string NoneToken = "None";

    private const string SrcPvacvector = "pVACvector default spacer list (pVACtools run_argument_parser.py)";
    private const string SrcChen = "Chen, Zaro, Shen 2013, Adv Drug Deliv Rev 65:1357";
    private const string SrcAguilar = "Aguilar-Gurrieri et al. 2023, Cancer Immunol Immunother";
    private const string SrcSchubert = "Schubert & Kohlbacher 2016, Genome Med 8:9";

    private static readonly ReadOnlyCollection<EpitopeLinker> CatalogueList = new(new List<EpitopeLinker>
    {
        new("GGS", LinkerClass.Flexible, SrcPvacvector),
        new("GGGS", LinkerClass.Flexible, SrcAguilar),
        new("GGGGS", LinkerClass.Flexible, SrcChen),
        new("EAAAK", LinkerClass.Rigid, SrcChen + " (Arai 2001)"),
        new("AAY", LinkerClass.CleavageDirecting, SrcSchubert + "; " + SrcPvacvector + "; Brinkman 2007 Vaccine"),
        new("AAA", LinkerClass.CleavageDirecting, SrcAguilar),
        new("AAL", LinkerClass.CleavageDirecting, SrcAguilar + "; " + SrcPvacvector),
        new("ADL", LinkerClass.CleavageDirecting, SrcAguilar),
        new("A", LinkerClass.CleavageDirecting, SrcAguilar),
        new("ALL", LinkerClass.CleavageDirecting, SrcSchubert + " (Levy et al. spacers); Invencao 2021"),
        new("SSL", LinkerClass.CleavageDirecting, SrcSchubert + " (Levy et al. spacers); Invencao 2021"),
        new("GPGPG", LinkerClass.HelperEpitopeSpacer, SrcPvacvector + "; Invencao 2021 Hum Vaccin Immunother 17:3855"),
        new("HH", LinkerClass.DesignedSpacer, SrcSchubert + " Fig. 2"),
        new("HDH", LinkerClass.DesignedSpacer, SrcSchubert + " Fig. 2"),
        new("HHHH", LinkerClass.Candidate, SrcPvacvector),
        new("HHAA", LinkerClass.Candidate, SrcPvacvector),
        new("HHC", LinkerClass.Candidate, SrcPvacvector),
        new("HHH", LinkerClass.Candidate, SrcPvacvector),
        new("HHHD", LinkerClass.Candidate, SrcPvacvector),
        new("HHL", LinkerClass.Candidate, SrcPvacvector),
        new("HHHC", LinkerClass.Candidate, SrcPvacvector),
    });

    private static readonly ReadOnlyCollection<string> PvacvectorSpacers = new(new List<string>
    {
        "None", "AAY", "HHHH", "GGS", "GPGPG", "HHAA", "AAL", "HH", "HHC", "HHH", "HHHD", "HHL", "HHHC",
    });

    /// <summary>All catalogued linkers (21 entries, each with the citation of an opened source).</summary>
    public static IReadOnlyList<EpitopeLinker> Catalogue => CatalogueList;

    /// <summary>The pVACvector default spacer list in its published order; "None" means no spacer.</summary>
    public static IReadOnlyList<string> PvacvectorDefaultSpacers => PvacvectorSpacers;

    /// <summary>Finds a catalogued linker by sequence (case-insensitive); null when absent.</summary>
    public static EpitopeLinker? Find(string sequence)
    {
        if (string.IsNullOrEmpty(sequence)) return null;
        return CatalogueList.FirstOrDefault(e => string.Equals(e.Sequence, sequence, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>Returns the catalogued linkers of one class.</summary>
    public static IReadOnlyList<EpitopeLinker> GetByClass(LinkerClass linkerClass) =>
        CatalogueList.Where(e => e.Class == linkerClass).ToList().AsReadOnly();

    /// <summary>Builds the flexible linker (GGGGS)n (Chen 2013).</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="repeats"/> is below 1.</exception>
    public static string BuildFlexibleLinker(int repeats)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(repeats, 1);
        return string.Concat(Enumerable.Repeat("GGGGS", repeats));
    }

    /// <summary>Builds the rigid linker A(EAAAK)nA, n = 2..5 (Arai 2001 via Chen 2013).</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="repeats"/> is outside 2..5.</exception>
    public static string BuildRigidLinker(int repeats)
    {
        if (repeats < 2 || repeats > 5)
            throw new ArgumentOutOfRangeException(nameof(repeats), repeats, "A(EAAAK)nA is defined for n = 2..5 (Arai 2001 via Chen 2013).");
        return "A" + string.Concat(Enumerable.Repeat("EAAAK", repeats)) + "A";
    }

    /// <summary>
    /// Joins N epitopes with N-1 linkers. A linker of "None" (case-insensitive) or "" is no spacer.
    /// </summary>
    /// <exception cref="ArgumentException">Null/empty/invalid input or wrong linker count.</exception>
    public static LinkedConstruct Join(IReadOnlyList<string> epitopes, IReadOnlyList<string> linkers)
    {
        ArgumentNullException.ThrowIfNull(epitopes);
        ArgumentNullException.ThrowIfNull(linkers);
        if (epitopes.Count == 0) throw new ArgumentException("At least one epitope is required.", nameof(epitopes));
        if (linkers.Count != epitopes.Count - 1)
            throw new ArgumentException($"{epitopes.Count} epitopes need {epitopes.Count - 1} linkers, got {linkers.Count}.", nameof(linkers));

        var epitopeSeqs = epitopes.Select(e => NormalizePeptide(e, nameof(epitopes), allowEmpty: false)).ToArray();
        var linkerSeqs = linkers.Select(l => IsNone(l) ? string.Empty : NormalizePeptide(l, nameof(linkers), allowEmpty: true)).ToArray();

        var sb = new StringBuilder();
        var epitopeSpans = new List<(int, int)>(epitopeSeqs.Length);
        var linkerSpans = new List<(int, int)>(linkerSeqs.Length);
        for (int i = 0; i < epitopeSeqs.Length; i++)
        {
            int start = sb.Length;
            sb.Append(epitopeSeqs[i]);
            epitopeSpans.Add((start, sb.Length));
            if (i < linkerSeqs.Length)
            {
                int ls = sb.Length;
                sb.Append(linkerSeqs[i]);
                linkerSpans.Add((ls, sb.Length));
            }
        }

        return new LinkedConstruct(sb.ToString(), epitopeSpans.AsReadOnly(), linkerSpans.AsReadOnly());
    }

    /// <summary>Joins N epitopes with the same linker at every junction ("None" or "" = no spacer).</summary>
    public static LinkedConstruct Join(IReadOnlyList<string> epitopes, string uniformLinker)
    {
        ArgumentNullException.ThrowIfNull(epitopes);
        ArgumentNullException.ThrowIfNull(uniformLinker);
        var linkers = Enumerable.Repeat(uniformLinker, Math.Max(0, epitopes.Count - 1)).ToArray();
        return Join(epitopes, linkers);
    }

    /// <summary>
    /// Enumerates the k-mers of left + linker + right that span a junction: windows lying entirely inside the left
    /// or the right epitope are excluded (Schubert &amp; Kohlbacher 2016). Start is 0-based in the joined string.
    /// </summary>
    /// <exception cref="ArgumentException">Invalid sequences or k below 1.</exception>
    public static IReadOnlyList<(int Start, int Length, string Peptide)> GetJunctionKmers(string left, string linker, string right, int k)
    {
        if (k < 1) throw new ArgumentOutOfRangeException(nameof(k), k, "k must be at least 1.");
        string l = NormalizePeptide(left, nameof(left), allowEmpty: false);
        string s = IsNone(linker) ? string.Empty : NormalizePeptide(linker, nameof(linker), allowEmpty: true);
        string r = NormalizePeptide(right, nameof(right), allowEmpty: false);

        string whole = l + s + r;
        var result = new List<(int, int, string)>();
        for (int start = 0; start + k <= whole.Length; start++)
        {
            bool insideLeft = start + k <= l.Length;
            bool insideRight = start >= l.Length + s.Length;
            if (!insideLeft && !insideRight)
                result.Add((start, k, whole.Substring(start, k)));
        }

        return result.AsReadOnly();
    }

    private static bool IsNone(string? linker) =>
        linker is not null && string.Equals(linker, NoneToken, StringComparison.OrdinalIgnoreCase);

    private static string NormalizePeptide(string? value, string paramName, bool allowEmpty)
    {
        if (value is null) throw new ArgumentNullException(paramName);
        if (value.Length == 0)
        {
            if (allowEmpty) return value;
            throw new ArgumentException("Sequence must not be empty.", paramName);
        }

        // ASCII-only case folding: ToUpperInvariant would map e.g. U+017F (long s) to 'S' and accept a non-amino-acid letter.
        var upper = new StringBuilder(value.Length);
        foreach (char c in value)
        {
            char u = c is >= 'a' and <= 'z' ? (char)(c - 32) : c;
            if (StandardAminoAcids.IndexOf(u) < 0)
                throw new ArgumentException($"Residue '{c}' is outside the 20 standard amino acids.", paramName);
            upper.Append(u);
        }

        return upper.ToString();
    }
}
