using System.Text;

namespace Seqeron.Genomics.Oncology;

public static partial class MutantProteinBuilder
{
    #region FormatHgvsProtein

    /// <summary>
    /// Pure HGVS protein-level formatter (den Dunnen et al. 2016, Hum Mutat 37:564, doi:10.1002/humu.22981;
    /// https://hgvs-nomenclature.org/stable/recommendations/protein/). Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <remarks>
    /// Classification of the pair (<paramref name="wt"/>, <paramref name="mutant"/>), both one-letter without a terminal stop, except that a
    /// stop-loss mutant whose read-through ends at a stop codon carries that terminal <c>*</c>:
    /// <list type="bullet">
    /// <item><description>equal: silent <c>p.Cys188=</c>; at <c>position = wt.Length + 1</c> the retained stop <c>p.Ter767=</c> (VEP <c>ref.start."="</c>);</description></item>
    /// <item><description>equal length: one changed residue = substitution <c>p.Val600Glu</c>; consecutive or spaced changes = one <c>delins</c> <c>p.Arg76_Cys77delinsSerTrp</c> (a synonymous neighbour does not enter the name);</description></item>
    /// <item><description>mutant is the proper prefix of <paramref name="wt"/> of length <c>position - 1</c>: nonsense = substitution to <c>Ter</c> (<c>p.Trp24Ter</c>, never <c>fs</c>);</description></item>
    /// <item><description>mutant extends <paramref name="wt"/> at <c>position = wt.Length + 1</c>: <c>p.Ter110GlnextTer17</c> (k = residues added), <c>extTer?</c> when no terminal <c>*</c> is present;</description></item>
    /// <item><description>anything else: a general <c>delins</c>.</description></item>
    /// </list>
    /// The stop is written <c>Ter</c> (three-letter) or <c>*</c> (one-letter), never <c>Xaa</c>.
    /// </remarks>
    /// <param name="wt">Wild-type protein, one-letter.</param>
    /// <param name="mutant">Mutant protein, one-letter.</param>
    /// <param name="position">1-based residue number of the first changed residue; <c>wt.Length + 1</c> for a change of the stop codon.</param>
    /// <param name="oneLetter">One-letter residues (<c>p.V600E</c>, <c>p.W24*</c>).</param>
    /// <param name="predicted">Wrap the description in parentheses, <c>p.(Trp24Cys)</c> (HGVS: predicted consequences).</param>
    /// <returns>The HGVS protein description.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="wt"/> or <paramref name="mutant"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="position"/> is outside [1, wt.Length + 1].</exception>
    public static string FormatHgvsProtein(string wt, string mutant, int position, bool oneLetter = false, bool predicted = false)
    {
        ArgumentNullException.ThrowIfNull(wt);
        ArgumentNullException.ThrowIfNull(mutant);
        if (position < 1 || position > wt.Length + 1)
            throw new ArgumentOutOfRangeException(nameof(position), position, $"The position must be in [1, {wt.Length + 1}].");

        string body = Describe(wt, mutant, position, oneLetter);
        return predicted ? $"p.({body})" : $"p.{body}";
    }

    private static string Residue(char aminoAcid, bool oneLetter)
    {
        if (oneLetter)
            return aminoAcid.ToString();
        return aminoAcid switch
        {
            '*' => "Ter",
            'X' => "Xaa",
            'U' => "Sec",
            'O' => "Pyl",
            'B' => "Asx",
            'Z' => "Glx",
            'J' => "Xle",
            _ => ProteinSequence.Properties.TryGetValue(aminoAcid, out var properties) ? properties.ThreeLetterCode : throw new ArgumentException($"Unknown amino acid '{aminoAcid}'."),
        };
    }

    private static string Residues(string aminoAcids, bool oneLetter)
    {
        if (oneLetter)
            return aminoAcids;
        var sb = new StringBuilder();
        foreach (char aa in aminoAcids)
            sb.Append(Residue(aa, false));
        return sb.ToString();
    }

    private static string Describe(string wt, string mutant, int position, bool oneLetter)
    {
        bool terminalStop = mutant.EndsWith('*');
        string core = terminalStop ? mutant[..^1] : mutant;
        string StopOrResidue(int p) => p > wt.Length ? Residue('*', oneLetter) : Residue(wt[p - 1], oneLetter);

        if (core == wt)
            return $"{StopOrResidue(position)}{position}=";
        if (core.Length > wt.Length && core.StartsWith(wt, StringComparison.Ordinal) && position == wt.Length + 1)
            return DescribeExtension(wt, core, terminalStop, position, oneLetter);
        if (core.Length == position - 1 && core.Length < wt.Length && wt.StartsWith(core, StringComparison.Ordinal) && !terminalStop)
            return $"{Residue(wt[position - 1], oneLetter)}{position}{Residue('*', oneLetter)}";
        if (core.Length == wt.Length)
            return DescribeSubstitution(wt, core, oneLetter);
        return DescribeGeneral(wt, mutant, oneLetter);
    }

    // p.Ter110GlnextTer17 / p.*110Glnext*17; k = number of residues added; ? when the read-through meets no stop.
    private static string DescribeExtension(string wt, string core, bool terminalStop, int position, bool oneLetter)
    {
        string stop = Residue('*', oneLetter);
        string count = terminalStop ? (core.Length - wt.Length).ToString(System.Globalization.CultureInfo.InvariantCulture) : "?";
        return $"{stop}{position}{Residue(core[wt.Length], oneLetter)}ext{stop}{count}";
    }

    // One changed residue: substitution; several: one delins from the first to the last changed residue.
    private static string DescribeSubstitution(string wt, string mutant, bool oneLetter)
    {
        int first = Enumerable.Range(0, wt.Length).First(i => wt[i] != mutant[i]);
        int last = Enumerable.Range(0, wt.Length).Last(i => wt[i] != mutant[i]);
        if (first == last)
            return $"{Residue(wt[first], oneLetter)}{first + 1}{Residue(mutant[first], oneLetter)}";
        return $"{Residue(wt[first], oneLetter)}{first + 1}_{Residue(wt[last], oneLetter)}{last + 1}delins{Residues(mutant[first..(last + 1)], oneLetter)}";
    }

    // Any other pair (for example a missense followed by a stop): delins of the differing middle part, the stop written Ter / *.
    private static string DescribeGeneral(string wt, string mutant, bool oneLetter)
    {
        int prefix = 0;
        while (prefix < wt.Length && prefix < mutant.Length && wt[prefix] == mutant[prefix])
            prefix++;
        int suffix = 0;
        while (suffix < wt.Length - prefix && suffix < mutant.Length - prefix && wt[wt.Length - 1 - suffix] == mutant[mutant.Length - 1 - suffix])
            suffix++;

        int last = wt.Length - suffix - 1;
        string inserted = Residues(mutant[prefix..(mutant.Length - suffix)], oneLetter);
        if (last < prefix)
            return $"{Residue(wt[prefix - 1], oneLetter)}{prefix}_{Residue(wt[prefix], oneLetter)}{prefix + 1}ins{inserted}";
        string range = last == prefix
            ? $"{Residue(wt[prefix], oneLetter)}{prefix + 1}"
            : $"{Residue(wt[prefix], oneLetter)}{prefix + 1}_{Residue(wt[last], oneLetter)}{last + 1}";
        return inserted.Length == 0 ? $"{range}del" : $"{range}delins{inserted}";
    }

    #endregion

    #region GenerateMutantPeptides

    /// <summary>
    /// Candidate neoantigen peptide windows of a mutant protein: for every length k in [<paramref name="minLength"/>,
    /// <paramref name="maxLength"/>] every k-mer of the mutant protein that spans the changed residue(s), paired with the wild-type
    /// k-mer at the same coordinates (pVACtools <c>fasta_generator.py</c>: flank = k - 1; clamped windows are shifted, not shortened;
    /// Hundal et al. 2020, Cancer Immunol Res 8:409). A single substituted residue is delegated to
    /// <see cref="OncologyAnalyzer.GenerateNeoantigenPeptides"/>; a delins uses the same rule over the span of changed residues.
    /// Only <see cref="MutantProteinStatus.Ok"/> results produce windows: pVACseq drops start loss, stop retained, synonymous, nonsense and
    /// stop loss. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="result">Result of <c>ApplyVariant</c>.</param>
    /// <param name="minLength">Shortest window (default 8).</param>
    /// <param name="maxLength">Longest window (default 14).</param>
    /// <returns>Windows ordered by length then start; empty unless the status is Ok.</returns>
    /// <exception cref="ArgumentException">The length range is invalid (min &lt; 1 or max &lt; min).</exception>
    public static IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> GenerateMutantPeptides(
        MutantProteinResult result,
        int minLength = OncologyAnalyzer.MhcClassIMinPeptideLength,
        int maxLength = OncologyAnalyzer.MhcClassIMaxPeptideLength)
    {
        if (minLength < 1)
            throw new ArgumentException($"Minimum peptide length must be at least 1; got {minLength}.", nameof(minLength));
        if (maxLength < minLength)
            throw new ArgumentException($"Maximum peptide length ({maxLength}) must be >= minimum ({minLength}).", nameof(maxLength));

        string? mutant = result.MutantProtein;
        string wt = result.WildTypeProtein;
        if (result.Status != MutantProteinStatus.Ok || mutant is null || string.IsNullOrEmpty(wt) || mutant.Length != wt.Length)
            return Array.Empty<OncologyAnalyzer.NeoantigenPeptide>();

        int first = Enumerable.Range(0, wt.Length).FirstOrDefault(i => wt[i] != mutant[i], -1);
        if (first < 0)
            return Array.Empty<OncologyAnalyzer.NeoantigenPeptide>();
        int last = Enumerable.Range(0, wt.Length).Last(i => wt[i] != mutant[i]);
        if (first == last)
            return OncologyAnalyzer.GenerateNeoantigenPeptides(wt, mutant[first], first + 1, minLength, maxLength);

        return SpanningWindows(wt, mutant, first, last, minLength, maxLength);
    }

    // Every k-mer overlapping the changed span [first, last] (0-based), fitting inside the protein.
    private static List<OncologyAnalyzer.NeoantigenPeptide> SpanningWindows(string wt, string mutant, int first, int last, int minLength, int maxLength)
    {
        var peptides = new List<OncologyAnalyzer.NeoantigenPeptide>();
        for (int k = minLength; k <= Math.Min(maxLength, wt.Length); k++)
        {
            for (int start = Math.Max(0, first - k + 1); start <= Math.Min(last, wt.Length - k); start++)
            {
                int offset = Math.Max(first, start) - start;
                peptides.Add(new OncologyAnalyzer.NeoantigenPeptide(k, start + 1, mutant.Substring(start, k), wt.Substring(start, k), offset));
            }
        }

        return peptides;
    }

    #endregion
}
