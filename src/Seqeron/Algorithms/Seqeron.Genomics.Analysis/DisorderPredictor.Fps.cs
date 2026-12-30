using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Analysis;

// fLPS: compositional-bias detection in proteins (Harrison PM (2017) "fLPS: Fast discovery of compositional biases for the protein
// universe", BMC Bioinformatics 18:476, doi:10.1186/s12859-017-1906-3). A low-probability subsequence (LPS) is a window whose count of
// one residue (SINGLE bias) exceeds what the binomial distribution allows at a P-value of 1e-3 for the background frequency of that
// residue; windows of 15-500 residues (default) are scanned in steps of three from the longest to the shortest, the best window of every
// overlapping family is kept after an inner search that refines it residue by residue, and overlapping SINGLE LPSs of different residues
// are merged into MULTIPLE-residue LPSs when the joint binomial P-value of the union (trimmed and extended as the reference does) is
// better. WHOLE-sequence biases are the residues whose count in the whole sequence is binomially improbable and above the background.
// Reference implementation: src/fLPS.c and src/tables.h of the fLPS package (BSD-3-clause; Resources/Flps/NOTICE.md), ported line by line
// (DisorderPredictor.Fps.Engine.cs); the oracle is the same source compiled with gcc (tools/review/oracles/B15/flps/). The binomial
// P-values use fLPS's own log10 n! table (six significant digits) and its precomputed threshold tables, as the program does.
public static partial class DisorderPredictor
{
    /// <summary>The background amino-acid composition of fLPS (<c>-c</c>).</summary>
    public enum CompositionalBiasBackground
    {
        /// <summary>Frequencies of a non-redundant set of SCOP domains (fLPS default, <c>-c domains</c>).</summary>
        Domains,

        /// <summary>Equal frequencies of 0.05 (<c>-c equal</c>).</summary>
        Equal,

        /// <summary>The caller's composition (<c>-c file</c>); residues not listed keep the domain frequency; the threshold table is recomputed.</summary>
        User,
    }

    /// <summary>The kind of compositional bias (the BIAS_TYPE column of fLPS).</summary>
    public enum CompositionalBiasKind
    {
        /// <summary>One residue type.</summary>
        Single,

        /// <summary>Several residue types merged.</summary>
        Multiple,

        /// <summary>The whole sequence.</summary>
        Whole,
    }

    /// <summary>The output format of fLPS (<c>-o</c>).</summary>
    public enum CompositionalBiasFormat
    {
        /// <summary>Tab-delimited rows, one per LPS (default).</summary>
        Short,

        /// <summary>Short columns plus the sum of log P, the core window and the N-terminal / LPS / C-terminal sequences.</summary>
        Long,

        /// <summary>FASTA with the residues of every LPS replaced by X and the LPSs listed in the header.</summary>
        Masked,
    }

    /// <summary>
    /// Options of <see cref="DetectCompositionalBias(string, string, FlpsOptions?)"/>, with the names and defaults of the fLPS command line.
    /// As in fLPS an out-of-range window is replaced by the default instead of being rejected: a minimum outside 5..1000 becomes 15,
    /// a maximum outside 5..1000 becomes 500, a minimum above the maximum resets both, a threshold above 0.001 becomes 0.001.
    /// </summary>
    /// <param name="MinimumWindow"><c>-m</c>: shortest window (default 15).</param>
    /// <param name="MaximumWindow"><c>-M</c>: longest window (default 500).</param>
    /// <param name="PValueThreshold"><c>-t</c>: binomial P-value threshold of the reported LPSs (default and maximum 1e-3; must be above 0).</param>
    /// <param name="Background"><c>-c</c>: background composition.</param>
    /// <param name="UserComposition">Residue -> frequency for <see cref="CompositionalBiasBackground.User"/> (the contents of an fLPS composition file).</param>
    /// <param name="SingleResidueOnly"><c>-s</c>: only SINGLE biases (no merging, no WHOLE).</param>
    public sealed record FlpsOptions(
        int MinimumWindow = 15,
        int MaximumWindow = 500,
        double PValueThreshold = 1e-3,
        CompositionalBiasBackground Background = CompositionalBiasBackground.Domains,
        IReadOnlyDictionary<char, double>? UserComposition = null,
        bool SingleResidueOnly = false);

    /// <summary>One reported LPS (a row of the fLPS output; positions 1-based inclusive as printed).</summary>
    /// <param name="Kind">SINGLE, MULTIPLE or WHOLE.</param>
    /// <param name="Start">First residue (1-based; residues other than the 21 letters of fLPS do not count).</param>
    /// <param name="End">Last residue (1-based, inclusive).</param>
    /// <param name="ResidueCount">Number of residues of the signature inside the LPS.</param>
    /// <param name="Log10PValue">log10 of the binomial P-value (fLPS internal value).</param>
    /// <param name="Signature">The residue types of the bias, in fLPS order ('{SC}').</param>
    /// <param name="SumLog10PValue">Sum of the log10 P-values of the merged members (equal to <paramref name="Log10PValue"/> for SINGLE; 0 for WHOLE).</param>
    /// <param name="CoreStart">Start of the 15-residue core window (1-based; long format, SINGLE / MULTIPLE only; 0 for WHOLE).</param>
    /// <param name="CoreEnd">End of the core window.</param>
    /// <param name="Core">The core sequence.</param>
    /// <param name="NTermContext">Up to 10 residues before the LPS.</param>
    /// <param name="Sequence">The LPS sequence.</param>
    /// <param name="CTermContext">Up to 10 residues after the LPS.</param>
    public sealed record CompositionalBiasRegion(
        CompositionalBiasKind Kind, int Start, int End, int ResidueCount, double Log10PValue, string Signature, double SumLog10PValue,
        int CoreStart, int CoreEnd, string Core, string NTermContext, string Sequence, string CTermContext)
    {
        /// <summary>The binomial P-value, <c>10^Log10PValue</c> (printed as <c>%.3e</c>).</summary>
        public double PValue => Math.Pow(10.0, Log10PValue);
    }

    /// <summary>The fLPS result of one sequence.</summary>
    /// <param name="Name">Sequence name (the first word of the FASTA header).</param>
    /// <param name="Length">Number of residues analysed (the 21 letters A C D E F G H I K L M N P Q R S T V W X Y; any other character is dropped, as in fLPS).</param>
    /// <param name="CleanSequence">The analysed residues, upper case.</param>
    /// <param name="Single">SINGLE LPSs (sorted by P-value; those at or below the threshold).</param>
    /// <param name="Multiple">MULTIPLE LPSs after merging (empty with <see cref="FlpsOptions.SingleResidueOnly"/>).</param>
    /// <param name="Whole">WHOLE-sequence biases (sorted by P-value; empty with <see cref="FlpsOptions.SingleResidueOnly"/>).</param>
    /// <param name="Options">The options of the run (needed to render the masked and the long formats).</param>
    public sealed record CompositionalBiasResult(
        string Name, int Length, string CleanSequence, IReadOnlyList<CompositionalBiasRegion> Single,
        IReadOnlyList<CompositionalBiasRegion> Multiple, IReadOnlyList<CompositionalBiasRegion> Whole, FlpsOptions Options);

    /// <summary>
    /// fLPS on one sequence. The text is curtailed to the first 20,000 characters exactly as fLPS curtails its input (a line is read in chunks
    /// of at most 19,998 characters, a chunk that would pass 20,000 characters is cut at 19,999), and only the letters
    /// A C D E F G H I K L M N P Q R S T V W X Y (either case) count; all other characters are dropped before the analysis.
    /// </summary>
    /// <param name="name">Sequence name to report.</param>
    /// <param name="sequence">Protein sequence (may contain line breaks and other characters, which are ignored).</param>
    /// <param name="options">fLPS options; null = defaults.</param>
    /// <exception cref="ArgumentNullException">A text argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The P-value threshold is not above zero.</exception>
    public static CompositionalBiasResult DetectCompositionalBias(string name, string sequence, FlpsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(name);
        ArgumentNullException.ThrowIfNull(sequence);
        options ??= new FlpsOptions();
        var engine = CreateFlpsEngine(options);
        return RunFlps(engine, options, name, FlpsAccumulate(sequence));
    }

    /// <summary>
    /// fLPS on a FASTA text: the records are read as the program reads them (lines before the first header join the first record, the
    /// name is the first word after '&gt;', residues of all lines are concatenated, 20,000-character curtailment as in
    /// <see cref="DetectCompositionalBias(string, string, FlpsOptions?)"/>). A text without a header is one record with the empty name.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="fasta"/> is null.</exception>
    public static IReadOnlyList<CompositionalBiasResult> DetectCompositionalBiasFasta(string fasta, FlpsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(fasta);
        options ??= new FlpsOptions();
        var engine = CreateFlpsEngine(options);
        var results = new List<CompositionalBiasResult>();

        var sequence = new StringBuilder();
        string name = string.Empty;
        bool firstNameLine = false;
        foreach (string chunk in FlpsChunks(fasta))
        {
            if (chunk.StartsWith('>'))
            {
                if (firstNameLine)
                {
                    results.Add(RunFlps(engine, options, name, sequence.ToString()));
                    sequence.Clear();
                }
                else firstNameLine = true;
                int end = 0;
                while (end < chunk.Length && !char.IsWhiteSpace(chunk[end])) end++;
                name = chunk.Substring(1, Math.Min(end, 249) - 1);
            }
            else FlpsAppend(sequence, chunk);
        }
        results.Add(RunFlps(engine, options, name, sequence.ToString()));
        return results;
    }

    /// <summary>
    /// Reads an fLPS composition file (<c>-c file</c>, e.g. the output of the package's <c>COMPOSITION.awk</c>): one residue letter and its frequency per
    /// line, separated by white space. fLPS reads each line with <c>sscanf("%c %lf")</c>; lines that do not have that form are skipped here (the program
    /// would reuse the previous number).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    public static IReadOnlyDictionary<char, double> ParseCompositionalBiasComposition(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var result = new Dictionary<char, double>();
        foreach (string line in text.Split('\n'))
        {
            if (line.Length < 2) continue;
            string[] parts = line[1..].Split([' ', '\t', '\r'], StringSplitOptions.RemoveEmptyEntries);
            if (parts.Length > 0 && double.TryParse(parts[0], NumberStyles.Float, CultureInfo.InvariantCulture, out double v)) result[line[0]] = v;
        }
        return result;
    }

    /// <summary>The embedded fLPS log10 n! table entry.</summary>
    internal static double FlpsLogFactorial(int n) => FlpsTablesLazy.Value.LogFactorial[n];

    /// <summary>The embedded fLPS minimum-count table entry (window size 1..1001, residue index in <c>ACDEFGHIKLMNPQRSTVWXY</c>) of the domains or the equal background.</summary>
    internal static int FlpsEmbeddedThreshold(bool equalBackground, int windowSize, int residueIndex)
        => (equalBackground ? FlpsTablesLazy.Value.EqualThresholds : FlpsTablesLazy.Value.DefaultThresholds)[windowSize - 1][residueIndex];

    private static FlpsEngine CreateFlpsEngine(FlpsOptions options)
    {
        if (!(options.PValueThreshold > 0)) throw new ArgumentOutOfRangeException(nameof(options), "The P-value threshold must be above 0.");
        return new FlpsEngine(options);
    }

    // fLPS reads with fgets(buf, 19999): at most 19,998 characters per call, ending at a line feed (kept).
    private static IEnumerable<string> FlpsChunks(string text)
    {
        const int Max = FlpsMaximumLength - 2;
        int pos = 0;
        while (pos < text.Length)
        {
            int stop = Math.Min(text.Length, pos + Max);
            int lf = text.IndexOf('\n', pos, stop - pos);
            if (lf >= 0) stop = lf + 1;
            yield return text[pos..stop];
            pos = stop;
        }
    }

    private static void FlpsAppend(StringBuilder sequence, string chunk)
    {
        if (chunk.Length + sequence.Length > FlpsMaximumLength)
            sequence.Append(chunk, 0, Math.Max(0, Math.Min(chunk.Length, FlpsMaximumLength - sequence.Length - 1)));
        else
            sequence.Append(chunk);
    }

    private static string FlpsAccumulate(string text)
    {
        var sb = new StringBuilder();
        foreach (string chunk in FlpsChunks(text)) FlpsAppend(sb, chunk);
        return sb.ToString();
    }

    private static CompositionalBiasResult RunFlps(FlpsEngine engine, FlpsOptions options, string name, string raw)
    {
        var analysis = engine.Analyze(raw);
        string clean = analysis.Clean;
        double threshold = engine.LogThreshold;

        CompositionalBiasRegion ToRegion(FlpsLps l, CompositionalBiasKind kind)
        {
            var (coreStart, core, nterm, lps, cterm) = engine.Context(l, clean);
            var signature = new string(Enumerable.Range(0, l.NumRestypes).Select(k => FlpsAlphabet[l.Restypes[k]]).ToArray());
            return new CompositionalBiasRegion(kind, l.Start + 1, l.End + 1, l.Rescount, l.Lp, signature, l.SumLp,
                coreStart + 1, coreStart + core.Length, core, nterm, lps, cterm);
        }

        var single = analysis.Singles.Where(l => l.Lp <= threshold && !l.Flag).Select(l => ToRegion(l, CompositionalBiasKind.Single)).ToList();
        var multiple = options.SingleResidueOnly
            ? []
            : analysis.Merged.Where(l => l.NumRestypes > 1 && l.Lp <= threshold && !l.Flag).Select(l => ToRegion(l, CompositionalBiasKind.Multiple)).ToList();
        var whole = options.SingleResidueOnly ? [] : WholeBiases(analysis, clean.Length, threshold);
        return new CompositionalBiasResult(name, clean.Length, clean, single, multiple, whole, options);
    }

    private static List<CompositionalBiasRegion> WholeBiases(FlpsAnalysis analysis, int length, double threshold)
    {
        var tables = FlpsTablesLazy.Value;
        var list = new List<FlpsLps>();
        for (int i = 0; i < FlpsAlphabetLength; i++)
        {
            int count = analysis.WholeCounts[i];
            double lp = tables.LogFactorial[length] - tables.LogFactorial[length - count] - tables.LogFactorial[count]
                        + count * Math.Log10(analysis.Freq[i]) + (length - count) * Math.Log10(1.0 - analysis.Freq[i]);
            double f = (double)count / length;
            if (lp < threshold && f >= analysis.Freq[i])
            {
                var l = new FlpsLps { Lp = lp, Rescount = count, NumRestypes = 1 };
                l.Restypes[0] = i;
                list.Add(l);
            }
        }
        if (list.Count > 1) FlpsEngine.FlpsSort(list);
        return list.Select(l => new CompositionalBiasRegion(CompositionalBiasKind.Whole, 1, length, l.Rescount, l.Lp,
            FlpsAlphabet[l.Restypes[0]].ToString(), 0.0, 0, 0, string.Empty, string.Empty, string.Empty, string.Empty)).ToList();
    }

    /// <summary>
    /// Writes fLPS results as the program writes them to standard output (same columns, <c>%.3e</c> P-values, 80-column masked FASTA). The text is the
    /// concatenation for the given order of sequences, as one fLPS run over a database.
    /// </summary>
    /// <param name="results">Results of <see cref="DetectCompositionalBias(string, string, FlpsOptions?)"/> / <see cref="DetectCompositionalBiasFasta"/> with the same options.</param>
    /// <param name="format">Short, long or masked.</param>
    /// <param name="headerFooter"><c>-d</c>: the format header lines and (long format) the per-sequence footer lines.</param>
    public static string FormatCompositionalBias(IEnumerable<CompositionalBiasResult> results, CompositionalBiasFormat format = CompositionalBiasFormat.Short, bool headerFooter = false)
    {
        ArgumentNullException.ThrowIfNull(results);
        var sb = new StringBuilder();
        if (headerFooter)
        {
            switch (format)
            {
                case CompositionalBiasFormat.Short:
                    sb.Append("## short format\n##SEQUENCE\tBIAS_TYPE\tLPS#\tSTART\tEND\tRESIDUE_COUNT\tBINOMIALP\tSIGNATURE\n##\n##\n");
                    break;
                case CompositionalBiasFormat.Long:
                    sb.Append("## long format\n## footer begins < and lists numbers of each bias type\n##\n");
                    sb.Append("##SEQUENCE_NAME\tBIAS_TYPE\tLPS#\tSTART\tEND\tRESIDUE_COUNT\tBINOMIALP\tSIGNATURE\tSUMLOGP\tCORE_START\tCORE_END\tCORE_SEQUENCE\tNTERM_CONTEXT\tLPS_SEQUENCE\tCTERM_CONTEXT\n");
                    break;
                default:
                    sb.Append("## FASTA format with masked residues = 'X'\n## LPSs in > line in format: start {bias_signature} end = binomial_P\n##\n##\n");
                    break;
            }
        }

        // The static buffers of fLPS output(): the footer text and the "a SINGLE / MULTIPLE footer is pending" flag survive from one sequence to the next.
        string currentInfo = string.Empty;
        bool singleOrMultiple = false;
        foreach (var r in results)
        {
            switch (format)
            {
                case CompositionalBiasFormat.Masked:
                    AppendMasked(sb, r);
                    break;
                case CompositionalBiasFormat.Short:
                    AppendRows(sb, r.Name, r.Single, false);
                    AppendRows(sb, r.Name, r.Multiple, false);
                    AppendRows(sb, r.Name, r.Whole, false);
                    break;
                default:
                    AppendLong(sb, r, headerFooter, ref currentInfo, ref singleOrMultiple);
                    break;
            }
        }
        return sb.ToString();
    }

    private static string CE3(double value)
    {
        // C printf("%.3e"): the exponent has at least two digits.
        string s = value.ToString("E3", CultureInfo.InvariantCulture);
        int e = s.IndexOf('E');
        string digits = s[(e + 2)..].TrimStart('0').PadLeft(2, '0');
        return s[..e] + "e" + s[e + 1] + digits;
    }

    // C printf("%.3lf"): infinite values (a zero background frequency) print as inf / -inf.
    private static string CF3(double value)
    {
        if (double.IsNegativeInfinity(value)) return "-inf";
        return double.IsPositiveInfinity(value) ? "inf" : value.ToString("F3", CultureInfo.InvariantCulture);
    }

    private static void AppendRows(StringBuilder sb, string name, IReadOnlyList<CompositionalBiasRegion> rows, bool longFormat)
    {
        for (int i = 0; i < rows.Count; i++)
        {
            var r = rows[i];
            string type = r.Kind switch { CompositionalBiasKind.Single => "SINGLE", CompositionalBiasKind.Multiple => "MULTIPLE", _ => "WHOLE" };
            sb.Append(name).Append('\t').Append(type).Append('\t').Append(i + 1).Append('\t').Append(r.Start).Append('\t').Append(r.End).Append('\t')
              .Append(r.ResidueCount).Append('\t').Append(CE3(r.PValue)).Append("\t{").Append(r.Signature).Append('}');
            if (longFormat && r.Kind != CompositionalBiasKind.Whole)
                sb.Append('\t').Append(CF3(r.SumLog10PValue)).Append('\t').Append(r.CoreStart).Append('\t').Append(r.CoreEnd).Append('\t').Append(r.Core)
                  .Append('\t').Append(r.NTermContext).Append("|\t").Append(r.Sequence).Append("\t|").Append(r.CTermContext);
            sb.Append('\n');
        }
    }

    private static void AppendLong(StringBuilder sb, CompositionalBiasResult r, bool headerFooter, ref string currentInfo, ref bool singleOrMultiple)
    {
        bool singleOnly = r.Options.SingleResidueOnly;
        AppendRows(sb, r.Name, r.Single, true);
        if (singleOnly)
        {
            if (headerFooter && r.Single.Count > 0)
                sb.Append('<').Append(r.Name).Append("\tlength=").Append(r.Length).Append("\t#SINGLE=").Append(r.Single.Count).Append("\t\n");
            return;
        }

        if (headerFooter && r.Single.Count > 0)
        {
            currentInfo = $"<{r.Name}\tlength={r.Length}\t#SINGLE={r.Single.Count}\t";
            singleOrMultiple = true;
        }
        AppendRows(sb, r.Name, r.Multiple, true);
        if (headerFooter && r.Multiple.Count > 0)
        {
            currentInfo += $"#MULTIPLE={r.Multiple.Count}\t";
            singleOrMultiple = true;
        }
        AppendRows(sb, r.Name, r.Whole, true);
        if (headerFooter)
        {
            if (r.Whole.Count > 0)
            {
                sb.Append(currentInfo).Append("#WHOLE=").Append(r.Whole.Count).Append("\t\n");
                singleOrMultiple = false;
            }
            else if (singleOrMultiple)
            {
                sb.Append(currentInfo).Append('\n');
                singleOrMultiple = false;
            }
        }
    }

    private static void AppendMasked(StringBuilder sb, CompositionalBiasResult r)
    {
        var info = new StringBuilder(r.Name).Append('\t');
        char[] masked = r.CleanSequence.ToCharArray();
        foreach (var region in r.Single.Concat(r.Multiple))
        {
            info.Append(region.Start).Append('{').Append(region.Signature).Append('}').Append(region.End).Append('=').Append(CE3(region.PValue)).Append(' ');
            for (int j = region.Start - 1; j <= region.End - 1; j++)
                if (masked[j] != 'X' && region.Signature.Contains(r.CleanSequence[j])) masked[j] = 'X';
        }

        sb.Append('>').Append(info).Append('\n');
        int i = 0;
        for (; i <= masked.Length - 80; i += 80) sb.Append(masked, i, 80).Append('\n');
        sb.Append(masked, i, masked.Length - i).Append('\n');
    }
}
