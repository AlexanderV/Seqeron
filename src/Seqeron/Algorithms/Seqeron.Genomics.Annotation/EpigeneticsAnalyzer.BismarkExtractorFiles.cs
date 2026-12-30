using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R5-A2.1-A2.2) — the raw output files of bismark_methylation_extractor v0.24.2: the per-read, strand-specific (or --comprehensive / --merge_non_CpG) context files,
// <input>_splitting_report.txt and <input>.M-bias.txt. The calls are those of the library's own extraction (SingleReadCalls / PairCalls: --ignore trims, --no_overlap, CIGAR-aware contexts),
// the same stream CalculateMethylationFromBisulfite and ComputeMBias consume, so there is one implementation of the extractor's rules.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>Options of <see cref="GenerateExtractorFiles(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkExtractorOptions?)"/>.</summary>
    public sealed record BismarkExtractorOptions
    {
        /// <summary>Name of the Bismark result file the extractor was given (<c>reads_bismark_bt2.sam</c>); the output names derive from it exactly as the script derives them.</summary>
        public string InputFile { get; init; } = "reads_bismark_bt2.sam";

        /// <summary><c>--comprehensive</c>: one file per context instead of one per context and strand.</summary>
        public bool Comprehensive { get; init; }

        /// <summary><c>--merge_non_CpG</c>: CHG and CHH calls go to one <c>Non_CpG_*</c> file.</summary>
        public bool MergeNonCpG { get; init; }

        /// <summary><c>--no_header</c>: no <c>Bismark methylation extractor version</c> line at the top of each file.</summary>
        public bool NoHeader { get; init; }

        /// <summary><c>--gzip</c>: the context files are gzip compressed and carry a <c>.gz</c> suffix (the reports are not).</summary>
        public bool Gzip { get; init; }

        /// <summary>
        /// <c>--yacht</c> (Yet Another Context Hunting Tool; single-end only): one <c>any_C_context_*</c> file holds the calls of every context, each line carrying three more columns, the read start, the read end and the
        /// read orientation (<c>+</c> / <c>-</c>); for <c>+</c> reads the start is the left-most genomic position, for <c>-</c> reads the right-most. It implies <c>--comprehensive</c> and <c>--merge_non_CpG</c>
        /// (the splitting report says so) and is the input of <see cref="FilterNomeSeq"/>.
        /// </summary>
        public bool Yacht { get; init; }

        /// <summary>The <c>--ignore</c>, <c>--ignore_3prime</c> (and <c>_r2</c>) trims and <c>--include_overlap</c>; the base-quality threshold does not exist in the extractor and must be 0.</summary>
        public BisulfiteCallingOptions Calling { get; init; } = new();
    }

    /// <summary>A file the Bismark scripts write.</summary>
    /// <param name="Name">File name without directory (including <c>.gz</c> where the content is compressed).</param>
    /// <param name="Text">The uncompressed text.</param>
    /// <param name="Gzip">Whether the file on disk is the gzip compression of <paramref name="Text"/>.</param>
    public sealed record BismarkOutputFile(string Name, string Text, bool Gzip = false)
    {
        /// <summary>The bytes to write: the UTF-8 text, gzip compressed when <see cref="Gzip"/> (no timestamp, reproducible).</summary>
        public byte[] Bytes() => ChromHmmGzip.Encode(Text, Gzip);
    }

    /// <summary>
    /// The files <c>bismark_methylation_extractor</c> (single-end) writes for the unique alignments of a run: the context files (<c>CpG_OT_*.txt</c> ... or <c>CpG_context_*.txt</c> ... or the
    /// <c>Non_CpG_*</c> merges), whose lines are <c>read id TAB + (methylated) or - (unmethylated) TAB chromosome TAB 1-based position TAB Z/z/X/x/H/h</c> in sequencing order, one header line
    /// <c>Bismark methylation extractor version v0.24.2</c> unless <see cref="BismarkExtractorOptions.NoHeader"/>; the splitting report and the M-bias table. As the script does, a context file
    /// without a single call is not produced.
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>; only unique ones are used.</param>
    /// <param name="options">Extractor options; <c>null</c> = defaults.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A paired-end-only option is set, or a base-quality threshold (the extractor has none).</exception>
    public static IReadOnlyList<BismarkOutputFile> GenerateExtractorFiles(
        BisulfiteGenome genome, IReadOnlyList<BisulfiteReadAlignment> alignments, BismarkExtractorOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BismarkExtractorOptions();
        RequireExtractorOptions(options, paired: false);
        var contextsCache = new Dictionary<string, (MethylationType?[] Top, MethylationType?[] Bottom)>();
        var perRead = new List<ExtractedRead>();
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read is not { } read || a.Chromosome is null || a.Strand is not { } strand)
                continue;
            var calls = SingleReadCalls(genome.GetChromosome(a.Chromosome), ContextsOf(genome, a.Chromosome, contextsCache), read, options.Calling with { Slam = genome.Slam }, extractorSoftClipShift: true).ToList();
            var extent = options.Yacht
                ? YachtExtent(read.StartPosition + 1, read.Cigar, read.Sequence.Length, read.ReverseStrand ^ read.ComplementaryStrand, options.Calling.IgnoreFivePrime, options.Calling.IgnoreThreePrime)
                : default;
            perRead.Add(new ExtractedRead(SamName(a.ReadName), strand, a.Chromosome, calls, extent));
        }

        return ExtractorFiles(perRead, options, paired: false, lines: perRead.Count);
    }

    /// <summary>The files of <c>bismark_methylation_extractor -p</c> for read pairs: read 1 then read 2 of each pair (read 2 without the positions read 1 covers unless <c>IncludeOverlap</c>), both under the pair's name and strand; see <see cref="GenerateExtractorFiles(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkExtractorOptions?)"/>.</summary>
    /// <param name="genome">The genome the pairs were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReadPairs"/>; only unique ones are used.</param>
    /// <param name="options">Extractor options; <c>null</c> = defaults.</param>
    public static IReadOnlyList<BismarkOutputFile> GenerateExtractorFiles(
        BisulfiteGenome genome, IReadOnlyList<BisulfitePairAlignment> alignments, BismarkExtractorOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BismarkExtractorOptions();
        if (options.Yacht)
            throw new ArgumentException("The option '--yacht' requires single end files.", nameof(options));
        RequireExtractorOptions(options, paired: true);
        var contextsCache = new Dictionary<string, (MethylationType?[] Top, MethylationType?[] Bottom)>();
        var perRead = new List<ExtractedRead>();
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read1 is not { } read1 || a.Read2 is not { } read2 || a.Chromosome is null || a.Strand is not { } strand)
                continue;
            var calls = PairCalls(genome.GetChromosome(a.Chromosome), ContextsOf(genome, a.Chromosome, contextsCache), new BisulfiteReadPair(read1, read2), options.Calling with { Slam = genome.Slam }, extractorSoftClipShift: true).ToList();
            perRead.Add(new ExtractedRead(SamName(a.PairName), strand, a.Chromosome, calls));
        }

        return ExtractorFiles(perRead, options, paired: true, lines: perRead.Count);
    }

    private sealed record ExtractedRead(string Id, BisulfiteStrand Strand, string Chromosome, List<ReadCall> Calls, (int Start, int End, char Orientation) Extent = default);

    // The read start / read end / orientation columns of --yacht, computed as the script does: the start of the SAM record after the --ignore / --ignore_3prime adjustments of the composite CIGAR
    // (print_individual_C_methylation_states_single_end and the block in the SAM loop of bismark_methylation_extractor), `end` the left-most position of a '-' read and start + M/D/N - 1 of a '+' read.
    private static (int Start, int End, char Orientation) YachtExtent(int samPosition, string? cigar, int readLength, bool minusStrand, int ignore5, int ignore3)
    {
        var comp = new List<char>();
        if (cigar is null)
            comp.AddRange(Enumerable.Repeat('M', readLength));
        else
            foreach (System.Text.RegularExpressions.Match m in System.Text.RegularExpressions.Regex.Matches(cigar, "([0-9]+)([A-Z=])"))
                comp.AddRange(Enumerable.Repeat(m.Groups[2].Value[0], int.Parse(m.Groups[1].Value, System.Globalization.CultureInfo.InvariantCulture)));

        char Take(bool front)
        {
            if (comp.Count == 0)
                return '\0';
            int i = front ? 0 : comp.Count - 1;
            char op = comp[i];
            comp.RemoveAt(i);
            return op;
        }

        // `my $op = shift/pop; while ($op eq 'D') {...; $op = shift/pop} while ($op eq 'N') {...}` : returns the final op and the D / N counts
        (char Op, int D, int N) TakeOne(bool front)
        {
            char op = Take(front);
            int d = 0, n = 0;
            while (op == 'D') { d++; op = Take(front); }
            while (op == 'N') { n++; op = Take(front); }
            return (op, d, n);
        }

        int MdnCount() => comp.Count(o => o is 'M' or 'D' or 'N');
        int start = samPosition;
        if (ignore5 > 0)
        {
            if (!minusStrand)
            {
                int dCount = 0, nCount = 0, iCount = 0;
                for (int k = 0; k < ignore5; k++)
                {
                    var (op, d, n) = TakeOne(front: true);
                    dCount += d;
                    nCount += n;
                    if (op == 'I')
                        iCount++;
                }

                start += ignore5 + dCount + nCount - iCount;
            }
            else
            {
                for (int k = 0; k < ignore5; k++)
                    TakeOne(front: false);
                start += MdnCount() - 1;
            }
        }

        if (ignore3 > 0)
        {
            if (!minusStrand)
            {
                for (int k = 0; k < ignore3; k++)
                    TakeOne(front: false);
            }
            else
            {
                int dCount = 0, nCount = 0, iCount = 0;
                for (int k = 0; k < ignore3; k++)
                {
                    var (op, d, n) = TakeOne(front: true);
                    dCount += d;
                    nCount += n;
                    if (op == 'I')
                        iCount++;
                }

                if (ignore5 == 0)
                    start += ignore3 + dCount + nCount - iCount;
            }
        }

        int end = start;
        if (!minusStrand)
            end += MdnCount() - 1;
        else if (ignore5 == 0)
            start += MdnCount() - 1;
        return (start, end, minusStrand ? '-' : '+');
    }

    private static void RequireExtractorOptions(BismarkExtractorOptions options, bool paired)
    {
        if (options.Calling.MinBaseQuality != 0)
            throw new ArgumentException("bismark_methylation_extractor has no base-quality threshold; MinBaseQuality must be 0.", nameof(options));
        if (!paired && (options.Calling.IgnoreFivePrimeRead2 > 0 || options.Calling.IgnoreThreePrimeRead2 > 0 || options.Calling.IncludeOverlap))
            throw new ArgumentException("The read-2 trims and IncludeOverlap apply to paired-end input only.", nameof(options));
        if (string.IsNullOrEmpty(options.InputFile))
            throw new ArgumentException("The input file name is required.", nameof(options));
    }

    private static List<BismarkOutputFile> ExtractorFiles(List<ExtractedRead> reads, BismarkExtractorOptions options, bool paired, int lines)
    {
        if (options.Yacht)
            options = options with { Comprehensive = true, MergeNonCpG = true }; // the script sets $full and $merge_non_CpG for --yacht
        // name of the result file as the script derives it: s/sam$/txt/ (bam, cram), then ".txt" appended unless it ends in .txt.
        string stem = options.InputFile.Replace('\\', '/').Split('/')[^1];
        string output = System.Text.RegularExpressions.Regex.Replace(stem, "(sam|bam|cram)$", "txt");
        if (!output.EndsWith(".txt", StringComparison.Ordinal))
            output += ".txt";

        var files = new Dictionary<string, StringBuilder>();
        var order = new List<string>();
        string Route(string context, BisulfiteStrand strand)
        {
            if (options.Yacht)
                return "any_C_context_" + output;
            bool merged = options.MergeNonCpG && context != "CpG";
            string kind = merged ? "Non_CpG" : context;
            string part = options.Comprehensive ? "context" : strand.ToString();
            return $"{kind}_{part}_{output}";
        }

        var counts = new int[6]; // methylated CpG, CHG, CHH; unmethylated CpG, CHG, CHH
        foreach (var read in reads)
        {
            foreach (var call in read.Calls)
            {
                int c = call.Type switch { MethylationType.CpG => 0, MethylationType.CHG => 1, _ => 2 };
                counts[c + (call.Methylated ? 0 : 3)]++;
                string context = c switch { 0 => "CpG", 1 => "CHG", _ => "CHH" };
                string name = Route(context, read.Strand);
                if (!files.TryGetValue(name, out var text))
                {
                    files[name] = text = new StringBuilder();
                    order.Add(name);
                }

                char letter = (c, call.Methylated) switch
                {
                    (0, true) => 'Z', (0, false) => 'z', (1, true) => 'X', (1, false) => 'x', (_, true) => 'H', _ => 'h',
                };
                text.Append(read.Id).Append('\t').Append(call.Methylated ? '+' : '-').Append('\t').Append(read.Chromosome).Append('\t')
                    .Append((call.Position + 1).ToString(System.Globalization.CultureInfo.InvariantCulture)).Append('\t').Append(letter);
                if (options.Yacht)
                    text.Append('\t').Append(read.Extent.Start.ToString(System.Globalization.CultureInfo.InvariantCulture)).Append('\t')
                        .Append(read.Extent.End.ToString(System.Globalization.CultureInfo.InvariantCulture)).Append('\t').Append(read.Extent.Orientation);
                text.Append('\n');
            }
        }

        var result = new List<BismarkOutputFile>();
        foreach (var name in order.OrderBy(n => n, StringComparer.Ordinal))
        {
            string body = (options.NoHeader ? string.Empty : $"Bismark methylation extractor version {BismarkVersion}\n") + files[name];
            result.Add(new BismarkOutputFile(options.Gzip ? name + ".gz" : name, body, options.Gzip));
        }

        string baseName = System.Text.RegularExpressions.Regex.Replace(stem, @"\.(sam|bam|cram|txt)$", string.Empty);
        result.Add(new BismarkOutputFile(baseName + "_splitting_report.txt", SplittingReport(stem, options, paired, lines, paired ? lines * 2 : lines, counts)));
        string mbiasStem = System.Text.RegularExpressions.Regex.Replace(stem, "gz$", string.Empty);
        mbiasStem = System.Text.RegularExpressions.Regex.Replace(mbiasStem, "(sam|bam|cram|txt)$", string.Empty);
        result.Add(new BismarkOutputFile(mbiasStem + "M-bias.txt", MBiasText(MBiasTable(reads.SelectMany(r => r.Calls)), paired)));
        return result;
    }

    // print_splitting_report and the parameter block of open_output_filehandles.
    private static string SplittingReport(string inputName, BismarkExtractorOptions options, bool paired, int lines, int callStrings, int[] counts)
    {
        var calling = options.Calling;
        var text = new StringBuilder();
        text.Append(inputName).Append("\n\nParameters used to extract methylation information:\n");
        text.Append($"Bismark Extractor Version: {BismarkVersion}\n");
        text.Append(paired ? "Bismark result file: paired-end (SAM format)\n" : "Bismark result file: single-end (SAM format)\n");
        if (!paired)
        {
            if (calling.IgnoreFivePrime > 0) text.Append($"Ignoring first {calling.IgnoreFivePrime} bp\n");
            if (calling.IgnoreThreePrime > 0) text.Append($"Ignoring last {calling.IgnoreThreePrime} bp\n");
        }
        else
        {
            if (calling.IgnoreFivePrime > 0) text.Append($"Ignoring first {calling.IgnoreFivePrime} bp of Read 1\n");
            if (calling.IgnoreFivePrimeRead2 > 0) text.Append($"Ignoring first {calling.IgnoreFivePrimeRead2} bp of Read 2\n");
            if (calling.IgnoreThreePrime > 0) text.Append($"Ignoring last {calling.IgnoreThreePrime} bp of Read 1\n");
            if (calling.IgnoreThreePrimeRead2 > 0) text.Append($"Ignoring last {calling.IgnoreThreePrimeRead2} bp of Read 2\n");
        }

        text.Append(options.Comprehensive ? "Output specified: comprehensive\n" : "Output specified: strand-specific (default)\n");
        if (paired && !calling.IncludeOverlap)
            text.Append("No overlapping methylation calls specified\n");
        if (options.MergeNonCpG)
            text.Append("Methylation in CHG and CHH context will be merged into \"non-CpG context\" output\n");
        text.Append('\n');

        int meCpG = counts[0], meChg = counts[1], meChh = counts[2], unCpG = counts[3], unChg = counts[4], unChh = counts[5];
        text.Append($"\nProcessed {lines} lines in total\nTotal number of methylation call strings processed: {callStrings}\n\n");
        text.Append("Final Cytosine Methylation Report\n=================================\n");
        text.Append($"Total number of C's analysed:\t{meCpG + meChg + meChh + unCpG + unChg + unChh}\n\n");
        text.Append($"Total methylated C's in CpG context:\t{meCpG}\n");
        text.Append($"Total methylated C's in CHG context:\t{meChg}\n");
        text.Append($"Total methylated C's in CHH context:\t{meChh}\n\n");
        text.Append($"Total C to T conversions in CpG context:\t{unCpG}\n");
        text.Append($"Total C to T conversions in CHG context:\t{unChg}\n");
        text.Append($"Total C to T conversions in CHH context:\t{unChh}\n\n");
        // sprintf("%.1f", ...) is a non-empty string and so true even for "0.0"; only an empty denominator takes the "Can't determine" branch.
        text.Append(meCpG + unCpG > 0
            ? $"C methylated in CpG context:\t{PerlNumberFormat.Fixed(100.0 * meCpG / (meCpG + unCpG), 1)}%\n"
            : "Can't determine percentage of methylated Cs in CpG context if value was 0\n");
        if (options.MergeNonCpG)
        {
            int non = meChg + meChh + unChg + unChh;
            text.Append(non > 0
                ? $"C methylated in non-CpG context:\t{PerlNumberFormat.Fixed(100.0 * (meChh + meChg) / non, 1)}%\n\n\n"
                : "Can't determine percentage of methylated Cs in non-CpG context if value was 0\n\n\n");
        }
        else
        {
            text.Append(meChg + unChg > 0
                ? $"C methylated in CHG context:\t{PerlNumberFormat.Fixed(100.0 * meChg / (meChg + unChg), 1)}%\n"
                : "Can't determine percentage of methylated Cs in CHG context if value was 0\n");
            text.Append(meChh + unChh > 0
                ? $"C methylated in CHH context:\t{PerlNumberFormat.Fixed(100.0 * meChh / (meChh + unChh), 1)}%\n\n\n"
                : "Can't determine percentage of methylated Cs in CHH context if value was 0\n\n\n");
        }

        return text.ToString();
    }

    // produce_mbias_plots: the text table (the PNG plots are drawings, not an algorithm).
    private static string MBiasText(List<MBiasPosition> table, bool paired)
    {
        var text = new StringBuilder();
        for (int read = 1; read <= (paired ? 2 : 1); read++)
        {
            foreach (var context in new[] { MethylationType.CpG, MethylationType.CHG, MethylationType.CHH })
            {
                string name = context.ToString();
                text.Append(paired ? $"{name} context (R{read})\n================\n" : $"{name} context\n===========\n");
                text.Append("position\tcount methylated\tcount unmethylated\t% methylation\tcoverage\n");
                foreach (var row in table.Where(r => r.ReadNumber == read && r.Context == context))
                {
                    string percent = row.Coverage > 0 ? PerlNumberFormat.Fixed((double)(row.Methylated * 100) / row.Coverage, 2) : string.Empty;
                    text.Append($"{row.Position}\t{row.Methylated}\t{row.Unmethylated}\t{percent}\t{row.Coverage}\n");
                }

                text.Append('\n');
            }
        }

        return text.ToString();
    }
}
