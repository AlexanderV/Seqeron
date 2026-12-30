using System.Globalization;
using System.Text;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — the Bismark stages after the aligner that sit between the alignment and the downstream tools:
// deduplicate_bismark, filter_non_conversion and bismark2bedGraph (this file) and coverage2cytosine (EpigeneticsAnalyzer.BismarkCytosineReport.cs).
// Reference implementation: the Perl scripts of Bismark v0.24.2 (FelixKrueger/Bismark), ported statement by statement, quirks included.
public static partial class EpigeneticsAnalyzer
{
    #region Perl-compatible number and string handling

    // Perl's three-argument substr on a defined string (a negative offset counts from the end; a part outside the string is cut off; nothing left gives "").
    private static string PerlSubstr(string text, long offset, long length)
    {
        long start = offset < 0 ? text.Length + offset : offset;
        long end = start + length;
        start = Math.Max(start, 0);
        end = Math.Min(end, text.Length);
        return end > start ? text.Substring((int)start, (int)(end - start)) : string.Empty;
    }

    #endregion

    #region deduplicate_bismark

    /// <summary>A single-end alignment as <c>deduplicate_bismark</c> reads it from the SAM line.</summary>
    /// <param name="Name">Read name (SAM QNAME); with <c>barcode</c> its last <c>:</c>-separated word is the barcode (UMI).</param>
    /// <param name="Chromosome">Chromosome (SAM RNAME).</param>
    /// <param name="Strand">Bismark strand (<c>XR:Z</c> / <c>XG:Z</c>): OT and CTOB align forward, CTOT and OB align to the reverse strand.</param>
    /// <param name="Position">0-based position of the first aligned base (SAM POS − 1).</param>
    /// <param name="Cigar">SAM CIGAR of the alignment; only <c>M I D S N</c> are allowed, as in the script.</param>
    public readonly record struct BismarkAlignedRead(string Name, string Chromosome, BisulfiteStrand Strand, int Position, string Cigar);

    /// <summary>A paired-end alignment as <c>deduplicate_bismark -p</c> reads it from the two SAM lines of a pair (mate 1 first).</summary>
    /// <param name="Name">Pair name (QNAME).</param>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Strand">Bismark strand of the pair.</param>
    /// <param name="Position1">0-based position of mate 1.</param>
    /// <param name="Cigar1">CIGAR of mate 1.</param>
    /// <param name="Position2">0-based position of mate 2.</param>
    /// <param name="Cigar2">CIGAR of mate 2.</param>
    public readonly record struct BismarkAlignedPair(string Name, string Chromosome, BisulfiteStrand Strand, int Position1, string Cigar1, int Position2, string Cigar2);

    /// <summary>The outcome of <c>deduplicate_bismark</c>.</summary>
    /// <param name="Kept">One flag per input item, in order: <c>true</c> when the alignment is written to the <c>.deduplicated</c> file (the first one seen for its position). Items that the script never sees
    /// (alignments that are not <see cref="BisulfiteAlignmentStatus.Unique"/>) are <c>false</c> and are not counted.</param>
    /// <param name="Analysed">Alignments analysed (<c>Total number of alignments analysed</c>; read pairs for paired-end data).</param>
    /// <param name="Removed">Duplicates removed (<c>Total number duplicated alignments removed</c>).</param>
    /// <param name="DuplicatePositions">Distinct positions at which duplicates were found (<c>Duplicated alignments were found at</c>).</param>
    public sealed record BismarkDeduplication(IReadOnlyList<bool> Kept, int Analysed, int Removed, int DuplicatePositions)
    {
        /// <summary>Alignments left (<c>Total count of deduplicated leftover sequences</c>).</summary>
        public int Leftover => Analysed - Removed;

        /// <summary>The report the script writes (<c>*.deduplication_report.txt</c>), percentages with two decimals or <c>N/A</c> for an empty input.</summary>
        /// <param name="inputName">File name printed in the first line.</param>
        /// <param name="barcode"><c>true</c> for the <c>--barcode</c> (UMI mode) wording.</param>
        public string FormatReport(string inputName, bool barcode = false)
        {
            string percent = Analysed == 0 ? "N/A" : PerlNumberFormat.Fixed((double)Removed / Analysed * 100, 2);
            string percentLeft = Analysed == 0 ? "N/A" : PerlNumberFormat.Fixed((double)Leftover / Analysed * 100, 2);
            return $"\nTotal number of alignments analysed in {inputName}{(barcode ? " (UMI mode)" : string.Empty)}:\t{Analysed}\n"
                 + $"Total number duplicated alignments removed:\t{Removed} ({percent}%)\n"
                 + $"Duplicated alignments were found at:\t{DuplicatePositions} different position(s)\n\n"
                 + $"Total count of deduplicated leftover sequences: {Leftover} ({percentLeft}% of total)\n\n";
        }
    }

    /// <summary>
    /// <c>deduplicate_bismark -s</c>: removes alignments that start at the same position of the same strand, keeping the first one seen (the script's default; its
    /// <c>--representative</c> mode no longer exists). The key is Bismark strand, chromosome and, for forward alignments (OT, CTOB), the start position, for reverse
    /// alignments (CTOT, OB) the end position of the alignment (start − 1 plus the M, D and N lengths of the CIGAR; the end is not used for forward reads because trimming
    /// can shorten the 3' end); with <paramref name="barcode"/> (<c>--barcode</c>) the read's barcode joins the key.
    /// </summary>
    /// <param name="reads">The alignments, in the order of the SAM file.</param>
    /// <param name="barcode">The last <c>:word</c> of the read name is a barcode (UMI) that is part of the key.</param>
    /// <returns>The kept flags and the counts of the script's report.</returns>
    /// <exception cref="ArgumentException">A CIGAR contains other operations than M, I, D, S or N (the script dies), or <paramref name="barcode"/> is set and a name has no <c>:word</c> suffix.</exception>
    public static BismarkDeduplication DeduplicateBismark(IEnumerable<BismarkAlignedRead> reads, bool barcode = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var duplicatePositions = new HashSet<string>(StringComparer.Ordinal);
        var kept = new List<bool>();
        int removed = 0;
        foreach (var read in reads)
        {
            long start = DeduplicationPosition(read.Strand, read.Position, read.Cigar, forwardIsStart: true);
            string composite = string.Create(CultureInfo.InvariantCulture, $"{read.Strand}:{read.Chromosome}:{start}");
            if (barcode)
                composite += ":" + BismarkBarcode(read.Name);
            kept.Add(RegisterDuplicate(composite, seen, duplicatePositions, ref removed));
        }

        return new BismarkDeduplication(kept, kept.Count, removed, duplicatePositions.Count);
    }

    /// <summary>
    /// <c>deduplicate_bismark -p</c>: the key of a pair is Bismark strand, chromosome, the start of the fragment (the position of mate 1 for OT and CTOB, of mate 2 for CTOT and OB)
    /// and its end (the end of mate 2 for OT and CTOB, of mate 1 for CTOT and OB), plus the barcode with <paramref name="barcode"/>. The first pair of a key is kept.
    /// </summary>
    /// <param name="pairs">The pairs, in the order of the SAM file.</param>
    /// <param name="barcode">The last <c>:word</c> of the pair name is a barcode.</param>
    /// <exception cref="ArgumentException">A CIGAR contains other operations than M, I, D, S or N, or a name has no barcode suffix in barcode mode.</exception>
    public static BismarkDeduplication DeduplicateBismarkPairs(IEnumerable<BismarkAlignedPair> pairs, bool barcode = false)
    {
        ArgumentNullException.ThrowIfNull(pairs);
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var duplicatePositions = new HashSet<string>(StringComparer.Ordinal);
        var kept = new List<bool>();
        int removed = 0;
        foreach (var pair in pairs)
        {
            bool forward = pair.Strand is BisulfiteStrand.OT or BisulfiteStrand.CTOB;
            long start = forward ? pair.Position1 + 1L : pair.Position2 + 1L;
            long end = forward
                ? pair.Position2 + ReferenceSpan(pair.Cigar2)
                : pair.Position1 + ReferenceSpan(pair.Cigar1);
            string composite = string.Create(CultureInfo.InvariantCulture, $"{pair.Strand}:{pair.Chromosome}:{start}:{end}");
            if (barcode)
                composite += ":" + BismarkBarcode(pair.Name);
            kept.Add(RegisterDuplicate(composite, seen, duplicatePositions, ref removed));
        }

        return new BismarkDeduplication(kept, kept.Count, removed, duplicatePositions.Count);
    }

    /// <summary>
    /// <see cref="DeduplicateBismark"/> over the alignments of <see cref="AlignBisulfiteReads"/>. Only <see cref="BisulfiteAlignmentStatus.Unique"/> alignments are lines of Bismark's
    /// SAM output; the others are flagged <c>false</c> and not analysed.
    /// </summary>
    /// <param name="alignments">Alignments in input order.</param>
    /// <param name="barcode"><c>--barcode</c>.</param>
    public static BismarkDeduplication DeduplicateBismarkAlignments(IReadOnlyList<BisulfiteReadAlignment> alignments, bool barcode = false)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        var unique = new List<(int Index, BismarkAlignedRead Read)>();
        for (int i = 0; i < alignments.Count; i++)
        {
            var a = alignments[i];
            if (a.Status == BisulfiteAlignmentStatus.Unique && a.Chromosome is not null && a.Strand is { } strand && a.Cigar is not null)
                unique.Add((i, new BismarkAlignedRead(a.ReadName, a.Chromosome, strand, a.Position, a.Cigar)));
        }

        var inner = DeduplicateBismark(unique.Select(u => u.Read), barcode);
        var kept = new bool[alignments.Count];
        for (int k = 0; k < unique.Count; k++)
            kept[unique[k].Index] = inner.Kept[k];
        return inner with { Kept = kept };
    }

    /// <summary><see cref="DeduplicateBismarkPairs"/> over the alignments of <see cref="AlignBisulfiteReadPairs"/> (unique pairs only, as above).</summary>
    /// <param name="alignments">Pair alignments in input order.</param>
    /// <param name="barcode"><c>--barcode</c>.</param>
    public static BismarkDeduplication DeduplicateBismarkPairAlignments(IReadOnlyList<BisulfitePairAlignment> alignments, bool barcode = false)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        var unique = new List<(int Index, BismarkAlignedPair Pair)>();
        for (int i = 0; i < alignments.Count; i++)
        {
            var a = alignments[i];
            if (a.Status == BisulfiteAlignmentStatus.Unique && a.Chromosome is not null && a.Strand is { } strand && a.Cigar1 is not null && a.Cigar2 is not null)
                unique.Add((i, new BismarkAlignedPair(a.PairName, a.Chromosome, strand, a.Position1, a.Cigar1, a.Position2, a.Cigar2)));
        }

        var inner = DeduplicateBismarkPairs(unique.Select(u => u.Pair), barcode);
        var kept = new bool[alignments.Count];
        for (int k = 0; k < unique.Count; k++)
            kept[unique[k].Index] = inner.Kept[k];
        return inner with { Kept = kept };
    }

    private static bool RegisterDuplicate(string composite, HashSet<string> seen, HashSet<string> duplicatePositions, ref int removed)
    {
        if (seen.Add(composite))
            return true;
        removed++;
        duplicatePositions.Add(composite);
        return false;
    }

    // The script's position of a single-end alignment: the start (forward) or the end (reverse), both 1-based.
    private static long DeduplicationPosition(BisulfiteStrand strand, int position, string cigar, bool forwardIsStart)
    {
        bool forward = strand is BisulfiteStrand.OT or BisulfiteStrand.CTOB;
        return forward && forwardIsStart ? position + 1L : position + ReferenceSpan(cigar);
    }

    // Start - 1 + sum of M, D and N of the CIGAR; the script dies on any other operation (I and S do not move the end).
    private static long ReferenceSpan(string cigar)
    {
        if (!Cigar.TryParse(cigar, out var operations, out _) || operations.Count == 0 || operations.Any(o => o.Operation is not ('M' or 'I' or 'D' or 'S' or 'N')))
            throw new ArgumentException($"The CIGAR '{cigar}' contains operations other than M, I, D, S or N, which deduplicate_bismark does not allow.", nameof(cigar));
        return Cigar.ReferenceLength(operations);
    }

    // $id =~ /:(\w+)$/ — the last word after a colon.
    private static string BismarkBarcode(string name)
    {
        int end = name.Length;
        int start = end;
        while (start > 0 && (char.IsAsciiLetterOrDigit(name[start - 1]) || name[start - 1] == '_'))
            start--;
        if (start == end || start == 0 || name[start - 1] != ':')
            throw new ArgumentException($"Failed to extract a barcode from the read ID '{name}' (the last element of each read ID needs to be the barcode sequence, e.g. ':CATG').", nameof(name));
        return name[start..];
    }

    #endregion

    #region Methylation call string (XM:Z)

    /// <summary>
    /// The <c>XM:Z</c> methylation call string of an aligned read, as Bismark's <c>methylation_call</c> writes it into the SAM line: one character per base of the read in forward-reference
    /// orientation, <c>Z/z</c> (CpG), <c>X/x</c> (CHG), <c>H/h</c> (CHH) for a methylated / unmethylated cytosine and <c>.</c> for every other base (also for a cytosine position that carries
    /// another base than C/T, and for bases in an unclassifiable context).
    /// </summary>
    /// <param name="chromosome">Forward reference sequence of the chromosome the read is aligned to.</param>
    /// <param name="read">The aligned read (<see cref="BisulfiteReadAlignment.Read"/>), with its CIGAR for gapped alignments.</param>
    /// <param name="slam"><c>--slam</c> (<see cref="BisulfiteGenome.Slam"/>): the <c>methylation_call_slam</c> string, with <c>z</c> for a T that stayed T and <c>Z</c> for a T read as C.</param>
    public static string BismarkMethylationCalls(string chromosome, BisulfiteRead read, bool slam = false)
    {
        ArgumentNullException.ThrowIfNull(chromosome);
        return XmCall(chromosome, read, slam);
    }

    // The literal port of Bismark's methylation_call (the one the SAM writer uses), so the string carries U/u for a cytosine whose downstream base is unknown, as the script writes it.
    private static string XmCall(string chromosome, BisulfiteRead read, bool slam)
    {
        var strand = (read.ReverseStrand, read.ComplementaryStrand) switch
        {
            (false, false) => BisulfiteStrand.OT,
            (true, false) => BisulfiteStrand.OB,
            (false, true) => BisulfiteStrand.CTOT,
            _ => BisulfiteStrand.CTOB,
        };
        string cigar = read.Cigar ?? read.Sequence.Length.ToString(CultureInfo.InvariantCulture) + "M";
        return BuildMate(chromosome, strand, read.StartPosition, cigar, read, slam).Xm[5..];
    }

    /// <summary>The <c>XM:Z</c> strings of the unique alignments of <see cref="AlignBisulfiteReads"/> (<c>null</c> for the others), parallel to <paramref name="alignments"/>.</summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Single-end alignments.</param>
    public static IReadOnlyList<string?> BismarkMethylationCalls(BisulfiteGenome genome, IEnumerable<BisulfiteReadAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        var result = new List<string?>();
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read is not { } read || a.Chromosome is null)
            {
                result.Add(null);
                continue;
            }

            result.Add(XmCall(genome.GetChromosome(a.Chromosome), read, genome.Slam));
        }

        return result;
    }

    /// <summary>The <c>XM:Z</c> strings of both mates of the unique pair alignments of <see cref="AlignBisulfiteReadPairs"/> (<c>null</c> for the others).</summary>
    /// <param name="genome">The genome the pairs were aligned to.</param>
    /// <param name="alignments">Paired-end alignments.</param>
    public static IReadOnlyList<(string Mate1, string Mate2)?> BismarkMethylationCalls(BisulfiteGenome genome, IEnumerable<BisulfitePairAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        var result = new List<(string, string)?>();
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read1 is not { } read1 || a.Read2 is not { } read2 || a.Chromosome is null)
            {
                result.Add(null);
                continue;
            }

            string sequence = genome.GetChromosome(a.Chromosome);
            result.Add((XmCall(sequence, read1, genome.Slam), XmCall(sequence, read2, genome.Slam)));
        }

        return result;
    }

    private static (MethylationType?[] Top, MethylationType?[] Bottom) ContextsOf(
        BisulfiteGenome genome, string chromosome, Dictionary<string, (MethylationType?[] Top, MethylationType?[] Bottom)> cache)
    {
        if (!cache.TryGetValue(chromosome, out var contexts))
            cache[chromosome] = contexts = CytosineContexts(genome.GetChromosome(chromosome), genome.Slam);
        return contexts;
    }

    #endregion

    #region filter_non_conversion

    /// <summary>The criteria of <c>filter_non_conversion</c>.</summary>
    public sealed record NonConversionFilterOptions
    {
        /// <summary><c>--threshold</c>: a read is removed when it has at least this many methylated non-CG calls (<c>H</c>, <c>X</c>); default 3. Ignored with <see cref="PercentageCutoff"/>.</summary>
        public int Threshold { get; init; } = 3;

        /// <summary><c>--consecutive</c>: the count restarts at every unmethylated call (<c>z</c>, <c>h</c>, <c>x</c>), so only runs of methylated non-CG calls are counted. Mutually exclusive with <see cref="PercentageCutoff"/>.</summary>
        public bool Consecutive { get; init; }

        /// <summary><c>--percentage_cutoff</c> (0-100): a read is removed when the percentage of methylated calls among its non-CG calls, rounded to one decimal, reaches this value and
        /// it has at least <see cref="MinimumCount"/> non-CG calls; <c>null</c> = use <see cref="Threshold"/>.</summary>
        public int? PercentageCutoff { get; init; }

        /// <summary><c>--minimum_count</c> (default 5, at least 1): non-CG calls a read needs before <see cref="PercentageCutoff"/> is evaluated.</summary>
        public int MinimumCount { get; init; } = 5;
    }

    /// <summary>The outcome of <c>filter_non_conversion</c>.</summary>
    /// <param name="Removed">One flag per input read or pair: <c>true</c> when it is written to <c>.nonCG_removed_seqs</c>.</param>
    /// <param name="Analysed">Reads (or pairs) analysed.</param>
    public sealed record NonConversionFilterResult(IReadOnlyList<bool> Removed, int Analysed)
    {
        /// <summary>Reads (pairs) removed.</summary>
        public int RemovedCount => Removed.Count(r => r);

        /// <summary>The report (<c>*.non-conversion_filtering.txt</c>) of the script.</summary>
        /// <param name="inputName">File name printed in the first line.</param>
        /// <param name="options">The options the filter ran with.</param>
        /// <param name="paired"><c>true</c> for the paired-end wording.</param>
        public string FormatReport(string inputName, NonConversionFilterOptions? options = null, bool paired = false)
        {
            options ??= new NonConversionFilterOptions();
            int kicked = RemovedCount;
            string percent = Analysed == 0 ? "N/A" : PerlNumberFormat.Fixed((double)kicked / Analysed * 100, 1);
            string insert = options.Consecutive ? "consecutive " : string.Empty;
            string first = paired
                ? $"Analysed read pairs (paired-end) in file >> {inputName} <<  in total:\t{Analysed}\n"
                : $"Analysed sequences (single-end) in file >> {inputName} << in total:\t{Analysed}\n";
            string second;
            if (options.PercentageCutoff is { } cutoff)
            {
                second = paired
                    ? $"Sequences removed because of apparent non-bisulfite conversion (at least {cutoff}% methylation and {options.MinimumCount} non-CG calls in total in at least one of the reads):\t{kicked} ({percent}%)\n\n"
                    : $"Sequences removed because of apparent non-bisulfite conversion (at least {cutoff}% methylation and {options.MinimumCount} non-CG calls in total per read):\t{kicked} ({percent}%)\n\n";
            }
            else
            {
                second = paired
                    ? $"Sequences removed because of apparent non-bisulfite conversion (at least {options.Threshold} {insert}non-CG calls in one of the reads):\t{kicked} ({percent}%)\n\n"
                    : $"Sequences removed because of apparent non-bisulfite conversion (at least {options.Threshold} {insert}non-CG calls per read):\t{kicked} ({percent}%)\n\n";
            }

            return first + second;
        }
    }

    /// <summary>
    /// <c>filter_non_conversion</c> for single-end data: flags the reads whose methylation call string (<c>XM:Z</c>) shows an apparent non-bisulfite conversion, i.e. methylated non-CG calls
    /// (<c>H</c> in CHH, <c>X</c> in CHG) in a CHH/CHG context where bisulfite should have converted the cytosine.
    /// </summary>
    /// <param name="methylationCalls">One <c>XM:Z</c> string per read (<see cref="BismarkMethylationCalls(BisulfiteGenome,IEnumerable{BisulfiteReadAlignment})"/> or the tag of a Bismark SAM line).</param>
    /// <param name="options">Criteria; <c>null</c> = the script's defaults (threshold 3).</param>
    /// <returns>Per read whether it fails the filter.</returns>
    /// <exception cref="ArgumentException">An option is out of range (threshold &lt; 1, cutoff outside 0-100, minimum count &lt; 1, consecutive together with a percentage cutoff).</exception>
    public static NonConversionFilterResult FilterNonConversion(IEnumerable<string> methylationCalls, NonConversionFilterOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(methylationCalls);
        options = ValidateNonConversionOptions(options);
        var removed = methylationCalls.Select(calls => ReadFailsNonConversion(calls, options)).ToList();
        return new NonConversionFilterResult(removed, removed.Count);
    }

    /// <summary>
    /// <c>filter_non_conversion -p</c>: a read pair fails when either mate fails (the second mate is only examined when the first passed).
    /// </summary>
    /// <param name="methylationCalls">The <c>XM:Z</c> strings of mate 1 and mate 2 of every pair.</param>
    /// <param name="options">Criteria; <c>null</c> = defaults.</param>
    /// <exception cref="ArgumentException">An option is out of range, or a mate has an empty call string (the script dies: "Failed to extract methylation calls").</exception>
    public static NonConversionFilterResult FilterNonConversionPairs(IEnumerable<(string Mate1, string Mate2)> methylationCalls, NonConversionFilterOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(methylationCalls);
        options = ValidateNonConversionOptions(options);
        var removed = new List<bool>();
        foreach (var (mate1, mate2) in methylationCalls)
        {
            if (string.IsNullOrEmpty(mate1) || string.IsNullOrEmpty(mate2))
                throw new ArgumentException("Failed to extract methylation calls from read 1 or read 2 of a sequence pair.", nameof(methylationCalls));
            removed.Add(ReadFailsNonConversion(mate1, options) || ReadFailsNonConversion(mate2, options));
        }

        return new NonConversionFilterResult(removed, removed.Count);
    }

    private static NonConversionFilterOptions ValidateNonConversionOptions(NonConversionFilterOptions? options)
    {
        options ??= new NonConversionFilterOptions();
        if (options.Threshold < 1)
            throw new ArgumentException("The threshold must be a positive number (default 3).", nameof(options));
        if (options.PercentageCutoff is { } cutoff)
        {
            if (options.Consecutive)
                throw new ArgumentException("The options PercentageCutoff and Consecutive are mutually exclusive.", nameof(options));
            if (cutoff is < 0 or > 100)
                throw new ArgumentException("The percentage cutoff has to be within the range 0-100.", nameof(options));
            if (options.MinimumCount < 1)
                throw new ArgumentException("The minimum count of non-CG cytosines has to be 1 or more.", nameof(options));
        }

        return options;
    }

    // One read of filter_non_conversion: the same loop for single-end reads and for each mate of a pair.
    private static bool ReadFailsNonConversion(string calls, NonConversionFilterOptions options)
    {
        int methylatedNonCg = 0;
        int totalNonCg = 0;
        foreach (char c in calls)
        {
            if (c is 'H' or 'X')
            {
                methylatedNonCg++;
                totalNonCg++;
            }
            else if (c is 'h' or 'x')
            {
                totalNonCg++;
            }

            if (options.Consecutive && c is 'z' or 'h' or 'x')
                methylatedNonCg = 0;

            if (options.PercentageCutoff is null && methylatedNonCg >= options.Threshold)
                return true;
        }

        if (options.PercentageCutoff is { } cutoff && totalNonCg >= options.MinimumCount)
        {
            // sprintf("%.1f", n / total * 100) compared as a number
            double percent = double.Parse(PerlNumberFormat.Fixed((double)methylatedNonCg / totalNonCg * 100, 1), CultureInfo.InvariantCulture);
            return percent >= cutoff;
        }

        return false;
    }

    #endregion

    #region bismark2bedGraph

    /// <summary>The methylation calls of one cytosine in the files of the Bismark methylation extractor, aggregated.</summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Position">1-based position of the cytosine (the extractor's coordinate).</param>
    /// <param name="Methylated">Methylated calls (<c>+</c>).</param>
    /// <param name="Unmethylated">Unmethylated calls (<c>-</c>).</param>
    public readonly record struct BismarkCytosineCalls(string Chromosome, int Position, int Methylated, int Unmethylated);

    /// <summary>One input file of <c>bismark2bedGraph</c> (a context file of the methylation extractor, e.g. <c>CpG_context_sample.txt</c>).</summary>
    /// <param name="Name">File name without directory; the script keys its per-chromosome temporary files on it and, without <c>--CX</c>, takes only names that start with <c>CpG</c>.</param>
    /// <param name="Calls">The calls of the file.</param>
    public sealed record BismarkCallFile(string Name, IReadOnlyList<BismarkCytosineCalls> Calls);

    /// <summary>A line of a Bismark coverage file (<c>*.bismark.cov</c>, 1-based) or the same line of a <c>--zero_based</c> / report file (start 0-based).</summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Start">Start coordinate as written.</param>
    /// <param name="End">End coordinate as written.</param>
    /// <param name="Percentage">Methylation percentage (<c>methylated / (methylated + unmethylated) * 100</c>).</param>
    /// <param name="Methylated">Methylated calls.</param>
    /// <param name="Unmethylated">Unmethylated calls.</param>
    public readonly record struct BismarkCoverageRecord(string Chromosome, int Start, int End, double Percentage, int Methylated, int Unmethylated);

    /// <summary>The outputs of <c>bismark2bedGraph</c>.</summary>
    /// <param name="Coverage">The coverage file lines (<c>chr, pos, pos, %, methylated, unmethylated</c>, 1-based), in the order of the script; the bedGraph is the same rows as <c>chr, pos − 1, pos, %</c>.</param>
    public sealed record BismarkBedGraphResult(IReadOnlyList<BismarkCoverageRecord> Coverage)
    {
        /// <summary>The bedGraph (<c>*.bedGraph</c>): the <c>track type=bedGraph</c> line and <c>chr \t start0 \t end \t percentage</c> with Perl's 15-significant-digit number format.</summary>
        public string FormatBedGraph()
        {
            var sb = new StringBuilder("track type=bedGraph\n");
            foreach (var r in Coverage)
                sb.Append(r.Chromosome).Append('\t').Append((r.Start - 1).ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.End.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(PerlNumberFormat.G15(r.Percentage)).Append('\n');
            return sb.ToString();
        }

        /// <summary>
        /// <c>bismark2bedGraph --ucsc</c>: the bedGraph with UCSC chromosome names (<c>*_UCSC.bedGraph.gz</c>): the <c>track</c> line as it is, every chromosome name that does not start with <c>chr</c>
        /// gets that prefix, and <c>MT</c> becomes <c>chrM</c>; the other columns are copied unchanged.
        /// </summary>
        public string FormatUcscBedGraph()
        {
            var sb = new StringBuilder("track type=bedGraph\n");
            foreach (var r in Coverage)
            {
                string chromosome = r.Chromosome == "MT" ? "chrM" : r.Chromosome;
                if (!chromosome.StartsWith("chr", StringComparison.Ordinal))
                    chromosome = "chr" + chromosome;
                sb.Append(chromosome).Append('\t').Append((r.Start - 1).ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.End.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(PerlNumberFormat.G15(r.Percentage)).Append('\n');
            }

            return sb.ToString();
        }

        /// <summary>The coverage file (<c>*.bismark.cov</c>): <c>chr \t pos \t pos \t % \t methylated \t unmethylated</c>.</summary>
        public string FormatCoverage() => FormatCoverageLines(Coverage, zeroBased: false);

        /// <summary>The <c>--zero_based</c> coverage file (<c>*.bismark.zero.cov</c>): the start is the 0-based, half-open coordinate.</summary>
        public string FormatZeroBasedCoverage() => FormatCoverageLines(Coverage, zeroBased: true);

        /// <summary>
        /// The files <c>bismark2bedGraph -o &lt;outputName&gt;</c> writes, with the script's names: the bedGraph and the coverage are always gzip compressed (<c>.gz</c> is appended to <c>-o</c> when missing;
        /// the coverage is <c>bedGraph.gz</c> → <c>bismark.cov.gz</c>, else <c>.bismark.cov.gz</c> appended); with <paramref name="zeroBased"/> the plain-text zero-based coverage is named after the
        /// bedGraph name <em>with</em> its <c>.gz</c> (the script appends <c>.gz</c> before it looks for a <c>bedGraph</c> suffix), i.e. <c>&lt;o&gt;.bedGraph.gz.bismark.zero.cov</c>.
        /// </summary>
        /// <param name="outputName">The <c>-o</c> name, without a path.</param>
        /// <param name="zeroBased"><c>--zero_based</c>: also the zero-based, half-open coverage file.</param>
        /// <param name="ucsc"><c>--ucsc</c>: also the UCSC-named bedGraph, <c>&lt;bedGraph name without .gz&gt;_UCSC.bedGraph.gz</c> (<see cref="FormatUcscBedGraph"/>).</param>
        /// <exception cref="ArgumentException">An empty name or one with path information (the script stops).</exception>
        public IReadOnlyList<CytosineReportFile> ToFiles(string outputName = "x.bedGraph", bool zeroBased = false, bool ucsc = false)
        {
            ArgumentException.ThrowIfNullOrEmpty(outputName);
            if (outputName.Contains('/'))
                throw new ArgumentException("Specify a file name without any path information.", nameof(outputName));
            string bedGraph = outputName.EndsWith(".gz", StringComparison.Ordinal) ? outputName : outputName + ".gz";
            string coverage = bedGraph.EndsWith("bedGraph.gz", StringComparison.Ordinal) ? bedGraph[..^"bedGraph.gz".Length] + "bismark.cov.gz" : bedGraph + ".bismark.cov.gz";
            var files = new List<CytosineReportFile> { new(bedGraph, FormatBedGraph()), new(coverage, FormatCoverage()) };
            if (zeroBased)
                files.Add(new CytosineReportFile(bedGraph + ".bismark.zero.cov", FormatZeroBasedCoverage()));
            if (ucsc)
                files.Add(new CytosineReportFile(bedGraph[..^".gz".Length] + "_UCSC.bedGraph.gz", FormatUcscBedGraph()));
            return files;
        }
    }

    private static string FormatCoverageLines(IEnumerable<BismarkCoverageRecord> records, bool zeroBased)
    {
        var sb = new StringBuilder();
        foreach (var r in records)
        {
            sb.Append(r.Chromosome).Append('\t').Append((zeroBased ? r.Start - 1 : r.Start).ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.End.ToString(CultureInfo.InvariantCulture))
              .Append('\t').Append(PerlNumberFormat.G15(r.Percentage)).Append('\t').Append(r.Methylated.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(r.Unmethylated.ToString(CultureInfo.InvariantCulture)).Append('\n');
        }

        return sb.ToString();
    }

    /// <summary>
    /// <c>bismark2bedGraph</c>: the per-cytosine methylation percentage over the calls of the methylation extractor. The calls of all files are summed per chromosome and position; a position is
    /// written when it has at least <paramref name="cutoff"/> calls (<c>--cutoff</c>, default 1) with <c>methylated / total * 100</c>. Chromosomes come in the script's order: the
    /// per-chromosome temporary file is named after the first input file that has a call on the chromosome (<c>&lt;file&gt;.chr&lt;chromosome&gt;.methXtractor.temp</c>) and the files are processed in
    /// ordinal order of these names, each in ascending position. Without <paramref name="cxContext"/> only files whose name starts with <c>CpG</c> are used (<c>--CX</c> uses all).
    /// </summary>
    /// <param name="files">The extractor context files, in the order they are given to the script.</param>
    /// <param name="cutoff">Minimum number of calls (<c>--cutoff</c>), at least 1.</param>
    /// <param name="cxContext"><c>--CX</c>: use every file, i.e. every cytosine context.</param>
    /// <param name="scaffolds">
    /// <c>--scaffolds</c> / <c>--gazillion</c>: no per-chromosome temporary files; the (merged) calls are sorted by <c>sort -k3,3V -k4,4n</c>, so the chromosomes follow GNU version order
    /// (<c>chr2</c> before <c>chr10</c>, see <see cref="GnuVersionCompare"/>; the key is the field with its leading tab, which also switches off the leading-dot rule) instead of the order of the temporary file names. Two chromosome names that are equal under version order but differ (<c>chr01</c>, <c>chr1</c>)
    /// are interleaved by position with ties decided by the read ids of the lines, which the aggregated calls do not carry: such input is rejected.
    /// <c>--ample_memory</c> and <c>--buffer_size</c> only change how the positions are sorted (arrays, sort buffer) and give the same text, so they need no parameter.
    /// </param>
    /// <returns>The coverage rows (1-based); <see cref="BismarkBedGraphResult.FormatBedGraph"/> gives the bedGraph.</returns>
    /// <exception cref="ArgumentException">No input file is usable ("trying to generate bedGraph files for files not starting with CpG"), a chromosome name contains <c>|</c> or <c>/</c> and collides with another after the script's replacement by <c>_</c>, or a position is not positive.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="cutoff"/> is below 1.</exception>
    public static BismarkBedGraphResult ConvertBismarkToBedGraph(IEnumerable<BismarkCallFile> files, int cutoff = 1, bool cxContext = false, bool scaffolds = false)
    {
        ArgumentNullException.ThrowIfNull(files);
        ArgumentOutOfRangeException.ThrowIfLessThan(cutoff, 1);

        var used = files.Where(f => cxContext || f.Name.StartsWith("CpG", StringComparison.Ordinal)).ToList();
        if (used.Count == 0)
            throw new ArgumentException("It seems that you are trying to generate bedGraph files for files not starting with CpG. Specify cxContext and try again.", nameof(files));

        // chromosome -> (temporary file name, position -> counts). The script opens one temporary file per chromosome name, named after the first input file that contains it.
        var temp = new Dictionary<string, (string TempName, SortedDictionary<int, (long Methylated, long Unmethylated)> Positions)>(StringComparer.Ordinal);
        var sanitized = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var file in used)
        {
            foreach (var call in file.Calls)
            {
                if (call.Position < 1)
                    throw new ArgumentException("Positions of the methylation extractor are 1-based.", nameof(files));
                if (call.Methylated + call.Unmethylated == 0)
                    continue;
                if (!temp.TryGetValue(call.Chromosome, out var entry))
                {
                    string clean = call.Chromosome.Replace('|', '_').Replace('/', '_');
                    if (!scaffolds && sanitized.TryGetValue(clean, out var other) && other != call.Chromosome)
                        throw new ArgumentException($"The chromosomes '{other}' and '{call.Chromosome}' share one temporary file after bismark2bedGraph replaces '|' and '/' by '_'.", nameof(files));
                    sanitized[clean] = call.Chromosome;
                    entry = (file.Name + ".chr" + clean + ".methXtractor.temp", new SortedDictionary<int, (long, long)>());
                    temp[call.Chromosome] = entry;
                }

                entry.Positions.TryGetValue(call.Position, out var counts);
                entry.Positions[call.Position] = (counts.Methylated + call.Methylated, counts.Unmethylated + call.Unmethylated);
            }
        }

        IEnumerable<KeyValuePair<string, (string TempName, SortedDictionary<int, (long Methylated, long Unmethylated)> Positions)>> ordered;
        if (scaffolds)
        {
            // the sort key -k3,3V is the third blank-separated field including its leading tab, so the comparison sees "\t" + name
            var byVersion = Comparer<string>.Create((x, y) => GnuVersionCompare("\t" + x, "\t" + y));
            ordered = temp.OrderBy(kv => kv.Key, byVersion).ToList();
            var names = ordered.Select(kv => kv.Key).ToList();
            for (int i = 1; i < names.Count; i++)
            {
                if (byVersion.Compare(names[i - 1], names[i]) == 0)
                    throw new ArgumentException($"The chromosomes '{names[i - 1]}' and '{names[i]}' are equal under GNU version order; the script's order between their calls depends on the read ids.", nameof(files));
            }
        }
        else
        {
            ordered = temp.OrderBy(kv => kv.Value.TempName, StringComparer.Ordinal);
        }

        var coverage = new List<BismarkCoverageRecord>();
        foreach (var (chromosome, (_, positions)) in ordered)
        {
            foreach (var (position, (methylated, unmethylated)) in positions)
            {
                long total = methylated + unmethylated;
                if (total < cutoff)
                    continue;
                coverage.Add(new BismarkCoverageRecord(chromosome, position, position, (double)methylated / total * 100, checked((int)methylated), checked((int)unmethylated)));
            }
        }

        return new BismarkBedGraphResult(coverage);
    }

    /// <summary>
    /// GNU <c>sort -V</c> / <c>filevercmp</c> order of two strings in the C locale (coreutils 9.x, gnulib <c>filevercmp.c</c>): the order of the key <c>-k3,3V</c> that <c>bismark2bedGraph --scaffolds</c> sorts the chromosome names
    /// by. Runs of digits compare by value (leading zeros ignored), other characters by letter, then by the other punctuation; <c>~</c> sorts before the end of the string; a leading <c>.</c> sorts before other names, and a file suffix
    /// (<c>.[A-Za-z~][A-Za-z0-9~]*</c> repeated) is compared only when the rest is equal.
    /// </summary>
    /// <returns>A negative number, zero or a positive number as <paramref name="a"/> sorts before, equal to or after <paramref name="b"/>.</returns>
    public static int GnuVersionCompare(string a, string b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (a.Length == 0)
            return b.Length == 0 ? 0 : -1;
        if (b.Length == 0)
            return 1;
        if (a[0] == '.')
        {
            if (b[0] != '.')
                return -1;
            if (a.Length == 1)
                return b.Length == 1 ? 0 : -1;
            if (b.Length == 1)
                return 1;
            bool aDotDot = a == "..", bDotDot = b == "..";
            if (aDotDot)
                return bDotDot ? 0 : -1;
            if (bDotDot)
                return 1;
        }
        else if (b[0] == '.')
        {
            return 1;
        }

        int aPrefix = VersionPrefixLength(a), bPrefix = VersionPrefixLength(b);
        bool onePassOnly = aPrefix == a.Length && bPrefix == b.Length;
        int result = VersionRevCompare(a, aPrefix, b, bPrefix);
        return result != 0 || onePassOnly ? result : VersionRevCompare(a, a.Length, b, b.Length);
    }

    private static bool IsAsciiDigit(char c) => c is >= '0' and <= '9';

    private static bool IsAsciiAlpha(char c) => c is (>= 'a' and <= 'z') or (>= 'A' and <= 'Z');

    // gnulib file_prefixlen: the length of the prefix before the longest suffix matching (\.[A-Za-z~][A-Za-z0-9~]*)*$ (not the whole string when it is not empty).
    private static int VersionPrefixLength(string s)
    {
        int n = s.Length, prefixLength = 0, i = 0;
        while (true)
        {
            if (i == n)
                return prefixLength;
            i++;
            prefixLength = i;
            while (i + 1 < n && s[i] == '.' && (IsAsciiAlpha(s[i + 1]) || s[i + 1] == '~'))
            {
                i += 2;
                while (i < n && (IsAsciiAlpha(s[i]) || IsAsciiDigit(s[i]) || s[i] == '~'))
                    i++;
            }
        }
    }

    private static int VersionOrder(string s, int pos, int len)
    {
        if (pos == len)
            return -1;
        char c = s[pos];
        if (IsAsciiDigit(c))
            return 0;
        if (IsAsciiAlpha(c))
            return c;
        return c == '~' ? -2 : c + 256;
    }

    private static int VersionRevCompare(string s1, int len1, string s2, int len2)
    {
        int p1 = 0, p2 = 0;
        while (p1 < len1 || p2 < len2)
        {
            int firstDiff = 0;
            while ((p1 < len1 && !IsAsciiDigit(s1[p1])) || (p2 < len2 && !IsAsciiDigit(s2[p2])))
            {
                int c1 = VersionOrder(s1, p1, len1), c2 = VersionOrder(s2, p2, len2);
                if (c1 != c2)
                    return c1 < c2 ? -1 : 1;
                p1++;
                p2++;
            }

            while (p1 < len1 && s1[p1] == '0')
                p1++;
            while (p2 < len2 && s2[p2] == '0')
                p2++;
            while (p1 < len1 && p2 < len2 && IsAsciiDigit(s1[p1]) && IsAsciiDigit(s2[p2]))
            {
                if (firstDiff == 0)
                    firstDiff = s1[p1] - s2[p2];
                p1++;
                p2++;
            }

            if (p1 < len1 && IsAsciiDigit(s1[p1]))
                return 1;
            if (p2 < len2 && IsAsciiDigit(s2[p2]))
                return -1;
            if (firstDiff != 0)
                return firstDiff < 0 ? -1 : 1;
        }

        return 0;
    }

    /// <summary>
    /// Builds the extractor context files (<c>CpG_context_&lt;sample&gt;.txt</c>, <c>CHG_…</c>, <c>CHH_…</c>, in the order the extractor hands them to <c>bismark2bedGraph</c>)
    /// from the sites of <see cref="CalculateMethylationFromBisulfiteAlignments"/> (0-based sites become 1-based positions, level × coverage the methylated calls).
    /// </summary>
    /// <param name="sample">Sample part of the file names.</param>
    /// <param name="sites">Sites per chromosome.</param>
    public static IReadOnlyList<BismarkCallFile> ToBismarkCallFiles(string sample, IReadOnlyDictionary<string, IReadOnlyList<MethylationSite>> sites)
    {
        ArgumentNullException.ThrowIfNull(sample);
        ArgumentNullException.ThrowIfNull(sites);
        var files = new List<BismarkCallFile>();
        foreach (var (type, prefix) in new[] { (MethylationType.CpG, "CpG"), (MethylationType.CHG, "CHG"), (MethylationType.CHH, "CHH") })
        {
            var calls = new List<BismarkCytosineCalls>();
            foreach (var (chromosome, list) in sites)
            {
                foreach (var site in list.Where(s => s.Type == type))
                {
                    int methylated = MethylatedReads(site);
                    calls.Add(new BismarkCytosineCalls(chromosome, site.Position + 1, methylated, site.Coverage - methylated));
                }
            }

            if (calls.Count > 0)
                files.Add(new BismarkCallFile($"{prefix}_context_{sample}.txt", calls));
        }

        return files;
    }

    /// <summary>
    /// Reads a methylation extractor context file (<c>read id, strand +/-, chromosome, position, call</c>) the way <c>bismark2bedGraph</c> does: the first line is the version header unless
    /// <paramref name="noHeader"/>, lines starting with <c>Bismark</c> are skipped, and a line whose strand sign and call letter disagree is dropped (CpG: <c>+ Z</c> / <c>- z</c>;
    /// other contexts: <c>+ C X H</c> / <c>- c x h</c>). The calls are aggregated per position.
    /// </summary>
    /// <param name="name">File name.</param>
    /// <param name="lines">Lines of the file.</param>
    /// <param name="noHeader"><c>--no_header</c>: the file has no version line.</param>
    /// <param name="removeSpaces">
    /// The input went through <see cref="RemoveSpacesFromExtractorOutput"/> (<c>--remove_spaces</c>). Without it a read identifier must not contain a space: the script sorts by
    /// <c>sort -k4,4n</c> with blank-separated fields, so a space in the identifier shifts the position column and the script's counts are no longer per position.
    /// </param>
    /// <exception cref="ArgumentException">A read identifier contains a space and <paramref name="removeSpaces"/> is false.</exception>
    public static BismarkCallFile ParseMethylationExtractorOutput(string name, IEnumerable<string> lines, bool noHeader = false, bool removeSpaces = false)
    {
        ArgumentNullException.ThrowIfNull(name);
        ArgumentNullException.ThrowIfNull(lines);
        var counts = new Dictionary<(string Chromosome, int Position), (int Methylated, int Unmethylated)>();
        var order = new List<(string Chromosome, int Position)>();
        bool first = true;
        foreach (var line in lines)
        {
            if (first && !noHeader)
            {
                first = false;
                continue;
            }

            first = false;
            if (line.StartsWith("Bismark", StringComparison.Ordinal) || line.Length == 0)
                continue;
            var f = line.TrimEnd('\r', '\n').Split('\t');
            if (f.Length < 5)
                continue;
            if (!removeSpaces && f[0].Contains(' '))
                throw new ArgumentException($"The read identifier '{f[0]}' contains a space; bismark2bedGraph sorts by blank-separated fields and needs --remove_spaces (removeSpaces) for such files.", nameof(lines));
            string state = f[1], call = f[4];
            bool consistent = call.StartsWith('z') || call.StartsWith('Z')
                ? (state == "+" && call == "Z") || (state == "-" && call == "z")
                : (state == "+" && call is "C" or "X" or "H") || (state == "-" && call is "c" or "x" or "h");
            if (!consistent)
                continue;
            var key = (f[2], int.Parse(f[3], CultureInfo.InvariantCulture));
            if (!counts.TryGetValue(key, out var c))
                order.Add(key);
            counts[key] = state == "+" ? (c.Methylated + 1, c.Unmethylated) : (c.Methylated, c.Unmethylated + 1);
        }

        return new BismarkCallFile(name, order.Select(k => new BismarkCytosineCalls(k.Chromosome, k.Position, counts[k].Methylated, counts[k].Unmethylated)).ToList());
    }

    /// <summary>
    /// <c>bismark2bedGraph --remove_spaces</c>: rewrites an extractor file so that no read identifier contains whitespace (<c>s/\s+/_/g</c>), keeping the first five columns of every line
    /// (<c>id, +/-, chromosome, position, call</c>; the three <c>--yacht</c> columns are dropped); the version line is copied as it is unless <paramref name="noHeader"/>. The script writes it to
    /// <c>&lt;input name&gt;.spaces_removed.txt</c> and uses it as the input of the conversion.
    /// </summary>
    /// <param name="name">Name of the input file (a path is cut to its file name, as the script does).</param>
    /// <param name="text">Text of the extractor file.</param>
    /// <param name="noHeader"><c>--no_header</c>: the file has no version line.</param>
    public static BismarkOutputFile RemoveSpacesFromExtractorOutput(string name, string text, bool noHeader = false)
    {
        ArgumentException.ThrowIfNullOrEmpty(name);
        ArgumentNullException.ThrowIfNull(text);
        var output = new StringBuilder();
        var lines = text.Split('\n');
        int count = lines.Length > 0 && lines[^1].Length == 0 ? lines.Length - 1 : lines.Length;
        for (int i = 0; i < count; i++)
        {
            string line = lines[i];
            if (i == 0 && !noHeader)
            {
                output.Append(line).Append('\n');
                continue;
            }

            var f = line.Split('\t');
            string id = System.Text.RegularExpressions.Regex.Replace(f[0], @"\s+", "_");
            output.Append(string.Join('\t', new[] { id }.Concat(f.Skip(1).Take(4)))).Append('\n');
        }

        string file = name.Replace('\\', '/').Split('/')[^1];
        return new BismarkOutputFile(file + ".spaces_removed.txt", output.ToString());
    }

    #endregion
}
