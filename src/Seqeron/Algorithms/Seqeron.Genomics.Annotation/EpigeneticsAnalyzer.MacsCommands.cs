using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — the sibling sub-commands of `macs3 callpeak` (MACS3 3.1.0 `macs3 --help`: filterdup, randsample, predictd, pileup,
// bdgopt, cmbreps, bdgdiff). Their kernels are the ones CallPeaks already runs (duplicate filter, down-sampling, fragment-size model,
// pileup, bedGraph scoring); here each command is a public entry point with the command's own options and output format.
//   filterdup / randsample : Commands/filterdup_cmd.py, randsample_cmd.py; Signal/FixWidthTrack.py, PairedEndTrack.py (filter_dup, sample_percent, print_to_bed)
//   predictd               : Commands/predictd_cmd.py; Signal/PeakModel.py
//   pileup                 : Commands/pileup_v2_cmd.py; Signal/PileupV2.py (pileup_and_write_se / _pe, _pileup_sorted_unit, _write_pv_to_bedGraph)
//   bdgopt / cmbreps       : Commands/bdgopt_cmd.py, cmbreps_cmd.py; Signal/BedGraph.py (apply_func, p2q, overlie), Signal/Prob.py (chisq_logp_e)
//   bdgdiff                : Commands/bdgdiff_cmd.py; Signal/ScoreTrack.py (TwoConditionScores), IO/PeakIO.py (write_to_bed)
public static partial class EpigeneticsAnalyzer
{
    /// <summary>
    /// Wraps read intervals that did not come from a file parser into <see cref="ParsedReads"/>: the tag size is <paramref name="tagSize"/> or, as MACS3's <c>tsize()</c>, the
    /// mean length of the first 10 reads (single-end, truncated to an integer); for fragments it is the mean fragment length (single precision sum, as the BEDPE parser).
    /// </summary>
    /// <exception cref="ArgumentException">No reads, an interval with end &lt;= start, or a non-positive tag size.</exception>
    public static ParsedReads CreateParsedReads(IEnumerable<ReadInterval> reads, bool pairedEnd = false, int? tagSize = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var list = reads.ToList();
        if (list.Count == 0)
            throw new ArgumentException("No reads.", nameof(reads));
        if (list.Any(r => r.End <= r.Start || string.IsNullOrEmpty(r.Chromosome)))
            throw new ArgumentException("Every read needs a chromosome and end > start.", nameof(reads));
        if (tagSize is <= 0)
            throw new ArgumentException("The tag size must be positive.", nameof(tagSize));
        int derived = pairedEnd
            ? (int)((float)list.Sum(r => (long)r.End - r.Start) / list.Count)
            : (int)(list.Take(10).Sum(r => (long)r.End - r.Start) / (double)Math.Min(10, list.Count));
        return new ParsedReads(list, tagSize ?? derived, pairedEnd);
    }

    #region filterdup

    /// <summary>Options of <see cref="FilterDuplicateReads"/> (<c>macs3 filterdup</c>).</summary>
    public sealed record DuplicateFilterOptions
    {
        /// <summary>
        /// <c>--keep-dup N</c>: at most this many tags per strand and 5' position (fragments with the same left and right end for paired-end input);
        /// <c>null</c> = <c>all</c> (nothing removed). The first one is always kept, also for 0. Ignored while <see cref="AutoKeepDuplicates"/> is set.
        /// </summary>
        public int? KeepDuplicates { get; init; }

        /// <summary><c>--keep-dup auto</c> (the filterdup default): the maximum is the smallest x with P(X ≤ x) &gt; 1 − <see cref="PValue"/>, X ~ Binomial(tags, 1 / <see cref="EffectiveGenomeSize"/>).</summary>
        public bool AutoKeepDuplicates { get; init; } = true;

        /// <summary><c>-g</c>: effective genome size (default <c>hs</c>, 2 913 022 398; the shortcut table of MACS3 is the caller's: mm 2 652 783 500, ce 100 286 401, dm 142 573 017).</summary>
        public double EffectiveGenomeSize { get; init; } = 2_913_022_398;

        /// <summary><c>-p</c>: p-value cut-off of the binomial test of <see cref="AutoKeepDuplicates"/> (default 1e-5).</summary>
        public double PValue { get; init; } = 1e-5;

        /// <summary><c>-s</c>: tag size of the output (single-end), default the tag size of the input.</summary>
        public int? TagSize { get; init; }
    }

    /// <summary>The result of <see cref="FilterDuplicateReads"/>.</summary>
    /// <param name="Reads">The kept reads, normalised as MACS3 stores them: every single-end tag is its 5' end extended to <c>TagSize</c> (+ strand: [p, p + size), − strand: [p − size, p)); chromosomes in ordinal order, + strand then − strand, each sorted.</param>
    /// <param name="TotalBefore">Tags (fragments) in the input.</param>
    /// <param name="TotalAfter">Tags (fragments) kept.</param>
    /// <param name="MaxDuplicates">The limit applied (<c>null</c> for <c>all</c>).</param>
    public sealed record DuplicateFilterResult(ParsedReads Reads, long TotalBefore, long TotalAfter, long? MaxDuplicates);

    /// <summary>
    /// <c>macs3 filterdup</c>: removes duplicate tags at the same 5' position and strand (single-end) or fragments with the same left and right
    /// end (paired-end), keeping at most <see cref="DuplicateFilterOptions.KeepDuplicates"/> of them (or the binomial maximum of
    /// <see cref="DuplicateFilterOptions.AutoKeepDuplicates"/>). Write the result with <see cref="FormatReadsAsBed"/>.
    /// </summary>
    /// <param name="reads">Parsed alignments (<c>Parse*</c>).</param>
    /// <param name="options">Options; <c>null</c> = MACS3 defaults (<c>--keep-dup auto -g hs -p 1e-5</c>).</param>
    /// <exception cref="ArgumentException">No reads, a negative keep-dup, a non-positive genome size or a p-value outside (0, 1].</exception>
    public static DuplicateFilterResult FilterDuplicateReads(ParsedReads reads, DuplicateFilterOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        options ??= new DuplicateFilterOptions();
        if (options.KeepDuplicates is < 0)
            throw new ArgumentException("--keep-dup must be 0 or more.", nameof(options));
        if (options.AutoKeepDuplicates && (!(options.EffectiveGenomeSize > 0 && double.IsFinite(options.EffectiveGenomeSize)) || !(options.PValue > 0) || options.PValue > 1))
            throw new ArgumentException("--keep-dup auto needs a positive genome size and a p-value in (0, 1].", nameof(options));

        var tags = BuildTags(reads.Reads.ToList(), reads.PairedEnd, nameof(reads), validate: false);
        long before = TagTotal(tags, reads.PairedEnd);
        long? maximum = options.AutoKeepDuplicates
            ? MaxDuplicateTags(options.EffectiveGenomeSize, before, options.PValue)
            : options.KeepDuplicates;
        if (maximum is { } limit)
            LimitDuplicates(tags, reads.PairedEnd, limit);

        int tagSize = options.TagSize ?? reads.TagSize;
        return new DuplicateFilterResult(TagsToReads(tags, tagSize, reads.PairedEnd), before, TagTotal(tags, reads.PairedEnd), maximum);
    }

    // FWTrack.print_to_bed order and extent: per chromosome (ordinal here; MACS3 walks a hash-ordered set) all + tags, then all − tags.
    private static ParsedReads TagsToReads(Dictionary<string, TagSet> tags, int tagSize, bool pairedEnd)
    {
        var reads = new List<ReadInterval>();
        foreach (var chromosome in tags.Keys.Order(StringComparer.Ordinal))
        {
            var t = tags[chromosome];
            if (pairedEnd)
            {
                for (int i = 0; i < t.Plus.Length; i++)
                    reads.Add(new ReadInterval(chromosome, t.Plus[i], t.Minus[i]));
                continue;
            }
            foreach (int p in t.Plus)
                reads.Add(new ReadInterval(chromosome, p, p + tagSize));
            foreach (int p in t.Minus)
                reads.Add(new ReadInterval(chromosome, p - tagSize, p, true));
        }
        return new ParsedReads(reads, tagSize, pairedEnd);
    }

    /// <summary>
    /// The BED text <c>macs3 filterdup</c> / <c>randsample</c> write (<c>print_to_bed</c>): single-end <c>chrom\tstart\tend\t.\t.\t±</c> with every
    /// tag extended from its 5' end to the tag size (+: [p, p + size), −: [p − size, p)); paired-end <c>chrom\tleft\tright</c>. Chromosomes are in ordinal
    /// order, + tags before − tags, each sorted by 5' position (MACS3 writes the chromosomes in the hash order of a Python set).
    /// </summary>
    /// <param name="reads">Parsed or filtered reads.</param>
    public static string FormatReadsAsBed(ParsedReads reads)
    {
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.Reads.Count == 0)
            return string.Empty;
        var tags = BuildTags(reads.Reads.ToList(), reads.PairedEnd, nameof(reads), validate: false);
        var sb = new StringBuilder();
        foreach (var chromosome in tags.Keys.Order(StringComparer.Ordinal))
        {
            var t = tags[chromosome];
            if (reads.PairedEnd)
            {
                for (int i = 0; i < t.Plus.Length; i++)
                    sb.Append(chromosome).Append('\t').Append(t.Plus[i].ToString(CultureInfo.InvariantCulture)).Append('\t').Append(t.Minus[i].ToString(CultureInfo.InvariantCulture)).Append('\n');
                continue;
            }
            foreach (int p in t.Plus)
                sb.Append(chromosome).Append('\t').Append(p.ToString(CultureInfo.InvariantCulture)).Append('\t').Append((p + reads.TagSize).ToString(CultureInfo.InvariantCulture)).Append("\t.\t.\t+\n");
            foreach (int p in t.Minus)
                sb.Append(chromosome).Append('\t').Append((p - reads.TagSize).ToString(CultureInfo.InvariantCulture)).Append('\t').Append(p.ToString(CultureInfo.InvariantCulture)).Append("\t.\t.\t-\n");
        }
        return sb.ToString();
    }

    #endregion

    #region randsample

    /// <summary>
    /// <c>macs3 randsample</c>: keeps a random subset of the tags (fragments), either <paramref name="percentage"/> percent of them or
    /// <paramref name="number"/> of them (converted to a percentage of the total). Every chromosome (ordinal order) and strand is shuffled with numpy's
    /// legacy <c>RandomState</c> seeded by <paramref name="seed"/> (single-end: <c>np.random.seed</c>; paired-end: <c>RandomState(MT19937(SeedSequence(seed)))</c>,
    /// as MACS3 does), cut to <c>int(round(n × fraction, 5))</c> and sorted again, so the result is identical to MACS3's for a given seed.
    /// </summary>
    /// <param name="reads">Parsed alignments.</param>
    /// <param name="percentage"><c>-p</c>: percentage of tags to keep, in (0, 100]; exclusive with <paramref name="number"/>.</param>
    /// <param name="number"><c>-n</c>: number of tags to keep (at most the total); exclusive with <paramref name="percentage"/>.</param>
    /// <param name="seed"><c>--seed</c>: non-negative seed; <c>null</c> or negative = an unseeded run.</param>
    /// <returns>The kept reads, normalised as in <see cref="FilterDuplicateReads"/>.</returns>
    /// <exception cref="ArgumentException">No reads, neither or both of <paramref name="percentage"/> and <paramref name="number"/>, a percentage outside (0, 100],
    /// or a number larger than the total.</exception>
    /// <remarks>MACS3 3.1.0 processes the single-end chromosomes in the iteration order of a hash-randomised Python <c>set</c>; with more than one chromosome and a seed its result therefore
    /// depends on <c>PYTHONHASHSEED</c>. The ordinal order used here is the order MACS3 shows for the hash seeds that give one (the oracle of the tests selects them).</remarks>
    public static ParsedReads RandomSampleReads(ParsedReads reads, double? percentage = null, long? number = null, int? seed = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        if (percentage is null == number is null)
            throw new ArgumentException("Give exactly one of percentage and number.", nameof(percentage));
        var tags = BuildTags(reads.Reads.ToList(), reads.PairedEnd, nameof(reads), validate: false);
        long total = TagTotal(tags, reads.PairedEnd);

        double fraction;
        if (number is { } n)
        {
            if (n <= 0)
                throw new ArgumentException("The number of tags must be positive.", nameof(number));
            if (n > total)
                throw new ArgumentException($"The number {n} is larger than the total number of tags {total}.", nameof(number));
            fraction = (float)(((double)n / total * 100.0) / 100.0);
        }
        else
        {
            double p = percentage!.Value;
            if (!(p > 0) || p > 100)
                throw new ArgumentException("The percentage must be in (0, 100].", nameof(percentage));
            fraction = (float)(p / 100.0);
        }

        SampleTagsByFraction(tags, fraction, seed is >= 0 ? seed.Value : Random.Shared.Next(), reads.PairedEnd);
        return TagsToReads(tags, reads.TagSize, reads.PairedEnd);
    }

    #endregion

    #region predictd

    /// <summary>The result of <see cref="PredictFragmentSize"/>.</summary>
    /// <param name="FragmentSize">Predicted fragment size d (single-end: the cross-correlation maximum; paired-end: the mean fragment length, truncated).</param>
    /// <param name="AlternativeSizes">The other local maxima of the smoothed cross-correlation above <c>--d-min</c> (ascending; empty for paired-end).</param>
    /// <param name="TagSize">Tag size (single-end) or the mean fragment length (paired-end).</param>
    /// <param name="TotalTags">Tags (single-end) or fragments (paired-end) read.</param>
    /// <param name="PairedPeaks">Paired plus/minus-strand peaks the model was built from (0 for paired-end).</param>
    public sealed record FragmentSizePrediction(int FragmentSize, IReadOnlyList<int> AlternativeSizes, int TagSize, long TotalTags, long PairedPeaks);

    /// <summary>
    /// <c>macs3 predictd</c>: the fragment size of the library. Single-end: the paired-peak cross-correlation model (the model of <see cref="CallPeaks(IEnumerable{ReadInterval}, IEnumerable{ReadInterval}?, PeakCallingOptions?)"/>
    /// without duplicate filtering); paired-end: the mean fragment length (MACS3 ignores <c>-g -s --bw --d-min -m</c> there).
    /// </summary>
    /// <param name="reads">Parsed alignments.</param>
    /// <param name="effectiveGenomeSize"><c>-g</c> (default hs, 2 913 022 398).</param>
    /// <param name="bandWidth"><c>--bw</c> (default 300).</param>
    /// <param name="minFragmentSize"><c>--d-min</c> (default 20): maxima at or below it are not candidates.</param>
    /// <param name="foldLower"><c>-m</c> lower fold-enrichment bound (default 5).</param>
    /// <param name="foldUpper"><c>-m</c> upper bound (default 50).</param>
    /// <param name="tagSize"><c>-s</c> override of the tag size (reported only; the model does not use it).</param>
    /// <exception cref="ArgumentException">No reads, or an invalid option.</exception>
    /// <exception cref="InvalidOperationException">Fewer than 100 paired peaks (MACS3: "Can't find enough pairs of symmetric peaks to build model"), or no maximum above <paramref name="minFragmentSize"/>.</exception>
    public static FragmentSizePrediction PredictFragmentSize(
        ParsedReads reads, double effectiveGenomeSize = 2_913_022_398, int bandWidth = 300, int minFragmentSize = 20, int foldLower = 5, int foldUpper = 50, int? tagSize = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.PairedEnd)
            return new FragmentSizePrediction(reads.TagSize, Array.Empty<int>(), reads.TagSize, reads.Reads.Count, 0);

        var options = new PeakCallingOptions
        {
            EffectiveGenomeSize = effectiveGenomeSize,
            BandWidth = bandWidth,
            MinModelFragmentSize = minFragmentSize,
            ModelFoldLower = foldLower,
            ModelFoldUpper = foldUpper,
        };
        ValidatePeakOptions(options);
        var tags = BuildTags(reads.Reads.ToList(), false, nameof(reads));
        long total = TagTotal(tags, false);
        int size = tagSize ?? reads.TagSize;
        double d = ModelFragmentSize(tags, total, size, options, out var alternatives);
        return new FragmentSizePrediction((int)d, alternatives, size, total, 0);
    }

    #endregion

    #region pileup

    /// <summary>
    /// <c>macs3 pileup</c>: the pileup of the reads as bedGraph rows (<c>chrom start end count</c>, MACS3 <c>pileup_and_write_se</c> / <c>_pe</c>). Single-end: every tag is extended
    /// from its 5' end to <paramref name="extensionSize"/> bp toward the 3' side ([p, p + size) on +, [p − size, p) on −), or, with <paramref name="bothDirections"/> (<c>-B</c>),
    /// by <paramref name="extensionSize"/> bp to both sides of the 5' end; coordinates are clipped at 0. Paired-end: the fragments themselves. Equal neighbouring values are one row; the
    /// first row starts at 0 (a zero segment when the first read starts later); chromosomes are in the order of their first read (single-end) or ordinal (paired-end).
    /// </summary>
    /// <param name="reads">Parsed alignments (no duplicate filtering is applied, as in MACS3).</param>
    /// <param name="extensionSize"><c>--extsize</c> (default 200; ignored for paired-end).</param>
    /// <param name="bothDirections"><c>-B</c>.</param>
    /// <exception cref="ArgumentException">No reads or <paramref name="extensionSize"/> ≤ 0.</exception>
    public static IReadOnlyList<BedGraphRecord> PileupReads(ParsedReads reads, int extensionSize = 200, bool bothDirections = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        if (reads.Reads.Count == 0)
            throw new ArgumentException("No reads.", nameof(reads));
        if (extensionSize <= 0)
            throw new ArgumentException("--extsize must be > 0.", nameof(extensionSize));

        var tags = BuildTags(reads.Reads.ToList(), reads.PairedEnd, nameof(reads), validate: false);
        IEnumerable<string> order = reads.PairedEnd
            ? tags.Keys.Order(StringComparer.Ordinal)
            : reads.Reads.Select(r => r.Chromosome).Distinct(StringComparer.Ordinal); // dict insertion order of FWTrack.locations

        long d = bothDirections ? 2L * extensionSize : extensionSize;
        long five = bothDirections ? d / 2 : 0;
        long three = bothDirections ? d - five : d;

        var records = new List<BedGraphRecord>();
        foreach (var chromosome in order)
        {
            var t = tags[chromosome];
            int[] starts, ends;
            if (reads.PairedEnd)
            {
                starts = t.Plus.Order().ToArray();
                ends = t.Minus.Order().ToArray();
            }
            else
            {
                starts = t.Plus.Select(p => (long)p - five).Concat(t.Minus.Select(p => (long)p - three)).Select(ClipCoordinate).Order().ToArray();
                ends = t.Plus.Select(p => (long)p + three).Concat(t.Minus.Select(p => (long)p + five)).Select(ClipCoordinate).Order().ToArray();
            }

            var (pos, value) = PileupSortedUnit(starts, ends);
            int previous = 0;
            for (int i = 0; i < pos.Length; i++)
            {
                records.Add(new BedGraphRecord(chromosome, previous, pos[i], value[i]));
                previous = pos[i];
            }
        }
        return records;
    }

    // PileupV2._pileup_sorted_unit: (end of the segment, value) of the unit-weight pileup of sorted starts and ends; a segment with the value of the previous one extends it.
    private static (int[] Pos, float[] Value) PileupSortedUnit(int[] starts, int[] ends)
    {
        var pos = new List<int>(starts.Length + ends.Length);
        var value = new List<float>(starts.Length + ends.Length);
        int previousPosition = 0, s = 0, e = 0;
        float z = 0, previousValue = -10000;
        while (s < starts.Length || e < ends.Length)
        {
            int p;
            if (s < starts.Length && (e >= ends.Length || starts[s] < ends[e]))
                p = starts[s];
            else if (e < ends.Length && (s >= starts.Length || ends[e] < starts[s]))
                p = ends[e];
            else
                p = starts[s];

            if (p != previousPosition)
            {
                if (z == previousValue)
                {
                    pos[^1] = p;
                }
                else
                {
                    pos.Add(p);
                    value.Add(z);
                    previousValue = z;
                }
                previousPosition = p;
            }

            while (s < starts.Length && starts[s] == p)
            {
                z += 1;
                s++;
            }
            while (e < ends.Length && ends[e] == p)
            {
                z -= 1;
                e++;
            }
        }
        return (pos.ToArray(), value.ToArray());
    }

    #endregion

    #region bdgopt

    /// <summary>The methods of <c>macs3 bdgopt -m</c>.</summary>
    public enum BedGraphOperation
    {
        /// <summary><c>multiply</c>: value × parameter.</summary>
        Multiply,

        /// <summary><c>add</c>: value + parameter.</summary>
        Add,

        /// <summary><c>max</c>: the larger of the value and the parameter.</summary>
        Max,

        /// <summary><c>min</c>: the smaller of the value and the parameter.</summary>
        Min,

        /// <summary><c>p2q</c>: −log10 p-values to −log10 q-values, Benjamini–Hochberg over the length-weighted scores of the whole track (no parameter).</summary>
        PValueToQValue,
    }

    /// <summary>
    /// <c>macs3 bdgopt</c>: modifies the score column of a bedGraph track. The track is read as <c>BedGraphIO.read_bedGraph(baseline_value=0)</c> (a first row that starts after 0 is preceded by a
    /// 0-valued segment; gaps are absorbed into the next row; rows with equal values are one); the arithmetic is done in double precision and stored in single precision; the rows of
    /// <c>multiply/add/max/min</c> are not merged afterwards (<c>apply_func</c>), those of <c>p2q</c> are (<c>merge_regions</c>). Chromosomes are in ordinal order.
    /// </summary>
    /// <remarks>
    /// <c>p2q</c> follows the algorithm of the documentation and of MACS2 2.2.9.1 / MACS3 3.0.0-3.0.2: q = p + log10(rank) − log10(N) with the rank = the total length of all higher scores + 1,
    /// monotone and floored at 0. MACS3 3.1.0 (<c>BedGraph.py</c>, <c>p2q</c>) has the rank update <c># k += l</c> commented out, so its q-values are p − log10(N) with the rank fixed at 1; that
    /// regression is not reproduced (the rank is what makes the result a Benjamini–Hochberg q-value).
    /// </remarks>
    /// <param name="track">Records of the track (<see cref="ParseBedGraph(string)"/>).</param>
    /// <param name="operation">Method.</param>
    /// <param name="parameter">The extra parameter of multiply/add/max/min (ignored by p2q).</param>
    /// <exception cref="ArgumentException">An empty track.</exception>
    public static IReadOnlyList<BedGraphRecord> OperateBedGraph(IEnumerable<BedGraphRecord> track, BedGraphOperation operation, double parameter = 0)
    {
        ArgumentNullException.ThrowIfNull(track);
        ArgumentGuard.ThrowIfNotFinite(parameter);
        var data = BedGraphTrackOf(track);
        if (data.Count == 0)
            throw new ArgumentException("The bedGraph track has no rows.", nameof(track));
        var chromosomes = data.Keys.Order(StringComparer.Ordinal).ToList();

        if (operation == BedGraphOperation.PValueToQValue)
        {
            var lengths = new Dictionary<float, long>();
            foreach (var chromosome in chromosomes)
            {
                var (ends, values) = data[chromosome];
                int previous = 0;
                for (int i = 0; i < ends.Length; i++)
                {
                    lengths.TryGetValue(values[i], out long length);
                    lengths[values[i]] = length + (ends[i] - previous);
                    previous = ends[i];
                }
            }
            var table = PValueToQValueTable(lengths);
            foreach (var chromosome in chromosomes)
            {
                var (ends, values) = data[chromosome];
                var merged = new List<(int End, float Value)>();
                for (int i = 0; i < ends.Length; i++)
                {
                    float q = table[values[i]];
                    if (merged.Count > 0 && merged[^1].Value == q)
                        merged[^1] = (ends[i], q);
                    else
                        merged.Add((ends[i], q));
                }
                data[chromosome] = (merged.Select(m => m.End).ToArray(), merged.Select(m => m.Value).ToArray());
            }
        }
        else
        {
            foreach (var chromosome in chromosomes)
            {
                var values = data[chromosome].Values;
                for (int i = 0; i < values.Length; i++)
                {
                    double x = values[i];
                    values[i] = (float)(operation switch
                    {
                        BedGraphOperation.Multiply => x * parameter,
                        BedGraphOperation.Add => x + parameter,
                        BedGraphOperation.Max => x > parameter ? x : parameter,
                        BedGraphOperation.Min => x < parameter ? x : parameter,
                        _ => throw new ArgumentOutOfRangeException(nameof(operation), operation, null),
                    });
                }
            }
        }

        return BedGraphRowsOf(data, chromosomes);
    }

    // BedGraph.p2q: float32 f = -log10(N); q = v + (log10(rank) + f), monotone non-increasing, floored at 0; the rank grows by the length of every score.
    private static Dictionary<float, float> PValueToQValueTable(Dictionary<float, long> lengths)
    {
        long total = lengths.Values.Sum();
        float f = (float)-Math.Log10(total);
        float previous = 2147483647f;
        long rank = 1;
        var table = new Dictionary<float, float>(lengths.Count);
        foreach (float v in lengths.Keys.OrderByDescending(x => x))
        {
            float q = (float)(v + (Math.Log10(rank) + f));
            q = Math.Max(0f, Math.Min(previous, q));
            table[v] = q;
            previous = q;
            rank += lengths[v];
        }
        return table;
    }

    // BedGraphIO.write_bedGraph: chromosomes in the given order, rows (previous end, end, value).
    private static List<BedGraphRecord> BedGraphRowsOf(Dictionary<string, (int[] Ends, float[] Values)> data, IEnumerable<string> chromosomes)
    {
        var rows = new List<BedGraphRecord>();
        foreach (var chromosome in chromosomes)
        {
            var (ends, values) = data[chromosome];
            int previous = 0;
            for (int i = 0; i < ends.Length; i++)
            {
                rows.Add(new BedGraphRecord(chromosome, previous, ends[i], values[i]));
                previous = ends[i];
            }
        }
        return rows;
    }

    #endregion

    #region cmbreps

    /// <summary>The methods of <c>macs3 cmbreps -m</c>.</summary>
    public enum BedGraphCombination
    {
        /// <summary><c>fisher</c>: Fisher's combined probability test of −log10 p-value tracks: −log10 of the upper tail of χ² with 2n degrees of freedom at 2·Σ(−log10 p)/log10(e).</summary>
        Fisher,

        /// <summary><c>max</c>: the largest value of the replicates.</summary>
        Max,

        /// <summary><c>mean</c>: the mean of the values.</summary>
        Mean,
    }

    /// <summary>
    /// <c>macs3 cmbreps</c>: combines the bedGraph tracks of replicates (at least two) over the chromosomes they all contain (ordinal order). At every position where
    /// any track changes the values are combined (<c>bedGraphTrackI.overlie</c>: the union of the breakpoints, up to the end of the shortest track; neighbouring rows of equal combined value are
    /// one); max/mean take the scores as they are, fisher expects −log10 p-values.
    /// </summary>
    /// <param name="replicates">Tracks, each as records (<see cref="ParseBedGraph(string)"/>).</param>
    /// <param name="method">Method.</param>
    /// <exception cref="ArgumentException">Fewer than two tracks or no chromosome common to all.</exception>
    public static IReadOnlyList<BedGraphRecord> CombineBedGraphReplicates(IReadOnlyList<IEnumerable<BedGraphRecord>> replicates, BedGraphCombination method)
    {
        ArgumentNullException.ThrowIfNull(replicates);
        if (replicates.Count < 2)
            throw new ArgumentException("At least two replicate tracks are required.", nameof(replicates));

        if (replicates.Any(r => r is null))
            throw new ArgumentException("A replicate track is null.", nameof(replicates));
        var tracks = replicates.Select(BedGraphTrackOf).ToList();
        var common = tracks[0].Keys.Where(c => tracks.All(t => t.ContainsKey(c))).Order(StringComparer.Ordinal).ToList();
        if (common.Count == 0)
            throw new ArgumentException("The replicate tracks share no chromosome.", nameof(replicates));

        const double Log10EDouble = 0.43429448190325176; // BedGraph.py LOG10_E (a Python double, unlike the float of ScoreTrack.py)
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, null);
        double Combine(double[] x) => method switch
        {
            BedGraphCombination.Max => x.Max(),
            BedGraphCombination.Mean => SequentialSum(x) / x.Length,
            _ => StatisticsHelper.Macs3ChiSquareEvenLogPValue(2 * SequentialSum(x) / Log10EDouble, 2 * (uint)x.Length, log10: true),
        };

        var output = new List<BedGraphRecord>();
        foreach (var chromosome in common)
        {
            var ends = tracks.Select(t => t[chromosome].Ends).ToList();
            var values = tracks.Select(t => t[chromosome].Values).ToList();
            var index = new int[tracks.Count];
            var current = new double[tracks.Count];
            var rows = new List<(int End, float Value)>();
            while (true)
            {
                int lowest = int.MaxValue;
                for (int k = 0; k < tracks.Count; k++)
                    lowest = Math.Min(lowest, ends[k][index[k]]);
                for (int k = 0; k < tracks.Count; k++)
                    current[k] = values[k][index[k]];

                float combined = (float)Combine(current);
                if (lowest > 0)
                {
                    if (rows.Count > 0 && rows[^1].Value == combined)
                        rows[^1] = (lowest, combined);
                    else
                        rows.Add((lowest, combined));
                }
                bool exhausted = false;
                for (int k = 0; k < tracks.Count; k++)
                {
                    if (ends[k][index[k]] != lowest)
                        continue;
                    if (++index[k] >= ends[k].Length)
                    {
                        exhausted = true;
                        break;
                    }
                }
                if (exhausted)
                    break;
            }

            int start = 0;
            foreach (var (end, value) in rows)
            {
                output.Add(new BedGraphRecord(chromosome, start, end, value));
                start = end;
            }
        }
        return output;
    }

    // Python sum(): left-to-right double additions starting from the integer 0.
    private static double SequentialSum(double[] x)
    {
        double sum = 0;
        foreach (double v in x)
            sum += v;
        return sum;
    }

    #endregion

    #region bdgdiff

    /// <summary>One differential region of <see cref="CallDifferentialPeaks"/>.</summary>
    /// <param name="Chromosome">Chromosome.</param>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">End (exclusive).</param>
    /// <param name="Score">Mean log10 likelihood ratio over the region, weighted by the lengths of its segments (single precision).</param>
    public readonly record struct DifferentialPeak(string Chromosome, int Start, int End, float Score);

    /// <summary>The three outputs of <c>macs3 bdgdiff</c>.</summary>
    /// <param name="Condition1">Regions enriched in condition 1 and stronger there than in condition 2.</param>
    /// <param name="Condition2">Regions enriched in condition 2 and stronger there than in condition 1.</param>
    /// <param name="Common">Regions enriched in both conditions with no significant difference.</param>
    public sealed record DifferentialPeaks(IReadOnlyList<DifferentialPeak> Condition1, IReadOnlyList<DifferentialPeak> Condition2, IReadOnlyList<DifferentialPeak> Common);

    /// <summary>
    /// <c>macs3 bdgdiff</c>: differential regions between two conditions from the treatment pileup and control lambda bedGraphs of <c>callpeak -B</c> (not <c>--SPMR</c>).
    /// The four tracks are merged over their common chromosomes (ordinal order) up to the end of the shortest one; for every segment three log10 likelihood ratios are computed
    /// on <c>(value + 0.01) × depth factor</c> (single precision): treatment 1 vs control 1, treatment 2 vs control 2 (asymmetric, sign = direction) and treatment 1 vs treatment 2 (symmetric).
    /// A segment is condition-1 specific when its first ratio ≥ <paramref name="cutoff"/> and the third ≥ cutoff, condition-2 specific when the second ≥ cutoff and the third ≤ −cutoff, common
    /// when both enrichments ≥ cutoff and |third| ≤ cutoff; qualifying segments whose gap is at most <paramref name="maxGap"/> are merged and kept when at least <paramref name="minLength"/> long.
    /// </summary>
    /// <remarks>
    /// MACS3 stores for every segment the row <c>(start of the segment, scores of the segment)</c> and reads a flagged row <c>i</c> as the interval from <c>pos[i − 1]</c> to <c>pos[i]</c>, i.e. the
    /// interval of the preceding segment (the first row is read as [0, 0)). That pairing (identical in MACS2 2.2.9.1) is reproduced because it defines the tool's output; the oracle tests lock it.
    /// </remarks>
    /// <param name="treatment1">Treatment pileup of condition 1.</param>
    /// <param name="control1">Control lambda of condition 1.</param>
    /// <param name="treatment2">Treatment pileup of condition 2.</param>
    /// <param name="control2">Control lambda of condition 2.</param>
    /// <param name="cutoff"><c>-C</c>: log10 likelihood-ratio cut-off (default 3).</param>
    /// <param name="minLength"><c>-l</c>: minimum region length (default 200).</param>
    /// <param name="maxGap"><c>-g</c>: maximum gap for merging (default 100).</param>
    /// <param name="depth1"><c>--d1</c>: sequencing depth of condition 1 (millions; only the ratio to <paramref name="depth2"/> matters; default 1).</param>
    /// <param name="depth2"><c>--d2</c>: depth of condition 2 (default 1). The larger library is scaled down to the smaller one.</param>
    /// <exception cref="ArgumentException">Depths not positive, <paramref name="maxGap"/> ≥ <paramref name="minLength"/> (MACS3 reports it as an error and continues; here it is refused), or no chromosome common to the four tracks.</exception>
    public static DifferentialPeaks CallDifferentialPeaks(
        IEnumerable<BedGraphRecord> treatment1, IEnumerable<BedGraphRecord> control1, IEnumerable<BedGraphRecord> treatment2, IEnumerable<BedGraphRecord> control2,
        double cutoff = 3, int minLength = 200, int maxGap = 100, double depth1 = 1, double depth2 = 1)
    {
        ArgumentNullException.ThrowIfNull(treatment1);
        ArgumentNullException.ThrowIfNull(control1);
        ArgumentNullException.ThrowIfNull(treatment2);
        ArgumentNullException.ThrowIfNull(control2);
        ArgumentGuard.ThrowIfNotFinite(cutoff);
        if (!(depth1 > 0 && double.IsFinite(depth1)) || !(depth2 > 0 && double.IsFinite(depth2)))
            throw new ArgumentException("The sequencing depths must be positive and finite.", nameof(depth1));
        if (maxGap >= minLength)
            throw new ArgumentException($"MAXGAP should be smaller than MINLEN: maxGap = {maxGap}, minLength = {minLength}.", nameof(maxGap));

        // bdgdiff_cmd.run: the larger library is scaled down to the smaller one.
        if (depth1 > depth2)
            (depth1, depth2) = (depth2 / depth1, 1.0);
        else if (depth1 < depth2)
            (depth1, depth2) = (1.0, depth1 / depth2);
        else
            (depth1, depth2) = (1.0, 1.0);
        float factor1 = (float)depth1, factor2 = (float)depth2, pseudocount = 0.01f, cut = (float)cutoff;

        var t1 = BedGraphTrackOf(treatment1);
        var c1 = BedGraphTrackOf(control1);
        var t2 = BedGraphTrackOf(treatment2);
        var c2 = BedGraphTrackOf(control2);
        var common = t1.Keys.Where(c => c1.ContainsKey(c) && t2.ContainsKey(c) && c2.ContainsKey(c)).Order(StringComparer.Ordinal).ToList();
        if (common.Count == 0)
            throw new ArgumentException("The four bedGraph tracks share no chromosome.", nameof(treatment1));

        var cat1 = new List<DifferentialPeak>();
        var cat2 = new List<DifferentialPeak>();
        var cat3 = new List<DifferentialPeak>();
        float Scaled(float value, float factor) => (value + pseudocount) * factor;
        foreach (var chromosome in common)
        {
            // TwoConditionScores.build_chromosome: row k = (position of the previous breakpoint, scores of the segment ending at the next one).
            var tracks = new[] { t1[chromosome], c1[chromosome], t2[chromosome], c2[chromosome] };
            var index = new int[4];
            var pos = new List<int>();
            var s1 = new List<float>();
            var s2 = new List<float>();
            var s3 = new List<float>();
            int previous = 0;
            while (true)
            {
                int minimum = Math.Min(Math.Min(tracks[0].Ends[index[0]], tracks[1].Ends[index[1]]), Math.Min(tracks[2].Ends[index[2]], tracks[3].Ends[index[3]]));
                float a1 = tracks[0].Values[index[0]], b1 = tracks[1].Values[index[1]], a2 = tracks[2].Values[index[2]], b2 = tracks[3].Values[index[3]];
                pos.Add(previous);
                s1.Add(AsymmetricLogLikelihoodRatio(Scaled(a1, factor1), Scaled(b1, factor1)));
                s2.Add(AsymmetricLogLikelihoodRatio(Scaled(a2, factor2), Scaled(b2, factor2)));
                s3.Add(SymmetricLogLikelihoodRatio(Scaled(a1, factor1), Scaled(a2, factor2)));
                previous = minimum;

                bool exhausted = false;
                for (int k = 0; k < 4; k++)
                {
                    if (tracks[k].Ends[index[k]] == minimum && ++index[k] >= tracks[k].Ends.Length)
                        exhausted = true;
                }
                if (exhausted)
                    break;
            }

            var indices1 = new List<int>();
            var indices2 = new List<int>();
            var indices3 = new List<int>();
            for (int i = 0; i < pos.Count; i++)
            {
                bool sig1 = s1[i] >= cut, sig2 = s2[i] >= cut;
                if (sig1 && s3[i] >= cut)
                    indices1.Add(i);
                if (s3[i] <= -1 * cut && sig2)
                    indices2.Add(i);
                if (sig1 && sig2 && s3[i] >= -1 * cut && s3[i] <= cut)
                    indices3.Add(i);
            }

            AddDifferentialRegions(cat1, chromosome, indices1, pos, i => s3[i], maxGap, minLength);
            AddDifferentialRegions(cat2, chromosome, indices2, pos, i => -1 * s3[i], maxGap, minLength);
            AddDifferentialRegions(cat3, chromosome, indices3, pos, i => Math.Abs(s3[i]), maxGap, minLength);
        }
        return new DifferentialPeaks(cat1, cat2, cat3);
    }

    // TwoConditionScores.__add_a_peak: startpos = pos[i - 1] (the last row for i = 0, then fixed to 0), endpos = pos[i]; merge when the gap to the previous region is <= max_gap.
    private static void AddDifferentialRegions(
        List<DifferentialPeak> peaks, string chromosome, List<int> indices, List<int> pos, Func<int, float> score, int maxGap, int minLength)
    {
        if (indices.Count == 0)
            return;
        int StartOf(int k) => indices[k] == 0 ? 0 : pos[indices[k] - 1];
        int EndOf(int k) => pos[indices[k]];

        var content = new List<(int Start, int End, float Score)> { (StartOf(0), EndOf(0), score(indices[0])) };
        void Close()
        {
            if (content[^1].End - content[0].Start < minLength)
                return;
            double sum = 0;
            int length = 0;
            foreach (var (start, end, value) in content)
            {
                sum += (double)value * (end - start);
                length += end - start;
            }
            if (length == 0)
                throw new InvalidOperationException("A differential region of length 0 (MACS3: ZeroDivisionError).");
            peaks.Add(new DifferentialPeak(chromosome, content[0].Start, content[^1].End, (float)(sum / length)));
        }

        for (int k = 1; k < indices.Count; k++)
        {
            if (StartOf(k) - content[^1].End <= maxGap)
            {
                content.Add((StartOf(k), EndOf(k), score(indices[k])));
            }
            else
            {
                Close();
                content = new List<(int, int, float)> { (StartOf(k), EndOf(k), score(indices[k])) };
            }
        }
        Close();
    }

    /// <summary>
    /// The BED text <c>macs3 bdgdiff</c> writes for one category (<c>PeakIO.write_to_bed</c> without the track line): <c>chrom\tstart\tend\t{prefix}{n}\t{score:%.6g}</c>, the regions numbered from 1
    /// over the chromosomes in ordinal order. MACS3 names the three files' regions <c>{prefix}_cond1_n</c>, <c>{prefix}_cond2_n</c> and <c>{prefix}_common_n</c>.
    /// </summary>
    /// <param name="peaks">Regions of one category.</param>
    /// <param name="namePrefix">Name prefix, e.g. <c>diff_cond1_</c>.</param>
    public static string FormatDifferentialPeaks(IEnumerable<DifferentialPeak> peaks, string namePrefix)
    {
        ArgumentNullException.ThrowIfNull(peaks);
        ArgumentNullException.ThrowIfNull(namePrefix);
        var sb = new StringBuilder();
        int n = 0;
        foreach (var p in peaks.OrderBy(x => x.Chromosome, StringComparer.Ordinal))
        {
            n++;
            sb.Append(p.Chromosome).Append('\t').Append(p.Start.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(p.End.ToString(CultureInfo.InvariantCulture))
                .Append('\t').Append(namePrefix).Append(n.ToString(CultureInfo.InvariantCulture)).Append('\t')
                .Append(((double)p.Score).ToString("G6", CultureInfo.InvariantCulture).Replace("E", "e", StringComparison.Ordinal)).Append('\n');
        }
        return sb.ToString();
    }

    #endregion
}
