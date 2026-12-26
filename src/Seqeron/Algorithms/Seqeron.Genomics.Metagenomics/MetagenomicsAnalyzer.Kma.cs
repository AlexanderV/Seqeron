using System.Numerics;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Read mapping against a gene database as KMA 1.4.14 does it for ResFinder / PointFinder read input
/// (<c>kma -t_db DB -e 1.0 (-ipe r1 r2 | -i r) -apm p -cge -1t1 -t 1</c>): read trimming, k-mer mapping with pair
/// scoring, alignment, ConClave assignment (scheme 1), assembly, consensus and the <c>.res</c> statistics; and with
/// ResFinder's Nanopore arguments <c>-ont -md 5</c>.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    // kma's default minimum read / alignment length and Phred cut-off.
    private const int KmaMinLength = 16;
    private const int KmaMinPhred = 20;

    /// <summary>A sequencing read; <see cref="Qualities"/> is the FASTQ quality line (null for FASTA input).</summary>
    public sealed record KmaRead(string Sequence, string? Qualities = null)
    {
        /// <summary>Read name (the FASTA / FASTQ header), written to SAM output.</summary>
        public string? Name { get; init; }
    }

    /// <summary>Settings of a KMA run; the defaults are ResFinder's command line.</summary>
    public sealed record KmaOptions
    {
        /// <summary>Largest p-value of a template that is assembled and reported (<c>-e</c>; ResFinder passes 1.0).</summary>
        public double EValue { get; init; } = 1.0;

        /// <summary>
        /// KMA 1.4.14 (1) stores a read pair as a proper pair even when no template aligned both mates, and then assigns
        /// it to whatever template its buffer happens to hold, and (2) in a pair that is not proper reads the second
        /// mate's candidate templates one element too early. Off (default): as KMA. On: such a pair counts as two single
        /// reads, and the second mate gets its own candidates.
        /// </summary>
        public bool CorrectReferenceDefects { get; init; }

        /// <summary>
        /// KMA's preset for third-generation reads (<c>-ont</c>, ResFinder <c>--nanopore</c>): reads of mean quality
        /// below 10 are dropped; templates within 90 % of the best k-mer and alignment score stay candidates; minimum
        /// relative score 0.25 and read or template cover 0.7; ConClave ranks by score per template length; seeds are
        /// trimmed by 2 bp; the consensus uses the nanopore base caller (support 0.7).
        /// </summary>
        public bool Nanopore { get; init; }

        /// <summary>Smallest mean depth of a reported template (<c>-md</c>). Null: 0, and 5 in the ResFinder methods
        /// with <see cref="Nanopore"/> (ResFinder passes <c>-ont -md 5</c>).</summary>
        public double? MinimumDepth { get; init; }
    }

    /// <summary>One line of KMA's <c>.res</c> file together with the template's block of the <c>.aln</c> file.</summary>
    public sealed record KmaHit(
        string Template, long Score, long Expected, int TemplateLength, double TemplateIdentity, double TemplateCoverage,
        double QueryIdentity, double QueryCoverage, double Depth, double QValue, double PValue,
        string AlignedTemplate, string AlignmentMarkers, string AlignedQuery)
    {
        /// <summary>The consensus sequence (<c>.fsa</c>): the aligned query without gaps.</summary>
        public string Consensus => AlignedQuery.Replace("-", string.Empty, StringComparison.Ordinal);
    }

    private sealed record KmaSettings
    {
        public double EValue { get; init; }

        public double MinScore { get; init; } = 0.5;

        public double MinFraction { get; init; } = 1.0;

        public bool CorrectReferenceDefects { get; init; }

        // Proximity scoring with a negative -proxi: every candidate adds its own score to its ConClave total.
        public bool SoftProximity { get; init; }

        public double ReadCover { get; init; }

        public int MinQuality { get; init; }

        public int SeedTrim { get; init; }

        public bool Nanopore { get; init; }

        public double MinDepth { get; init; }

        // Penalty for opening a gap (-W1): -5 with -cge, else -3.
        public int GapOpen { get; init; } = KmaGapOpen;

        // -ex_mode.
        public bool Exhaustive { get; init; }
    }

    /// <summary>
    /// Maps reads to a database of gene sequences and assembles each template's consensus, as KMA with ResFinder's
    /// options does. With <paramref name="mates"/> the two lists are the two files of a paired-end run.
    /// </summary>
    /// <param name="database">The templates (FASTA header, sequence); templates of at most 16 bp are not indexed.</param>
    /// <param name="reads">Single-end reads, or the first reads of the pairs.</param>
    /// <param name="mates">The second reads of the pairs, in the same order.</param>
    /// <param name="options">Run settings.</param>
    public static IReadOnlyList<KmaHit> KmaMapReads(
        IEnumerable<(string Name, string Sequence)> database,
        IEnumerable<KmaRead> reads,
        IEnumerable<KmaRead>? mates = null,
        KmaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(database);
        ArgumentNullException.ThrowIfNull(reads);
        options ??= new KmaOptions();

        var index = KmaIndex.Build(database);
        var settings = new KmaSettings
        {
            EValue = options.EValue,
            CorrectReferenceDefects = options.CorrectReferenceDefects,
            MinDepth = options.MinimumDepth ?? 0,
        };
        if (options.Nanopore)
        {
            settings = settings with
            {
                Nanopore = true,
                MinScore = 0.25,
                MinFraction = 0.9,
                SoftProximity = true,
                ReadCover = 0.7,
                MinQuality = 10,
                SeedTrim = 2,
            };
        }

        var input = KmaReadInput(reads.ToList(), mates?.ToList(), settings.MinQuality);
        return new KmaRun(index, settings).Run(input);
    }

    // run_input / run_input_PE: quality or N trimming and the length filter.
    private static List<KmaInput> KmaReadInput(List<KmaRead> reads, List<KmaRead>? mates, int minQuality)
    {
        if (mates is not null && mates.Count != reads.Count)
            throw new ArgumentException("Paired-end input needs one second read per first read.", nameof(mates));

        int scale = KmaPhredScale(reads);
        // The pairs share the first file's scale; the second file is looked at only when the first gives none.
        if (scale == 0 && mates is not null)
            scale = KmaPhredScale(mates);
        var records = new List<KmaInput>();
        for (int i = 0; i < reads.Count; i++)
        {
            byte[] read = KmaTrim(reads[i], scale, minQuality, out bool passes);
            bool fastq = reads[i].Qualities is not null;
            if (mates is null)
            {
                // Single-end FASTQ keeps reads of the minimum length, FASTA only longer ones.
                if (passes && (fastq ? read.Length >= KmaMinLength : read.Length > KmaMinLength))
                    records.Add(new KmaInput(read, null, i));
                continue;
            }

            byte[] mate = KmaTrim(mates[i], scale, minQuality, out bool matePasses);
            bool first = passes && read.Length > KmaMinLength, second = matePasses && mate.Length > KmaMinLength;
            if (first && second)
                records.Add(new KmaInput(read, mate, i));
            else if (first)
                records.Add(new KmaInput(read, null, i));
            else if (second)
                records.Add(new KmaInput(mate, null, i, FirstIsMate: true));
        }

        return records;
    }

    // getPhredFileBuff.
    private static int KmaPhredScale(List<KmaRead> reads)
    {
        int scale = 33, longest = 0;
        foreach (var read in reads)
        {
            if (read.Qualities is not { } qualities)
                continue;
            foreach (char c in qualities)
            {
                if (c < 33)
                    return 0;
                if (c is > (char)53 and < (char)59)
                    return 33;
                if (c > 94)
                    scale = 64;
            }

            longest = Math.Max(longest, qualities.Length);
        }

        return longest <= 301 ? scale : 33;
    }

    // nanoCaller's replacement of an insignificant gap: the most frequent base among A, C, G, T and N.
    private static char KmaMostFrequentBase(ushort[] cell)
    {
        int top = 0, symbol = -1;
        for (int j = 0; j < 5; j++)
        {
            if (top < cell[j])
            {
                top = cell[j];
                symbol = j;
            }
        }

        return symbol < 0 ? '-' : "acgtn"[symbol];
    }

    // Trimmed sequence; passes is false when a FASTQ read's mean quality is below -eq.
    private static byte[] KmaTrim(KmaRead read, int scale, int minQuality, out bool passes)
    {
        ArgumentNullException.ThrowIfNull(read);
        byte[] sequence = KmaEncode(read.Sequence);
        int start = 0;
        int end = Math.Max(sequence.Length - 1, 0);
        if (read.Qualities is { } qualities)
        {
            if (qualities.Length != sequence.Length)
                throw new ArgumentException("A read's quality string must be as long as its sequence.", nameof(read));
            int cut = scale + KmaMinPhred;
            while (end >= start && sequence.Length > 0 && qualities[end] < cut)
                end--;
            end++;
            while (start < end && sequence.Length > 0 && qualities[start] < cut)
                start++;
        }
        else
        {
            while (end >= start && sequence.Length > 0 && sequence[end] == 4)
                end--;
            end++;
            while (start < end && sequence.Length > 0 && sequence[start] == 4)
                start++;
        }

        byte[] trimmed = sequence.Length == 0 || end <= start ? [] : sequence[start..end];
        passes = minQuality == 0 || read.Qualities is null
                 || (trimmed.Length > 0 && KmaMeanQuality(read.Qualities.AsSpan(start, trimmed.Length), scale) >= minQuality);
        return trimmed;
    }

    // eQual: the Phred value of the mean error probability (KMA's table holds 10^(-q/10) to 16 decimals), rounded up.
    private static double KmaMeanQuality(ReadOnlySpan<char> qualities, int scale)
    {
        double sum = 0;
        foreach (char c in qualities)
        {
            double probability = Math.Pow(10, -Math.Max(c - scale, 0) / 10.0);
            sum += double.Parse(probability.ToString("F16", System.Globalization.CultureInfo.InvariantCulture),
                System.Globalization.CultureInfo.InvariantCulture);
        }

        return Math.Ceiling(-10 * Math.Log10(sum / qualities.Length));
    }

    // A read (or read pair) with the templates it aligned to best: the input of ConClave.
    private sealed record KmaFragment(byte[] Sequence, int Score, int[] Templates, byte[]? Mate)
    {
        public KmaSamRead? Sam { get; init; }

        public KmaSamRead? MateSam { get; init; }
    }

    private sealed record KmaAssembled(byte[] Sequence, int Score, KmaSamRead? Sam = null);

    // An input record: a read, or a pair. FirstIsMate: only the second read of the pair passed the filters.
    private sealed record KmaInput(byte[] Read, byte[]? Mate, int Index, bool FirstIsMate = false);

    // A value of the x87 80-bit format (64-bit mantissa, round to even), kept exactly as numerator / power of two.
    private readonly record struct Extended(BigInteger Numerator, int Scale)
    {
        public int Sign => Numerator.Sign;

        public static Extended Of(long value) => new(value, 0);

        public static Extended operator +(Extended a, Extended b)
        {
            int scale = Math.Max(a.Scale, b.Scale);
            return Round((a.Numerator << (scale - a.Scale)) + (b.Numerator << (scale - b.Scale)), BigInteger.One << scale);
        }

        public static Extended operator -(Extended a, Extended b) => a + new Extended(-b.Numerator, b.Scale);

        public static Extended operator *(Extended a, Extended b)
            => Round(a.Numerator * b.Numerator, BigInteger.One << (a.Scale + b.Scale));

        public static Extended operator /(Extended a, Extended b)
            => Round(a.Numerator << b.Scale, b.Numerator << a.Scale);

        public long Truncate() => (long)BigInteger.Divide(Numerator, BigInteger.One << Scale);

        public double ToDouble() => (double)Numerator / Math.Pow(2, Scale);

        private static Extended Round(BigInteger numerator, BigInteger denominator)
        {
            if (numerator.IsZero)
                return new Extended(BigInteger.Zero, 0);
            int sign = numerator.Sign * denominator.Sign;
            BigInteger n = BigInteger.Abs(numerator), d = BigInteger.Abs(denominator);
            int shift = 64 - (int)(n.GetBitLength() - d.GetBitLength());
            BigInteger quotient, remainder, divisor;
            while (true)
            {
                BigInteger dividend = shift >= 0 ? n << shift : n;
                divisor = shift >= 0 ? d : d << -shift;
                quotient = BigInteger.DivRem(dividend, divisor, out remainder);
                if (quotient.GetBitLength() <= 64)
                    break;
                shift--;
            }

            int half = (remainder << 1).CompareTo(divisor);
            if (half > 0 || (half == 0 && !quotient.IsEven))
                quotient++;
            return shift >= 0 ? new Extended(sign * quotient, shift) : new Extended(sign * (quotient << -shift), 0);
        }
    }

    // p_chisqr of stdstat.c (chi-square, one degree of freedom).
    private static double KmaChiSquareP(double q)
    {
        if (q < 0)
            return 1e-26;
        if (q <= 49)
            return 1 - 1.772453850 * StatisticsHelper.ErfFdlibm(Math.Sqrt(0.5 * q)) / Math.Sqrt(Math.PI);

        ReadOnlySpan<double> quantiles =
        [
            114.5242, 109.9604, 105.3969, 100.8337, 96.27476, 91.71701, 87.16164, 82.60901, 78.05917, 73.51245,
            68.96954, 64.43048, 59.89615, 55.36699, 50.84417, 46.32844,
        ];
        for (int i = 0; i < quantiles.Length; i++)
        {
            if (q > quantiles[i])
                return Math.Pow(10, i - 26);
        }

        return 1e-10; // 41.82144 < q: the next step of fastp's table, always exceeded by q > 49
    }

    private sealed partial class KmaRun(KmaIndex index, KmaSettings settings)
    {
        private readonly KmaTemplateIndex?[] _templates = new KmaTemplateIndex?[index.Count];
        private readonly long[] _alignmentScores = new long[index.Count];
        private readonly long[] _uniqueScores = new long[index.Count];
        private readonly List<KmaFragment> _fragments = [];
        private readonly List<KmaSeed> _seeds = [];

        // Element 0 of KMA's "bestTemplates" buffer, which the alignment stage and ConClave share. A proper pair whose
        // templates each took one mate only is stored without templates, and ConClave then reads this stale value.
        private int _buffer;

        private KmaTemplateIndex Template(int number)
        {
            int t = Math.Abs(number);
            return _templates[t] ??= new KmaTemplateIndex(index.Templates[t].Sequence);
        }

        public IReadOnlyList<KmaHit> Run(List<KmaInput> input)
        {
            var mapper = new KmaMapper(index, settings);
            foreach (var (read, mate, _, _) in input)
            {
                if (mate is null)
                {
                    if (mapper.MapSingle(read) is { Templates.Length: > 0 } record)
                        AlignSingle(record);
                    continue;
                }

                foreach (var record in mapper.MapPair(read, mate))
                {
                    if (record.Mate is null)
                        AlignSingle(record);
                    else if (record.Sequence.Length >= KmaK && record.Mate.Length >= KmaK)
                        AlignPair(record);
                }
            }

            var (weights, assigned) = ConClave();
            return Report(weights, assigned);
        }

        private bool OwnScores => settings.MinFraction == 1.0 || settings.SoftProximity;

        // mrcheck: the alignment covers enough of the read or of the template (-mrc).
        private bool Covers(KmaStat stat, int readLength, int templateLength)
            => settings.ReadCover * readLength <= stat.Length - stat.QueryGaps
               || settings.ReadCover * templateLength <= stat.Length - stat.TemplateGaps;

        // Aligns a sequence to a template, choosing the strand by the anchors when both strands are candidates.
        private KmaStat Score(int template, byte[] sequence)
            => KmaAlign(Template(template), sequence, _seeds, null, gapOpen: settings.GapOpen);

        // alnFragsSE.
        private void AlignSingle(KmaMapped record)
        {
            byte[] sequence = record.Sequence;
            int length = sequence.Length;
            if (length < KmaK)
                return;

            bool bothStrands = record.Score < 0;
            byte[] reverse = record.Templates.Any(t => t < 0) || bothStrands ? KmaReverseComplement(sequence) : [];
            var kept = new List<(int Template, int Score, int Length)>();
            double bestRatio = 0;
            int bestScore = 0;
            foreach (int candidate in record.Templates)
            {
                int template = candidate;
                var target = Template(template);
                KmaStat stat;
                if (bothStrands)
                {
                    int strand = KmaAnchor(target, sequence, reverse, _seeds);
                    if (strand == 0)
                    {
                        _seeds.Clear();
                        stat = default;
                    }
                    else
                    {
                        template = strand * Math.Abs(template);
                        stat = Score(template, strand < 0 ? reverse : sequence);
                    }
                }
                else
                {
                    stat = Score(template, template < 0 ? reverse : sequence);
                }

                int templateLength = target.Length;
                double denominator = length <= stat.Length || templateLength <= stat.Length
                    ? stat.Length
                    : Math.Min(length, templateLength);
                int score = stat.Score;
                if (KmaMinLength > stat.Length || !Covers(stat, length, templateLength) || score <= KmaK)
                    continue;
                double ratio = score / denominator;
                if (settings.MinScore <= ratio)
                {
                    kept.Add((template, score, stat.Length));
                    bestRatio = Math.Max(bestRatio, ratio);
                    bestScore = Math.Max(bestScore, score);
                }
            }

            if (bestScore <= KmaK)
                return;

            // update_Scores (the per-base score is divided as integers, as in the C code).
            var best = settings.MinFraction == 1.0
                ? kept.Where(h => h.Score / h.Length == bestRatio || h.Score == bestScore).ToList()
                : kept.Where(h => h.Length * (settings.MinFraction * bestRatio) <= h.Score
                                  || settings.MinFraction * bestScore <= h.Score).ToList();
            foreach (var hit in best)
                _alignmentScores[Math.Abs(hit.Template)] += OwnScores ? hit.Score : bestScore;
            if (best.Count > 0)
                _buffer = best[0].Template;
            Keep(sequence, bestScore, best.Select(h => h.Template).ToArray(), null);
        }

        private void Keep(byte[] sequence, int score, int[] templates, byte[]? mate)
        {
            if (templates.Length == 1)
                _uniqueScores[Math.Abs(templates[0])] += score;
            _fragments.Add(new KmaFragment(sequence, score, templates, mate));
        }

        // update_Scores_se.
        private void KeepSingle(byte[] sequence, int best, IEnumerable<(int Template, int Score)> candidates)
        {
            double floor = settings.MinFraction == 1.0 ? best : settings.MinFraction * best;
            var kept = candidates.Where(c => settings.MinFraction == 1.0 ? c.Score == best : floor <= c.Score).ToList();
            foreach (var (template, score) in kept)
                _alignmentScores[Math.Abs(template)] += settings.SoftProximity ? score : best;
            Keep(sequence, best, kept.Select(c => c.Template).ToArray(), null);
        }

        // alnFragsPenaltyPE: the two mates of a record are aligned to the same templates.
        private void AlignPair(KmaMapped record)
        {
            byte[] first = record.Sequence, second = record.Mate!;
            bool bothStrands = record.Score < 0;
            byte[] firstOther = bothStrands ? KmaReverseComplement(first) : [];
            byte[] secondOther = bothStrands ? KmaReverseComplement(second) : [];
            int count = record.Templates.Length;
            var templates = (int[])record.Templates.Clone();
            var scores = new int[count];
            var mateScores = new int[count];
            var starts = new int[count];
            var ends = new int[count];
            int best = 0, mateBest = 0, combined = 0;
            bool unflipped = true;
            int start = 0, end = 0;

            for (int i = 0; i < count; i++)
            {
                int template = templates[i];
                if (template < 0 && unflipped)
                {
                    first = KmaReverseComplement(first);
                    second = KmaReverseComplement(second);
                    unflipped = false;
                }

                var target = Template(template);
                int templateLength = target.Length;
                int strand = 0;
                KmaStat Align(byte[] forward, byte[] other)
                {
                    if (!bothStrands)
                        return Score(template, forward);
                    if (strand != 0)
                        return Score(template, strand < 0 ? other : forward);
                    _seeds.Clear();
                    return default;
                }

                // Returns the accepted score (0 when below the thresholds) and, in raw, the score before them.
                int Read(KmaStat stat, int readLength, ref int from, ref int to, out int raw)
                {
                    int score = stat.Score;
                    raw = 0;
                    if (KmaMinLength > stat.Length || score <= 0 || !Covers(stat, readLength, templateLength))
                        return 0;

                    from = stat.Position;
                    to = stat.Position + stat.Length - stat.TemplateGaps;
                    // Reward for reaching an end of the template.
                    if (from == 0)
                        score -= KmaLocalOpen;
                    if (to == templateLength)
                        score -= KmaLocalOpen;
                    raw = score;
                    return score > KmaK && (double)score / stat.Length >= settings.MinScore ? score : 0;
                }

                if (bothStrands)
                {
                    strand = KmaAnchor(target, first, firstOther, _seeds);
                    if (strand > 0)
                        templates[i] = -templates[i];
                }

                int score = Read(Align(first, firstOther), first.Length, ref start, ref end, out _);
                if (score > 0)
                {
                    scores[i] = score;
                    starts[i] = start;
                    ends[i] = end;
                    best = Math.Max(best, score);
                }
                else
                {
                    starts[i] = -1;
                    ends[i] = -1;
                }

                var stat2 = Align(second, secondOther);
                if (bothStrands)
                    unflipped = true;
                int mateScore = Read(stat2, second.Length, ref start, ref end, out int mateRaw);
                if (mateScore > 0)
                {
                    mateScores[i] = mateScore;
                    if (scores[i] != 0)
                    {
                        if (start < starts[i])
                            starts[i] = start;
                        else
                            ends[i] = end;
                    }
                    else
                    {
                        starts[i] = start;
                        ends[i] = end;
                    }

                    mateBest = Math.Max(mateBest, mateScore);
                }

                // The pair's score adds the second mate's score even when that mate failed the thresholds.
                combined = Math.Max(combined, mateRaw + scores[i]);
            }

            if (best == 0 && mateBest == 0)
                return;

            if (bothStrands)
                unflipped = templates.Any(t => t < 0);

            double fraction = settings.MinFraction;
            bool proper = combined != 0 && fraction * (best + mateBest) <= combined + KmaPairing
                          && (!settings.CorrectReferenceDefects || Enumerable.Range(0, count).Any(i => scores[i] != 0 && mateScores[i] != 0));
            if (proper)
            {
                ProperPair(first, second, templates, scores, mateScores, combined + KmaPairing, unflipped);
            }
            else if (best != 0 && mateBest != 0)
            {
                UnmatedPair(first, second, templates, scores, mateScores, best, mateBest, unflipped);
            }
            else
            {
                var (sequence, own, top) = best != 0 ? (first, scores, best) : (second, mateScores, mateBest);
                var kept = Enumerable.Range(0, count).Where(i => own[i] != 0).Select(i => (Template: templates[i], Score: own[i])).ToList();
                // A negative first template flips the signs, otherwise the read goes back to its own strand.
                if (best != 0 && kept[0].Template < 0)
                    kept = kept.Select(c => (-c.Template, c.Score)).ToList();
                else if (!unflipped)
                    sequence = KmaReverseComplement(sequence);
                KeepSingle(sequence, top, kept);
                _buffer = kept[0].Template;
            }
        }

        private void ProperPair(byte[] first, byte[] second, int[] templates, int[] scores, int[] mateScores, int best, bool unflipped)
        {
            var kept = new List<(int Template, int Score)>();
            for (int i = 0; i < templates.Length; i++)
            {
                if (scores[i] != 0 && mateScores[i] != 0)
                    kept.Add((templates[i], scores[i] + mateScores[i] + KmaPairing));
            }

            if ((kept.Count > 0 ? kept[0].Template : _buffer) < 0)
            {
                kept = kept.Select(c => (-c.Template, c.Score)).ToList();
                (first, second) = (second, first);
            }
            else if (!unflipped)
            {
                first = KmaReverseComplement(first);
                second = KmaReverseComplement(second);
            }

            double floor = settings.MinFraction * best;
            var chosen = kept.Where(c => settings.MinFraction == 1.0 ? c.Score == best : floor <= c.Score).ToList();
            foreach (var (template, score) in chosen)
                _alignmentScores[Math.Abs(template)] += OwnScores ? score : best;
            if (chosen.Count > 0)
                _buffer = chosen[0].Template;
            Keep(first, best, chosen.Select(c => c.Template).ToArray(), second);
        }

        private void UnmatedPair(byte[] first, byte[] second, int[] templates, int[] scores, int[] mateScores, int best,
            int mateBest, bool unflipped)
        {
            double floor = settings.MinFraction * best, mateFloor = settings.MinFraction * mateBest;
            var t = (int[])templates.Clone();
            var r = (int[])mateScores.Clone();
            var s = (int[])scores.Clone();
            var own = new List<(int Template, int Score)>();
            int mates = 0;
            int i = 0, last = t.Length - 1;
            while (i <= last)
            {
                if (floor <= s[i])
                {
                    own.Add((t[i], s[i]));
                    // The C code compacts the score list in place (one slot ahead of its own position).
                    if (own.Count - 1 > 0)
                        s[own.Count - 2] = s[i];
                    i++;
                }
                else if (mateFloor <= r[i])
                {
                    (t[i], t[last]) = (t[last], t[i]);
                    (r[i], r[last]) = (r[last], r[i]);
                    mates++;
                    last--;
                }
                else
                {
                    i++;
                }
            }

            if (!unflipped)
            {
                first = KmaReverseComplement(first);
                second = KmaReverseComplement(second);
            }

            if (own.Count > 0)
                _buffer = own[0].Score;
            KeepSingle(first, best, own);
            // KMA hands the second mate the list from one entry before the swapped ones (matched_templates is 1-based, the
            // callee reads from element 0), so it sees the preceding candidate and misses the last one.
            int from = settings.CorrectReferenceDefects ? last + 1 : last;
            KeepSingle(second, mateBest, Enumerable.Range(from, mates).Select(j => (t[j], r[j])));
        }

        // runConClave: every fragment goes to one of its templates; returns the templates' scores and reads.
        private (long[] Weights, List<KmaAssembled>[] Assigned) ConClave()
        {
            var weights = new long[index.Count];
            var assigned = new List<KmaAssembled>[index.Count];
            for (int t = 0; t < index.Count; t++)
                assigned[t] = [];

            foreach (var fragment in _fragments)
            {
                int chosen;
                if (fragment.Templates.Length > 1)
                {
                    chosen = -1;
                    double bestRatio = 0;
                    long bestScore = 0, bestUnique = 0;
                    foreach (int candidate in fragment.Templates)
                    {
                        int t = Math.Abs(candidate);
                        long total = _alignmentScores[t], unique = _uniqueScores[t];
                        double ratio = 1.0 * total / index.Templates[t].Sequence.Length;
                        // Scheme 1 ranks by score then score per length; the nanopore preset (-lc) the reverse.
                        int order = settings.Nanopore
                            ? (ratio, total).CompareTo((bestRatio, bestScore))
                            : (total, ratio).CompareTo((bestScore, bestRatio));
                        if (order > 0 || (order == 0 && (unique > bestUnique || (unique == bestUnique && t < Math.Abs(chosen)))))
                        {
                            chosen = candidate;
                            bestScore = total;
                            bestRatio = ratio;
                            bestUnique = unique;
                        }
                    }
                }
                else
                {
                    // A proper pair whose templates each took one mate only: ConClave reads the previous record's template.
                    chosen = fragment.Templates.Length == 1 ? fragment.Templates[0] : _buffer;
                }

                if (fragment.Templates.Length > 0)
                    _buffer = fragment.Templates[0];
                else if (Math.Abs(chosen) == 0 || Math.Abs(chosen) >= index.Count)
                    continue; // the stale value is no template: KMA writes outside its arrays or counts template 0

                byte[] sequence = fragment.Sequence;
                var sam = fragment.Sam;
                if (chosen < 0)
                {
                    chosen = -chosen;
                    sequence = KmaReverseComplement(sequence);
                    if (sam is not null)
                        sam = sam with { Flag = sam.Flag | 16 };
                }

                weights[chosen] += fragment.Score;
                assigned[chosen].Add(new KmaAssembled(sequence, fragment.Score, sam));
                if (fragment.Mate is not null)
                    assigned[chosen].Add(new KmaAssembled(fragment.Mate, fragment.Score, fragment.MateSam));
            }

            // The per-template lists are prepended to: the reads are assembled in reverse order.
            foreach (var list in assigned)
                list.Reverse();
            return (weights, assigned);
        }

        private IReadOnlyList<KmaHit> Report(long[] weights, List<KmaAssembled>[] assigned)
        {
            long totalLength = 0, totalScore = 0;
            for (int t = 1; t < index.Count; t++)
            {
                totalLength += index.Templates[t].Sequence.Length;
                totalScore += weights[t];
            }

            var hits = new List<KmaHit>();
            for (int t = 1; t < index.Count; t++)
            {
                long score = weights[t];
                if (score <= 0)
                    continue;
                int length = index.Templates[t].Sequence.Length;
                // The C code computes the expected score and q in x87 extended precision ("long double").
                var expected = Extended.Of(length) / Extended.Of(Math.Max(1, totalLength - length)) * Extended.Of(totalScore - score);
                double q = score;
                bool above = expected.Sign <= 0;
                if (0 < expected.Sign)
                {
                    var difference = Extended.Of(score) - expected;
                    q = (difference / (expected + Extended.Of(score)) * difference).ToDouble();
                    above = difference.Sign > 0;
                }

                double p = KmaChiSquareP(q);
                // -cmp or
                if (!((p <= settings.EValue && above) || score >= settings.MinScore * length))
                {
                    // skip_assemble_KMA: the reads of a rejected template are written as unmapped.
                    foreach (var read in assigned[t])
                    {
                        if (read.Sam is { } skipped)
                            WriteSam(skipped.Name, skipped.Flag | 4, index.Templates[t].Name, 0, 0, "*", read.Sequence, 0, skipped.Templates, 0);
                    }

                    continue;
                }

                var nodes = _vcf is null ? null : new List<KmaVcfNode>();
                if (Assemble(t, assigned[t], nodes) is not { } assembly)
                    continue;
                var (alignedTemplate, markers, alignedQuery, cover, depth, alignedLength) = assembly;
                if (cover == 0 || (double)depth / length < settings.MinDepth)
                    continue;
                double identity = 100.0 * cover / length;
                if (identity < 1.0)
                    continue;
                if (nodes is not null)
                    WriteVcf(index.Templates[t].Name, alignedTemplate, nodes, length);
                hits.Add(new KmaHit(index.Templates[t].Name, score, expected.Truncate(), length, identity,
                    100.0 * alignedLength / length, 100.0 * cover / alignedLength, 100.0 * length / alignedLength,
                    (double)depth / length, q, p, alignedTemplate, markers, alignedQuery));
            }

            return hits;
        }

        // assemble_KMA with alnToMat and callConsensus (bcd 1 and significantNuc; nanopore: bcd 10, nanoCaller and
        // significantAndSupport).
        private (string Template, string Markers, string Query, int Cover, long Depth, int AlignedLength)? Assemble(
            int number, List<KmaAssembled> reads, List<KmaVcfNode>? nodes = null)
        {
            var template = Template(number);
            int length = template.Length;
            var counts = new List<ushort[]>(length);
            var next = new List<int>(length);
            for (int i = 0; i < length; i++)
            {
                counts.Add(new ushort[6]);
                next.Add(i + 1);
            }

            next[length - 1] = 0;
            long total = 0;
            var columns = new List<KmaColumn>();

            static void Count(ushort[] cell, int symbol)
            {
                if (cell[symbol] < ushort.MaxValue)
                    cell[symbol]++;
            }

            foreach (var read in reads)
            {
                columns.Clear();
                _seeds.Clear();
                byte[] sequence = read.Sequence;
                var sam = read.Sam;
                if (sam is { Anchor: true })
                {
                    byte[] reverse = KmaReverseComplement(sequence);
                    int strand = KmaAnchor(template, sequence, reverse, _seeds, settings.Exhaustive, KmaSeeding.Align);
                    if (strand == 0)
                    {
                        // anker_rc leaves a rejected read reverse complemented.
                        WriteSam(sam.Name, sam.Flag | 4, index.Templates[number].Name, 0, 0, "*", reverse, 0, sam.Templates, 0);
                        continue;
                    }

                    if (strand < 0)
                        sequence = reverse;
                }

                var stat = KmaAlign(template, sequence, _seeds, columns, settings.SeedTrim, settings.GapOpen);
                int start = stat.Position;
                int end = start + stat.Length - stat.TemplateGaps;
                if (length < end)
                    end -= length;
                int score = stat.Score;
                if (start == 0)
                    score += KmaLocalOpen;
                if (end == length)
                    score += KmaLocalOpen;
                if (KmaMinLength > stat.Length || !Covers(stat, sequence.Length, length))
                    score = 0;
                bool accepted = score > 0 && (double)score / stat.Length >= settings.MinScore;
                if (sam is not null)
                {
                    if (score == 0)
                    {
                        WriteSam(sam.Name, sam.Flag | 4, index.Templates[number].Name, 0, 0, "*", sequence, 0, sam.Templates, 0);
                    }
                    else
                    {
                        int queryBases = columns.Count(c => c.Query != KmaGap);
                        WriteSam(sam.Name, sam.Flag, index.Templates[number].Name, start + 1, Math.Min(254, stat.MapQ),
                            KmaCigar(columns, stat.QueryStart, sequence.Length - stat.QueryStart - queryBases), sequence,
                            end - (start + 1), sam.Templates, score);
                    }
                }

                if (!accepted)
                    continue;

                total += score;
                int column = 0;
                int position = start;
                int alignmentLength = columns.Count;
                while (column < alignmentLength)
                {
                    if (columns[column].Template == KmaGap)
                    {
                        if (length <= position)
                        {
                            Count(counts[position], columns[column].Query);
                            column++;
                            position = next[position];
                            continue;
                        }

                        int depthHere = 0;
                        foreach (ushort c in counts[position])
                            depthHere += c;
                        if (depthHere > 0)
                            depthHere--;
                        int following = position;
                        position = position != 0 ? position - 1 : length - 1;
                        while (next[position] != following)
                            position = next[position];
                        while (column < alignmentLength && columns[column].Template == KmaGap)
                        {
                            var cell = new ushort[6];
                            cell[5] = (ushort)Math.Min(depthHere, ushort.MaxValue);
                            cell[columns[column].Query] = 1;
                            next[position] = counts.Count;
                            position = counts.Count;
                            counts.Add(cell);
                            next.Add(following);
                            column++;
                        }

                        position = next[position];
                    }
                    else if (length <= position)
                    {
                        // An insertion of another read that this one does not have.
                        Count(counts[position], 5);
                        position = next[position];
                    }
                    else
                    {
                        Count(counts[position], columns[column].Query);
                        column++;
                        position = next[position];
                    }
                }
            }

            if (total == 0)
                return null;

            const string bases = "ACGTN-";
            var t = new System.Text.StringBuilder();
            var s = new System.Text.StringBuilder();
            var q = new System.Text.StringBuilder();
            int cover = 0, alignedLength = 0;
            long depth = 0;
            for (int i = 0, position = 0; i < counts.Count; i++, position = next[position])
            {
                var cell = counts[position];
                int nucleotide = position < length ? template.Sequence[position] : 5;
                char templateBase = bases[nucleotide];
                int bestCount = cell[nucleotide];
                int depthHere = 0;
                for (int j = 0; j < 6; j++)
                {
                    if (bestCount < cell[j])
                    {
                        bestCount = cell[j];
                        nucleotide = j;
                    }

                    depthHere += cell[j];
                }

                char call = bases[nucleotide];
                if (depthHere == 0)
                {
                    call = '-';
                }
                else
                {
                    if (bestCount << 1 < depthHere)
                    {
                        if (call == '-')
                        {
                            int top = cell[4], symbol = 4;
                            for (int j = 0; j < 4; j++)
                            {
                                if (top < cell[j])
                                {
                                    top = cell[j];
                                    symbol = j;
                                }
                            }

                            call = char.ToLowerInvariant(bases[symbol]);
                        }
                        else
                        {
                            call = char.ToLowerInvariant(call);
                        }

                        bestCount = depthHere - cell[5];
                    }
                    else if (settings.Nanopore && depthHere < 10)
                    {
                        call = char.ToLowerInvariant(call); // too low depth (-bcd 10)
                    }

                    // McNemar test of the called base against the rest (-e also bounds this p-value).
                    int other = depthHere - bestCount;
                    bool significant = other < bestCount
                        && (!settings.Nanopore || 0.7 * (bestCount + other) <= bestCount)
                        && KmaChiSquareP(Math.Pow(bestCount - other, 2) / (bestCount + other)) <= settings.EValue;
                    if (!significant)
                    {
                        if (call != '-' || templateBase == '-' || bestCount == depthHere)
                            call = char.ToLowerInvariant(call);
                        else
                            call = settings.Nanopore ? KmaMostFrequentBase(cell) : 'n';
                    }
                }

                nodes?.Add(new KmaVcfNode(position, call, bestCount, depthHere, cell));
                if (templateBase == '-' && call == '-')
                    continue;

                t.Append(templateBase);
                q.Append(call);
                if (call != '-')
                {
                    depth += depthHere;
                    alignedLength++;
                    if (position < length && templateBase == char.ToUpperInvariant(call))
                    {
                        cover++;
                        s.Append('|');
                    }
                    else
                    {
                        s.Append('_');
                    }
                }
                else
                {
                    s.Append('_');
                }
            }

            return (t.ToString(), s.ToString(), q.ToString(), cover, depth, alignedLength);
        }
    }
}
