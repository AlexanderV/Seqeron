using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4): ABySS 2.3.7 DistanceEst (DistanceEst/DistanceEst.cpp, DistanceEst/MLE.cpp,
// Common/PMF.h, Common/Histogram.h, Common/SAM.h `targetAtQueryStart`), verified byte-for-byte against the real
// binary (apt abyss 2.3.7) on bwa-mapped / abyss-fixmate'd paired reads. Read from the public source, not executed here.

/// <summary>Distance estimator of ABySS <c>DistanceEst</c> (<c>--mle</c>, <c>--median</c>, <c>--mean</c>).</summary>
public enum AbyssDistanceMethod
{
    /// <summary><c>--mle</c> (default): empirical-PMF maximum likelihood with the window function and a Hann-smoothed log-likelihood.</summary>
    MaximumLikelihood,
    /// <summary><c>--median</c>: difference of the population median and the sample median.</summary>
    Median,
    /// <summary><c>--mean</c>: difference of the population mean and the sample mean.</summary>
    Mean,
}

/// <summary>Parameters of <see cref="SequenceAssembler.EstimateAbyssDistances"/> (the <c>DistanceEst</c> command line).</summary>
public sealed record AbyssDistanceOptions
{
    /// <summary><c>-k</c>: k-mer size (sets the default minimum distance to −(k−1)); ≥ 1.</summary>
    public int Kmer { get; init; } = 1;
    /// <summary><c>-s</c>: minimum length of the seed (first) contig; ≥ 1.</summary>
    public int SeedLength { get; init; } = 1;
    /// <summary><c>-n</c>: minimum number of pairs; ≥ 1.</summary>
    public int MinPairs { get; init; } = 1;
    /// <summary><c>-q</c>: alignments with a lower mapping quality are ignored (default 10).</summary>
    public int MinMapQuality { get; init; } = 10;
    /// <summary><c>-l</c>: minimal alignment size (default 1).</summary>
    public int MinAlign { get; init; } = 1;
    /// <summary><c>--mind</c>: minimum distance between contigs (default −(k−1)).</summary>
    public int? MinDistance { get; init; }
    /// <summary><c>--maxd</c>: maximum distance between contigs (default: the largest fragment size of the cleaned histogram).</summary>
    public int? MaxDistance { get; init; }
    /// <summary><c>--rf</c> (true) / <c>--fr</c> (false); null detects the orientation from the histogram sign.</summary>
    public bool? ReverseForward { get; init; }
    /// <summary>Estimator (default maximum likelihood).</summary>
    public AbyssDistanceMethod Method { get; init; } = AbyssDistanceMethod.MaximumLikelihood;

    /// <summary>Receives the <c>--db</c> counters.</summary>
    internal SequenceAssembler.AbyssDbCounters? Db { get; init; }
}

/// <summary>One SAM alignment as read by <c>DistanceEst</c> (the output of <c>abyss-fixmate</c>, sorted by target).</summary>
/// <param name="Contig">Index of the target contig (the order of the <c>@SQ</c> header lines).</param>
/// <param name="Position">0-based leftmost target position (SAM POS − 1).</param>
/// <param name="Flag">SAM FLAG (1 paired, 4 unmapped, 8 mate unmapped, 16 reverse, 32 mate reverse).</param>
/// <param name="MapQ">Mapping quality.</param>
/// <param name="Cigar">CIGAR string (<c>*</c> allowed).</param>
/// <param name="MateContig">Index of the mate's contig.</param>
/// <param name="InsertSize">SAM TLEN as written by <c>abyss-fixmate</c>: the extrapolated mate query start minus this query start.</param>
public sealed record AbyssAlignedRead(int Contig, int Position, int Flag, int MapQ, string Cigar, int MateContig, int InsertSize);

/// <summary>A distance estimate from a contig to a neighbour (<c>neighbour,d,n,sd</c> of a <c>.dist</c> line).</summary>
/// <param name="Contig">The neighbour contig.</param>
/// <param name="Reverse">The neighbour's orientation (the sign printed after its id).</param>
/// <param name="Distance">Estimated distance (gap) between the two contigs.</param>
/// <param name="Pairs">Number of pairs that fit the expected distribution.</param>
/// <param name="StdDev">Standard deviation of the sample mean, σ/√n.</param>
public sealed record AbyssDistanceEdge(int Contig, bool Reverse, int Distance, int Pairs, double StdDev);

/// <summary>The <c>.dist</c> line of one seed contig: its estimates for the forward strand, then (after <c>;</c>) the reverse strand.</summary>
public sealed record AbyssDistanceRecord(int Contig, IReadOnlyList<AbyssDistanceEdge> ForwardStrand, IReadOnlyList<AbyssDistanceEdge> ReverseStrand);

public static partial class SequenceAssembler
{
    private const int SamPaired = 1, SamUnmapped = 4, SamMateUnmapped = 8, SamReverse = 16, SamMateReverse = 32;

    /// <summary>
    /// ABySS 2.3.7 <c>DistanceEst</c>: estimates the distance between contigs from paired-end alignments and the fragment-size
    /// histogram (<c>DistanceEst -k -s -n [--mle|--median|--mean] [-l] [-q] [--mind] [--maxd] [--fr|--rf] HIST PAIR</c>).
    /// </summary>
    /// <remarks>
    /// <para><b>Library.</b> The histogram (fragment size → count, as written by <c>abyss-fixmate -h</c>) is negated for a
    /// reverse-forward library (orientation detected from the sign: more sizes ≤ 0 than ≥ 1 ⇒ RF), then negative sizes, noise
    /// (<c>h[x−1] = h[x+1] = 0</c>), outliers (outside Q1 − 20·IQR … Q3 + 20·IQR) and the outer 0.01% are removed; the probability
    /// mass function is count/n with the floor 1/n for absent sizes (<c>PMF</c>).</para>
    /// <para><b>Pairs.</b> Alignments are kept when paired, both ends mapped (an alignment spanning fewer than <c>-l</c> bases of the query or the target counts as unmapped), on different contigs, with MAPQ ≥ <c>-q</c>. For
    /// every seed contig (length ≥ <c>-s</c>) and orientation the pairs to one neighbour give provisional fragments
    /// (positions of the query starts with the contigs taken as adjacent; duplicates removed). Fewer than <c>-n</c> distinct
    /// fragments gives no estimate.</para>
    /// <para><b>MLE.</b> With the contig lengths reduced by l−1 and, for forward-reverse libraries, every fragment by 2(l−1), the
    /// log-likelihood Σ n·log f(x+θ) − N·log c(θ) (c = Σ f(i)·w(i−θ), w the triangle-with-flat-top window of the contig lengths) is
    /// evaluated for every integer θ in the range and smoothed by a Hann window of 2·⌊5% mean⌋+3 taps; the θ of the largest
    /// smoothed value with at least one fitting sample is the distance.</para>
    /// </remarks>
    /// <param name="contigLengths">Contig lengths in the order of the contig indices used by <paramref name="alignments"/>.</param>
    /// <param name="fragmentHistogram">The library fragment-size histogram (size, count).</param>
    /// <param name="alignments">Fixmate'd alignments; need not be sorted.</param>
    /// <param name="options">The command-line options.</param>
    /// <returns>One record per seed contig with at least one qualifying alignment, in contig order (the <c>.dist</c> lines).</returns>
    public static IReadOnlyList<AbyssDistanceRecord> EstimateAbyssDistances(
        IReadOnlyList<int> contigLengths, IEnumerable<KeyValuePair<int, int>> fragmentHistogram,
        IEnumerable<AbyssAlignedRead> alignments, AbyssDistanceOptions options)
    {
        ArgumentNullException.ThrowIfNull(contigLengths);
        ArgumentNullException.ThrowIfNull(fragmentHistogram);
        ArgumentNullException.ThrowIfNull(alignments);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.Kmer, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.SeedLength, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MinPairs, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MinAlign, 1);

        var raw = new SortedDictionary<int, long>();
        foreach (var (size, count) in fragmentHistogram)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(count);
            if (count > 0) raw[size] = raw.GetValueOrDefault(size) + count;
        }
        if (raw.Count == 0) throw new ArgumentException("The fragment-size histogram is empty.", nameof(fragmentHistogram));

        long numRf = 0, numFr = 0;
        foreach (var (size, count) in raw)
        {
            if (size <= 0) numRf += count; else numFr += count;
        }
        bool libRf = numFr < numRf;
        bool rf = options.ReverseForward ?? libRf;
        var hist = new AbyssHistogram(raw);
        if (rf) hist = hist.Negate();
        hist = hist.EraseNegative();
        hist = hist.RemoveNoise();
        hist = hist.RemoveOutliers();
        hist = hist.TrimFraction(0.0001);
        // A forced orientation opposite to the library empties the histogram; the original goes on with a NaN/infinite PMF in which no sample
        // fits (n = 0 for every pair of contigs), so no estimate is written but the seed contigs still print their (empty) lines.
        bool degenerate = hist.IsEmpty;
        var pmf = degenerate ? null : new AbyssPmf(hist);

        int minDist = options.MinDistance ?? -options.Kmer + 1;
        int maxDist = options.MaxDistance ?? (degenerate ? 0 : pmf!.MaxValue);
        if (minDist >= maxDist) throw new ArgumentException("The minimum distance must be below the maximum distance.", nameof(options));
        if (contigLengths.Count == 1) return Array.Empty<AbyssDistanceRecord>();
        var db = options.Db;
        if (db != null)
        {
            db.Add("K", options.Kmer);
            db.Add("SeedLen", options.SeedLength);
            db.Add("NumPairs", options.MinPairs);
            db.Add("FR_orientation", numFr);
            db.Add("RF_orientation", numRf);
            db.Add("minDist", minDist);
            db.Add("maxDist", maxDist);
            db.Add("mean", AbyssRoundToInt(hist.Mean));
            db.Add("median", hist.Median);
            db.Add("sd", AbyssRoundToInt(Math.Sqrt(hist.Variance)));
            db.Add("n", hist.Size);
            db.Add("min", hist.Minimum);
            db.Add("max", hist.Maximum);
            db.Add("CntgCounted", contigLengths.Count);
        }

        long totalFragments = 0, duplicateFragments = 0;

        var result = new List<AbyssDistanceRecord>();
        var byContig = new SortedDictionary<int, List<AbyssAlignedRead>>();
        foreach (var a in alignments)
        {
            ArgumentNullException.ThrowIfNull(a);
            // SAMRecord::operator>> flags an alignment shorter than -l (on the query or the target) as unmapped; the mate keeps its own flags.
            var (_, _, qspan, tspan) = AbyssCigarCoord(a.Cigar);
            bool unmapped = (a.Flag & SamUnmapped) != 0 || qspan < options.MinAlign || tspan < options.MinAlign;
            if (unmapped || (a.Flag & SamMateUnmapped) != 0 || (a.Flag & SamPaired) == 0
                || a.Contig == a.MateContig || a.MapQ < options.MinMapQuality) continue;
            if ((uint)a.Contig >= (uint)contigLengths.Count || (uint)a.MateContig >= (uint)contigLengths.Count)
                throw new ArgumentOutOfRangeException(nameof(alignments), "An alignment references a contig outside the length list.");
            if (!byContig.TryGetValue(a.Contig, out var list)) byContig[a.Contig] = list = new List<AbyssAlignedRead>();
            list.Add(a);
        }

        foreach (var (id0, pairs) in byContig)
        {
            int len0 = contigLengths[id0];
            if (len0 < options.SeedLength) continue;
            var strands = new List<AbyssDistanceEdge>[2] { new(), new() };
            // dataMap[isReverse][neighbour node (id, sense = reverse == mateReverse)] (std::map ordered by node index id*2+sense).
            var dataMap = new[]
            {
                new SortedDictionary<int, List<AbyssAlignedRead>>(),
                new SortedDictionary<int, List<AbyssAlignedRead>>(),
            };
            foreach (var p in pairs)
            {
                bool rev = (p.Flag & SamReverse) != 0, mrev = (p.Flag & SamMateReverse) != 0;
                int node = p.MateContig * 2 + (rev == mrev ? 1 : 0);
                var map = dataMap[rev ? 1 : 0];
                if (!map.TryGetValue(node, out var l)) map[node] = l = new List<AbyssAlignedRead>();
                l.Add(p);
            }

            for (int sense0 = 0; sense0 <= 1; sense0++)
            {
                foreach (var (node1, list) in dataMap[sense0 ^ (rf ? 1 : 0)])
                {
                    if (list.Count < options.MinPairs || degenerate) continue;
                    int id1 = node1 / 2;
                    var est = EstimateAbyssDistance(len0, contigLengths[id1], list, pmf!, options, rf, minDist, maxDist, out int numPairs, out int distinct);
                    totalFragments += list.Count;
                    duplicateFragments += list.Count - distinct;
                    if (numPairs >= options.MinPairs)
                        strands[sense0].Add(new AbyssDistanceEdge(id1, (node1 & 1) != 0, est, numPairs, pmf!.SampleStdDev(numPairs)));
                }
            }
            result.Add(new AbyssDistanceRecord(id0, strands[0], strands[1]));
        }

        db?.Add("total_frags", totalFragments);
        db?.Add("dupl_frags", duplicateFragments);
        return result;
    }

    /// <summary>Formats <see cref="EstimateAbyssDistances"/> records exactly as <c>DistanceEst --dist</c> writes them (<c>id n,d,pairs,sd ... ; ...</c>).</summary>
    public static string FormatAbyssDistances(IEnumerable<AbyssDistanceRecord> records, IReadOnlyList<string> contigNames)
    {
        ArgumentNullException.ThrowIfNull(records);
        ArgumentNullException.ThrowIfNull(contigNames);
        var sb = new StringBuilder();
        foreach (var r in records)
        {
            sb.Append(contigNames[r.Contig]);
            for (int s = 0; s < 2; s++)
            {
                if (s == 1) sb.Append(" ;");
                foreach (var e in s == 0 ? r.ForwardStrand : r.ReverseStrand)
                    sb.Append(' ').Append(contigNames[e.Contig]).Append(e.Reverse ? '-' : '+').Append(',')
                      .Append(e.Distance.ToString(CultureInfo.InvariantCulture)).Append(',')
                      .Append(e.Pairs.ToString(CultureInfo.InvariantCulture)).Append(',')
                      .Append(e.StdDev.ToString("F1", CultureInfo.InvariantCulture));
            }
            sb.Append('\n');
        }
        return sb.ToString();
    }

    /// <summary>Parses the histogram file of <c>abyss-fixmate -h</c> (<c>size count</c> per line).</summary>
    public static IReadOnlyList<KeyValuePair<int, int>> ParseAbyssHistogram(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var list = new List<KeyValuePair<int, int>>();
        foreach (string line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length != 2) throw new FormatException($"Histogram line '{line}' is not 'size count'.");
            list.Add(new KeyValuePair<int, int>(int.Parse(f[0], CultureInfo.InvariantCulture), int.Parse(f[1], CultureInfo.InvariantCulture)));
        }
        return list;
    }

    /// <summary><c>CigarCoord</c> of <c>Common/SAM.h</c>: (query length, query start, query span, target span).</summary>
    private static (int QLen, int QStart, int QSpan, int TSpan) AbyssCigarCoord(string cigar)
    {
        int qlen = 0, qstart = 0, qspan = 0, tspan = 0;
        if (cigar == "*") return (0, 0, 0, 0);
        bool first = true;
        int i = 0;
        while (i < cigar.Length)
        {
            int start = i;
            while (i < cigar.Length && char.IsAsciiDigit(cigar[i])) i++;
            if (i == start || i >= cigar.Length) throw new FormatException($"Invalid CIGAR '{cigar}'.");
            int len = int.Parse(cigar.AsSpan(start, i - start), CultureInfo.InvariantCulture);
            char type = cigar[i++];
            switch (type)
            {
                case 'H' or 'S':
                    if (first) qstart = len;
                    qlen += len;
                    break;
                case 'M' or 'X' or '=':
                    qlen += len; qspan += len; tspan += len;
                    break;
                case 'I':
                    qlen += len; qspan += len;
                    break;
                case 'D' or 'N' or 'P':
                    tspan += len;
                    break;
                default:
                    throw new FormatException($"Invalid CIGAR '{cigar}'.");
            }
            first = false;
        }
        return (qlen, qstart, qspan, tspan);
    }

    private static int AbyssTargetAtQueryStart(AbyssAlignedRead r)
    {
        var (qlen, qstart, qspan, tspan) = AbyssCigarCoord(r.Cigar);
        return (r.Flag & SamReverse) != 0 ? r.Position + tspan + (qlen - qspan - qstart) : r.Position - qstart;
    }

    private static int EstimateAbyssDistance(int len0, int len1, List<AbyssAlignedRead> pairs, AbyssPmf pmf,
        AbyssDistanceOptions options, bool rf, int minDist, int maxDist, out int numPairs, out int distinct)
    {
        var fragments = new List<(int, int)>(pairs.Count);
        foreach (var p in pairs)
        {
            int a0 = AbyssTargetAtQueryStart(p);
            int a1 = a0 + p.InsertSize;
            if ((p.Flag & SamReverse) != 0) a0 = len0 - a0;
            if ((p.Flag & SamMateReverse) == 0) a1 = len1 - a1;
            fragments.Add(rf ? (a1, len1 + a0) : (a0, len0 + a1));
        }
        fragments.Sort();
        var unique = new List<(int, int)>(fragments.Count);
        foreach (var f in fragments)
            if (unique.Count == 0 || unique[^1] != f) unique.Add(f);
        numPairs = distinct = unique.Count;
        if (numPairs < options.MinPairs) return int.MinValue;

        var sizes = new List<int>(unique.Count);
        int ma = options.MinAlign;
        foreach (var (first, second) in unique)
        {
            int x = second - first;
            if (!rf && options.Method == AbyssDistanceMethod.MaximumLikelihood && x <= 2 * (ma - 1))
                ma = Math.Min(ma, x / 2);
            sizes.Add(x);
        }

        switch (options.Method)
        {
            case AbyssDistanceMethod.MaximumLikelihood:
                return AbyssMaximumLikelihood(ma, minDist, maxDist, sizes, pmf, len0, len1, rf, out numPairs);
            case AbyssDistanceMethod.Mean:
            {
                var h = new AbyssHistogram(Count(sizes));
                int d = (int)Math.Round(pmf.Mean - h.Mean, MidpointRounding.AwayFromZero);
                numPairs = FittingSamples(h, pmf, d);
                return d;
            }
            default:
            {
                var h = new AbyssHistogram(Count(sizes));
                int d = (int)Math.Round((double)(pmf.Median - h.Median), MidpointRounding.AwayFromZero);
                numPairs = FittingSamples(h, pmf, d);
                return d;
            }
        }
    }

    private static SortedDictionary<int, long> Count(IEnumerable<int> values)
    {
        var d = new SortedDictionary<int, long>();
        foreach (int v in values) d[v] = d.GetValueOrDefault(v) + 1;
        return d;
    }

    private static int FittingSamples(AbyssHistogram h, AbyssPmf pmf, int d)
    {
        long n = 0;
        foreach (var (size, count) in h.Items)
            if (pmf.At((long)size + d) > pmf.MinProbability) n += count;
        return (int)n;
    }

    /// <summary><c>maximumLikelihoodEstimate</c> of <c>DistanceEst/MLE.cpp</c> (unsigned <c>l</c> overload).</summary>
    private static int AbyssMaximumLikelihood(int l, int first, int last, List<int> samples, AbyssPmf pmf,
        int len0, int len1, bool rf, out int n)
    {
        if (l <= 0) throw new ArgumentException("The minimal alignment size must be positive.");
        if (len0 < l || len1 < l) throw new ArgumentException("A contig is shorter than the minimal alignment size.");
        len0 -= l - 1;
        len1 -= l - 1;
        if (len0 > len1) (len0, len1) = (len1, len0);

        if (rf)
        {
            var h = new AbyssHistogram(Count(samples));
            var (d, cnt) = AbyssMle(first, last, h, pmf, len0, len1);
            n = cnt;
            return d;
        }
        else
        {
            var shifted = new List<int>(samples.Count);
            foreach (int s in samples)
            {
                if (s <= 2 * (l - 1)) throw new ArgumentException("A fragment is not longer than 2(l-1).");
                shifted.Add(s - 2 * (l - 1));
            }
            var (d, cnt) = AbyssMle(first, last, new AbyssHistogram(Count(shifted)), pmf, len0, len1);
            n = cnt;
            return Math.Max(first, d - 2 * (l - 1));
        }
    }

    private static (int Theta, int N) AbyssMle(int first, int last, AbyssHistogram samples, AbyssPmf pmf, int len0, int len1)
    {
        int filterSize = 2 * (int)(0.05 * pmf.Mean) + 3;
        first = Math.Max(first, AbyssPmf.MinValue - samples.Maximum) - filterSize / 2;
        last = Math.Min(last, pmf.MaxValue - samples.Minimum) + filterSize / 2 + 1;

        int x1 = len0, x2 = len1, x3 = len0 + len1;
        double Window(int x)
        {
            int v;
            if (x <= 0) v = 1;
            else if (x < x1) v = x;
            else if (x < x2) v = x1;
            else if (x < x3) v = x3 - x;
            else v = 1;
            return v / (double)x1;
        }

        long nsamples = samples.Size;
        double bestLikelihood = -double.MaxValue;
        int bestTheta = first;
        int bestN = 0;
        var le = new List<double>();
        var leN = new List<int>();
        var leTheta = new List<int>();
        for (int theta = first; theta <= last; theta++)
        {
            double c = 0;
            for (int i = AbyssPmf.MinValue; i <= pmf.MaxValue; ++i)
                c += pmf.At(i) * Window(i - theta);

            double likelihood = 0;
            long nfit = 0;
            foreach (var (size, count) in samples.Items)
            {
                double p = pmf.At((long)size + theta);
                likelihood += (double)count * Math.Log(p);
                if (p > pmf.MinProbability) nfit += count;
            }
            likelihood -= nsamples * Math.Log(c);
            le.Add(likelihood);
            leN.Add((int)nfit);
            leTheta.Add(theta);
        }

        double hannSum = 0;
        for (int i = 0; i < filterSize; i++) hannSum += HannValue(i, filterSize);
        for (int i = filterSize / 2; i < le.Count - filterSize / 2; i++)
        {
            double likelihood = 0;
            for (int j = -filterSize / 2; j <= filterSize / 2; j++)
                likelihood += (HannValue(j + filterSize / 2, filterSize) / hannSum) * le[i + j];
            if (leN[i] > 0 && likelihood > bestLikelihood)
            {
                bestLikelihood = likelihood;
                bestTheta = leTheta[i];
                bestN = leN[i];
            }
        }
        return (bestTheta, bestN);
    }

    private static double HannValue(int i, int size)
        => i < 0 || i >= size ? 0 : 0.5 * (1 - Math.Cos(2 * Math.PI * i / (size - 1)));

    /// <summary><c>Common/Histogram.h</c> (integer-valued histogram with the cleaning steps <c>DistanceEst</c> applies).</summary>
    private sealed class AbyssHistogram
    {
        private readonly SortedDictionary<int, long> _map;
        public AbyssHistogram(SortedDictionary<int, long> map) { _map = map; }

        public IEnumerable<KeyValuePair<int, long>> Items => _map;
        public bool IsEmpty => _map.Count == 0;
        public int Minimum => _map.Count == 0 ? 0 : _map.First().Key;
        public int Maximum => _map.Count == 0 ? 0 : _map.Last().Key;
        public long Size => _map.Values.Sum();

        public double Mean
        {
            get
            {
                long n = 0, total = 0;
                foreach (var (k, v) in _map) { n += v; total += (long)k * v; }
                return (double)total / n;
            }
        }

        public double Variance
        {
            get
            {
                long n = 0, total = 0, squares = 0;
                foreach (var (k, v) in _map) { n += v; total += (long)k * v; squares += (long)k * k * v; }
                return (squares - (double)total * total / n) / n;
            }
        }

        public int Percentile(float p)
        {
            long x = (long)MathF.Ceiling(p * Size);
            long n = 0;
            foreach (var (k, v) in _map)
            {
                n += v;
                if (n >= x) return k;
            }
            return Maximum;
        }

        public int Median => Percentile(0.5f);

        public AbyssHistogram Negate()
        {
            var m = new SortedDictionary<int, long>();
            foreach (var (k, v) in _map)
            {
                m[-k] = v;
            }
            return new AbyssHistogram(m);
        }

        public AbyssHistogram EraseNegative()
        {
            var m = new SortedDictionary<int, long>();
            foreach (var (k, v) in _map)
            {
                if (k >= 0) m[k] = v;
            }
            return new AbyssHistogram(m);
        }

        public AbyssHistogram RemoveNoise()
        {
            // In-place erase in key order: later tests see the already-erased neighbours (std::map::erase during iteration).
            var m = new SortedDictionary<int, long>(_map);
            foreach (int k in _map.Keys)
            {
                if (!m.ContainsKey(k - 1) && !m.ContainsKey(k + 1) && m.Count > 1) m.Remove(k);
            }
            return new AbyssHistogram(m);
        }

        public AbyssHistogram RemoveOutliers()
        {
            int q1 = Percentile(0.25f), q3 = Percentile(0.75f);
            int l = q1 - 20 * (q3 - q1), u = q3 + 20 * (q3 - q1);
            var m = new SortedDictionary<int, long>();
            foreach (var (k, v) in _map)
            {
                if (k >= l && k <= u) m[k] = v;
            }
            return new AbyssHistogram(m);
        }

        public AbyssHistogram TrimFraction(double fraction)
        {
            double lowCutoff = fraction / 2;
            double highCutoff = 1.0f - fraction / 2;
            long n = Size;
            double cumulative = 0;
            var m = new SortedDictionary<int, long>();
            foreach (var (k, v) in _map)
            {
                double temp = cumulative + (double)v / n;
                if (temp > lowCutoff && cumulative < highCutoff) m[k] = v;
                cumulative = temp;
            }
            return new AbyssHistogram(m);
        }

        public long Count(int key) => _map.GetValueOrDefault(key);
    }

    /// <summary><c>Common/PMF.h</c>.</summary>
    private sealed class AbyssPmf
    {
        private readonly double[] _dist;
        private readonly double _stdDev;

        public AbyssPmf(AbyssHistogram h)
        {
            Mean = h.Mean;
            _stdDev = Math.Sqrt(h.Variance);
            Median = h.Median;
            long count = h.Size;
            MinProbability = 1.0 / count;
            _dist = new double[h.Maximum + 1];
            for (int i = 0; i < _dist.Length; i++)
            {
                long n = h.Count(i);
                _dist[i] = n > 0 ? (double)n / count : MinProbability;
            }
        }

        public double Mean { get; }
        public int Median { get; }
        public double MinProbability { get; }
        public static int MinValue => 0;
        public int MaxValue => _dist.Length - 1;
        /// <summary><c>pmf[x]</c> with x converted to <c>size_t</c>: negative or large x give the floor probability.</summary>
        public double At(long x) => x >= 0 && x < _dist.Length ? _dist[x] : MinProbability;
        public double SampleStdDev(int n) => _stdDev / Math.Sqrt(n);
    }
}
