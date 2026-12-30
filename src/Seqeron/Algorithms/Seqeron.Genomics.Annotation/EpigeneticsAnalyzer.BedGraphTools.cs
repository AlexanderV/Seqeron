using System.Globalization;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — two sibling sub-commands of `macs3 callpeak` (MACS3 3.1.0):
//   bdgcmp     (Commands/bdgcmp_cmd.py, BedGraphIO.read_bedGraph, bedGraphTrackI.make_ScoreTrackII_for_macs, ScoreTrackII.compute_*)
//   refinepeak (Commands/refinepeak_cmd.py: find_summit; FWTrack.compute_region_tags_from_peaks)
// Single precision is kept wherever MACS3 stores float32.
public static partial class EpigeneticsAnalyzer
{
    #region bdgcmp

    /// <summary>One bedGraph row: a half-open interval of a chromosome with a value (MACS3 stores values in single precision).</summary>
    public readonly record struct BedGraphRecord(string Chromosome, int Start, int End, float Value);

    /// <summary>The scores of <c>macs3 bdgcmp -m</c>.</summary>
    public enum BedGraphComparison
    {
        /// <summary><c>ppois</c>: −log10 Poisson upper-tail p-value of int(treatment + pseudocount) given the control + pseudocount.</summary>
        PoissonPValue,

        /// <summary><c>qpois</c>: −log10 q-value, Benjamini–Hochberg over the length-weighted p-scores of the whole comparison.</summary>
        PoissonQValue,

        /// <summary><c>subtract</c>: treatment − control.</summary>
        Subtract,

        /// <summary><c>logFE</c>: log10((treatment + pseudocount) / (control + pseudocount)).</summary>
        LogFoldEnrichment,

        /// <summary><c>FE</c>: (treatment + pseudocount) / (control + pseudocount).</summary>
        FoldEnrichment,

        /// <summary><c>logLR</c>: log10 likelihood ratio of the Poisson rates, signed (negative for depletion).</summary>
        LogLikelihoodRatio,

        /// <summary><c>slogLR</c>: symmetric log10 likelihood ratio (for two treatments).</summary>
        SymmetricLogLikelihoodRatio,

        /// <summary><c>max</c>: the larger of the two values.</summary>
        Max,
    }

    /// <summary>
    /// Reads bedGraph text as <c>BedGraphIO.read_bedGraph</c>: lines starting with <c>track</c>, <c>#</c> or <c>browse</c> are skipped, the
    /// others are whitespace-separated <c>chrom start end value</c> (extra columns ignored); the value is held as float32.
    /// </summary>
    /// <exception cref="FormatException">A row with fewer than 4 fields or a non-numeric coordinate/value.</exception>
    public static IReadOnlyList<BedGraphRecord> ParseBedGraph(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var records = new List<BedGraphRecord>();
        foreach (var raw in lines)
        {
            if (raw.StartsWith("track", StringComparison.Ordinal) || raw.StartsWith('#') || raw.StartsWith("browse", StringComparison.Ordinal))
                continue;
            var f = raw.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length == 0)
                continue;
            if (f.Length < 4)
                throw new FormatException($"bedGraph row has fewer than 4 fields: '{raw}'.");
            if (!int.TryParse(f[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int start)
                || !int.TryParse(f[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int end)
                || !double.TryParse(f[3], NumberStyles.Float, CultureInfo.InvariantCulture, out double value))
                throw new FormatException($"bedGraph row is not 'chrom start end value': '{raw}'.");
            records.Add(new BedGraphRecord(f[0], start, end, (float)value));
        }
        return records;
    }

    /// <summary><see cref="ParseBedGraph(IEnumerable{string})"/> over the text of a file.</summary>
    public static IReadOnlyList<BedGraphRecord> ParseBedGraph(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        return ParseBedGraph(text.Split('\n'));
    }

    /// <summary>Formats records as <c>macs3</c> writes bedGraph rows: <c>chrom\tstart\tend\t%.5f</c>.</summary>
    public static string FormatBedGraph(IEnumerable<BedGraphRecord> records)
    {
        ArgumentNullException.ThrowIfNull(records);
        return string.Concat(records.Select(r => string.Create(CultureInfo.InvariantCulture, $"{r.Chromosome}\t{r.Start}\t{r.End}\t{r.Value:F5}\n")));
    }

    /// <summary>
    /// <c>macs3 bdgcmp -t -c -m</c>: combines two bedGraph tracks over the chromosomes they share (ordinal order), cut at the end of the
    /// shorter one, and scores every segment of the union of their breakpoints. Rows are written as MACS3 does: neighbouring segments
    /// whose scores differ by at most 1e-5 are one row.
    /// </summary>
    /// <param name="treatment">Treatment track (<see cref="ParseBedGraph(string)"/>).</param>
    /// <param name="control">Control track.</param>
    /// <param name="method">Score.</param>
    /// <param name="pseudocount">Pseudocount added to both values for p, FE, logFE, logLR, slogLR (<c>-p</c>, default 0).</param>
    /// <param name="scalingFactor">
    /// <c>-S</c>: when it differs from 1 by more than 1e-6 both tracks are multiplied by it first (to undo an SPMR scaling); default 1.
    /// </param>
    /// <exception cref="ArgumentException">A control of 0 (or ≤ 0 after the pseudocount) with <see cref="BedGraphComparison.PoissonPValue"/> or
    /// <see cref="BedGraphComparison.PoissonQValue"/> (MACS3 asserts λ &gt; 0), or no common chromosome.</exception>
    public static IReadOnlyList<BedGraphRecord> CompareBedGraphs(
        IEnumerable<BedGraphRecord> treatment, IEnumerable<BedGraphRecord> control, BedGraphComparison method,
        double pseudocount = 0.0, double scalingFactor = 1.0)
    {
        ArgumentNullException.ThrowIfNull(treatment);
        ArgumentNullException.ThrowIfNull(control);
        if (!(scalingFactor > 0 && double.IsFinite(scalingFactor)))
            throw new ArgumentOutOfRangeException(nameof(scalingFactor), "The scaling factor must be positive and finite.");
        ArgumentGuard.ThrowIfNotFinite(pseudocount);

        var t = BedGraphTrackOf(treatment);
        var c = BedGraphTrackOf(control);
        var chromosomes = t.Keys.Intersect(c.Keys).Order(StringComparer.Ordinal).ToList();
        if (chromosomes.Count == 0)
            throw new ArgumentException("The two bedGraph tracks share no chromosome.", nameof(control));

        float pseudo = (float)pseudocount;
        float treatScale = 1f, controlScale = 1f;
        if (Math.Abs(scalingFactor - 1) > 1e-6)
        {
            // ScoreTrackII(treat_depth = depth2 = 1 / sf) then change_normalization_method('M'): both tracks are scaled by 1 / depth.
            float depth = (float)(1.0 / scalingFactor);
            treatScale = controlScale = (float)(1.0 / depth);
        }

        // the union of the breakpoints, up to the end of the shorter track
        var segments = new List<(string Chromosome, int[] Ends, float[] Treat, float[] Control)>();
        foreach (var chromosome in chromosomes)
        {
            var (ends, treat, ctrl) = MergeBedGraphTracks(t[chromosome].Ends.ToList(), t[chromosome].Values.ToList(), c[chromosome].Ends.ToList(), c[chromosome].Values.ToList());
            if (treatScale != 1f)
            {
                for (int i = 0; i < treat.Length; i++)
                {
                    treat[i] *= treatScale;
                    ctrl[i] *= controlScale;
                }
            }
            segments.Add((chromosome, ends, treat, ctrl));
        }

        var scores = segments.Select(s => ScoreSegments(s.Ends, s.Treat, s.Control, method, pseudo)).ToList();
        if (method == BedGraphComparison.PoissonQValue)
        {
            var lengths = new Dictionary<float, long>();
            for (int k = 0; k < segments.Count; k++)
            {
                int previous = 0;
                for (int i = 0; i < scores[k].Length; i++)
                {
                    lengths.TryGetValue(scores[k][i], out long length);
                    lengths[scores[k][i]] = length + segments[k].Ends[i] - previous;
                    previous = segments[k].Ends[i];
                }
            }
            var table = QScoreTableOf(lengths, singlePrecisionRank: true);
            foreach (var score in scores)
            {
                for (int i = 0; i < score.Length; i++)
                    score[i] = table[score[i]];
            }
        }

        var output = new List<BedGraphRecord>();
        for (int k = 0; k < segments.Count; k++)
        {
            var (chromosome, ends, _, _) = segments[k];
            if (ends.Length == 0)
                continue;
            int start = 0;
            float held = scores[k][0];
            for (int i = 1; i < ends.Length; i++)
            {
                float value = scores[k][i];
                if (Math.Abs(held - value) > 1e-5)
                {
                    output.Add(new BedGraphRecord(chromosome, start, ends[i - 1], held));
                    held = value;
                    start = ends[i - 1];
                }
            }
            output.Add(new BedGraphRecord(chromosome, start, ends[^1], held));
        }
        return output;
    }

    // bedGraphTrackI.add_loc: rows are taken in order; a first row that starts after 0 is preceded by a 0-valued segment; a row with
    // the value of the previous one extends it. (Gaps between rows are absorbed into the next row; only the end positions are kept.)
    private static Dictionary<string, (int[] Ends, float[] Values)> BedGraphTrackOf(IEnumerable<BedGraphRecord> records)
    {
        var data = new Dictionary<string, (List<int> Ends, List<float> Values)>(StringComparer.Ordinal);
        foreach (var r in records)
        {
            if (r.End <= 0)
                continue;
            int start = Math.Max(0, r.Start);
            if (!data.TryGetValue(r.Chromosome, out var track))
            {
                data[r.Chromosome] = track = (new List<int>(), new List<float>());
                if (start != 0)
                {
                    track.Ends.Add(start);
                    track.Values.Add(0f);
                }
                track.Ends.Add(r.End);
                track.Values.Add(r.Value);
            }
            else if (track.Values[^1] == r.Value)
            {
                track.Ends[^1] = r.End;
            }
            else
            {
                track.Ends.Add(r.End);
                track.Values.Add(r.Value);
            }
        }
        return data.ToDictionary(kv => kv.Key, kv => (kv.Value.Ends.ToArray(), kv.Value.Values.ToArray()), StringComparer.Ordinal);
    }

    // bedGraphTrackI.make_ScoreTrackII_for_macs: a two-pointer merge of the end positions, stopping when either track is exhausted.
    private static (int[] Ends, float[] Treat, float[] Control) MergeBedGraphTracks(List<int> p1s, List<float> v1s, List<int> p2s, List<float> v2s)
    {
        var ends = new List<int>();
        var treat = new List<float>();
        var control = new List<float>();
        int i = 0, j = 0;
        while (i < p1s.Count && j < p2s.Count)
        {
            int p1 = p1s[i], p2 = p2s[j];
            int position = Math.Min(p1, p2);
            ends.Add(position);
            treat.Add(v1s[i]);
            control.Add(v2s[j]);
            if (p1 <= p2)
                i++;
            if (p2 <= p1)
                j++;
        }
        return (ends.ToArray(), treat.ToArray(), control.ToArray());
    }

    // ScoreTrack.py LOG10_E (annotated cython.float but evaluated as the Python double 0.43429448190325176: with the float32 value 0.4342944920 the bdgdiff oracle
    // differs in the last float bit of one region mean, with the double all 12 oracle runs agree).
    private const double Log10E = 0.43429448190325176;

    // ScoreTrack.logLR_asym: log10 likelihood ratio of Poisson rates x vs y, signed (negative when x < y); doubles inside, single precision out.
    private static float AsymmetricLogLikelihoodRatio(float x, float y)
    {
        if (x > y)
            return (float)((x * (Math.Log(x) - Math.Log(y)) + y - x) * Log10E);
        if (x < y)
            return (float)((x * (-Math.Log(x) + Math.Log(y)) - y + x) * Log10E);
        return 0f;
    }

    // ScoreTrack.logLR_sym: the symmetric variant (always >= 0).
    private static float SymmetricLogLikelihoodRatio(float x, float y)
    {
        if (x > y)
            return (float)((x * (Math.Log(x) - Math.Log(y)) + y - x) * Log10E);
        if (y > x)
            return (float)((y * (Math.Log(x) - Math.Log(y)) + y - x) * Log10E);
        return 0f;
    }

    // ScoreTrackII.change_score_method (without the q table, which needs every chromosome).
    private static float[] ScoreSegments(int[] ends, float[] treat, float[] control, BedGraphComparison method, float pseudocount)
    {
        var score = new float[ends.Length];
        for (int i = 0; i < score.Length; i++)
        {
            float x = treat[i], y = control[i];
            switch (method)
            {
                case BedGraphComparison.PoissonPValue:
                case BedGraphComparison.PoissonQValue:
                {
                    float lambda = y + pseudocount;
                    if (!(lambda > 0))
                        throw new ArgumentException("The control (plus pseudocount) must be positive for a Poisson score (MACS3: Lambda must > 0).");
                    score[i] = (float)(-1.0 * StatisticsHelper.Log10PoissonUpperTailMacs3((int)(x + pseudocount), lambda));
                    break;
                }
                case BedGraphComparison.Subtract:
                    score[i] = x - y;
                    break;
                case BedGraphComparison.LogFoldEnrichment:
                    score[i] = (float)Math.Log10((x + pseudocount) / (y + pseudocount));
                    break;
                case BedGraphComparison.FoldEnrichment:
                    score[i] = (x + pseudocount) / (y + pseudocount);
                    break;
                case BedGraphComparison.LogLikelihoodRatio:
                    score[i] = AsymmetricLogLikelihoodRatio(x + pseudocount, y + pseudocount);
                    break;
                case BedGraphComparison.SymmetricLogLikelihoodRatio:
                    score[i] = SymmetricLogLikelihoodRatio(x + pseudocount, y + pseudocount);
                    break;
                case BedGraphComparison.Max:
                    score[i] = Math.Max(x, y);
                    break;
                default:
                    throw new ArgumentOutOfRangeException(nameof(method), method, null);
            }
        }
        return score;
    }

    #endregion

    #region refinepeak

    /// <summary>A peak region to refine (a BED row with a name).</summary>
    public readonly record struct PeakRegion(string Chromosome, int Start, int End, string Name);

    /// <summary>A refined summit of <see cref="RefinePeakSummits"/>.</summary>
    /// <param name="Chromosome">Sequence name.</param>
    /// <param name="Position">0-based summit position (the output interval is <c>[Position, Position + 1)</c>).</param>
    /// <param name="Name">The peak name with <c>_R</c> (refined: score above the cut-off) or <c>_F</c> (failed) appended.</param>
    /// <param name="Score">The SPP-style weighted score at the summit: 2 √(W<sub>left</sub> C<sub>right</sub>) − W<sub>right</sub> − C<sub>left</sub>.</param>
    public readonly record struct RefinedSummit(string Chromosome, int Position, string Name, double Score);

    /// <summary>
    /// <c>macs3 refinepeak</c>: for every peak the summit is moved to the position of the largest SPP-style strand-balance score
    /// 2 √(W<sub>left</sub> · C<sub>right</sub>) − W<sub>right</sub> − C<sub>left</sub> computed from the 5' ends of the + (Watson) and −
    /// (Crick) reads within <paramref name="windowSize"/> bp, scanning from <c>start − windowSize</c> to <c>end + windowSize</c> (MACS3
    /// passes the extended region to <c>find_summit</c>). Tags are collected with MACS3's moving-window bookkeeping (<c>prev_i</c> rewind).
    /// </summary>
    /// <param name="reads">Single-end reads (<see cref="ParseBedReads(string)"/>): 5' end = <see cref="ReadInterval.Start"/> for +, <see cref="ReadInterval.End"/> for −.</param>
    /// <param name="peaks">Peaks (<c>chrom start end name</c>).</param>
    /// <param name="windowSize">Scan window on both sides (<c>-w</c>, default 100).</param>
    /// <param name="cutoff">Scores at or below it are named <c>_F</c> (<c>-c</c>, default 5; held as float32).</param>
    /// <returns>One summit per peak, chromosomes in ordinal order and peaks by start (stable).</returns>
    /// <exception cref="ArgumentException">A peak chromosome without reads (MACS3 asserts), a peak with end &lt; start.</exception>
    public static IReadOnlyList<RefinedSummit> RefinePeakSummits(
        IEnumerable<ReadInterval> reads, IEnumerable<PeakRegion> peaks, int windowSize = 100, double cutoff = 5.0)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(peaks);
        ArgumentOutOfRangeException.ThrowIfNegative(windowSize);
        ArgumentGuard.ThrowIfNotFinite(cutoff);
        double threshold = (float)cutoff;

        var tags = BuildTags(reads.ToList(), pairedEnd: false, nameof(reads));
        var result = new List<RefinedSummit>();
        foreach (var group in peaks.GroupBy(p => p.Chromosome).OrderBy(g => g.Key, StringComparer.Ordinal))
        {
            if (!tags.TryGetValue(group.Key, out var track))
                throw new ArgumentException($"Chromosome {group.Key} of the peaks has no reads.", nameof(peaks));
            int[] plus = track.Plus, minus = track.Minus;
            int previousPlus = 0, previousMinus = 0, lastPlus = 0, lastMinus = 0;
            foreach (var peak in group.OrderBy(p => p.Start))
            {
                if (peak.End < peak.Start)
                    throw new ArgumentException($"Peak {peak.Name} ends before it starts.", nameof(peaks));
                int start = peak.Start - windowSize, end = peak.End + windowSize;
                var watson = Window(plus, ref previousPlus, ref lastPlus, start, end);
                var crick = Window(minus, ref previousMinus, ref lastMinus, start, end);

                var (position, score) = FindSummit(watson, crick, start, end, windowSize);
                result.Add(new RefinedSummit(group.Key, position, peak.Name + (score > threshold ? "_R" : "_F"), score));

                // "rewind window_size": step back from the stored index until the tags are one window apart
                previousPlus = Rewind(plus, previousPlus, windowSize, ref lastPlus);
                previousMinus = Rewind(minus, previousMinus, windowSize, ref lastMinus);
            }
        }
        return result;
    }

    // FWTrack.compute_region_tags_from_peaks: the tags in [start, end] scanned from the carried index; the index advances only when a
    // tag beyond the region is met. `last` carries the loop variable i of that Python/Cython loop (its value survives the loop).
    private static List<int> Window(int[] sorted, ref int previous, ref int last, int start, int end)
    {
        var inside = new List<int>();
        for (int i = previous; i < sorted.Length; i++)
        {
            last = i;
            int position = sorted[i];
            if (position < start)
                continue;
            if (position > end)
            {
                previous = i;
                break;
            }
            inside.Add(position);
        }
        return inside;
    }

    private static int Rewind(int[] sorted, int previous, int windowSize, ref int last)
    {
        for (int i = previous; i > 0; i--)
        {
            last = i;
            if (sorted[previous] - sorted[i] >= windowSize)
                break;
        }
        return last;
    }

    // find_summit: Counter-based sliding sums over the + and − 5' ends.
    private static (int Position, double Score) FindSummit(List<int> plus, List<int> minus, int start, int end, int window)
    {
        var watson = plus.GroupBy(x => x).ToDictionary(g => g.Key, g => g.Count());
        var crick = minus.GroupBy(x => x).ToDictionary(g => g.Key, g => g.Count());
        static int Get(Dictionary<int, int> d, long position) => position is >= int.MinValue and <= int.MaxValue && d.TryGetValue((int)position, out int n) ? n : 0;

        long watsonLeft = SumBetween(watson, (long)start - window, start);
        long crickLeft = SumBetween(crick, (long)start - window, start);
        long watsonRight = SumBetween(watson, start, (long)start + window);
        long crickRight = SumBetween(crick, start, (long)start + window);

        double best = double.NegativeInfinity;
        int bestPosition = start;
        for (int j = start; j <= end; j++)
        {
            double score = 2 * Math.Pow((double)(watsonLeft * crickRight), 0.5) - watsonRight - crickLeft;
            if (score > best)
            {
                best = score;
                bestPosition = j;
            }
            watsonLeft += Get(watson, j) - Get(watson, (long)j - window);
            watsonRight += Get(watson, (long)j + window) - Get(watson, j);
            crickLeft += Get(crick, j) - Get(crick, (long)j - window);
            crickRight += Get(crick, (long)j + window) - Get(crick, j);
        }
        return (bestPosition, best);
    }

    private static long SumBetween(Dictionary<int, int> counts, long from, long to) =>
        counts.Where(kv => kv.Key >= from && kv.Key <= to).Sum(kv => (long)kv.Value);

    /// <summary>Parses the peak file of <c>macs3 refinepeak</c>: whitespace-separated <c>chrom start end name</c> (further columns ignored).</summary>
    /// <exception cref="FormatException">A row with fewer than 4 fields or a non-integer coordinate.</exception>
    public static IReadOnlyList<PeakRegion> ParsePeakRegions(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var peaks = new List<PeakRegion>();
        foreach (var line in text.Split('\n'))
        {
            var f = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (f.Length == 0)
                continue;
            if (f.Length < 4 || !int.TryParse(f[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int start)
                || !int.TryParse(f[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int end))
                throw new FormatException($"Peak row is not 'chrom start end name': '{line}'.");
            peaks.Add(new PeakRegion(f[0], start, end, f[3]));
        }
        return peaks;
    }

    #endregion
}
