using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The PRSS procedure of the FASTA package as the 36.3.8i programs run it when two sequences are compared (<c>ssearch36 -T 1 -q query library</c>; <c>prss36</c> is a link to <c>ssearch36</c> and the manual page calls
/// the old program "discontinued: all the FASTA programs will estimate statistical significance using 500 shuffled sequence scores if two sequences are compared"; EMBOSS 6.6.0 has no <c>prss</c>): the library sequence is
/// shuffled <c>k + 1</c> times with the program's own generator (the minimal standard generator of Park and Miller, seeded by <c>usec % 65535</c> made odd), every shuffle is scored against the query by Smith-Waterman, the
/// <c>k</c> kept scores are fitted by maximum likelihood to an extreme-value distribution (<c>mle_cen</c>, no censoring) and the score of the unshuffled pair gets its Z-score, bit score and E-value from the fitted
/// <c>Lambda</c> and <c>K</c>.
/// </summary>
/// <remarks>
/// Ported from the Apache-2.0 sources of FASTA 36.3.8i (W. R. Pearson, University of Virginia): <c>mrandom.c</c> (<c>my_srand</c>, <c>my_nrand</c>), <c>compacc2.c</c> (<c>shuffle</c>, <c>buf_shuf_seq</c>, <c>save_shuf</c>),
/// <c>comp_lib9.c</c> (the shuffle decision), <c>scaleswn.c</c> (<c>process_hist</c>, <c>proc_hist_r</c> falling back to <c>proc_hist_ml</c>, <c>mle_cen</c>, <c>first_deriv_cen</c>, <c>second_deriv_cen</c>, <c>find_ze</c>,
/// <c>zs_to_bit</c>, <c>zs_to_E</c>), <c>mshowalign2.c</c> (the printed <c>s-w opt</c> line); see THIRD-PARTY-NOTICES.md. The Smith-Waterman scores are those of an exact affine-gap local alignment
/// (the same value as the SSE2 kernel; a score-only kernel in this class). Scope (the rest is refused with <see cref="NotSupportedException"/>, rows of B09.md WP114): protein sequences, one query and one library sequence, the maximum-likelihood
/// branch (the branch of every library sequence of 10 or more residues whose shuffled scores span 10 or more points), 10 to 1000 shuffles, uniform shuffle.
/// Since WP114e (row R15-14d) the other branches and options of the single-library case are ported as well: the unscaled-normal statistics (<c>proc_hist_n</c> with the trimming loop and its high-score threshold from the
/// ungapped Karlin parameters of the matrix, <c>calc_thresh</c>), the Altschul/Gish parameters (<c>proc_hist_a</c>, measured table, see <c>FastaAltschulGishTable</c>), every <c>-k</c> (fewer than 10 scores use the Altschul/Gish branch;
/// beyond 1000 shuffles the saved order of the result buffers follows the buffer ring), <c>-z 0 .. 5</c> and the window shuffle <c>-v</c>.
/// </remarks>
public static partial class FastaShuffleStatistics
{
    /// <summary><c>MAX_RSTATS</c>: the default number of shuffles.</summary>
    public const int DefaultShuffles = 500;

    private const int LengthCutoff = 10;      // scaleswn.c LENGTH_CUTOFF
    private const int BufferRing = 4;         // buffers of the worker ring (max_work_buf of one worker thread)
    private const int ScanPops = 2;           // get_rbuf() calls of the library scan before the shuffles: position of the ring pointer
    private const double EulerG = 0.57721566490153286060;
    private const double PiSqrt6 = 1.28254983016186409554;
    private const double Tiny = 1.0e-6;       // scaleswn.c TINY
    private const int MaxIterations = 100;    // scaleswn.c MAX_NIT
    private const int LHistC = 5;             // scaleswn.c LHISTC

    /// <summary>The statistics branch that produced the estimate.</summary>
    public enum StatisticsBranch
    {
        /// <summary><c>proc_hist_ml</c>: maximum-likelihood Lambda and K of the shuffled scores.</summary>
        MaximumLikelihood,

        /// <summary><c>proc_hist_n</c>: unscaled normal statistics (mean and variance of the shuffled scores, trimmed).</summary>
        UnscaledNormal,

        /// <summary><c>proc_hist_a</c>: the precomputed Altschul/Gish parameters of the matrix and gap pair.</summary>
        AltschulGish,

        /// <summary><c>proc_hist_ml2</c> (<c>-z 6</c>): maximum likelihood with the composition of the library sequence (a0, a1, a2, b1).</summary>
        MaximumLikelihoodComposition,

        /// <summary><c>-z</c> below 0: the program computes no statistics (no shuffles; the score line has the score only).</summary>
        NoStatistics,
    }

    /// <summary>The options of the program that the port covers.</summary>
    public sealed record Options
    {
        /// <summary>Scoring matrix (default BL50, the <c>ssearch36</c> default); one of <see cref="FastaBuiltInMatrices.Names"/> when the Altschul/Gish parameters are needed.</summary>
        public SubstitutionMatrix? Matrix { get; init; }

        /// <summary><c>-f</c> as a positive number (default 10): a gap of k residues costs <c>GapOpen + k * GapExtend</c>.</summary>
        public int GapOpen { get; init; } = 10;

        /// <summary><c>-g</c> as a positive number (default 2).</summary>
        public int GapExtend { get; init; } = 2;

        /// <summary><c>-k</c>: the number of shuffles (default 500; fewer than 10 scores take the Altschul/Gish branch).</summary>
        public int Shuffles { get; init; } = DefaultShuffles;

        /// <summary>
        /// <c>-z</c>: 0 unscaled, 1 regression (default), 2 maximum likelihood, 3 Altschul/Gish, 4 regression with outlier removal, 5 regression with scaled variance, 6 maximum likelihood with the sequence composition (MLE-2).
        /// 10 .. 19 shuffle the library sequence once more inside the library scan before the <c>k + 1</c> shuffles (the worker generator is advanced), then use the statistics of <c>z - 10</c>; 20 and above use, after the shuffles
        /// without the extra scan shuffle, the statistics of the second flag (<see cref="ZFlag2"/>, default <c>z % 10</c>; 3 gives maximum likelihood), 21 .. 29 those of <c>z - 20</c> without trimming. 7 .. 9 are the unscaled statistics as
        /// the program's dispatcher treats them. Below 0 the program computes no statistics.
        /// </summary>
        public int ZFlag { get; init; } = 1;

        /// <summary><c>-z A,B</c> (or <c>-z "A B"</c>): the second flag B, the statistics of the shuffled scores for A = 20 and A &gt;= 30; outside 1 .. 6 the program takes 2. Null: <c>A % 10</c>.</summary>
        public int? ZFlag2 { get; init; }

        /// <summary><c>-v</c>: the local shuffle window (0 = whole-sequence shuffle).</summary>
        public int Window { get; init; }
    }

    /// <summary>The result of the procedure.</summary>
    /// <param name="Score">The Smith-Waterman score of the unshuffled pair (<c>s-w opt</c>).</param>
    /// <param name="QueryLength">Query length (<c>n0</c>).</param>
    /// <param name="LibraryLength">Library sequence length (<c>n1</c>).</param>
    /// <param name="Shuffles">Number of kept shuffled scores.</param>
    /// <param name="Lambda">Lambda of the branch (maximum likelihood, Altschul/Gish; for the unscaled branch the printed <c>Lambda</c>).</param>
    /// <param name="K">K of the branch (0 for the unscaled branch).</param>
    /// <param name="ZScore">Z-score of the score (50 + 10 z).</param>
    /// <param name="BitScore">Bit score.</param>
    /// <param name="EValue">E-value for one library sequence (<c>E(1)</c>).</param>
    /// <param name="Branch">The branch.</param>
    /// <param name="StatisticsText">The printed statistics text without the <c>Statistics: </c> prefix; null = the maximum-likelihood text.</param>
    /// <param name="Composition">The <c>comp</c> of the score line (<c>-z 6</c>: 1 / lambda of the composition); null when the program does not print it.</param>
    /// <param name="Entropy">The <c>H</c> of the score line (<c>-z 6</c>).</param>
    /// <param name="ReverseStrand">The score of the reverse complement of the query (<c>rev-comp s-w opt</c>), nucleotide searches only.</param>
    /// <param name="SecondStatistics"><c>-z</c> above 30: the program prints the line <c>Statistics E2:</c> (empty) and the column <c>E2()</c> (always 1 for one library sequence, as measured).</param>
    public sealed record Estimate(int Score, int QueryLength, int LibraryLength, int Shuffles, double Lambda, double K, double ZScore, double BitScore, double EValue,
        StatisticsBranch Branch = StatisticsBranch.MaximumLikelihood, string? StatisticsText = null, double? Composition = null, double? Entropy = null, bool ReverseStrand = false, bool SecondStatistics = false)
    {
        /// <summary>The line the program prints: <c>Statistics: (shuffled [500]) MLE statistics: Lambda= 0.2493;  K=0.2892</c> (other branches: <c>Unscaled statistics: mu= ..  var=..; Lambda= ..</c>, <c>Altschul/Gish params: n0: .. Lambda: .. K: .. H: ..</c>).</summary>
        public string StatisticsLine
        {
            get
            {
                if (Branch == StatisticsBranch.NoStatistics)
                    return string.Empty;
                string text = StatisticsText ?? "(shuffled [" + Shuffles.ToString(CultureInfo.InvariantCulture) + "]) MLE statistics: Lambda= " + CFormatF(Lambda, 4).PadLeft(6) + ";  K=" + CFormatG(K, 4).PadLeft(6);
                return "Statistics: " + text + (SecondStatistics ? "\n Statistics E2: " : string.Empty);
            }
        }

        /// <summary>The line the program prints under the library sequence: <c> s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11</c>.</summary>
        public string ScoreLine
        {
            get
            {
                string line = (ReverseStrand ? "rev-comp s-w opt: " : " s-w opt: ") + Score.ToString(CultureInfo.InvariantCulture).PadLeft(3);
                if (Composition is { } comp)
                    line += " comp: " + CFormatF(comp, 5) + " H: " + CFormatF(Entropy ?? -1.0, 5);
                if (Branch == StatisticsBranch.NoStatistics)
                    return line;
                line += "  Z-score: " + CFormatF(ZScore, 1).PadLeft(4) + "  bits: " + CFormatF(BitScore, 1) + " E(1): " + CFormatG(EValue, 2).PadLeft(4);
                return SecondStatistics ? line + " E2():    1" : line;
            }
        }
    }

    /// <summary>The seed of <c>my_srand</c> for a clock reading: <c>tv_usec % 65535</c>, made odd.</summary>
    /// <param name="microseconds">The microseconds of the clock (0 - 999999).</param>
    public static int SeedFromMicroseconds(int microseconds)
    {
        int n = microseconds % 65535;
        return n % 2 == 0 ? n + 1 : n;
    }

    /// <summary>
    /// Runs the procedure with the options of the original release of the port (<c>-z 1</c>, uniform shuffle); see <see cref="Run(string, string, Options, int, int)"/>.
    /// </summary>
    /// <param name="query">Query protein (<c>n0</c> residues).</param>
    /// <param name="library">Library protein, the sequence that is shuffled.</param>
    /// <param name="matrix">Scoring matrix (default BLOSUM50, the <c>ssearch36</c> default).</param>
    /// <param name="gapOpen"><c>-f</c> as a positive number (default 10): a gap of k residues costs <c>gapOpen + k * gapExtend</c>.</param>
    /// <param name="gapExtend"><c>-g</c> as a positive number (default 2).</param>
    /// <param name="shuffles"><c>-k</c> (default 500).</param>
    /// <param name="workerSeed">Seed of the worker generator (<see cref="SeedFromMicroseconds"/>).</param>
    /// <param name="mainSeed">Seed of the main generator.</param>
    public static Estimate Run(string query, string library, SubstitutionMatrix? matrix = null, int gapOpen = 10, int gapExtend = 2, int shuffles = DefaultShuffles,
        int workerSeed = 1, int mainSeed = 1)
        => Run(query, library, new Options { Matrix = matrix, GapOpen = gapOpen, GapExtend = gapExtend, Shuffles = shuffles }, workerSeed, mainSeed);

    /// <summary>
    /// Runs the procedure. The two generators of the program (the worker thread shuffles, the main thread draws the reservoir replacement) are seeded by two clock readings; with a frozen clock both have the same seed.
    /// </summary>
    /// <param name="query">Query protein.</param>
    /// <param name="library">Library protein, the sequence that is shuffled.</param>
    /// <param name="options">Matrix, gap costs, <c>-k</c>, <c>-z</c>, <c>-v</c>.</param>
    /// <param name="workerSeed">Seed of the worker generator (<see cref="SeedFromMicroseconds"/>).</param>
    /// <param name="mainSeed">Seed of the main generator.</param>
    /// <exception cref="NotSupportedException">The program takes a path that is not ported (<c>-z</c> above 26) or runs into undefined behaviour (a gap pair without Altschul/Gish parameters, <c>-z 6</c> where the Karlin lambda of the
    /// composition is undefined and the program never ends): refused, never approximated.</exception>
    public static Estimate Run(string query, string library, Options options, int workerSeed = 1, int mainSeed = 1)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(library);
        ArgumentNullException.ThrowIfNull(options);
        if (query.Length == 0 || library.Length == 0)
            throw new ArgumentException("Both sequences must be non-empty.");
        ValidateCommon(options.Shuffles, options.Window, workerSeed, mainSeed);
        var matrix = options.Matrix ?? FastaBuiltInMatrices.Get("BL50");
        if (options.GapOpen < 0 || options.GapExtend < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Gap costs are positive numbers (-f 10 -g 2 is gapOpen 10, gapExtend 2).");
        query = query.ToUpperInvariant();
        library = library.ToUpperInvariant();
        int[] q = Encode(query, matrix), lib = Encode(library, matrix);
        var setup = new Setup
        {
            Queries = [q],
            ReverseFrames = [false],
            Table = ScoreTable(matrix),
            GapOpen = options.GapOpen,
            GapExtend = options.GapExtend,
            BufferCapacity = 1875,
            LFact = 0.7,
            AltschulGish = n0 => ProteinAltschulGish(matrix, options, n0),
            UngappedKarlin = () => FastaUngappedKarlin.TryCompute(matrix, out var kar) ? kar : throw new NotSupportedException($"The ungapped Karlin-Altschul parameters of {matrix.Name} cannot be computed."),
            Composition = (frame, library2) => ProteinComposition(matrix, q, library2),
        };
        return Execute(setup, lib, options.Shuffles, options.ZFlag, options.ZFlag2, options.Window, workerSeed, mainSeed)[0];
    }

    private static void ValidateCommon(int shuffles, int window, int workerSeed, int mainSeed)
    {
        if (shuffles < 1)
            throw new ArgumentOutOfRangeException(nameof(shuffles), "At least one shuffle (-k).");
        if (window < 0)
            throw new ArgumentOutOfRangeException(nameof(window), "The shuffle window (-v) is not negative.");
        if (workerSeed < 1 || mainSeed < 1)
            throw new ArgumentOutOfRangeException(nameof(workerSeed), "Seeds are positive.");
    }

    /// <summary>What differs between a protein and a nucleotide search in the procedure.</summary>
    internal sealed class Setup
    {
        /// <summary>The query of every frame (protein: one; nucleotide: forward and / or reverse complement), residue codes.</summary>
        public required int[][] Queries { get; init; }

        /// <summary>True for the frames of the reverse complement.</summary>
        public required bool[] ReverseFrames { get; init; }

        /// <summary>The scores indexed [query code, library code].</summary>
        public required int[,] Table { get; init; }

        /// <summary>
        /// The table of the 16-bit kernel when it differs from <see cref="Table"/>: a query residue of code 0 (the reverse complement of an <c>X</c>: the program's complement table has no entry for it) scores
        /// 0 against everything in the 8-bit kernel (the table of the byte profile wraps -BIGNUM to the bias) and acts as a barrier in the 16-bit kernel (the profile word wraps to -25856). Null: no such residue.
        /// </summary>
        public int[,]? WordTable { get; init; }

        /// <summary>The 8-bit kernel hands over to the 16-bit one when its score reaches this value (<c>255 - bias</c>).</summary>
        public int ByteLimit { get; init; } = int.MaxValue;

        /// <summary>Gap open and extension (positive).</summary>
        public required int GapOpen { get; init; }

        /// <summary>Gap extension (positive).</summary>
        public required int GapExtend { get; init; }

        /// <summary><c>max_chain_seqs</c> of the search: the number of library entries of one buffer per frame (1875 protein, 625 nucleotide).</summary>
        public required int BufferCapacity { get; init; }

        /// <summary>The factor of the high-score threshold of <c>calc_thresh</c> (0.7 protein, 1.0 nucleotide).</summary>
        public required double LFact { get; init; }

        /// <summary>The Altschul/Gish parameters of the matrix and gap pair (<c>proc_hist_a</c>); refuses where the program has none.</summary>
        public required Func<int, Stat> AltschulGish { get; init; }

        /// <summary>The ungapped Karlin-Altschul parameters of the matrix (<c>do_karlin_a</c>).</summary>
        public required Func<FastaUngappedKarlin.Block> UngappedKarlin { get; init; }

        /// <summary><c>-z 6</c>: the composition lambda and H (<c>do_karlin</c>) of a frame and the library sequence; comp = -1 where the program's Karlin routine fails.</summary>
        public required Func<int, int[], (double Comp, double H)> Composition { get; init; }
    }

    // the whole procedure for a prepared setup; one estimate per frame
    internal static Estimate[] Execute(Setup s, int[] lib, int shuffles, int zflag, int? zflag2, int window, int workerSeed, int mainSeed)
    {
        int frames = s.Queries.Length;
        int n0 = s.Queries[0].Length, n1 = lib.Length;
        var scores = new int[frames];
        var kernel = new Kernel(s);
        for (int f = 0; f < frames; f++)
            scores[f] = kernel.Score(s.Queries[f], lib, null, null);

        // -z below 0: no statistics (zsflag < 0), no shuffles
        if (zflag < 0)
        {
            var none = new Estimate[frames];
            for (int f = 0; f < frames; f++)
                none[f] = new Estimate(scores[f], n0, n1, 0, 0.0, 0.0, 0.0, 0.0, 0.0, StatisticsBranch.NoStatistics, string.Empty, ReverseStrand: s.ReverseFrames[f]);
            return none;
        }

        int flag = StatisticsFlag(zflag, zflag2);

        // -z above 20 with -k not above the number of frames (one for protein and -3 / -i / -U, two for both strands): the program reads the best-score array behind its end (valgrind: invalid read of size 4, and the run
        // ends with a segmentation fault; measured: all 15 rows with k = 1, the six two-frame rows with k = 2 crash, the one-frame rows with k = 2 and every row with k = 3 do not)
        if (zflag > 20 && shuffles <= frames)
            throw new NotSupportedException("-z above 20 with -k not above the number of strands compared: the program reads the best-score array behind its end (invalid read, segmentation fault under valgrind; refused).");

        Stat stat;
        // process_hist: fewer than 10 scores, and -z 3 / 13 / 23, use the Altschul/Gish parameters (-z 3 does not shuffle at all). The scan of the library also computes them for its single score (nstats = 1); where the table has no entry
        // the program prints 0.000 / 0.000 / 0.000 there and goes on with uninitialised values (valgrind: log() of an uninitialised value), which do not reach the printed result unless it uses the parameters itself
        if (flag == 3 || shuffles < 10)
            stat = s.AltschulGish(n0);
        else
            stat = ProcessHist(KeptEntries(s, lib, shuffles, zflag, flag, window, workerSeed, mainSeed, kernel), n0, n1, flag, window, s);

        var result = new Estimate[frames];
        for (int f = 0; f < frames; f++)
        {
            (double Comp, double H)? ch = zflag % 10 == 6 ? s.Composition(f, lib) : null;
            result[f] = Finish(stat, scores[f], n0, n1, shuffles, ch, s.ReverseFrames[f], zflag > 30);
        }

        return result;
    }

    // process_hist for the final statistics: the flag of the shuffled scores is z + 10 (z < 10) or z - 10 (z > 20); a flag of 20 and above uses the second flag of the program (-z A,B; default A % 10, 3 is replaced by 2), a flag
    // of 10 .. 19 the flag minus 10
    private static int StatisticsFlag(int zflag, int? zflag2)
    {
        int shuffled = zflag;
        if (zflag < 10)
            shuffled = zflag + 10;
        else if (zflag > 20)
            shuffled = zflag - 10;
        if (shuffled < 20)
            return shuffled - 10;
        int second = zflag % 10;
        if (zflag2 is { } b)
            second = b is < 1 or > 6 ? 2 : b;
        return second == 3 ? 2 : second;
    }

    // buf_shuf_seq / buf_shuf_work / save_shuf: the k + 1 shuffles, one entry per frame each, scored and saved in the order of the result buffers; the reservoir keeps k of them
    private static Entry[] KeptEntries(Setup s, int[] lib, int shuffles, int zflag, int flag, int window, int workerSeed, int mainSeed, Kernel kernel)
    {
        int frames = s.Queries.Length;
        int total = shuffles + 1;
        var worker = new ParkMiller(workerSeed);
        int[] shuffled = new int[lib.Length];
        var prev = new int[s.Queries[0].Length + 1];
        var gapCol = new int[s.Queries[0].Length + 1];
        bool even = false;

        void Shuffle()
        {
            lib.CopyTo(shuffled, 0);
            if (window > 0)
            {
                WindowShuffle(shuffled, window, worker, ref even);
            }
            else
            {
                for (int i = shuffled.Length; i > 0; i--)
                {
                    int j = worker.Next(i);
                    (shuffled[j], shuffled[i - 1]) = (shuffled[i - 1], shuffled[j]);
                }
            }
        }

        // -z 10 .. 19: the library scan shuffles every library entry (one per frame) with the worker generator before the shuffles of buf_shuf_seq
        if (zflag is >= 10 and < 20)
        {
            for (int f = 0; f < frames; f++)
                Shuffle();
        }

        var raw = new int[total * frames];
        for (int sIdx = 0; sIdx < total; sIdx++)
        {
            for (int f = 0; f < frames; f++)
            {
                Shuffle();
                raw[sIdx * frames + f] = kernel.Score(s.Queries[f], shuffled, prev, gapCol);
            }
        }

        // the composition of the shuffles is the library's: the stats of an entry carry the comp / H of its last frame
        (double Comp, double H) ch = zflag % 10 == 6 ? s.Composition(frames - 1, lib) : (-1.0, -1.0);

        // save_shuf: the first k best scores fill rstats[], every further one replaces rstats[nrand_main(++kstats)] when that index is below k; the best score of a shuffle is the maximum over its frames
        // inside one result buffer (a shuffle whose frames fall into two buffers is counted by the frame of the second one)
        var kept = new Entry[shuffles];
        var main = new ParkMiller(mainSeed);
        int kstats = 0;
        int position = 0;
        foreach (var (start, count) in BufferRanges(total * frames, Math.Min(s.BufferCapacity * frames, shuffles / 2)))
        {
            int best = int.MinValue;
            for (int e = start; e < start + count; e++)
            {
                if (raw[e] > best)
                    best = raw[e];
                if (e % frames != frames - 1)
                    continue;
                var entry = new Entry { Score = best, N1 = lib.Length, Comp = ch.Comp, H = ch.H };
                if (position < shuffles)
                {
                    kept[position] = entry;
                    kstats = position;
                }
                else
                {
                    int j = main.Next(++kstats);
                    if (j < shuffles)
                        kept[j] = entry;
                }

                position++;
                best = int.MinValue;
            }
        }

        return kept;
    }

    /// <summary>
    /// The order in which the main thread saves the entries of the shuffles: they are sent in buffers of <paramref name="batch"/> entries through a ring of <see cref="BufferRing"/> buffers (<c>get_rbuf</c> / <c>put_rbuf</c>); a buffer
    /// that comes round again is saved when it is taken, the last buffers are saved in ring-slot order after <c>wait_rbuf</c>.
    /// </summary>
    internal static IEnumerable<int> BufferOrder(int total, int batch)
    {
        foreach (var (start, count) in BufferRanges(total, batch))
        {
            for (int i = 0; i < count; i++)
                yield return start + i;
        }
    }

    // the result buffers in the order they are saved: (first entry, number of entries)
    internal static IEnumerable<(int Start, int Count)> BufferRanges(int total, int batch)
    {
        if (batch < 1)
            batch = 1;
        var starts = new List<(int Start, int Count)>();
        for (int s = 0; s < total; s += batch)
            starts.Add((s, Math.Min(batch, total - s)));
        if (total % batch == 0)
            starts.Add((total, 0));   // the buffer that was taken after the last full one is put back empty
        int count = starts.Count;
        for (int b = 0; b + BufferRing < count; b++)
            yield return starts[b];

        var rest = Enumerable.Range(Math.Max(0, count - BufferRing), Math.Min(count, BufferRing)).OrderBy(b => (ScanPops + b) % BufferRing).ToList();
        foreach (int b in rest)
            yield return starts[b];
    }

    // wshuffle: windows of wsiz residues, the direction alternates from call to call (the static ieven of the program, 0 at the start)
    private static void WindowShuffle(int[] to, int wsiz, ParkMiller rng, ref bool even)
    {
        int n = to.Length;
        int mm = n % wsiz;
        if (even)
        {
            for (int k = 0; k < n - wsiz; k += wsiz)
                ShuffleWindow(to, k, wsiz, rng);
            ShuffleWindow(to, n - mm, mm, rng);
            even = false;
        }
        else
        {
            for (int k = n; k >= wsiz; k -= wsiz)
                ShuffleWindow(to, k - wsiz, wsiz, rng);
            ShuffleWindow(to, 0, mm, rng);
            even = true;
        }
    }

    private static void ShuffleWindow(int[] a, int top, int size, ParkMiller rng)
    {
        for (int i = size; i > 0; i--)
        {
            int j = rng.Next(i);
            (a[top + j], a[top + i - 1]) = (a[top + i - 1], a[top + j]);
        }
    }

    // ---- scaleswn.c: the statistics of the shuffled scores -------------------------------------------------------------------------------------------------------------

    internal sealed class Stat
    {
        public StatisticsBranch Branch;
        public string Text = string.Empty;
        public double Lambda, K, H;            // proc_hist_ml, proc_hist_a
        public double ANo, ANof;               // proc_hist_a: n0, log(K n0) / H
        public double Mu, MeanVar, MeanVarSqrt;  // proc_hist_n
        public double A0, A1, A2, B1, AveComp;   // proc_hist_ml2
    }

    private static string ShuffledLabel(int nstats, int window)
        => window > 0 ? $"(shuffled [{nstats.ToString(CultureInfo.InvariantCulture)}], win: {window.ToString(CultureInfo.InvariantCulture)})" : $"(shuffled [{nstats.ToString(CultureInfo.InvariantCulture)}])";

    // the conversion of a double to int by the x86 instruction of the program: NaN and values outside the range give the "integer indefinite" value
    internal static int CInt(double value) => double.IsNaN(value) || value >= 2147483648.0 || value <= -2147483649.0 ? int.MinValue : (int)value;

    // dropgsw2.c: the library scan scores with the 8-bit kernel first and redoes the comparison with the 16-bit kernel when the byte score reaches 255 - bias; after 500 byte runs of which more than a third had to be redone the
    // worker uses the 16-bit kernel only. The two kernels agree unless the query holds a residue of code 0 (see Setup.WordTable).
    private sealed class Kernel(Setup setup)
    {
        private int done8, done16;
        private bool try8 = true;

        public int Score(int[] q, int[] lib, int[]? hBuffer, int[]? fBuffer)
        {
            if (setup.WordTable is null)
                return SmithWaterman(q, lib, setup.Table, setup.GapOpen, setup.GapExtend, hBuffer, fBuffer);
            if (!try8)
                return SmithWaterman(q, lib, setup.WordTable, setup.GapOpen, setup.GapExtend, hBuffer, fBuffer);
            int score = SmithWaterman(q, lib, setup.Table, setup.GapOpen, setup.GapExtend, hBuffer, fBuffer);
            done8++;
            if (score < setup.ByteLimit)
                return score;
            score = SmithWaterman(q, lib, setup.WordTable, setup.GapOpen, setup.GapExtend, hBuffer, fBuffer);
            done16++;
            if (done8 > 500 && 3 * done16 > done8)
                try8 = false;
            return score;
        }
    }

    // process_hist for shuffled scores (do_trim = 0): nstats >= 10 here; statFlag is the dispatch flag of the program (0 unscaled .. 6 MLE-2; 7 .. 9 fall into the unscaled branch)
    private static Stat ProcessHist(Entry[] kept, int n0, int n1, int statFlag, int window, Setup s)
    {
        // process_hist converts -z 1/4/5 to the MLE statistics for a query of at most LENGTH_CUTOFF residues only before the shuffle offset
        // (zsflag 11/14/15) is removed, so it does not apply to shuffled scores (measured: query of 10 residues, -z 1, unscaled statistics)
        string label = ShuffledLabel(kept.Length, window);
        return statFlag switch
        {
            2 => ProcHistMl(kept, n0, label, s),
            1 or 5 => ProcHistR(kept, n0, label, s),
            4 => ProcHistRi(kept, n0, label, s),
            3 => s.AltschulGish(n0),
            6 => ProcHistMl2(kept, n0, label, s),
            _ => ProcHistN(kept, n0, label, s),
        };
    }

    private struct Entry
    {
        public int Score;
        public int N1;
        public double Comp;
        public double H;
    }

    // proc_hist_r with do_trim = 0, one library length: the score range test, then the length regression cannot be fitted (fewer than 5 length bins) and falls back to proc_hist_ml
    private static Stat ProcHistR(Entry[] e, int n0, string label, Setup s)
    {
        _ = s.UngappedKarlin();   // proc_hist_r calls calc_thresh (lambda and K of the matrix) before anything else; where they are undefined the program reads uninitialised values
        int max = -1, min = 10000;
        foreach (var x in e)
        {
            if (x.N1 < LengthCutoff)
            {
                min = 0;
                continue;
            }

            min = Math.Min(min, x.Score);
            max = Math.Max(max, x.Score);
        }

        if (max - min < 10)
            return ProcHistN(e, n0, label, s);
        return ProcHistMl(e, n0, label, s);
    }

    // proc_hist_ri with do_trim = 0: no iteration, the single-length regression fails, proc_hist_ml
    private static Stat ProcHistRi(Entry[] e, int n0, string label, Setup s)
    {
        _ = s.UngappedKarlin();   // proc_hist_ri calls calc_thresh first, too
        return ProcHistMl(e, n0, label, s);
    }

    private static Stat ProcHistMl(Entry[] e, int n0, string label, Setup s)
    {
        if (!MleCen(e, e.Length, n0, 0.0, out double lambda, out double k))
            return ProcHistN(e, n0, label, s);
        return new Stat
        {
            Branch = StatisticsBranch.MaximumLikelihood,
            Lambda = lambda,
            K = k,
            ANo = n0,
            Text = label + " MLE statistics: Lambda= " + CFormatF(lambda, 4).PadLeft(6) + ";  K=" + CFormatG(k, 4).PadLeft(6),
        };
    }

    // proc_hist_a for a protein matrix
    private static Stat ProteinAltschulGish(SubstitutionMatrix matrix, Options options, int n0)
    {
        if (!FastaBuiltInMatrices.Names.Contains(matrix.Name, StringComparer.OrdinalIgnoreCase))
            throw new NotSupportedException($"The Altschul/Gish parameters were measured for the built-in matrices only (not for '{matrix.Name}').");
        if (!FastaAltschulGishTable.TryGet(matrix.Name, options.GapOpen, options.GapExtend, out var p))
            throw new NotSupportedException($"No Altschul/Gish parameters for {matrix.Name} with gap costs -f {options.GapOpen} -g {options.GapExtend}: the program prints 0.000 / 0.000 / 0.000 and scores with uninitialised memory (undefined behaviour, refused).");
        return AltschulGishStat(p.Lambda, p.K, p.H, n0);
    }

    internal static Stat AltschulGishStat(double lambda, double k, double h, int n0) => new()
    {
        Branch = StatisticsBranch.AltschulGish,
        Lambda = lambda,
        K = k,
        H = h,
        ANo = n0,
        ANof = Math.Log(k * n0) / h,
        Text = "Altschul/Gish params: n0: " + n0.ToString(CultureInfo.InvariantCulture) + " Lambda: " + CFormatF(lambda, 3).PadLeft(5) + " K: " + CFormatF(k, 3).PadLeft(5)
            + " H: " + CFormatF(h, 3).PadLeft(5),
    };

    // calc_thresh for one library length: the high-score threshold of the unscaled statistics and the z-trim limit (shuffled scores: every comparison counts, so tot_scores / (nstats s_cnt) = 1 / k)
    private static (int MaxHighScore, double ZsTrim) CalcThresh(int nstats, int n0, double aveN1, Setup s)
    {
        var kar = s.UngappedKarlin();
        double k = kar.K;
        if (k < 1.0e-50)
            k = 0.02;
        double tmp = 0.01 / (nstats * k * n0 * aveN1);
        tmp = -Math.Log(tmp) / (kar.Lambda * s.LFact);
        int maxHscore = CInt(tmp + 0.5);
        // z = tot_scores / (nstats * s_cnt) with tot_scores = s_cnt = nstats + 1 (every shuffle plus the unshuffled pair is counted)
        double z = (double)(nstats + 1) / (nstats * (double)(nstats + 1));
        z = (Math.Log(z) + EulerG) / -PiSqrt6;
        return (maxHscore, z < 3.0 ? -1.0 : 10.0 * z + 50.0);
    }

    // proc_hist_n with do_trim = 0
    private static Stat ProcHistN(Entry[] e, int n0, string label, Setup s)
    {
        int nstats = e.Length;
        double ave = 0;
        foreach (var x in e)
            ave += x.N1;
        ave /= nstats;
        var (maxHscore, zsTrim) = CalcThresh(nstats, n0, ave, s);

        double sScore = 0, s2Score = 0, mean, variance;
        int j = 0;
        for (int i = 0; i < nstats; i++)
        {
            if (e[i].Score <= maxHscore)
            {
                sScore += e[i].Score;
                j++;
            }
            else
            {
                e[i].N1 = -e[i].N1;
            }
        }

        var st = new Stat { Branch = StatisticsBranch.UnscaledNormal };
        if (j > 1)
        {
            st.Mu = mean = sScore / j;
            for (int i = 0; i < nstats; i++)
            {
                if (e[i].N1 < 0)
                    continue;
                double ssd = e[i].Score - mean;
                s2Score += ssd * ssd;
            }

            variance = st.MeanVar = s2Score / (j - 1);
            st.MeanVarSqrt = Math.Sqrt(variance);
        }
        else
        {
            st.Mu = 50.0;
            st.MeanVar = 10.0;
            st.MeanVarSqrt = Math.Sqrt(10.0);
        }

        if (st.MeanVar < 0.01)
            return s.AltschulGish(n0);

        // the trimming loop runs although do_trim is 0 (no_trim is set only when do_trim and zstrim < 0)
        int nit = 5, nTrimmed = 0;
        while (nit-- > 0)
        {
            double tScore = 0;
            int tj = 0;
            for (int i = 0; i < nstats; i++)
            {
                if (e[i].N1 < 0)
                    continue;
                double ssd = 50.0 + ((e[i].Score - st.Mu) / st.MeanVarSqrt) * 10.0;
                if (ssd > zsTrim || ssd < 20.0)
                {
                    tScore += e[i].Score;
                    tj++;
                    nTrimmed++;
                    e[i].N1 = -e[i].N1;
                }
            }

            if (j - tj > 1)
            {
                mean = st.Mu = (sScore - tScore) / (j - tj);
                s2Score = 0.0;
                for (int i = 0; i < nstats; i++)
                {
                    if (e[i].N1 > 0 && e[i].Score <= maxHscore)
                    {
                        double ssd = e[i].Score - mean;
                        s2Score += ssd * ssd;
                    }
                }

                variance = st.MeanVar = s2Score / (j - 1);
                st.MeanVarSqrt = Math.Sqrt(variance);
            }
            else
            {
                st.Mu = 50.0;
                st.MeanVar = 10.0;
                st.MeanVarSqrt = Math.Sqrt(10.0);
            }

            if (st.MeanVar < 0.01)
                st.MeanVar = st.Mu > 1.0 ? st.Mu : 1.0;
            if (nTrimmed < LHistC)
                break;
        }

        st.Lambda = PiSqrt6 / Math.Sqrt(st.MeanVarSqrt);
        st.Text = label + " Unscaled statistics: mu= " + CFormatF(st.Mu, 4).PadLeft(6) + "  var=" + CFormatF(st.MeanVar, 4).PadLeft(6) + "; Lambda= " + CFormatF(st.Lambda, 4).PadLeft(6);
        return st;
    }

    // st_sort: the shell sort of the program (the order of equal scores is its own)
    private static void StSort(Entry[] v, int n)
    {
        int gap = 1;
        while (gap < n / 3)
            gap = 3 * gap + 1;

        for (; gap > 0; gap = (gap - 1) / 3)
        {
            for (int i = gap; i < n; i++)
            {
                for (int j = i - gap; j >= 0; j -= gap)
                {
                    if (v[j].Score <= v[j + gap].Score)
                        break;
                    (v[j], v[j + gap]) = (v[j + gap], v[j]);
                }
            }
        }
    }

    // scaleswn.c mle_cen: Newton iteration on the first and second derivative of the (censored) log-likelihood; false = the program returns -1 (proc_hist_n follows)
    private static bool MleCen(Entry[] sptr, int n, int m, double fc, out double lambdaOut, out double kOut)
    {
        lambdaOut = kOut = 0;
        int nf = (int)((fc / 2.0) * n);
        int start = nf, stop = n - nf;
        StSort(sptr, n);
        double sumS = 0, sum2S = 0;
        for (int i = start; i < stop; i++)
            sumS += sptr[i].Score;
        double dtmp = stop - start;
        for (int i = start; i < stop; i++)
            sum2S += sptr[i].Score * sptr[i].Score;
        double varS = sum2S / (dtmp - 1.0);
        double sumlenL = 0, sumlenH = 0;
        for (int i = 0; i < start; i++)
            sumlenL += sptr[i].N1;
        for (int i = stop; i < n; i++)
            sumlenH += sptr[i].N1;
        double cenL, cenH;
        if (nf > 0)
        {
            cenL = sptr[start].Score;
            cenH = sptr[stop].Score;
        }
        else
        {
            cenL = sptr[start].Score / 2.0;
            cenH = sptr[start].Score * 2.0;
        }

        if (cenL >= cenH)
            return false;
        double lambda = PiSqrt6 / Math.Sqrt(varS);
        if (lambda > 1.0)
            lambda = 0.2;
        int nit = 0;
        double old;
        do
        {
            double s1 = 0, s2 = 0, s3 = 0;
            for (int i = start; i < stop; i++)
            {
                double s = sptr[i].Score, l = sptr[i].N1;
                double es = Math.Exp(-lambda * s);
                s2 += l * es;
                s1 += l * s * es;
                s3 += l * s * s * es;
            }

            double d1sum1 = 0, d1sum2 = 0, sumScores = 0;
            for (int i = start; i < stop; i++)
            {
                double s = sptr[i].Score, l = sptr[i].N1;
                double es = Math.Exp(-lambda * s);
                sumScores += s;
                d1sum2 += l * es;
                d1sum1 += s * l * es;
            }

            d1sum1 += sumlenL * cenL * Math.Exp(-lambda * cenL) - sumlenH * cenH * Math.Exp(-lambda * cenH);
            d1sum2 += sumlenL * Math.Exp(-lambda * cenL) - sumlenH * Math.Exp(-lambda * cenH);
            double deriv = (1.0 / lambda) - (sumScores / (stop - start)) + (d1sum1 / d1sum2);

            s1 += sumlenL * cenL * Math.Exp(-lambda * cenL) - sumlenH * cenH * Math.Exp(-lambda * cenH);
            s2 += sumlenL * Math.Exp(-lambda * cenL) - sumlenH * Math.Exp(-lambda * cenH);
            s3 += sumlenL * cenL * cenL * Math.Exp(-lambda * cenL) - sumlenH * cenH * cenH * Math.Exp(-lambda * cenH);
            double deriv2 = ((s1 * s1) / (s2 * s2)) - (s3 / s2) - (1.0 / (lambda * lambda));
            old = lambda;
            lambda = lambda - deriv / deriv2 > 0.0 ? lambda - deriv / deriv2 : lambda / 2.0;
            nit++;
        }
        while (Math.Abs((lambda - old) / lambda) > Tiny && nit < MaxIterations);
        if (nit >= MaxIterations)
            return false;
        double sum = 0;
        for (int i = start; i < stop; i++)
            sum += (double)sptr[i].N1 * Math.Exp(-lambda * sptr[i].Score);
        lambdaOut = lambda;
        kOut = n / (m * (sum + sumlenL * Math.Exp(-lambda * cenL) - sumlenH * Math.Exp(-lambda * cenH)));
        return true;
    }

    // find_z of the branch, zs_to_bit, zs_to_E
    private static Estimate Finish(Stat st, int score, int n0, int n1, int shuffles, (double Comp, double H)? composition = null, bool reverse = false, bool secondStatistics = false)
    {
        double zs;
        switch (st.Branch)
        {
            case StatisticsBranch.MaximumLikelihood:
            {
                double a = n0, b = n1;
                double z = st.Lambda * score - Math.Log(st.K * b * a);
                z = (-z + EulerG) / -PiSqrt6;
                zs = 50.0 + z * 10.0;
                break;
            }

            case StatisticsBranch.AltschulGish:
            {
                double a1 = n1;
                double a1f = Math.Log(a1) / st.H;
                double mp = st.ANo - st.ANof - a1f;
                double np = a1 - st.ANof - a1f;
                if (np < 1.0)
                    np = 1.0;
                if (mp < 1.0)
                    mp = 1.0;
                double z = st.Lambda * score - Math.Log(st.K * np * mp);
                z = (-z + EulerG) / -PiSqrt6;
                zs = 50.0 + z * 10.0;
                break;
            }

            case StatisticsBranch.MaximumLikelihoodComposition:
            {
                // find_ze2: the composition of the hit, or the average one when the program's Karlin routine failed for it
                double comp = composition is { } c && c.Comp > 0.0 ? c.Comp : st.AveComp;
                double mp = n0, np = n1;
                if (np < 1.0)
                    np = 1.0;
                if (mp < 1.0)
                    mp = 1.0;
                double z = (-(st.A0 + st.A1 * comp + st.A2 * comp * Math.Log(np * mp)) + score) / (st.B1 * comp);
                z = -z + EulerG;
                z /= -PiSqrt6;
                zs = 50.0 + z * 10.0;
                break;
            }

            default:
            {
                double z = (score - st.Mu) / st.MeanVarSqrt;
                zs = 50.0 + z * 10.0;
                break;
            }
        }

        double zz = (zs - 50.0) / 10.0;
        double bit = (PiSqrt6 * zz + EulerG + Math.Log((double)n0 * n1)) / Math.Log(2.0);
        double e;
        if (zz > 400.0)
        {
            e = 0.0;
        }
        else
        {
            double ex = Math.Exp(-(zz * PiSqrt6 + EulerG));
            e = ex > .01 ? 1.0 - Math.Exp(-ex) : ex;
        }

        return new Estimate(score, n0, n1, shuffles, st.Lambda, st.Branch == StatisticsBranch.UnscaledNormal ? 0.0 : st.K, zs, bit, e, st.Branch, st.Text, composition?.Comp, composition?.H, reverse, secondStatistics);
    }

    private static int[,] ScoreTable(SubstitutionMatrix matrix)
    {
        int n = matrix.Alphabet.Length;
        var table = new int[n, n];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                decimal v = matrix.GetScore(matrix.Alphabet[i], matrix.Alphabet[j]);
                if (v != decimal.Truncate(v))
                    throw new NotSupportedException("A fractional matrix is not a FASTA matrix (integer scores).");
                table[i, j] = (int)v;
            }
        }

        return table;
    }

    private static int[] Encode(string sequence, SubstitutionMatrix matrix)
    {
        var codes = new int[sequence.Length];
        for (int i = 0; i < codes.Length; i++)
        {
            int c = matrix.Alphabet.IndexOf(sequence[i], StringComparison.Ordinal);
            if (c < 0)
                throw new ArgumentException($"Residue '{sequence[i]}' at {i} is not a symbol of matrix {matrix.Name}.");
            codes[i] = c;
        }

        return codes;
    }

    // Exact local alignment score, affine gaps: a gap of k residues costs gapOpen + k * gapExtend (ssearch36 -f -g); rolling rows
    private static int SmithWaterman(int[] q, int[] lib, int[,] table, int gapOpen, int gapExtend, int[]? hBuffer = null, int[]? fBuffer = null)
    {
        var h = hBuffer ?? new int[q.Length + 1];
        var f = fBuffer ?? new int[q.Length + 1];
        Array.Clear(h);
        Array.Fill(f, int.MinValue / 2);
        int best = 0;
        int first = gapOpen + gapExtend;
        foreach (int b in lib)
        {
            int diag = 0;          // H[i-1][j-1]
            int above = 0;         // H[i-1][j], the cell just computed
            int e = int.MinValue / 2;   // gap along the query
            for (int i = 1; i <= q.Length; i++)
            {
                int before = h[i]; // H[i][j-1], the previous library residue
                e = Math.Max(e - gapExtend, above - first);
                f[i] = Math.Max(f[i] - gapExtend, before - first);
                int cell = Math.Max(0, diag + table[q[i - 1], b]);
                cell = Math.Max(cell, Math.Max(e, f[i]));
                diag = before;
                h[i] = cell;
                above = cell;
                if (cell > best)
                    best = cell;
            }
        }

        return best;
    }

    /// <summary>C <c>printf("%.Pg")</c>: P significant digits, scientific notation below 1e-4 or from 10^P, trailing zeros removed.</summary>
    internal static string CFormatG(double value, int precision)
    {
        if (!double.IsFinite(value))
            return NonFinite(value);
        if (value == 0.0)
            return "0";
        string sci = value.ToString("E" + (precision - 1).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        int ePos = sci.IndexOf('E', StringComparison.Ordinal);
        int exp = int.Parse(sci[(ePos + 1)..], CultureInfo.InvariantCulture);
        if (exp < -4 || exp >= precision)
        {
            string mantissa = sci[..ePos];
            if (mantissa.Contains('.', StringComparison.Ordinal))
                mantissa = mantissa.TrimEnd('0').TrimEnd('.');
            return mantissa + "e" + (exp < 0 ? "-" : "+") + Math.Abs(exp).ToString("00", CultureInfo.InvariantCulture);
        }

        string fixedText = value.ToString("F" + Math.Max(0, precision - 1 - exp).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        if (fixedText.Contains('.', StringComparison.Ordinal))
            fixedText = fixedText.TrimEnd('0').TrimEnd('.');
        return fixedText;
    }

    /// <summary>C <c>printf("%.Nf")</c> including <c>inf</c>, <c>-inf</c> and the glibc <c>nan</c> / <c>-nan</c> (sign bit).</summary>
    internal static string CFormatF(double value, int decimals)
        => double.IsFinite(value) ? value.ToString("F" + decimals.ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture) : NonFinite(value);

    private static string NonFinite(double value)
    {
        if (double.IsNaN(value))
            return BitConverter.DoubleToInt64Bits(value) < 0 ? "-nan" : "nan";
        return value > 0 ? "inf" : "-inf";
    }

    // mrandom.c: minimal standard random number generator (Park and Miller 1988); my_nrand(n) = seed % n
    private sealed class ParkMiller(int seed)
    {
        private const int A = 16807, M = 2147483647, Q = 127773, R = 2836;
        private int _seed = seed;

        internal int Next(int n)
        {
            int hi = _seed / Q;
            int lo = _seed % Q;
            int test = A * lo - R * hi;
            _seed = test > 0 ? test : test + M;
            return (int)((uint)_seed % (uint)n);
        }
    }
}
