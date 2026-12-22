using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// The PRSS / ssearch36 statistics for a library of SEVERAL sequences (B09 WP114f, row R15-14e): the scan of the library (one score per sequence and frame, the best frame of every sequence gives the sample of the statistics), the
// shuffles of the best library sequence when there are fewer scores than shuffles (-k), the second estimate of -z 21 .. 26 and 31 ..., the scan shuffles of -z 11 .. 19, the scaling and the order of the scores. Ported from the
// Apache-2.0 sources of FASTA 36.3.8i: comp_lib9.c (the order of the steps), compacc2.c (save_best2, buf_do_work, buf_shuf_work, buf_shuf_seq, save_shuf, sortbeste, sortbestz, sortbesti, prhist) and scaleswn.c (scale_scores);
// see THIRD-PARTY-NOTICES.md. One library sequence is a library of one: Execute (the single-sequence procedure of WP114 .. WP114e2) runs through this engine.
public static partial class FastaShuffleStatistics
{
    private const int MaxBestHalf = 30000;   // defs.h MAX_BEST / 2: the largest number of shuffles of the second estimate
    private const int MaxStats = 60000;      // defs.h MAX_STATS: the number of scores of the statistics array, a larger library is sampled (reservoir) by the program
    private const int MaxBest = 60000;       // defs.h MAX_BEST: the number of best records kept; a full array is cut back to three quarters
    private const double DblMin = 2.2250738585072014e-308;   // DBL_MIN

    /// <summary>One library sequence: the title (the text after <c>&gt;</c>) and the residues.</summary>
    /// <param name="Name">The title line of the library entry.</param>
    /// <param name="Sequence">The residues; a sequence of 44 990 residues or more (protein) or 149 990 or more (nucleotide) is cut into overlapping pieces that are scored separately, as the program does.</param>
    public sealed record LibrarySequence(string Name, string Sequence);

    /// <summary>One entry of the scan: a library sequence or a piece of a long one (the program reads at most 45 000 / 150 000 residues at a time and continues with a 150-residue overlap).</summary>
    /// <param name="Name">The title.</param>
    /// <param name="Codes">The coded residues of the piece, the overlap included.</param>
    /// <param name="N1Tot">The length of the whole sequence the piece belongs to (what the list prints).</param>
    /// <param name="Overlap">The residues the piece shares with the previous piece (0 for a first piece, 150 for a continuation).</param>
    /// <param name="Start">The offset of the first residue of the piece in the whole sequence (the coordinates of the alignments of a long sequence).</param>
    internal sealed record Unit(string Name, int[] Codes, int N1Tot, int Overlap, int Start = 0)
    {
        /// <summary>The bytes of the chain buffer from the start of the sequence on (up to its first NUL and past it as far as the length of the sequence reaches) when the next sequence overwrote the end of this one (a library subset that starts behind the end of a sequence); null: the residues <see cref="Codes"/>.</summary>
        public int[]? Buffer { get; init; }

        /// <summary>The codes the composition counts (up to the first NUL of the string at the start of the sequence, which differs from <see cref="Codes"/> when the next sequence has overwritten the end of this one); null: <see cref="Codes"/>.</summary>
        public int[]? CountCodes { get; init; }
    }

    /// <summary>The options of <c>ssearch36</c> that act on a library of several sequences.</summary>
    public sealed record LibrarySettings
    {
        /// <summary><c>-E</c>: the E-value above which the program lists no score (default 10 for protein, 2 for nucleotide); it also decides how many best sequences are shuffled for the second estimate of <c>-z 21</c> and above.</summary>
        public double? ECut { get; init; }

        /// <summary><c>-M min-max</c>: the library sequences outside the range are not scored and not counted for the statistics (null = all); see <see cref="ParseRange"/>.</summary>
        public string? Range { get; init; }

        /// <summary><c>-Z</c>: the size of the database used for the E-values (null = the number of library sequences).</summary>
        public long? DatabaseSize { get; init; }

        /// <summary><c>-H</c>: the program prints the histogram of the Z-scores, the line of the library sequences in range and the Kolmogorov-Smirnov line (the default of the <c>ssearch36</c> of the Debian package is no histogram).</summary>
        public bool Histogram { get; init; }
    }

    /// <summary>One score of the library: a library sequence and a strand.</summary>
    /// <param name="Name">The title of the library entry.</param>
    /// <param name="Length">The length <c>n1</c> of the library sequence.</param>
    /// <param name="ReverseStrand">True for the score of the reverse complement of the query (nucleotide searches).</param>
    /// <param name="Score">The Smith-Waterman score.</param>
    /// <param name="ZScore">Z-score of the score.</param>
    /// <param name="BitScore">Bit score.</param>
    /// <param name="EValue">E-value as the program prints it (the database size of the print: <see cref="LibraryEstimate.ListEntries"/>).</param>
    /// <param name="SecondEValue">The E-value of the second estimate (<c>E2()</c>); null when the program prints no such column.</param>
    /// <param name="Composition">The <c>comp</c> of the score (<c>-z 6</c>).</param>
    /// <param name="Entropy">The <c>H</c> of the score (<c>-z 6</c>).</param>
    public sealed record LibraryHit(string Name, int Length, bool ReverseStrand, int Score, double ZScore, double BitScore, double EValue, double? SecondEValue, double? Composition, double? Entropy);

    /// <summary>The result of a library run.</summary>
    /// <param name="Block">The lines the program prints between <c>Library:</c> and <c>Algorithm:</c>: the residue counts, the histogram of the Z-scores, <c>Statistics:</c>, <c>Statistics E2:</c>, the sampled sequences and the Kolmogorov-Smirnov line.</param>
    /// <param name="Hits">Every score of the library in the order of the program (by E-value; by score without statistics); the program lists those below <see cref="ECut"/>.</param>
    /// <param name="ECut">The E-value limit of the list.</param>
    /// <param name="ListEntries">The database size of the printed E-values (<c>E(n)</c> of the list header).</param>
    /// <param name="Branch">The statistics branch of the main estimate (null: <c>-z</c> below 0, no statistics).</param>
    /// <param name="SecondBranch">The branch of the second estimate (null: no second estimate was computed).</param>
    /// <param name="StatisticsText">The text after <c>Statistics: </c>.</param>
    /// <param name="SecondStatisticsText">The text after <c>Statistics E2: </c> (null: the program prints no such line).</param>
    /// <param name="SampledFrom">Sequences the statistics were sampled from (<c>statistics sampled from N (M) to K sequences</c>: N).</param>
    /// <param name="SampledOf">M of that line (the sequences that gave a score).</param>
    /// <param name="SampledTo">K of that line (the Z-scores of the histogram in 0 to 120).</param>
    /// <param name="Listed">The number of leading <paramref name="Hits"/> with an E-value below <paramref name="ECut"/>, the ones the program lists.</param>
    public sealed record LibraryEstimate(IReadOnlyList<string> Block, IReadOnlyList<LibraryHit> Hits, double ECut, long ListEntries, StatisticsBranch? Branch, StatisticsBranch? SecondBranch,
        string StatisticsText, string? SecondStatisticsText, long SampledFrom, int SampledOf, long SampledTo, int Listed)
    {
        /// <summary>The length <c>n0</c> of the query.</summary>
        public int QueryLength { get; init; }

        /// <summary>The Lambda of the main estimate (0 without statistics).</summary>
        public double Lambda { get; init; }

        /// <summary>The K of the main estimate (0 for the unscaled branch and without statistics).</summary>
        public double K { get; init; }

        /// <summary>The text after <c>Parameters: </c> of a nucleotide run (<c>DNA matrix (5:-4), open/ext: -12/-4</c>); null for protein runs.</summary>
        public string? Parameters { get; init; }

        /// <summary>The line the program prints for a score in the alignment section: <c> s-w opt: 115  Z-score: 229.6  bits: 43.2 E(30): 5.6e-11</c> (<c>rev-comp s-w opt:</c> for the reverse strand, <c>E2():</c> and <c>comp:</c> / <c>H:</c> where the options print them).</summary>
        /// <param name="index">The index of the score in <see cref="Hits"/>.</param>
        /// <returns>The text of the line.</returns>
        public string ScoreLine(int index)
        {
            var h = Hits[index];
            string line = (h.ReverseStrand ? "rev-comp s-w opt: " : " s-w opt: ") + h.Score.ToString(CultureInfo.InvariantCulture).PadLeft(3);
            if (h.Composition is { } comp)
                line += " comp: " + CFormatF(comp, 5) + " H: " + CFormatF(h.Entropy ?? -1.0, 5);
            if (Branch is null)
                return line;
            line += "  Z-score: " + CFormatF(h.ZScore, 1).PadLeft(4) + "  bits: " + CFormatF(h.BitScore, 1) + " E(" + ListEntries.ToString(CultureInfo.InvariantCulture) + "): " + CFormatG(h.EValue, 2).PadLeft(4);
            return h.SecondEValue is { } e2 ? line + " E2(): " + CFormatG(e2, 2).PadLeft(4) : line;
        }
    }

    /// <summary>The range of library lengths of <c>-M low-high</c> as the program reads it (<c>sscanf("%d-%d")</c>): <c>-M 100-300</c>; <c>-M -300</c> and <c>-M 0-300</c> mean at most 300; a high of 0 means no limit.</summary>
    /// <param name="text">The text of the option.</param>
    /// <returns>The lowest and the highest length scored.</returns>
    public static (int Low, int High) ParseRange(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        int low = 0, high = BigNumber;
        int i = 0;
        bool Number(out int value)
        {
            int start = i;
            if (i < text.Length && (text[i] == '-' || text[i] == '+'))
                i++;
            int digits = i;
            while (i < text.Length && char.IsAsciiDigit(text[i]))
                i++;
            if (i == digits)
            {
                i = start;
                value = 0;
                return false;
            }

            value = (int)long.Parse(text[start..i], CultureInfo.InvariantCulture);
            return true;
        }

        while (i < text.Length && char.IsWhiteSpace(text[i]))
            i++;
        if (Number(out int a))
        {
            low = a;
            if (i < text.Length && text[i] == '-')
            {
                i++;
                if (Number(out int b))
                    high = b;
            }
        }

        if (low < 0)
        {
            high = -low;
            low = 0;
        }

        if (high == 0)
            high = BigNumber;
        if (low > high)
        {
            low = 0;
            high = BigNumber;
        }

        return (low, high);
    }

    internal sealed class EngineInput
    {
        public required Setup S { get; init; }
        public required IReadOnlyList<Unit> Library { get; init; }
        public required int Shuffles { get; init; }
        public required int ZFlag { get; init; }
        public int? ZFlag2 { get; init; }
        public int Window { get; init; }
        public required int WorkerSeed { get; init; }
        public required int MainSeed { get; init; }
        public int RangeLow { get; init; }
        public int RangeHigh { get; init; } = BigNumber;
        public long? DbSize { get; init; }
        public double? ECut { get; init; }
        public bool Nucleotide { get; init; }
        public bool Histogram { get; init; }
        public int MaxN { get; init; }

        /// <summary>Sequences of a library subset that the program counts in db.entries and db.length but does not score (at most one residue left, the length may be negative).</summary>
        public long ExtraDbEntries { get; init; }

        /// <summary>See <see cref="ExtraDbEntries"/>.</summary>
        public long ExtraDbLength { get; init; }

        /// <summary>The length n1 that db.length takes in turn for every sequence of the library (file order, also the sequences that are not scored); null: the lengths of the units.</summary>
        public IReadOnlyList<long>? DbLengthSteps { get; init; }
    }

    internal sealed class EngineRecord
    {
        public int Index;
        public string Name = string.Empty;
        public int Frame;
        public int Score, N1, N1Tot;
        public double Comp = -1.0, H = -1.0;
        public double Z, E;          // Z-score and E-value of scale_scores (sorting, n_sig)
        public double Z2;            // Z-score of the second estimate (0 where there is none)
    }

    internal sealed class EngineOutcome
    {
        public required List<EngineRecord> Records { get; init; }
        public Stat? Final { get; init; }
        public Stat? Second { get; init; }
        public required int ZsFlagEnd { get; init; }
        public required HistState Hist { get; init; }
        public HistState? Hist2 { get; init; }
        public required int Nstats { get; init; }
        public required int Sstats { get; init; }
        public required long DbEntries { get; init; }
        public required long DbLength { get; init; }

        /// <summary>db.carry: how often db.length (an unsigned long) went above LONG_MAX and was reduced by it.</summary>
        public int DbCarry { get; init; }
        public required long LdbEntries { get; init; }
        public required long LdbLength { get; init; }
        public required long PrintZdbSize { get; init; }
        public required double ECut { get; init; }
        public required bool Nucleotide { get; init; }
        public bool Histogram { get; init; }
        public bool Composition { get; init; }
        public required int N0 { get; init; }
        public required bool[] ReverseFrames { get; init; }
        public required (int Low, int High) RangeLimits { get; init; }
    }

    private sealed class ShuffleState(int workerSeed, int mainSeed)
    {
        public readonly ParkMiller Worker = new(workerSeed);
        public readonly ParkMiller Main = new(mainSeed);
        public bool Even;   // the static ieven of wshuffle
    }

    // the library scan, the shuffles and the statistics of comp_lib9.c for one query; frames = the compared strands of the query
    internal static EngineOutcome RunEngine(EngineInput inp)
    {
        var s = inp.S;
        int frames = s.Queries.Length;
        int n0 = s.Queries[0].Length;
        int zflag = inp.ZFlag;
        int zsflag2 = zflag % 10;
        if (inp.ZFlag2 is { } flag2)
            zsflag2 = flag2 is < 1 or > 6 ? 2 : flag2;
        if (zsflag2 == 3)
            zsflag2 = 2;
        var kernels = new Kernel[frames];
        for (int f = 0; f < frames; f++)
            kernels[f] = new Kernel(s);
        var rng = new ShuffleState(inp.WorkerSeed, inp.MainSeed);
        bool composition = zflag % 10 == 6;
        bool scanShuffle = zflag is >= 10 and < 20;

        long dbEntries = inp.ExtraDbEntries;
        ulong dbLengthU = unchecked((ulong)inp.ExtraDbLength);
        int dbCarry = 0;
        void AddLength(long n1)
        {
            // m_msp->db.length += n1 (unsigned long); a length above LONG_MAX is reduced by LONG_MAX and counted in db.carry
            dbLengthU = unchecked(dbLengthU + (ulong)n1);
            if (dbLengthU > long.MaxValue)
            {
                dbLengthU -= long.MaxValue;
                dbCarry++;
            }
        }

        foreach (var unit in inp.Library)
        {
            if (unit.Overlap == 0)
                dbEntries++;
            if (inp.DbLengthSteps is null)
                AddLength(unit.Codes.Length - unit.Overlap);
        }

        if (inp.DbLengthSteps is { } steps)
        {
            dbLengthU = 0;
            foreach (long step in steps)
                AddLength(step);
        }

        long dbLength = (long)dbLengthU;

        // ---- the scan: the reader cuts the library into chains of sequences, the worker scores the records of a chain, save_best2 keeps the best records and the scores for the statistics ----
        int units = inp.Library.Count;
        var inRangeUnit = new bool[units];
        long ldbEntries = 0, ldbLength = 0;
        int validUnits = 0;
        for (int i = 0; i < units; i++)
        {
            int n1 = inp.Library[i].Codes.Length;
            if (n1 < inp.RangeLow || n1 > inp.RangeHigh)
                continue;
            inRangeUnit[i] = true;
            ldbEntries++;
            ldbLength += n1;
            validUnits++;
        }

        // seqr_work: samp_stats_idx for every sequence read: the first MAX_STATS get the next index of the statistics array, the others a random one of the main generator (reservoir sampling) or none
        var sampledIndex = new int[units];
        int preNstats = 0;
        for (int i = 0; i < units; i++)
        {
            if (preNstats < MaxStats)
            {
                sampledIndex[i] = preNstats++;
            }
            else
            {
                int j = rng.Main.Next(++preNstats);
                sampledIndex[i] = j >= MaxStats ? -1 : j;
            }
        }

        var scoreOf = new int[units, frames];
        var compOf = new (double Comp, double H)[units, frames];
        var shuffledScore = new int[units, frames];
        var prev = new int[n0 + 1];
        var gapCol = new int[n0 + 1];
        for (int i = 0; i < units; i++)
        {
            if (!inRangeUnit[i])
                continue;
            var codes = inp.Library[i].Codes;
            for (int f = 0; f < frames; f++)
            {
                scoreOf[i, f] = kernels[f].Score(s.Queries[f], codes, prev, gapCol);
                compOf[i, f] = composition ? s.Composition(f, inp.Library[i].CountCodes ?? codes, codes.Length) : (-1.0, -1.0);
            }
        }

        // -z 10 .. 19: every library entry that has a statistics index is shuffled once per frame by the scan (the worker generator), the best shuffled score of the sequence goes to the statistics
        var shuffled = new bool[units];
        if (scanShuffle)
        {
            for (int i = 0; i < units; i++)
            {
                if (!inRangeUnit[i] || sampledIndex[i] < 0)
                    continue;
                shuffled[i] = true;
                var codes = inp.Library[i].Codes;
                var buffer = new int[codes.Length];
                for (int f = 0; f < frames; f++)
                {
                    ShuffleOnce(codes, buffer, inp.Window, rng);
                    shuffledScore[i, f] = kernels[f].Score(s.Queries[f], buffer, prev, gapCol);
                }
            }
        }

        double eCut = inp.Nucleotide ? 2.0 : 10.0;
        if (inp.ECut is > 0.0)
            eCut = inp.ECut.Value;
        long totScan = (long)validUnits * frames;
        var hist = new HistState();
        Stat? final = null;
        Stat? second = null;
        HistState? hist2 = null;
        int pstZsflag = zflag;
        int shuffMax = inp.Shuffles;
        long zdbSize = inp.DbSize ?? -1;
        bool zdbSet = inp.DbSize is not null;

        var best = new EngineRecord?[Math.Min(MaxBest, Math.Max(1, validUnits * frames))];
        int nbest = 0, nstats = 0, sstats = 0;
        double zbestcut = -float.MaxValue;
        bool statsDone = false;
        var stats = new Entry[Math.Min(MaxStats, Math.Max(1, validUnits))];
        UndefinedBehaviourException? undefined = null;
        int statsFlag = zflag > 20 ? zflag - 20 : zflag;
        double ZOf(EngineRecord rec) => final is null ? rec.Score : FindZ(final, rec.Score, rec.N1, rec.Comp);

        int scanPops = 1 + ReaderChains(inp, units).Count;   // get_rbuf calls of the scan: the first buffer and one after every chain
        foreach (var (first, count) in Chains(inp, units))
        {
            // save_best2, first loop: the records of the chain that are better than the cut-off go to the array of the best scores
            for (int i = first; i < first + count; i++)
            {
                if (!inRangeUnit[i])
                    continue;
                for (int f = 0; f < frames; f++)
                {
                    var seq = inp.Library[i];
                    double zscore = scoreOf[i, f];
                    if (statsDone && final is not null)
                        zscore = FindZ(final, scoreOf[i, f], seq.Codes.Length, compOf[i, f].Comp);
                    if (!(zscore > zbestcut))
                        continue;
                    if (nbest >= MaxBest)
                    {
                        int bestFull = nbest - MaxBest / 4;
                        SelectBestZ(best!, bestFull - 1, nbest);
                        zbestcut = best[bestFull - 1]!.Z;
                        nbest = bestFull;
                    }

                    var bbp = best[nbest++] ??= new EngineRecord();
                    bbp.Index = i;
                    bbp.Name = seq.Name;
                    bbp.Frame = f;
                    bbp.Score = scoreOf[i, f];
                    bbp.N1 = seq.Codes.Length;
                    bbp.N1Tot = seq.N1Tot;
                    bbp.Comp = compOf[i, f].Comp;
                    bbp.H = compOf[i, f].H;
                    bbp.Z = zscore;
                }
            }

            // second loop: the statistics scores (the best record of a library sequence)
            for (int i = first; i < first + count; i++)
            {
                if (!inRangeUnit[i] || (scanShuffle && !shuffled[i]))
                    continue;
                int[,] sc = scanShuffle ? shuffledScore : scoreOf;
                int bestFrame = 0;
                for (int f = 1; f < frames; f++)
                {
                    if (sc[i, f] > sc[i, bestFrame])
                        bestFrame = f;
                }

                int index = sampledIndex[i];
                if (nstats < MaxStats)
                    index = nstats++;
                int n1 = inp.Library[i].Codes.Length;
                if (statsDone && final is not null)
                    AddHistZ(FindZ(final, sc[i, bestFrame], n1, compOf[i, bestFrame].Comp), hist);
                if (index < 0)
                    continue;
                sstats++;
                stats[index] = new Entry { Score = sc[i, bestFrame], N1 = n1, Comp = compOf[i, bestFrame].Comp, H = compOf[i, bestFrame].H };
            }

            // enough scores: the statistics are estimated in the middle of the scan and the scores of the best records are recomputed
            if (!statsDone && nstats >= MaxStats && zflag >= 0)
            {
                var ctx = new HistContext { S = s, N0 = n0, ZsFlag = statsFlag, ZsFlag2 = zsflag2, Window = inp.Window, TotScores = totScan, SCnt = totScan };
                final = ProcessHistChecked(stats, nstats, ctx, hist);
                statsDone = true;
                for (int i = 0; i < nstats; i++)
                    best[i]!.Z = ZOf(best[i]!);
            }
        }

        var records = new List<EngineRecord>(nbest);
        for (int i = 0; i < nbest; i++)
            records.Add(best[i]!);
        if (nbest == 0)
            throw new NotSupportedException("No library sequence inside the -M range: the program lists no score and its statistics are not defined (refused).");

        if (zflag >= 0)
        {
            // the process_hist at the end of the scan (the histogram of a scan that estimated in the middle is kept: do_hist)
            var ctx1 = new HistContext { S = s, N0 = n0, ZsFlag = statsFlag, ZsFlag2 = zsflag2, Window = inp.Window, TotScores = totScan, SCnt = totScan };
            try
            {
                final = ProcessHist(stats, nstats, ctx1, hist, statsDone);
            }
            catch (UndefinedBehaviourException e)
            {
                undefined = e;
            }

            if (undefined is null)
            {
                foreach (var rec in records)
                    rec.Z = ZOf(rec);
            }

            // the shuffles when there are fewer scores than shuffles
            if (pstZsflag != 3 && nbest < shuffMax)
            {
                var seqLast = LastIndexSequence(inp, records, nbest);
                var kept = ShuffleScores(s, kernels, seqLast.Codes, shuffMax, inp.Window, rng, composition, scanPops, seqLast.HasNul);
                if (pstZsflag < 10)
                    pstZsflag += 10;
                if (pstZsflag > 20)
                    pstZsflag -= 10;
                long tot = (long)(shuffMax + 1) * frames;
                var ctx2 = new HistContext { S = s, N0 = n0, ZsFlag = pstZsflag, ZsFlag2 = zsflag2, Window = inp.Window, TotScores = tot, SCnt = tot };
                final = ProcessHistChecked(kept, kept.Length, ctx2, hist);
                undefined = null;
            }

            if (undefined is not null)
                throw new NotSupportedException(undefined.Message);
        }

        if (!zdbSet)
            zdbSize = ldbEntries;   // comp_lib9.c: pst.zdb_size = ldb.entries before the scores are scaled (every process_hist sets db.entries)

        // ---- scale_scores ----
        if (zflag < 0)
        {
            foreach (var rec in records)
                rec.Z = rec.Score;
            SortBestZ(records, nbest);
        }
        else
        {
            ScaleScores(records, final!, inp.Nucleotide, zdbSize, dbEntries, dbLength, dbCarry);
        }

        // ---- the second estimate ----
        long printZdb = zdbSize;
        if (zflag >= 0 && pstZsflag > 20 && nbest >= shuffMax)
        {
            int nSig = nbest;
            for (int i = 0; i < nbest; i++)
            {
                if (records[i].E > eCut)
                {
                    nSig = i;
                    break;
                }
            }

            if (nSig < 10)
                nSig = 10;
            if (nSig * 5 > shuffMax)
            {
                shuffMax = nSig * 5;
                if (shuffMax > MaxBestHalf)
                    shuffMax = MaxBestHalf;
            }

            if (nSig > nbest)
                throw new NotSupportedException("-z above 20 with at most nine scores (or -k not above the number of scores): the program shuffles the ten best entries of an array that holds fewer and reads behind its end (invalid read, segmentation fault under valgrind; refused).");
            var seq = LastIndexSequence(inp, records, nSig);
            var kept = ShuffleScores(s, kernels, seq.Codes, shuffMax, inp.Window, rng, composition, scanPops, seq.HasNul);
            long tot = (long)(shuffMax + 1) * frames;
            hist2 = new HistState();
            var ctx = new HistContext { S = s, N0 = n0, ZsFlag = pstZsflag, ZsFlag2 = zsflag2, Window = inp.Window, TotScores = tot, SCnt = tot };
            second = ProcessHistChecked(kept, kept.Length, ctx, hist2);
            if (!zdbSet)
                printZdb = dbEntries;   // process_hist of the second estimate sets ppst->zdb_size = db.entries again (after the scores were scaled)
            foreach (var rec in records)
                rec.Z2 = FindZ(second, rec.Score, rec.N1, rec.Comp);
        }

        return new EngineOutcome
        {
            Records = records,
            Final = final,
            Second = second,
            ZsFlagEnd = pstZsflag,
            Hist = hist,
            Hist2 = hist2,
            Nstats = nstats,
            Sstats = sstats,
            DbEntries = dbEntries,
            DbLength = dbLength,
            DbCarry = dbCarry,
            LdbEntries = ldbEntries,
            LdbLength = ldbLength,
            PrintZdbSize = printZdb,
            ECut = eCut,
            Nucleotide = inp.Nucleotide,
            Histogram = inp.Histogram,
            Composition = composition,
            N0 = n0,
            ReverseFrames = s.ReverseFrames,
            RangeLimits = (inp.RangeLow, inp.RangeHigh),
        };
    }

    // the statistics that decide the result: where the program reads memory that it never set, the run is refused
    private static Stat ProcessHistChecked(Entry[] sptr, int nstats, HistContext c, HistState hist)
    {
        try
        {
            return ProcessHist(sptr, nstats, c, hist);
        }
        catch (UndefinedBehaviourException e)
        {
            throw new NotSupportedException(e.Message);
        }
    }

    // buf_shuf_seq sorts the entries by sequence index (decreasing: sortbesti), counts the distinct indices from the first one on (ndiff: an index counts when it is above the previous one, so only the first, the highest, is
    // counted) and shuffles that first sequence only
    private static (int[] Codes, bool HasNul) LastIndexSequence(EngineInput inp, List<EngineRecord> records, int count)
    {
        int best = -1, index = -1;
        for (int i = 0; i < count; i++)
        {
            if (records[i].Index > index)
            {
                index = records[i].Index;
                best = i;
            }
        }

        var unit = inp.Library[records[best].Index];
        return (unit.Codes, unit.CountCodes is { } counted && counted.Length != unit.Codes.Length);   // a NUL inside the n1 bytes: the composition of a shuffle counts up to the first NUL of the shuffled string
    }

    private static void ShuffleOnce(int[] from, int[] to, int window, ShuffleState st)
    {
        from.CopyTo(to, 0);
        if (window > 0)
        {
            WindowShuffle(to, window, st.Worker, ref st.Even);
        }
        else
        {
            for (int i = to.Length; i > 0; i--)
            {
                int j = st.Worker.Next(i);
                (to[j], to[i - 1]) = (to[i - 1], to[j]);
            }
        }
    }

    // buf_shuf_work / save_shuf: shuffMax + 1 shuffles of one library sequence, one entry per frame each, scored and saved in the order of the result buffers; the reservoir keeps shuffMax of them
    private static Entry[] ShuffleScores(Setup s, Kernel[] kernels, int[] seq, int shuffMax, int window, ShuffleState st, bool composition, int scanPops, bool nulInside = false)
    {
        int frames = s.Queries.Length;
        int total = shuffMax + 1;
        var shuffled = new int[seq.Length];
        var prev = new int[s.Queries[0].Length + 1];
        var gapCol = new int[s.Queries[0].Length + 1];
        var raw = new int[total * frames];
        var shuffleComp = nulInside && composition ? new (double Comp, double H)[total] : null;
        for (int sIdx = 0; sIdx < total; sIdx++)
        {
            for (int f = 0; f < frames; f++)
            {
                ShuffleOnce(seq, shuffled, window, st);
                raw[sIdx * frames + f] = kernels[f].Score(s.Queries[f], shuffled, prev, gapCol);
                if (shuffleComp is not null && f == frames - 1)
                    shuffleComp[sIdx] = s.Composition(f, shuffled, seq.Length);
            }
        }

        // the composition of the shuffles is the library sequence's: the stats of an entry carry the comp / H of its last frame
        (double Comp, double H) ch = composition ? s.Composition(frames - 1, seq, seq.Length) : (-1.0, -1.0);
        var kept = new Entry[shuffMax];
        int kstats = 0;
        int position = 0;
        foreach (var (start, count) in BufferRanges(total * frames, Math.Min(s.BufferCapacity * frames, shuffMax / 2), scanPops))
        {
            int best = int.MinValue;
            for (int e = start; e < start + count; e++)
            {
                if (raw[e] > best)
                    best = raw[e];
                if (e % frames != frames - 1)
                    continue;
                var entry = new Entry { Score = best, N1 = seq.Length, Comp = shuffleComp is null ? ch.Comp : shuffleComp[e / frames].Comp, H = shuffleComp is null ? ch.H : shuffleComp[e / frames].H };
                if (position < shuffMax)
                {
                    kept[position] = entry;
                    kstats = position;
                }
                else
                {
                    int j = st.Main.Next(++kstats);
                    if (j < shuffMax)
                        kept[j] = entry;
                }

                position++;
                best = int.MinValue;
            }
        }

        return kept;
    }

    private static void ScaleScores(List<EngineRecord> records, Stat st, bool nucleotide, long zdbSize, long dbEntries, long dbLength, int dbCarry)
    {
        foreach (var rec in records)
        {
            rec.Z = FindZ(st, rec.Score, rec.N1, rec.Comp);
            rec.E = ZsToE(rec.Z, rec.N1, nucleotide, zdbSize, dbEntries, dbLength, dbCarry);
        }

        SortBestE(records, records.Count);
    }

    /// <summary>The number of residues of the library as the program prints it: <c>%7ld</c> of db.length, or <c>%.0f</c> of the double <c>carry * LONG_MAX + length</c> once db.length went above LONG_MAX.</summary>
    internal static string DbResidues(long length, int carry, bool padded)
    {
        if (carry == 0)
            return padded ? length.ToString(CultureInfo.InvariantCulture).PadLeft(7) : length.ToString(CultureInfo.InvariantCulture);
        double total = (double)carry * (double)long.MaxValue + (double)unchecked((ulong)length);   // db.length is unsigned: after a wrap it can be above LONG_MAX again
        return total.ToString("F0", CultureInfo.InvariantCulture);
    }

    // the library entries as the reader makes them (agetlib of nmgetlib.c, next_seqr_chain of comp_lib9.c): a sequence is read line by line into a buffer of maxn - 10 residues, whatever the lines are; when the buffer is full the
    // rest is read as a further piece that starts with the last 150 residues of the previous piece and takes at most maxn - 160 new residues. A sequence of exactly maxn - 10 (or 2 * maxn - 170 ...) residues gets a last piece of the
    // 150 overlap residues alone, because the reader cannot know that the sequence has ended.
    internal static List<Unit> SplitLibrary(IEnumerable<(string Name, int[] Codes)> sequences, bool nucleotide, int maxNOption = 0)
    {
        int maxn = EffectiveMaxN(nucleotide, maxNOption);
        const int Overlap = 150;
        var units = new List<Unit>();
        foreach (var (name, codes) in sequences)
        {
            int n = codes.Length;
            if (n < maxn - 10)
            {
                units.Add(new Unit(name, codes, n, 0));
                continue;
            }

            // -N n with n - 160 <= 0 residues for a continuation piece: the program reads nothing, never ends (-N 157 .. 160 and every -N with a long sequence behind it) or dies with a segmentation fault (-N 40 .. 60); measured
            if (maxn - Overlap - 10 <= 0)
                throw new NotSupportedException("-N " + maxn + " leaves no room for the 150-residue overlap of a library sequence that does not fit one piece: the program never ends or dies with a segmentation fault (refused).");
            int done = 0;
            bool continuation = false;
            while (true)
            {
                int limit = (continuation ? maxn - Overlap : maxn) - 10;
                int take = Math.Min(n - done, limit);
                int start = continuation ? done - Overlap : 0;
                var piece = new int[done + take - start];
                Array.Copy(codes, start, piece, 0, piece.Length);
                units.Add(new Unit(name, piece, n, continuation ? Overlap : 0, start));
                done += take;
                if (take < limit)
                    break;
                continuation = true;
            }
        }

        return units;
    }

    // reset_maxn: -N reduces the default (45000 protein, 150000 nucleotide) when it is smaller
    internal static int EffectiveMaxN(bool nucleotide, int option)
    {
        int maxn = nucleotide ? 150000 : 45000;
        return option > 0 && option < maxn ? option : maxn;
    }

    // the chains of the reader (next_sequence_p): a chain holds at most max_chain_seqs sequences (the scan buffer: 1875 protein, 625 nucleotide sequences) and ends when the next sequence might not fit in
    // the 750001 bytes of the chain buffer (aa1b_next + maxn >= aa1b_size, maxn = 45000 for protein, 150000 for nucleotide libraries); a library that ends exactly where a chain is full gets an empty chain
    private static List<(int First, int Count)> ReaderChains(EngineInput inp, int units)
    {
        int maxChain = inp.S.BufferCapacity;
        long maxn = EffectiveMaxN(inp.Nucleotide, inp.MaxN);
        const long Aa1Size = 750001;
        var chains = new List<(int, int)>();
        int first = 0, count = 0;
        long next = 0;
        for (int i = 0; i < units; i++)
        {
            if (count > 0)
                next += inp.Library[i - 1].Codes.Length + 1;
            if (count < maxChain && next + maxn < Aa1Size)
            {
                count++;
                continue;
            }

            chains.Add((first, count));
            first = i;
            count = 1;
            next = 0;
        }

        if (count > 0)
        {
            chains.Add((first, count));
            next += inp.Library[units - 1].Codes.Length + 1;
            if (count >= maxChain || next + maxn >= Aa1Size)
                chains.Add((units, 0));
        }

        return chains;
    }

    // the order in which save_best2 sees the chains (threaded scan, four buffers in a ring): chain c is processed when chain c+3 has been read; the last buffers are emptied in the order of the ring slots (c mod 4),
    // which is not the order of the chains when the number of chains (the final empty buffer included) is not a multiple of four
    private static IEnumerable<(int First, int Count)> Chains(EngineInput inp, int units)
    {
        const int Buffers = 4;
        var chains = ReaderChains(inp, units);
        int total = chains.Count;
        for (int c = 0; c <= total - Buffers; c++)
            yield return chains[c];
        var rest = new List<int>();
        for (int c = Math.Max(0, total - Buffers + 1); c < total; c++)
            rest.Add(c);
        rest.Sort((x, y) => (x % Buffers).CompareTo(y % Buffers));
        foreach (int c in rest)
            yield return chains[c];
    }

    // compacc2.c selectbestz: the partition of the best entries (Sedgewick's select on the Z-scores, decreasing); the program reads bptr[-1] when the pivot is the largest of the part
    private static void SelectBestZ(EngineRecord?[] a, int k, int n)
    {
        int l = 0, r = n - 1;
        while (r > l)
        {
            double v = a[r]!.Z;
            int i = l - 1, j = r;
            EngineRecord? tmp;
            do
            {
                do
                {
                    ++i;
                }
                while (a[i]!.Z > v);

                do
                {
                    --j;
                    if (j < 0)
                        throw new UndefinedBehaviourException("The selection of the best scores reads the entry in front of the array (the largest Z-score is the last entry of the part): invalid read in the program (refused).");
                }
                while (a[j]!.Z < v);
                tmp = a[i];
                a[i] = a[j];
                a[j] = tmp;
            }
            while (j > i);
            a[j] = a[i];
            a[i] = a[r];
            a[r] = tmp;
            if (i >= k)
                r = i - 1;
            if (i <= k)
                l = i + 1;
        }
    }

    // compacc2.c sortbestz: decreasing Z-score (the shell sort of the program: the order of equal scores is its own)
    private static void SortBestZ(List<EngineRecord> a, int n)
    {
        int[] incs = [198768, 86961, 33936, 13776, 4592, 1968, 861, 336, 112, 48, 21, 7, 3, 1];
        foreach (int gap in incs)
        {
            for (int i = gap; i < n; i++)
            {
                var tmp = a[i];
                int j = i;
                double v = tmp.Z;
                while (j >= gap && a[j - gap].Z < v)
                {
                    a[j] = a[j - gap];
                    j -= gap;
                }

                a[j] = tmp;
            }
        }
    }

    // compacc2.c sortbeste: increasing E-value, then the entries with E() = 0 by Z-score
    private static void SortBestE(List<EngineRecord> a, int n)
    {
        int[] incs = [198768, 86961, 33936, 13776, 4592, 1968, 861, 336, 112, 48, 21, 7, 3, 1];
        foreach (int gap in incs)
        {
            for (int i = gap; i < n; i++)
            {
                int j = i;
                var tmp = a[i];
                double v = tmp.E;
                while (j >= gap && a[j - gap].E > v)
                {
                    a[j] = a[j - gap];
                    j -= gap;
                }

                a[j] = tmp;
            }
        }

        int z = 0;
        while (z < n && a[z].E <= 2.0 * DblMin)
            z++;
        if (z > 1)
            SortBestZ(a, z);
    }

    // ---- the printed block ------------------------------------------------------------------------------------------------------------------------------------------------

    internal static List<string> BlockLines(EngineOutcome o, bool statistics, bool? histogram = null)
    {
        bool hist = histogram ?? o.Histogram;
        var lines = new List<string> { "  " + DbResidues(o.DbLength, o.DbCarry, true) + " residues in " + o.DbEntries.ToString(CultureInfo.InvariantCulture).PadLeft(5) + (o.DbCarry == 0 ? " sequences" : " library sequences"), string.Empty };
        string ldbLine = "  " + o.LdbLength.ToString(CultureInfo.InvariantCulture).PadLeft(7) + " residues in " + o.LdbEntries.ToString(CultureInfo.InvariantCulture).PadLeft(5) + " sequences"
            + RangeLabel(o.RangeLimits.Low, o.RangeLimits.High);
        if (!statistics)
        {
            if (hist)
                lines.Add(ldbLine);
            return lines;
        }

        double maxDev = 0.0;
        int nChiSq = 0, maxDevI = 0;
        long cumHl = 0;
        if (hist)
        {
            lines.AddRange(HistogramLines(o.Hist, o.LdbEntries, o.Nstats, out maxDev, out nChiSq, out maxDevI, out cumHl));
            lines.Add(ldbLine);
        }

        lines.AddRange(("Statistics: " + o.Hist.StatInfo).Split('\n'));
        if (o.ZsFlagEnd > 20)
            lines.AddRange((" Statistics E2: " + (o.Hist2?.StatInfo ?? string.Empty)).Split('\n'));
        long entries = o.Hist.Entries;
        lines.Add(" statistics sampled from " + (entries > o.Nstats ? o.Nstats : entries).ToString(CultureInfo.InvariantCulture) + " (" + o.Sstats.ToString(CultureInfo.InvariantCulture) + ") to "
            + entries.ToString(CultureInfo.InvariantCulture) + " sequences");
        if (hist && cumHl > 0)
            lines.Add(" Kolmogorov-Smirnov  statistic: " + CFormatF(maxDev / (float)cumHl, 4).PadLeft(6) + " (N=" + Inv(nChiSq) + ") at " + Inv(maxDevI).PadLeft(3));
        return lines;
    }

    /// <summary>The maximum deviation, the number of bins, the position and the cumulated count of the Kolmogorov-Smirnov line of prhist (the values -m 10 prints in its header whether or not the histogram is shown).</summary>
    internal static (double MaxDev, int NChiSq, int MaxDevI, long CumHl) KolmogorovSmirnov(EngineOutcome o, bool? histogram = null)
    {
        if (o.Nstats <= 20)
            return (0.0, 0, 0, 0);
        if (!(histogram ?? o.Histogram))
            return (0.0, 0, o.Hist.MinHist, 0);
        HistogramLines(o.Hist, o.LdbEntries, o.Nstats, out double maxDev, out int nChiSq, out int maxDevI, out long cumHl);
        return (maxDev, nChiSq, maxDevI, cumHl);
    }

    private static string RangeLabel(int low, int high)
    {
        if (low > 0 && high < BigNumber)
            return " (range: " + Inv(low) + "-" + Inv(high) + ")";
        if (low > 0)
            return " (range: >" + Inv(low) + ")";
        if (high < BigNumber)
            return " (range: <" + Inv(high) + ")";
        return string.Empty;
    }

    internal static LibraryEstimate ToEstimate(EngineOutcome o, int zflag)
    {
        bool statistics = zflag >= 0;
        var hits = new List<LibraryHit>(o.Records.Count);
        foreach (var rec in o.Records)
        {
            bool reverse = o.ReverseFrames[rec.Frame];
            if (!statistics)
            {
                hits.Add(new LibraryHit(rec.Name, rec.N1Tot, reverse, rec.Score, 0, 0, 0, null, null, null));
                continue;
            }

            double z = rec.Z;
            double bits = ZsToBit(z, o.N0, rec.N1);
            double? e2 = o.ZsFlagEnd > 20 ? ZsToE(rec.Z2, rec.N1, o.Nucleotide, o.PrintZdbSize, o.DbEntries, o.DbLength, o.DbCarry) : null;
            bool withComposition = o.Composition;
            double printed = ZsToE(z, rec.N1, o.Nucleotide, o.PrintZdbSize, o.DbEntries, o.DbLength, o.DbCarry);
            hits.Add(new LibraryHit(rec.Name, rec.N1Tot, reverse, rec.Score, z, bits, printed, e2, withComposition ? rec.Comp : null, withComposition ? rec.H : null));
        }

        int listed = 0;
        while (listed < o.Records.Count && o.Records[listed].E < o.ECut)
            listed++;
        return new LibraryEstimate(BlockLines(o, statistics), hits, o.ECut, o.PrintZdbSize, o.Final?.Branch, o.Second?.Branch, o.Final?.Text ?? string.Empty, o.ZsFlagEnd > 20 ? o.Hist2?.StatInfo ?? string.Empty : null,
            Math.Min(o.Hist.Entries, o.Nstats), o.Sstats, o.Hist.Entries, listed)
        {
            QueryLength = o.N0,
            Lambda = o.Final?.Lambda ?? 0.0,
            K = o.Final is { Branch: not StatisticsBranch.UnscaledNormal } f ? f.K : 0.0,
        };
    }

    /// <summary>
    /// The statistics of a library of several protein sequences as <c>ssearch36 -T 1 -q [options] query library</c> prints them: the scores of the library (the best of ...), the length regression or the censored maximum-likelihood fit
    /// of the library scores, the shuffles of the best library sequence when the library holds fewer scores than shuffles, the second estimate of <c>-z 21</c> and above, the histogram and the E-values of the list.
    /// </summary>
    /// <param name="query">Query protein.</param>
    /// <param name="library">The library sequences in file order.</param>
    /// <param name="options">Matrix, gap costs, <c>-k</c>, <c>-z</c>, <c>-v</c>.</param>
    /// <param name="settings"><c>-E</c>, <c>-M</c>, <c>-Z</c>.</param>
    /// <param name="workerSeed">Seed of the worker generator (<see cref="SeedFromMicroseconds"/>).</param>
    /// <param name="mainSeed">Seed of the main generator.</param>
    /// <returns>The block, the scored sequences in the order of the program and the branches.</returns>
    /// <exception cref="NotSupportedException">The program crashes, never ends or runs into undefined behaviour on this input, or takes a path that is not ported (refused, never approximated).</exception>
    public static LibraryEstimate RunLibrary(string query, IReadOnlyList<LibrarySequence> library, Options options, LibrarySettings? settings = null, int workerSeed = 1, int mainSeed = 1)
    {
        ArgumentNullException.ThrowIfNull(library);
        var (setup, matrix) = PrepareProtein(query, options, workerSeed, mainSeed);
        var codes = SplitLibrary(library.Select(x => (x.Name, Encode(x.Sequence.ToUpperInvariant(), matrix))), nucleotide: false);
        return RunLibrary(setup, codes, options.Shuffles, options.ZFlag, options.ZFlag2, options.Window, settings, workerSeed, mainSeed);
    }

    /// <summary>The statistics of a library of several nucleotide sequences (<c>ssearch36 -T 1 -q -n [options] query library</c>); see <see cref="RunLibrary(string, IReadOnlyList{LibrarySequence}, Options, LibrarySettings?, int, int)"/>.</summary>
    /// <param name="query">Query sequence text.</param>
    /// <param name="library">The library sequences in file order.</param>
    /// <param name="options">Scoring, gaps, strands, <c>-k</c>, <c>-z</c>, <c>-v</c>.</param>
    /// <param name="settings"><c>-E</c>, <c>-M</c>, <c>-Z</c>.</param>
    /// <param name="workerSeed">Seed of the worker generator (<see cref="SeedFromMicroseconds"/>).</param>
    /// <param name="mainSeed">Seed of the main generator.</param>
    /// <returns>The block, the scored strands of the sequences in the order of the program and the branches.</returns>
    /// <exception cref="NotSupportedException">The program crashes, never ends or runs into undefined behaviour on this input, or takes a path that is not ported (refused, never approximated).</exception>
    public static LibraryEstimate RunNucleotideLibrary(string query, IReadOnlyList<LibrarySequence> library, NucleotideOptions options, LibrarySettings? settings = null, int workerSeed = 1, int mainSeed = 1)
    {
        ArgumentNullException.ThrowIfNull(library);
        var (setup, parameters) = PrepareNucleotide(query, options, workerSeed, mainSeed);
        var codes = SplitLibrary(library.Select(x => (x.Name, FastaNucleotideScoring.Encode(x.Sequence))), nucleotide: true);
        return RunLibrary(setup, codes, options.Shuffles, options.ZFlag, options.ZFlag2, options.Window, settings, workerSeed, mainSeed) with { Parameters = parameters };
    }

    private static LibraryEstimate RunLibrary(Setup setup, List<Unit> codes, int shuffles, int zflag, int? zflag2, int window, LibrarySettings? settings, int workerSeed, int mainSeed)
    {
        if (codes.Count == 0)
            throw new ArgumentException("The library holds no sequence.", nameof(codes));
        var (low, high) = settings?.Range is { } range ? ParseRange(range) : (0, BigNumber);
        var o = RunEngine(new EngineInput
        {
            S = setup,
            Library = codes,
            Shuffles = shuffles,
            ZFlag = zflag,
            ZFlag2 = zflag2,
            Window = window,
            WorkerSeed = workerSeed,
            MainSeed = mainSeed,
            RangeLow = low,
            RangeHigh = high,
            DbSize = settings?.DatabaseSize,
            ECut = settings?.ECut,
            Nucleotide = setup.Nucleotide,
            Histogram = settings?.Histogram ?? false,
        });
        return ToEstimate(o, zflag);
    }
}
