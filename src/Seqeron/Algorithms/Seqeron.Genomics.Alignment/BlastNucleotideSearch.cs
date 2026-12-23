using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Nucleotide search of the NCBI BLAST+ <c>blastn</c> default task (megablast) as run with <c>-subject</c> and
/// <c>-dust no</c>: exact words seed one-hit ungapped X-drop extensions, greedy gapped extensions (reward 1,
/// penalty −2, no gap existence cost, gap cost 2.5 per position), traceback, reevaluation, containment culling and
/// the E-value report cut-off, with E-values over the whole set of subjects (as <c>blastn -subject</c> computes them).
/// </summary>
/// <remarks>
/// Ported from the NCBI C++ Toolkit <c>algo/blast/core</c>: <c>na_ungapped.c</c>, <c>greedy_align.c</c>
/// (<c>BLAST_GreedyAlign</c>), <c>blast_gapalign.c</c> (<c>BLAST_GreedyGappedAlignment</c>, <c>s_ReduceGaps</c>,
/// <c>BlastGetStartForGappedAlignmentNucl</c>), <c>blast_traceback.c</c>, <c>blast_hits.c</c>, <c>blast_itree.c</c>
/// (containment test) and <c>blast_parameters.c</c>. Every IUPAC ambiguity code never counts as an identity and
/// scores as in <c>BlastScoreBlkNuclMatrixCreate</c> (−1 when compatible, −2 otherwise); symbols that are not IUPAC
/// codes are read as N, U as T.
/// </remarks>
public static class BlastNucleotideSearch
{
#pragma warning disable S3398 // the BLAST stage routines stay in the outer class, apart from the word index
    /// <summary>Default word size of the megablast task.</summary>
    public const int DefaultWordSize = 28;

    private const int Reward = 1;
    private const int Penalty = -2;

    // blast_options.h: BLAST_UNGAPPED_X_DROPOFF_NUCL, BLAST_GAP_TRIGGER_NUCL, BLAST_GAP_X_DROPOFF_GREEDY,
    // BLAST_GAP_X_DROPOFF_FINAL_NUCL (bits); SetMBHitSavingOptionsDefaults: min_diag_separation 6.
    private const double UngappedXDropBits = 20.0;
    private const double GapXDropBits = 25.0;
    private const double FinalGapXDropBits = 100.0;
    private const int MinDiagonalSeparation = 6;

    // blast_stat.c: ungapped blastn block of reward 1 / penalty −2 (independent of the query composition, because
    // the subject composition is the standard uniform one).
    private const double UngappedLambda = 1.33;

    /// <summary>Options of a search; the defaults are those of <c>blastn</c>.</summary>
    public sealed record Options
    {
        /// <summary><c>-evalue</c>: largest reported E-value (default 10).</summary>
        public double MaxEValue { get; init; } = 10;

        /// <summary><c>-perc_identity</c>: alignments below this percent identity are dropped before the
        /// containment culling (default 0).</summary>
        public double PercentIdentity { get; init; }

        /// <summary>
        /// Soft-masked query intervals (0-based, half-open, on the given query), as the query filter of <c>blastn</c>
        /// (<c>-dust</c> with <c>-soft_masking true</c>) produces them: no seed word may overlap a masked base, while
        /// the extensions run over the unmasked sequence. Null or empty (default, <c>-dust no</c>): no mask.
        /// </summary>
        public IReadOnlyList<(int Start, int End)>? QueryMask { get; init; }
    }

    /// <summary>One alignment. Positions are 0-based inclusive, the query ones on the given (forward) query.</summary>
    /// <param name="SubjectIndex">Index of the subject in the database.</param>
    /// <param name="IsReverseStrand">True when the subject aligns to the reverse complement of the query.</param>
    public sealed record Hit(
        int SubjectIndex,
        bool IsReverseStrand,
        int Score,
        double BitScore,
        double EValue,
        int QueryStart,
        int QueryEnd,
        int SubjectStart,
        int SubjectEnd,
        int Identities,
        int Gaps,
        int Columns)
    {
        /// <summary>The query row of the alignment (gaps '-') on the forward query, as BLAST+ writes
        /// <c>Hsp_qseq</c>.</summary>
        public string AlignedQuery { get; init; } = string.Empty;

        /// <summary>The subject row (gaps '-') in the query's orientation: reverse-complemented for a reverse-strand
        /// hit, as BLAST+ writes <c>Hsp_hseq</c>.</summary>
        public string AlignedSubject { get; init; } = string.Empty;
    }

    /// <summary>Subjects indexed by their words.</summary>
    public sealed class Database
    {
        private readonly byte[][] _subjects;
        private readonly Dictionary<string, List<(int Subject, int Position)>> _words = new(StringComparer.Ordinal);
        private readonly int _wordSize;

        /// <summary>Indexes <paramref name="subjects"/> for word size <paramref name="wordSize"/> (≥ 1).</summary>
        public Database(IReadOnlyList<string> subjects, int wordSize = DefaultWordSize)
        {
            ArgumentNullException.ThrowIfNull(subjects);
            if (wordSize < 1)
                throw new ArgumentOutOfRangeException(nameof(wordSize), wordSize, "Word size must be positive.");
            _wordSize = wordSize;
            _subjects = new byte[subjects.Count][];
            var lookup = _words.GetAlternateLookup<ReadOnlySpan<char>>();
            for (int s = 0; s < subjects.Count; s++)
            {
                if (subjects[s] is null)
                    throw new ArgumentNullException(nameof(subjects), "Subjects must not be null.");
                _subjects[s] = Encode(subjects[s]);
                string text = Normalize(_subjects[s]);
                for (int i = 0; i + wordSize <= text.Length; i++)
                {
                    ReadOnlySpan<char> word = text.AsSpan(i, wordSize);
                    if (word.Contains('N'))
                        continue;
                    if (!lookup.TryGetValue(word, out var list))
                        lookup[word] = list = new List<(int, int)>();
                    list.Add((s, i));
                }
            }
        }

        /// <summary>Number of subjects.</summary>
        public int Count => _subjects.Length;

        /// <summary>
        /// All alignments of <paramref name="query"/> (both strands) with every subject, as <c>blastn</c> reports them:
        /// subjects by their best E-value, then best score, then database order; alignments of a subject by E-value,
        /// then score and position.
        /// </summary>
        public IReadOnlyList<Hit> Search(string query, Options? options = null)
        {
            ArgumentNullException.ThrowIfNull(query);
            options ??= new Options();
            if (!(options.MaxEValue > 0))
                throw new ArgumentOutOfRangeException(nameof(options), "MaxEValue must be positive.");
            if (!(options.PercentIdentity >= 0 && options.PercentIdentity <= 100))
                throw new ArgumentOutOfRangeException(nameof(options), "PercentIdentity must be in [0, 100].");
            if (query.Length == 0 || _subjects.Length == 0)
                return [];

            byte[] plus = Encode(query);
            var minus = new byte[plus.Length];
            for (int i = 0; i < plus.Length; i++)
                minus[i] = Complement(plus[plus.Length - 1 - i]);
            byte[][] strands = [plus, minus];

            // Starts of the maximal exact matches of at least the word size, by subject.
            var seeds = new SortedDictionary<int, List<(int S, int Strand, int Q)>>();
            var lookup = _words.GetAlternateLookup<ReadOnlySpan<char>>();
            for (int strand = 0; strand < 2; strand++)
            {
                byte[] q = strands[strand];
                string text = Normalize(q);
                for (int i = 0; i + _wordSize <= text.Length; i++)
                {
                    if (!lookup.TryGetValue(text.AsSpan(i, _wordSize), out var list))
                        continue;
                    foreach (var (subject, j) in list)
                    {
                        if (i > 0 && j > 0 && IsMatch(q[i - 1], _subjects[subject][j - 1]))
                            continue;
                        if (!seeds.TryGetValue(subject, out var found))
                            seeds[subject] = found = new List<(int, int, int)>();
                        found.Add((j, strand, i));
                    }
                }
            }

            bool[][]? masked = MaskByStrand(options.QueryMask, query.Length);

            Statistics parameters = Statistics.Instance;
            // The subjects form the database of the statistics (effective lengths as BLAST+ computes them for -subject).
            long total = _subjects.Sum(x => (long)x.Length);
            int adjustment = BlastStatistics.ComputeLengthAdjustment(parameters.Gapped, query.Length, Math.Max(total, 1), _subjects.Length);
            double searchSpace = (double)(query.Length - adjustment) * Math.Max(total - _subjects.Length * (long)adjustment, 1);
            var bySubject = new List<List<Hit>>();
            foreach (var (subject, found) in seeds)
            {
                found.Sort();
                var hits = SearchSubject(strands, _subjects[subject], subject, found, _wordSize, searchSpace, options, parameters, masked);
                if (hits.Count > 0)
                    bySubject.Add(hits);
            }

            return bySubject
                .OrderBy(h => h[0].EValue)
                .ThenByDescending(h => h[0].Score)
                .ThenByDescending(h => h[0].SubjectIndex)
                .SelectMany(h => h)
                .ToList();
        }
    }

    // The query mask on the plus strand and mirrored on the minus strand.
    private static bool[][]? MaskByStrand(IReadOnlyList<(int Start, int End)>? intervals, int length)
    {
        if (intervals is null || intervals.Count == 0)
            return null;
        var plus = new bool[length];
        foreach (var (start, end) in intervals)
        {
            if (start < 0 || end > length || start > end)
                throw new ArgumentOutOfRangeException(nameof(intervals), "Query mask intervals must lie in the query.");
            plus.AsSpan(start, end - start).Fill(true);
        }

        var minus = (bool[])plus.Clone();
        Array.Reverse(minus);
        return [plus, minus];
    }

    private sealed class Statistics
    {
        public static readonly Statistics Instance = new();
        public readonly BlastStatistics.Parameters Gapped =
            BlastStatistics.GetBlastnGappedParameters(new ScoringMatrix(Reward, Penalty, 0, 0));
        public readonly int UngappedXDrop = (int)Math.Ceiling(UngappedXDropBits * Math.Log(2) / UngappedLambda);
        public int GapXDrop => (int)(GapXDropBits * Math.Log(2) / Gapped.Lambda);
        public int FinalGapXDrop => Math.Max((int)(FinalGapXDropBits * Math.Log(2) / Gapped.Lambda), GapXDrop);
    }

    private sealed class Hsp
    {
        public int Strand, Score, QStart, QEnd, SStart, SEnd;   // 0-based, end exclusive, on the strand
        public int QSeed, SSeed;
        public List<(byte Op, int Length)> Script = [];
        public double EValue;
    }

    private const byte Substitution = 0, GapInSubject = 1, GapInQuery = 2;

    // The initial word hits in the order BLAST+ meets them: the subject is scanned every
    // word − lookup width + 1 bases, a hit is extended exactly to the left (at most word − lookup width bases) and
    // kept when the exact match reaches the word size (blast_nascan.c, na_ungapped.c). A long exact run therefore
    // offers several start points; the diagonal bookkeeping decides which of them are extended.
    private static IEnumerable<(int S, int Strand, int Q)> ScanHits(byte[][] strands, byte[] subject,
        List<(int S, int Strand, int Q)> runs, int wordSize, bool[][]? masked)
    {
        int width = LookupWidth(wordSize, 2L * strands[0].Length);
        int step = wordSize - width + 1;
        var hits = new List<(int Scan, int Strand, int Q, int S)>();
        foreach (var (start, strand, q) in runs)
        {
            byte[] query = strands[strand];
            int length = 0;
            while (q + length < query.Length && start + length < subject.Length
                   && IsMatch(query[q + length], subject[start + length]))
                length++;

            for (int scan = (start + step - 1) / step * step; scan + width <= start + length; scan += step)
            {
                int s = Math.Max(start, scan - (wordSize - width));
                if (masked is not null)
                {
                    // The word must be unmasked: the left extension stops at a masked base (s_IsSeedMasked).
                    bool[] mask = masked[strand];
                    int left = scan;
                    while (left > s && !mask[q + left - 1 - start])
                        left--;
                    s = left;
                    if (s + wordSize > start + length || mask.AsSpan(q + s - start, wordSize).Contains(true))
                        continue;
                }

                if (s + wordSize <= start + length)
                    hits.Add((scan, strand, q + scan - start, s));
            }
        }

        hits.Sort();
        return hits.Select(h => (h.S, h.Strand, h.Q - (h.Scan - h.S)));
    }

    // Lookup-table word width chosen by BlastChooseNaLookupTable (blast_nalookup.c) from the word size and the
    // number of query words (both strands).
    private static int LookupWidth(int wordSize, long entries)
    {
        // Rows: (entry-count limit, width); the last width applies above every limit.
        (long Limit, int Width)[] rows = wordSize switch
        {
            <= 6 => [(long.MaxValue, wordSize)],
            7 => [(250, 6), (long.MaxValue, 7)],
            8 => [(8500, 7), (long.MaxValue, 8)],
            9 => [(1250, 7), (21000, 8), (long.MaxValue, 9)],
            10 => [(1250, 7), (8500, 8), (18000, 9), (long.MaxValue, 10)],
            11 => [(12000, 8), (180000, 10), (long.MaxValue, 11)],
            12 => [(8500, 8), (18000, 9), (60000, 10), (900000, 11), (long.MaxValue, 12)],
            _ => [(8500, 8), (300000, 11), (long.MaxValue, 12)],
        };
        return Array.Find(rows, r => entries < r.Limit).Width;
    }

    private static List<Hit> SearchSubject(byte[][] strands, byte[] subject, int subjectIndex,
        List<(int S, int Strand, int Q)> seeds, int wordSize, double searchSpace, Options options, Statistics statistics,
        bool[][]? masked)
    {
        int queryLength = strands[0].Length;
        var parameters = statistics.Gapped;
        // BLAST_Cutoffs: the smallest score with E ≤ expect.
        int cutoff = Math.Max(1, (int)Math.Ceiling(Math.Log(parameters.K * searchSpace / options.MaxEValue) / parameters.Lambda));

        // Ungapped extensions, one per explored diagonal region.
        // As BLAST+ for concatenated queries up to 8000 (both strands), the diagonals share a circular array of the
        // next power of two, so a hit can be covered by an extension on an aliased diagonal (na_ungapped.c).
        int concatenated = 2 * queryLength + 1;
        int mask = concatenated > 8000 ? -1 : (int)System.Numerics.BitOperations.RoundUpToPowerOf2((uint)concatenated) - 1;
        var diagonalEnd = new Dictionary<int, int>();
        var ungapped = new List<Hsp>();
        foreach (var (s, strand, q) in ScanHits(strands, subject, seeds, wordSize, masked))
        {
            int key = (s - q - strand * (queryLength + 1)) & mask;
            if (diagonalEnd.TryGetValue(key, out int end) && s < end)
                continue;
            Hsp hsp = ExtendUngapped(strands[strand], subject, q, s, -statistics.UngappedXDrop);
            hsp.Strand = strand;
            diagonalEnd[key] = Math.Max(hsp.SEnd, s + wordSize);
            ungapped.Add(hsp);
        }

        // Preliminary gapped stage.
        var preliminary = new List<Hsp>();
        var tree = new List<Hsp>();
        foreach (var initial in ungapped.Order(Comparer<Hsp>.Create(static (a, b) =>
                 {
                     int c = b.Score.CompareTo(a.Score);
                     if (c == 0) c = a.SStart.CompareTo(b.SStart);
                     if (c == 0) c = (b.SEnd - b.SStart).CompareTo(a.SEnd - a.SStart);
                     // Initial hits carry positions in the concatenation of the two query strands.
                     if (c == 0) c = a.Strand.CompareTo(b.Strand);
                     if (c == 0) c = a.QStart.CompareTo(b.QStart);
                     return c;
                 })))
        {
            if (IsContained(tree, initial))
                continue;
            int half = (initial.QEnd - initial.QStart) / 2;
            Hsp gapped = ExtendGreedy(strands[initial.Strand], subject, initial.QStart + half, initial.SStart + half,
                statistics.GapXDrop, traceback: false);
            gapped.Strand = initial.Strand;
            if (gapped.Score >= cutoff)
            {
                preliminary.Add(gapped);
                AddToTree(tree, gapped);
            }
        }

        Purge(preliminary, cut: false);
        preliminary = preliminary.Order(ScoreOrder).ToList();
        preliminary.RemoveAll(h => Expect(h.Score, parameters, searchSpace) > options.MaxEValue);

        // Traceback stage.
        var traced = new List<Hsp>();
        tree.Clear();
        foreach (var hsp in preliminary)
        {
            if (IsContained(tree, hsp))
                continue;
            byte[] q = strands[hsp.Strand];
            AdjustGappedStart(q, subject, hsp);
            Hsp final = ExtendGreedy(q, subject, hsp.QSeed, hsp.SSeed, statistics.FinalGapXDrop, traceback: true);
            final.Strand = hsp.Strand;
            traced.Add(final);
            AddToTree(tree, final);
        }

        Purge(traced, cut: true);
        traced.RemoveAll(h => !Reevaluate(h, strands[h.Strand], subject, cutoff));
        traced.RemoveAll(h =>
        {
            var (identities, _, columns) = Count(h, strands[h.Strand], subject);
            return identities * 100.0 / columns < options.PercentIdentity;
        });
        Purge(traced, cut: false);

        var kept = new List<Hsp>();
        tree.Clear();
        foreach (var hsp in traced.Order(ScoreOrder))
        {
            if (IsContained(tree, hsp))
                continue;
            kept.Add(hsp);
            AddToTree(tree, hsp);
        }

        var hits = new List<Hit>();
        foreach (var hsp in kept)
        {
            hsp.EValue = Expect(hsp.Score, parameters, searchSpace);
            if (hsp.EValue > options.MaxEValue)
                continue;
            var (identities, gaps, columns) = Count(hsp, strands[hsp.Strand], subject);
            var (queryRow, subjectRow) = AlignedRows(hsp, strands[hsp.Strand], subject);
            hits.Add(new Hit(subjectIndex, hsp.Strand == 1, hsp.Score,
                BlastStatistics.BitScore(hsp.Score, parameters), hsp.EValue,
                hsp.Strand == 0 ? hsp.QStart : queryLength - hsp.QEnd,
                (hsp.Strand == 0 ? hsp.QEnd : queryLength - hsp.QStart) - 1,
                hsp.SStart, hsp.SEnd - 1, identities, gaps, columns)
            {
                AlignedQuery = queryRow,
                AlignedSubject = subjectRow,
            });
        }

        return hits;
    }

    private static double Expect(int score, BlastStatistics.Parameters p, double searchSpace)
        => p.K * searchSpace * Math.Exp(-p.Lambda * score);

    // blast_hits.c ScoreCompareHSPs.
    private static readonly Comparer<Hsp> ScoreOrder = Comparer<Hsp>.Create(static (a, b) =>
    {
        int c = b.Score.CompareTo(a.Score);
        if (c == 0) c = a.SStart.CompareTo(b.SStart);
        if (c == 0) c = b.SEnd.CompareTo(a.SEnd);
        if (c == 0) c = a.QStart.CompareTo(b.QStart);
        if (c == 0) c = b.QEnd.CompareTo(a.QEnd);
        return c;
    });

    // blast_itree.c BlastIntervalTreeAddHSP: of two alignments with a common start or end only the better one (higher
    // score, then shorter) stays available for containment tests.
    private static void AddToTree(List<Hsp> tree, Hsp hsp)
    {
        foreach (bool start in new[] { true, false })
        {
            for (int i = tree.Count - 1; i >= 0; i--)
            {
                Hsp other = tree[i];
                bool common = other.Strand == hsp.Strand && (start
                    ? other.QStart == hsp.QStart && other.SStart == hsp.SStart
                    : other.QEnd == hsp.QEnd && other.SEnd == hsp.SEnd);
                if (!common)
                    continue;
                if (!IsBetter(hsp, other))
                    return;
                tree.RemoveAt(i);
            }
        }

        tree.Add(hsp);
    }

    private static bool IsBetter(Hsp added, Hsp present)
    {
        if (added.Score != present.Score)
            return added.Score > present.Score;
        int queryLength = added.QEnd - added.QStart, presentQueryLength = present.QEnd - present.QStart;
        if (queryLength != presentQueryLength)
            return queryLength < presentQueryLength;
        return added.SEnd - added.SStart < present.SEnd - present.SStart;
    }

    // blast_itree.c s_HSPIsContained: both ends inside an at least as good alignment of the same strand and close to
    // its diagonal at one end.
    private static bool IsContained(List<Hsp> saved, Hsp hsp)
    {
        foreach (var t in saved)
        {
            if (t.Strand != hsp.Strand || hsp.Score > t.Score
                || t.QStart > hsp.QStart || t.QEnd < hsp.QStart || t.SStart > hsp.SStart || t.SEnd < hsp.SStart
                || t.QStart > hsp.QEnd || t.QEnd < hsp.QEnd || t.SStart > hsp.SEnd || t.SEnd < hsp.SEnd)
            {
                continue;
            }

            if (Math.Abs(t.QStart - t.SStart - (hsp.QStart - hsp.SStart)) < MinDiagonalSeparation
                || Math.Abs(t.QEnd - t.SEnd - (hsp.QEnd - hsp.SEnd)) < MinDiagonalSeparation)
            {
                return true;
            }
        }

        return false;
    }

    // Blast_HSPListPurgeHSPsWithCommonEndpoints (blastn): of the alignments sharing a start (then an end) the best one
    // stays; the others are dropped or, after traceback (cut), trimmed to the part beyond the better one.
    private static void Purge(List<Hsp> hsps, bool cut)
    {
        // As in the NCBI array, the alignments trimmed by the first pass take no part in the second one.
        var (byStartKept, byStartTrimmed) = PurgeEnds(hsps, cut, byStart: true);
        var (kept, trimmed) = PurgeEnds(byStartKept, cut, byStart: false);
        hsps.Clear();
        hsps.AddRange(kept);
        hsps.AddRange(trimmed);
        hsps.AddRange(byStartTrimmed);
    }

    private static (List<Hsp> Kept, List<Hsp> Trimmed) PurgeEnds(List<Hsp> hsps, bool cut, bool byStart)
    {
        var comparer = byStart
            ? Comparer<Hsp>.Create(static (a, b) =>
            {
                int c = a.Strand.CompareTo(b.Strand);
                if (c == 0) c = a.QStart.CompareTo(b.QStart);
                if (c == 0) c = a.SStart.CompareTo(b.SStart);
                if (c == 0) c = b.Score.CompareTo(a.Score);
                if (c == 0) c = b.QEnd.CompareTo(a.QEnd);
                if (c == 0) c = b.SEnd.CompareTo(a.SEnd);
                return c;
            })
            : Comparer<Hsp>.Create(static (a, b) =>
            {
                int c = a.Strand.CompareTo(b.Strand);
                if (c == 0) c = a.QEnd.CompareTo(b.QEnd);
                if (c == 0) c = a.SEnd.CompareTo(b.SEnd);
                if (c == 0) c = b.Score.CompareTo(a.Score);
                if (c == 0) c = b.QStart.CompareTo(a.QStart);
                if (c == 0) c = b.SStart.CompareTo(a.SStart);
                return c;
            });

        var sorted = hsps.Order(comparer).ToList();
        var survivors = new List<Hsp>(sorted.Count);
        var trimmed = new List<Hsp>();
        for (int i = 0; i < sorted.Count;)
        {
            Hsp best = sorted[i];
            survivors.Add(best);
            int j = i + 1;
            while (j < sorted.Count)
            {
                Hsp other = sorted[j];
                bool same = other.Strand == best.Strand && (byStart
                    ? other.QStart == best.QStart && other.SStart == best.SStart
                    : other.QEnd == best.QEnd && other.SEnd == best.SEnd);
                if (!same)
                    break;
                if (cut && (byStart ? other.QEnd > best.QEnd : other.QStart < best.QStart))
                {
                    CutScript(other, byStart ? best.QEnd : best.QStart, byStart ? best.SEnd : best.SStart, byStart);
                    trimmed.Add(other);
                }

                j++;
            }

            i = j;
        }

        trimmed.Reverse();
        return (survivors, trimmed);
    }

    // blast_hits.c s_CutOffGapEditScript.
    private static void CutScript(Hsp hsp, int queryCut, int subjectCut, bool cutBegin)
    {
        var script = hsp.Script;
        queryCut -= hsp.QStart;
        subjectCut -= hsp.SStart;
        int q = 0, s = 0, op = 0, index;
        bool found = false;
        index = 0;
        while (index < script.Count)
        {
            var (type, length) = script[index];
            op = 0;
            while (op < length)
            {
                if (type == Substitution)
                {
                    q++;
                    s++;
                    op++;
                }
                else
                {
                    if (type == GapInQuery)
                        s += length;
                    else
                        q += length;
                    op += length;
                }

                if (q >= queryCut && s >= subjectCut)
                {
                    found = true;
                    break;
                }
            }

            if (found)
                break;
            index++;
        }

        if (!found)
            return;

        if (cutBegin)
        {
            var rest = script.GetRange(index + 1, script.Count - index - 1);
            if (op < script[index].Length)
                rest.Insert(0, (script[index].Op, script[index].Length - op));
            hsp.Script = rest;
            hsp.QStart += q;
            hsp.SStart += s;
        }
        else
        {
            if (op < script[index].Length)
                script[index] = (script[index].Op, op);
            script.RemoveRange(index + 1, script.Count - index - 1);
            hsp.QEnd = hsp.QStart + q;
            hsp.SEnd = hsp.SStart + s;
        }
    }

    // blast_hits.c Blast_HSPReevaluateWithAmbiguitiesGapped (scores doubled for the odd reward): the best-scoring part
    // of the traceback that reaches the cut-off, extended over exact matches.
    private static bool Reevaluate(Hsp hsp, byte[] query, byte[] subject, int cutoff)
    {
        const int Factor = 2;
        const int GapExtend = (Reward - 2 * Penalty) * Factor / 2;
        var script = hsp.Script;
        if (script.Count == 0)
            return false;

        int q = hsp.QStart, s = hsp.SStart;
        int score = 0, sum = 0;
        int bestQStart = q, bestSStart = s, bestQEnd = q, bestSEnd = s;
        int bestStartIndex = 0, bestEndIndex = 0, bestEndLength = -1;
        int currentStartIndex = 0, currentQStart = q, currentSStart = s;

        for (int index = 0; index < script.Count; index++)
        {
            for (int op = 0; op < script[index].Length;)
            {
                var (type, length) = script[index];
                if (type == Substitution)
                {
                    sum += Factor * Score(query[q], subject[s]);
                    q++;
                    s++;
                    op++;
                }
                else
                {
                    sum -= GapExtend * length;
                    if (type == GapInQuery)
                        s += length;
                    else
                        q += length;
                    op += length;
                }

                if (sum < 0)
                {
                    if (op < length)
                    {
                        script[index] = (type, length - op);
                        currentStartIndex = index;
                        op = 0;
                    }
                    else
                    {
                        currentStartIndex = index + 1;
                    }

                    sum = 0;
                    currentQStart = q;
                    currentSStart = s;
                    if (score < cutoff)
                    {
                        bestQStart = q;
                        bestSStart = s;
                        score = 0;
                        bestStartIndex = currentStartIndex;
                        bestEndIndex = currentStartIndex;
                    }
                }
                else if (sum > score)
                {
                    score = sum;
                    bestQStart = currentQStart;
                    bestSStart = currentSStart;
                    bestQEnd = q;
                    bestSEnd = s;
                    bestStartIndex = currentStartIndex;
                    bestEndIndex = index;
                    bestEndLength = op;
                }
            }
        }

        score /= Factor;
        if (bestEndLength < 0 || bestStartIndex >= script.Count || bestEndIndex >= script.Count)
            return false;

        int i = bestQStart, j = bestSStart, extension = 0;
        while (i > 0 && j > 0 && IsMatch(query[--i], subject[--j]))
            extension++;
        bestQStart -= extension;
        bestSStart -= extension;
        script[bestStartIndex] = (script[bestStartIndex].Op, script[bestStartIndex].Length + extension);
        if (bestEndIndex == bestStartIndex)
            bestEndLength += extension;
        score += extension * Reward;

        i = bestQEnd;
        j = bestSEnd;
        extension = 0;
        while (i < query.Length && j < subject.Length && IsMatch(query[i++], subject[j++]))
            extension++;
        bestQEnd += extension;
        bestSEnd += extension;
        bestEndLength += extension;
        score += extension * Reward;

        hsp.Score = score;
        if (score < cutoff)
            return false;

        hsp.QStart = bestQStart;
        hsp.QEnd = bestQEnd;
        hsp.SStart = bestSStart;
        hsp.SEnd = bestSEnd;
        var part = script.GetRange(bestStartIndex, bestEndIndex - bestStartIndex + 1);
        part[^1] = (part[^1].Op, bestEndLength);
        hsp.Script = part;
        return true;
    }

    private static (int Identities, int Gaps, int Columns) Count(Hsp hsp, byte[] query, byte[] subject)
    {
        int q = hsp.QStart, s = hsp.SStart, identities = 0, gaps = 0, columns = 0;
        foreach (var (type, length) in hsp.Script)
        {
            columns += length;
            if (type == Substitution)
            {
                for (int k = 0; k < length; k++, q++, s++)
                {
                    if (IsMatch(query[q], subject[s]))
                        identities++;
                }
            }
            else
            {
                gaps += length;
                if (type == GapInQuery)
                    s += length;
                else
                    q += length;
            }
        }

        return (identities, gaps, columns);
    }

    // The two alignment rows; for a reverse-strand alignment both are reverse-complemented (forward query).
    private static (string Query, string Subject) AlignedRows(Hsp hsp, byte[] query, byte[] subject)
    {
        const string Iupac = "-ACMGRSVTWYHKDBN"; // indexed by the A=1, C=2, G=4, T=8 bit set
        var queryRow = new List<byte>();
        var subjectRow = new List<byte>();
        int q = hsp.QStart, s = hsp.SStart;
        foreach (var (type, length) in hsp.Script)
        {
            for (int k = 0; k < length; k++)
            {
                queryRow.Add(type == GapInQuery ? (byte)0 : query[q++]);
                subjectRow.Add(type == GapInSubject ? (byte)0 : subject[s++]);
            }
        }

        string Text(List<byte> row)
        {
            if (hsp.Strand == 1)
            {
                row.Reverse();
                for (int i = 0; i < row.Count; i++)
                    row[i] = Complement(row[i]);
            }

            return string.Create(row.Count, row, static (span, values) =>
            {
                for (int i = 0; i < span.Length; i++)
                    span[i] = Iupac[values[i]];
            });
        }

        return (Text(queryRow), Text(subjectRow));
    }

    // na_ungapped.c s_NuclUngappedExtendExact.
    private static Hsp ExtendUngapped(byte[] query, byte[] subject, int qOffset, int sOffset, int xDrop)
    {
        int score = 0, sum = 0, begin = qOffset, end = qOffset;
        for (int q = qOffset - 1, s = sOffset - 1; q >= 0 && s >= 0; q--, s--)
        {
            sum += Score(query[q], subject[s]);
            if (sum > 0)
            {
                begin = q;
                score += sum;
                sum = 0;
            }
            else if (sum < xDrop)
            {
                break;
            }
        }

        sum = 0;
        int current = xDrop;
        for (int q = qOffset, s = sOffset; q < query.Length && s < subject.Length; q++, s++)
        {
            sum += Score(query[q], subject[s]);
            if (sum > 0)
            {
                end = q + 1;
                score += sum;
                current = -score > xDrop ? -score : xDrop;
                sum = 0;
            }
            else if (sum < current)
            {
                break;
            }
        }

        int sStart = sOffset - (qOffset - begin);
        return new Hsp { Score = score, QStart = begin, QEnd = end, SStart = sStart, SEnd = sStart + end - begin };
    }

    // blast_gapalign.c BlastGetStartForGappedAlignmentNucl: keep the estimated start when it lies in an exact run of
    // more than 10, else move it to the middle of a long (or the longest) run of the preliminary alignment.
    private static void AdjustGappedStart(byte[] query, byte[] subject, Hsp hsp)
    {
        int maxIdentityRun = 10;
        int offset = Math.Min(hsp.SSeed - hsp.SStart, hsp.QSeed - hsp.QStart);
        int score = -1;
        int q = hsp.QSeed, s = hsp.SSeed;
        while (q < hsp.QEnd && s < subject.Length && IsMatch(query[q++], subject[s++]))
        {
            if (++score > maxIdentityRun)
                return;
        }

        q = hsp.QSeed;
        s = hsp.SSeed;
        while (q >= 0 && s >= 0 && q < query.Length && s < subject.Length && IsMatch(query[q--], subject[s--]))
        {
            if (++score > maxIdentityRun)
                return;
        }

        maxIdentityRun = (int)(maxIdentityRun * 1.5);
        int qStart = hsp.QSeed - offset, sStart = hsp.SSeed - offset;
        int length = Math.Min(hsp.SEnd - sStart, hsp.QEnd - qStart);
        int maxScore = 0, maxOffset = qStart;
        score = 0;
        bool match = false, previous = false;
        int index;
        for (index = qStart; index < qStart + length; index++)
        {
            match = IsMatch(query[index], subject[index + sStart - qStart]);
            if (match != previous)
            {
                previous = match;
                if (match)
                {
                    score = 1;
                }
                else if (score > maxScore)
                {
                    maxScore = score;
                    maxOffset = index - score / 2;
                }
            }
            else if (match && ++score > maxIdentityRun)
            {
                hsp.QSeed = index - maxIdentityRun / 2;
                hsp.SSeed = hsp.QSeed + sStart - qStart;
                return;
            }
        }

        if (match && score > maxScore)
        {
            maxScore = score;
            maxOffset = index - score / 2;
        }

        if (maxScore > 0)
        {
            hsp.QSeed = maxOffset;
            hsp.SSeed = maxOffset + sStart - qStart;
        }
    }

    // blast_gapalign.c BLAST_GreedyGappedAlignment.
    private static Hsp ExtendGreedy(byte[] query, byte[] subject, int qOffset, int sOffset, int xDrop, bool traceback)
    {
        var forward = traceback ? new List<(byte Op, int Length)>() : null;
        var backward = traceback ? new List<(byte Op, int Length)>() : null;
        var right = GreedyAlign(query, qOffset, subject, sOffset, reverse: false, xDrop, forward);
        var left = GreedyAlign(query, qOffset, subject, sOffset, reverse: true, xDrop, backward);
        int distance = right.Distance + left.Distance;
        int score = (right.QueryLength + right.SubjectLength + left.QueryLength + left.SubjectLength) * Reward / 2
                    - distance * (Reward - Penalty);
        var hsp = new Hsp
        {
            Score = score,
            QStart = qOffset - left.QueryLength,
            QEnd = qOffset + right.QueryLength,
            SStart = sOffset - left.SubjectLength,
            SEnd = sOffset + right.SubjectLength,
        };

        if (traceback)
        {
            // Blast_PrelimEditBlockToGapEditScript: the left extension in traceback order, then the right one reversed.
            foreach (var (op, length) in backward!)
                Append(hsp.Script, op, length);
            for (int i = forward!.Count - 1; i >= 0; i--)
                Append(hsp.Script, forward[i].Op, forward[i].Length);
            ReduceGaps(hsp, query, subject);
            return hsp;
        }

        // Estimate of the best start point: the middle of the longest exact run inside the alignment box.
        int qRight = qOffset + right.SeedQuery, sRight = sOffset + right.SeedSubject;
        int qLeft = qOffset - left.SeedQuery, sLeft = sOffset - left.SeedSubject;
        int rightLength = 0, leftLength = 0;
        if (qRight < hsp.QEnd && sRight < hsp.SEnd)
        {
            rightLength = Math.Min(Math.Min(hsp.QEnd - qRight, hsp.SEnd - sRight), right.MatchLength) / 2;
        }
        else
        {
            qRight = qOffset;
            sRight = sOffset;
        }

        if (qLeft > hsp.QStart && sLeft > hsp.SStart)
        {
            leftLength = Math.Min(Math.Min(qLeft - hsp.QStart, sLeft - hsp.SStart), left.MatchLength) / 2;
        }
        else
        {
            qLeft = qOffset;
            sLeft = sOffset;
        }

        (hsp.QSeed, hsp.SSeed) = rightLength > leftLength
            ? (qRight + rightLength, sRight + rightLength)
            : (qLeft - leftLength, sLeft - leftLength);
        return hsp;
    }

    private static void Append(List<(byte Op, int Length)> script, byte op, int length)
    {
        if (length <= 0)
            return;
        if (script.Count > 0 && script[^1].Op == op)
            script[^1] = (op, script[^1].Length + length);
        else
            script.Add((op, length));
    }

    private readonly record struct Extension(
        int Distance, int QueryLength, int SubjectLength, int SeedQuery, int SeedSubject, int MatchLength);

    private const int Invalid = -2;

    // greedy_align.c BLAST_GreedyAlign for match 2, mismatch 4 (reward 1, penalty −2 doubled; X doubled by
    // BLAST_AffineGreedyAlign): for every distance d and diagonal k, the furthest subject offset.
    private static Extension GreedyAlign(byte[] query, int qOffset, byte[] subject, int sOffset, bool reverse,
        int xDrop, List<(byte Op, int Length)>? edits)
    {
        const int MatchCost = 2 * Reward;
        const int MismatchCost = -2 * Penalty;
        int threshold = 2 * xDrop;
        int length1 = reverse ? qOffset : query.Length - qOffset;
        int length2 = reverse ? sOffset : subject.Length - sOffset;

        int Run(int i, int j)
        {
            int start = i;
            if (reverse)
            {
                while (i < length1 && j < length2 && IsMatch(query[qOffset - 1 - i], subject[sOffset - 1 - j]))
                {
                    i++;
                    j++;
                }
            }
            else
            {
                while (i < length1 && j < length2 && IsMatch(query[qOffset + i], subject[sOffset + j]))
                {
                    i++;
                    j++;
                }
            }

            return i - start;
        }

        int first = Run(0, 0);
        if (first == length1 || first == length2)
        {
            edits?.Add((Substitution, first));
            return new Extension(0, first, first, 0, 0, first);
        }

        int xDropOffset = (threshold + MatchCost / 2) / (MatchCost + MismatchCost) + 1;
        var best = new List<int> { first * MatchCost };   // best score by distance
        var rows = new List<DiagonalRow>();
        var origin = new DiagonalRow(-2, 2);
        origin[0] = first;
        rows.Add(origin);

        int lower = -1, upper = 1;                         // diagonals, relative to the main one
        bool end1 = false, end2 = false;
        int seedQuery = 0, seedSubject = 0, longest = first;
        int bestDistance = 0, bestDiagonal = 0, align1 = first, align2 = first;

        int distance = 0;
        while (lower <= upper)
        {
            int d = ++distance;
            DiagonalRow previous = rows[d - 1];
            previous[lower - 1] = Invalid;
            previous[lower] = Invalid;
            previous[upper] = Invalid;
            previous[upper + 1] = Invalid;

            int reference = d - xDropOffset >= 0 ? best[d - xDropOffset] : 0;
            int xDropScore = reference + (MatchCost + MismatchCost) * d - threshold;
            xDropScore = (int)Math.Ceiling((double)xDropScore / (MatchCost / 2));

            int low = lower, high = upper;
            var row = new DiagonalRow(low - 2, high + 2);
            int extent = 0, extentSubject = 0, extentDiagonal = 0;
            for (int k = low; k <= high; k++)
            {
                int j = Math.Max(previous[k + 1], previous[k]) + 1;
                j = Math.Max(j, previous[k - 1]);
                int i = j + k;
                if (j < 0 || i + j < xDropScore)
                {
                    if (k == lower)
                        lower++;
                    else
                        row[k] = Invalid;
                    continue;
                }

                upper = k;
                int run = Run(i, j);
                if (run > longest)
                {
                    seedQuery = i;
                    seedSubject = j;
                    longest = run;
                }

                i += run;
                j += run;
                row[k] = j;
                if (i + j > extent)
                {
                    extent = i + j;
                    extentSubject = j;
                    extentDiagonal = k;
                }

                if (j == length2)
                {
                    lower = k + 1;
                    end2 = true;
                }

                if (i == length1)
                {
                    upper = k - 1;
                    end1 = true;
                }
            }

            rows.Add(row);
            int score = extent * (MatchCost / 2) - d * (MatchCost + MismatchCost);
            if (score >= best[d - 1])
            {
                best.Add(score);
                bestDistance = d;
                bestDiagonal = extentDiagonal;
                align2 = extentSubject;
                align1 = extentSubject + bestDiagonal;
            }
            else
            {
                best.Add(best[d - 1]);
            }

            if (lower > upper)
                continue;
            if (!end2)
                lower--;
            if (!end1)
                upper++;
        }

        if (edits is not null)
        {
            int d = bestDistance, diagonal = bestDiagonal, j = align2;
            while (d > 0)
            {
                DiagonalRow previous = rows[d - 1];
                int from, at;
                if (previous[diagonal - 1] > Math.Max(previous[diagonal], previous[diagonal + 1]))
                    (from, at) = (diagonal - 1, previous[diagonal - 1]);
                else if (previous[diagonal] > previous[diagonal + 1])
                    (from, at) = (diagonal, previous[diagonal]);
                else
                    (from, at) = (diagonal + 1, previous[diagonal + 1]);

                if (from == diagonal)
                {
                    Append(edits, Substitution, j - at);
                }
                else if (from < diagonal)
                {
                    Append(edits, Substitution, j - at);
                    Append(edits, GapInSubject, 1);
                }
                else
                {
                    Append(edits, Substitution, j - at - 1);
                    Append(edits, GapInQuery, 1);
                }

                d--;
                diagonal = from;
                j = at;
            }

            Append(edits, Substitution, rows[0][0]);
        }

        return new Extension(bestDistance, align1, align2, seedQuery, seedSubject, longest);
    }

    private sealed class DiagonalRow
    {
        private readonly int _low;
        private readonly int[] _values;

        public DiagonalRow(int low, int high)
        {
            _low = low;
            _values = new int[high - low + 1];
            Array.Fill(_values, Invalid);
        }

        public int this[int diagonal]
        {
            get => diagonal >= _low && diagonal - _low < _values.Length ? _values[diagonal - _low] : Invalid;
            set
            {
                if (diagonal >= _low && diagonal - _low < _values.Length)
                    _values[diagonal - _low] = value;
            }
        }
    }

    // blast_gapalign.c s_ReduceGaps / s_UpdateEditScript / s_RebuildEditScript: moves gaps over exact matches.
    private static void ReduceGaps(Hsp hsp, byte[] query, byte[] subject)
    {
        var ops = hsp.Script.Select(x => x.Op).ToArray();
        var num = hsp.Script.Select(x => x.Length).ToArray();
        int size = ops.Length;
        int qEnd = hsp.QEnd, sEnd = hsp.SEnd;

        int q = hsp.QStart, s = hsp.SStart;
        for (int i = 0; i < size; i++)
        {
            if (num[i] == 0)
                continue;
            if (ops[i] == Substitution)
            {
                if (num[i] >= 12)
                {
                    int before = 1;
                    if (i > 0)
                    {
                        while (q - before >= hsp.QStart && s - before >= 0 && query[q - before] == subject[s - before])
                            before++;
                    }

                    q += num[i];
                    s += num[i];
                    int after = 0;
                    if (i < size - 1)
                    {
                        while (q + 1 < qEnd && s + 1 < sEnd && query[q++] == subject[s++])
                            after++;
                    }

                    if (before > 1 || after > 0)
                        UpdateScript(ops, num, size, i, before - 1, after);
                    q--;
                    s--;
                }
                else
                {
                    q += num[i];
                    s += num[i];
                }
            }
            else if (ops[i] == GapInSubject)
            {
                q += num[i];
            }
            else
            {
                s += num[i];
            }
        }

        size = Rebuild(ops, num, size);

        q = hsp.QStart;
        s = hsp.SStart;
        for (int i = 0; i < size; i++)
        {
            if (ops[i] == Substitution)
            {
                q += num[i];
                s += num[i];
                continue;
            }

            if (i > 1 && ops[i] != ops[i - 2] && num[i - 2] > 0)
            {
                int d = num[i] + num[i - 1] + num[i - 2];
                if (d == 3)
                {
                    num[i - 2] = 0;
                    num[i - 1] = 2;
                    num[i] = 0;
                    if (ops[i] == GapInSubject)
                        q++;
                    else
                        s++;
                }
                else if (d < 12)
                {
                    int matchesBefore = 0, matchesAfter = 0;
                    d = Math.Min(num[i], num[i - 2]);
                    q -= num[i - 1];
                    s -= num[i - 1];
                    int q1 = q, s1 = s;
                    if (ops[i] == GapInSubject)
                        s -= d;
                    else
                        q -= d;
                    for (int j = 0; j < num[i - 1]; j++, q1++, s1++, q++, s++)
                    {
                        if (query[q1] == subject[s1])
                            matchesBefore++;
                        if (query[q] == subject[s])
                            matchesAfter++;
                    }

                    for (int j = 0; j < d; j++, q++, s++)
                    {
                        if (query[q] == subject[s])
                            matchesAfter++;
                    }

                    if (matchesAfter >= matchesBefore - d)
                    {
                        num[i - 2] -= d;
                        num[i - 1] += d;
                        num[i] -= d;
                    }
                    else
                    {
                        q = q1;
                        s = s1;
                    }
                }
            }

            if (ops[i] == GapInSubject)
                q += num[i];
            else
                s += num[i];
        }

        size = Rebuild(ops, num, size);
        hsp.Script = Enumerable.Range(0, size).Select(i => (ops[i], num[i])).ToList();
    }

    private static void UpdateScript(byte[] ops, int[] num, int size, int position, int before, int after)
    {
        if (before > 0)
        {
            int op = position, qd = before, sd = before;
            do
            {
                if (--op < 0)
                    return;
                if (ops[op] != GapInQuery)
                    qd -= num[op];
                if (ops[op] != GapInSubject)
                    sd -= num[op];
            }
            while (qd > 0 || sd > 0);

            num[op] = -Math.Max(qd, sd);
            ops[op++] = Substitution;
            for (; op < position - 1; op++)
                num[op] = 0;
            num[position] += before;
            qd -= sd;
            ops[position - 1] = qd > 0 ? GapInQuery : GapInSubject;
            num[position - 1] = Math.Abs(qd);
        }

        if (after > 0)
        {
            int op = position, qd = after, sd = after;
            do
            {
                if (++op >= size)
                    return;
                if (ops[op] != GapInQuery)
                    qd -= num[op];
                if (ops[op] != GapInSubject)
                    sd -= num[op];
            }
            while (qd > 0 || sd > 0);

            num[op] = -Math.Max(qd, sd);
            ops[op--] = Substitution;
            for (; op > position + 1; op--)
                num[op] = 0;
            num[position] += after;
            qd -= sd;
            ops[position + 1] = qd > 0 ? GapInQuery : GapInSubject;
            num[position + 1] = Math.Abs(qd);
        }
    }

    private static int Rebuild(byte[] ops, int[] num, int size)
    {
        int i, j = -1;
        for (i = 0; i < size; i++)
        {
            if (num[i] == 0)
                continue;
            if (j >= 0 && ops[i] == ops[j])
            {
                num[j] += num[i];
            }
            else if (j == -1 || ops[i] == Substitution || ops[j] == Substitution)
            {
                ops[++j] = ops[i];
                num[j] = num[i];
            }
            else
            {
                int d = num[j] - num[i];
                if (d > 0)
                {
                    num[j - 1] += num[i];
                    num[j] = d;
                }
                else if (d < 0)
                {
                    if (j == 0 && i - j > 0)
                    {
                        ops[j] = Substitution;
                        j++;
                    }
                    else
                    {
                        num[j - 1] += num[j];
                    }

                    num[j] = -d;
                    ops[j] = ops[i];
                }
                else
                {
                    num[j - 1] += num[j];
                    --j;
                }
            }
        }

        return j + 1;
    }

    // Residues are IUPAC base sets (A=1, C=2, G=4, T=8).
    private static bool IsMatch(byte a, byte b) => a == b && (a & (a - 1)) == 0;

    // BlastScoreBlkNuclMatrixCreate: compatible sets with an ambiguity score -1 (rounded mean), otherwise the penalty.
    private static int Score(byte a, byte b)
    {
        if (IsMatch(a, b))
            return Reward;
        return (a & b) != 0 ? -1 : Penalty;
    }

    private static byte Complement(byte v)
        => (byte)(((v & 1) << 3) | ((v & 2) << 1) | ((v & 4) >> 1) | ((v & 8) >> 3));

    private static byte[] Encode(string sequence)
    {
        var codes = new byte[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            codes[i] = SequenceCase.ToUpperAscii(sequence[i]) switch
            {
                'A' => 1,
                'C' => 2,
                'G' => 4,
                'T' or 'U' => 8,
                'R' => 5,
                'Y' => 10,
                'S' => 6,
                'W' => 9,
                'K' => 12,
                'M' => 3,
                'B' => 14,
                'D' => 13,
                'H' => 11,
                'V' => 7,
                _ => 15,
            };
        }

        return codes;
    }

    // Word text: the four bases, N for every ambiguous residue (never indexed).
    private static string Normalize(byte[] codes)
        => string.Create(codes.Length, codes, static (span, values) =>
        {
            for (int i = 0; i < span.Length; i++)
                span[i] = values[i] switch { 1 => 'A', 2 => 'C', 4 => 'G', 8 => 'T', _ => 'N' };
        });
}
