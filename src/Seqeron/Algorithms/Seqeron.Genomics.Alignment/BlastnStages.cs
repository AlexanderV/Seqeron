using System.Numerics;

namespace Seqeron.Genomics.Alignment;

/// <summary>Score and extent of a nucleotide alignment or ungapped segment (0-based, end exclusive).</summary>
internal readonly record struct BlastnExtent(int Score, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd);

/// <summary>
/// The BLASTN stages that do not depend on the task, ported from NCBI BLAST+ <c>algo/blast/core</c> and shared by
/// <see cref="BlastNucleotideSearch"/> (megablast) and the <c>blastn</c> task of the comparative-genomics searches: the
/// packing of a database sequence, the lookup table (<c>blast_nalookup.c</c>, <c>blast_lookup.c</c>), the word finder with
/// mini-extension, word verification, diagonal bookkeeping and ungapped extension (<c>blast_nascan.c</c>,
/// <c>na_ungapped.c</c>, <c>blast_extend.c</c>), the containment tree (<c>blast_itree.c</c>) and the common-endpoint purge
/// (<c>blast_hits.c</c>). Residues are <c>blastna</c> codes (A 0, C 1, G 2, T 3, R 4 … N 14; 15 = sentinel between the
/// query strands). Scoring, cut-offs and the gapped extensions belong to the callers.
/// </summary>
internal static class BlastnStages
{
    /// <summary>The sentinel between (and around) the two query strands.</summary>
    public const byte Sentinel = 15;

    // blast_parameters.c kQueryLenForHashTable: longer query concatenations use the diagonal hash.
    private const int HashContainerQueryLength = 8000;

    // DIAGHASH_NUM_BUCKETS (blast_extend.h).
    private const int DiagHashBuckets = 512;

    // ---------------- database sequence ----------------

    /// <summary>
    /// A database sequence of IUPAC base sets (A=1, C=2, G=4, T=8) as <c>makeblastdb</c> and <c>blastn -subject</c> pack
    /// it (<c>s_Ncbi4naToNcbi2na</c>, <c>WriteDB_Ncbi4naToBinary</c>): an NCBI <c>CRandom</c> generator seeded with the
    /// sequence length gives one value per ambiguity code, in sequence order (N: value &amp; 3; other codes: the
    /// (value mod bases)-th base of the set). Returns <paramref name="sets"/> itself when it holds no ambiguity.
    /// </summary>
    public static byte[] PackSubject(byte[] sets)
    {
        byte[]? packed = null;
        NcbiRandom? random = null;
        for (int i = 0; i < sets.Length; i++)
        {
            int set = sets[i];
            int bases = BitOperations.PopCount((uint)set);
            if (bases < 2)
                continue;
            packed ??= (byte[])sets.Clone();
            random ??= new NcbiRandom((uint)sets.Length);
            uint value = random.Next();
            if (bases == 4)
            {
                packed[i] = (byte)(1 << (int)(value & 3));
                continue;
            }

            for (uint pick = value % (uint)bases; pick > 0; pick--)
                set &= set - 1; // drop the lowest base of the set
            packed[i] = (byte)(set & -set);
        }

        return packed ?? sets;
    }

    // random_gen.cpp / random_gen.hpp CRandom (lagged Fibonacci generator), seeded by SetSeed.
    private sealed class NcbiRandom
    {
        private const int StateSize = 33, StateOffset = 12;
        private readonly uint[] _state = new uint[StateSize];
        private int _rj = StateOffset, _rk = StateSize - 1;

        public NcbiRandom(uint seed)
        {
            _state[0] = seed;
            for (int i = 1; i < StateSize; i++)
                _state[i] = unchecked(1103515245u * _state[i - 1] + 12345u);
            for (int i = 0; i < 10 * StateSize; i++)
                Next();
        }

        public uint Next()
        {
            uint value = unchecked(_state[_rk] + _state[_rj--]);
            _state[_rk--] = value;
            if (_rk < 0)
                _rk = StateSize - 1;
            else if (_rj < 0)
                _rj = StateSize - 1;
            return value >> 1; // the least random bit is discarded
        }
    }

    /// <summary>A packed database sequence (2-bit codes A 0, C 1, G 2, T 3) and the word indexes of its scanned positions.</summary>
    public sealed class Subject(byte[] codes)
    {
        private readonly Dictionary<(int Width, int Step), Dictionary<int, List<int>>> _scans = [];

        public byte[] Codes { get; } = codes;

        /// <summary>The positions 0, step, 2·step, … of every word of <paramref name="width"/> letters.</summary>
        public Dictionary<int, List<int>> Scan(int width, int step)
        {
            if (_scans.TryGetValue((width, step), out var positions))
                return positions;

            positions = [];
            for (int s = 0; s + width <= Codes.Length; s += step)
            {
                int word = 0;
                for (int k = 0; k < width; k++)
                    word = (word << 2) | Codes[s + k];
                if (!positions.TryGetValue(word, out var list))
                    positions[word] = list = [];
                list.Add(s);
            }

            _scans[(width, step)] = positions;
            return positions;
        }
    }

    // ---------------- lookup table ----------------

    /// <summary>The lookup table types of <c>BlastChooseNaLookupTable</c>.</summary>
    public enum LookupType
    {
        /// <summary><c>eSmallNaLookupTable</c>: packed-query mini-extension.</summary>
        SmallNa,

        /// <summary><c>eNaLookupTable</c>: a small table whose offsets do not fit 15 bits.</summary>
        Na,

        /// <summary><c>eMBLookupTable</c>: chains newest first.</summary>
        MegaBlast,
    }

    /// <summary><c>BlastChooseNaLookupTable</c>: lookup word width and table type.</summary>
    public static (int Width, LookupType Type) ChooseLookupTable(int wordSize, long entries, int largestOffset)
    {
        (long Limit, int Width, bool Small)[] rows = wordSize switch
        {
            <= 6 => [(long.MaxValue, wordSize, true)],
            7 => [(250, 6, true), (long.MaxValue, 7, true)],
            8 => [(8500, 7, true), (long.MaxValue, 8, true)],
            9 => [(1250, 7, true), (21000, 8, true), (long.MaxValue, 9, false)],
            10 => [(1250, 7, true), (8500, 8, true), (18000, 9, false), (long.MaxValue, 10, false)],
            11 => [(12000, 8, true), (180000, 10, false), (long.MaxValue, 11, false)],
            12 => [(8500, 8, true), (18000, 9, false), (60000, 10, false), (900000, 11, false), (long.MaxValue, 12, false)],
            _ => [(8500, 8, true), (300000, 11, false), (long.MaxValue, 12, false)],
        };
        var row = Array.Find(rows, r => entries < r.Limit);
        if (!row.Small)
            return (row.Width, LookupType.MegaBlast);
        return (row.Width, entries < 32767 && largestOffset < 32768 ? LookupType.SmallNa : LookupType.Na);
    }

    /// <summary>
    /// The query of one search: both strands as one sequence (plus, sentinel, minus) and the lookup table of the words of
    /// its unmasked intervals (<c>BlastLookupIndexQueryExactMatches</c>).
    /// </summary>
    public sealed class Query
    {
        private const int Padding = 4;
        private readonly byte[] _letters;

        /// <param name="plus"><c>blastna</c> codes of the plus strand.</param>
        /// <param name="minus"><c>blastna</c> codes of the reverse complement (same length).</param>
        /// <param name="wordSize">The word size of the task.</param>
        /// <param name="mask">Half-open plus-strand intervals that are not indexed, on either strand.</param>
        /// <exception cref="ArgumentOutOfRangeException">If a mask interval does not lie in the query.</exception>
        public Query(byte[] plus, byte[] minus, int wordSize, IReadOnlyList<(int Start, int End)>? mask)
        {
            StrandLength = plus.Length;
            Length = 2 * plus.Length + 1;
            WordSize = wordSize;
            _letters = new byte[Length + 2 * Padding];
            Array.Fill(_letters, Sentinel);
            plus.CopyTo(_letters, Padding);
            minus.CopyTo(_letters, Padding + plus.Length + 1);

            var segments = UnmaskedSegments(mask, StrandLength);
            long entries = segments.Sum(x => (long)(x.To - x.From));
            (LutWidth, Type) = ChooseLookupTable(wordSize, entries, segments.Count == 0 ? 0 : segments.Max(x => x.To));
            Step = wordSize - LutWidth + 1;

            Indexed = new bool[Length];
            var words = new Dictionary<int, List<int>>();
            int keep = (1 << (2 * LutWidth)) - 1;
            foreach (var (from, to) in segments)
            {
                if (to - from + 1 < wordSize)
                    continue;
                int word = 0, run = 0;
                for (int i = from; i <= to; i++)
                {
                    int code = this[i];
                    run = code < 4 ? run + 1 : 0;
                    word = ((word << 2) | (code & 3)) & keep;
                    if (run < LutWidth)
                        continue;

                    if (!words.TryGetValue(word, out var list))
                        words[word] = list = [];
                    list.Add(i - LutWidth + 1);
                    Indexed[i - LutWidth + 1] = true;
                }
            }

            // The megablast table chains newest first (s_FillContigMBTable).
            if (Type == LookupType.MegaBlast)
            {
                foreach (var list in words.Values)
                    list.Reverse();
            }

            Words = words;
        }

        /// <summary>Length of one strand.</summary>
        public int StrandLength { get; }

        /// <summary>Length of the concatenation (both strands and the sentinel between them).</summary>
        public int Length { get; }

        public int WordSize { get; }

        public int LutWidth { get; }

        public LookupType Type { get; }

        /// <summary>The scan stride <c>word − lut + 1</c>.</summary>
        public int Step { get; }

        /// <summary>Lookup word → concatenated query offsets, in the order of the table chain.</summary>
        public Dictionary<int, List<int>> Words { get; }

        /// <summary>Query offsets whose lookup-table word is in the table.</summary>
        public bool[] Indexed { get; }

        /// <summary><c>blastna</c> code at a concatenated offset (15 = sentinel).</summary>
        public int this[int offset] => _letters[offset + Padding];

        // Query locations: the unmasked intervals (inclusive) of each strand, in concatenated offsets.
        private static List<(int From, int To)> UnmaskedSegments(IReadOnlyList<(int Start, int End)>? mask, int length)
        {
            var masked = new bool[length];
            foreach (var (start, end) in mask ?? [])
            {
                if (start < 0 || end > length || start > end)
                    throw new ArgumentOutOfRangeException(nameof(mask), "Query mask intervals must lie in the query.");
                masked.AsSpan(start, end - start).Fill(true);
            }

            var segments = new List<(int, int)>();
            for (int strand = 0; strand < 2; strand++)
            {
                int offset = strand * (length + 1), from = -1;
                for (int i = 0; i <= length; i++)
                {
                    bool open = i < length && !masked[strand == 0 ? i : length - 1 - i];
                    if (open && from < 0)
                    {
                        from = i;
                    }
                    else if (!open && from >= 0)
                    {
                        segments.Add((offset + from, offset + i - 1));
                        from = -1;
                    }
                }
            }

            return segments;
        }
    }

    // ---------------- word finder ----------------

    /// <summary>An initial hit: the word it grew from and the ungapped segment (concatenated query offsets).</summary>
    public readonly record struct InitialHit(
        int QueryOffset, int SubjectOffset, int QueryStart, int SubjectStart, int Length, int Score);

    /// <summary>
    /// Scoring of the ungapped extension: match and mismatch of the packed-byte table, the column scores
    /// (<c>blastna</c> query code × packed subject base; the sentinel row must stop an extension), the cut-off of a saved
    /// segment, the reduced cut-off that triggers the exact recomputation and the X-drop (negative).
    /// </summary>
    public readonly record struct WordScoring(
        int Match, int Mismatch, int[,] Matrix, int Cutoff, int ReducedCutoff, int XDrop);

    /// <summary>
    /// <c>BlastNaWordFinder</c>: the word hits of the scan in subject order, extended to the word size, filtered by the
    /// diagonal bookkeeping, verified and extended without gaps; sorted as <c>Blast_InitHitListSortByScore</c> sorts them.
    /// </summary>
    public static List<InitialHit> FindInitialHits(Query query, Subject subject, in WordScoring scoring)
    {
        var hits = new List<InitialHit>();
        byte[] s = subject.Codes;
        if (s.Length < query.WordSize)
            return hits;

        var positions = subject.Scan(query.LutWidth, query.Step);
        // The scan reports the hits in subject order, those of one position in the order of the table chain. A position
        // holds one word, so sorting the positions is enough (low-complexity input has far more hits than positions).
        var scanned = new List<(int Subject, List<int> Query)>();
        foreach (var (word, queryOffsets) in query.Words)
        {
            if (!positions.TryGetValue(word, out var subjectOffsets))
                continue;

            foreach (int subjectOffset in subjectOffsets)
                scanned.Add((subjectOffset, queryOffsets));
        }

        scanned.Sort(static (a, b) => a.Subject.CompareTo(b.Subject));
        IDiagonals diagonals = query.Length > HashContainerQueryLength
            ? new DiagonalHash(query.WordSize)
            : new DiagonalArray(query.Length);

        foreach (var (subjectOffset, queryOffsets) in scanned)
        foreach (int queryOffset in queryOffsets)
        {
            int q = queryOffset, t = subjectOffset;
            if (!ExtendSeed(query, s, ref q, ref t))
                continue;

            int diagonal = t - q;
            if (t < diagonals.LastHit(diagonal))
                continue;

            int hitStart = t, sEnd = t + query.WordSize;
            if (query.LutWidth != query.WordSize && !CheckWord(query, s, ref q, ref t, out sEnd))
                continue;

            var segment = ExtendUngapped(query, s, q, t, sEnd, scoring);
            if (segment.Score >= scoring.Cutoff)
            {
                hits.Add(segment);
                sEnd = segment.Length + segment.SubjectStart;
            }

            diagonals.Update(diagonal, sEnd, hitStart);
        }

        hits.Sort(static (a, b) =>
        {
            int result = b.Score.CompareTo(a.Score);
            if (result == 0)
                result = a.SubjectStart.CompareTo(b.SubjectStart);
            if (result == 0)
                result = b.Length.CompareTo(a.Length);
            return result != 0 ? result : a.QueryStart.CompareTo(b.QueryStart);
        });
        return hits;
    }

    // The exact matches around a lookup hit needed to reach the word size (s_BlastSmallNaExtend,
    // s_BlastSmallNaExtendAlignedOneByte, s_BlastNaExtend); q and t receive the start of the word. With the small table the
    // query is read packed to two bits per base (BlastCompressBlastnaSequence: an ambiguity code counts as code & 3).
    private static bool ExtendSeed(Query query, byte[] s, ref int q, ref int t)
    {
        int word = query.WordSize, lut = query.LutWidth, extendTo = word - lut;
        if (extendTo == 0)
            return true;

        int qOffset = q, sOffset = t;
        bool packed = query.Type == LookupType.SmallNa;
        int qStart = qOffset > query.StrandLength ? query.StrandLength + 1 : 0, qEnd = qStart + query.StrandLength;

        bool Same(int i, int j)
        {
            if (i < 0 || i >= query.Length)
                return false;
            int code = packed ? query[i] & 3 : query[i];
            return code == s[j];
        }

        int Left(int i, int j, int limit)
        {
            int n = 0;
            while (n < limit && Same(i - 1 - n, j - 1 - n))
                n++;
            return n;
        }

        int Right(int i, int j, int limit)
        {
            int n = 0;
            while (n < limit && Same(i + n, j + n))
                n++;
            return n;
        }

        if (packed && lut % 4 == 0 && query.Step % 4 == 0 && extendTo <= 4)
        {
            int left = sOffset > 0 && qOffset > 0 ? Math.Min(Left(qOffset, sOffset, Math.Min(4, sOffset)), Math.Min(extendTo, qOffset - qStart)) : 0;
            if (left < extendTo && qOffset + lut < query.Length)
            {
                int limit = Math.Min(4, Math.Min(s.Length - (sOffset + lut), qEnd - (qOffset + lut)));
                if (left + Right(qOffset + lut, sOffset + lut, limit) < extendTo)
                    return false;
            }

            q = qOffset - left;
            t = sOffset - left;
            return true;
        }

        if (packed)
        {
            // Left from the first multiple of 4 of the subject after the hit start, then right from there.
            int shift = 4 - sOffset % 4;
            int sAligned = sOffset + shift, qAligned = qOffset + shift;
            int left = Left(qAligned, sAligned, Math.Min(Math.Min(extendTo, sOffset), qOffset - qStart) + shift);
            int limit = Math.Min(word - left, Math.Min(s.Length - sAligned, qEnd - qAligned));
            if (left + Right(qAligned, sAligned, limit) < word)
                return false;
            q = qAligned - left;
            t = sAligned - left;
            return true;
        }

        int before = Left(qOffset, sOffset, Math.Min(extendTo, sOffset));
        if (before < extendTo
            && (sOffset + lut + extendTo - before > s.Length
                || before + Right(qOffset + lut, sOffset + lut, extendTo - before) < extendTo))
        {
            return false;
        }

        q = qOffset - before;
        t = sOffset - before;
        return true;
    }

    // s_TypeOfWord (single hit): the word must consist of indexed lookup words; its start moves right past unindexed ones and
    // the word is then extended to the right by as much.
    private static bool CheckWord(Query query, byte[] s, ref int q, ref int t, out int sEnd)
    {
        int lut = query.LutWidth;
        int qEnd = q + query.WordSize;
        sEnd = t + query.WordSize;
        int contextStart = qEnd <= query.StrandLength ? 0 : query.StrandLength + 1;
        int contextEnd = contextStart + query.StrandLength;

        if (!IsLookupWord(query, s, qEnd - lut, sEnd - lut))
            return false;

        while (!IsLookupWord(query, s, q, t))
        {
            q++;
            t++;
        }

        int extendTo = query.WordSize - (qEnd - q);
        if (extendTo > Math.Min(contextEnd - qEnd, s.Length - sEnd))
            return false;

        qEnd += extendTo;
        sEnd += extendTo;
        for (int sp = sEnd - lut, qp = qEnd - lut; sp > t; sp -= lut, qp -= lut)
        {
            if (!IsLookupWord(query, s, qp, sp))
                return false;
        }

        return true;
    }

    private static bool IsLookupWord(Query query, byte[] s, int q, int t)
    {
        if (q < 0 || q >= query.Length || !query.Indexed[q] || t < 0 || t + query.LutWidth > s.Length)
            return false;

        for (int k = 0; k < query.LutWidth; k++)
        {
            if (query[q + k] != s[t + k])
                return false;
        }

        return true;
    }

    // s_NuclUngappedExtendExact for words below 11, else s_NuclUngappedExtend: an approximate X-drop extension in groups of
    // four letters from the first 4-letter boundary of the subject; a segment reaching the reduced cut-off is recomputed
    // letter by letter.
    private static InitialHit ExtendUngapped(Query query, byte[] s, int q, int t, int sEnd, in WordScoring scoring)
    {
        if (query.WordSize < 11)
            return ExtendExact(query, s, q, t, scoring);

        int xDrop = scoring.XDrop, match = scoring.Match, mismatch = scoring.Mismatch;
        int shift = (4 - t % 4) % 4;
        int qExt = q + shift, sExt = t + shift;

        // Table score of one packed byte of the query XOR one of the subject; query codes above 3 spill bits.
        int Group(int qp, int sp)
        {
            int queryByte = ((query[qp] << 6) | (query[qp + 1] << 4) | (query[qp + 2] << 2) | query[qp + 3]) & 0xFF;
            int subjectByte = (s[sp] << 6) | (s[sp + 1] << 4) | (s[sp + 2] << 2) | s[sp + 3];
            int difference = queryByte ^ subjectByte, total = 0;
            for (int k = 0; k < 4; k++, difference >>= 2)
                total += (difference & 3) != 0 ? mismatch : match;
            return total;
        }

        int score = 0, sum = 0, start = qExt;
        for (int i = 0, qp = qExt, sp = sExt, count = Math.Min(qExt, sExt) / 4; i < count; i++)
        {
            qp -= 4;
            sp -= 4;
            sum += Group(qp, sp);
            if (sum > 0)
            {
                start = qp;
                score += sum;
                sum = 0;
            }

            if (sum < xDrop)
                break;
        }

        int end = qExt;
        sum = 0;
        for (int i = 0, qp = qExt, sp = sExt, count = Math.Min(query.Length - qExt, s.Length - sExt) / 4;
             i < count; i++, qp += 4, sp += 4)
        {
            sum += Group(qp, sp);
            if (sum > 0)
            {
                end = qp + 3;
                score += sum;
                sum = 0;
            }

            if (sum < xDrop)
                break;
        }

        if (score >= scoring.ReducedCutoff)
            return ExtendExact(query, s, q, t, scoring);

        int subjectStart = sExt - (qExt - start);
        return new InitialHit(q, t, start, subjectStart, Math.Max(sEnd - subjectStart, end - start + 1), score);
    }

    // s_NuclUngappedExtendExact, from the word start.
    private static InitialHit ExtendExact(Query query, byte[] s, int q, int t, in WordScoring scoring)
    {
        int xDrop = scoring.XDrop;
        int[,] matrix = scoring.Matrix;
        int score = 0, sum = 0;
        int begin = q, stop = q;
        for (int qp = q - 1, sp = t - 1, lowest = Math.Max(0, t - q); sp >= lowest; sp--, qp--)
        {
            sum += matrix[query[qp], s[sp]];
            if (sum > 0)
            {
                begin = qp;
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
        for (int qp = q, sp = t, limit = t + Math.Min(query.Length - q, s.Length - t); sp < limit; sp++, qp++)
        {
            sum += matrix[query[qp], s[sp]];
            if (sum > 0)
            {
                stop = qp + 1;
                score += sum;
                current = Math.Max(-score, xDrop);
                sum = 0;
            }
            else if (sum < current)
            {
                break;
            }
        }

        return new InitialHit(q, t, begin, t - (q - begin), stop - begin, score);
    }

    // ---------------- diagonal bookkeeping ----------------

    // How far each diagonal (subject − query offset) has been explored.
    private interface IDiagonals
    {
        int LastHit(int diagonal);

        void Update(int diagonal, int lastHit, int hitStart);
    }

    // BLAST_DiagTable: a ring of diagonals whose size is a power of two above the query length.
    private sealed class DiagonalArray(int queryLength) : IDiagonals
    {
        private readonly int[] _lastHit = new int[(int)BitOperations.RoundUpToPowerOf2((uint)queryLength)];

        public int LastHit(int diagonal) => _lastHit[diagonal & (_lastHit.Length - 1)];

        public void Update(int diagonal, int lastHit, int hitStart) =>
            _lastHit[diagonal & (_lastHit.Length - 1)] = lastHit;
    }

    // BLAST_DiagHash (long queries): 512 chains; a new diagonal reuses the first entry of its chain that ends less than
    // word - 1 letters beyond the current hit (the stale limit of a one-hit search).
    private sealed class DiagonalHash(int wordSize) : IDiagonals
    {
        private readonly int _staleLimit = 1 - wordSize; // window 0 + Delta (−word) + 1
        private readonly int[] _backbone = new int[DiagHashBuckets];
        private readonly List<(int Diagonal, int Level, int Next)> _chain = [default];

        // For each diagonal, its first entry from the head of its chain (the one a walk of the chain would find):
        // the chains of repetitive input hold hundreds of live diagonals and are read for every word hit.
        private readonly Dictionary<int, int> _first = [];

        private static int Bucket(int diagonal) =>
            (int)(unchecked((uint)diagonal * 0x9E370001u) % DiagHashBuckets);

        public int LastHit(int diagonal) => _first.TryGetValue(diagonal, out int i) ? _chain[i].Level : 0;

        public void Update(int diagonal, int lastHit, int hitStart)
        {
            int bucket = Bucket(diagonal);
            for (int i = _backbone[bucket]; i != 0; i = _chain[i].Next)
            {
                var entry = _chain[i];
                if (entry.Diagonal != diagonal && hitStart - entry.Level <= _staleLimit)
                    continue;

                _chain[i] = (diagonal, lastHit, entry.Next);
                _first[diagonal] = i; // nothing before i holds this diagonal
                if (entry.Diagonal != diagonal && _first.GetValueOrDefault(entry.Diagonal) == i)
                    Forget(entry.Diagonal, entry.Next);
                return;
            }

            _chain.Add((diagonal, lastHit, _backbone[bucket]));
            _backbone[bucket] = _chain.Count - 1;
            _first[diagonal] = _chain.Count - 1;
        }

        // The first entry of an evicted diagonal is gone; a later one of the chain may still hold it.
        private void Forget(int diagonal, int from)
        {
            for (int i = from; i != 0; i = _chain[i].Next)
            {
                if (_chain[i].Diagonal == diagonal)
                {
                    _first[diagonal] = i;
                    return;
                }
            }

            _first.Remove(diagonal);
        }
    }

    // ---------------- containment and common endpoints ----------------

    /// <summary>
    /// The containment tests of BLAST's interval tree (<c>blast_itree.c</c>) for the alignments of one query strand and
    /// subject. Adding an alignment that shares a start (then an end) point with a stored one keeps the better of the two
    /// (higher score, then shorter query and subject range, then the stored one), so a lower-scoring alignment sharing an
    /// end point never hides others.
    /// </summary>
    public sealed class ContainmentTree(int minDiagonalSeparation)
    {
        // At most one stored extent per start point and per end point.
        private readonly Dictionary<(int, int), BlastnExtent> _byStart = [];
        private readonly Dictionary<(int, int), BlastnExtent> _byEnd = [];

        /// <summary><c>s_HSPIsContained</c> against every stored alignment.</summary>
        public bool Contains(BlastnExtent candidate)
        {
            foreach (var (_, stored) in _byStart)
            {
                if (IsContained(candidate, stored, minDiagonalSeparation))
                    return true;
            }

            return false;
        }

        public void Add(BlastnExtent added)
        {
            foreach (bool atStart in (bool[])[true, false])
            {
                var map = atStart ? _byStart : _byEnd;
                if (!map.TryGetValue(Endpoint(added, atStart), out var stored))
                    continue;

                if (!IsBetter(added, stored))
                    return;

                _byStart.Remove(Endpoint(stored, atStart: true));
                _byEnd.Remove(Endpoint(stored, atStart: false));
            }

            _byStart[Endpoint(added, atStart: true)] = added;
            _byEnd[Endpoint(added, atStart: false)] = added;
        }

        private static bool IsBetter(BlastnExtent added, BlastnExtent stored)
        {
            if (added.Score != stored.Score)
                return added.Score > stored.Score;

            int queryDifference = added.QueryEnd - added.QueryStart - (stored.QueryEnd - stored.QueryStart);
            if (queryDifference != 0)
                return queryDifference < 0;

            return added.SubjectEnd - added.SubjectStart < stored.SubjectEnd - stored.SubjectStart;
        }
    }

    /// <summary>
    /// <c>s_HSPIsContained</c> (<c>blast_itree.c</c>): both ends of the segment lie inside the extent of an alignment
    /// scoring at least as much, and one end is within <c>min_diag_separation</c> diagonals of the corresponding end of
    /// that alignment (megablast 6, blastn 50).
    /// </summary>
    public static bool IsContained(BlastnExtent segment, BlastnExtent gapped, int minDiagonalSeparation)
    {
        static bool Inside(BlastnExtent e, int q, int s) =>
            q >= e.QueryStart && q <= e.QueryEnd && s >= e.SubjectStart && s <= e.SubjectEnd;
        bool Close(int q1, int s1, int q2, int s2) => Math.Abs(q1 - s1 - (q2 - s2)) < minDiagonalSeparation;

        return segment.Score <= gapped.Score
            && Inside(gapped, segment.QueryStart, segment.SubjectStart)
            && Inside(gapped, segment.QueryEnd, segment.SubjectEnd)
            && (Close(gapped.QueryStart, gapped.SubjectStart, segment.QueryStart, segment.SubjectStart)
                || Close(gapped.QueryEnd, gapped.SubjectEnd, segment.QueryEnd, segment.SubjectEnd));
    }

    /// <summary>
    /// <c>Blast_HSPListPurgeHSPsWithCommonEndpoints</c> for the alignments of one query strand and subject: first of the
    /// alignments sharing a start point only the first in <c>s_QueryOffsetCompareHSPs</c> order stays (highest score, then
    /// longest), then of those sharing an end point only the first in <c>s_QueryEndCompareHSPs</c> order (highest score, then
    /// shortest). With <paramref name="cut"/>, a removed alignment reaching beyond the one that stays is handed to it
    /// (alignment, the one that stays, whether they share the start) instead of being dropped.
    /// </summary>
    public static List<T> PurgeCommonEndpoints<T>(IEnumerable<T> alignments, Func<T, BlastnExtent> extent,
        Action<T, BlastnExtent, bool>? cut)
    {
        var kept = alignments as List<T> ?? [.. alignments];
        foreach (bool atStart in (bool[])[true, false])
        {
            var sorted = atStart
                ? kept.OrderBy(a => extent(a).QueryStart).ThenBy(a => extent(a).SubjectStart)
                    .ThenByDescending(a => extent(a).Score)
                    .ThenByDescending(a => extent(a).QueryEnd).ThenByDescending(a => extent(a).SubjectEnd)
                : kept.OrderBy(a => extent(a).QueryEnd).ThenBy(a => extent(a).SubjectEnd)
                    .ThenByDescending(a => extent(a).Score)
                    .ThenByDescending(a => extent(a).QueryStart).ThenByDescending(a => extent(a).SubjectStart);

            var survivors = new List<T>(kept.Count);
            var best = default(BlastnExtent);
            foreach (var alignment in sorted)
            {
                var current = extent(alignment);
                if (survivors.Count == 0 || Endpoint(best, atStart) != Endpoint(current, atStart))
                {
                    survivors.Add(alignment);
                    best = current;
                    continue;
                }

                if (atStart ? current.QueryEnd > best.QueryEnd : current.QueryStart < best.QueryStart)
                    cut?.Invoke(alignment, best, atStart);
            }

            kept = survivors;
        }

        return kept;
    }

    private static (int Query, int Subject) Endpoint(BlastnExtent e, bool atStart) =>
        atStart ? (e.QueryStart, e.SubjectStart) : (e.QueryEnd, e.SubjectEnd);
}
