using System.Numerics;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Word finding and ungapped extension of the BLASTN search, a port of NCBI BLAST+ (public domain):
/// the query lookup table (<c>blast_nalookup.c</c>, <c>BlastChooseNaLookupTable</c>), the scan of the 2-bit packed
/// database sequence with stride <c>word − lut + 1</c> (<c>blast_nascan.c</c>), the exact-match mini-extension,
/// diagonal bookkeeping and the table-driven ungapped extension (<c>na_ungapped.c</c>), and the ambiguity residues
/// of the packed database as <c>makeblastdb</c> writes them (<c>writedb_convert.cpp</c>, <c>CRandom</c>).
/// </summary>
public static partial class ComparativeGenomics
{
    /// <summary><c>blast_parameters.c</c> <c>kQueryLenForHashTable</c>: longer queries use a diagonal hash.</summary>
    private const int BlastnHashContainerQueryLength = 8000;

    /// <summary><c>DIAGHASH_NUM_BUCKETS</c> (<c>blast_extend.h</c>).</summary>
    private const int BlastnDiagHashBuckets = 512;

    private const byte BlastnSentinel = 15;
    private const int BlastnSentinelScore = -100_000;

    /// <summary>A database record: the sequence, its packed form and word indexes of the scanned positions.</summary>
    private sealed class BlastnSubject
    {
        private readonly Dictionary<(int Width, int Step), Dictionary<int, List<int>>> _scans = [];

        public BlastnSubject(string sequence)
        {
            Sequence = sequence;
            Packed = PackBlastnSubject(sequence);
            Codes = new byte[Packed.Length];
            for (int i = 0; i < Codes.Length; i++)
                Codes[i] = (byte)BlastnBlastnaCode(Packed[i]);
        }

        // A chunk of a long record: a window of its packed form (the ambiguities are drawn over the whole record).
        private BlastnSubject(string sequence, string packed)
        {
            Sequence = sequence;
            Packed = packed;
            Codes = new byte[Packed.Length];
            for (int i = 0; i < Codes.Length; i++)
                Codes[i] = (byte)BlastnBlastnaCode(Packed[i]);
        }

        private IReadOnlyList<(int Offset, BlastnSubject Chunk)>? _chunks;

        /// <summary>
        /// The pieces the word finder and the preliminary gapped stage see (<c>s_GetNextSubjectChunk</c>): records
        /// longer than <c>MAX_DBSEQ_LEN</c> are cut into chunks of that length overlapping by
        /// <c>DBSEQ_CHUNK_OVERLAP</c> (a chunk starts on a 4-letter boundary of the packed sequence).
        /// </summary>
        public IReadOnlyList<(int Offset, BlastnSubject Chunk)> Chunks()
        {
            if (_chunks is not null)
                return _chunks;

            if (Packed.Length <= BlastnMaxSubjectChunk)
                return _chunks = [(0, this)];

            var chunks = new List<(int, BlastnSubject)>();
            for (int next = 0; next < Packed.Length;)
            {
                int offset = next - next % 4;
                int length = Math.Min(BlastnMaxSubjectChunk, Packed.Length - offset);
                chunks.Add((offset, new BlastnSubject(
                    Sequence.Substring(offset, length), Packed.Substring(offset, length))));
                next = offset + length < Packed.Length ? offset + length - BlastnChunkOverlap : Packed.Length;
            }

            return _chunks = chunks;
        }

        /// <summary>The record with its ambiguity codes (used by the traceback).</summary>
        public string Sequence { get; }

        /// <summary>The record as stored in a BLAST database: every ambiguity replaced by one of its bases.</summary>
        public string Packed { get; }

        /// <summary><see cref="Packed"/> as 2-bit codes (A 0, C 1, G 2, T 3).</summary>
        public byte[] Codes { get; }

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

    /// <summary>
    /// The 2-bit form of a database sequence as <c>makeblastdb</c> writes it (<c>WriteDB_Ncbi4naToBinary</c>):
    /// an ambiguity code becomes one of its bases, drawn in sequence order from an NCBI <c>CRandom</c>
    /// seeded with the sequence length.
    /// </summary>
    private static string PackBlastnSubject(string sequence)
    {
        if (!sequence.AsSpan().ContainsAnyExcept("ACGT"))
            return sequence;

        var random = new BlastnDatabaseRandom((uint)sequence.Length);
        return string.Create(sequence.Length, (sequence, random), static (span, state) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                int mask = BlastnBaseMask(state.sequence[i]);
                if (BitOperations.IsPow2(mask))
                {
                    span[i] = state.sequence[i];
                    continue;
                }

                int pick = mask == 15
                    ? (int)(state.random.Next() & 3)
                    : (int)(state.random.Next() % (uint)BitOperations.PopCount((uint)mask));
                for (int bit = 0; bit < 4; bit++)
                {
                    if ((mask & (1 << bit)) != 0 && pick-- == 0)
                        span[i] = "ACGT"[bit];
                }
            }
        });
    }

    /// <summary>
    /// NCBI <c>CRandom(seed)</c> (<c>util/random_gen.cpp</c>): a lagged Fibonacci generator of 33 words filled by a
    /// linear congruential initializer and warmed up with 330 draws.
    /// </summary>
    private sealed class BlastnDatabaseRandom
    {
        private readonly uint[] _state = new uint[33];
        private int _j = 12, _k = 32;

        public BlastnDatabaseRandom(uint seed)
        {
            _state[0] = seed;
            for (int i = 1; i < _state.Length; i++)
                _state[i] = unchecked(1103515245u * _state[i - 1] + 12345u);
            for (int i = 0; i < 10 * _state.Length; i++)
                Next();
        }

        public uint Next()
        {
            uint r = unchecked(_state[_k] + _state[_j--]);
            _state[_k--] = r;
            if (_k < 0)
                _k = _state.Length - 1;
            else if (_j < 0)
                _j = _state.Length - 1;
            return r >> 1;
        }
    }

    /// <summary>BLASTNA code of an upper-case IUPAC nucleotide (A 0, C 1, G 2, T 3, R 4 … N 14).</summary>
    private static int BlastnBlastnaCode(char c) => c switch
    {
        'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, 'R' => 4, 'Y' => 5, 'M' => 6, 'K' => 7,
        'W' => 8, 'S' => 9, 'B' => 10, 'D' => 11, 'H' => 12, 'V' => 13, _ => 14,
    };

    /// <summary>
    /// The query of one BLASTN search: both strands concatenated with a sentinel between them (and around them), and
    /// its lookup table of the words of the unmasked intervals.
    /// </summary>
    private sealed class BlastnQuery
    {
        private const int Padding = 4;
        private readonly byte[] _letters;
        private readonly int[,] _matrix = new int[16, 4];

        public BlastnQuery(string plus, string minus, IReadOnlyList<(int Start, int End)> masked)
        {
            StrandLength = plus.Length;
            Length = 2 * plus.Length + 1;
            _letters = new byte[Length + 2 * Padding];
            Array.Fill(_letters, BlastnSentinel);
            for (int i = 0; i < plus.Length; i++)
            {
                _letters[Padding + i] = (byte)BlastnBlastnaCode(plus[i]);
                _letters[Padding + plus.Length + 1 + i] = (byte)BlastnBlastnaCode(minus[i]);
            }

            const string codes = "ACGTRYMKWSBDHVN";
            for (int q = 0; q < 16; q++)
            {
                for (int s = 0; s < 4; s++)
                    _matrix[q, s] = q == BlastnSentinel ? BlastnSentinelScore : BlastnColumnScore(codes[q], codes[s]);
            }

            // Unmasked intervals (inclusive, concatenated coordinates); the mask applies to both strands.
            var segments = new List<(int Left, int Right)>();
            foreach (bool forward in (bool[])[true, false])
            {
                int offset = forward ? 0 : StrandLength + 1;
                var intervals = forward
                    ? masked
                    : masked.Select(m => (Start: StrandLength - m.End, End: StrandLength - m.Start)).Reverse().ToList();
                int from = 0;
                foreach (var (start, end) in intervals)
                {
                    if (start > from)
                        segments.Add((offset + from, offset + start - 1));
                    from = Math.Max(from, end);
                }

                if (from < StrandLength)
                    segments.Add((offset + from, offset + StrandLength - 1));
            }

            // EstimateNumTableEntries and BlastChooseNaLookupTable for word size 11.
            int entries = segments.Sum(x => x.Right - x.Left);
            if (entries < 12_000)
                LutWidth = 8;
            else
                LutWidth = entries < 180_000 ? 10 : 11;
            Step = BlastnWordSize - LutWidth + 1;

            Indexed = new bool[Length];
            var table = new Dictionary<int, List<int>>();
            foreach (var (left, right) in segments)
            {
                if (right - left + 1 < BlastnWordSize)
                    continue;

                int word = 0, run = 0;
                for (int i = left; i <= right; i++)
                {
                    int code = this[i];
                    run = code < 4 ? run + 1 : 0;
                    word = ((word << 2) | (code & 3)) & ((1 << (2 * LutWidth)) - 1);
                    if (run < LutWidth)
                        continue;

                    if (!table.TryGetValue(word, out var list))
                        table[word] = list = [];
                    list.Add(i - LutWidth + 1);
                    Indexed[i - LutWidth + 1] = true;
                }
            }

            // The megablast table chains newest first (s_FillContigMBTable).
            if (LutWidth > 8)
            {
                foreach (var list in table.Values)
                    list.Reverse();
            }

            Words = table;
        }

        /// <summary>Length of one strand.</summary>
        public int StrandLength { get; }

        /// <summary>Length of the concatenation (both strands and the sentinel between them).</summary>
        public int Length { get; }

        public int LutWidth { get; }

        public int Step { get; }

        public Dictionary<int, List<int>> Words { get; }

        /// <summary>Query positions whose lookup-table word is in the table.</summary>
        public bool[] Indexed { get; }

        /// <summary>BLASTNA code at a concatenated offset (15 = sentinel).</summary>
        public int this[int offset] => _letters[offset + Padding];

        public int Score(int offset, int subjectCode) => _matrix[this[offset], subjectCode];
    }

    /// <summary>An initial hit: the word it grew from and the ungapped segment (concatenated query offsets).</summary>
    private readonly record struct BlastnInitialHit(
        int QueryOffset, int SubjectOffset, int QueryStart, int SubjectStart, int Length, int Score);

    /// <summary>Ungapped cut-off and X-drop of the word finder.</summary>
    private readonly record struct BlastnWordParameters(int Cutoff, int ReducedCutoff, int XDrop);

    /// <summary>
    /// <c>BlastNaWordFinder</c>: the word hits of the scan in subject order, each verified up to 11 letters,
    /// filtered by the diagonal bookkeeping and extended without gaps; sorted as
    /// <c>Blast_InitHitListSortByScore</c> sorts them.
    /// </summary>
    private static List<BlastnInitialHit> FindBlastnWords(
        BlastnQuery query, BlastnSubject subject, BlastnWordParameters parameters)
    {
        var hits = new List<BlastnInitialHit>();
        byte[] s = subject.Codes;
        if (s.Length < BlastnWordSize)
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
        IBlastnDiagonals diagonals = query.Length > BlastnHashContainerQueryLength
            ? new BlastnDiagonalHash()
            : new BlastnDiagonalArray(query.Length);

        foreach (var (subjectOffset, queryOffsets) in scanned)
        foreach (int queryOffset in queryOffsets)
        {
            int q = queryOffset, t = subjectOffset;
            if (!ExtendBlastnSeed(query, s, ref q, ref t))
                continue;

            int diagonal = t - q;
            if (t < diagonals.LastHit(diagonal))
                continue;

            int hitStart = t, sEnd = t + BlastnWordSize;
            if (query.LutWidth != BlastnWordSize && !CheckBlastnWord(query, s, ref q, ref t, out sEnd))
                continue;

            var segment = ExtendBlastnUngapped(query, s, q, t, sEnd, parameters);
            bool saved = segment.Score >= parameters.Cutoff;
            if (saved)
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

    /// <summary>
    /// Extends a lookup-table hit to 11 exact letters (<c>s_BlastSmallNaExtendAlignedOneByte</c> for the 8-letter
    /// table, <c>s_BlastNaExtend</c> / <c>s_BlastNaExtendDirect</c> for the megablast tables) and moves it to the
    /// first letter of the word.
    /// </summary>
    private static bool ExtendBlastnSeed(BlastnQuery query, byte[] s, ref int q, ref int t)
    {
        int lut = query.LutWidth, extendTo = BlastnWordSize - lut;
        if (extendTo == 0)
            return true;

        int left = 0;
        if (lut == 8)
        {
            // Packed comparison: the query is compressed to 2 bits, so an ambiguity code counts as (code & 3).
            int contextStart = q <= query.StrandLength ? 0 : query.StrandLength + 1;
            int contextEnd = contextStart + query.StrandLength;
            if (t > 0 && q > 0)
            {
                int limit = Math.Min(extendTo, q - contextStart);
                while (left < limit && left < t && (query[q - left - 1] & 3) == s[t - left - 1])
                    left++;
            }

            if (left < extendTo && q + lut < query.Length)
            {
                int limit = Math.Min(Math.Min(4, s.Length - (t + lut)), contextEnd - (q + lut));
                int right = 0;
                while (right < limit && (query[q + lut + right] & 3) == s[t + lut + right])
                    right++;
                if (left + right < extendTo)
                    return false;
            }
        }
        else
        {
            while (left < Math.Min(extendTo, t) && query[q - left - 1] == s[t - left - 1])
                left++;

            if (left < extendTo)
            {
                if (t + lut + extendTo - left > s.Length)
                    return false;

                int right = 0;
                while (right < extendTo - left && query[q + lut + right] == s[t + lut + right])
                    right++;
                if (left + right < extendTo)
                    return false;
            }
        }

        q -= left;
        t -= left;
        return true;
    }

    /// <summary>
    /// <c>s_TypeOfWord</c> (single-hit): both end words of the 11 letters must be lookup-table words of the query, so
    /// a word touching an ambiguity or a masked interval is shifted right or dropped.
    /// </summary>
    private static bool CheckBlastnWord(BlastnQuery query, byte[] s, ref int q, ref int t, out int sEnd)
    {
        int lut = query.LutWidth;
        int qEnd = q + BlastnWordSize;
        sEnd = t + BlastnWordSize;
        int contextStart = qEnd <= query.StrandLength ? 0 : query.StrandLength + 1;
        int contextEnd = contextStart + query.StrandLength;

        if (!IsBlastnLookupWord(query, s, qEnd - lut, sEnd - lut))
            return false;

        while (!IsBlastnLookupWord(query, s, q, t))
        {
            q++;
            t++;
        }

        int extendTo = BlastnWordSize - (qEnd - q);
        if (extendTo > Math.Min(contextEnd - qEnd, s.Length - sEnd))
            return false;

        qEnd += extendTo;
        sEnd += extendTo;
        for (int sp = sEnd - lut, qp = qEnd - lut; sp > t; sp -= lut, qp -= lut)
        {
            if (!IsBlastnLookupWord(query, s, qp, sp))
                return false;
        }

        return true;
    }

    private static bool IsBlastnLookupWord(BlastnQuery query, byte[] s, int q, int t)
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

    /// <summary>
    /// <c>s_NuclUngappedExtend</c>: an approximate X-drop extension in groups of four letters from the first 4-letter
    /// boundary of the subject; a segment reaching the reduced cut-off is recomputed letter by letter
    /// (<c>s_NuclUngappedExtendExact</c>).
    /// </summary>
    private static BlastnInitialHit ExtendBlastnUngapped(
        BlastnQuery query, byte[] s, int q, int t, int sEnd, BlastnWordParameters parameters)
    {
        var scoring = Seqeron.Genomics.Alignment.SequenceAligner.BlastDna;
        int xDrop = -parameters.XDrop;
        int shift = (4 - t % 4) % 4;
        int qExt = q + shift, sExt = t + shift;

        // Table score of one packed byte of the query XOR one of the subject; query codes above 3 spill bits.
        int Group(int qp, int sp)
        {
            int queryByte = ((query[qp] << 6) | (query[qp + 1] << 4) | (query[qp + 2] << 2) | query[qp + 3]) & 0xFF;
            int subjectByte = (s[sp] << 6) | (s[sp + 1] << 4) | (s[sp + 2] << 2) | s[sp + 3];
            int difference = queryByte ^ subjectByte, total = 0;
            for (int k = 0; k < 4; k++, difference >>= 2)
                total += (difference & 3) != 0 ? scoring.Mismatch : scoring.Match;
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

        if (score < parameters.ReducedCutoff)
        {
            int subjectStart = sExt - (qExt - start);
            return new BlastnInitialHit(q, t, start, subjectStart,
                Math.Max(sEnd - subjectStart, end - start + 1), score);
        }

        // Exact recomputation from the word start.
        score = 0;
        sum = 0;
        int begin = q, stop = q;
        for (int qp = q - 1, sp = t - 1, lowest = Math.Max(0, t - q); sp >= lowest; sp--, qp--)
        {
            sum += query.Score(qp, s[sp]);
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
            sum += query.Score(qp, s[sp]);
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

        return new BlastnInitialHit(q, t, begin, t - (q - begin), stop - begin, score);
    }

    /// <summary>The bookkeeping of how far each diagonal (subject − query offset) has been explored.</summary>
    private interface IBlastnDiagonals
    {
        int LastHit(int diagonal);

        void Update(int diagonal, int lastHit, int hitStart);
    }

    /// <summary><c>BLAST_DiagTable</c>: a ring of diagonals whose size is a power of two above the query length.</summary>
    private sealed class BlastnDiagonalArray(int queryLength) : IBlastnDiagonals
    {
        private readonly int[] _lastHit = new int[(int)BitOperations.RoundUpToPowerOf2((uint)queryLength)];

        public int LastHit(int diagonal) => _lastHit[diagonal & (_lastHit.Length - 1)];

        public void Update(int diagonal, int lastHit, int hitStart) =>
            _lastHit[diagonal & (_lastHit.Length - 1)] = lastHit;
    }

    /// <summary>
    /// <c>BLAST_DiagHash</c> (long queries): 512 chains; a new diagonal reuses the first entry of its chain that ends
    /// less than 10 letters beyond the current hit (the stale limit of a one-hit search).
    /// </summary>
    private sealed class BlastnDiagonalHash : IBlastnDiagonals
    {
        private const int StaleLimit = 1 - BlastnWordSize; // window 0 + Delta (−word) + 1
        private readonly int[] _backbone = new int[BlastnDiagHashBuckets];
        private readonly List<(int Diagonal, int Level, int Next)> _chain = [default];

        // For each diagonal, its first entry from the head of its chain (the one a walk of the chain would find):
        // the chains of repetitive input hold hundreds of live diagonals and are read for every word hit.
        private readonly Dictionary<int, int> _first = [];

        private static int Bucket(int diagonal) =>
            (int)(unchecked((uint)diagonal * 0x9E370001u) % BlastnDiagHashBuckets);

        public int LastHit(int diagonal) => _first.TryGetValue(diagonal, out int i) ? _chain[i].Level : 0;

        public void Update(int diagonal, int lastHit, int hitStart)
        {
            int bucket = Bucket(diagonal);
            for (int i = _backbone[bucket]; i != 0; i = _chain[i].Next)
            {
                var entry = _chain[i];
                if (entry.Diagonal != diagonal && hitStart - entry.Level <= StaleLimit)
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

        /// <summary>The first entry of an evicted diagonal is gone; a later one of the chain may still hold it.</summary>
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
}
