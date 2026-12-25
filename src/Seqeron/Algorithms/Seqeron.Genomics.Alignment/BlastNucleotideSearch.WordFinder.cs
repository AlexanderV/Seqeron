namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The initial word finder of the <c>blastn</c> pipeline, ported from NCBI BLAST+ <c>algo/blast/core</c>:
/// lookup table choice (<c>blast_nalookup.c BlastChooseNaLookupTable</c>), query indexing
/// (<c>blast_lookup.c BlastLookupIndexQueryExactMatches</c>), subject scan, mini-extension and word verification
/// (<c>na_ungapped.c</c>), diagonal bookkeeping, approximate and exact ungapped extensions and the ungapped cut-off
/// (<c>blast_parameters.c BlastInitialWordParametersUpdate</c>).
/// </summary>
/// <remarks>
/// As in BLAST+, short query sets (small lookup table) are compared in the mini-extension through the query packed to two
/// bits per base (<c>BlastCompressBlastnaSequence</c>: the low bits of the <c>blastna</c> code, so that N reads as G and
/// R as A there), and every word is then verified against the lookup table. Seeding and the preliminary gapped
/// extension read the subject packed to two bits per base, each ambiguity code replaced by a pseudo-random base of its
/// set exactly as <c>blastn -subject</c> does (<see cref="PackSubject"/>); the traceback uses the subject as given.
/// </remarks>
public static partial class BlastNucleotideSearch
{
    // blast_options.h BLAST_GAP_TRIGGER_NUCL (bits) and the ungapped K of reward 1 / penalty −2.
    private const double GapTriggerBits = 27.0;
    private const double UngappedK = 0.621;

    // blastna codes of the 4-bit base sets (A=1, C=2, G=4, T=8); 15 is the sentinel between the two strands.
    private static readonly byte[] Blastna = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];

    private const byte Sentinel = 15;

    // blast_objmgr_tools.cpp s_Ncbi4naToNcbi2na (the packed subject of blastn -subject): a CRandom generator seeded with
    // the subject length gives one value per ambiguity code, in sequence order (N: value & 3; other codes: the
    // (value mod bases)-th base of the set).
    private static byte[] PackSubject(byte[] subject)
    {
        byte[]? packed = null;
        NcbiRandom? random = null;
        for (int i = 0; i < subject.Length; i++)
        {
            int set = subject[i];
            int bases = System.Numerics.BitOperations.PopCount((uint)set);
            if (bases < 2)
                continue;
            packed ??= (byte[])subject.Clone();
            random ??= new NcbiRandom((uint)subject.Length);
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

        return packed ?? subject;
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

    /// <summary>The query words of one search: both strands as one sequence (plus, sentinel, minus).</summary>
    private sealed class QueryWords
    {
        public readonly byte[][] Strands;
        public readonly int Length;              // one strand
        public readonly byte[] Concatenated;     // blastna codes
        public readonly int WordSize, LutWidth, ScanStep;
        public readonly bool SmallTable;
        private readonly int[] _word;            // packed lookup word starting at each query offset, −1 if not indexed
        public readonly Dictionary<int, List<int>> Offsets = [];

        public QueryWords(byte[][] strands, int wordSize, IReadOnlyList<(int Start, int End)>? mask)
        {
            Strands = strands;
            Length = strands[0].Length;
            WordSize = wordSize;
            Concatenated = new byte[2 * Length + 1];
            for (int i = 0; i < Length; i++)
            {
                Concatenated[i] = Blastna[strands[0][i]];
                Concatenated[Length + 1 + i] = Blastna[strands[1][i]];
            }

            Concatenated[Length] = Sentinel;

            var segments = UnmaskedSegments(mask, Length);
            long entries = segments.Sum(x => (long)(x.To - x.From));
            (LutWidth, SmallTable) = ChooseLookupTable(wordSize, entries, segments.Count == 0 ? 0 : segments.Max(x => x.To));
            ScanStep = wordSize - LutWidth + 1;

            _word = new int[Concatenated.Length];
            Array.Fill(_word, -1);
            foreach (var (from, to) in segments)
            {
                if (wordSize > to - from + 1)
                    continue;
                int word = 0, valid = 0, keep = (1 << (2 * LutWidth)) - 1;
                for (int i = from; i <= to; i++)
                {
                    byte code = Concatenated[i];
                    valid = code > 3 ? 0 : valid + 1;
                    word = ((word << 2) | (code & 3)) & keep;
                    if (valid < LutWidth)
                        continue;
                    int start = i - LutWidth + 1;
                    _word[start] = word;
                    if (!Offsets.TryGetValue(word, out var list))
                        Offsets[word] = list = [];
                    list.Add(start);
                }
            }

            // The megablast table chains the offsets of a word newest first.
            if (!SmallTable && wordSize > 8)
            {
                foreach (var list in Offsets.Values)
                    list.Reverse();
            }
        }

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

        /// <summary>s_SmallNaLookup / s_MBLookup: the subject word at <paramref name="s"/> is indexed at query offset
        /// <paramref name="q"/>.</summary>
        public bool IsIndexed(byte[] subject, int s, int q)
            => q >= 0 && q < _word.Length && _word[q] >= 0 && SubjectWord(subject, s, LutWidth) == _word[q];
    }

    private static int SubjectWord(byte[] subject, int start, int width)
    {
        if (start < 0 || start + width > subject.Length)
            return -1;
        int word = 0;
        for (int i = start; i < start + width; i++)
        {
            byte code = Blastna[subject[i]];
            if (code > 3)
                return -1;
            word = (word << 2) | code;
        }

        return word;
    }

    // BlastChooseNaLookupTable: lookup word width, and whether the small table (16-bit offsets, packed-query
    // extension) is used; rows are (entry-count limit, width, small).
    private static (int Width, bool Small) ChooseLookupTable(int wordSize, long entries, int largestOffset)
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
        return (row.Width, row.Small && entries < 32767 && largestOffset < 32768);
    }

    /// <summary>The ungapped alignments saved for one subject (BlastNaWordFinder).</summary>
    private static List<Hsp> FindUngapped(QueryWords query, byte[] subject, int gappedCutoff, Statistics statistics)
    {
        int lut = query.LutWidth;
        int cutoff = Math.Min(
            (int)((GapTriggerBits * Math.Log(2) + Math.Log(UngappedK)) / UngappedLambda), gappedCutoff);
        // blastn leaves x_dropoff_init at 0, so the ungapped X-drop is the cut-off score itself
        // (BlastInitialWordParametersUpdate).
        int xDrop = -cutoff;
        // As BLAST+ for concatenated queries up to 8000, the diagonals share a circular array of the next power of two,
        // so a hit can be covered by an extension on an aliased diagonal.
        int total = query.Concatenated.Length;
        int diagonalMask = total > 8000 ? -1 : (int)System.Numerics.BitOperations.RoundUpToPowerOf2((uint)total) - 1;
        var lastHit = new Dictionary<int, int>();
        var saved = new List<Hsp>();

        for (int scan = 0; scan + lut <= subject.Length; scan += query.ScanStep)
        {
            int word = SubjectWord(subject, scan, lut);
            if (word < 0 || !query.Offsets.TryGetValue(word, out var offsets))
                continue;
            foreach (int offset in offsets)
            {
                if (!MiniExtend(query, subject, offset, scan, out int q, out int s))
                    continue;

                int diagonal = (s - q) & diagonalMask;
                if (lastHit.TryGetValue(diagonal, out int last) && s < last)
                    continue;
                int end = s + query.WordSize;
                if (query.WordSize > lut)
                {
                    if (!VerifyWord(query, subject, ref q, ref s, out int extended))
                        continue;
                    end += extended;
                }

                Hsp hsp = Ungapped(query, subject, q, s, end, xDrop, (int)(0.8 * cutoff));
                if (hsp.Score >= cutoff)
                {
                    saved.Add(hsp);
                    end = hsp.SEnd;
                }

                lastHit[diagonal] = end;
            }
        }

        return saved;
    }

    // The exact matches around a lookup hit needed to reach the word size (s_BlastSmallNaExtend,
    // s_BlastSmallNaExtendAlignedOneByte, s_BlastNaExtend); q and s receive the start of the word.
    private static bool MiniExtend(QueryWords query, byte[] subject, int qOffset, int sOffset, out int q, out int s)
    {
        int word = query.WordSize, lut = query.LutWidth, extendTo = word - lut;
        q = qOffset;
        s = sOffset;
        if (extendTo == 0)
            return true;

        bool packed = query.SmallTable;
        int strand = qOffset > query.Length ? 1 : 0;
        int qStart = strand * (query.Length + 1), qEnd = qStart + query.Length;

        bool Same(int i, int j)
        {
            if (i < 0 || i >= query.Concatenated.Length)
                return false;
            int code = packed ? query.Concatenated[i] & 3 : query.Concatenated[i];
            return code == Blastna[subject[j]];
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

        if (packed && lut % 4 == 0 && query.ScanStep % 4 == 0 && extendTo <= 4)
        {
            int left = sOffset > 0 && qOffset > 0 ? Math.Min(Left(qOffset, sOffset, Math.Min(4, sOffset)), Math.Min(extendTo, qOffset - qStart)) : 0;
            if (left < extendTo && qOffset + lut < query.Concatenated.Length)
            {
                int limit = Math.Min(4, Math.Min(subject.Length - (sOffset + lut), qEnd - (qOffset + lut)));
                if (left + Right(qOffset + lut, sOffset + lut, limit) < extendTo)
                    return false;
            }

            q = qOffset - left;
            s = sOffset - left;
            return true;
        }

        if (packed)
        {
            // Left from the first multiple of 4 of the subject after the hit start, then right from there.
            int shift = 4 - sOffset % 4;
            int sAligned = sOffset + shift, qAligned = qOffset + shift;
            int left = Left(qAligned, sAligned, Math.Min(Math.Min(extendTo, sOffset), qOffset - qStart) + shift);
            int limit = Math.Min(word - left, Math.Min(subject.Length - sAligned, qEnd - qAligned));
            if (left + Right(qAligned, sAligned, limit) < word)
                return false;
            q = qAligned - left;
            s = sAligned - left;
            return true;
        }

        int before = Left(qOffset, sOffset, Math.Min(extendTo, sOffset));
        if (before < extendTo
            && (sOffset + lut + extendTo - before > subject.Length
                || before + Right(qOffset + lut, sOffset + lut, extendTo - before) < extendTo))
        {
            return false;
        }

        q = qOffset - before;
        s = sOffset - before;
        return true;
    }

    // s_TypeOfWord: the word must consist of indexed lookup words; its start moves right past unindexed ones and the
    // word is then extended to the right by as much.
    private static bool VerifyWord(QueryWords query, byte[] subject, ref int q, ref int s, out int extended)
    {
        extended = 0;
        int lut = query.LutWidth, qEnd = q + query.WordSize, sEnd = s + query.WordSize;
        int range = qEnd > query.Length ? 2 * query.Length + 1 : query.Length;
        if (!query.IsIndexed(subject, sEnd - lut, qEnd - lut))
            return false;
        while (!query.IsIndexed(subject, s, q))
        {
            s++;
            q++;
        }

        int extendTo = query.WordSize - (qEnd - q);
        if (extendTo > Math.Min(range - qEnd, subject.Length - sEnd))
            return false;
        qEnd += extendTo;
        sEnd += extendTo;
        for (int sAt = sEnd - lut, qAt = qEnd - lut; sAt > s; sAt -= lut, qAt -= lut)
        {
            if (!query.IsIndexed(subject, sAt, qAt))
                return false;
        }

        extended = extendTo;
        return true;
    }

    // s_NuclUngappedExtendExact for words below 11, else s_NuclUngappedExtend: a score over packed 4-base blocks,
    // recomputed base by base when it reaches the reduced cut-off.
    private static Hsp Ungapped(QueryWords query, byte[] subject, int qOffset, int sOffset, int sMatchEnd,
        int xDrop, int reducedCutoff)
    {
        int strand = qOffset > query.Length ? 1 : 0;
        int start = strand * (query.Length + 1);

        Hsp Exact()
        {
            Hsp exact = ExtendUngapped(query.Strands[strand], subject, qOffset - start, sOffset, xDrop);
            exact.Strand = strand;
            return exact;
        }

        if (query.WordSize < 11)
            return Exact();

        int shift = (4 - sOffset % 4) % 4;
        int qAligned = qOffset + shift, sAligned = sOffset + shift;
        int score = 0, sum = 0, begin = qAligned;
        for (int i = 0, blocks = Math.Min(qAligned, sAligned) / 4; i < blocks; i++)
        {
            int q = qAligned - 4 * (i + 1);
            sum += BlockScore(query.Concatenated, q, subject, sAligned - 4 * (i + 1));
            if (sum > 0)
            {
                begin = q;
                score += sum;
                sum = 0;
            }

            if (sum < xDrop)
                break;
        }

        sum = 0;
        int end = qAligned;
        for (int i = 0, blocks = Math.Min(query.Concatenated.Length - qAligned, subject.Length - sAligned) / 4; i < blocks; i++)
        {
            int q = qAligned + 4 * i;
            sum += BlockScore(query.Concatenated, q, subject, sAligned + 4 * i);
            if (sum > 0)
            {
                end = q + 3;
                score += sum;
                sum = 0;
            }

            if (sum < xDrop)
                break;
        }

        if (score >= reducedCutoff)
            return Exact();

        int sBegin = sAligned - (qAligned - begin);
        int length = Math.Max(sMatchEnd - sBegin, end - begin + 1);
        // Keep the alignment on the strand of its seed and inside the subject.
        int skip = Math.Max(0, start - begin);
        int qLocal = begin + skip - start;
        length = Math.Min(length - skip, Math.Min(query.Length - qLocal, subject.Length - sBegin - skip));
        return new Hsp
        {
            Strand = strand,
            Score = score,
            QStart = qLocal,
            QEnd = qLocal + length,
            SStart = sBegin + skip,
            SEnd = sBegin + skip + length,
        };
    }

    // nucl_score_table of the XOR of two packed bytes; the query byte is built from blastna codes as BLAST+ does
    // (an ambiguity code spills into the neighbouring bases).
    private static int BlockScore(byte[] query, int q, byte[] subject, int s)
    {
        int queryByte = 0, subjectByte = 0, ambiguous = 0;
        for (int k = 0; k < 4; k++)
        {
            queryByte |= query[q + k] << (6 - 2 * k);
            byte code = Blastna[subject[s + k]];
            if (code > 3)
                ambiguous |= 3 << (6 - 2 * k);
            else
                subjectByte |= code << (6 - 2 * k);
        }

        int difference = ((queryByte ^ subjectByte) & 0xFF) | ambiguous;
        int score = 0;
        for (int k = 0; k < 4; k++)
            score += ((difference >> (2 * k)) & 3) != 0 ? Penalty : Reward;
        return score;
    }
}
