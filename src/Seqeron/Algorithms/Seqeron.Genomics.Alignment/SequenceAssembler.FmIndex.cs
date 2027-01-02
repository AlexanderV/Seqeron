using System.Text;

namespace Seqeron.Genomics.Alignment;

// SGA FM-index overlap step (Simpson & Durbin 2010, Bioinformatics 26:i367; jts/sga master):
//   SuffixTools/RLBWT, BWTAlgorithms (initInterval, updateInterval, updateBothL/R, getExtCount), SuffixArray/SAWriter (`sga index`),
//   Algorithm/OverlapAlgorithm (overlapRead*, findOverlapBlocksExact/Inexact, createSearchSeeds, calculateSeedParameters,
//   extendSeed*, computeIrreducibleBlocks, _processIrreducibleBlocksExactIterative/Inexact, extendActiveBlocksRight, isBlockSubstring,
//   calculateBlockErrorRate), Algorithm/OverlapBlock (removeSubMaximalBlocks, resolveOverlap, partitionBlockList, removeContainmentBlocks),
//   Algorithm/SearchHistory (countDifferences, normalize), Algorithm/SearchSeed, Util/Util.h isErrorRateAcceptable.
// The suffix array that sorts the '$'-terminated reads is the shared ReadSuffixArray (OverlapIndex); the BWT, the occurrence
// counts and the bidirectional interval arithmetic are transcribed here.
public static partial class SequenceAssembler
{
    #region SGA FM-index overlap step

    /// <summary>Overlap detection used by <see cref="AssembleStringGraph(IEnumerable{string}, AssemblyParameters?, bool, bool, OverlapAlignment.Scoring?, StringGraphOptions?)"/>.</summary>
    public enum OverlapMethod
    {
        /// <summary>Generalized suffix array (exact: Gusfield §7.10; approximate: pigeonhole seeds). The default.</summary>
        SuffixArray = 0,

        /// <summary>SGA's own method: bidirectional FM-index backward search with overlap blocks (<see cref="FindOverlapsFmIndex"/>).</summary>
        FmIndex = 1,
    }

    /// <summary>Options of <see cref="FindOverlapsFmIndex"/> (SGA <c>sga overlap</c>).</summary>
    public sealed record FmOverlapOptions
    {
        /// <summary>
        /// Keep only irreducible overlaps (SGA default, <c>overlap.cpp</c> <c>bIrreducibleOnly = true</c>; <c>-x/--exhaustive</c> turns it off).
        /// Default false here: all overlaps (the longest per ordered pair), the same edge set as the suffix-array path.
        /// </summary>
        public bool IrreducibleOnly { get; init; }

        /// <summary>SGA <c>-l</c>: seed length of the inexact search (0 = computed so that every overlap with the error rate is found).</summary>
        public int SeedLength { get; init; }

        /// <summary>SGA <c>-s</c>: seed stride (ignored unless <see cref="SeedLength"/> &gt; 0; default = the seed length).</summary>
        public int SeedStride { get; init; }

        /// <summary>Largest number of live seeds of one read before its inexact search is aborted (SGA <c>maxSeeds</c>; −1 = no limit).</summary>
        public int MaxSeeds { get; init; } = -1;

        /// <summary>
        /// Both strands (default): node id = read · 2 + orientation (1 = reverse complement) and the four SGA queries
        /// (suffix/prefix × forward/reverse); false: single-strand edges read → read (the suffix–prefix query only).
        /// </summary>
        public bool BothStrands { get; init; } = true;
    }

    /// <summary>One entry of a <c>sga overlap</c> hits file: block of read <paramref name="Query"/> against read <paramref name="Target"/> in output order.</summary>
    /// <param name="Query">Query read index.</param>
    /// <param name="Target">Target read index (suffix array order of the block).</param>
    /// <param name="QueryRev">The reverse complement of the query was searched (SGA <c>isQueryRev</c>).</param>
    /// <param name="TargetRev">The match is on the reverse-complement strand of the target (SGA <c>isTargetRev</c>).</param>
    /// <param name="OverlapLength">Overlap length.</param>
    /// <param name="Differences">Mismatches of the overlap.</param>
    public readonly record struct FmHit(int Query, int Target, bool QueryRev, bool TargetRev, int OverlapLength, int Differences);

    /// <summary>Result of <see cref="FindOverlapsFmIndex"/>.</summary>
    /// <param name="Overlaps">Dovetail overlaps as <see cref="Overlap"/> (node ids as in <see cref="FmOverlapOptions.BothStrands"/>, <c>Position1</c> = |from| − length), sorted by (from, to).</param>
    /// <param name="IsSubstring">Per read: SGA <c>OverlapResult.isSubstring</c> (the read lies inside another read; exact or, with an error rate, with mismatches).</param>
    /// <param name="Identical">Pairs (read, other) of reads whose sequences are identical or reverse-complement identical (read ≠ other), from the containment blocks.</param>
    /// <param name="ContainedReads">Reads removed by SGA containment handling: substrings, and the later read of an identical pair (exact rule of <see cref="RemoveContainedReads(IReadOnlyList{string}, string[]?, ResolvedOverlapParameters)"/>).</param>
    /// <param name="SearchAborted">Reads whose inexact search was aborted by <see cref="FmOverlapOptions.MaxSeeds"/> (they have no overlaps).</param>
    /// <param name="Hits">Every block entry of the <c>sga overlap</c> hits file in output order (reads in input order; per read the blocks in SGA's list order, per block the suffix array ranks), self hits omitted. Containments are included (<c>OverlapLength</c> = read length).</param>
    public sealed record FmOverlapResult(
        IReadOnlyList<Overlap> Overlaps,
        IReadOnlyList<bool> IsSubstring,
        IReadOnlyList<(int Read, int Other)> Identical,
        IReadOnlyList<bool> ContainedReads,
        IReadOnlyList<int> SearchAborted,
        IReadOnlyList<FmHit>? Hits = null);

    // ---------------------------------------------------------------- BWT with occurrence counts (RLBWT.getOcc / getPC / getFullOcc)

    // Symbol codes: $ = 0, A = 1, C = 2, G = 3, T = 4 (SGA ALPHABET "$ACGT").
    private static int FmCode(char c) => c switch
    {
        'A' => 1,
        'C' => 2,
        'G' => 3,
        'T' => 4,
        _ => throw new ArgumentException($"The FM-index supports only A, C, G and T (found '{c}'); filter or split reads with ambiguity codes first (SGA preprocess)."),
    };

    private static int FmComplement(int code) => 5 - code;

    private static int[] FmCodes(string s)
    {
        var a = new int[s.Length];
        for (int i = 0; i < a.Length; i++) a[i] = FmCode(s[i]);
        return a;
    }

    internal struct FmIv
    {
        public int Lo, Hi;
        public readonly bool IsValid => Lo <= Hi;
        public readonly int Size => Hi - Lo + 1;
    }

    /// <summary>SGA <c>BWTIntervalPair</c>: <c>L</c> = interval[0] in the searched BWT, <c>R</c> = interval[1] in the other BWT.</summary>
    internal struct FmPair
    {
        public FmIv L, R;
        public readonly bool IsValid => L.IsValid && R.IsValid;
    }

    /// <summary>The BWT of the '$'-terminated reads of a <see cref="ReadSuffixArray"/> with checkpointed occurrence counts.</summary>
    internal sealed class FmBwt
    {
        private const int Step = 64;
        private readonly byte[] _bwt;
        private readonly int[] _cp;                 // _cp[block * 5 + b] = occurrences of b in rows [0, block * Step)
        private readonly int[] _c = new int[6];     // _c[b] = symbols smaller than b (SGA getPC); _c[5] = N
        private readonly int[] _suffixPosition;     // row -> text position of the suffix
        private readonly int[] _readOfRank;         // k-th '$' of the BWT (row order) -> read of that read-start suffix

        internal FmBwt(ReadSuffixArray sa)
        {
            int n = sa.Length, k = sa.ReadCount;
            _bwt = new byte[n];
            _suffixPosition = new int[n];
            var counts = new int[5];
            _cp = new int[(n / Step + 2) * 5];
            for (int row = 0; row < n; row++)
            {
                if (row % Step == 0)
                    Array.Copy(counts, 0, _cp, row / Step * 5, 5);
                int p = sa.SuffixStart(row);
                _suffixPosition[row] = p;
                int sym = sa.SymbolAt(p == 0 ? n - 1 : p - 1);
                byte b = sym < k ? (byte)0 : (byte)FmCode((char)(sym - k));
                _bwt[row] = b;
                counts[b]++;
            }

            Array.Copy(counts, 0, _cp, (n / Step + 1) * 5, 5);
            if (n % Step == 0) Array.Copy(counts, 0, _cp, n / Step * 5, 5);
            _c[0] = 0;
            for (int b = 0; b < 5; b++) _c[b + 1] = _c[b] + counts[b];

            _readOfRank = new int[counts[0]];
            int rank = 0;
            for (int row = 0; row < n; row++)
                if (_bwt[row] == 0)
                    _readOfRank[rank++] = sa.ReadAt(_suffixPosition[row]);
        }

        public int Length => _bwt.Length;

        /// <summary>SGA <c>getPC</c>.</summary>
        public int Pc(int b) => _c[b];

        /// <summary>The symbol code of row <paramref name="row"/> (<c>getChar</c>).</summary>
        public int Char(int row) => _bwt[row];

        /// <summary>Read of the read-start suffix whose '$' is the <paramref name="rank"/>-th of the BWT.</summary>
        public int ReadOfRank(int rank) => _readOfRank[rank];

        /// <summary>The BWT as text over <c>$ACGT</c> (<c>sga index</c> semantics: '$' sorts below the bases, read-start suffixes tie by read id).</summary>
        public string ToText()
        {
            var sb = new StringBuilder(_bwt.Length);
            foreach (byte b in _bwt) sb.Append("$ACGT"[b]);
            return sb.ToString();
        }

        /// <summary>Suffix array entry of <paramref name="row"/>: (read, offset in read) — the `.sai`/SA of `sga index`.</summary>
        public (int Read, int Offset, int Text) SuffixAt(int row, ReadSuffixArray sa)
        {
            int p = _suffixPosition[row];
            int r = sa.ReadAt(p);
            return (r, p - sa.ReadStart(r), p);
        }

        /// <summary>Occurrences of <paramref name="b"/> in rows [0, i] (SGA <c>getOcc</c>; i = −1 gives 0).</summary>
        public int Occ(int b, int i)
        {
            if (i < 0) return 0;
            int block = (i + 1) / Step;
            int count = _cp[block * 5 + b];
            for (int r = block * Step; r <= i; r++)
                if (_bwt[r] == b) count++;
            return count;
        }

        /// <summary>SGA <c>getFullOcc</c>: all five counts of rows [0, i].</summary>
        public void FullOcc(int i, Span<int> counts)
        {
            counts.Clear();
            if (i < 0) return;
            int block = (i + 1) / Step;
            for (int b = 0; b < 5; b++) counts[b] = _cp[block * 5 + b];
            for (int r = block * Step; r <= i; r++) counts[_bwt[r]]++;
        }

        /// <summary>SGA <c>getExtCount</c>: counts of the symbols in rows [lo, hi].</summary>
        public void ExtCount(FmIv iv, Span<int> counts)
        {
            Span<int> a = stackalloc int[5];
            FullOcc(iv.Lo - 1, a);
            FullOcc(iv.Hi, counts);
            for (int b = 0; b < 5; b++) counts[b] -= a[b];
        }
    }

    private static void FmInitInterval(ref FmIv iv, int b, FmBwt bwt)
    {
        iv.Lo = bwt.Pc(b);
        iv.Hi = iv.Lo + bwt.Occ(b, bwt.Length - 1) - 1;
    }

    private static FmPair FmInitPair(int b, FmBwt bwt, FmBwt rbwt)
    {
        var p = new FmPair();
        FmInitInterval(ref p.L, b, bwt);
        FmInitInterval(ref p.R, b, rbwt);
        return p;
    }

    /// <summary><c>BWTAlgorithms::updateInterval</c>.</summary>
    private static void FmUpdateInterval(ref FmIv iv, int b, FmBwt bwt)
    {
        int pb = bwt.Pc(b);
        int lo = pb + bwt.Occ(b, iv.Lo - 1);
        int hi = pb + bwt.Occ(b, iv.Hi) - 1;
        iv.Lo = lo;
        iv.Hi = hi;
    }

    private static int FmLessThan(ReadOnlySpan<int> l, ReadOnlySpan<int> u, int b)
    {
        int s = 0;
        for (int i = 0; i < b; i++) s += u[i] - l[i];
        return s;
    }

    /// <summary><c>updateBothL(pair, b, pBWT, l, u)</c> with the occurrence counts of rows lower−1 and upper of <c>pair.L</c>.</summary>
    private static void FmUpdateBothL(ref FmPair p, int b, FmBwt bwt, ReadOnlySpan<int> l, ReadOnlySpan<int> u)
    {
        p.R.Lo += FmLessThan(l, u, b);
        p.R.Hi = p.R.Lo + (u[b] - l[b]) - 1;
        int pb = bwt.Pc(b);
        p.L.Lo = pb + l[b];
        p.L.Hi = pb + u[b] - 1;
    }

    private static void FmUpdateBothL(ref FmPair p, int b, FmBwt bwt)
    {
        Span<int> l = stackalloc int[5], u = stackalloc int[5];
        bwt.FullOcc(p.L.Lo - 1, l);
        bwt.FullOcc(p.L.Hi, u);
        FmUpdateBothL(ref p, b, bwt, l, u);
    }

    /// <summary><c>updateBothR</c>: the right extension; the counts are those of rows lower−1 and upper of <c>pair.R</c> in the reverse BWT.</summary>
    private static void FmUpdateBothR(ref FmPair p, int b, FmBwt rbwt, ReadOnlySpan<int> l, ReadOnlySpan<int> u)
    {
        p.L.Lo += FmLessThan(l, u, b);
        p.L.Hi = p.L.Lo + (u[b] - l[b]) - 1;
        int pb = rbwt.Pc(b);
        p.R.Lo = pb + l[b];
        p.R.Hi = pb + u[b] - 1;
    }

    private static void FmUpdateBothR(ref FmPair p, int b, FmBwt rbwt)
    {
        Span<int> l = stackalloc int[5], u = stackalloc int[5];
        rbwt.FullOcc(p.R.Lo - 1, l);
        rbwt.FullOcc(p.R.Hi, u);
        FmUpdateBothR(ref p, b, rbwt, l, u);
    }

    // ---------------------------------------------------------------- FM-index over a read set (sga index)

    /// <summary>
    /// The FM-index SGA builds with <c>sga index</c> (Simpson &amp; Durbin 2010): the BWT of the '$'-terminated reads (<c>$ &lt; A &lt; C &lt; G &lt; T</c>;
    /// read-start suffixes that are equal up to '$' are ordered by read id) and the BWT of the reversed reads (<c>.rbwt</c>), with occurrence counts and backward search
    /// (<c>BWTAlgorithms::findInterval</c>, <c>countSequenceOccurrences</c> — both strands are counted by also searching the reverse complement).
    /// </summary>
    public sealed class ReadFmIndex
    {
        internal ReadSuffixArray ForwardSuffixArray { get; }
        internal ReadSuffixArray ReverseSuffixArray { get; }
        internal FmBwt Forward { get; }
        internal FmBwt Reverse { get; }

        /// <summary>Number of reads.</summary>
        public int ReadCount { get; }

        /// <summary>Builds the forward and reverse index over <paramref name="reads"/> (case-insensitive; A, C, G, T only).</summary>
        public ReadFmIndex(IReadOnlyList<string> reads)
        {
            ArgumentNullException.ThrowIfNull(reads);
            RequireNoNullReads(reads, nameof(reads));
            ReadCount = reads.Count;
            var folded = new string[reads.Count];
            var reversed = new string[reads.Count];
            for (int i = 0; i < folded.Length; i++)
            {
                folded[i] = SequenceCase.ToUpperAscii(reads[i]);
                foreach (char c in folded[i]) FmCode(c);
                var chars = folded[i].ToCharArray();
                Array.Reverse(chars);
                reversed[i] = new string(chars);
            }

            ForwardSuffixArray = new ReadSuffixArray(folded);
            ReverseSuffixArray = new ReadSuffixArray(reversed);
            Forward = new FmBwt(ForwardSuffixArray);
            Reverse = new FmBwt(ReverseSuffixArray);
        }

        /// <summary>The BWT string of the reads (<c>$</c> = read boundary).</summary>
        public string Bwt => Forward.ToText();

        /// <summary>The BWT string of the reversed reads.</summary>
        public string ReverseBwt => Reverse.ToText();

        /// <summary>Suffix array of the forward index: for every row (read, offset) of the suffix; the terminator suffix of read r has offset |r|.</summary>
        public IReadOnlyList<(int Read, int Offset)> SuffixArray
        {
            get
            {
                var list = new (int, int)[Forward.Length];
                for (int row = 0; row < list.Length; row++)
                {
                    var (r, o, _) = Forward.SuffixAt(row, ForwardSuffixArray);
                    list[row] = (r, o);
                }

                return list;
            }
        }

        /// <summary>
        /// Backward search (<c>findInterval</c>): the rows [Lower, Upper] of the suffix array that start with <paramref name="pattern"/>
        /// (Lower &gt; Upper when it does not occur). The pattern must contain only A, C, G, T.
        /// </summary>
        public (int Lower, int Upper) FindInterval(string pattern)
        {
            ArgumentException.ThrowIfNullOrEmpty(pattern);
            string p = SequenceCase.ToUpperAscii(pattern);
            var iv = new FmIv();
            FmInitInterval(ref iv, FmCode(p[^1]), Forward);
            for (int j = p.Length - 2; j >= 0 && iv.IsValid; j--)
                FmUpdateInterval(ref iv, FmCode(p[j]), Forward);
            return (iv.Lo, iv.Hi);
        }

        /// <summary>Occurrences of <paramref name="pattern"/> as a substring of the reads (forward strand only).</summary>
        public int CountOccurrences(string pattern)
        {
            var (lo, hi) = FindInterval(pattern);
            return hi >= lo ? hi - lo + 1 : 0;
        }

        /// <summary>Occurrences of the pattern including its reverse complement (<c>countSequenceOccurrences</c>).</summary>
        public int CountOccurrencesBothStrands(string pattern)
            => CountOccurrences(pattern) + CountOccurrences(ReverseComplement(SequenceCase.ToUpperAscii(pattern)));
    }

    // ---------------------------------------------------------------- overlap blocks (OverlapBlock.h)

    private sealed class FmHistNode
    {
        public readonly FmHistNode? Parent;
        public readonly int Pos;
        public readonly int Base;

        public FmHistNode(FmHistNode? parent, int pos, int @base)
        {
            Parent = parent;
            Pos = pos;
            Base = @base;
        }
    }

    private sealed class FmBlock
    {
        public FmPair Ranges, RawRanges;
        public int OverlapLen, NumDiff;
        public bool QueryRev, TargetRev, QueryComp;
        public bool IsEliminated;
        public List<(int Pos, int Base)> Back = new();
        public List<(int Pos, int Base)> Forward = new();

        public FmBlock Clone()
        {
            var c = (FmBlock)MemberwiseClone();
            c.Back = new List<(int, int)>(Back);
            c.Forward = new List<(int, int)>(Forward);
            return c;
        }

        /// <summary>OverlapBlock::getExtensionBWT: the BWT opposite to the one the backward search used.</summary>
        public FmBwt ExtensionBwt(FmBwt bwt, FmBwt rbwt) => TargetRev ? bwt : rbwt;

        /// <summary>OverlapBlock::getCanonicalExtCount (counts in the frame of the query read).</summary>
        public void CanonicalExtCount(FmBwt bwt, FmBwt rbwt, Span<int> counts)
        {
            ExtensionBwt(bwt, rbwt).ExtCount(Ranges.R, counts);
            if (QueryComp)
            {
                (counts[1], counts[4]) = (counts[4], counts[1]);
                (counts[2], counts[3]) = (counts[3], counts[2]);
            }
        }
    }

    private static bool FmHasDnaChar(ReadOnlySpan<int> c) => c[1] + c[2] + c[3] + c[4] > 0;

    private static bool FmHasUniqueDnaChar(ReadOnlySpan<int> c)
    {
        int nonzero = 0;
        for (int i = 1; i < 5; i++) if (c[i] > 0) nonzero++;
        return nonzero == 1;
    }

    private static int FmUniqueDnaChar(ReadOnlySpan<int> c)
    {
        for (int i = 1; i < 5; i++) if (c[i] > 0) return i;
        return 0;
    }

    // Util.h isErrorRateAcceptable: tolerance = (double)0.000001f
    private static bool FmErrorRateAcceptable(double er, double threshold) => er - (double)0.000001f <= threshold;

    private static FmBlock FmNewBlock(FmPair ranges, FmPair raw, int overlapLen, int numDiff, bool queryRev, bool targetRev, bool queryComp)
        => new() { Ranges = ranges, RawRanges = raw, OverlapLen = overlapLen, NumDiff = numDiff, QueryRev = queryRev, TargetRev = targetRev, QueryComp = queryComp };

    // ---------------------------------------------------------------- removeSubMaximalBlocks / resolveOverlap

    private static void FmSortByLeft(List<FmBlock> list)
    {
        // std::list::sort is stable
        var sorted = list.Select((b, i) => (b, i)).OrderBy(x => x.b.Ranges.L.Lo).ThenBy(x => x.i).Select(x => x.b).ToList();
        list.Clear();
        list.AddRange(sorted);
    }

    private static void FmRemoveSubMaximalBlocks(List<FmBlock> list, FmBwt bwt, FmBwt rbwt)
    {
        if (list.Count == 0) return;
        FmSortByLeft(list);
        int iter = 0;
        while (iter < list.Count)
        {
            int next = iter + 1;
            if (next >= list.Count) break;
            var a = list[iter];
            var b = list[next];
            bool intersect = !(b.Ranges.L.Lo > a.Ranges.L.Hi || a.Ranges.L.Lo > b.Ranges.L.Hi);
            if (intersect)
            {
                var resolved = FmResolveOverlap(a, b, bwt, rbwt);
                list.RemoveAt(next);
                list.RemoveAt(iter);
                list.AddRange(resolved);   // merge(resolved, sortIntervalLeft): existing elements first on ties
                FmSortByLeft(list);
                iter = 0;
            }
            else
            {
                iter++;
            }
        }
    }

    private static List<FmBlock> FmResolveOverlap(FmBlock a, FmBlock b, FmBwt bwt, FmBwt rbwt)
    {
        var outList = new List<FmBlock>();
        if (a.OverlapLen == b.OverlapLen)
        {
            if (a.Ranges.L.Lo == b.Ranges.L.Lo && a.Ranges.L.Hi == b.Ranges.L.Hi)
            {
                outList.Add(a);
                return outList;
            }

            throw new InvalidOperationException("Overlap blocks with the same length do not have the same coordinates (SGA resolveOverlap).");
        }

        FmBlock higher = a.OverlapLen > b.OverlapLen ? a : b;
        FmBlock lower = a.OverlapLen > b.OverlapLen ? b : a;
        outList.Add(higher);

        if (lower.Ranges.L.Lo < higher.Ranges.L.Lo || lower.Ranges.L.Hi > higher.Ranges.L.Hi)
        {
            var usedMap = new Dictionary<int, int>();
            for (int j = lower.Ranges.R.Lo; j <= lower.Ranges.R.Hi; j++)
            {
                var tracing = new FmIv { Lo = j, Hi = j };
                var update = lower.RawRanges;
                bool done = false;
                while (!done)
                {
                    int traceBase = rbwt.Char(tracing.Lo);
                    if (traceBase == 0)
                    {
                        FmUpdateBothL(ref update, 0, bwt);
                        done = true;
                    }

                    FmUpdateInterval(ref tracing, traceBase, rbwt);
                    FmUpdateBothR(ref update, traceBase, rbwt);
                }

                int found;
                if (update.L.Lo == update.L.Hi)
                {
                    found = update.L.Lo;
                }
                else
                {
                    int basePos = update.L.Lo;
                    if (usedMap.TryGetValue(basePos, out int used))
                    {
                        found = used;
                        usedMap[basePos]++;
                    }
                    else
                    {
                        found = basePos;
                        usedMap[basePos] = basePos + 1;
                    }
                }

                if (found > higher.Ranges.L.Hi || found < higher.Ranges.L.Lo)
                {
                    var split = lower.Clone();
                    split.Ranges = new FmPair { L = new FmIv { Lo = found, Hi = found }, R = new FmIv { Lo = j, Hi = j } };
                    outList.Add(split);
                }
            }
        }

        FmSortByLeft(outList);
        return outList;
    }

    // ---------------------------------------------------------------- exact search (findOverlapBlocksExact)

    private static void FmFindOverlapBlocksExact(
        int[] w, FmBwt bwt, FmBwt rbwt, bool queryRev, bool targetRev, bool queryComp, int minOverlap,
        List<FmBlock> overlapList, List<FmBlock> containList, ref bool isSubstring)
    {
        int l = w.Length;
        int start = l - 1;
        var ranges = FmInitPair(w[start], bwt, rbwt);
        for (int i = start - 1; i >= 1; i--)
        {
            if (!ranges.IsValid) return;            // an empty interval stays empty (every later probe is invalid)
            FmUpdateBothL(ref ranges, w[i], bwt);
            int overlapLen = l - i;
            if (overlapLen >= minOverlap)
            {
                var probe = ranges;
                FmUpdateBothL(ref probe, 0, bwt);
                if (probe.R.IsValid)
                    overlapList.Add(FmNewBlock(probe, ranges, overlapLen, 0, queryRev, targetRev, queryComp));
            }
        }

        if (!ranges.IsValid) return;
        if (l >= 2) FmUpdateBothL(ref ranges, w[0], bwt);
        if (!ranges.IsValid) return;

        Span<int> left = stackalloc int[5], right = stackalloc int[5];
        bwt.ExtCount(ranges.L, left);
        rbwt.ExtCount(ranges.R, right);
        if (FmHasDnaChar(left) || FmHasDnaChar(right))
        {
            isSubstring = true;
        }
        else
        {
            var probe = ranges;
            FmUpdateBothL(ref probe, 0, bwt);
            if (probe.IsValid)
            {
                FmUpdateBothR(ref probe, 0, rbwt);
                containList.Add(FmNewBlock(probe, ranges, w.Length, 0, queryRev, targetRev, queryComp));
            }
        }
    }

    private static void FmRemoveContainmentBlocks(int readLen, List<FmBlock> list) => list.RemoveAll(b => b.OverlapLen == readLen);

    // ---------------------------------------------------------------- irreducible blocks, exact mode (_processIrreducibleBlocksExactIterative)

    private static void FmUpdateRangesRight(FmBwt bwt, FmBwt rbwt, List<FmBlock> list, int canonicalBase)
    {
        for (int i = 0; i < list.Count;)
        {
            var b = list[i];
            int rel = b.QueryComp ? FmComplement(canonicalBase) : canonicalBase;
            FmUpdateBothR(ref b.Ranges, rel, b.ExtensionBwt(bwt, rbwt));
            if (!b.Ranges.IsValid)
            {
                list.RemoveAt(i);
            }
            else
            {
                b.Forward.Add((b.Forward.Count, canonicalBase));
                i++;
            }
        }
    }

    private static void FmIrreducibleExact(FmBwt bwt, FmBwt rbwt, List<FmBlock> inList, List<FmBlock> final)
    {
        if (inList.Count == 0) return;
        var groups = new List<List<FmBlock>> { inList.Select(b => b.Clone()).ToList() };
        Span<int> ext = stackalloc int[5], tmp = stackalloc int[5], test = stackalloc int[5];
        while (groups.Count > 0)
        {
            var incoming = new List<List<FmBlock>>();
            var keep = new List<List<FmBlock>>();
            foreach (var cur in groups)
            {
                bool erase = false;
                int topLen = cur[0].OverlapLen;
                ext.Clear();
                int bi = 0;
                while (bi < cur.Count && cur[bi].OverlapLen == topLen)
                {
                    cur[bi].CanonicalExtCount(bwt, rbwt, tmp);
                    for (int s = 0; s < 5; s++) ext[s] += tmp[s];
                    bi++;
                }

                if (ext[0] > 0)
                {
                    for (int t = 0; t < cur.Count && cur[t].OverlapLen == topLen; t++)
                    {
                        cur[t].CanonicalExtCount(bwt, rbwt, test);
                        if (test[0] == 0)
                            throw new InvalidOperationException("A substring read was found during the irreducible overlap computation; remove contained reads first (SGA: run sga rmdup).");
                        var branched = cur[t].Clone();
                        FmUpdateBothR(ref branched.Ranges, 0, branched.ExtensionBwt(bwt, rbwt));
                        final.Add(branched);
                    }

                    erase = true;
                }
                else
                {
                    for (; bi < cur.Count; bi++)
                    {
                        cur[bi].CanonicalExtCount(bwt, rbwt, tmp);
                        for (int s = 0; s < 5; s++) ext[s] += tmp[s];
                    }

                    if (FmHasUniqueDnaChar(ext))
                    {
                        FmUpdateRangesRight(bwt, rbwt, cur, FmUniqueDnaChar(ext));
                    }
                    else
                    {
                        for (int b = 1; b <= 4; b++)
                        {
                            if (ext[b] > 0)
                            {
                                var branched = cur.Select(x => x.Clone()).ToList();
                                FmUpdateRangesRight(bwt, rbwt, branched, b);
                                incoming.Add(branched);
                                erase = true;
                            }
                        }
                    }
                }

                if (!erase) keep.Add(cur);
            }

            keep.AddRange(incoming);
            groups = keep;
        }
    }

    // ---------------------------------------------------------------- inexact search (findOverlapBlocksInexact)

    private sealed class FmSeed
    {
        public int Left, Right, SeedLen, Z, MaxDiff;
        public bool DirRight = true;
        public FmPair Ranges;
        public FmHistNode? History;

        public int Length => Right - Left + 1;
        public bool IsSeed => Length < SeedLen;
        public bool AllowMismatches => Z < MaxDiff;
        public double ErrorRate => (double)Z / Length;
        public FmSeed Clone() => (FmSeed)MemberwiseClone();
    }

    private static List<(int Pos, int Base)> FmHistoryVector(FmHistNode? node)
    {
        var list = new List<(int, int)>();
        for (var c = node; c != null && c.Pos >= 0; c = c.Parent) list.Add((c.Pos, c.Base));
        return list;
    }

    private static void FmCalculateSeedParameters(int readLen, int minOverlap, double errorRate, out int seedLength, out int seedStride)
    {
        int maxDiffHigh = (int)(errorRate * readLen);
        if (maxDiffHigh > 0)
        {
            int maxDiffLow = (int)(errorRate * minOverlap);
            if (maxDiffLow == 0) maxDiffLow = 1;
            int seedRegionLength = (int)Math.Ceiling(maxDiffLow / errorRate);
            int numSeedsLow = maxDiffLow + 1;
            seedLength = seedRegionLength / numSeedsLow;
            if (seedLength > minOverlap) seedLength = minOverlap;
        }
        else
        {
            seedLength = minOverlap;
        }

        seedStride = seedLength;
    }

    private static void FmExtendSeedInexactRight(FmSeed seed, int[] w, FmBwt rbwt, List<FmSeed> next)
    {
        if (seed.Right == w.Length - 1)
        {
            seed.DirRight = false;
            next.Add(seed);
            return;
        }

        seed.Right++;
        if (!seed.AllowMismatches)
        {
            FmUpdateBothR(ref seed.Ranges, w[seed.Right], rbwt);
            if (seed.Ranges.R.IsValid) next.Add(seed);
            return;
        }

        Span<int> lower = stackalloc int[5], upper = stackalloc int[5];
        rbwt.FullOcc(seed.Ranges.R.Lo - 1, lower);
        rbwt.FullOcc(seed.Ranges.R.Hi, upper);
        for (int b = 1; b <= 4; b++)
        {
            var probe = seed.Ranges;
            FmUpdateBothR(ref probe, b, rbwt, lower, upper);
            if (!probe.R.IsValid) continue;
            var branched = seed.Clone();
            branched.Ranges = probe;
            if (b != w[seed.Right])
            {
                branched.Z++;
                branched.History = new FmHistNode(seed.History, w.Length - seed.Right, b);
            }

            next.Add(branched);
        }
    }

    private static void FmExtendSeedInexactLeft(FmSeed seed, int[] w, FmBwt bwt, List<FmSeed> next)
    {
        seed.Left--;
        if (seed.Left < 0) return;
        if (!seed.AllowMismatches)
        {
            FmUpdateBothL(ref seed.Ranges, w[seed.Left], bwt);
            if (seed.Ranges.L.IsValid) next.Add(seed);
            return;
        }

        Span<int> lower = stackalloc int[5], upper = stackalloc int[5];
        bwt.FullOcc(seed.Ranges.L.Lo - 1, lower);
        bwt.FullOcc(seed.Ranges.L.Hi, upper);
        for (int b = 1; b <= 4; b++)
        {
            var probe = seed.Ranges;
            FmUpdateBothL(ref probe, b, bwt, lower, upper);
            if (!probe.L.IsValid) continue;
            var branched = seed.Clone();
            branched.Ranges = probe;
            if (b != w[seed.Left])
            {
                branched.Z++;
                branched.History = new FmHistNode(seed.History, w.Length - seed.Left, b);
            }

            next.Add(branched);
        }
    }

    private static bool FmFindOverlapBlocksInexact(
        int[] w, FmBwt bwt, FmBwt rbwt, bool queryRev, bool targetRev, bool queryComp, int minOverlap,
        double errorRate, int seedLength, int seedStride, int maxSeeds,
        List<FmBlock> overlapList, List<FmBlock> containList, ref bool isSubstring)
    {
        int len = w.Length;
        int overlapRegionLeft = len - minOverlap;
        int actualSeedLength = seedLength, actualSeedStride = seedStride;
        if (actualSeedLength == 0)
            FmCalculateSeedParameters(len, minOverlap, errorRate, out actualSeedLength, out actualSeedStride);

        // createSearchSeeds
        var curr = new List<FmSeed>();
        int maxDiffHigh = (int)(errorRate * len);
        for (int seedStart = len - actualSeedLength; seedStart >= 0; seedStart -= actualSeedStride)
        {
            curr.Add(new FmSeed
            {
                Left = seedStart, Right = seedStart, DirRight = true, SeedLen = actualSeedLength, Z = 0, MaxDiff = maxDiffHigh,
                History = new FmHistNode(null, -1, 0), Ranges = FmInitPair(w[seedStart], bwt, rbwt),
            });
            if (maxDiffHigh == 0) break;
        }

        // extendSeedsExactRight
        var next = new List<FmSeed>();
        foreach (var s0 in curr)
        {
            var align = s0.Clone();
            bool valid = true;
            while (align.IsSeed)
            {
                align.Right++;
                FmUpdateBothR(ref align.Ranges, w[align.Right], rbwt);
                if (!align.Ranges.R.IsValid) { valid = false; break; }
            }

            if (valid) next.Add(align);
        }

        (curr, next) = (next, curr);
        next.Clear();

        var working = new List<FmBlock>();
        int numSteps = 0;
        bool fail = false;
        Span<int> left = stackalloc int[5], right = stackalloc int[5];
        while (curr.Count > 0)
        {
            if (maxSeeds != -1 && curr.Count > maxSeeds) { fail = true; break; }
            foreach (var align in curr)
            {
                if (align.Right == len - 1)
                {
                    double alignError = align.ErrorRate;
                    if (align.Left <= overlapRegionLeft && FmErrorRateAcceptable(alignError, errorRate))
                    {
                        int overlapLen = len - align.Left;
                        var probe = align.Ranges;
                        FmUpdateBothL(ref probe, 0, bwt);
                        if (probe.R.IsValid)
                        {
                            var nb = FmNewBlock(probe, align.Ranges, overlapLen, align.Z, queryRev, targetRev, queryComp);
                            nb.Back = FmNormalizeHistory(FmHistoryVector(align.History), queryComp);
                            working.Add(nb);
                        }
                    }

                    if (align.Left == 0)
                    {
                        bwt.ExtCount(align.Ranges.L, left);
                        rbwt.ExtCount(align.Ranges.R, right);
                        if (FmHasDnaChar(left) || FmHasDnaChar(right)) isSubstring = true;
                    }
                }

                if (align.DirRight) FmExtendSeedInexactRight(align, w, rbwt, next);
                else FmExtendSeedInexactLeft(align, w, bwt, next);
            }

            curr.Clear();
            (curr, next) = (next, curr);

            if (numSteps % actualSeedStride == 0)
            {
                // std::sort(compareLeftRange) + std::unique(equalLeftRange). Seeds with the same left range can differ (offset, mismatches; frequent in repeats) and std::unique
                // keeps the first one in the order of libstdc++'s unstable introsort, so that order is part of the result.
                LibstdcxxSort.Sort(curr, (a, b) => a.Ranges.L.Lo != b.Ranges.L.Lo ? a.Ranges.L.Lo < b.Ranges.L.Lo : a.Ranges.L.Hi < b.Ranges.L.Hi);
                int kept = 0;
                for (int i = 0; i < curr.Count; i++)
                {
                    var s = curr[i];
                    if (kept == 0 || curr[kept - 1].Ranges.L.Lo != s.Ranges.L.Lo || curr[kept - 1].Ranges.L.Hi != s.Ranges.L.Hi)
                        curr[kept++] = s;
                }

                curr.RemoveRange(kept, curr.Count - kept);
            }

            numSteps++;
        }

        if (!fail)
        {
            FmRemoveSubMaximalBlocks(working, bwt, rbwt);
            var contained = new List<FmBlock>();
            foreach (var b in working)
                (b.OverlapLen == len ? contained : overlapList).Add(b);
            // terminateContainedBlocks: iter->getExtensionBWT(m_pBWT, m_pRevBWT) with the class members, not with this call's (possibly swapped) arguments. The call is
            // swapped exactly when TargetRev, so the extension BWT (TargetRev ? m_pBWT : m_pRevBWT) is always the second argument.
            foreach (var b in contained)
                FmUpdateBothR(ref b.Ranges, 0, rbwt);
            containList.AddRange(contained);
        }

        return !fail;
    }

    private static List<(int Pos, int Base)> FmNormalizeHistory(List<(int Pos, int Base)> h, bool complement)
    {
        var sorted = h.OrderBy(x => x.Pos).ToList();
        if (complement)
            for (int i = 0; i < sorted.Count; i++) sorted[i] = (sorted[i].Pos, FmComplement(sorted[i].Base));
        return sorted;
    }

    // ---------------------------------------------------------------- irreducible blocks, inexact mode

    private static int FmCountDifferences(List<(int Pos, int Base)> a, List<(int Pos, int Base)> b, int maxPos)
    {
        int i = 0, j = 0, count = 0;
        while (i < a.Count && j < b.Count)
        {
            var ia = a[i];
            var ib = b[j];
            if (ia.Pos > maxPos || ib.Pos > maxPos) break;
            if (ia.Pos == ib.Pos)
            {
                if (ia.Base != ib.Base) count++;
                i++;
                j++;
            }
            else if (ia.Pos < ib.Pos)
            {
                count++;
                i++;
            }
            else
            {
                count++;
                j++;
            }
        }

        while (i < a.Count && a[i].Pos <= maxPos) { count++; i++; }
        while (j < b.Count && b[j].Pos <= maxPos) { count++; j++; }
        return count;
    }

    private static double FmBlockErrorRate(FmBlock terminal, FmBlock other)
    {
        int backMax = Math.Min(terminal.OverlapLen, other.OverlapLen);
        int backwardsDiff = FmCountDifferences(terminal.Back, other.Back, backMax);
        int forwardLen = terminal.Forward.Count;
        int forwardMax = forwardLen - 1;
        int forwardDiff = FmCountDifferences(terminal.Forward, other.Forward, forwardMax);
        int transOverlapLength = backMax + forwardLen;
        return (double)(backwardsDiff + forwardDiff) / transOverlapLength;
    }

    private static void FmExtendActiveBlocksRight(FmBwt bwt, FmBwt rbwt, List<FmBlock> active, List<FmBlock> terminal)
    {
        var result = new List<FmBlock>(active.Count);
        Span<int> ext = stackalloc int[5];
        foreach (var blk in active)
        {
            blk.CanonicalExtCount(bwt, rbwt, ext);
            if (ext[0] > 0 && blk.Forward.Count > 0)
            {
                var branched = blk.Clone();
                FmUpdateBothR(ref branched.Ranges, 0, branched.ExtensionBwt(bwt, rbwt));
                terminal.Add(branched);
            }

            int currExtension = blk.Forward.Count;
            if (FmHasUniqueDnaChar(ext))
            {
                int canonical = FmUniqueDnaChar(ext);
                int blockBase = blk.QueryComp ? FmComplement(canonical) : canonical;
                FmUpdateBothR(ref blk.Ranges, blockBase, blk.ExtensionBwt(bwt, rbwt));
                blk.Forward.Add((currExtension, canonical));
                result.Add(blk);
            }
            else
            {
                for (int canonical = 1; canonical <= 4; canonical++)
                {
                    if (ext[canonical] == 0) continue;
                    int blockBase = blk.QueryComp ? FmComplement(canonical) : canonical;
                    var branched = blk.Clone();
                    FmUpdateBothR(ref branched.Ranges, blockBase, branched.ExtensionBwt(bwt, rbwt));
                    branched.Forward.Add((currExtension, canonical));
                    result.Add(branched);
                }
            }
        }

        active.Clear();
        active.AddRange(result);
    }

    private static void FmIrreducibleInexact(FmBwt bwt, FmBwt rbwt, double errorRate, List<FmBlock> activeIn, List<FmBlock> final)
    {
        if (activeIn.Count == 0) return;
        var active = activeIn;
        bool allEliminated = false;
        while (active.Count > 0 && !allEliminated)
        {
            var terminalList = new List<FmBlock>();
            FmExtendActiveBlocksRight(bwt, rbwt, active, terminalList);
            foreach (var term in terminalList)
            {
                allEliminated = true;
                foreach (var act in active)
                {
                    if (act.IsEliminated) continue;
                    double inferred = FmBlockErrorRate(term, act);
                    if (act.OverlapLen < term.OverlapLen && FmErrorRateAcceptable(inferred, errorRate))
                        act.IsEliminated = true;
                    else
                        allEliminated = false;
                }

                if (!term.IsEliminated) final.Add(term);
            }
        }

        active.Clear();
    }

    private static void FmComputeIrreducible(FmBwt bwt, FmBwt rbwt, bool exactMode, double errorRate, List<FmBlock> list, List<FmBlock> final)
    {
        // processIrreducibleBlocks requires the list in descending overlap order (stable, as std::list::sort)
        var sorted = list.Select((b, i) => (b, i)).OrderByDescending(x => x.b.OverlapLen).ThenBy(x => x.i).Select(x => x.b).ToList();
        if (exactMode) FmIrreducibleExact(bwt, rbwt, sorted, final);
        else FmIrreducibleInexact(bwt, rbwt, errorRate, sorted, final);
        list.Clear();
    }

    // ---------------------------------------------------------------- per read (overlapReadExact / overlapReadInexact)

    private static List<FmBlock> FmOverlapReadExact(
        int[] seq, FmBwt bwt, FmBwt rbwt, int minOverlap, bool irreducible, bool bothStrands, ref bool isSubstring)
    {
        var output = new List<FmBlock>();
        var sufFwd = new List<FmBlock>(); var sufRev = new List<FmBlock>();
        var preFwd = new List<FmBlock>(); var preRev = new List<FmBlock>();
        var fwdContain = new List<FmBlock>(); var revContain = new List<FmBlock>();
        int[] comp = seq.Select(FmComplement).ToArray();
        int[] rc = comp.Reverse().ToArray();
        int[] rev = seq.Reverse().ToArray();
        var (swappedFirst, swappedSecond) = (rbwt, bwt);

        // sufPreAF (queryRev, targetRev, queryComp) = (F,F,F); prePreAF = (F,T,T); sufSufAF = (T,F,T); preSufAF = (T,T,F)
        FmFindOverlapBlocksExact(seq, bwt, rbwt, false, false, false, minOverlap, sufFwd, fwdContain, ref isSubstring);
        if (bothStrands)
        {
            FmFindOverlapBlocksExact(comp, swappedFirst, swappedSecond, false, true, true, minOverlap, sufRev, revContain, ref isSubstring);
            FmFindOverlapBlocksExact(rc, bwt, rbwt, true, false, true, minOverlap, preFwd, fwdContain, ref isSubstring);
            FmFindOverlapBlocksExact(rev, swappedFirst, swappedSecond, true, true, false, minOverlap, preRev, revContain, ref isSubstring);
        }

        sufFwd.AddRange(fwdContain); preFwd.AddRange(fwdContain);
        sufRev.AddRange(revContain); preRev.AddRange(revContain);
        FmRemoveSubMaximalBlocks(sufFwd, bwt, rbwt);
        FmRemoveSubMaximalBlocks(preFwd, bwt, rbwt);
        FmRemoveSubMaximalBlocks(sufRev, swappedFirst, swappedSecond);
        FmRemoveSubMaximalBlocks(preRev, swappedFirst, swappedSecond);
        FmRemoveContainmentBlocks(seq.Length, sufFwd);
        FmRemoveContainmentBlocks(seq.Length, preFwd);
        FmRemoveContainmentBlocks(seq.Length, sufRev);
        FmRemoveContainmentBlocks(seq.Length, preRev);
        sufFwd.AddRange(sufRev);
        preFwd.AddRange(preRev);
        output.AddRange(fwdContain);
        output.AddRange(revContain);
        if (irreducible)
        {
            FmComputeIrreducible(bwt, rbwt, true, 0, sufFwd, output);
            FmComputeIrreducible(bwt, rbwt, true, 0, preFwd, output);
        }
        else
        {
            output.AddRange(sufFwd);
            output.AddRange(preFwd);
        }

        return output;
    }

    private static List<FmBlock>? FmOverlapReadInexact(
        int[] seq, FmBwt bwt, FmBwt rbwt, int minOverlap, double errorRate, bool irreducible, bool bothStrands,
        int seedLength, int seedStride, int maxSeeds, ref bool isSubstring)
    {
        var output = new List<FmBlock>();
        var working = new List<FmBlock>();
        var (swappedFirst, swappedSecond) = (rbwt, bwt);
        int[] comp = seq.Select(FmComplement).ToArray();
        int[] rc = comp.Reverse().ToArray();
        int[] rev = seq.Reverse().ToArray();

        bool valid = FmFindOverlapBlocksInexact(seq, bwt, rbwt, false, false, false, minOverlap, errorRate, seedLength, seedStride, maxSeeds, working, output, ref isSubstring);
        if (valid && bothStrands)
            valid = FmFindOverlapBlocksInexact(comp, swappedFirst, swappedSecond, false, true, true, minOverlap, errorRate, seedLength, seedStride, maxSeeds, working, output, ref isSubstring);
        if (valid)
        {
            if (irreducible) FmComputeIrreducible(bwt, rbwt, false, errorRate, working, output);
            else { output.AddRange(working); working.Clear(); }
        }

        if (valid && bothStrands)
        {
            valid = FmFindOverlapBlocksInexact(rc, bwt, rbwt, true, false, true, minOverlap, errorRate, seedLength, seedStride, maxSeeds, working, output, ref isSubstring);
            if (valid)
                valid = FmFindOverlapBlocksInexact(rev, swappedFirst, swappedSecond, true, true, false, minOverlap, errorRate, seedLength, seedStride, maxSeeds, working, output, ref isSubstring);
            if (valid)
            {
                if (irreducible) FmComputeIrreducible(bwt, rbwt, false, errorRate, working, output);
                else { output.AddRange(working); working.Clear(); }
            }
        }

        return valid ? output : null;
    }

    // ---------------------------------------------------------------- driver

    /// <summary>
    /// SGA <c>sga overlap</c> over a read set: every read is searched against the FM-index of all reads (<see cref="ReadFmIndex"/>) with the four
    /// SGA queries (suffix → prefix, prefix → suffix, forward / reverse), the matching prefixes are collected as overlap blocks (suffix-array
    /// intervals of the forward and the reverse BWT), sub-maximal blocks are removed (<c>removeSubMaximalBlocks</c>, the longest overlap per target
    /// read), and — with <see cref="FmOverlapOptions.IrreducibleOnly"/> — transitive blocks are dropped (<c>processIrreducibleBlocks</c>).
    /// With <paramref name="errorRate"/> ≤ 0.0001 (SGA <c>setExactModeOverlap</c>) the exact algorithm runs (<c>findOverlapBlocksExact</c>), else the seeded
    /// mismatch search (<c>findOverlapBlocksInexact</c>: seed length from <c>calculateSeedParameters</c> unless given; overlaps with ≤ errorRate · length mismatches).
    /// </summary>
    /// <param name="reads">Reads over A, C, G, T (case-insensitive). Overlaps are reported for reads of at least <paramref name="minOverlap"/> bases.</param>
    /// <param name="minOverlap">SGA <c>-m</c> (default 45); at least 2 (SGA's exact search starts at 2-base suffixes).</param>
    /// <param name="errorRate">SGA <c>-e</c>: mismatches per overlap length (0 = exact).</param>
    /// <param name="options">See <see cref="FmOverlapOptions"/>.</param>
    /// <remarks>
    /// Overlaps between the two orientations of one read are not reported, nor are overlaps that cover a whole read (containments are reported in
    /// <see cref="FmOverlapResult.IsSubstring"/> / <see cref="FmOverlapResult.Identical"/>). The irreducible filter requires a substring-free set
    /// (SGA: <c>sga rmdup</c>; SGA aborts with "substring read found" when it notices one, here <see cref="InvalidOperationException"/>).
    /// </remarks>
    /// <exception cref="ArgumentException">A read contains a base other than A, C, G, T.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 1 or <paramref name="errorRate"/> outside [0, 1).</exception>
    public static FmOverlapResult FindOverlapsFmIndex(
        IReadOnlyList<string> reads, int minOverlap = 45, double errorRate = 0.0, FmOverlapOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfLessThan(minOverlap, 2);   // SGA's exact search probes suffixes of at least 2 bases (findOverlapBlocksExact: i <= l - 2)
        if (double.IsNaN(errorRate) || errorRate < 0 || errorRate >= 1)
            throw new ArgumentOutOfRangeException(nameof(errorRate), errorRate, "The error rate must be in [0, 1).");
        options ??= new FmOverlapOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(options.SeedLength);
        var index = new ReadFmIndex(reads);
        return FindOverlapsFmIndex(index, reads, minOverlap, errorRate, options);
    }

    /// <summary><see cref="FindOverlapsFmIndex(IReadOnlyList{string}, int, double, FmOverlapOptions?)"/> over a prebuilt <see cref="ReadFmIndex"/> of the same reads.</summary>
    public static FmOverlapResult FindOverlapsFmIndex(
        ReadFmIndex index, IReadOnlyList<string> reads, int minOverlap = 45, double errorRate = 0.0, FmOverlapOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(index);
        ArgumentNullException.ThrowIfNull(reads);
        if (index.ReadCount != reads.Count) throw new ArgumentException("The index was built over a different number of reads.", nameof(reads));
        ArgumentOutOfRangeException.ThrowIfLessThan(minOverlap, 2);
        if (double.IsNaN(errorRate) || errorRate < 0 || errorRate >= 1)
            throw new ArgumentOutOfRangeException(nameof(errorRate), errorRate, "The error rate must be in [0, 1).");
        return FmSearchReads(index, reads, minOverlap, errorRate, options ?? new FmOverlapOptions(), queriesAreTargets: true);
    }

    /// <summary>
    /// The search of every query read in the FM-index. With <paramref name="queriesAreTargets"/> false the index holds another read set
    /// (<c>sga overlap -f</c>): every hit is recorded (query number and target number are independent) and no edges, identical pairs or containment flags are derived.
    /// </summary>
    private static FmOverlapResult FmSearchReads(
        ReadFmIndex index, IReadOnlyList<string> reads, int minOverlap, double errorRate, FmOverlapOptions options, bool queriesAreTargets)
    {
        int n = reads.Count;
        int seedStride = options.SeedLength > 0 && options.SeedStride <= 0 ? options.SeedLength : options.SeedStride;
        bool exact = errorRate <= 0.0001;
        var folded = reads.Select(r => SequenceCase.ToUpperAscii(r)).ToArray();
        var fwd = index.Forward;
        var rev = index.Reverse;
        int strands = options.BothStrands ? 2 : 1;

        var edges = new List<Overlap>();
        var isSub = new bool[n];
        var contained = new bool[n];
        var identical = new List<(int, int)>();
        var aborted = new List<int>();
        var hits = new List<FmHit>();

        for (int q = 0; q < n; q++)
        {
            if (folded[q].Length < minOverlap) continue;   // OverlapAlgorithm::overlapRead: a read shorter than -m returns at once (not a substring, no blocks)
            int[] seq = FmCodes(folded[q]);
            bool sub = false;
            List<FmBlock>? blocks = exact
                ? FmOverlapReadExact(seq, fwd, rev, minOverlap, options.IrreducibleOnly, options.BothStrands, ref sub)
                : FmOverlapReadInexact(seq, fwd, rev, minOverlap, errorRate, options.IrreducibleOnly, options.BothStrands,
                    options.SeedLength, seedStride, options.MaxSeeds, ref sub);
            if (blocks == null)
            {
                aborted.Add(q);
                continue;
            }

            isSub[q] = sub;
            foreach (var b in blocks)
            {
                var primary = b.TargetRev ? rev : fwd;
                if (!b.Ranges.L.IsValid) continue;
                for (int k = b.Ranges.L.Lo; k <= b.Ranges.L.Hi; k++)
                {
                    int t = primary.ReadOfRank(k);
                    if (!queriesAreTargets)
                    {
                        hits.Add(new FmHit(q, t, b.QueryRev, b.TargetRev, b.OverlapLen, b.NumDiff));
                        continue;
                    }

                    if (t != q) hits.Add(new FmHit(q, t, b.QueryRev, b.TargetRev, b.OverlapLen, b.NumDiff));
                    if (b.OverlapLen == seq.Length)
                    {
                        if (t != q) identical.Add((q, t));
                        continue;
                    }

                    if (t == q || b.OverlapLen >= folded[t].Length) continue;
                    int from = q * strands + (b.QueryRev ? 1 : 0);
                    int to = t * strands + (b.TargetRev ? 1 : 0);
                    edges.Add(new Overlap(from, to, b.OverlapLen, folded[q].Length - b.OverlapLen, 0));
                }
            }
        }

        edges.Sort(static (x, y) =>
        {
            int c = x.ReadIndex1.CompareTo(y.ReadIndex1);
            if (c == 0) c = x.ReadIndex2.CompareTo(y.ReadIndex2);
            return c != 0 ? c : y.OverlapLength.CompareTo(x.OverlapLength);
        });
        var distinct = identical.Distinct().OrderBy(x => x.Item1).ThenBy(x => x.Item2).ToList();
        for (int r = 0; r < n; r++)
            contained[r] = isSub[r] || distinct.Any(p => p.Item1 == r && p.Item2 < r);
        return new FmOverlapResult(edges, isSub, distinct, contained, aborted, hits);
    }

    #endregion
}
