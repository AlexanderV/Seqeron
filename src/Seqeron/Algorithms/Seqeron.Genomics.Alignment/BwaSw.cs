using System.Globalization;
using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Alignment;

// bwa bwasw: port of lh3/bwa v0.7.17 bwtsw2_core.c, bwtsw2_aux.c, bwtsw2_chain.c, bwtsw2_pair.c and bwt_lite.c (read as text).
// Index, FM occurrence / suffix array lookup, ksw kernels, bwa_gen_cigar2, ks_introsort and the 48-bit generator are those of the bwa mem port.
// Verified against the installed binary by tools/review/oracles/B10/bwa_sw_real_oracle.py.

/// <summary>Options of <c>bwa bwasw</c> (one thread). Defaults are those of the program; <c>-T</c> and <c>-c</c> are multiplied by <c>-a</c>, as the program does.</summary>
public sealed record BwaSwOptions
{
    /// <summary><c>-a</c>: score of a match.</summary>
    public int MatchScore { get; init; } = 1;

    /// <summary><c>-b</c>: mismatch penalty.</summary>
    public int MismatchPenalty { get; init; } = 3;

    /// <summary><c>-q</c>: gap open penalty.</summary>
    public int GapOpen { get; init; } = 5;

    /// <summary><c>-r</c>: gap extension penalty.</summary>
    public int GapExtension { get; init; } = 2;

    /// <summary><c>-T</c>: score threshold divided by <see cref="MatchScore"/>.</summary>
    public int MinScore { get; init; } = 30;

    /// <summary><c>-w</c>: band width.</summary>
    public int BandWidth { get; init; } = 50;

    /// <summary><c>-m</c>: mask level of overlapping hits on the read.</summary>
    public float MaskLevel { get; init; } = 0.50f;

    /// <summary><c>-c</c>: coefficient of the length-dependent threshold <c>c * ln(read length)</c>.</summary>
    public float Coefficient { get; init; } = 5.5f;

    /// <summary><c>-z</c>: Z-best.</summary>
    public int ZBest { get; init; } = 1;

    /// <summary><c>-s</c>: maximum seeding interval size.</summary>
    public int MaxSeedInterval { get; init; } = 3;

    /// <summary><c>-N</c>: number of seeds that skips the reverse alignment; twice this is the chaining threshold.</summary>
    public int SeedsToSkipReverse { get; init; } = 5;

    /// <summary><c>-G</c>: maximum gap during chaining.</summary>
    public int MaxChainGap { get; init; } = 10000;

    /// <summary><c>-I</c>: pairs with an insert of this size or more are not used to infer the insert-size distribution.</summary>
    public int MaxInsert { get; init; } = 20000;

    /// <summary><c>-M</c>: flag 0x100 on every hit of a read after the first.</summary>
    public bool MarkSecondary { get; init; }

    /// <summary><c>-H</c>: hard clipping instead of soft clipping.</summary>
    public bool HardClip { get; init; }

    /// <summary><c>-C</c>: append a read comment of the form <c>XX:t:value</c> to the record.</summary>
    public bool CopyComment { get; init; }

    /// <summary><c>-S</c>: no Smith-Waterman rescue of mates (paired-end).</summary>
    public bool SkipMateRescue { get; init; }

    /// <summary>Bases per batch (the insert-size distribution is inferred per batch; 10,000,000 = the program with one thread).</summary>
    public long BatchBases { get; init; } = 10_000_000;

    internal void Validate()
    {
        if (MatchScore <= 0 || GapExtension <= 0 || MismatchPenalty < 0 || GapOpen < 0 || ZBest <= 0 || BandWidth < 0 || BatchBases <= 0
            || MatchScore > 1000 || MismatchPenalty > 1000 || GapOpen > 1000 || GapExtension > 1000 || MinScore < 0 || MinScore > 30000)
            throw new ArgumentException("bwasw options: match score, gap extension, Z-best and batch size must be positive, penalties non-negative (scores at most 1000, threshold 0..30000).");
    }
}

public sealed partial class BwaMemIndex
{
    private const int SwMateSw = 0x100, SwTandem = 0x200, SwMoved = 0x400, SwRescued = 0x800;
    private const int SwMinusInf = -0x3fffffff;

    /// <summary>The header of <c>bwa bwasw</c>: one <c>@SQ</c> line per reference sequence (no <c>AH</c>, <c>@PG</c> or <c>@RG</c>).</summary>
    public IReadOnlyList<string> BwaSwHeader() => Enumerable.Range(0, _names.Length).Select(i => $"@SQ\tSN:{_names[i]}\tLN:{_lengths[i]}").ToList();

    /// <summary><c>bwa bwasw target reads</c> (BWA 0.7.17, one thread): the SAM records of every read (at least one per read), in output order.</summary>
    public IReadOnlyList<IReadOnlyList<BwaMemSamRecord>> AlignBwaSw(IReadOnlyList<BwaMemRead> reads, BwaSwOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        return SwAlign(reads, paired: false, options);
    }

    /// <summary><c>bwa bwasw target reads1 reads2</c>: paired-end mode (insert-size inference, mate rescue). Entry <c>2i</c> / <c>2i + 1</c> holds the records of pair <c>i</c>.</summary>
    public IReadOnlyList<IReadOnlyList<BwaMemSamRecord>> AlignBwaSwPaired(IReadOnlyList<(BwaMemRead Read1, BwaMemRead Read2)> pairs, BwaSwOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(pairs);
        return SwAlign(pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList(), paired: true, options);
    }

    private sealed class SwRead
    {
        public required string Name;
        public required string Sequence;
        public string? Quality, Comment;
    }

    /// <summary><c>bsw2opt_t</c> after <c>-a</c> scaling (and, per read, <c>update_opt</c>).</summary>
    private struct SwOpt
    {
        public int A, B, Q, R, T, Qr, Bw, Z, Is, TSeeds, MaxChainGap, MaxIns;
        public float MaskLevel, Coef;
        public bool SkipSw;
    }

    private struct SwHit
    {
        public long K, L;
        public int Flag, NSeeds, Len, G, G2, Beg, End;
        public bool IsRev;
    }

    private sealed class SwHits
    {
        public SwHit[] A = Array.Empty<SwHit>();
        public int N;

        public void Add(in SwHit hit)
        {
            if (N == A.Length) Array.Resize(ref A, N == 0 ? 4 : N << 1);
            A[N++] = hit;
        }
    }

    private struct SwAux
    {
        public int Flag, Chr, MChr, Nn, Nm, Qual, PQual;
        public long Pos, MPos, ISize;
        public List<(int Length, int Op)>? Cigar;
    }

    private static SwOpt SwUpdateOpt(in SwOpt src, int qlen)
    {
        SwOpt dst = src;
        double ll = Math.Log(qlen);
        if (dst.T < ll * dst.Coef) dst.T = (int)(ll * dst.Coef + .499);
        // the query length bounds the band width
        int k = (qlen * dst.A - 2 * dst.Q) / (2 * dst.R + dst.A);
        int i = (qlen * dst.A - dst.A - dst.T) / dst.R;
        if (k > i) k = i;
        if (k < 1) k = 1;
        dst.Bw = src.Bw < k ? src.Bw : k;
        return dst;
    }

    private IReadOnlyList<IReadOnlyList<BwaMemSamRecord>> SwAlign(IReadOnlyList<BwaMemRead> input, bool paired, BwaSwOptions? options)
    {
        options ??= new BwaSwOptions();
        options.Validate();
        var baseOpt = new SwOpt
        {
            A = options.MatchScore, B = options.MismatchPenalty, Q = options.GapOpen, R = options.GapExtension, Qr = options.GapOpen + options.GapExtension,
            T = options.MinScore * options.MatchScore, Coef = options.Coefficient * options.MatchScore, Bw = options.BandWidth, Z = options.ZBest,
            Is = options.MaxSeedInterval, TSeeds = options.SeedsToSkipReverse, MaxChainGap = options.MaxChainGap, MaxIns = options.MaxInsert,
            MaskLevel = options.MaskLevel, SkipSw = options.SkipMateRescue,
        };
        var reads = new List<SwRead>(input.Count);
        foreach (var read in input)
        {
            ArgumentNullException.ThrowIfNull(read);
            ArgumentNullException.ThrowIfNull(read.Name);
            ArgumentNullException.ThrowIfNull(read.Sequence);
            if (!string.IsNullOrEmpty(read.Quality) && read.Quality.Length != read.Sequence.Length)
                throw new ArgumentException($"Read '{read.Name}': quality and sequence lengths differ.");
            string name = read.Name;
            if (name.Length > 2 && name[^2] == '/' && char.IsAsciiDigit(name[^1])) name = name[..^2];        // trim_readno
            reads.Add(new SwRead { Name = name, Sequence = read.Sequence, Quality = string.IsNullOrEmpty(read.Quality) ? null : read.Quality, Comment = read.Comment });
        }

        var rng = new BwaLrand48(11);                    // srand48(11)
        var result = new List<IReadOnlyList<BwaMemSamRecord>>(reads.Count);
        for (int from = 0; from < reads.Count;)
        {
            int to = from;                               // bseq_read: at least BatchBases bases and an even number of reads
            long size = 0;
            while (to < reads.Count)
            {
                size += reads[to++].Sequence.Length;
                if (size >= options.BatchBases && ((to - from) & 1) == 0) break;
            }

            SwBatch(reads, from, to - from, paired, baseOpt, options, rng, result);
            from = to;
        }

        return result;
    }

    private void SwBatch(List<SwRead> reads, int from, int n, bool paired, in SwOpt baseOpt, BwaSwOptions options, BwaLrand48 rng, List<IReadOnlyList<BwaMemSamRecord>> result)
    {
        var buf = new SwHits[n];
        SwOpt opt = baseOpt;
        for (int x = 0; x < n; ++x)
        {
            string s = reads[from + x].Sequence;
            int l = s.Length;
            opt = SwUpdateOpt(baseOpt, l);
            var seq = new[] { new byte[l], new byte[l] };
            var rseq = new[] { new byte[l], new byte[l] };
            int ambiguous = 0;
            for (int i = 0; i < l; ++i)
            {
                int c = Nt4(s[i]);
                if (c >= 4) { c = (int)(rng.NextDouble() * 4); ++ambiguous; }
                seq[0][i] = (byte)c;
                seq[1][l - 1 - i] = (byte)(3 - c);
                rseq[0][l - 1 - i] = (byte)(3 - c);
                rseq[1][i] = (byte)c;
            }

            if (l - ambiguous < opt.T)                   // too few unambiguous bases
            {
                buf[x] = new SwHits();
                continue;
            }

            SwHits b = SwAlignRead(opt, l, seq, rng);
            int k;
            for (k = 0; k < b.N; ++k)
                if (b.A[k].NSeeds < opt.TSeeds) break;
            if (k < b.N)
            {
                SwHits other = SwAlignRead(opt, l, rseq, rng);
                for (int i = 0; i < other.N; ++i)
                {
                    ref SwHit p = ref other.A[i];
                    int beg = p.Beg;
                    p.Flag ^= 0x10;
                    p.IsRev = !p.IsRev;                  // flip the strand
                    p.Beg = l - p.End;
                    p.End = l - beg;
                }

                SwFlagForwardReverse(b, other);
                SwMergeHits(b, other, l, false);
                SwResolveDuplicateHits(b, false, 0);
                SwResolveQueryOverlaps(b, opt.MaskLevel, rng);
            }

            buf[x] = b;
        }

        if (paired) SwPair(opt, reads, from, n, buf);   // opt: that of the last read of the batch, as in bsw2_aln_core
        var aux = new SwAux[n][];
        for (int x = 0; x < n; ++x)
        {
            string s = reads[from + x].Sequence;
            int l = s.Length;
            var seq = new[] { new byte[l], new byte[l] };
            for (int i = 0; i < l; ++i)
            {
                int c = Nt4(s[i]);
                if (c >= 4) c = (int)(rng.NextDouble() * 4);
                seq[0][i] = (byte)c;
                seq[1][l - 1 - i] = (byte)(3 - c);
            }

            opt = SwUpdateOpt(baseOpt, l);
            aux[x] = SwWriteAux(opt, l, seq, buf[x]);
        }

        for (int x = 0; x < n; ++x)
        {
            if (paired) SwUpdateMateAux(buf[x], aux[x], buf[x ^ 1], aux[x ^ 1]);
            result.Add(SwRecords(options, reads[from + x], buf[x], aux[x], paired));
        }
    }

    // ------------------------------------------------------------------ bwt_lite.c: the FM-index of the read
    private sealed class SwReadBwt
    {
        public readonly int Length;
        public readonly int[] Sa;
        public readonly long[] L2 = new long[5];
        private readonly int _primary;
        private readonly int[] _occ;                     // counts of the first i BWT letters, 4 per i

        public SwReadBwt(byte[] seq)
        {
            Length = seq.Length;
            Sa = BuildSuffixArray(seq);
            var bwt = new byte[Length];
            int j = 0;
            for (int i = 0; i <= Length; ++i)
            {
                if (Sa[i] == 0) _primary = i;
                else bwt[j++] = seq[Sa[i] - 1];
            }

            _occ = new int[4 * (Length + 1)];
            for (int i = 0; i < Length; ++i)
            {
                Array.Copy(_occ, 4 * i, _occ, 4 * i + 4, 4);
                _occ[4 * i + 4 + bwt[i]]++;
            }

            for (int c = 0; c < 4; ++c) L2[c + 1] = L2[c] + _occ[4 * Length + c];
        }

        /// <summary><c>bwtl_occ4</c>: the number of each base in the rows [0, k] (k = -1 gives 0).</summary>
        public ReadOnlySpan<int> Occ4(long k)
        {
            if (k >= _primary) --k;                      // '$' is not stored
            return _occ.AsSpan(k < 0 ? 0 : 4 * ((int)k + 1), 4);
        }
    }

    // ------------------------------------------------------------------ bwtsw2_core.c: DAWG of the read against the prefix trie of the reference
#pragma warning disable S1144, S3459 // the elements of an inline array are reached through its indexer
    [InlineArray(4)]
    private struct SwChildren { private int _child; }

    private struct SwCell
    {
        public long Qk, Ql;
        public int I, D, G, Pj, Qlen, Tlen, Ppos, Upos;
        public SwChildren Cpos;
    }
#pragma warning restore S1144, S3459

    private sealed class SwEntry
    {
        public int N;
        public long Tk, Tl;
        public SwCell[] Array = new SwCell[16];

        public void Reserve(int n)
        {
            if (n > Array.Length) System.Array.Resize(ref Array, Math.Max(n, Array.Length << 1));
        }
    }

    /// <summary>The number of parents of every node interval of the read's prefix DAG.</summary>
    private static Dictionary<(long K, long L), (int Count, int Pending)> SwConnectivity(SwReadBwt b)
    {
        var h = new Dictionary<(long, long), (int Count, int Pending)>();
        var stack = new Stack<(long K, long L)>();
        stack.Push((0, b.Length));
        while (stack.Count > 0)
        {
            var (x, y) = stack.Pop();
            var cntk = b.Occ4(x - 1);
            var cntl = b.Occ4(y);
            for (int j = 0; j != 4; ++j)
            {
                long k = b.L2[j] + cntk[j] + 1, l = b.L2[j] + cntl[j];
                if (k > l) continue;
                if (h.TryGetValue((k, l), out var v)) h[(k, l)] = (v.Count + 1, 0);
                else
                {
                    h.Add((k, l), (1, 0));
                    stack.Push((k, l));
                }
            }
        }

        return h;
    }

    /// <summary>Keeps the top T matches of a node.</summary>
    private static void SwCutTail(SwEntry u, int t)
    {
        if (u.N <= t) return;
        var a = new int[u.N];
        int n = 0;
        for (int i = 0; i != u.N; ++i)
            if (u.Array[i].Ql != 0 && u.Array[i].G > 0)
                a[n++] = -u.Array[i].G;
        if (n <= t) return;
        System.Array.Sort(a, 0, n);
        int x = -a[t];                                   // ks_ksmall
        n = 0;
        for (int i = 0; i < u.N; ++i)
        {
            ref SwCell p = ref u.Array[i];
            if (p.G == x) ++n;
            if (p.G < x || (p.G == x && n >= t))
            {
                p.Qk = p.Ql = 0;
                p.G = 0;
                if (p.Ppos >= 0) u.Array[p.Ppos].Cpos[p.Pj] = -1;
            }
        }
    }

    private static void SwDeleteCell(SwEntry u, int j, int mark)
    {
        ref SwCell p = ref u.Array[j];
        p.Qk = p.Ql = 0;
        p.G = 0;
        if (p.Ppos >= 0) u.Array[p.Ppos].Cpos[p.Pj] = mark;
    }

    private static void SwRemoveDuplicate(SwEntry u, Dictionary<(long, long), (int Index, uint G)> hash)
    {
        hash.Clear();
        for (int i = 0; i != u.N; ++i)
        {
            ref SwCell p = ref u.Array[i];
            if (p.Ql == 0) continue;
            var key = (p.Qk, p.Ql);
            int j = -1;
            if (hash.TryGetValue(key, out var v))
            {
                if (v.G >= (uint)p.G) j = i;
                else
                {
                    j = v.Index;
                    hash[key] = (i, (uint)p.G);
                }
            }
            else hash.Add(key, (i, (uint)p.G));

            if (j >= 0) SwDeleteCell(u, j, -3);
        }
    }

    private static void SwMergeEntry(SwEntry u, SwEntry v)
    {
        u.Reserve(u.N + v.N);
        for (int i = 0; i != v.N; ++i)
        {
            ref SwCell p = ref v.Array[i];
            if (p.Ppos >= 0) p.Ppos += u.N;
            for (int c = 0; c < 4; ++c)
                if (p.Cpos[c] >= 0) p.Cpos[c] += u.N;
        }

        System.Array.Copy(v.Array, 0, u.Array, u.N, v.N);
        u.N += v.N;
    }

    private static void SwSaveHits(SwReadBwt bwt, int thres, SwHit[] hits, SwEntry u)
    {
        for (int i = 0; i < u.N; ++i)
        {
            ref SwCell p = ref u.Array[i];
            if (p.G < thres) continue;
            for (long k = u.Tk; k <= u.Tl; ++k)
            {
                int beg = bwt.Sa[k], end = beg + p.Tlen, q = -1;
                if (p.G > hits[beg * 2].G)
                {
                    hits[beg * 2 + 1] = hits[beg * 2];
                    q = beg * 2;
                }
                else if (p.G > hits[beg * 2 + 1].G) q = beg * 2 + 1;
                if (q >= 0)
                    hits[q] = new SwHit { K = p.Qk, L = p.Ql, Len = p.Qlen, G = p.G, Beg = beg, End = end, G2 = p.Qk == p.Ql ? 0 : p.G };
            }
        }
    }

    /// <summary>"Narrow hits": node-to-node hits with a high score and a suffix array interval of at most <c>-s</c> rows.</summary>
    private static void SwSaveNarrowHits(SwReadBwt bwt, SwEntry u, SwHits b1, int t, int interval)
    {
        for (int i = 0; i < u.N; ++i)
        {
            ref SwCell p = ref u.Array[i];
            if (p.G >= t && p.Ql - p.Qk + 1 <= interval)
            {
                int beg = bwt.Sa[u.Tk];
                b1.Add(new SwHit { K = p.Qk, L = p.Ql, Len = p.Qlen, G = p.G, Beg = beg, End = beg + p.Tlen });
                SwDeleteCell(u, i, -3);
            }
        }
    }

    private static int SwFillCell(in SwOpt o, int matchScore, ref SwCell x, bool hasI, int iI, int iG, int dD, int dG, bool hasG, int gG)
    {
        int g = hasG ? gG + matchScore : SwMinusInf;
        if (hasI)
        {
            x.I = iI > iG - o.Q ? iI - o.R : iG - o.Qr;
            if (x.I > g) g = x.I;
        }
        else x.I = SwMinusInf;

        x.D = dD > dG - o.Q ? dD - o.R : dG - o.Qr;
        if (x.D > g) g = x.D;
        return x.G = g;
    }

    /// <summary><c>bsw2_core</c>: all hits (two per read position) and the narrow hits.</summary>
    private (SwHits All, SwHits Narrow) SwCore(in SwOpt opt, SwReadBwt target)
    {
        var chash = SwConnectivity(target);
        Span<int> scoreMat = stackalloc int[16];
        for (int i = 0; i != 4; ++i)
            for (int j = 0; j != 4; ++j)
                scoreMat[i << 2 | j] = i == j ? opt.A : -opt.B;
        var rhash = new Dictionary<(long, long), (int Index, uint G)>();
        var stack0 = new Stack<SwEntry>();
        var pending = new List<SwEntry?>();
        int nPending = 0;
        var pool = new Stack<SwEntry>();
        SwEntry Alloc() => pool.Count > 0 ? pool.Pop() : new SwEntry();
        void Free(SwEntry e) { e.N = 0; pool.Push(e); }

        var root = Alloc();
        root.Tk = 0;
        root.Tl = target.Length;
        root.Array[0] = new SwCell { I = SwMinusInf, D = SwMinusInf, G = 0, Ppos = -1, Upos = -1, Qk = 0, Ql = 2 * _lPac };
        for (int c = 0; c < 4; ++c) root.Array[0].Cpos[c] = -1;
        root.N = 1;
        stack0.Push(root);

        var heap = new int[opt.Z];
        var b = new SwHits { A = new SwHit[target.Length * 2], N = target.Length * 2 };
        var b1 = new SwHits();
        Span<long> qcntk = stackalloc long[4];
        Span<long> qcntl = stackalloc long[4];
        Span<int> tcntk = stackalloc int[4];
        Span<int> tcntl = stackalloc int[4];
        while (stack0.Count > 0 || nPending != 0)
        {
            if (stack0.Count == 0) throw new InvalidOperationException("assert: empty stack with pending entries.");
            SwEntry v = stack0.Pop();
            int oldN = v.N;
            for (int i = 0; i < v.N; ++i)                // depth and band width
            {
                ref SwCell p = ref v.Array[i];
                if (p.Ql == 0) continue;
                if (p.Tlen - p.Qlen > opt.Bw || p.Qlen - p.Tlen > opt.Bw)
                {
                    p.Qk = p.Ql = 0;
                    if (p.Ppos >= 0) v.Array[p.Ppos].Cpos[p.Pj] = -5;
                }
            }

            target.Occ4(v.Tk - 1).CopyTo(tcntk);
            target.Occ4(v.Tl).CopyTo(tcntl);
            for (int tj = 0; tj != 4; ++tj)              // descend to the children
            {
                long tk = target.L2[tj] + tcntk[tj] + 1, tl = target.L2[tj] + tcntl[tj];
                if (tk > tl) continue;
                var node = chash[(tk, tl)];
                --node.Count;
                chash[(tk, tl)] = node;
                SwEntry u = Alloc();
                u.Tk = tk;
                u.Tl = tl;
                System.Array.Clear(heap);
                for (int i = 0; i < v.N; ++i)
                {
                    if (v.Array[i].Ql == 0) continue;    // deleted
                    u.Reserve(u.N + 1);
                    ref SwCell x = ref u.Array[u.N];
                    ref SwCell p = ref v.Array[i];
                    bool added = false;
                    x.G = SwMinusInf;
                    p.Upos = x.Upos = -1;
                    if (p.Ppos >= 0)                     // the parent has been visited
                    {
                        ref SwCell parent = ref v.Array[p.Ppos];
                        int up = parent.Upos;
                        if (SwFillCell(opt, scoreMat[tj * 4 + p.Pj], ref x, up >= 0, up >= 0 ? u.Array[up].I : 0, up >= 0 ? u.Array[up].G : 0, p.D, p.G, true, parent.G) > 0)
                        {
                            x.Ppos = up;
                            p.Upos = u.N++;
                            if (x.Ppos >= 0) u.Array[x.Ppos].Cpos[p.Pj] = p.Upos;
                            added = true;
                        }
                    }
                    else
                    {
                        x.D = p.D > p.G - opt.Q ? p.D - opt.R : p.G - opt.Qr;
                        if (x.D > 0)
                        {
                            x.G = x.D;
                            x.I = SwMinusInf;
                            x.Ppos = -1;
                            p.Upos = u.N++;
                            added = true;
                        }
                    }

                    if (added)
                    {
                        for (int c = 0; c < 4; ++c) x.Cpos[c] = -1;
                        x.Pj = p.Pj;
                        x.Qk = p.Qk;
                        x.Ql = p.Ql;
                        x.Qlen = p.Qlen;
                        x.Tlen = p.Tlen + 1;
                        if (x.G > -heap[0])
                        {
                            heap[0] = -x.G;
                            SwHeapAdjust(heap);
                        }
                    }

                    // a good node in u, or in v, with children not yet created
                    if (((x.G > opt.Qr && x.G >= -heap[0]) || i < oldN) && (p.Cpos[0] == -1 || p.Cpos[1] == -1 || p.Cpos[2] == -1 || p.Cpos[3] == -1))
                    {
                        Occ4(p.Qk - 1, qcntk);
                        Occ4(p.Ql, qcntl);
                        for (int qj = 0; qj != 4; ++qj)                     // descend the prefix trie of the reference
                        {
                            if (v.Array[i].Cpos[qj] != -1) continue;
                            long k = _l2[qj] + qcntk[qj] + 1, l = _l2[qj] + qcntl[qj];
                            if (k > l)
                            {
                                v.Array[i].Cpos[qj] = -2;
                                continue;
                            }

                            v.Reserve(v.N + 1);
                            ref SwCell child = ref v.Array[v.N];
                            ref SwCell own = ref v.Array[i];
                            child = default;
                            child.G = child.I = child.D = SwMinusInf;
                            child.Qk = k;
                            child.Ql = l;
                            child.Pj = qj;
                            child.Qlen = own.Qlen + 1;
                            child.Ppos = i;
                            child.Tlen = own.Tlen;
                            for (int c = 0; c < 4; ++c) child.Cpos[c] = -1;
                            own.Cpos[qj] = v.N++;
                        }
                    }
                }

                if (u.N != 0) SwSaveHits(target, opt.T, b.A, u);
                if (node.Pending != 0)                   // merge into the pending entry
                {
                    SwEntry w = pending[node.Pending - 1]!;
                    if (u.N != 0)
                    {
                        if (w.N < u.N)
                        {
                            (w, u) = (u, w);
                            pending[node.Pending - 1] = w;
                        }

                        SwMergeEntry(w, u);
                    }

                    if (node.Count == 0)                 // from pending to the stack
                    {
                        SwRemoveDuplicate(w, rhash);
                        SwSaveNarrowHits(target, w, b1, opt.T, opt.Is);
                        SwCutTail(w, opt.Z);
                        stack0.Push(w);
                        pending[node.Pending - 1] = null;
                        --nPending;
                    }

                    Free(u);
                }
                else if (node.Count != 0)                // the first parent
                {
                    if (u.N != 0)
                    {
                        ++nPending;
                        pending.Add(u);
                        chash[(tk, tl)] = (node.Count, pending.Count);
                    }
                    else Free(u);
                }
                else
                {
                    SwSaveNarrowHits(target, u, b1, opt.T, opt.Is);
                    SwCutTail(u, opt.Z);
                    stack0.Push(u);
                }
            }

            Free(v);
        }

        SwResolveDuplicateHits(b, true, opt.Is);
        SwResolveDuplicateHits(b1, true, opt.Is);
        return (b, b1);
    }

    private static void SwHeapAdjust(int[] l)
    {
        int i = 0, k = 0, n = l.Length, tmp = l[0];
        while ((k = (k << 1) + 1) < n)
        {
            if (k != n - 1 && l[k] < l[k + 1]) ++k;
            if (l[k] < tmp) break;
            l[i] = l[k];
            i = k;
        }

        l[i] = tmp;
    }

    private static bool SwHitLess(SwHit a, SwHit b) => a.G + (a.NSeeds << 2) > b.G + (b.NSeeds << 2);

    /// <summary><c>bsw2_resolve_duphits</c>; with <paramref name="expand"/> the suffix array intervals are first turned into forward coordinates.</summary>
    private void SwResolveDuplicateHits(SwHits b, bool expand, int interval)
    {
        if (b.N == 0) return;
        if (expand)
        {
            var hits = new SwHits();
            for (int i = 0; i < b.N; ++i)
            {
                SwHit p = b.A[i];
                if (p.L - p.K + 1 <= interval)          // not repetitive
                {
                    if (p.G == 0 && p.K == 0 && p.L == 0 && p.Len == 0) continue;
                    for (long k = p.K; k <= p.L; ++k) hits.Add(Locate(p, k, 0));
                }
                else if (p.G > 0) hits.Add(Locate(p, p.K, 1));
            }

            b.A = hits.A;
            b.N = hits.N;
        }

        int m = 0;
        for (int i = 0; i < b.N; ++i)
            if (b.A[i].G != 0) b.A[m++] = b.A[i];
        b.N = m;
        if (m == 0) return;
        BwaKsort.IntroSort(b.A, b.N, SwHitLess);
        int n;
        for (n = 1; n < b.N; ++n)
        {
            ref SwHit p = ref b.A[n];
            for (int j = 0; j < n; ++j)
            {
                ref SwHit q = ref b.A[j];
                bool compatible = true;
                if (p.IsRev != q.IsRev) continue;
                if (p.L == 0 && q.L == 0)
                {
                    int qol = Math.Min(p.End, q.End) - Math.Max(p.Beg, q.Beg);
                    if (qol < 0) qol = 0;
                    if ((float)qol / (p.End - p.Beg) > 0.90f || (float)qol / (q.End - q.Beg) > 0.90f)
                    {
                        long tol = Math.Min(p.K + p.Len, q.K + q.Len) - Math.Max(p.K, q.K);
                        if ((double)tol / p.Len > 0.90f || (double)tol / q.Len > 0.90f) compatible = false;
                    }
                }

                if (!compatible)
                {
                    p.G = 0;
                    if (q.G2 < p.G2) q.G2 = p.G2;
                    break;
                }
            }
        }

        SwSqueeze(b, n);

        SwHit Locate(SwHit p, long row, int flag)
        {
            SwHit h = p;
            h.K = Depos(SuffixArrayAt(row), out bool isRev);
            h.L = 0;
            h.Flag |= flag;
            h.IsRev = isRev;
            if (isRev) h.K -= p.Len - 1;
            return h;
        }
    }

    private static void SwSqueeze(SwHits b, int n)
    {
        int j = 0;
        for (int i = 0; i < n; ++i)
            if (b.A[i].G != 0) b.A[j++] = b.A[i];
        b.N = j;
    }

    private static void SwResolveQueryOverlaps(SwHits b, float maskLevel, BwaLrand48 rng)
    {
        if (b.N == 0) return;
        BwaKsort.IntroSort(b.A, b.N, SwHitLess);
        {                                                // a random one of the best
            int g0 = b.A[0].G, i;
            for (i = 1; i < b.N; ++i)
                if (b.A[i].G != g0) break;
            int j = (int)(i * rng.NextDouble());
            if (j != 0) (b.A[0], b.A[j]) = (b.A[j], b.A[0]);
        }
        int n;
        for (n = 1; n < b.N; ++n)
        {
            ref SwHit p = ref b.A[n];
            bool allCompatible = true;
            if (p.G == 0) break;
            for (int j = 0; j < n; ++j)
            {
                ref SwHit q = ref b.A[j];
                long tol = 0;
                if (q.G == 0) continue;
                int qol = Math.Min(p.End, q.End) - Math.Max(p.Beg, q.Beg);
                if (qol < 0) qol = 0;
                if (p.L == 0 && q.L == 0)
                {
                    tol = Math.Min(p.K + p.Len, q.K + q.Len) - Math.Max(p.K, q.K);
                    if (tol < 0) tol = 0;
                }

                float fol = (float)qol / Math.Min(p.End - p.Beg, q.End - q.Beg);
                if (!(fol < maskLevel || (tol > 0 && qol < p.End - p.Beg && qol < q.End - q.Beg)))
                {
                    if (q.G2 < p.G) q.G2 = p.G;
                    allCompatible = false;
                }
            }

            if (!allCompatible) p.G = 0;
        }

        SwSqueeze(b, n);
    }

    // ------------------------------------------------------------------ bwtsw2_chain.c
    private struct SwChain
    {
        public uint Tbeg, Tend;
        public int Qbeg, Qend, Strand, Idx, Chain;
    }

    private static List<SwChain> SwChaining(in SwOpt opt, int shift, SwChain[] z)
    {
        var chain = new List<SwChain>();
        BwaKsort.IntroSort(z, z.Length, (a, b) => a.Qbeg < b.Qbeg);
        for (int j = 0; j < z.Length; ++j)
        {
            ref SwChain p = ref z[j];
            int k = chain.Count - 1;
            while (k >= 0)
            {
                SwChain q = chain[k];
                int x = p.Qbeg - q.Qbeg;
                int y = unchecked((int)(p.Tbeg - q.Tbeg));
                if (y > 0 && x < opt.MaxChainGap && y < opt.MaxChainGap && x - y <= opt.Bw && y - x <= opt.Bw)
                {
                    if (p.Qend > q.Qend) q.Qend = p.Qend;
                    if (p.Tend > q.Tend) q.Tend = p.Tend;
                    ++q.Chain;
                    chain[k] = q;
                    p.Chain = shift + k;
                    break;
                }

                if (q.Chain > opt.TSeeds * 2) k = 0;    // as in bwa: the loop then ends below 0 and a new chain starts
                --k;
            }

            if (k < 0)
            {
                SwChain added = p;
                added.Chain = 1;
                added.Idx = p.Chain = shift + chain.Count;
                chain.Add(added);
            }
        }

        return chain;
    }

    private static void SwChainFilter(in SwOpt opt, int len, SwHits[] b)
    {
        int thres = opt.TSeeds * 2;
        var z = new SwChain[2][];
        for (int k = 0; k < 2; ++k)
        {
            z[k] = new SwChain[b[k].N];
            for (int i = 0; i < b[k].N; ++i)
            {
                SwHit p = b[k].A[i];
                z[k][i] = new SwChain { Strand = k, Idx = i, Tbeg = unchecked((uint)p.K), Tend = unchecked((uint)(p.K + p.Len)), Chain = -1, Qbeg = p.Beg, Qend = p.End };
            }
        }

        var first = SwChaining(opt, 0, z[0]);
        var second = SwChaining(opt, first.Count, z[1]);
        for (int k = 0; k < second.Count; ++k)           // query coordinates of the reverse strand
        {
            SwChain p = second[k];
            (p.Qbeg, p.Qend) = (len - p.Qend, len - p.Qbeg);
            second[k] = p;
        }

        var all = first.Concat(second).ToArray();
        var flag = new bool[all.Length];
        BwaKsort.IntroSort(all, all.Length, (a, c) => a.Qbeg < c.Qbeg);
        for (int k = 1; k < all.Length; ++k)
        {
            SwChain p = all[k];
            for (int j = 0; j < k; ++j)
            {
                SwChain q = all[j];
                if (flag[q.Idx]) continue;
                if (q.Qend >= p.Qend && q.Chain > p.Chain * thres && p.Chain < thres)
                {
                    flag[p.Idx] = true;
                    break;
                }
            }
        }

        foreach (var side in z)
            foreach (var p in side)
                if (flag[p.Chain]) b[p.Strand].A[p.Idx].G = 0;
        for (int k = 0; k < 2; ++k) SwSqueeze(b[k], b[k].N);
    }

    // ------------------------------------------------------------------ bwtsw2_aux.c
    private void SwExtendLeft(in SwOpt opt, SwHits b, byte[] forward, int lq, sbyte[] mat)
    {
        BwaKsort.IntroSort(b.A, b.N, (a, c) => a.End > c.End);
        var query = new byte[lq];
        for (int i = 0; i < lq; ++i) query[lq - i - 1] = forward[i];
        for (int i = 0; i < b.N; ++i)
        {
            ref SwHit p = ref b.A[i];
            int lt = ((p.Beg + 1) / 2 * opt.A + opt.R) / opt.R + lq;
            int score = 0;
            p.NSeeds = 1;
            if (p.L != 0 || p.K == 0) continue;
            for (int j = 0; j < i; ++j)
            {
                ref SwHit q = ref b.A[j];
                if (q.Beg <= p.Beg && q.K <= p.K && q.K + q.Len >= p.K + p.Len)
                {
                    if (q.NSeeds < (1 << 13) - 2) ++q.NSeeds;
                    ++score;
                }
            }

            if (score != 0) continue;
            if (lt > p.K) lt = (int)p.K;
            var target = new byte[lt];
            int n = 0;
            for (long k = p.K - 1; k > 0 && n < lt; --k) target[n++] = PacBase(k);
            if (p.Beg == 0) continue;                    // nothing left of the read
            var ext = BwaMemKsw.Extend(p.Beg, query.AsSpan(lq - p.Beg), n, target, 5, mat, opt.Q, opt.R, opt.Q, opt.R, opt.Bw, 0, -1, p.G);
            if (ext.Score > p.G)
            {
                p.G = ext.Score;
                p.K -= ext.TargetEnd;
                p.Len += ext.TargetEnd;
                p.Beg -= ext.QueryEnd;
            }
        }
    }

    private void SwExtendRight(in SwOpt opt, SwHits b, byte[] query, int lq, sbyte[] mat)
    {
        for (int i = 0; i < b.N; ++i)
        {
            ref SwHit p = ref b.A[i];
            int lt = ((lq - p.Beg + 1) / 2 * opt.A + opt.R) / opt.R + lq;
            if (p.L != 0) continue;
            var target = new byte[lt];
            int n = 0;
            for (long k = p.K; k < p.K + lt && k < _lPac; ++k) target[n++] = PacBase(k);
            int score, qle = 0, tle = 0;
            if (p.Beg >= lq) score = 0;
            else
            {
                var ext = BwaMemKsw.Extend(lq - p.Beg, query.AsSpan(p.Beg), n, target, 5, mat, opt.Q, opt.R, opt.Q, opt.R, opt.Bw, 0, -1, 1);
                (score, qle, tle) = (ext.Score - 1, ext.QueryEnd, ext.TargetEnd);
            }

            if (score >= p.G)
            {
                p.G = score;
                p.Len = tle;
                p.End = p.Beg + qle;
            }
        }
    }

    private static void SwMergeHits(SwHits to, SwHits from, int l, bool isReverse)
    {
        for (int i = 0; i < from.N; ++i)
        {
            SwHit p = from.A[i];
            if (isReverse)
            {
                (p.Beg, p.End) = (l - p.End, l - p.Beg);
                p.Flag |= 0x10;
            }

            to.Add(p);
        }
    }

    /// <summary><c>bsw2_aln1_core</c>: <c>seq[0]</c> is the read, <c>seq[1]</c> its reverse complement.</summary>
    private SwHits SwAlignRead(in SwOpt opt, int l, byte[][] seq, BwaLrand48 rng)
    {
        var (all, narrow) = SwCore(opt, new SwReadBwt(seq[0]));
        var mat = BwaMemKsw.FillScoreMatrix(opt.A, opt.B);
        var bb = new[] { new[] { new SwHits(), new SwHits() }, new[] { new SwHits(), new SwHits() } };
        for (int k = 0; k < 2; ++k)                      // by strand
        {
            SwHits from = k == 0 ? all : narrow;
            for (int j = 0; j < from.N; ++j)
            {
                SwHit q = from.A[j];
                if (q.IsRev) (q.Beg, q.End) = (l - q.End, l - q.Beg);
                bb[from.A[j].IsRev ? 1 : 0][k].Add(q);
            }
        }

        SwChainFilter(opt, l, new[] { bb[0][1], bb[1][1] });          // only unique seeds are chained
        for (int k = 0; k < 2; ++k)
        {
            SwExtendLeft(opt, bb[k][1], seq[k], l, mat);
            SwMergeHits(bb[k][0], bb[k][1], l, false);
            SwResolveDuplicateHits(bb[k][0], false, 0);
            SwExtendRight(opt, bb[k][0], seq[k], l, mat);
            SwResolveDuplicateHits(bb[k][0], false, 0);
        }

        SwMergeHits(bb[0][0], bb[1][0], l, true);
        SwResolveQueryOverlaps(bb[0][0], opt.MaskLevel, rng);
        return bb[0][0];
    }

    private static void SwFlagForwardReverse(SwHits b0, SwHits b1)
    {
        for (int i = 0; i < b0.N; ++i) b0.A[i].Flag |= 0x10000;
        for (int i = 0; i < b1.N; ++i) b1.A[i].Flag |= 0x20000;
        for (int i = 0; i < b0.N; ++i)
        {
            ref SwHit p = ref b0.A[i];
            for (int j = 0; j < b1.N; ++j)
            {
                ref SwHit q = ref b1.A[j];
                if (q.Beg == p.Beg && q.End == p.End && q.K == p.K && q.Len == p.Len && q.G == p.G)
                {
                    q.Flag |= 0x30000;
                    p.Flag |= 0x30000;
                    break;
                }
            }
        }
    }

    /// <summary><c>bns_cnt_ambi</c> (the ambiguous bases of the first overlapping hole that the binary search meets) with the sequence of <paramref name="posF"/>.</summary>
    private int SwCountAmbiguous(long posF, int len, out int rid)
    {
        rid = Pos2Rid(posF);
        int left = 0, right = _holes.Length, nn = 0;
        while (left < right)
        {
            int mid = (left + right) >> 1;
            var (offset, length) = _holes[mid];
            if (posF >= offset + length) left = mid + 1;
            else if (posF + len <= offset) right = mid;
            else
            {
                if (posF >= offset) nn += offset + length < posF + len ? (int)(offset + length - posF) : len;
                else nn += offset + length < posF + len ? length : (int)(len - (offset - posF));
                break;
            }
        }

        return nn;
    }

    /// <summary><c>fix_cigar</c>: an alignment that runs past the end of its sequence keeps the part with more aligned bases.</summary>
    private List<(int Length, int Op)> SwFixCigar(ref SwHit p, List<(int Length, int Op)> cigar)
    {
        int seqid = Pos2Rid(p.K);
        long coor = p.K - _offsets[seqid], refl = _lengths[seqid];
        long x = coor;
        int y = 0;
        foreach (var (ln, op) in cigar)
        {
            if (op is 1 or 4 or 5) y += ln;
            else if (op == 2) x += ln;
            else { x += ln; y += ln; }
        }

        int lq = y;
        if (x <= refl) return cigar;
        int nc = 0, mq0 = 0, mq1 = 0;
        long nlen0 = 0, nlen1 = 0, kk = 0;
        var cn = new List<(int Length, int Op)>(cigar.Count + 3);
        x = coor;
        y = 0;
        foreach (var (ln, op) in cigar)
        {
            if (op is 4 or 5 or 1)
            {
                y += ln;
                cn.Add((ln, op));
            }
            else if (op == 2)
            {
                if (x + ln >= refl && nc == 0)
                {
                    cn.Add((lq - y, 4));
                    nc = cn.Count;
                    cn.Add((y, 4));
                    kk = p.K + (x + ln - refl);
                    nlen0 = x - coor;
                    nlen1 = p.Len - nlen0 - ln;
                }
                else cn.Add((ln, op));

                x += ln;
            }
            else if (op == 0)
            {
                if (x + ln >= refl && nc == 0)
                {
                    int head = (int)(refl - x);
                    cn.Add((head, 0));
                    cn.Add((lq - y - head, 4));
                    nc = cn.Count;
                    mq0 += head;
                    cn.Add((y + head, 4));
                    if (x + ln - refl != 0) cn.Add(((int)(x + ln - refl), 0));
                    mq1 += (int)(x + ln - refl);
                    kk = _offsets[seqid] + refl;
                    nlen0 = refl - coor;
                    nlen1 = p.Len - nlen0;
                }
                else
                {
                    cn.Add((ln, op));
                    if (nc != 0) mq1 += ln;
                    else mq0 += ln;
                }

                x += ln;
                y += ln;
            }
        }

        if (mq0 > mq1)                                   // the first part
        {
            p.Len = (int)nlen0;
            return cn.GetRange(0, nc);
        }

        p.K = kk;
        p.Len = (int)nlen1;
        return cn.GetRange(nc, cn.Count - nc);
    }

    private SwAux[] SwWriteAux(in SwOpt opt, int qlen, byte[][] seq, SwHits b)
    {
        var aux = new SwAux[b.N];
        var mat = BwaMemKsw.FillScoreMatrix(opt.A, opt.B);
        var gaps = new BwaMemOptions { GapOpenDeletion = opt.Q, GapOpenInsertion = opt.Q, GapExtendDeletion = opt.R, GapExtendInsertion = opt.R };
        for (int i = 0; i < b.N; ++i)                    // gen_cigar
        {
            ref SwHit p = ref b.A[i];
            if (p.L != 0) continue;
            bool reverse = (p.Flag & 0x10) != 0;
            int beg = reverse ? qlen - p.End : p.Beg, end = reverse ? qlen - p.Beg : p.End;
            var cigar = new List<(int Length, int Op)>();
            GenCigar(gaps, mat, opt.Bw, end - beg, seq[reverse ? 1 : 0], beg, p.K, p.K + p.Len, cigar, out _, out int nm, out _);
            aux[i].Nm = nm;
            if (cigar.Count == 0) continue;
            if (beg != 0) cigar.Insert(0, (beg, 4));
            if (end < qlen) cigar.Add((qlen - end, 4));
            aux[i].Cigar = cigar;
        }

        for (int i = 0; i < b.N; ++i)
        {
            ref SwHit p = ref b.A[i];
            ref SwAux q = ref aux[i];
            q.Flag = p.Flag & 0xfe;
            if (p.L == 0)
            {
                float c = 1.0f;
                if (q.Cigar != null) q.Cigar = SwFixCigar(ref p, q.Cigar);
                int subo = p.G2 > opt.T ? p.G2 : opt.T;
                if (p.Flag >> 16 == 1 || p.Flag >> 16 == 2) c = (float)(c * .5);
                if (p.NSeeds < 2) c = (float)(c * .2);
                q.Qual = (int)(c * (p.G - subo) * (250.0 / p.G + 0.03 / opt.A) + .499);
                if (q.Qual > 250) q.Qual = 250;
                if (q.Qual < 0) q.Qual = 0;
                if ((p.Flag & 1) != 0) q.Qual = 0;       // a random hit
                q.PQual = q.Qual;
                q.Nn = SwCountAmbiguous(p.K, p.Len, out q.Chr);
                q.Pos = p.K - _offsets[q.Chr];
            }
            else
            {
                q.Chr = -1;
                q.Pos = -1;
            }
        }

        return aux;
    }

    private static void SwUpdateMateAux(SwHits b, SwAux[] aux, SwHits m, SwAux[] mate)
    {
        for (int i = 0; i < b.N; ++i)
        {
            ref SwAux q = ref aux[i];
            q.Flag |= 1;
            if (m.N == 0) q.Flag |= 8;
            if (m.N == 1)
            {
                q.MChr = mate[0].Chr;
                q.MPos = mate[0].Pos;
                if ((mate[0].Flag & 0x10) != 0) q.Flag |= 0x20;
                if (q.Chr == q.MChr)
                {
                    if (q.MPos + m.A[0].Len > q.Pos) q.ISize = q.MPos + m.A[0].Len - q.Pos;
                    else q.ISize = q.MPos - q.Pos - b.A[0].Len;
                }
                else q.ISize = 0;
            }
            else
            {
                q.MChr = -1;
                q.MPos = -1;
            }
        }

        if (b.N == 1 && m.N == 1)                        // mapping quality of the pair
        {
            SwHit p = b.A[0];
            if ((p.Flag & SwMateSw) != 0)
            {
                if ((p.Flag & SwTandem) == 0 && aux[0].PQual < 20) aux[0].PQual = 20;
                if (aux[0].PQual >= mate[0].Qual) aux[0].PQual = mate[0].Qual;
            }
            else if ((p.Flag & 2) != 0 && (m.A[0].Flag & SwMateSw) == 0 && (p.Flag & SwTandem) == 0)
            {
                aux[0].PQual += 20;
                if (aux[0].PQual > mate[0].Qual) aux[0].PQual = mate[0].Qual;
                if (aux[0].PQual < aux[0].Qual) aux[0].PQual = aux[0].Qual;
            }
        }
    }

    /// <summary><c>nt_comp_table</c> of <c>bwtsw2_aux.c</c>.</summary>
    private static char SwComplement(char c)
    {
        const string upper = "NTVGHNNCDNNMNKNNNNYSANBWXRN";
        const string lower = "ntvghnncdnnmnknnnnysanbwxrn";
        if (c is >= '@' and <= 'Z') return upper[c - '@'];
        if (c is >= '`' and <= 'z') return lower[c - '`'];
        return 'N';
    }

    private List<BwaMemSamRecord> SwRecords(BwaSwOptions options, SwRead read, SwHits b, SwAux[] aux, bool paired)
    {
        var records = new List<BwaMemSamRecord>(Math.Max(1, b.N));
        int l = read.Sequence.Length;
        if (b.N == 0)
        {
            records.Add(new BwaMemSamRecord(read.Name, 4, "*", 0, 0, "*", "*", 0, 0, read.Sequence, read.Quality ?? "*", Array.Empty<string>()));
            return records;
        }

        for (int i = 0; i < b.N; ++i)
        {
            SwHit p = b.A[i];
            SwAux q = aux[i];
            if (q.Cigar == null) q.Flag |= 4;
            string cigar = "*";
            int mapq = 0;
            if (p.L == 0 && q.Cigar != null)
            {
                mapq = q.PQual;
                cigar = string.Concat(q.Cigar.Select(c => c.Length.ToString(CultureInfo.InvariantCulture) + (options.HardClip ? "MIDNHHP" : "MIDNSHP")[c.Op]));
            }

            string mateName = "*";
            long matePosition = 0, length = 0;
            if (paired)
            {
                if (q.MChr == q.Chr) mateName = "=";
                else if (q.MChr >= 0) mateName = _names[q.MChr];
                matePosition = q.MPos + 1;
                length = q.ISize;
            }

            int beg = 0, end = l;
            if (options.HardClip && q.Cigar is { Count: > 0 })
            {
                if (q.Cigar[0].Op == 4) beg += q.Cigar[0].Length;
                if (q.Cigar[^1].Op == 4) end -= q.Cigar[^1].Length;
            }

            bool reverse = (p.Flag & 0x10) != 0;
            var sequence = new char[Math.Max(0, end - beg)];
            var quality = read.Quality == null ? null : new char[sequence.Length];
            for (int j = beg; j < end; ++j)
            {
                sequence[j - beg] = reverse ? SwComplement(read.Sequence[l - 1 - j]) : read.Sequence[j];
                if (quality != null) quality[j - beg] = read.Quality![reverse ? l - 1 - j : j];
            }

            var tags = new List<string>(7) { $"AS:i:{p.G}", $"XS:i:{p.G2}", $"XF:i:{p.Flag >> 16}", $"XE:i:{p.NSeeds}", $"NM:i:{q.Nm}" };
            if (q.Nn != 0) tags.Add($"XN:i:{q.Nn}");
            int type = ((p.Flag & SwMateSw) != 0 ? 1 : 0) | ((p.Flag & SwTandem) != 0 ? 2 : 0);
            if (type != 0) tags.Add($"XT:i:{type}");
            if (options.CopyComment && read.Comment is { Length: >= 6 } comment && comment[2] == ':' && comment[4] == ':') tags.Add(comment);
            records.Add(new BwaMemSamRecord(read.Name, q.Flag | (options.MarkSecondary && i != 0 ? 0x100 : 0), q.Chr >= 0 ? _names[q.Chr] : "*", q.Pos + 1,
                mapq, cigar, mateName, matePosition, length, new string(sequence), quality == null ? "*" : new string(quality), tags));
        }

        return records;
    }
}
