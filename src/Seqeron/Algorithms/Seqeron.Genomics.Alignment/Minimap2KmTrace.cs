namespace Seqeron.Genomics.Alignment;

/// <summary>A <c>kvec_t</c> of minimap2 on the thread-local allocator: its growth (<c>kv_resize</c> rounds up to a power of two, <c>kv_push</c> doubles from 2) as requests to <see cref="KAlloc"/>.</summary>
internal sealed class KmVec(int elementSize)
{
    internal long N, M, A;

    /// <summary><c>kv_resize(type, km, v, s)</c>.</summary>
    internal void Resize(long s)
    {
        if (M >= s)
            return;
        long m = s - 1;
        m |= m >> 1;
        m |= m >> 2;
        m |= m >> 4;
        m |= m >> 8;
        m |= m >> 16;
        M = m + 1;
        A = KmTrace.R(A, elementSize * M);
    }

    /// <summary>One <c>kv_push</c>.</summary>
    internal void Push()
    {
        if (N == M)
        {
            M = M != 0 ? M << 1 : 2;
            A = KmTrace.R(A, elementSize * M);
        }

        N++;
    }

    /// <summary><c>kv_push</c> on a vector that holds <paramref name="n"/> elements (the caller keeps the count).</summary>
    internal void PushAt(long n)
    {
        if (n == M)
        {
            M = M != 0 ? M << 1 : 2;
            A = KmTrace.R(A, elementSize * M);
        }
    }

    /// <summary><c>if (v->n == v->m) kv_resize(type, km, *v, v->n + 1)</c> on a vector that holds <paramref name="n"/> elements.</summary>
    internal void GrowAt(long n)
    {
        if (n == M)
            Resize(n + 1);
    }

    /// <summary><c>kfree(km, v.a)</c>.</summary>
    internal void Free()
    {
        KmTrace.F(A);
        A = 0;
    }
}

/// <summary>The node pool of the range-minimum chaining (<c>KALLOC_POOL_INIT(rmq, lc_elem_t)</c> over <c>km_init2(km, 0x10000)</c>): the nodes are allocated one by one from the child allocator and never freed one by one; the array of free nodes grows by <c>Kexpand</c>.</summary>
internal sealed class KmPool
{
    private const int NodeBytes = 56;              // sizeof(lc_elem_t)
    private const int PoolBytes = 40;              // sizeof(kmp_rmq_t): cnt, n, max, buf, km
    private readonly KAlloc? child;
    private long buf, n, max;

    internal KmPool()
    {
        if (KmTrace.Km is { } km)
        {
            child = new KAlloc(km, 0x10000);
            child.Malloc(PoolBytes);
        }
    }

    /// <summary><c>kmp_alloc_rmq</c>.</summary>
    internal void Alloc()
    {
        if (n == 0)
            child?.Malloc(NodeBytes);
        else
            n--;
    }

    /// <summary><c>kmp_free_rmq</c>.</summary>
    internal void Free()
    {
        if (n == max)
        {
            max = max >= 4 ? max + (max >> 1) : 16;
            if (child is not null)
                buf = child.Realloc(buf, max * 8);
        }

        n++;
    }

    /// <summary><c>km_destroy(mem_mp)</c>.</summary>
    internal void Destroy() => child?.Destroy();
}

/// <summary>Which of the three SSE kernels of ksw2 was called (they differ in the size of the work array).</summary>
internal enum KswKind
{
    /// <summary><c>ksw_extz2_sse</c>: one affine gap penalty.</summary>
    Z2,

    /// <summary><c>ksw_extd2_sse</c>: two affine gap penalties.</summary>
    D2,

    /// <summary><c>ksw_exts2_sse</c>: the splice model.</summary>
    S2,
}

/// <summary>
/// The allocation trace of one <c>mm_map_frag</c>: the calls the C program makes on the thread-local allocator of its mini-batch (<c>b->km</c>), replayed on a <see cref="KAlloc"/> so that <c>km_stat</c> gives the counters of the program. The functions of the
/// pipeline call these helpers where the C functions allocate; with no allocator bound (every use but <c>--print-qname</c>) they do nothing. The long-lived blocks of a query (the anchors <c>a</c>, the chains <c>u</c>, the minimizer positions, the minimizer vector) are
/// kept in thread-static fields, as the C function keeps them in its locals.
/// </summary>
internal static class KmTrace
{
    [ThreadStatic]
    private static KAlloc? km;

    /// <summary>The allocator of the batch being mapped, null when the run does not print its counters.</summary>
    internal static KAlloc? Km => km;

    /// <summary>The anchor array <c>a</c> of <c>mm_map_frag</c> (an address of the allocator).</summary>
    [ThreadStatic]
    internal static long A;

    /// <summary>The chain array <c>u</c>.</summary>
    [ThreadStatic]
    internal static long U;

    /// <summary>The array <c>mini_pos</c> of the minimizer positions.</summary>
    [ThreadStatic]
    internal static long MiniPos;

    /// <summary>The minimizer vector <c>mv</c>.</summary>
    [ThreadStatic]
    internal static KmVec? Mv;

    /// <summary>The number of chain ends (<c>n_z</c> of <c>mg_chain_backtrack</c>) of the last backtracking.</summary>
    [ThreadStatic]
    internal static int ChainEnds;

    [ThreadStatic]
    private static long chainP, chainF, chainT, chainV;

    [ThreadStatic]
    private static bool chainEarly;

    /// <summary>The start of <c>mg_lchain_dp</c> / <c>mg_lchain_rmq</c>: the arrays of the dynamic program (<c>p</c>, <c>f</c>, <c>v</c>, <c>t</c>).</summary>
    internal static void ChainBegin(long n, bool rmq)
    {
        chainEarly = false;
        if (km is null)
            return;
        if (n == 0 || A == 0)
        {
            F(A);
            A = U = 0;
            chainEarly = true;
            return;
        }

        chainP = M(8 * n);
        chainF = M(4 * n);
        if (rmq)
        {
            chainT = M(4 * n);
            chainV = M(4 * n);
        }
        else
        {
            chainV = M(4 * n);
            chainT = M(4 * n);
        }
    }

    /// <summary>The rest of the chaining: <c>mg_chain_backtrack</c> (the chain ends <c>z</c>, the chains <c>u</c>), the release of the dynamic program and <c>compact_a</c> (the anchors of the chains are copied, the old array is freed).</summary>
    internal static void ChainEnd(long nU, long nV)
    {
        int ends = ChainEnds;
        ChainEnds = 0;
        if (km is null || chainEarly)
            return;
        long z = 0, u = 0;
        if (ends > 0)
        {
            z = M(16L * ends);
            u = M(8 * nU);
            F(z);
        }

        U = u;
        F(chainP);
        F(chainF);
        F(chainT);
        if (nU == 0)
        {
            F(A);
            F(chainV);
            A = U = 0;
            return;
        }

        long b = M(16 * nV);
        F(chainV);
        long w = M(16 * nU);
        long u2 = M(8 * nU);
        F(A);
        F(w);
        F(u2);
        A = b;
    }

    /// <summary><c>mm_sketch</c> of a sequence of <paramref name="length"/> bases that produced <paramref name="count"/> minimizers: the vector is resized to hold <c>len / w</c> more, then every minimizer is pushed.</summary>
    internal static void Sketched(int length, int window, int count)
    {
        var mv = Mv;
        if (km is null || mv is null)
            return;
        mv.Resize(mv.N + (length / window));
        for (int i = 0; i < count; i++)
            mv.Push();
    }

    /// <summary>The number of minimizers after the sdust masking of a segment (<c>mv->n = n + mm_dust_minier(...)</c>).</summary>
    internal static void SetMinimizerCount(long n)
    {
        if (Mv is { } mv)
            mv.N = n;
    }

    [ThreadStatic]
    private static KmVec? sdustPerfect, sdustResult;

    [ThreadStatic]
    private static long sdustBuf, sdustQueue, sdustQueueItems;

    /// <summary><c>sdust_buf_init</c>: the buffer, the queue of the window (<c>kdq_init</c>, resized to 256 entries) and, later, the vectors of the perfect intervals and of the result.</summary>
    internal static void SdustBegin()
    {
        if (km is null)
            return;
        sdustBuf = M(64);
        sdustQueue = M(40);
        sdustQueueItems = R(M(16), 1024);
        sdustPerfect = new KmVec(16);
        sdustResult = new KmVec(8);
    }

    /// <summary>The growth of the vector of the perfect intervals (<c>kv_resize</c> in <c>find_perfect</c>) when it holds <paramref name="count"/> intervals.</summary>
    internal static void SdustPerfect(int count) => sdustPerfect?.GrowAt(count);

    /// <summary>The <c>kv_push</c> of <c>save_masked_regions</c> when the result holds <paramref name="count"/> intervals.</summary>
    internal static void SdustResult(int count) => sdustResult?.PushAt(count);

    /// <summary><c>sdust_buf_destroy</c>.</summary>
    internal static void SdustEnd()
    {
        if (km is null || sdustPerfect is null || sdustResult is null)
            return;
        F(sdustQueueItems);
        F(sdustQueue);
        sdustPerfect.Free();
        sdustResult.Free();
        F(sdustBuf);
        sdustPerfect = sdustResult = null;
    }

    [ThreadStatic]
    private static long[]? segmentU, segmentA;

    [ThreadStatic]
    private static long segmentStruct;

    /// <summary>The start of <c>mm_seg_gen</c>: the array of <c>mm_seg_t</c>.</summary>
    internal static void SegBegin(int nSegs)
    {
        if (km is null)
            return;
        segmentStruct = M(24L * nSegs);
        segmentU = new long[nSegs];
        segmentA = new long[nSegs];
    }

    /// <summary>The chain array of segment <paramref name="s"/> (<c>seg[s].u</c>).</summary>
    internal static void SegU(int s, long n)
    {
        if (segmentU is not null)
            segmentU[s] = M(8 * n);
    }

    /// <summary>The anchor array of segment <paramref name="s"/> (<c>sr->a</c>).</summary>
    internal static void SegA(int s, long n)
    {
        if (segmentA is not null)
            segmentA[s] = M(16 * n);
    }

    /// <summary><c>mm_seg_free</c>.</summary>
    internal static void SegFree()
    {
        if (segmentU is null || segmentA is null)
            return;
        foreach (long u in segmentU)
            F(u);
        foreach (long a in segmentA)
            F(a);
        F(segmentStruct);
        segmentU = segmentA = null;
    }

    /// <summary>Binds the allocator of <paramref name="debug"/> to the current thread for one <c>mm_map_frag</c>.</summary>
    internal static Scope Bind(MmDebug? debug)
    {
        var scope = new Scope(km);
        km = debug?.Km;
        A = U = MiniPos = 0;
        Mv = new KmVec(16);
        ChainEnds = 0;
        return scope;
    }

    internal readonly struct Scope(KAlloc? previous) : IDisposable
    {
        public void Dispose()
        {
#pragma warning disable S2696 // the scope restores the allocator that was bound before it
            km = previous;
#pragma warning restore S2696
        }
    }

    /// <summary><c>kmalloc</c> / <c>kcalloc</c>.</summary>
    internal static long M(long bytes) => km?.Malloc(bytes) ?? 0;

    /// <summary><c>krealloc</c>.</summary>
    internal static long R(long ptr, long bytes) => km?.Realloc(ptr, bytes) ?? 0;

    /// <summary><c>kfree</c>.</summary>
    internal static void F(long ptr) => km?.Free(ptr);

    /// <summary>Blocks that a function allocates one after the other and frees one after the other before it returns (<c>aux</c> and <c>t</c> of <c>mm_hit_sort</c>, <c>cov</c> and <c>w</c> of <c>mm_set_parent</c>, ...).</summary>
    internal static void Temp(params long[] bytes)
    {
        if (km is null)
            return;
        var blocks = new long[bytes.Length];
        for (int i = 0; i < bytes.Length; i++)
            blocks[i] = km.Malloc(bytes[i]);
        foreach (long b in blocks)
            km.Free(b);
    }

    /// <summary>A <c>kmalloc</c> that returns a block for <c>ksw_ll_qinit</c> (<c>sizeof(kswq_t) + 256 + 16 * slen * (m + 4)</c> with 16-bit scores, <c>m = 5</c>).</summary>
    internal static long LlQinit(long qlen)
    {
        long slen = (qlen + 7) / 8;
        return M(56 + 256 + (16 * slen * 9));
    }

    /// <summary>The <c>kmalloc</c> of the column pointer arrays of the extension (<c>mem</c>, <c>H</c>, <c>mem2</c>, <c>off</c>) and the growth of the CIGAR buffer <c>ez->cigar</c> by one call of a ksw2 kernel with the resulting number of CIGAR operations.</summary>
    internal static void Kernel(KswKind kind, int qlen, int tlen, sbyte[] mat, int q, int e, int q2, int e2, int w, Ksw2Option flag, int nCigar, ref long cigar, ref int mCigar)
    {
        if (km is null || qlen <= 0 || tlen <= 0)
            return;
        if (kind == KswKind.S2 && q2 <= q + e)
            return;
        if (kind == KswKind.D2 && q2 + e2 < q + e)
        {
            (q, q2) = (q2, q);
            (e, e2) = (e2, e);
        }

        int minSc = mat[1];
        for (int t = 1; t < 25; t++)
            minSc = Math.Min(minSc, mat[t]);
        if (-minSc > 2 * (q + e))
            return;
        long tlenBlocks = (tlen + 15) / 16, qlenBlocks = (qlen + 15) / 16;
        long nCol = Math.Min(qlen, tlen);
        if (kind != KswKind.S2)
        {
            if (w < 0)
                w = Math.Max(tlen, qlen);
            nCol = (Math.Min(nCol, (long)w + 1) + 15) / 16 + 1;
        }
        else
        {
            nCol = ((nCol + 15) / 16) + 1;
        }

        long perColumn = kind switch { KswKind.D2 => 8, KswKind.Z2 => 6, _ => 9 };
        bool withCigar = (flag & Ksw2Option.ScoreOnly) == 0, approxMax = (flag & Ksw2Option.ApproxMax) != 0;
        long mem = M(((tlenBlocks * perColumn) + qlenBlocks + 1) * 16);
        long h = approxMax ? 0 : M(tlenBlocks * 16 * 4);
        long mem2 = 0, off = 0;
        if (withCigar)
        {
            mem2 = M(((((long)qlen + tlen - 1) * nCol) + 1) * 16);
            off = M(((long)qlen + tlen - 1) * 4 * 2);
        }

        F(mem);
        F(h);
        if (withCigar)
        {
            PushCigarOps(ref cigar, ref mCigar, 0, nCigar);
            F(mem2);
            F(off);
        }
    }

    /// <summary><c>ksw_push_cigar</c> for the operations number <paramref name="from"/> to <paramref name="to"/> that start a new entry: the buffer grows from 4 entries by doubling.</summary>
    internal static void PushCigarOps(ref long cigar, ref int mCigar, int from, int to)
    {
        if (km is null)
            return;
        for (int n = from; n < to; n++)
        {
            if (n == mCigar)
            {
                mCigar = mCigar != 0 ? mCigar << 1 : 4;
                cigar = km.Realloc(cigar, (long)mCigar << 2);
            }
        }
    }
}
