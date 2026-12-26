using System.Diagnostics;
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The debug state of the <c>minimap2</c> program (<c>mm_dbg_flag</c> of misc.c, <c>--no-kalloc</c>, <c>--print-qname</c>, <c>--print-seeds</c>, <c>--print-aln-seq</c>, <c>--print-chains</c>, <c>--cap-kalloc</c>) and the text it writes to the standard error:
/// the <c>QR</c> / <c>QT</c> lines of <c>worker_for</c>, the <c>RS</c> / <c>SD</c> lines and the <c>CN</c> lines of <c>mm_map_frag</c>, the sequence lines of <c>mm_align_pair</c>.
/// </summary>
internal sealed class MmDebug(StringBuilder err, int flag, long capKalloc)
{
    internal const int NoKalloc = 0x1, PrintQname = 0x2, PrintSeed = 0x4, PrintAlnSeq = 0x8, PrintChain = 0x10;

    /// <summary>The standard error of the run.</summary>
    internal StringBuilder Err { get; } = err;

    /// <summary><c>mm_dbg_flag</c>.</summary>
    internal int Flag { get; } = flag;

    /// <summary><c>mm_mapopt_t::cap_kalloc</c> (<c>--cap-kalloc</c>, default 1 000 000 000).</summary>
    internal long CapKalloc { get; } = capKalloc;

    /// <summary>True when the debug options write something while mapping.</summary>
    internal bool Active => (Flag & (PrintQname | PrintSeed | PrintAlnSeq | PrintChain)) != 0;

    // QR of worker_for and the clock of QT: realtime() - t
    private long started;

    // the thread-local allocator of the mini-batch being mapped (mm_tbuf_t::km): only with --print-qname and without --no-kalloc, the only options whose output depends on it
    private GlibcAddress? space;

    /// <summary>The allocator of the batch (null when its counters are not printed).</summary>
    internal KAlloc? Km { get; private set; }

    /// <summary>True when the run replays the allocations of the program (<c>--print-qname</c> prints the counters of the allocator).</summary>
    internal bool TracesAllocator => (Flag & PrintQname) != 0 && (Flag & NoKalloc) == 0;

    /// <summary>The start of a mini-batch (<c>mm_tbuf_init</c> in step 0 of the pipeline).</summary>
    internal void BeginBatch()
    {
        if (TracesAllocator)
            Km = new KAlloc(space ??= new GlibcAddress());
    }

    /// <summary>The end of a mini-batch (<c>mm_tbuf_destroy</c> in step 2 of the pipeline).</summary>
    internal void EndBatch()
    {
        Km?.Destroy();
        Km = null;
    }

    /// <summary>The end of <c>mm_map_frag</c>: the line <c>QM</c>, the check that no memory leaked and the reset of the allocator when it holds too much memory.</summary>
    internal void AfterFragment(string name, int queryLength)
    {
        if (Km is null)
            return;
        var (capacity, cores, largest, blocks) = Km.Stat();
        Err.Append("QM\t").Append(name).Append('\t').Append(queryLength.ToString(CultureInfo.InvariantCulture)).Append("\tcap=").Append(capacity.ToString(CultureInfo.InvariantCulture))
            .Append(",nCore=").Append(cores.ToString(CultureInfo.InvariantCulture)).Append(",largest=").Append(largest.ToString(CultureInfo.InvariantCulture)).Append('\n');
        if (blocks != cores)
            throw new InvalidOperationException("The replay of the allocations leaks memory (the program asserts n_blocks == n_cores).");
        if (largest > 1L << 28 || (CapKalloc > 0 && capacity > CapKalloc))
        {
            Err.Append("[W::mm_map_frag] reset thread-local memory after read ").Append(name).Append('\n');
            Km.Destroy();
            Km = new KAlloc(space!);
        }
    }

    internal void QueryStart(string name, int length)
    {
        if ((Flag & PrintQname) == 0)
            return;
        Err.Append("QR\t").Append(name).Append("\t0\t").Append(length.ToString(CultureInfo.InvariantCulture)).Append('\n');
        started = Stopwatch.GetTimestamp();
    }

    internal void QueryEnd(string name)
    {
        if ((Flag & PrintQname) == 0)
            return;
        double seconds = Stopwatch.GetElapsedTime(started).TotalSeconds;
        Err.Append("QT\t").Append(name).Append("\t0\t").Append(CFormat.Fixed(seconds, 6)).Append('\n');
    }
}

public static partial class Minimap2Chaining
{
    // "RS" / "SD" of mm_map_frag (--print-seeds): the repeat length and the sorted anchors
    private static void PrintSeeds(MmDebug? dbg, MmIndex mi, int repLen, Mm128[] a)
    {
        if (dbg is null || (dbg.Flag & MmDebug.PrintSeed) == 0)
            return;
        var err = dbg.Err;
        err.Append("RS\t").Append(repLen.ToString(CultureInfo.InvariantCulture)).Append('\n');
        for (int i = 0; i < a.Length; i++)
            AppendAnchor(err, "SD\t", mi, a, i, i == 0);
    }

    // "CN" of mm_map_frag (--print-seeds and --print-chains): the anchors of every chain, the chain number first
    private static void PrintChains(MmDebug? dbg, MmIndex mi, List<Reg> regs, Mm128[] a)
    {
        if (dbg is null || (dbg.Flag & (MmDebug.PrintSeed | MmDebug.PrintChain)) == 0)
            return;
        for (int j = 0; j < regs.Count; j++)
            for (int i = regs[j].As; i < regs[j].As + regs[j].Cnt; i++)
                AppendAnchor(dbg.Err, "CN\t" + j.ToString(CultureInfo.InvariantCulture) + "\t", mi, a, i, i == regs[j].As);
    }

    // name, position, strand, query position, span and the diagonal difference to the previous anchor (0 for the first of the list)
    private static void AppendAnchor(StringBuilder err, string prefix, MmIndex mi, Mm128[] a, int i, bool first)
    {
        var m = a[i];
        int diff = 0;
        if (!first)
            diff = unchecked(((int)m.Y - (int)a[i - 1].Y) - ((int)m.X - (int)a[i - 1].X));
        int rid = (int)(m.X << 1 >> 33);
        err.Append(prefix).Append(mi.Names.Length > rid ? mi.Names[rid] : "").Append('\t')
            .Append(unchecked((int)m.X).ToString(CultureInfo.InvariantCulture)).Append('\t').Append(m.X >> 63 != 0 ? '-' : '+').Append('\t')
            .Append(unchecked((int)m.Y).ToString(CultureInfo.InvariantCulture)).Append('\t').Append(((int)(m.Y >> 32 & 0xff)).ToString(CultureInfo.InvariantCulture)).Append('\t')
            .Append(diff.ToString(CultureInfo.InvariantCulture)).Append('\n');
    }

    // the two blocks of mm_align_pair (--print-aln-seq): the header with both sequences before the alignment, the score and the CIGAR after it
    private static void PrintAlnSeqBefore(MmDebug? dbg, MinimapMapOptions o, byte[] qseq, byte[] tseq, int w, Ksw2Option flag)
    {
        if (dbg is null || (dbg.Flag & MmDebug.PrintAlnSeq) == 0)
            return;
        var sc = o.Scoring;
        var err = dbg.Err;
        err.Append("===> q=(").Append(sc.GapOpen).Append(',').Append(sc.GapOpen2).Append("), e=(").Append(sc.GapExtend).Append(',').Append(sc.GapExtend2)
            .Append("), bw=").Append(w).Append(", flag=").Append((int)flag).Append(", zdrop=").Append(sc.ZDrop).Append(" <===\n");
        foreach (byte c in tseq)
            err.Append("ACGTN"[c]);
        err.Append('\n');
        foreach (byte c in qseq)
            err.Append("ACGTN"[c]);
        err.Append('\n');
    }

    private static void PrintAlnSeqAfter(MmDebug? dbg, AlnEz ez)
    {
        if (dbg is null || (dbg.Flag & MmDebug.PrintAlnSeq) == 0)
            return;
        var err = dbg.Err;
        err.Append("score=").Append(ez.Score.ToString(CultureInfo.InvariantCulture)).Append(", cigar=");
        foreach (uint c in ez.Cigar)
            err.Append((c >> 4).ToString(CultureInfo.InvariantCulture)).Append("MIDNSHP=XB"[(int)(c & 0xf)]);
        err.Append('\n');
    }
}
