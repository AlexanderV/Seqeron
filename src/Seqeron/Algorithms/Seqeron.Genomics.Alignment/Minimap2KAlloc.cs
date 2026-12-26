// The loops follow kalloc.c literally (the circular free list is walked by the increment, the exit is inside the body).
#pragma warning disable S1994

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The thread-local allocator of minimap2 2.26 (<c>kalloc.c</c>: <c>kmalloc</c>, <c>kcalloc</c>, <c>krealloc</c>, <c>kfree</c>, <c>km_init2</c>, <c>km_destroy</c>, <c>km_stat</c>) ported over a virtual address space: the memory itself is not kept, only the
/// blocks, their sizes and their addresses, because the behaviour of the allocator (when it asks for another core, which free block it uses, how blocks merge) depends only on those. With <c>--print-qname</c> the program prints the counters of this allocator after every query
/// (<c>QM q1 700 cap=8388608,nCore=1,largest=8388608</c>); the pipeline of the port records every allocation the C program makes, with the same sizes in the same order (<see cref="KmTrace"/>), so the counters are the same.
/// </summary>
/// <remarks>
/// A core of a top-level allocator is a block of <c>malloc</c>: its address comes from <see cref="GlibcAddress"/>, and the relative order of the cores and of the allocator header decides the order of the free list that the first-fit search follows.
/// A core of a child allocator (<c>km_init2(km, 0x10000)</c>, the pool of the range-minimum chaining) is a block of its parent.
/// </remarks>
internal sealed class KAlloc
{
    private const long Unit = 16;                  // sizeof(header_t)
    private const long WordBytes = 8;              // sizeof(size_t)
    private const long KmemBytes = 48;             // sizeof(kmem_t): par, min_core_size, base (size, ptr), loop_head, core_head

    // header_t: the zero-sized "base" block and every free block of the circular list; the headers of allocated blocks are only their size
    private sealed class Hdr
    {
        internal long Addr;
        internal long Size;                        // in units
        internal Hdr? Ptr;
    }

    private readonly KAlloc? par;
    private readonly GlibcAddress? space;
    private readonly long minCoreSize;
    private readonly Hdr baseHdr;
    private Hdr? loopHead;
    private readonly List<long> cores = [];                      // the addresses of the cores, oldest first (core_head is the last)
    private readonly List<long> coreUnits = [];
    private readonly Dictionary<long, long> allocated = [];      // header address -> size in units
    private readonly long kmemAddr;                              // where the kmem_t struct lives
    private bool destroyed;

    /// <summary><c>km_init()</c>: a top-level allocator whose cores come from <c>malloc</c> (the address space <paramref name="space"/>).</summary>
    internal KAlloc(GlibcAddress space)
    {
        this.space = space;
        minCoreSize = 0x80000;
        kmemAddr = space.Malloc(KmemBytes);
        baseHdr = new Hdr { Addr = kmemAddr + 16 };
    }

    /// <summary><c>km_init2(parent, minCore)</c>: an allocator whose cores are blocks of <paramref name="parent"/>.</summary>
    internal KAlloc(KAlloc parent, long minCore)
    {
        par = parent;
        minCoreSize = minCore > 0 ? minCore : parent.minCoreSize - 2;
        kmemAddr = parent.Malloc(KmemBytes);
        baseHdr = new Hdr { Addr = kmemAddr + 16 };
    }

    private Hdr MoreCore(long nu)
    {
        nu = (nu + 1 + (minCoreSize - 1)) / minCoreSize * minCoreSize;      // the first +1 for the core header
        long bytes = nu * Unit;
        long q = par is null ? space!.Malloc(bytes) : par.Malloc(bytes);
        cores.Add(q);
        coreUnits.Add(nu);
        // the whole core but its header unit is one free block, whose header is the unit after the core header
        FreeBlock(q + Unit, nu - 1);
        return loopHead!;
    }

    // kfree() of the block whose header is at hdrAddr and whose size is `size` units
    private void FreeBlock(long hdrAddr, long size)
    {
        var p = new Hdr { Addr = hdrAddr, Size = size };
        Hdr q;
        for (q = loopHead!; !(p.Addr > q.Addr && p.Addr < q.Ptr!.Addr); q = q.Ptr!)
        {
            if (q.Addr >= q.Ptr!.Addr && (p.Addr > q.Addr || p.Addr < q.Ptr.Addr))
                break;
        }

        if (p.Addr + (p.Size * Unit) == q.Ptr!.Addr)
        {
            p.Size += q.Ptr.Size;                  // two adjacent blocks: merge p and q->ptr
            p.Ptr = q.Ptr.Ptr;
        }
        else if (p.Addr + (p.Size * Unit) > q.Ptr.Addr && q.Ptr.Addr >= p.Addr)
        {
            throw new InvalidOperationException("[kfree] The end of the allocated block enters a free block.");
        }
        else
        {
            p.Ptr = q.Ptr;
        }

        if (q.Addr + (q.Size * Unit) == p.Addr)
        {
            q.Size += p.Size;                      // two adjacent blocks: merge q and p
            q.Ptr = p.Ptr;
            loopHead = q;
        }
        else if (q.Addr + (q.Size * Unit) > p.Addr && p.Addr >= q.Addr)
        {
            throw new InvalidOperationException("[kfree] The end of a free block enters the allocated block.");
        }
        else
        {
            loopHead = p;
            q.Ptr = p;
        }
    }

    /// <summary><c>kmalloc</c> (and <c>kcalloc</c>: the zero fill does not change the allocator): the address of the block, 0 for a request of zero bytes.</summary>
    internal long Malloc(long nBytes)
    {
        if (nBytes == 0)
            return 0;
        long nUnits = (nBytes + WordBytes + Unit - 1) / Unit;
        if (loopHead is null)
        {
            baseHdr.Ptr = baseHdr;
            loopHead = baseHdr;
        }

        var q = loopHead;
        for (var p = q.Ptr!; ; q = p, p = p.Ptr!)
        {
            if (p.Size >= nUnits)
            {
                long at;
                if (p.Size == nUnits)
                {
                    q.Ptr = p.Ptr;                 // no need to split the block
                    at = p.Addr;
                }
                else
                {
                    p.Size -= nUnits;              // split the block: the memory is allocated at its end
                    at = p.Addr + (p.Size * Unit);
                }

                allocated[at] = nUnits;
                loopHead = q;
                return at + WordBytes;
            }

            if (p == loopHead)
                p = MoreCore(nUnits);
        }
    }

    /// <summary><c>krealloc</c>.</summary>
    internal long Realloc(long ap, long nBytes)
    {
        if (nBytes == 0)
        {
            Free(ap);
            return 0;
        }

        if (ap == 0)
            return Malloc(nBytes);
        long cap = (allocated[ap - WordBytes] * Unit) - WordBytes;
        if (cap >= nBytes)
            return ap;
        long q = Malloc(nBytes);
        Free(ap);
        return q;
    }

    /// <summary><c>kfree</c>.</summary>
    internal void Free(long ap)
    {
        if (ap == 0)
            return;
        long at = ap - WordBytes;
        long size = allocated[at];
        allocated.Remove(at);
        FreeBlock(at, size);
    }

    /// <summary><c>km_destroy</c>: the cores go back to the parent (or to <c>free</c>) from the newest to the oldest, then the struct itself.</summary>
    internal void Destroy()
    {
        if (destroyed)
            return;
        destroyed = true;
        for (int i = cores.Count - 1; i >= 0; i--)
        {
            if (par is null)
                space!.Free(cores[i]);
            else
                par.Free(cores[i]);
        }

        if (par is not null)
            par.Free(kmemAddr);
        else
            space!.Free(kmemAddr);
    }

    /// <summary><c>km_stat</c>: the capacity, the number of cores, the largest core in bytes and the number of free blocks (the program asserts that it equals the number of cores: no memory is leaked).</summary>
    internal (long Capacity, long Cores, long Largest, long Blocks) Stat()
    {
        long capacity = 0, largest = 0, blocks = 0;
        if (loopHead is not null)
        {
            for (var p = loopHead; ; p = p.Ptr!)
            {
                if (p.Size != 0)
                    blocks++;
                if (p.Ptr == loopHead)
                    break;
            }
        }

        for (int i = 0; i < cores.Count; i++)
        {
            long size = coreUnits[i] * Unit;
            capacity += size;
            largest = Math.Max(largest, size);
        }

        return (capacity, cores.Count, largest, blocks);
    }
}

/// <summary>
/// Where <c>malloc</c> of glibc puts the blocks that the allocator asks for. A request at or above the <c>mmap</c> threshold is mapped (below the earlier mappings, rounded up to a page); a smaller one is taken from the arena of the thread (best fit among the freed chunks, otherwise
/// from the top; freed chunks merge with their neighbours). Freeing a mapped chunk larger than the threshold (and not larger than 32 MiB) raises the threshold to its size: the dynamic threshold of glibc, so after the cores of one batch have been freed the same size comes from the arena.
/// </summary>
internal sealed class GlibcAddress
{
    private const long Page = 4096;
    private const long MmapThresholdMax = 32L * 1024 * 1024;
    private const long TcacheMax = 1032;

    private readonly bool mapDown;
    private long mmapThreshold;
    private long nextMap;
    private long top;
    private readonly Dictionary<long, (long Size, bool Mapped)> chunks = [];      // user address -> (chunk size, mapped)
    private readonly List<(long Addr, long Size)> freeList = [];                  // free chunks of the arena by address (merged)
    private readonly Dictionary<long, Stack<long>> tcache = [];                   // chunk size -> chunk addresses

    /// <param name="mappedBelowArena">True when the mappings lie below the arena (a core that is a mapped block then has a lower address than the header of the allocator).</param>
    /// <param name="initialThreshold">The <c>mmap</c> threshold when the mapping starts (the largest block freed before, at least 128 KiB).</param>
    internal GlibcAddress(bool mappedBelowArena = true, long initialThreshold = 128 * 1024)
    {
        mmapThreshold = Math.Max(128 * 1024, initialThreshold);
        mapDown = mappedBelowArena;
        top = 0x7f8000000000;
        nextMap = mappedBelowArena ? 0x7f7000000000 : 0x7f9000000000;
    }

    private static long ChunkSize(long bytes) => Math.Max(32, (bytes + 8 + 15) & ~15L);

    internal long Malloc(long bytes)
    {
        long nb = ChunkSize(bytes);
        if (nb >= mmapThreshold)
        {
            long size = (nb + 8 + Page - 1) / Page * Page;
            long at;
            if (mapDown)
            {
                nextMap -= size;
                at = nextMap;
            }
            else
            {
                at = nextMap;
                nextMap += size;
            }

            chunks[at + 16] = (size, true);
            return at + 16;
        }

        if (nb <= TcacheMax && tcache.TryGetValue(nb, out var stack) && stack.Count > 0)
        {
            long a = stack.Pop();
            chunks[a + 16] = (nb, false);
            return a + 16;
        }

        int best = -1;
        for (int i = 0; i < freeList.Count; i++)
        {
            if (freeList[i].Size >= nb && (best < 0 || freeList[i].Size < freeList[best].Size))
                best = i;
        }

        long chunk;
        if (best >= 0)
        {
            var (addr, size) = freeList[best];
            chunk = addr;
            if (size - nb >= 32)
            {
                freeList[best] = (addr + nb, size - nb);
            }
            else
            {
                nb = size;
                freeList.RemoveAt(best);
            }
        }
        else
        {
            chunk = top;
            top += nb;
        }

        chunks[chunk + 16] = (nb, false);
        return chunk + 16;
    }

    internal void Free(long user)
    {
        var (size, mapped) = chunks[user];
        chunks.Remove(user);
        if (mapped)
        {
            if (size > mmapThreshold && size <= MmapThresholdMax)
                mmapThreshold = size;
            return;
        }

        long start = user - 16;
        if (size <= TcacheMax)
        {
            if (!tcache.TryGetValue(size, out var stack))
                tcache[size] = stack = new Stack<long>();
            if (stack.Count < 7)
            {
                stack.Push(start);
                return;
            }
        }

        // merge with the free neighbours and with the top
        int idx = 0;
        while (idx < freeList.Count && freeList[idx].Addr < start)
            idx++;
        long s = start, z = size;
        if (idx < freeList.Count && freeList[idx].Addr == s + z)
        {
            z += freeList[idx].Size;
            freeList.RemoveAt(idx);
        }

        if (idx > 0 && freeList[idx - 1].Addr + freeList[idx - 1].Size == s)
        {
            s = freeList[idx - 1].Addr;
            z += freeList[idx - 1].Size;
            freeList.RemoveAt(idx - 1);
            idx--;
        }

        if (s + z == top)
        {
            top = s;
            return;
        }

        freeList.Insert(idx, (s, z));
    }
}
