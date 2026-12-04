namespace SuffixTree.Esa.External;

/// <summary>
/// How a <see cref="BudgetedArena"/> backs a block (work package S2.14b, requirement A1 of ADR-005: RssAnon at most 320 MB at every n). The C library keeps what a phase frees: a block below its mapping threshold is served from a heap or a per-thread arena
/// and <c>free</c> gives it back to that arena, not to the system; the threshold starts at 128 KiB and rises to the size of every mapped block that is freed, up to 32 MiB (glibc: <c>DEFAULT_MMAP_THRESHOLD_MAX</c> on a 64-bit system). After PH1 has freed its
/// blocks of 8 and 16 MiB, the 8 and 4 MiB blocks of the leaf sorters of PH3 therefore come from the arenas of their threads and stay in them when PH3 is done (96 MB at the end of PH3 at 5 x 10^8 and 10^9 symbols, 104 MB and more at the peak of PH4,
/// which maps its own blocks on top). A request of more than 32 MiB is always a mapping of its own and <c>free</c> unmaps it. A block from <see cref="MappedFromPayloadBytes"/> up to <see cref="MappedFloorBytes"/> is therefore given a backing of
/// <see cref="MappedFloorBytes"/> bytes: the pages behind the payload are never touched (a mapping is lazy, a zeroed block of <c>calloc</c> is not cleared), so nothing but address space is spent, and what the arena frees is returned at once. Where
/// the C library is another one the padding does no harm (a large block is a mapping there as well).
/// </summary>
/// <param name="MappedFloorBytes">The size of the backing of a padded block: more than the largest mapping threshold that the C library lets itself reach (32 MiB).</param>
/// <param name="MappedFromPayloadBytes">The smallest payload that is padded: the initial mapping threshold of the C library (128 KiB); a smaller block is carved from the heap arenas as before and its bytes stay small.</param>
internal readonly record struct BlockBacking(long MappedFloorBytes, long MappedFromPayloadBytes)
{
    /// <summary>The rule of the external builder: 32 MiB and 64 KiB for a payload of 128 KiB up to that size.</summary>
    internal static BlockBacking Production => new((32L << 20) + (64L << 10), 128L << 10);

    /// <summary>No padding: every block is exactly its payload (the head's behaviour; a test's reference).</summary>
    internal static BlockBacking Off => new(0, long.MaxValue);

    /// <summary>True when a block of <paramref name="payloadBytes"/> is padded: it is from the minimum on and shorter than the floor (a block of the floor or more is a mapping of its own already and is not padded).</summary>
    internal bool Applies(long payloadBytes) => payloadBytes >= MappedFromPayloadBytes && payloadBytes < MappedFloorBytes;
}
