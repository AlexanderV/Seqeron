using System.Buffers;
using System.Runtime.InteropServices;
using SuffixTree.Indexing;

namespace SuffixTree.Esa;

/// <summary>
/// The search of a pattern on both strands (work package S3.2, ADR-006 section 2) as extension members over <see cref="ISuffixIndexSearch"/>: the pattern is searched as itself and as its reverse complement against the
/// <b>one</b> index (no second index, no <c>T # rc(T)</c>), by the query side, in memory and over an opened container alike (they are one interface). The cost of <see cref="StrandMode.Both"/> is two searches of one pattern
/// and nothing in memory. The conventions are those of ADR-006 section 15.1: the empty pattern follows the library (<see cref="ISuffixIndexSearch.LongCount"/> of it is <c>n</c>, so it has <c>n</c> hits per strand and
/// <c>2n</c> in <see cref="StrandMode.Both"/>); <see cref="StrandMode.Both"/> is every forward hit, then every reverse hit (the order within a strand is the engine's); a pattern that is its own reverse complement is
/// counted twice; the complement is needed only for <see cref="StrandMode.Reverse"/> and <see cref="StrandMode.Both"/>, and a letter without one is refused by name <b>before</b> any hit is computed; N and the IUPAC letters are
/// ordinary letters; a code unit that is not in the text makes the pattern absent (count 0). A pattern of any length is allowed: its reverse complement is built on the stack up to 256 letters and in a pooled array above that,
/// so a call allocates nothing once the pool is warm. The matches of a query (the MEM and MUM walks over the query and over its reverse complement) are
/// <see cref="FindMaximalExactMatches(ISuffixTreeAnalysis, string, int, StrandMode, StrandAlphabet)"/> and <see cref="FindMaximalUniqueMatches(ISuffixTreeAnalysis, string, int, StrandMode, StrandAlphabet, MumUniqueness)"/>.
/// </summary>
public static partial class StrandSearch
{
    private const int StackLetters = 256;
    private const int ChunkHits = 1 << 20;

    /// <summary>The number of hits of <paramref name="pattern"/> on the strands of <paramref name="mode"/>: <c>count(p)</c>, <c>count(rc p)</c>, or their sum (a palindrome is counted twice).</summary>
    /// <param name="index">The index.</param>
    /// <param name="pattern">The pattern; the empty pattern counts <c>n</c> per strand.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement (not read in <see cref="StrandMode.Forward"/>).</param>
    /// <returns>The count, at 64 bits.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="index"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="pattern"/> has none; the message names the first such letter by index, its code and its index.</exception>
    /// <exception cref="ObjectDisposedException">The index is disposed.</exception>
    public static long LongCount(this ISuffixIndexSearch index, ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet)
    {
        Validate(index, mode, alphabet);
        if (mode == StrandMode.Forward) return index.LongCount(pattern);
        char[]? rented = null;
        Span<char> stack = stackalloc char[pattern.Length <= StackLetters ? pattern.Length : 0];
        try
        {
            ReadOnlySpan<char> reverse = ReverseOf(pattern, stack, ref rented, alphabet);
            long count = index.LongCount(reverse);
            return mode == StrandMode.Reverse ? count : count + index.LongCount(pattern);
        }
        finally
        {
            Return(rented);
        }
    }

    /// <summary>Whether <paramref name="pattern"/> has at least one hit on the strands of <paramref name="mode"/> (<c>LongCount &gt; 0</c>; for the empty pattern over an empty text that is false, where <c>TryFind</c> of the empty pattern is true).</summary>
    /// <param name="index">The index.</param>
    /// <param name="pattern">The pattern.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <returns>True when there is a hit.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="index"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="pattern"/> has none (refused by name, before any search).</exception>
    /// <exception cref="ObjectDisposedException">The index is disposed.</exception>
    public static bool Exists(this ISuffixIndexSearch index, ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet)
    {
        Validate(index, mode, alphabet);
        if (mode == StrandMode.Forward) return index.LongCount(pattern) > 0;
        char[]? rented = null;
        Span<char> stack = stackalloc char[pattern.Length <= StackLetters ? pattern.Length : 0];
        try
        {
            ReadOnlySpan<char> reverse = ReverseOf(pattern, stack, ref rented, alphabet);
            if (mode == StrandMode.Reverse) return index.LongCount(reverse) > 0;
            return index.LongCount(pattern) > 0 || index.LongCount(reverse) > 0;
        }
        finally
        {
            Return(rented);
        }
    }

    /// <summary>
    /// Lazy, paged locate of <paramref name="pattern"/> on the strands of <paramref name="mode"/>: writes up to <paramref name="hits"/>.Length hits after skipping the first <paramref name="skip"/> of them, and returns the number
    /// written. The hits are the forward hits, then the reverse hits (<see cref="StrandMode.Both"/>); the order within a strand is the engine's (suffix-array order for the enhanced suffix array), so paging with a growing
    /// <paramref name="skip"/> enumerates every hit once. Allocates nothing.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="pattern">The pattern; the empty pattern has <c>n</c> hits per strand.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="skip">How many hits to skip, over the concatenation of the strands (forward first); may exceed 2^31.</param>
    /// <param name="hits">Receives the hits; an empty span writes nothing (and a letter without a complement is still refused).</param>
    /// <returns>The number of hits written, at most <paramref name="hits"/>.Length; 0 when the pattern does not occur or <paramref name="skip"/> is at or beyond the count.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="index"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value, or <paramref name="skip"/> is negative (also when the pattern does not occur).</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="pattern"/> has none (refused by name, before any hit).</exception>
    /// <exception cref="ObjectDisposedException">The index is disposed.</exception>
    public static int Locate(this ISuffixIndexSearch index, ReadOnlySpan<char> pattern, StrandMode mode, StrandAlphabet alphabet, long skip, Span<StrandHit> hits)
    {
        Validate(index, mode, alphabet);
        ArgumentOutOfRangeException.ThrowIfNegative(skip);
        char[]? rented = null;
        Span<char> stack = stackalloc char[mode != StrandMode.Forward && pattern.Length <= StackLetters ? pattern.Length : 0];
        try
        {
            ReadOnlySpan<char> reverse = mode == StrandMode.Forward ? default : ReverseOf(pattern, stack, ref rented, alphabet);
            if (hits.IsEmpty)
            {
                _ = index.TextLength;                                                              // an empty span touches the index all the same: a disposed index throws
                return 0;
            }

            int written = 0;
            long reverseSkip = skip;
            if (mode != StrandMode.Reverse)
            {
                written = LocateStrand(index, pattern, Strand.Forward, skip, hits);
                if (mode == StrandMode.Forward || written == hits.Length) return written;
                long forwardCount = written > 0 || skip == 0 ? skip + written : index.LongCount(pattern);
                reverseSkip = Math.Max(0, skip - forwardCount);
            }

            return written + LocateStrand(index, reverse, Strand.Reverse, reverseSkip, hits[written..]);
        }
        finally
        {
            Return(rented);
        }
    }

    /// <summary>
    /// Fills <paramref name="hits"/> with the hits of <paramref name="searched"/> (the pattern, or its reverse complement) from the hit number <paramref name="skip"/> of that strand on. The positions that the interface writes
    /// are <see cref="long"/>s; they are written into the first third of the span itself (<see cref="MemoryMarshal.Cast{TFrom, TTo}(Span{TFrom})"/>: a <see cref="StrandHit"/> is 24 bytes, three longs wide) and widened in place
    /// from the last to the first, so that no buffer is needed and a page of any length is one call of the index (a page above 2^20 hits is taken in chunks).
    /// <b>Why the widening in place is sound:</b> hit <c>i</c> occupies the bytes <c>24i .. 24i + 23</c>; a position that is still to be read, <c>j &lt; i</c>, lies at the bytes <c>8j .. 8j + 7</c>, and
    /// <c>8j + 8 &lt;= 8i &lt;= 24i</c>, so the write of hit <c>i</c> (and of every hit above it, which lies higher still) never reaches it; position <c>i</c> itself is read into a local before hit <c>i</c> is written.
    /// The argument needs only that the size of a hit is a multiple of 8 bytes and at least 8, which a test pins (and the layout of <see cref="StrandHit"/> is allowed to be any such size).
    /// </summary>
    private static int LocateStrand(ISuffixIndexSearch index, ReadOnlySpan<char> searched, Strand strand, long skip, Span<StrandHit> hits)
    {
        int length = searched.Length;
        int total = 0;
        while (total < hits.Length)
        {
            Span<StrandHit> rest = hits[total..];
            int take = Math.Min(rest.Length, ChunkHits);
            Span<long> positions = MemoryMarshal.Cast<StrandHit, long>(rest[..take])[..take];
            int got = index.Locate(searched, skip + total, positions);
            if (got > 0) Widen(positions[..got], rest[..got], strand, strand == Strand.Forward ? 0 : index.TextLength, length);
            total += got;
            if (got < take) break;
        }

        return total;
    }

    /// <summary>Widens <paramref name="positions"/> (the first longs of the memory of <paramref name="hits"/>) to hits, from the last to the first (the argument is the one of <see cref="LocateStrand"/>: a hit is 24 bytes, a position still to be read lies below it).</summary>
    private static void Widen(ReadOnlySpan<long> positions, Span<StrandHit> hits, Strand strand, long textLength, int length)
    {
        if (strand == Strand.Forward)
        {
            for (int i = hits.Length - 1; i >= 0; i--)
            {
                long p = positions[i];
                hits[i] = new StrandHit(Strand.Forward, p, length, p);
            }

            return;
        }

        for (int i = hits.Length - 1; i >= 0; i--)
        {
            long p = positions[i];
            hits[i] = new StrandHit(Strand.Reverse, p, length, textLength - (p + length));
        }
    }

    /// <summary>The reverse complement of <paramref name="pattern"/> into <paramref name="stack"/>, or into a pooled array (returned through <paramref name="rented"/>) when it does not fit; a letter without a complement is refused by name.</summary>
    private static ReadOnlySpan<char> ReverseOf(ReadOnlySpan<char> pattern, Span<char> stack, ref char[]? rented, StrandAlphabet alphabet)
    {
        if (pattern.Length > stack.Length) rented = ArrayPool<char>.Shared.Rent(pattern.Length);
        Span<char> destination = (rented is null ? stack : rented)[..pattern.Length];
        alphabet.ReverseComplement(pattern, destination);
        return destination;
    }

    private static void Return(char[]? rented)
    {
        if (rented is not null) ArrayPool<char>.Shared.Return(rented);
    }

    private static void Validate(ISuffixIndexSearch index, StrandMode mode, StrandAlphabet alphabet)
    {
        ArgumentNullException.ThrowIfNull(index);
        ArgumentNullException.ThrowIfNull(alphabet);
        ValidateMode(mode);
    }

    private static void ValidateMode(StrandMode mode)
    {
        if (mode is not (StrandMode.Forward or StrandMode.Reverse or StrandMode.Both))
            throw new ArgumentOutOfRangeException(nameof(mode), mode, "The strand mode is not Forward, Reverse or Both.");
    }
}
