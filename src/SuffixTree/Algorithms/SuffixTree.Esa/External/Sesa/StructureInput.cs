using System.Security.Cryptography;

namespace SuffixTree.Esa.External;

/// <summary>What the structure pass measured (reported by <see cref="SesaFile.Report"/>).</summary>
/// <param name="BitmapBytes">The permutation bitmap (n + 1 bits in whole 64-bit words).</param>
/// <param name="BufferBytes">The anonymous memory of the pass besides the bitmap, at its peak: the slots of a chunk, the write buffers of the two distributions, the stack of the child-table scan, a text block.</param>
/// <param name="SaScans">The passes that read the suffix array end to end (the order check and the distribution: two for a text that is not empty).</param>
/// <param name="ScratchPeakBytes">The scratch files of the distribution at their peak.</param>
internal readonly record struct StructureResult(long BitmapBytes, long BufferBytes, long SaScans, long ScratchPeakBytes);

/// <summary>
/// Everything that the structure pass of work package S2.8 reads of a container, as values and readers, so that the pass runs over a mapped file and over the generated sections of the tests (a closed form at 2^32 + 10 symbols) alike. The arrays are
/// read through <typeparamref name="TPos"/> (4 or 5 bytes per entry in a container) at 64-bit indexes; the LCP array is a <see cref="CompactLcp"/> (every kind, 64-bit ranks and values).
/// </summary>
/// <typeparam name="TPos">The reader of the suffix array, the child table and the PSI array.</typeparam>
internal sealed class StructureInput<TPos>
    where TPos : struct, IPosReader
{
    /// <summary>The length of the text.</summary>
    internal required long N { get; init; }

    /// <summary>The size of the alphabet (SIGMA).</summary>
    internal required int Sigma { get; init; }

    /// <summary>The letters of the alphabet in symbol order (what <c>TEXT_SHA256</c> hashes).</summary>
    internal required char[] Letters { get; init; }

    /// <summary>The recorded counts of the symbols, or null when the container has no COUNTS section.</summary>
    internal ulong[]? Counts { get; init; }

    /// <summary>The recorded SHA-256 of the text (32 zero bytes: none recorded).</summary>
    internal byte[] TextSha256 { get; init; } = new byte[SHA256.HashSizeInBytes];

    /// <summary>Whether the SHA-256 of the text is compared.</summary>
    internal bool VerifyTextSha256 { get; init; }

    /// <summary>The packed text.</summary>
    internal required MappedTextReader Text { get; init; }

    /// <summary>The LCP array.</summary>
    internal required CompactLcp Lcp { get; init; }

    /// <summary>The suffix array (n + 1 entries).</summary>
    internal required TPos Sa { get; init; }

    /// <summary>The child table (n + 1 cells).</summary>
    internal required TPos Child { get; init; }

    /// <summary>True when the cells are those of the tagged codec 2 (the kind in bits 30-31).</summary>
    internal bool ChildTagged { get; init; }

    /// <summary>The PSI array (n + 1 entries); meaningful when <see cref="HasPsi"/>.</summary>
    internal TPos Psi { get; init; }

    /// <summary>Whether the container has a PSI section.</summary>
    internal bool HasPsi { get; init; }

    /// <summary>The primary row of PSI: the rank of the suffix at position 0.</summary>
    internal long PsiPrimaryRow { get; init; }

    /// <summary>NODE_COUNT of the header.</summary>
    internal required long NodeCount { get; init; }

    /// <summary>LRS_DEPTH of the header.</summary>
    internal required long LrsDepth { get; init; }

    /// <summary>LRS_RANK of the header.</summary>
    internal required long LrsRank { get; init; }

    /// <summary>The entry <c>i</c> of the RMQ section (all levels, level 0 first), or null when the container has none.</summary>
    internal Func<long, long>? RmqEntry { get; init; }

    /// <summary>The fanout of the RMQ section.</summary>
    internal long RmqFanout { get; init; }

    /// <summary>The payload of BUILD_INFO, or null when the container has none.</summary>
    internal byte[]? BuildInfo { get; init; }

    /// <summary>The line count that the BUILD_INFO entry of the section table claims.</summary>
    internal long BuildInfoLines { get; init; }

    /// <summary>The directory of the scratch files (null: the tuning's spill directory, else the system's temporary directory).</summary>
    internal string? WorkDirectory { get; init; }
}
