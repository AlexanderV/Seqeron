using System.Buffers;

#pragma warning disable S2325, S3453 // the stub of the first commit of S2.9: no member reads a field yet

namespace SuffixTree.Esa;

/// <summary>
/// STUB of the first commit of work package S2.9 (tests first, red): every member throws <see cref="NotImplementedException"/>. The next commit replaces this file.
/// </summary>
public sealed class PackedDnaText : IDisposable
{
    /// <summary>The most letters a packed text can have.</summary>
    public const int MaxLetters = 8;

    private PackedDnaText()
    {
    }

    /// <summary>Number of symbols.</summary>
    public long Length => throw new NotImplementedException();

    /// <summary>Bits per symbol.</summary>
    public int BitsPerSymbol => throw new NotImplementedException();

    /// <summary>The letters.</summary>
    public ReadOnlySpan<char> Letters => throw new NotImplementedException();

    /// <summary>Bytes of the payload.</summary>
    public long ByteCount => throw new NotImplementedException();

    /// <summary>The letter at <paramref name="index"/>.</summary>
    /// <param name="index">Position.</param>
    public char this[long index] => throw new NotImplementedException();

    /// <summary>Copies letters.</summary>
    /// <param name="start">First position.</param>
    /// <param name="destination">Where to.</param>
    public void CopyTo(long start, Span<char> destination) => throw new NotImplementedException();

    /// <summary>Packs a text.</summary>
    /// <param name="text">The text.</param>
    /// <returns>The packed text.</returns>
    public static PackedDnaText Pack(ReadOnlySpan<char> text) => throw new NotImplementedException();

    /// <summary>Packs a text of bytes.</summary>
    /// <param name="text">The text.</param>
    /// <returns>The packed text.</returns>
    public static PackedDnaText Pack(ReadOnlySpan<byte> text) => throw new NotImplementedException();

    /// <summary>Makes a text from a generator.</summary>
    /// <param name="length">Number of symbols.</param>
    /// <param name="fill">Fills a chunk.</param>
    /// <returns>The packed text.</returns>
    public static PackedDnaText Create(long length, SpanAction<char, long> fill) => throw new NotImplementedException();

    /// <summary>Maps the text of a container.</summary>
    /// <param name="path">The container.</param>
    /// <param name="options">Options.</param>
    /// <returns>The packed text.</returns>
    public static PackedDnaText OpenContainer(string path, EsaOpenOptions? options = null) => throw new NotImplementedException();

    /// <summary>STUB: the payload (data bytes and the 64 zero bytes of padding): the TEXT section of a container.</summary>
    internal ReadOnlySpan<byte> Payload => throw new NotImplementedException();

    /// <summary>STUB: the number of native blocks (owned memory and container mappings) that are alive.</summary>
    internal static int LiveNativeBlocks => throw new NotImplementedException();

    /// <summary>STUB: a text of <paramref name="length"/> symbols that nobody has written (the zero pages of the operating system), over <paramref name="letters"/>.</summary>
    /// <param name="length">The length.</param>
    /// <param name="letters">The letters.</param>
    internal static PackedDnaText Zeroed(long length, string letters) => throw new NotImplementedException();

    /// <summary>STUB: the guard of the length.</summary>
    /// <param name="length">The length.</param>
    internal static void CheckLength(long length) => throw new NotImplementedException();

    /// <summary>Releases the text.</summary>
    public void Dispose() => throw new NotImplementedException();
}
