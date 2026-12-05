using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;

namespace SuffixTree.Esa;

/// <summary>
/// The text as the LCP kernels read it (work package S2.9; the kernels of <see cref="LcpKernel"/> are generic over it, as the SA-IS kernel is over <see cref="IPtrText"/>): a prefetch, the equality of two symbols, the number of leading equal symbols of two windows of
/// <see cref="Width"/> symbols (the vector compare of the scan of suffix-array order), and the common prefix of two suffixes up to a bound (the three-pass kernel). Implementations are structs, so each width of text gets its own specialised code, and nothing here is virtual.
/// </summary>
internal interface ILcpText
{
    /// <summary>Symbols in a window: the width of the vector compare (<c>Vector128&lt;T&gt;.Count</c> for a byte or 16-bit text, <c>64 / b</c> for a packed one).</summary>
    int Width { get; }

    /// <summary>Hints that the symbols from <paramref name="index"/> on will be read soon (any int: the address is not checked, a hint never faults).</summary>
    void Prefetch(int index);

    /// <summary>True when the symbols at <paramref name="a"/> and <paramref name="b"/> (both inside the text) are equal.</summary>
    bool Same(int a, int b);

    /// <summary>The number of leading equal symbols of the windows at <paramref name="a"/> and <paramref name="b"/>, <see cref="Width"/> when all are equal; both windows must lie inside the text.</summary>
    int EqualPrefix(int a, int b);

    /// <summary>The length of the common prefix of the suffixes at <paramref name="a"/> and <paramref name="b"/>, at most <paramref name="max"/> (the caller guarantees that both have that many symbols left).</summary>
    int CommonPrefix(int a, int b, int max);
}

/// <summary>A byte or 16-bit text behind a <see cref="Buf{T}"/>: the text of <see cref="PreparedText"/>.</summary>
internal readonly struct BufLcpText<TSym>(Buf<TSym> text) : ILcpText
    where TSym : unmanaged, IEquatable<TSym>
{
    /// <inheritdoc />
    public int Width => Vector128<TSym>.Count;

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Prefetch(int index) => text.Prefetch(index);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Same(int a, int b) => text[a].Equals(text[b]);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int EqualPrefix(int a, int b) => LcpKernel.EqualPrefix(text, a, b);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CommonPrefix(int a, int b, int max) => LcpKernel.CommonPrefix(text, a, b, max);
}
