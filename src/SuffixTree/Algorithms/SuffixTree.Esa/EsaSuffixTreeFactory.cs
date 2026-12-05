using System.Text;

namespace SuffixTree.Esa;

/// <summary>
/// Creates <see cref="EsaSuffixTree"/> instances, as <c>PersistentSuffixTreeFactory</c> does for the v6 tree. A factory that offers the Ukkonen tree, the v6 tree and the ESA together
/// would have to reference all three projects; the cross-backend selection used by the tests lives in the test project (<c>SuffixTreeBackends</c>).
/// </summary>
public static class EsaSuffixTreeFactory
{
    private const int ReadChunk = 1 << 16;

    /// <summary>Creates the tree of a text.</summary>
    /// <param name="text">The text.</param>
    /// <returns>The tree, as <see cref="ISuffixTree"/> (it is <see cref="IDisposable"/>).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    public static ISuffixTree Create(string text) => CreateEsa(text);

    /// <summary>
    /// Creates the in-memory tree of a packed text (work package S2.9): no <see cref="string"/> of the text and no copy of one byte per symbol exist at any time, so the tree holds 9.25 bytes per symbol (against 12 for the tree of a string and its string), and a text that never was a string
    /// (a managed string cannot exceed 1,073,741,791 symbols) can be indexed, up to <see cref="IndexLimits.MaxInMemoryText"/> symbols. The tree holds a share of the packed memory of its own: the caller may dispose <paramref name="text"/> at once, and the memory is released when the tree is disposed.
    /// The answers are those of the tree of the same letters as a string, node for node.
    /// </summary>
    /// <param name="text">The packed text.</param>
    /// <returns>The tree, as <see cref="ISuffixTree"/> (it is <see cref="IDisposable"/>; dispose it to release the share of the packed text).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    /// <exception cref="ObjectDisposedException"><paramref name="text"/> is disposed.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxInMemoryText"/> symbols (the table of limits names the container route).</exception>
    public static ISuffixTree Create(PackedDnaText text) => CreateEsa(text);

    /// <summary>Creates the tree of a packed text and returns the concrete disposable type (see <see cref="Create(PackedDnaText)"/>).</summary>
    /// <param name="text">The packed text.</param>
    /// <returns>The tree.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    /// <exception cref="ObjectDisposedException"><paramref name="text"/> is disposed.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxInMemoryText"/> symbols.</exception>
    public static EsaSuffixTree CreateEsa(PackedDnaText text) => EsaSuffixTree.Build(text);

    /// <summary>Creates the tree of a text source.</summary>
    /// <param name="text">The text source; a <see cref="StringTextSource"/> is used without a copy, any other source is read once.</param>
    /// <returns>The tree, as <see cref="ISuffixTree"/> (it is <see cref="IDisposable"/>).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="text"/> is longer than <see cref="SuffixTreeLimits.MaxTextLength"/> characters (checked before any content is read).</exception>
    public static ISuffixTree Create(ITextSource text) => CreateEsa(text);

    /// <summary>Creates the tree of a text and returns the concrete disposable type, so callers can write <c>using var tree = ...</c> without a cast.</summary>
    /// <param name="text">The text.</param>
    /// <returns>The tree.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    public static EsaSuffixTree CreateEsa(string text) => EsaSuffixTree.Build(text);

    /// <summary>Creates the tree of a text source and returns the concrete disposable type.</summary>
    /// <param name="text">The text source.</param>
    /// <returns>The tree.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="text"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="text"/> is longer than <see cref="SuffixTreeLimits.MaxTextLength"/> characters (checked before any content is read).</exception>
    public static EsaSuffixTree CreateEsa(ITextSource text)
    {
        ArgumentNullException.ThrowIfNull(text);
        SuffixTreeLimits.ThrowIfTextTooLong(text.Length, nameof(text));
        return EsaSuffixTree.Build(text is StringTextSource source ? source.Value : Materialize(text));
    }

    /// <summary>Opens a SESA container (and only that: a v6 file is <see cref="SuffixIndexFactory.Open"/>'s business) as a tree that reads the mapped sections in place.</summary>
    /// <param name="path">The container.</param>
    /// <param name="options">Validation level and access mode (default <see cref="EsaOpenOptions"/>).</param>
    /// <returns>The tree; disposing it releases the mapping.</returns>
    /// <exception cref="InvalidDataException">The file is not a SESA container, or it is corrupt at the requested level.</exception>
    /// <exception cref="NotSupportedException">A container of a larger major version, or one that needs a feature this reader does not have.</exception>
    public static EsaSuffixTree Open(string path, EsaOpenOptions? options = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        return EsaSuffixTree.FromFile(External.SesaFile.Open(path, options ?? new EsaOpenOptions()));
    }

    /// <summary>Reads a text source into a string in chunks (nothing is preallocated for the whole length, so a source that cannot be read costs nothing).</summary>
    private static string Materialize(ITextSource text)
    {
        int length = text.Length;
        var builder = new StringBuilder();
        for (int start = 0; start < length; start += ReadChunk)
            builder.Append(text.Slice(start, Math.Min(ReadChunk, length - start)));
        return builder.ToString();
    }
}
