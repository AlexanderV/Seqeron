using System.Buffers;
using System.Globalization;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// A text of at most <see cref="MaxLetters"/> distinct letters (a nucleotide text: A, C, G, T, and N or the ambiguity codes as far as eight letters go) stored with <c>b = max(1, ceil(log2 sigma))</c> bits per symbol: 2 bits for a text of three or four
/// letters, 3 bits for five to eight, 1 bit for one or two (a quarter of a byte per symbol for DNA). The memory is outside the managed heap (<see cref="System.Runtime.InteropServices.NativeMemory"/>) or it is the mapped TEXT section of a container
/// (<see cref="OpenContainer"/>), and a text that never was a <see cref="string"/> can be made (<see cref="Create"/>: a text of more than 1.07 x 10^9 symbols cannot be a string). It is the text of an index that has no string and no copy of one byte per symbol:
/// <see cref="EsaSuffixTreeFactory.Create(PackedDnaText)"/> builds the suffix tree of it in memory with 9.25 bytes per symbol (the suffix array 4, the LCP array 1, the child table 4, this text 0.25), against 12 for the tree of a string (10 and the string).
/// <para>
/// <b>Layout.</b> The payload is that of the TEXT section of a container (TEXT codec 4): the dense symbols (the rank of the letter among the sorted distinct letters of the text, so the order of the symbols is the ordinal order of the letters) as one big-endian bit stream, the
/// first bit of a byte being its most significant bit, the unused bits of the last data byte zero, and 64 zero bytes of padding; <see cref="ByteCount"/> is the length of that payload. A packed text and the TEXT section of a container of the same text are the same bytes.
/// </para>
/// <para>
/// <b>Lifetime.</b> The text is native memory and an owner of it must <see cref="Dispose"/> it (a text made by <see cref="Pack(ReadOnlySpan{char})"/> or <see cref="Create"/> that is not disposed is freed when the collector finds it unreachable; a text from <see cref="OpenContainer"/> is not: the container keeps its mapping until it is disposed, so a view that nobody disposes stays mapped until the process ends). A tree that was made from it holds a share of the memory of its own: the caller may dispose the text
/// at once, and the memory goes when the last of the text and the trees that share it has let go. Every member of a disposed text throws <see cref="ObjectDisposedException"/>. Reads are safe for concurrent readers.
/// </para>
/// </summary>
public sealed class PackedDnaText : IDisposable
{
    /// <summary>The most distinct letters a packed text has (3 bits per symbol). A text of nine or more letters (a protein, a byte text) is indexed through the byte path (<see cref="EsaSuffixTreeFactory.Create(string)"/>).</summary>
    public const int MaxLetters = 8;

    private const int ChunkSymbols = 8192;

    private readonly PackedStorage _storage;
    private int _disposed;

    private PackedDnaText(PackedStorage storage) => _storage = storage;

    /// <summary>Number of symbols.</summary>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    public long Length => Live.Length;

    /// <summary>Bits per symbol: <c>max(1, ceil(log2 sigma))</c>, 1 to 3 (the rule of the TEXT section of a container).</summary>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    public int BitsPerSymbol => Live.Bits;

    /// <summary>The distinct letters of the text in ordinal order; the dense symbol <c>i</c> is <c>Letters[i]</c>. Empty for an empty text.</summary>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    public ReadOnlySpan<char> Letters => Live.Letters;

    /// <summary>Bytes of the payload: the packed symbols and the 64 bytes of padding (the length of the TEXT section of a container of the same text).</summary>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    public long ByteCount => Live.TotalBytes;

    /// <summary>The letter at <paramref name="index"/>.</summary>
    /// <param name="index">The position, <c>0 &lt;= index &lt; Length</c>.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="index"/> is outside the text.</exception>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    public char this[long index]
    {
        get
        {
            PackedStorage storage = Live;
            if ((ulong)index >= (ulong)storage.Length) throw new ArgumentOutOfRangeException(nameof(index), index, $"the text has {storage.Length} symbols");
            return storage.Letters[(int)storage.Reader.Symbol(index)];
        }
    }

    /// <summary>The payload (a test hook: the TEXT section of a container of this text); a text of more than 2 GB of payload has none.</summary>
    internal ReadOnlySpan<byte> Payload
    {
        get
        {
            PackedStorage storage = Live;
            unsafe
            {
                return new ReadOnlySpan<byte>(storage.Data, checked((int)storage.TotalBytes));
            }
        }
    }

    /// <summary>The bytes of native memory that the text owns (a test hook): <see cref="ByteCount"/> for a text that was packed, 0 for a view of a container.</summary>
    internal long AllocatedBytes => Live.AllocatedBytes;

    /// <summary>The number of native blocks and container mappings that are alive in the process (a test hook).</summary>
    internal static int LiveNativeBlocks => PackedStorage.LiveBlocks;

    /// <summary>
    /// Packs <paramref name="text"/>: the letters are the distinct code units in ordinal order (a lone surrogate, U+0000 and U+FFFF are ordinary letters), the symbols their ranks.
    /// </summary>
    /// <param name="text">The text; at most <see cref="MaxLetters"/> distinct code units.</param>
    /// <returns>The packed text; the caller disposes it.</returns>
    /// <exception cref="ArgumentException">The text has more than <see cref="MaxLetters"/> distinct letters.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxContainer5"/> symbols (a span cannot be, the guard is the one of <see cref="Create"/>).</exception>
    public static PackedDnaText Pack(ReadOnlySpan<char> text)
    {
        using var builder = new PackedTextBuilder(text.Length);
        builder.Append(text);
        return builder.Complete();
    }

    /// <summary>Packs a text of bytes: the letters are the distinct byte values (as the code units U+0000 to U+00FF) in order.</summary>
    /// <param name="text">The text; at most <see cref="MaxLetters"/> distinct byte values.</param>
    /// <returns>The packed text; the caller disposes it.</returns>
    /// <exception cref="ArgumentException">The text has more than <see cref="MaxLetters"/> distinct letters.</exception>
    public static PackedDnaText Pack(ReadOnlySpan<byte> text)
    {
        using var builder = new PackedTextBuilder(text.Length);
        builder.Append(text);
        return builder.Complete();
    }

    /// <summary>
    /// Makes a text of <paramref name="length"/> symbols that does not exist as a string: <paramref name="fill"/> is called with consecutive chunks (the span to write, and the position of its first symbol in the text; the chunks are in order, together they cover the text, none is
    /// longer than 8,192 symbols) and must write every element of the span. The alphabet is known only at the end: the text is packed at 3 bits per symbol as it comes and, when the end has shown that it has fewer than five letters, packed again at 2 bits (or 1) in the same memory.
    /// </summary>
    /// <param name="length">The number of symbols, 0 to <see cref="IndexLimits.MaxContainer5"/>.</param>
    /// <param name="fill">Writes a chunk.</param>
    /// <returns>The packed text; the caller disposes it.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="fill"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="length"/> is negative.</exception>
    /// <exception cref="NotSupportedException"><paramref name="length"/> is above <see cref="IndexLimits.MaxContainer5"/> (refused before any memory is taken).</exception>
    /// <exception cref="ArgumentException">The text has more than <see cref="MaxLetters"/> distinct letters.</exception>
    public static PackedDnaText Create(long length, SpanAction<char, long> fill)
    {
        ArgumentNullException.ThrowIfNull(fill);
        CheckLength(length);
        using var builder = new PackedTextBuilder(length);
        var buffer = new char[(int)Math.Min(length, ChunkSymbols)];
        for (long start = 0; start < length; start += buffer.Length)
        {
            Span<char> chunk = buffer.AsSpan(0, (int)Math.Min(buffer.Length, length - start));
            fill(chunk, start);
            builder.Append(chunk);
        }
        return builder.Complete();
    }

    /// <summary>
    /// Maps the TEXT section of a SESA container read-only as a packed text: nothing is copied, the text is the container's own bytes, and disposing the packed text (and every tree made from it) unmaps the container. The text is not read at open; <see cref="EsaOpenOptions.Validation"/>
    /// says what is checked (<see cref="EsaValidationLevel.Header"/> checks the layout of the section, not its symbols).
    /// </summary>
    /// <param name="path">The container.</param>
    /// <param name="options">How much is validated and how the reads are checked (default <see cref="EsaOpenOptions"/>).</param>
    /// <returns>The packed text; the caller disposes it.</returns>
    /// <exception cref="InvalidDataException">The file is not a SESA container, or it is corrupt at the requested level.</exception>
    /// <exception cref="NotSupportedException">A container of a larger major version, or one that needs a feature this reader does not have.</exception>
    /// <exception cref="ArgumentException">The container's text has more than <see cref="MaxLetters"/> letters (a protein, a byte text), or <paramref name="path"/> is empty.</exception>
    public static PackedDnaText OpenContainer(string path, EsaOpenOptions? options = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        SesaFile file = SesaFile.Open(path, options ?? new EsaOpenOptions());
        try
        {
            char[] letters = file.Parsed.Letters;
            if (letters.Length > MaxLetters) throw new ArgumentException(TooManyLetters(letters[MaxLetters]), nameof(path));
            return new PackedDnaText(PackedStorage.OfFile(file));
        }
        catch
        {
            file.Dispose();
            throw;
        }
    }

    /// <summary>
    /// Copies <c>destination.Length</c> letters that start at <paramref name="start"/>.
    /// </summary>
    /// <param name="start">The first position, <c>0 &lt;= start &lt;= Length</c>.</param>
    /// <param name="destination">Receives the letters; <c>start + destination.Length &lt;= Length</c>.</param>
    /// <exception cref="ArgumentOutOfRangeException">The range is not inside the text.</exception>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    public void CopyTo(long start, Span<char> destination)
    {
        PackedStorage storage = Live;
        if (start < 0 || start > storage.Length || destination.Length > storage.Length - start)
            throw new ArgumentOutOfRangeException(nameof(start), start, $"the range [{start}, {start + destination.Length}) is not inside the text of {storage.Length} symbols");
        Span<byte> codes = stackalloc byte[512];
        char[] letters = storage.Letters;
        for (int done = 0; done < destination.Length; done += codes.Length)
        {
            int take = Math.Min(codes.Length, destination.Length - done);
            storage.Reader.ReadSymbols(start + done, codes[..take]);
            for (int i = 0; i < take; i++) destination[done + i] = letters[codes[i]];
        }
    }

    /// <summary>Releases the text: its share of the memory (and of the mapped container). Safe to call more than once; trees that were made from the text keep theirs.</summary>
    public void Dispose()
    {
        if (Interlocked.Exchange(ref _disposed, 1) == 0) _storage.Release();
    }

    /// <summary>The guard of a length: refused before any memory is taken.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The length is negative.</exception>
    /// <exception cref="NotSupportedException">The length is above <see cref="IndexLimits.MaxContainer5"/>.</exception>
    internal static void CheckLength(long length)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(length);
        if (length > IndexLimits.MaxContainer5)
            throw new NotSupportedException(IndexLimits.TooLong(length, nameof(IndexLimits.MaxContainer5), IndexLimits.MaxContainer5, "a packed text (the longest TEXT section of a container)", "index a text that long in a container: build it with the container builder and open it with SuffixIndexFactory.OpenIndex"));
    }

    /// <summary>A text of <paramref name="length"/> symbols that nobody has written (a test hook: the zero pages of the operating system, no memory is touched), over <paramref name="letters"/>.</summary>
    internal static PackedDnaText Zeroed(long length, string letters)
    {
        CheckLength(length);
        char[] sorted = [.. letters.Distinct().Order()];
        if (sorted.Length > MaxLetters) throw new ArgumentException(TooManyLetters(sorted[MaxLetters]), nameof(letters));
        return new PackedDnaText(PackedStorage.Zeroed(length, sorted));
    }

    /// <summary>The handle of finished storage (the builder's result).</summary>
    internal static PackedDnaText Of(PackedStorage storage) => new(storage);

    /// <summary>The message of the refusal of a ninth letter (<paramref name="ninth"/> is the first letter above the limit, in the order that the scan met them).</summary>
    internal static string TooManyLetters(char ninth) => string.Create(
        CultureInfo.InvariantCulture,
        $"the text has more than {MaxLetters} distinct letters (the ninth is U+{(int)ninth:X4}): a PackedDnaText holds the alphabet of a nucleotide text, one to {MaxLetters} letters at one to three bits per symbol, and the readers and the kernels of the index are made for those widths; a protein or any other text of nine or more letters is indexed through the byte path (EsaSuffixTreeFactory.Create(string)) and stored by a container at four to eight bits per symbol");

    /// <summary>An owner of the memory for an index (<see cref="PackedStorage.Release"/> gives it back).</summary>
    /// <exception cref="ObjectDisposedException">The text is disposed.</exception>
    internal PackedStorage Lease()
    {
        ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0 || !_storage.TryAddRef(), this);
        return _storage;
    }

    private PackedStorage Live
    {
        get
        {
            ObjectDisposedException.ThrowIf(Volatile.Read(ref _disposed) != 0, this);
            return _storage;
        }
    }
}
