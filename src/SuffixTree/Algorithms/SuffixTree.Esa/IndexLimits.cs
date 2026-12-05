using System.Collections.ObjectModel;
using System.Globalization;

namespace SuffixTree.Esa;

/// <summary>
/// One row of <see cref="IndexLimits.Table"/>: a size limit of the suffix index, its value in symbols, what it limits and how a text above it is refused. Rows are made by <see cref="IndexLimits"/> only.
/// </summary>
public sealed class IndexLimit
{
    internal IndexLimit(string name, long value, string appliesTo, string refusal)
    {
        Name = name;
        Value = value;
        AppliesTo = appliesTo;
        Refusal = refusal;
    }

    /// <summary>The name of the constant of <see cref="IndexLimits"/>; a refusal quotes it as <c>Name = value</c>.</summary>
    public string Name { get; }

    /// <summary>The largest text, in symbols, that the limit allows.</summary>
    public long Value { get; }

    /// <summary>What the limit applies to (markdown).</summary>
    public string AppliesTo { get; }

    /// <summary>What a text above the limit gets: the exception and the entry point (markdown).</summary>
    public string Refusal { get; }

    /// <inheritdoc />
    public override string ToString() => IndexLimits.Quote(Name, Value);
}

/// <summary>
/// The one table of the size limits of the suffix index (work package S2.6, review row R10 of the review of S1: "five different maximum lengths for one library with no table"). Every number is a constant here, named and documented, and every
/// refusal of a text that is too long quotes the constant it enforces (as <c>Name = value</c>), so a message, the code and the table of the README (<c>README.md</c> of <c>SuffixTree.Esa</c>, generated from <see cref="Table"/> and checked by a test)
/// cannot disagree. The limits of different surfaces differ on purpose: a surface of 32-bit counters stops where its counters stop, a surface of 64-bit positions where the stored positions stop.
/// </summary>
/// <remarks>
/// <b>Which limit a call meets.</b> <c>SuffixIndexFactory.Open</c> and <c>EsaSuffixTreeFactory.Open</c> (the <c>ISuffixTree</c> surface, 32-bit) refuse a container above <see cref="MaxFacadeText"/>;
/// <c>SuffixIndexFactory.OpenIndex</c> (the long surface) opens every container that the format and the reader hold (<see cref="MaxContainer4"/> symbols with 4-byte positions, <see cref="MaxContainer5"/> with 5-byte positions). A tree that
/// <c>OpenIndex</c> opened above <see cref="MaxFacadeText"/> answers its 32-bit members when the answer fits a 32-bit number and says <see cref="NotSupportedException"/> otherwise, never an overflow or an
/// <see cref="OutOfMemoryException"/>. No limit applies to a count, a position or a rank that the long members return.
/// </remarks>
public static class IndexLimits
{
    /// <summary>
    /// 1,073,741,823 symbols: <see cref="SuffixTreeLimits.MaxTextLength"/>, the longest text that the Ukkonen tree, the v6 persistent tree and <c>EsaSuffixTreeFactory.Create(ITextSource)</c> accept. A suffix tree over n symbols has up to 2n + 1 nodes
    /// and node counts are 32-bit; <c>2n + 1 &lt;= int.MaxValue</c> holds for n up to this number. Refused with <see cref="ArgumentException"/>.
    /// </summary>
    public const long MaxUkkonenText = SuffixTreeLimits.MaxTextLength;

    /// <summary>
    /// 1,073,741,791 symbols: the longest <see cref="string"/> (0x3FFFFFDF code units). A member that returns a string of the text (<c>LongestRepeatedSubstring</c>, the suffixes, <c>Text.Substring</c>, <c>Text.ToString</c>) of a text
    /// of a container refuses a longer one with <see cref="NotSupportedException"/>; the in-memory index of a string shares the caller's string, so it never has a longer text than this (the in-memory index of a <see cref="PackedDnaText"/> can, and its members refuse the same way).
    /// </summary>
    public const long MaxString = 1_073_741_791;

    /// <summary>
    /// 2,147,483,590 symbols: <c>Array.MaxLength - 1</c>, the longest text that the in-memory ESA builds (from a string or from a <see cref="PackedDnaText"/>; a packed text that long is 0.8 GB, a string would be 4.3 GB and cannot exist above <see cref="MaxString"/>). Its suffix array has n + 1 entries and is one managed array (<c>n + 1 &lt;= Array.MaxLength</c>); the longer text belongs to a container,
    /// which is built outside the heap. Refused with <see cref="NotSupportedException"/>.
    /// </summary>
    public const long MaxInMemoryText = 2_147_483_590;

    /// <summary>
    /// 2,147,483,590 symbols: the longest container that the 32-bit <c>ISuffixTree</c> surface opens (<c>SuffixIndexFactory.Open</c>, <c>EsaSuffixTreeFactory.Open</c>). The 32-bit members build arrays of n or n + 1 numbers
    /// (<c>FindAllOccurrences</c>, the table of the leftmost occurrences of <c>Traverse</c>), so the limit is that of an array (<see cref="MaxInMemoryText"/>); a text of 2,147,483,591 to 2,147,483,646 symbols used to be opened and then to
    /// fail with an <see cref="OutOfMemoryException"/> ("Array dimensions exceeded supported range", review row R10). Refused with <see cref="NotSupportedException"/> that names <c>SuffixIndexFactory.OpenIndex</c>.
    /// </summary>
    public const long MaxFacadeText = 2_147_483_590;

    /// <summary>
    /// 268,435,456 symbols (2^28): the longest container whose inverse suffix array the heap holds (4 bytes per symbol, 1 GB). <c>RankOf</c> and <c>ExtendLeft</c> of a longer container, and the suffix link of a longer container that has no
    /// PSI section, are <see cref="Indexing.IndexSupport.Unsupported"/> with a note and throw <see cref="NotSupportedException"/>; <c>Parent</c>, <c>Lcp</c>, <c>Lca</c> and the suffix link with PSI work at every size.
    /// </summary>
    public const long PackHeapLimit = 1L << 28;

    /// <summary>
    /// 4,294,967,292 symbols (2^32 - 4): the longest text that a container with 4-byte positions (<c>POS_WIDTH</c> 4) holds: what the builder writes and the header reader accepts (<c>TEXT_LEN</c> above it is
    /// <see cref="InvalidDataException"/>; the builder refuses a longer input with <see cref="NotSupportedException"/>).
    /// </summary>
    public const long MaxContainer4 = uint.MaxValue - 3L;

    /// <summary>
    /// 68,719,476,736 symbols (2^36): the longest text of the <see cref="EsaValidationLevel.Structure"/> level (the linear pass of work package S2.8, at 4-byte and 5-byte positions). The pass holds a permutation bitmap of n + 1 bits as one array (2^30 words, 8 GiB, a
    /// quarter of what an array can hold), so that no index of the pass narrows; the scratch of such a text (12 - 14 bytes per symbol, <see cref="EsaOpenOptions.WorkDirectory"/>) is 0.8 TB and the memory, 8 GiB, is the limit that a machine meets before this
    /// number. It replaces the limit of the 32-bit pass of S1 (2,147,483,645). Refused with <see cref="NotSupportedException"/>.
    /// </summary>
    public const long MaxStructureLevel = 1L << 36;

    /// <summary>
    /// 1,099,511,627,772 symbols (2^40 - 4): the longest text that a container with 5-byte positions (<c>POS_WIDTH</c> 5, container format 1.1) holds. The reader opens such a container (work package S2.7; a container of up to
    /// <see cref="MaxContainer4"/> symbols may have it too, as the tests make it); the builder does not write it (owner decision O2 of ADR-005), so a text above <see cref="MaxContainer4"/> is a container that another tool made.
    /// <c>TEXT_LEN</c> above this limit is <see cref="InvalidDataException"/> at the header reader. It is also the longest <see cref="PackedDnaText"/> (the layout of a packed text is that of a TEXT section; <c>PackedDnaText.Create</c> refuses a longer length with
    /// <see cref="NotSupportedException"/> before it takes memory, and the in-memory build of a packed text is bound by <see cref="MaxInMemoryText"/> as that of a string is).
    /// </summary>
    public const long MaxContainer5 = (1L << 40) - 4;

    /// <summary>Every limit, ascending by value (the order of the table of the README, which is generated from this list); the text of a row is markdown.</summary>
    public static IReadOnlyList<IndexLimit> Table { get; } = new ReadOnlyCollection<IndexLimit>(
    [
        new(nameof(PackHeapLimit), PackHeapLimit, "the inverse suffix array of a container on the heap: `RankOf`, `ExtendLeft`, and the suffix link of a container without PSI", "`IndexSupport.Unsupported`; `NotSupportedException` at the member"),
        new(nameof(MaxString), MaxString, "a string that a member of a tree over a container returns (`LongestRepeatedSubstring`, `GetAllSuffixes`, `Text.Substring`, `Text.ToString`)", "`NotSupportedException` at the member"),
        new(nameof(MaxUkkonenText), MaxUkkonenText, "the Ukkonen tree, the v6 persistent tree and `EsaSuffixTreeFactory.Create(ITextSource)` (the node count 2n + 1 is an `int`)", "`ArgumentException` at the factory"),
        new(nameof(MaxInMemoryText), MaxInMemoryText, "the in-memory ESA, of a string and of a `PackedDnaText` (its suffix array of n + 1 entries is one array: `Array.MaxLength - 1`)", "`NotSupportedException` at the builder"),
        new(nameof(MaxFacadeText), MaxFacadeText, "the 32-bit `ISuffixTree` surface over a container: `SuffixIndexFactory.Open`, `EsaSuffixTreeFactory.Open`", "`NotSupportedException` that names `OpenIndex`"),
        new(nameof(MaxContainer4), MaxContainer4, "a container with 4-byte positions: what the builder writes and `SuffixIndexFactory.OpenIndex` opens", "`InvalidDataException` at the header reader; `NotSupportedException` at the builder"),
        new(nameof(MaxStructureLevel), MaxStructureLevel, "the `Structure` validation level (the permutation bitmap of its linear pass is one array)", "`NotSupportedException` at `Open`"),
        new(nameof(MaxContainer5), MaxContainer5, "a container with 5-byte positions (format 1.1): what the reader opens (`SuffixIndexFactory.OpenIndex`); the builder does not write it; and a `PackedDnaText` (the longest TEXT section)", "`InvalidDataException` at the header reader (`TEXT_LEN` above the limit); `NotSupportedException` at `PackedDnaText.Create`"),
    ]);

    /// <summary>Refuses a string of <paramref name="length"/> symbols that is longer than <see cref="MaxString"/> (the guard of a string that is made from a text of a container; it allocates nothing).</summary>
    /// <exception cref="NotSupportedException">The length is above <see cref="MaxString"/>.</exception>
    internal static void RequireStringLength(long length)
    {
        if (length > MaxString)
            throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"a string of {length} symbols is longer than a string can be ({Quote(nameof(MaxString), MaxString)}); read the text in blocks (IIndexText.CopyTo)"));
    }

    /// <summary><c>Name = value</c> of a limit (the form in which every refusal quotes the table; the value without separators).</summary>
    internal static string Quote(string name, long value) => string.Create(CultureInfo.InvariantCulture, $"{name} = {value}");

    /// <summary>
    /// The refusal of a text that the builder cannot take (work package S2.7): <paramref name="length"/> symbols above <see cref="MaxContainer4"/>, quoted by name. The builder sorts and numbers with 32-bit unsigned positions and writes
    /// containers with 4-byte positions (the 5-byte width of format 1.1 is read, and written by the tools of the tests, not built: owner decision O2 of ADR-005); every stage and the writer of the packed text refuse with this text.
    /// </summary>
    internal static string BuilderTooLong(long length) =>
        string.Create(CultureInfo.InvariantCulture, $"{length} symbols: the builder writes 4-byte positions and builds a text of at most {Quote(nameof(MaxContainer4), MaxContainer4)} symbols");

    /// <summary>
    /// The refusal of the packed-text writer for an input of <paramref name="length"/> symbols above its own <paramref name="limit"/> (an option that a caller may lower): the table's text when the limit is the table's,
    /// else the option, named, with its value.
    /// </summary>
    internal static string BuilderTooLong(long length, long limit) =>
        limit == MaxContainer4
            ? BuilderTooLong(length)
            : string.Create(CultureInfo.InvariantCulture, $"the input has {length} symbols, above the limit of the writer ({Quote("PackedTextWriterOptions.MaxSymbols", limit)}; the builder's own limit is {Quote(nameof(MaxContainer4), MaxContainer4)})");

    /// <summary>The refusal of a text of <paramref name="length"/> symbols by the limit <paramref name="name"/> = <paramref name="limit"/>, with what the caller can do (<paramref name="way"/>).</summary>
    internal static string TooLong(long length, string name, long limit, string subject, string way) =>
        string.Create(CultureInfo.InvariantCulture, $"A text of {length} symbols is beyond {subject} ({Quote(name, limit)}); {way}");
}
