using System.Globalization;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// Gives a finished collection container its derived document sections (work package S3.8, ADR-006 section 6): <c>DOCARRAY</c> (kind 17), <c>DOCCOUNT</c> (kind 18) and <c>DOCBITS</c> (kind 19), as <see cref="EsaBuildOptions.IncludeDocArray"/>, <see cref="EsaBuildOptions.IncludeDocCount"/> and
/// <see cref="EsaBuildOptions.IncludeDocBits"/> do for a build; a container that was built resumable, or before this package, gets them here without a second build. The sections are the same bytes that the builder writes, appended after the last section and described by new
/// entries of the section table (format 1.2, which a container with <c>COLLECTION</c> already says), read in place by <see cref="CollectionIndex"/> and <see cref="DocumentMap"/>, and ignored by every reader that does not know them (the frozen reader of S2 opens a container that has them).
/// <para><b>What a section needs.</b> A <i>separated</i> collection (a container built from FASTA with <see cref="FastaOptions.Separator"/>: it has the section <c>COLLECTION</c>): a legacy container (no separator) is refused by name, because a match could cross the border of two documents and a document
/// start can be shared by an empty document. A container of 5-byte positions or with a 64-bit LCP array is refused by name (the owner's decision O2 of ADR-005).</para>
/// <para><b>Memory (gate A1, RssAnon at most 320 MB beyond the open index).</b> The passes hold O(r) or O(n / 8) state and nothing of the size of their output (it goes to a staging file beside the container, mapped, and is appended when every requested section is complete):
/// <c>DOCBITS</c> holds 4 bytes a 512 letters; <c>DOCARRAY</c> holds the bit vector of the starts (<see cref="DocArrayBuildBytes"/>: 0.133 bytes a letter, nothing when the container has <c>DOCBITS</c> already or gets it in the same call); <c>DOCCOUNT</c> holds that vector, 8 bytes a document and a
/// stack of at least 1,024 levels (<see cref="DocCountBuildBytes"/>). A build that would need more than the budget (<see cref="DefaultBuildBudgetBytes"/>, 40 MB under the gate) is <b>refused by name before the pass allocates anything</b>; <see cref="MaxDocCountBuildDocuments"/> and
/// <see cref="MaxDocArrayTextLength"/> state the largest collection that holds.</para>
/// <para><b>Safety.</b> The data are forced to storage first, then the header page (4,096 bytes: the new entries, the new file size, the new header CRC-32C) is rewritten in one write and forced to storage; a copy of the old header page is kept beside the container
/// (<c>&lt;path&gt;.header.bak</c>) from before that write until after it. A call that fails or is cancelled leaves the container as it was, and one that a crash interrupted is repaired by the next call (as <see cref="EsaRmqWriter.AddRmqSection"/>). The container must not be open
/// anywhere while the call runs (the file is opened without sharing for the header and the appended data; between them it is mapped read-only by the call itself, and a container that changed in between is refused).</para>
/// </summary>
public static class EsaDerivedSections
{
    /// <summary>The default budget of the passes of the writers, in bytes: 280,000,000 (40 MB under the gate of 320 MB of RssAnon, as <see cref="CollectionIndex.DefaultCountingBudgetBytes"/>).</summary>
    public const long DefaultBuildBudgetBytes = 280_000_000;

    /// <summary>The largest number of documents that the passes number: 4,294,967,294 (2^32 - 2; the numbers are 32 bits and the colour of a separator takes one more).</summary>
    public const long MaxDocuments = uint.MaxValue - 1;

    private const long StackBytes = 32 * 1024;

    /// <summary>
    /// Appends the section <c>DOCARRAY</c> to the container at <paramref name="path"/> and updates its header: for every rank of the suffix array the document of its suffix at <c>ceil(log2 r)</c> bits (at least 1), so that <see cref="CollectionIndex.ListDocuments"/> reads a slice of it. Does nothing and
    /// returns 0 when the container has the section. A rank whose suffix starts at a separator (and the sentinel rank) holds the document that the separator ends.
    /// </summary>
    /// <param name="path">The container, a separated collection, not open anywhere.</param>
    /// <param name="fsync">True (the default): the data and then the header are forced to storage.</param>
    /// <param name="cancellation">Checked once in 65,536 ranks and once in each 1 MiB that is copied; a cancelled call leaves the container as it was.</param>
    /// <param name="budgetBytes">The bytes that the pass may hold (the bit vector of the starts unless the container has <c>DOCBITS</c>); a pass that needs more is refused by name before it allocates.</param>
    /// <returns>The bytes of the section that were written (0 when nothing was done).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="path"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="path"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="budgetBytes"/> is not positive.</exception>
    /// <exception cref="FileNotFoundException">There is no file at <paramref name="path"/>.</exception>
    /// <exception cref="IOException">The file is open elsewhere, changed during the call, or cannot be written.</exception>
    /// <exception cref="InvalidDataException">The file is not a container, or is damaged where the writer reads it.</exception>
    /// <exception cref="NotSupportedException">The container is not a separated collection (the message names <see cref="FastaOptions.Separator"/>), has 5-byte positions, has no room in its table, or the pass needs more than the budget (the message names n, the bytes, the budget and the way out).</exception>
    /// <exception cref="OperationCanceledException">The call was cancelled.</exception>
    public static long AddDocArraySection(string path, bool fsync = true, long budgetBytes = DefaultBuildBudgetBytes, CancellationToken cancellation = default)
        => DerivedSectionWriter.Add(path, CollectionSections.DocArray, fsync, budgetBytes, cancellation).Written;

    /// <summary>
    /// Appends the section <c>DOCCOUNT</c> to the container at <paramref name="path"/> and updates its header: the number of distinct documents of every lcp-interval at its first l-index (<c>ceil(log2 (r + 1))</c> bits a rank), the output of the colour-counting pass of S3.7, so that
    /// <see cref="CollectionIndex.CountDocuments"/> reads it in place and runs no pass. Does nothing and returns 0 when the container has the section.
    /// </summary>
    /// <param name="path">The container, a separated collection, not open anywhere.</param>
    /// <param name="fsync">True (the default): the data and then the header are forced to storage.</param>
    /// <param name="cancellation">Checked once in 65,536 intervals and once in each 1 MiB that is copied; a cancelled call leaves the container as it was.</param>
    /// <param name="budgetBytes">The bytes that the pass may hold (<see cref="DocCountBuildBytes"/>); a collection that needs more is refused by name before the pass allocates.</param>
    /// <returns>The bytes of the section that were written (0 when nothing was done).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="path"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="path"/> is empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="budgetBytes"/> is not positive.</exception>
    /// <exception cref="FileNotFoundException">There is no file at <paramref name="path"/>.</exception>
    /// <exception cref="IOException">The file is open elsewhere, changed during the call, or cannot be written.</exception>
    /// <exception cref="InvalidDataException">The file is not a container, or is damaged where the writer reads it.</exception>
    /// <exception cref="NotSupportedException">The container is not a separated collection, has 5-byte positions, has no room in its table, needs more than the budget (the message names r, n, the bytes, the budget, the largest r and the way out: <see cref="CollectionIndex.ListDocuments"/>), or its repeats nest deeper than the stack that the budget leaves.</exception>
    /// <exception cref="OperationCanceledException">The call was cancelled.</exception>
    public static long AddDocCountSection(string path, bool fsync = true, long budgetBytes = DefaultBuildBudgetBytes, CancellationToken cancellation = default)
        => DerivedSectionWriter.Add(path, CollectionSections.DocCount, fsync, budgetBytes, cancellation).Written;

    /// <summary>
    /// Appends the section <c>DOCBITS</c> to the container at <paramref name="path"/> and updates its header: the rank bit vector of the starts of the documents (one bit a position, a count of 4 bytes a 512 positions, 0.133 bytes a letter), so that
    /// <see cref="DocumentMap.DocumentOf(long)"/> is one rank instead of a binary search. The pass holds 4 bytes a 512 letters. Does nothing and returns 0 when the container has the section.
    /// </summary>
    /// <param name="path">The container, a separated collection, not open anywhere.</param>
    /// <param name="fsync">True (the default): the data and then the header are forced to storage.</param>
    /// <param name="cancellation">Checked once in each 1 MiB that is copied; a cancelled call leaves the container as it was.</param>
    /// <returns>The bytes of the section that were written (0 when nothing was done).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="path"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="path"/> is empty.</exception>
    /// <exception cref="FileNotFoundException">There is no file at <paramref name="path"/>.</exception>
    /// <exception cref="IOException">The file is open elsewhere, changed during the call, or cannot be written.</exception>
    /// <exception cref="InvalidDataException">The file is not a container, or is damaged where the writer reads it.</exception>
    /// <exception cref="NotSupportedException">The container is not a separated collection, has 5-byte positions, or has no room in its table.</exception>
    /// <exception cref="OperationCanceledException">The call was cancelled.</exception>
    public static long AddDocBitsSection(string path, bool fsync = true, CancellationToken cancellation = default)
        => DerivedSectionWriter.Add(path, CollectionSections.DocBits, fsync, DefaultBuildBudgetBytes, cancellation).Written;

    /// <summary>The bytes that the <c>DOCARRAY</c> pass holds for a text of <paramref name="textLength"/> letters when the container has no <c>DOCBITS</c>: the bit vector of the starts, 0.133 bytes a letter (with <c>DOCBITS</c> in the container the pass holds nothing of that size).</summary>
    /// <param name="textLength">The length of the text, separators included.</param>
    /// <returns>The bytes.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="textLength"/> is negative.</exception>
    public static long DocArrayBuildBytes(long textLength)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(textLength);
        return StartsBitVector.BytesFor(textLength);
    }

    /// <summary>The bytes that the <c>DOCCOUNT</c> pass holds for a text of <paramref name="textLength"/> letters in <paramref name="documents"/> documents, the stack of open repeats at its least (1,024 levels of 32 bytes): the bit vector of the starts, 8 bytes a document, the stack (saturated at <see cref="long.MaxValue"/>).</summary>
    /// <param name="textLength">The length of the text, separators included.</param>
    /// <param name="documents">The number of documents, at least 1.</param>
    /// <returns>The bytes.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="textLength"/> is negative or <paramref name="documents"/> is below 1.</exception>
    public static long DocCountBuildBytes(long textLength, long documents)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(textLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(documents, 1);
        UInt128 total = (UInt128)StartsBitVector.BytesFor(textLength) + (((UInt128)documents + 1) * 8) + StackBytes;
        return total > long.MaxValue ? long.MaxValue : (long)total;
    }

    /// <summary>The largest number of documents for which <see cref="DocCountBuildBytes"/> over a text of <paramref name="textLength"/> letters fits <paramref name="budgetBytes"/> (and the passes' numbering, <see cref="MaxDocuments"/>): the number that the <c>DOCCOUNT</c> build states, and refuses a collection beyond by name; 0 when not even one document fits.</summary>
    /// <param name="textLength">The length of the text, separators included.</param>
    /// <param name="budgetBytes">The budget; the default is <see cref="DefaultBuildBudgetBytes"/>.</param>
    /// <returns>The number of documents.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="textLength"/> is negative or <paramref name="budgetBytes"/> is not positive.</exception>
    public static long MaxDocCountBuildDocuments(long textLength, long budgetBytes = DefaultBuildBudgetBytes)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(textLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(budgetBytes);
        if (DocCountBuildBytes(textLength, 1) > budgetBytes) return 0;
        long low = 1, high = MaxDocuments;
        while (low < high)
        {
            long middle = low + ((high - low + 1) >> 1);
            if (DocCountBuildBytes(textLength, middle) <= budgetBytes) low = middle;
            else high = middle - 1;
        }

        return low;
    }

    /// <summary>The longest text for which <see cref="DocArrayBuildBytes"/> fits <paramref name="budgetBytes"/>: the length above which the <c>DOCARRAY</c> pass needs the section <c>DOCBITS</c> in the container first (0 when not even an empty text fits).</summary>
    /// <param name="budgetBytes">The budget; the default is <see cref="DefaultBuildBudgetBytes"/>.</param>
    /// <returns>The length in letters.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="budgetBytes"/> is not positive.</exception>
    public static long MaxDocArrayTextLength(long budgetBytes = DefaultBuildBudgetBytes)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(budgetBytes);
        if (DocArrayBuildBytes(0) > budgetBytes) return 0;
        long low = 0, high = 1L << 40;
        while (low < high)
        {
            long middle = low + ((high - low + 1) >> 1);
            if (DocArrayBuildBytes(middle) <= budgetBytes) low = middle;
            else high = middle - 1;
        }

        return low;
    }

    /// <summary>The refusal of a table that has no room for the sections that are to be added.</summary>
    /// <exception cref="NotSupportedException">The table holds <paramref name="sections"/> entries and <paramref name="adding"/> more do not fit the header page.</exception>
    internal static void CheckRoom(int sections, int adding)
    {
        if (sections + adding <= SesaFormat.MaxSections) return;
        throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"the header page holds {SesaFormat.MaxSections} sections and the container has {sections}: there is no room for {adding} more (the derived document sections)"));
    }

    /// <summary>
    /// What the build of <paramref name="kinds"/> needs for a text of <paramref name="textLength"/> letters in <paramref name="documents"/> documents against <paramref name="budgetBytes"/>, refused by name before any allocation of a pass. With <paramref name="bitsAvailable"/> (the container has
    /// <c>DOCBITS</c> or gets it in the same call) the <c>DOCARRAY</c> pass reads the rank in place and needs no bit vector.
    /// </summary>
    internal static void CheckBuild(CollectionSections kinds, long textLength, long documents, long budgetBytes, bool bitsAvailable)
    {
        if (documents > MaxDocuments) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"the collection has {documents} documents, more than the {MaxDocuments} that the derived sections number (32 bits a document)"));
        if ((kinds & CollectionSections.DocArray) != 0 && !bitsAvailable)
        {
            long bytes = DocArrayBuildBytes(textLength);
            if (bytes > budgetBytes) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"building DOCARRAY for a text of {textLength} letters needs {bytes} bytes for the bit vector of the starts (0.133 bytes a letter), more than the {budgetBytes} bytes of the budget; the longest text at this budget is {MaxDocArrayTextLength(budgetBytes)} letters: add the DOCBITS section first (it holds 4 bytes a 512 letters and the pass then reads the rank in place), or split the collection"));
        }

        if ((kinds & CollectionSections.DocCount) != 0)
        {
            long bytes = DocCountBuildBytes(textLength, documents);
            if (bytes > budgetBytes) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"building DOCCOUNT for {documents} documents over {textLength} letters needs {bytes} bytes (the bit vector of the starts, 8 bytes a document and a stack), more than the {budgetBytes} bytes of the budget; the largest number of documents at this length is {MaxDocCountBuildDocuments(textLength, budgetBytes)}: count the documents of a pattern with ListDocuments (no section is needed), or split the collection"));
        }
    }

    /// <summary>The number of levels of the stack of the <c>DOCCOUNT</c> pass that the budget leaves after <see cref="DocCountBuildBytes"/> less its minimum stack (at least 1,024).</summary>
    internal static long FramesFor(long textLength, long documents, long budgetBytes)
        => Math.Max(1024, (budgetBytes - (DocCountBuildBytes(textLength, documents) - StackBytes)) / 32);
}
