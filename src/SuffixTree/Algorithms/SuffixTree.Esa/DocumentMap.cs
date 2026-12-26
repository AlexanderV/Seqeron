using System.Globalization;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// The documents of a container built from FASTA (work package S3.6, ADR-006 section 6): their number, names, starts and lengths, and the map from a text position to its document and back, over the record table (<c>DOCMAP</c>) read in place: no array is made, so a collection
/// of any number of documents costs no memory beyond the mapped pages, and a call allocates nothing (the name excepted: <see cref="Name"/> makes its string).
/// <para><b>Two forms.</b> A container built with <see cref="FastaOptions.Separator"/> (it has the section <c>COLLECTION</c>) has one separator letter between two consecutive documents: <see cref="Separator"/> is that letter, the start of a document is the position of its
/// first letter and <see cref="Length"/> does not count the separator after it. A container built without one (every container of S2 that has a record table: the <i>legacy</i> form) has <see cref="Separator"/> null and its documents follow each other with nothing between them.</para>
/// <para><b>What owns a position.</b> A document owns the positions of its letters and no other: <b>a separator position has no document</b> (<see cref="DocumentOf(long)"/> says -1), and an empty document (length 0, allowed) owns no position. <see cref="PositionOf"/> takes a
/// letter of the document: an offset equal to the length is refused by name (it is the separator after the document, or the end of the text).</para>
/// <para><b>Lifetime.</b> The map reads the mapping of the tree that it was made from; every member registers itself with the reader gate of that tree for the length of the call, so a member of a map whose tree is disposed throws <see cref="ObjectDisposedException"/> and never
/// reads an unmapped page. A <see cref="DocumentMap"/> is safe for concurrent readers.</para>
/// </summary>
public sealed class DocumentMap
{
    private readonly EsaSuffixTree _tree;
    private readonly DocMapReader _docs;
    private readonly char? _separator;
    private readonly DocBitsView? _bits;

    /// <summary>The map over a record table: <paramref name="tree"/> is what guards the memory that <paramref name="docs"/> reads; <paramref name="bits"/> is the section <c>DOCBITS</c> of the container, or null.</summary>
    internal DocumentMap(EsaSuffixTree tree, DocMapReader docs, char? separator, DocBitsView? bits = null)
    {
        _tree = tree;
        _docs = docs;
        _separator = separator;
        _bits = bits;
    }

    /// <summary>The document map of a tree over a container, or null when there is none (an in-memory tree, or a container built without a record table).</summary>
    /// <param name="tree">The tree.</param>
    /// <returns>The map, or null.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/> is null.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    /// <exception cref="InvalidDataException">The record table or the <c>COLLECTION</c> section of the container does not describe a collection (a container opened at the <see cref="EsaValidationLevel.Header"/> level is not checked beyond its header; the Sections and Structure levels refuse it when it is opened).</exception>
    public static DocumentMap? Of(EsaSuffixTree tree)
    {
        ArgumentNullException.ThrowIfNull(tree);
        using EsaSuffixTree.WideReadScope scope = tree.EnterReaders();
        SesaFile? file = tree.File;
        if (file is null) return null;
        CollectionSection? collection = CollectionSection.Open(file);
        DocMapReader? docs = DocMapReader.Open(file);
        return docs is null ? null : new DocumentMap(tree, docs, collection?.Separator, DerivedViews.OpenBits(file));
    }

    /// <summary>The number of documents (at least 1).</summary>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long Count
    {
        get
        {
            using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
            return _docs.Count;
        }
    }

    /// <summary>The length of the text of the container, separators included.</summary>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long TextLength
    {
        get
        {
            using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
            return _docs.TextLength;
        }
    }

    /// <summary>The separator letter between two consecutive documents, or null for a container built without one (the legacy form).</summary>
    public char? Separator => _separator;

    /// <summary>True when the container holds the section <c>DOCBITS</c> (work package S3.8): <see cref="DocumentOf(long)"/> and <see cref="DocumentOf(long, out long)"/> are then one rank in the bit vector of the starts, read in place, instead of a binary search over the starts; the answers are the same. Does not throw.</summary>
    public bool HasDocBits => _bits is not null;

    /// <summary>The name of document <paramref name="document"/> (the header of its record, after <c>&gt;</c>; any text, the separator letter included).</summary>
    /// <param name="document">The index, 0 to <see cref="Count"/> - 1.</param>
    /// <returns>The name.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="document"/> is not the index of a document.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public string Name(long document)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckDocument(document);
        return _docs.Name(document);
    }

    /// <summary>The position in the text of the first letter of document <paramref name="document"/> (for an empty document, the position where its first letter would be).</summary>
    /// <param name="document">The index, 0 to <see cref="Count"/> - 1.</param>
    /// <returns>The start.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="document"/> is not the index of a document.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long Start(long document)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckDocument(document);
        return _docs.Start(document);
    }

    /// <summary>The number of letters of document <paramref name="document"/> (0 for an empty document; the separator after it is not counted).</summary>
    /// <param name="document">The index, 0 to <see cref="Count"/> - 1.</param>
    /// <returns>The length.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="document"/> is not the index of a document.</exception>
    /// <exception cref="InvalidDataException">The starts of the table are not in order (a damaged container opened at the Header level).</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long Length(long document)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckDocument(document);
        long length = LengthOf(document);
        if (length < 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"document {document} has the length {length}: the starts of the record table are not in order: the file is damaged"));
        return length;
    }

    /// <summary>The document that owns the letter at <paramref name="position"/>, or -1 when none does (a separator position).</summary>
    /// <param name="position">A position of the text, 0 to <see cref="TextLength"/> - 1.</param>
    /// <returns>The index of the document, or -1.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="position"/> is outside the text.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long DocumentOf(long position)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        return _bits is null ? Find(position, out _) : FindByBits(position, needOffset: false, out _);
    }

    /// <summary>The document that owns the letter at <paramref name="position"/> and the offset of the letter in it, or -1 (and offset -1) when no document does (a separator position): a binary search over the starts.</summary>
    /// <param name="position">A position of the text, 0 to <see cref="TextLength"/> - 1.</param>
    /// <param name="offset">The offset of the letter in its document, 0 to <see cref="Length"/> - 1; -1 when there is no document.</param>
    /// <returns>The index of the document, or -1.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="position"/> is outside the text.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long DocumentOf(long position, out long offset)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        return _bits is null ? Find(position, out offset) : FindByBits(position, needOffset: true, out offset);
    }

    /// <summary>The position in the text of the letter at <paramref name="offset"/> of document <paramref name="document"/>.</summary>
    /// <param name="document">The index, 0 to <see cref="Count"/> - 1.</param>
    /// <param name="offset">The offset of a letter of the document, 0 to <see cref="Length"/> - 1; an offset equal to the length (the separator after the document, or the end of the text) is refused.</param>
    /// <returns>The position.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="document"/> is not the index of a document, or <paramref name="offset"/> is not the offset of a letter of it.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public long PositionOf(long document, long offset)
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        CheckDocument(document);
        long length = LengthOf(document);
        if ((ulong)offset >= (ulong)Math.Max(length, 0)) throw new ArgumentOutOfRangeException(nameof(offset), offset, string.Create(CultureInfo.InvariantCulture, $"the offset is not a letter of document {document}, which has {Math.Max(length, 0)} letters (an offset equal to the length is the separator after the document, or the end of the text)"));
        return _docs.Start(document) + offset;
    }

    private void CheckDocument(long document)
    {
        if ((ulong)document >= (ulong)_docs.Count) throw new ArgumentOutOfRangeException(nameof(document), document, string.Create(CultureInfo.InvariantCulture, $"there is no such document: the collection has {_docs.Count} documents"));
    }

    /// <summary>The number of letters of a document: up to the next start, less the separator when there is one; the last document runs to the end of the text.</summary>
    private long LengthOf(long document)
    {
        long start = _docs.Start(document);
        if (document + 1 >= _docs.Count) return _docs.TextLength - start;
        return _docs.Start(document + 1) - start - (_separator is null ? 0 : 1);
    }

    /// <summary>The document of a position by the rank bit vector <c>DOCBITS</c> (O(1)): -1 for a separator position (the bit after it is a start), else the number of starts at or before the position less one; the offset costs one read of the record table.</summary>
    private long FindByBits(long position, bool needOffset, out long offset)
    {
        long n = _docs.TextLength;
        if ((ulong)position >= (ulong)n) throw new ArgumentOutOfRangeException(nameof(position), position, string.Create(CultureInfo.InvariantCulture, $"the position is outside the text of {n} letters"));
        long document = _bits!.Colour(position);
        if (document < 0)
        {
            offset = -1;
            return -1;
        }

        offset = 0;
        if (!needOffset) return document;
        offset = position - _docs.Start(document);
        if (offset < 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS section puts the position {position} in document {document}, which starts at {_docs.Start(document)}: the file is damaged"));
        return document;
    }

    /// <summary>The last document whose start is at or before the position, and the offset in it when the position is one of its letters.</summary>
    private long Find(long position, out long offset)
    {
        long n = _docs.TextLength;
        if ((ulong)position >= (ulong)n) throw new ArgumentOutOfRangeException(nameof(position), position, string.Create(CultureInfo.InvariantCulture, $"the position is outside the text of {n} letters"));
        long low = 0, high = _docs.Count; // the answer is in [low, high): document 0 starts at 0 by the table's own check
        while (high - low > 1)
        {
            long middle = low + ((high - low) >> 1);
            if (_docs.Start(middle) <= position) low = middle;
            else high = middle;
        }

        long within = position - _docs.Start(low);
        if (within < 0 || within >= LengthOf(low))
        {
            offset = -1;
            return -1;
        }

        offset = within;
        return low;
    }
}
