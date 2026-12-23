using System.Buffers.Binary;
using System.Globalization;

namespace SuffixTree.Esa.External;

/// <summary>What the ingest of a FASTA input with <see cref="FastaOptions.Separator"/> tells the builder: the letter and the number of documents (work package S3.6).</summary>
/// <param name="Separator">The separator letter (one printable ASCII letter).</param>
/// <param name="Documents">The number of records, at least 1.</param>
internal readonly record struct CollectionInfo(char Separator, long Documents);

/// <summary>
/// The optional section <c>COLLECTION</c> (kind 16, container format 1.2; work package S3.6, ADR-006 section 6, decision O-S3-7): it tells a reader that the text of the container is a collection of documents with one separator letter between two consecutive documents (none
/// before the first and none after the last), and how many documents there are. The payload is 16 bytes, little endian: <c>u16 version</c> (1), <c>u16 flags</c> (0), <c>u32 separator letter</c>, <c>u64 documents</c>; the entry says <c>COUNT</c> = documents,
/// <c>ELEM_WIDTH</c> 0, codec 1 (the version), <c>PARAM0</c> = the letter, <c>PARAM1</c> 0, <c>HAS_CRC</c> set, <c>REQUIRED</c> clear. It is written exactly when the build had a separator and at least one record, behind <c>DOCMAP</c> (which maps the documents and is
/// required by it). The Sections level checks the entry, the payload against the entry and the number of documents against <c>DOCMAP</c> (<see cref="Open"/>); the Structure level checks that the letter stands at <c>start - 1</c> of every document but the first and nowhere else
/// (<see cref="Verify"/>).
/// </summary>
internal sealed class CollectionSection
{
    /// <summary>The bytes of the payload.</summary>
    internal const int PayloadBytes = 16;

    /// <summary>The version of the layout of the payload, which is also the codec of the entry.</summary>
    internal const int Version = 1;

    private CollectionSection(char separator, long documents)
    {
        Separator = separator;
        Documents = documents;
    }

    /// <summary>The separator letter.</summary>
    internal char Separator { get; }

    /// <summary>The number of documents the section says there are.</summary>
    internal long Documents { get; }

    /// <summary>The payload of the section of a build.</summary>
    internal static byte[] Encode(CollectionInfo info)
    {
        var payload = new byte[PayloadBytes];
        BinaryPrimitives.WriteUInt16LittleEndian(payload.AsSpan(0), Version);
        BinaryPrimitives.WriteUInt16LittleEndian(payload.AsSpan(2), 0);
        BinaryPrimitives.WriteUInt32LittleEndian(payload.AsSpan(4), info.Separator);
        BinaryPrimitives.WriteInt64LittleEndian(payload.AsSpan(8), info.Documents);
        return payload;
    }

    /// <summary>The section of <paramref name="file"/>, checked as the Sections level checks it, or null when the container has none.</summary>
    /// <exception cref="InvalidDataException">There are two, the entry or the payload is not that of a collection, or <c>DOCMAP</c> is missing or lists another number of documents.</exception>
    internal static CollectionSection? Open(SesaFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        SesaSection? entry = null;
        foreach (SesaSection s in file.Sections)
        {
            if (s.Kind != SesaFormat.KindCollection) continue;
            if (entry is not null) throw new InvalidDataException($"the section kind {SesaFormat.KindCollection} (COLLECTION) occurs twice: the file is damaged");
            entry = s;
        }

        if (entry is null) return null;
        if ((entry.Flags & SesaFormat.FlagHasCrc) == 0) throw new InvalidDataException("the COLLECTION section has no CRC (HAS_CRC is clear): the file is damaged");
        if ((entry.Flags & SesaFormat.FlagRequired) != 0) throw new InvalidDataException("the COLLECTION section is marked REQUIRED: it is optional: the file is damaged");
        if (entry.Length != PayloadBytes) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION entry has LENGTH {entry.Length}, not {PayloadBytes}: the file is damaged"));
        if (entry.Count < 1) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION entry has COUNT {entry.Count} documents: a collection has at least one document: the file is damaged"));
        if (entry.ElemWidth != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION entry has ELEM_WIDTH {entry.ElemWidth}, not 0: the file is damaged"));
        if (entry.Codec != Version) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION entry has codec {entry.Codec}: this reader reads version {Version} of the section"));
        if (entry.Param1 != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION entry has PARAM1 {entry.Param1}, not 0: the file is damaged"));
        if (entry.Param0 is < 0x21 or > 0x7E) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION entry has PARAM0 {entry.Param0} as the separator letter: a printable ASCII letter (0x21 to 0x7E) is expected: the file is damaged"));
        ReadOnlySpan<byte> payload = file.Payload(entry);
        int version = BinaryPrimitives.ReadUInt16LittleEndian(payload);
        int flags = BinaryPrimitives.ReadUInt16LittleEndian(payload[2..]);
        uint letter = BinaryPrimitives.ReadUInt32LittleEndian(payload[4..]);
        long documents = BinaryPrimitives.ReadInt64LittleEndian(payload[8..]);
        if (version != Version) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION payload has version {version}: this reader reads version {Version}"));
        if (flags != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION payload has flags {flags:X}: this reader knows none: the file is damaged"));
        if (letter != entry.Param0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION payload has the separator letter {letter}, the entry says {entry.Param0}: the file is damaged"));
        if (documents != entry.Count) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION payload says {documents} documents, the entry COUNT is {entry.Count}: the file is damaged"));
        DocMapReader docs = DocMapReader.Open(file) ?? throw new InvalidDataException("the container has a COLLECTION section but no DOCMAP section: the documents cannot be mapped: the file is damaged");
        if (docs.Count != documents) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP section lists {docs.Count} documents, the COLLECTION section {documents}: the file is damaged"));
        return new CollectionSection((char)letter, documents);
    }

    /// <summary>
    /// The checks of the Structure level, O(documents) random reads of the text and no array: the starts of the documents increase strictly (a document and the separator after it take at least one position), the separator letter stands at <c>start - 1</c> of every document but the first,
    /// it is a letter of the alphabet exactly when there are two documents or more, and the text holds exactly <c>documents - 1</c> of it (the symbol counts of the container, which the pass over the arrays verifies, else a scan of the text), so that it stands exactly before each start but
    /// the first and nowhere else.
    /// </summary>
    /// <exception cref="InvalidDataException">The text is not the collection that the section describes.</exception>
    internal void Verify(SesaFile file, DocMapReader docs)
    {
        ArgumentNullException.ThrowIfNull(file);
        ArgumentNullException.ThrowIfNull(docs);
        SesaParsed ps = file.Parsed;
        long n = ps.Header.TextLength;
        int symbol = Array.IndexOf(ps.Letters, Separator);
        if (Documents >= 2 && symbol < 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION section has {Documents} documents but the separator letter '{Separator}' is not a letter of the alphabet of the text: the file is damaged"));
        if (Documents == 1 && symbol >= 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the COLLECTION section has one document but the text holds the separator letter '{Separator}': the file is damaged"));
        long previous = docs.Start(0);
        for (long k = 1; k < Documents; k++)
        {
            long start = docs.Start(k);
            if (start <= previous) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"document {k} starts at {start}, document {k - 1} at {previous}: in a collection a document and the separator after it take at least one position: the COLLECTION section is damaged"));
            if (start > n || file.TextReader.Symbol(start - 1) != (uint)symbol) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the separator letter '{Separator}' does not stand at position {start - 1}, before document {k}: the COLLECTION section is damaged"));
            previous = start;
        }

        long separators = 0;
        if (symbol >= 0) separators = ps.Counts64 is { } counts ? (long)counts[symbol] : Scan(file.TextReader, n, (uint)symbol);
        if (separators != Documents - 1) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the text holds {separators} separator letters '{Separator}', a collection of {Documents} documents holds {Documents - 1}: the COLLECTION section is damaged"));
    }

    private static long Scan(MappedTextReader text, long n, uint symbol)
    {
        var block = new byte[1 << 16];
        long found = 0;
        for (long at = 0; at < n; at += block.Length)
        {
            int take = (int)Math.Min(block.Length, n - at);
            text.ReadSymbols(at, block.AsSpan(0, take));
            found += block.AsSpan(0, take).Count((byte)symbol);
        }

        return found;
    }
}
