using System.Buffers.Binary;
using System.Globalization;
using System.Numerics;

namespace SuffixTree.Esa.External;

/// <summary>
/// <c>DOCARRAY</c> read in place (work package S3.8): <c>DA[rank]</c>, the document of the suffix at <c>SA[rank]</c>, for every rank 0 to n. A rank whose suffix is no letter of a document (a separator, or the sentinel suffix of rank 0) holds the number of the
/// document that the separator ends (the last document for the sentinel): the one rule <c>Rank(position) - 1</c> with no branch; no listing meets such a rank. The view reads the mapped payload, allocates nothing and is safe for concurrent readers; the caller holds the
/// reader gate of the tree for the length of a call.
/// </summary>
internal sealed unsafe class DocArrayView
{
    private readonly byte* _payload;
    private readonly long _ranks;
    private readonly long _documents;
    private readonly int _width;
    private readonly ulong _mask;

    /// <summary>The view of the payload at <paramref name="payload"/> of <paramref name="ranks"/> entries for a collection of <paramref name="documents"/> documents.</summary>
    internal DocArrayView(byte* payload, long ranks, long documents)
    {
        _payload = payload;
        _ranks = ranks;
        _documents = documents;
        _width = DerivedLayout.ArrayWidth(documents);
        _mask = (1UL << _width) - 1;
    }

    /// <summary>The number of entries.</summary>
    internal long Ranks => _ranks;

    /// <summary>The bits of an entry.</summary>
    internal int Width => _width;

    /// <summary>The entry of <paramref name="rank"/>.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The rank is not 0 to n.</exception>
    internal long Get(long rank)
    {
        if ((ulong)rank >= (ulong)_ranks) throw new ArgumentOutOfRangeException(nameof(rank), rank, string.Create(CultureInfo.InvariantCulture, $"the rank is not one of the {_ranks} ranks of the DOCARRAY section"));
        return Entry(rank);
    }

    /// <summary>Writes the entries <paramref name="first"/> to <c>first + values.Length - 1</c> to <paramref name="values"/>; every value is below r (a value that is not is damage, refused by name).</summary>
    /// <exception cref="ArgumentOutOfRangeException">The range is not inside the ranks.</exception>
    /// <exception cref="InvalidDataException">An entry is not a document of the collection.</exception>
    internal void CopyTo(long first, Span<uint> values)
    {
        if (first < 0 || first > _ranks - values.Length) throw new ArgumentOutOfRangeException(nameof(first), first, string.Create(CultureInfo.InvariantCulture, $"the ranks {first} to {first + values.Length - 1} are not inside the {_ranks} ranks of the DOCARRAY section"));
        long bit = first * _width;
        for (int i = 0; i < values.Length; i++)
        {
            long word = bit >> 6;
            int shift = (int)(bit & 63);
            ulong v = Load(word) >> shift;
            if (shift + _width > 64) v |= Load(word + 1) << (64 - shift);
            v &= _mask;
            if (v >= (ulong)_documents) throw Damaged(first + i, (long)v);
            values[i] = (uint)v;
            bit += _width;
        }
    }

    private long Entry(long rank)
    {
        long bit = rank * _width;
        long word = bit >> 6;
        int shift = (int)(bit & 63);
        ulong v = Load(word) >> shift;
        if (shift + _width > 64) v |= Load(word + 1) << (64 - shift);
        v &= _mask;
        if (v >= (ulong)_documents) throw Damaged(rank, (long)v);
        return (long)v;
    }

    private ulong Load(long word) => BinaryPrimitives.ReadUInt64LittleEndian(new ReadOnlySpan<byte>(_payload + (8 * word), 8));

    private InvalidDataException Damaged(long rank, long value)
        => new(string.Create(CultureInfo.InvariantCulture, $"the DOCARRAY section holds the document {value} at rank {rank}, which is not a document of this collection of {_documents} documents: the file is damaged"));
}

/// <summary>
/// <c>DOCCOUNT</c> read in place (work package S3.8): the number of distinct documents of an lcp-interval at its first l-index, 0 elsewhere (the output of the colour-counting pass of S3.7, persisted). A count above r is damage and refused by name.
/// </summary>
internal sealed unsafe class DocCountView
{
    private readonly byte* _payload;
    private readonly long _entries;
    private readonly long _documents;
    private readonly int _width;
    private readonly ulong _mask;

    /// <summary>The view of the payload at <paramref name="payload"/> of <paramref name="entries"/> numbers for a collection of <paramref name="documents"/> documents.</summary>
    internal DocCountView(byte* payload, long entries, long documents)
    {
        _payload = payload;
        _entries = entries;
        _documents = documents;
        _width = DerivedLayout.CountWidth(documents);
        _mask = (1UL << _width) - 1;
    }

    /// <summary>The number of entries.</summary>
    internal long Entries => _entries;

    /// <summary>The number stored at <paramref name="index"/> (the first l-index of an interval).</summary>
    /// <exception cref="ArgumentOutOfRangeException">The index is not 0 to n.</exception>
    /// <exception cref="InvalidDataException">The number is above r.</exception>
    internal long Get(long index)
    {
        if ((ulong)index >= (ulong)_entries) throw new ArgumentOutOfRangeException(nameof(index), index, string.Create(CultureInfo.InvariantCulture, $"the index is not one of the {_entries} entries of the DOCCOUNT section"));
        long bit = index * _width;
        long word = bit >> 6;
        int shift = (int)(bit & 63);
        ulong v = BinaryPrimitives.ReadUInt64LittleEndian(new ReadOnlySpan<byte>(_payload + (8 * word), 8)) >> shift;
        if (shift + _width > 64) v |= BinaryPrimitives.ReadUInt64LittleEndian(new ReadOnlySpan<byte>(_payload + (8 * (word + 1)), 8)) << (64 - shift);
        v &= _mask;
        if (v > (ulong)_documents) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCCOUNT section holds the count {v} at entry {index}, above the {_documents} documents of the collection: the file is damaged"));
        return (long)v;
    }
}

/// <summary>What can answer how many starts of documents lie at or before a position (a heap bit vector or the mapped <c>DOCBITS</c>).</summary>
internal interface IRankSource
{
    /// <summary>The number of document starts at or before <paramref name="position"/>.</summary>
    long Rank(long position);
}

/// <summary>
/// <c>DOCBITS</c> read in place (work package S3.8): the rank bit vector of the starts of the documents over the positions 0 to n + 1, in blocks of 512 bits with the count of the ones before each block. <see cref="Rank"/> is one read of the count, the words of the block before the
/// word of the position (one cache line, summed without a loop that mispredicts) and the bits of that word up to the position; <see cref="Colour"/> is the document of a letter, or -1 for a separator position (the bit after it is a start).
/// </summary>
internal sealed unsafe class DocBitsView : IRankSource
{
    private readonly ulong* _words;
    private readonly byte* _counts;
    private readonly long _textLength;
    private readonly long _documents;

    /// <summary>The view of the payload at <paramref name="payload"/> (8-byte aligned) of a text of <paramref name="textLength"/> letters in <paramref name="documents"/> documents.</summary>
    internal DocBitsView(byte* payload, long textLength, long documents)
    {
        _words = (ulong*)payload;
        _counts = payload + (DerivedLayout.BlockBytes * DerivedLayout.BitsBlocks(textLength));
        _textLength = textLength;
        _documents = documents;
    }

    /// <summary>The length of the text.</summary>
    internal long TextLength => _textLength;

    /// <summary>The number of documents.</summary>
    internal long Documents => _documents;

    /// <summary>The number of starts at or before <paramref name="position"/> (0 to n + 1).</summary>
    public long Rank(long position)
    {
        long w = position >> 6;
        long block = w >> 3;
        ulong* line = _words + (block << 3);
        int k = (int)(w & 7);
        long ones = BinaryPrimitives.ReadUInt32LittleEndian(new ReadOnlySpan<byte>(_counts + (4 * block), 4));
        for (int i = 0; i < 7; i++) ones += BitOperations.PopCount(line[i]) & Full(i, k);
        return ones + BitOperations.PopCount(line[k] & (ulong.MaxValue >> (63 - (int)(position & 63))));
    }

    /// <summary>The bit of <paramref name="position"/>: whether a document starts there.</summary>
    internal bool IsStart(long position) => ((_words[position >> 6] >> (int)(position & 63)) & 1) != 0;

    /// <summary>The document that owns the letter at <paramref name="position"/> (0 to n - 1), or -1 for a separator position.</summary>
    /// <exception cref="InvalidDataException">The vector holds no start at or before the position, or more than r.</exception>
    internal long Colour(long position)
    {
        if (IsStart(position + 1)) return -1;
        long document = Rank(position) - 1;
        if ((ulong)document >= (ulong)_documents) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS section gives the position {position} the document {document} in a collection of {_documents} documents: the file is damaged"));
        return document;
    }

    /// <summary>All ones (-1) when word <paramref name="i"/> lies before word <paramref name="k"/> of the block, else 0: a mask, so that the sum has no branch.</summary>
    private static int Full(int i, int k) => ((k - i - 1) >> 31) ^ -1;
}

/// <summary>The derived sections of a container that are present, as the readers of <see cref="CollectionIndex"/> and <see cref="DocumentMap"/> use them (work package S3.8): null for a section that is not there.</summary>
internal sealed class DerivedViews
{
    /// <summary>The views (the tests of the package make them over memory they own).</summary>
    internal DerivedViews(DocArrayView? array, DocCountView? count, DocBitsView? bits)
    {
        Array = array;
        Count = count;
        Bits = bits;
    }

    internal DocArrayView? Array { get; }

    internal DocCountView? Count { get; }

    internal DocBitsView? Bits { get; }

    /// <summary>The sections that are present.</summary>
    internal CollectionSections Sections => (Array is null ? 0 : CollectionSections.DocArray) | (Count is null ? 0 : CollectionSections.DocCount) | (Bits is null ? 0 : CollectionSections.DocBits);

    /// <summary>The views of the derived sections of <paramref name="file"/> (the entries are checked as the Sections level checks them), or null when it has none.</summary>
    /// <exception cref="InvalidDataException">An entry does not describe a section of this container.</exception>
    internal static unsafe DerivedViews? Open(SesaFile file)
    {
        DerivedEntries? found = DerivedEntries.Open(file);
        if (found is null) return null;
        long n = found.TextLength, r = found.Documents;
        return new DerivedViews(
            found.Array is { } a ? new DocArrayView(file.Data + a.Offset, a.Count, r) : null,
            found.Count is { } c ? new DocCountView(file.Data + c.Offset, c.Count, r) : null,
            found.Bits is { } b ? new DocBitsView(file.Data + b.Offset, n, r) : null);
    }

    /// <summary>The view of <c>DOCBITS</c> alone (what <see cref="DocumentMap"/> reads), or null.</summary>
    internal static unsafe DocBitsView? OpenBits(SesaFile file)
    {
        DerivedEntries? found = DerivedEntries.Open(file);
        return found?.Bits is { } b ? new DocBitsView(file.Data + b.Offset, found.TextLength, found.Documents) : null;
    }
}

/// <summary>
/// The entries of the derived sections in the section table, checked as the Sections level checks them (work package S3.8): at most one of each kind, optional, with a CRC, <c>COUNT</c>, <c>ELEM_WIDTH</c>, codec, <c>PARAM0</c>, <c>PARAM1</c> and <c>LENGTH</c> as the layout
/// of the kind gives them for this text and this number of documents, and the container is a separated collection (a section of these kinds needs <c>COLLECTION</c>). Every message names the section.
/// </summary>
internal sealed class DerivedEntries
{
    private DerivedEntries(SesaSection? array, SesaSection? count, SesaSection? bits, long textLength, long documents)
    {
        Array = array;
        Count = count;
        Bits = bits;
        TextLength = textLength;
        Documents = documents;
    }

    internal SesaSection? Array { get; }

    internal SesaSection? Count { get; }

    internal SesaSection? Bits { get; }

    internal long TextLength { get; }

    internal long Documents { get; }

    /// <summary>The checked entries of <paramref name="file"/>, or null when it has no derived section.</summary>
    /// <exception cref="InvalidDataException">An entry is damaged, or the container has no <c>COLLECTION</c> section.</exception>
    internal static DerivedEntries? Open(SesaFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        SesaSection? array = One(file, SesaFormat.KindDocArray), count = One(file, SesaFormat.KindDocCount), bits = One(file, SesaFormat.KindDocBits);
        if (array is null && count is null && bits is null) return null;
        CollectionSection collection = CollectionSection.Open(file) ?? throw new InvalidDataException($"the container has the derived section(s) {string.Join(", ", new[] { array, count, bits }.Where(x => x is not null).Select(x => DerivedLayout.NameOf(x!.Kind)))} but no COLLECTION section: a derived document section describes a separated collection: the file is damaged");
        string first = DerivedLayout.NameOf((array ?? count ?? bits)!.Kind);
        long n = file.Header.TextLength, r = collection.Documents;
        if (r > EsaDerivedSections.MaxDocuments) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the {first} section belongs to a collection of {r} documents, more than the {EsaDerivedSections.MaxDocuments} that the derived sections number: the file is damaged"));
        if (array is not null)
        {
            Common(array, "DOCARRAY");
            int w = DerivedLayout.ArrayWidth(r);
            if (array.Count != n + 1) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCARRAY entry has COUNT {array.Count}, the text of {n} symbols has {n + 1} ranks: the file is damaged"));
            if (array.Param0 != w) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCARRAY entry has PARAM0 {array.Param0} bits an entry, {r} documents take {w}: the file is damaged"));
            if (array.Param1 != r) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCARRAY entry has PARAM1 {array.Param1} documents, the COLLECTION section {r}: the file is damaged"));
            Length(array, "DOCARRAY", DerivedLayout.ArrayLength(n, r));
        }

        if (count is not null)
        {
            Common(count, "DOCCOUNT");
            int w = DerivedLayout.CountWidth(r);
            if (count.Count != n + 1) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCCOUNT entry has COUNT {count.Count}, the text of {n} symbols has {n + 1} entries: the file is damaged"));
            if (count.Param0 != w) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCCOUNT entry has PARAM0 {count.Param0} bits an entry, {r} documents take {w}: the file is damaged"));
            if (count.Param1 != r) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCCOUNT entry has PARAM1 {count.Param1} documents, the COLLECTION section {r}: the file is damaged"));
            Length(count, "DOCCOUNT", DerivedLayout.CountLength(n, r));
        }

        if (bits is not null)
        {
            Common(bits, "DOCBITS");
            if (bits.Count != r) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS entry has COUNT {bits.Count} starts, the COLLECTION section {r} documents: the file is damaged"));
            if (bits.Param0 != DerivedLayout.BlockBits) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS entry has PARAM0 {bits.Param0} bits a block, not {DerivedLayout.BlockBits}: the file is damaged"));
            if (bits.Param1 != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCBITS entry has PARAM1 {bits.Param1}, not 0: the file is damaged"));
            Length(bits, "DOCBITS", DerivedLayout.BitsLength(n));
        }

        return new DerivedEntries(array, count, bits, n, r);
    }

    private static SesaSection? One(SesaFile file, int kind)
    {
        SesaSection? found = null;
        foreach (SesaSection s in file.Sections)
        {
            if (s.Kind != kind) continue;
            if (found is not null) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the section kind {kind} ({DerivedLayout.NameOf(kind)}) occurs twice: the file is damaged"));
            found = s;
        }

        return found;
    }

    private static void Common(SesaSection s, string name)
    {
        if ((s.Flags & SesaFormat.FlagHasCrc) == 0) throw new InvalidDataException($"the {name} section has no CRC (HAS_CRC is clear): the file is damaged");
        if ((s.Flags & SesaFormat.FlagRequired) != 0) throw new InvalidDataException($"the {name} section is marked REQUIRED: it is optional: the file is damaged");
        if (s.ElemWidth != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the {name} entry has ELEM_WIDTH {s.ElemWidth}, not 0: the file is damaged"));
        if (s.Codec != DerivedLayout.Version) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the {name} entry has codec {s.Codec}: this reader reads version {DerivedLayout.Version} of the section"));
    }

    private static void Length(SesaSection s, string name, long expected)
    {
        if (s.Length != expected) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the {name} entry has LENGTH {s.Length}, its COUNT and parameters make {expected}: the file is damaged"));
    }
}
