using System.Globalization;
using System.Runtime.CompilerServices;
using System.Text;
using System.Text.Unicode;

namespace SuffixTree.Esa.External;

/// <summary>
/// The reader of the DOCMAP section (kind 14, ADR-005 section 7.2): the record table of a container built from FASTA. It lists the records (<see cref="Count"/>, <see cref="Name"/>, <see cref="Start"/>, <see cref="Length"/>); it does not map a position to its record
/// (<c>DocumentOf</c> belongs to S3). The payload, for <c>r</c> records, <c>w = POS_WIDTH</c> and <c>P</c> bytes of names: the <c>r</c> starts, the <c>r + 1</c> offsets of the names (the last is <c>P</c>) and the names, every number little endian in <c>w</c> bytes (a
/// <c>Pos40</c> at <c>w = 5</c>, with three zero bytes of padding at the end); the entry says <c>COUNT = r</c>, <c>ELEM_WIDTH = w</c>, codec 1, <c>PARAM0 = P</c>, <c>PARAM1 = 0</c>, <c>HAS_CRC</c>, <c>REQUIRED</c> clear. The reader checks its own reads against the table (an
/// offset outside the section is <see cref="InvalidDataException"/>, never a read outside it); <see cref="Verify"/> is the whole check of the Structure level.
/// </summary>
internal sealed unsafe class DocMapReader
{
    private readonly byte* _payload;
    private readonly long _count;
    private readonly long _namesBytes;
    private readonly long _textLength;
    private readonly int _width;
    private readonly long _namesAt;

    private DocMapReader(byte* payload, SesaSection entry, long textLength, int width)
    {
        _payload = payload;
        _count = entry.Count;
        _namesBytes = entry.Param0;
        _textLength = textLength;
        _width = width;
        _namesAt = width * ((2 * _count) + 1);
    }

    /// <summary>The number of records.</summary>
    internal long Count => _count;

    /// <summary>The length of the text.</summary>
    internal long TextLength => _textLength;

    /// <summary>The reader of the DOCMAP section of <paramref name="file"/>, or null when the container has none.</summary>
    /// <exception cref="InvalidDataException">The container has two such sections, or the entry of the section does not describe a record table.</exception>
    internal static DocMapReader? Open(SesaFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        SesaSection? entry = null;
        foreach (SesaSection s in file.Sections)
        {
            if (s.Kind != SesaFormat.KindDocMap) continue;
            if (entry is not null) throw new InvalidDataException($"the section kind {SesaFormat.KindDocMap} (DOCMAP) occurs twice: the file is damaged");
            entry = s;
        }
        return entry is null ? null : Create(file.Data + entry.Offset, entry, file.Header.TextLength, file.Header.PosWidth);
    }

    /// <summary>The reader of a payload that lies at <paramref name="payload"/> (the whole section, <c>entry.Length</c> bytes) of a container of <paramref name="textLength"/> symbols and <paramref name="posWidth"/>-byte positions; the entry is checked first.</summary>
    /// <exception cref="InvalidDataException">The entry is not a DOCMAP entry of this container.</exception>
    internal static DocMapReader Create(byte* payload, SesaSection entry, long textLength, int posWidth)
    {
        CheckEntry(entry, posWidth);
        return new DocMapReader(payload, entry, textLength, posWidth);
    }

    /// <summary>The checks of the entry of the section table, as the Sections level makes them: flags, count, element width, codec, parameters and the arithmetic of the length.</summary>
    /// <exception cref="InvalidDataException">The entry is not a DOCMAP entry of this container.</exception>
    internal static void CheckEntry(SesaSection entry, int posWidth)
    {
        ArgumentNullException.ThrowIfNull(entry);
        if ((entry.Flags & SesaFormat.FlagHasCrc) == 0) throw new InvalidDataException("the DOCMAP section has no CRC (HAS_CRC is clear): the file is damaged");
        if ((entry.Flags & SesaFormat.FlagRequired) != 0) throw new InvalidDataException("the DOCMAP section is marked REQUIRED: it is optional: the file is damaged");
        long w = posWidth;
        if (entry.Count < 1) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has COUNT {entry.Count}: a record table lists at least one record: the file is damaged"));
        if (entry.ElemWidth != posWidth) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has ELEM_WIDTH {entry.ElemWidth}, the container has POS_WIDTH {posWidth}: the file is damaged"));
        if (entry.Codec != 1) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has codec {entry.Codec}, not 1: the file is damaged"));
        if (entry.Param1 != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has PARAM1 {entry.Param1}, not 0: the file is damaged"));
        if (entry.Param0 < 0 || entry.Param0 > entry.Length) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has PARAM0 {entry.Param0} (the bytes of the names) in a section of {entry.Length} bytes: the file is damaged"));
        if (entry.Count > entry.Length / w) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has COUNT {entry.Count} in a section of {entry.Length} bytes: the file is damaged"));
        long expected = (w * ((2 * entry.Count) + 1)) + entry.Param0 + SesaFormat.PaddingFor(posWidth);
        if (entry.Length != expected) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the DOCMAP entry has LENGTH {entry.Length}; {entry.Count} records, {entry.Param0} bytes of names and {posWidth}-byte numbers make {expected}: the file is damaged"));
    }

    /// <summary>The position in the text of the first letter of record <paramref name="index"/>.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The index is not that of a record.</exception>
    internal long Start(long index)
    {
        CheckIndex(index);
        return Read(index);
    }

    /// <summary>The number of letters of record <paramref name="index"/>.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The index is not that of a record.</exception>
    /// <exception cref="InvalidDataException">The starts are not in order.</exception>
    internal long Length(long index)
    {
        CheckIndex(index);
        long start = Read(index);
        long next = index + 1 < _count ? Read(index + 1) : _textLength;
        if (next < start) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"record {index} starts at {start} and the next record, or the end of the text, at {next}: the starts are not in order: the file is damaged"));
        return next - start;
    }

    /// <summary>The bytes of the name of record <paramref name="index"/>.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The index is not that of a record.</exception>
    /// <exception cref="InvalidDataException">The offsets of the name are outside the name area.</exception>
    internal ReadOnlySpan<byte> NameBytes(long index)
    {
        CheckIndex(index);
        long from = Read(_count + index);
        long to = Read(_count + index + 1);
        if (to < from || to > _namesBytes || to - from > FastaReader.MaxNameBytes) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the name of record {index} is [{from}, {to}) of a name area of {_namesBytes} bytes: the file is damaged"));
        return new ReadOnlySpan<byte>(_payload + _namesAt + from, (int)(to - from));
    }

    /// <summary>The name of record <paramref name="index"/>, decoded from UTF-8.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The index is not that of a record.</exception>
    /// <exception cref="InvalidDataException">The offsets of the name are outside the name area.</exception>
    internal string Name(long index) => Encoding.UTF8.GetString(NameBytes(index));

    /// <summary>The checks of the Structure level: the first start is 0, the starts do not decrease and the last is at most the length of the text, the offsets of the names start at 0, do not decrease and end at the size of the name area, every name is valid UTF-8 and at most 2^20 bytes, and the padding at width 5 is zero.</summary>
    /// <exception cref="InvalidDataException">The table is damaged.</exception>
    internal void Verify()
    {
        long previous = 0;
        for (long i = 0; i < _count; i++)
        {
            long start = Read(i);
            if (i == 0 && start != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the first record starts at {start}, not at 0: the DOCMAP section is damaged"));
            if (start < previous) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"record {i} starts at {start}, before the record before it, which starts at {previous}: the DOCMAP section is damaged"));
            if (start > _textLength) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"record {i} starts at {start}, past the end of the text of {_textLength} symbols: the DOCMAP section is damaged"));
            previous = start;
        }
        long first = Read(_count);
        if (first != 0) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the name of the first record starts at {first} of the name area, not at 0: the DOCMAP section is damaged"));
        long last = Read(2 * _count);
        if (last != _namesBytes) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the last offset of the names is {last}, the name area has {_namesBytes} bytes: the DOCMAP section is damaged"));
        for (long i = 0; i < _count; i++)
        {
            if (!Utf8.IsValid(NameBytes(i))) throw new InvalidDataException(string.Create(CultureInfo.InvariantCulture, $"the name of record {i} is not valid UTF-8: the DOCMAP section is damaged"));
        }
        int padding = SesaFormat.PaddingFor(_width);
        if (padding > 0 && new ReadOnlySpan<byte>(_payload + _namesAt + _namesBytes, padding).IndexOfAnyExcept((byte)0) >= 0) throw new InvalidDataException("the bytes of padding at the end of the DOCMAP section are not zero: the file is damaged");
    }

    private void CheckIndex(long index)
    {
        if ((ulong)index >= (ulong)_count) throw new ArgumentOutOfRangeException(nameof(index), index, string.Create(CultureInfo.InvariantCulture, $"the table has {_count} records"));
    }

    /// <summary>The number at position <paramref name="at"/> of the two arrays of numbers (the starts, then the offsets of the names); always inside the payload for the indices that the callers use (the entry was checked).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private long Read(long at)
    {
        byte* p = _payload + (_width * at);
        return _width == 4 ? Unsafe.ReadUnaligned<uint>(p) : (long)(Unsafe.ReadUnaligned<ulong>(p) & 0xFF_FFFF_FFFFUL);
    }
}
