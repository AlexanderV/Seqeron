using System.Buffers.Binary;

namespace SuffixTree.Esa.External;

/// <summary>One entry of the section table (ADR-003 section 3, 64 bytes).</summary>
/// <param name="Kind">The section kind (ADR-003 section 4).</param>
/// <param name="Flags">Bit 0 <see cref="SesaFormat.FlagRequired"/>, bit 1 <see cref="SesaFormat.FlagHasCrc"/>.</param>
/// <param name="Offset">Absolute file offset of the payload.</param>
/// <param name="Length">Payload bytes (padding excluded).</param>
/// <param name="Count">Number of elements.</param>
/// <param name="ElemWidth">Bytes per element (0 for a payload that is not an array).</param>
/// <param name="Codec">Kind specific.</param>
/// <param name="Param0">Kind specific.</param>
/// <param name="Param1">Kind specific.</param>
/// <param name="Crc">CRC-32C of the payload when <see cref="SesaFormat.FlagHasCrc"/> is set.</param>
internal sealed record SesaSection(int Kind, int Flags, long Offset, long Length, long Count, int ElemWidth, int Codec, long Param0, long Param1, uint Crc);

/// <summary>The header of a SESA file (ADR-003 section 3, 128 bytes) except the magic and the CRC, which the encoder adds.</summary>
internal sealed record SesaHeader
{
    internal long TextLength { get; init; }

    internal long NodeCount { get; init; }

    internal long FileSize { get; init; }

    internal long LrsDepth { get; init; }

    /// <summary>The rank of the first occurrence of the longest repeated substring, -1 when there is none.</summary>
    internal long LrsRank { get; init; } = -1;

    internal int PosWidth { get; init; } = 4;

    internal int Sigma { get; init; }

    /// <summary>The 32 bytes of the SHA-256 of the code units as bytes.</summary>
    internal byte[] TextSha256 { get; init; } = new byte[32];

    internal long BuildFlags { get; init; } = SesaFormat.BuildFlagSentinelSa;
}

/// <summary>The constants and the encoder of the SESA header page (ADR-003 sections 2-4 as amended on 2026-11-18).</summary>
internal static class SesaFormat
{
    /// <summary>Bytes of the header.</summary>
    internal const int HeaderBytes = 128;

    /// <summary>Bytes of the header page: the header, the section table and zero padding.</summary>
    internal const int PageBytes = 4096;

    /// <summary>Bytes of one section entry.</summary>
    internal const int EntryBytes = 64;

    /// <summary>Entries the page holds.</summary>
    internal const int MaxSections = 62;

    internal const int VersionMajor = 1;

    /// <summary>The minor version of a container that needs nothing of format 1.1: what the builder writes for every text that fits 4-byte positions, byte for byte as before work package S2.7.</summary>
    internal const int VersionMinor = 0;

    /// <summary>The minor version of a container that uses a feature of format 1.1 (ADR-005 section 6): 5-byte positions, LCP codec 4, a section of kind 14 or 15.</summary>
    internal const int VersionMinor11 = 1;

    /// <summary>Stored little endian: the bytes <c>04 03 02 01</c>.</summary>
    internal const uint EndianProbe = 0x01020304;

    /// <summary>Header offset of <c>HEADER_CRC32C</c>.</summary>
    internal const int CrcOffset = 124;

    /// <summary>Sections of at least this many bytes start at a multiple of <see cref="LargeAlignment"/>.</summary>
    internal const long LargeSectionBytes = 1 << 20;

    internal const int SmallAlignment = 64;

    internal const int LargeAlignment = 4096;

    internal const int KindText = 1;
    internal const int KindAlphabet = 2;
    internal const int KindSa = 3;
    internal const int KindLcp = 4;
    internal const int KindLcpOverflow = 5;
    internal const int KindChild = 6;

    /// <summary>CHILD codec 1: layout A with the raw value in a cell (the kind of a field told apart by comparing LCP values; the codec of format 1.0 as written by 1b.7e).</summary>
    internal const int ChildCodecPacked = 1;

    /// <summary>CHILD codec 2 (ADR-003 amendment of 2026-11-19): layout A with the kind of a field in bits 30-31 (0 empty, 1 next, 2 up, 3 down) and the rank in bits 0-29; for a text of at most 2^30 - 1 symbols.</summary>
    internal const int ChildCodecTagged = 2;

    /// <summary>
    /// RMQ (ADR-003 kind 9, redefined by ADR-005 section 3.3 and 6.1): the persisted LCP pyramid of the navigation pack. The levels, level 0 first, one after the other: level 0 holds the minimum of every <see cref="RmqFanout"/>
    /// consecutive LCP entries, level k + 1 the minima of the blocks of level k, down to a level of one block; none for a text whose LCP array has a single entry. <c>COUNT</c> is the number of numbers of all levels, <c>ELEM_WIDTH</c> is
    /// <c>POS_WIDTH</c>, <c>PARAM0</c> the fanout, <c>PARAM1</c> 0, codec 1, <c>HAS_CRC</c> set and <c>REQUIRED</c> clear (a reader that does not know it ignores it, a reader that does builds nothing).
    /// </summary>
    internal const int KindRmq = 9;

    /// <summary>The fanout of the persisted pyramid (the fanout of the navigation pack: 0.13 bytes per entry).</summary>
    internal const int RmqFanout = 32;

    /// <summary>LCP codec 4 (format 1.1): 8-byte entries, no escape, no overflow list; used when the text has a repeat longer than 2^32 - 2 (ADR-005 section 6).</summary>
    internal const int LcpCodecU64 = 4;

    internal const int KindBuildInfo = 11;
    internal const int KindPsi = 12;
    internal const int KindCounts = 13;

    /// <summary>DOCMAP (format 1.1, ADR-005 section 7.2): record names and start offsets of the FASTA ingest; optional, ignored by a reader that does not know it (the reader of this package ignores it).</summary>
    internal const int KindDocMap = 14;

    /// <summary>CHILD_ESC (format 1.1, ADR-005 section 6): the escapes of CHILD codec 3; optional, ignored by a reader that does not know it.</summary>
    internal const int KindChildEsc = 15;

    /// <summary>COLLECTION (format 1.2, ADR-006 section 6, work package S3.6): the text is a collection of documents with one separator letter between two consecutive documents; optional, ignored by a reader that does not know it, and it needs DOCMAP.</summary>
    internal const int KindCollection = 16;

    /// <summary>DOCARRAY (format 1.2, ADR-006 section 6, work package S3.8): the document of the suffix at every rank, <c>ceil(log2 r)</c> bits a rank; optional, ignored by a reader that does not know it, and it needs COLLECTION.</summary>
    internal const int KindDocArray = 17;

    /// <summary>DOCCOUNT (format 1.2, work package S3.8): the number of distinct documents of every lcp-interval at its first l-index, <c>ceil(log2 (r + 1))</c> bits a rank; optional, ignored by a reader that does not know it, and it needs COLLECTION.</summary>
    internal const int KindDocCount = 18;

    /// <summary>DOCBITS (format 1.2, work package S3.8): the rank bit vector of the starts of the documents; optional, ignored by a reader that does not know it, and it needs COLLECTION.</summary>
    internal const int KindDocBits = 19;

    /// <summary>The minor version of a container that has a section that format 1.2 defines (<see cref="KindCollection"/> and the derived sections <see cref="KindDocArray"/> to <see cref="KindDocBits"/>): exactly then the writer says 2.</summary>
    internal const int VersionMinor12 = 2;

    /// <summary>The bytes of zero padding that end a section of 5-byte entries (and of 10-byte pairs) inside its payload (ADR-005 section 6.1): the load of the last entry reads 8 bytes.</summary>
    internal const int Padding5 = PosReader.Padding40;

    internal const int FlagRequired = 1;
    internal const int FlagHasCrc = 2;

    /// <summary>Bit 0 of <c>BUILD_FLAGS</c>: the suffix array holds the sentinel suffix first (<c>SA[0] = n</c>).</summary>
    internal const long BuildFlagSentinelSa = 1;

    /// <summary>The magic: <c>89 'S' 'E' 'S' 'A' CR LF SUB</c>.</summary>
    internal static ReadOnlySpan<byte> Magic => [0x89, 0x53, 0x45, 0x53, 0x41, 0x0D, 0x0A, 0x1A];

    /// <summary>The bytes of padding that a section of <paramref name="posWidth"/>-byte positions carries: 3 at width 5, none at width 4.</summary>
    internal static int PaddingFor(int posWidth) => posWidth == 5 ? Padding5 : 0;

    /// <summary>
    /// The feature of format 1.1 that a reader of 1.0 cannot read, named for a message, or null: 5-byte positions or LCP codec 4. A container that has one carries minor version 1 (the reader of 1.1 refuses it as damage with minor 0);
    /// a reader of 1.0 refuses it at the width or at the codec.
    /// </summary>
    internal static string? FeatureOf11(int posWidth, int lcpCodec)
    {
        if (posWidth == 5) return "POS_WIDTH is 5";
        return lcpCodec == LcpCodecU64 ? "LCP codec 4" : null;
    }

    /// <summary>
    /// Whether the section table has a section defined by format 1.1 (<see cref="KindDocMap"/>, <see cref="KindChildEsc"/>): optional sections that a reader of 1.0 ignores, so that a container that has one and says 1.0 is still read as it always was. The writer
    /// (<see cref="EncodeHeaderPage"/>) says 1.1 for such a container; the reader accepts 1.1 for it (and 1.0, as a reader of 1.0 does).
    /// </summary>
    internal static bool HasSectionOf11(IReadOnlyList<SesaSection> sections)
    {
        foreach (SesaSection s in sections)
        {
            if (s.Kind is KindDocMap or KindChildEsc) return true;
        }
        return false;
    }

    /// <summary>Whether the section table has a section defined by format 1.2 (<see cref="KindCollection"/>, <see cref="KindDocArray"/>, <see cref="KindDocCount"/>, <see cref="KindDocBits"/>): the writer says 1.2 for such a table, and a reader of this version asks a container that says 1.2 for one.</summary>
    internal static bool HasSectionOf12(IReadOnlyList<SesaSection> sections) => FirstSectionOf12(sections) != 0;

    /// <summary>The kind of the first section of the table that format 1.2 defines, or 0 when there is none.</summary>
    internal static int FirstSectionOf12(IReadOnlyList<SesaSection> sections)
    {
        foreach (SesaSection s in sections)
        {
            if (s.Kind is >= KindCollection and <= KindDocBits) return s.Kind;
        }
        return 0;
    }

    /// <summary>The LCP codec of the table (0 when there is no LCP section).</summary>
    internal static int LcpCodecOf(IReadOnlyList<SesaSection> sections)
    {
        foreach (SesaSection s in sections)
        {
            if (s.Kind == KindLcp) return s.Codec;
        }
        return 0;
    }

    /// <summary>The next offset at or after <paramref name="offset"/> where a section of <paramref name="length"/> bytes may start (64-byte aligned; 4096-byte aligned from 1 MiB).</summary>
    internal static long AlignedOffset(long offset, long length)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(offset);
        ArgumentOutOfRangeException.ThrowIfNegative(length);
        long a = length >= LargeSectionBytes ? LargeAlignment : SmallAlignment;
        return (offset + a - 1) / a * a;
    }

    /// <summary>The minor version that the writer says for this header and these sections: 1 when the container needs a feature of format 1.1 (positions of 5 bytes, an LCP array of 8 bytes) or has a section that 1.1 defines, else 0.</summary>
    internal static int MinorOf(SesaHeader header, IReadOnlyList<SesaSection> sections)
    {
        if (HasSectionOf12(sections)) return VersionMinor12;
        return FeatureOf11(header.PosWidth, LcpCodecOf(sections)) is null && !HasSectionOf11(sections) ? VersionMinor : VersionMinor11;
    }

    /// <summary>
    /// The header page: the header, the section table in the order given, zero padding to <see cref="PageBytes"/>. The CRC covers the bytes <c>[0, 124)</c> and the table, computed with the magic in place;
    /// with <paramref name="withMagic"/> false the first eight bytes of the returned page are zero (the state in which the page is written first), the CRC is the same.
    /// </summary>
    internal static byte[] EncodeHeaderPage(SesaHeader header, IReadOnlyList<SesaSection> sections, bool withMagic)
    {
        ArgumentNullException.ThrowIfNull(header);
        ArgumentNullException.ThrowIfNull(sections);
        if (sections.Count > MaxSections) throw new ArgumentException($"the header page holds {MaxSections} sections, {sections.Count} were given", nameof(sections));
        if (header.TextSha256 is not { Length: 32 }) throw new ArgumentException("TEXT_SHA256 is 32 bytes", nameof(header));
        var page = new byte[PageBytes];
        Magic.CopyTo(page);
        BinaryPrimitives.WriteUInt16LittleEndian(page.AsSpan(8), VersionMajor);
        BinaryPrimitives.WriteUInt16LittleEndian(page.AsSpan(10), (ushort)MinorOf(header, sections));
        BinaryPrimitives.WriteUInt32LittleEndian(page.AsSpan(12), EndianProbe);
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(16), header.TextLength);
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(24), header.NodeCount);
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(32), header.FileSize);
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(40), HeaderBytes);
        BinaryPrimitives.WriteInt32LittleEndian(page.AsSpan(48), sections.Count);
        BinaryPrimitives.WriteInt32LittleEndian(page.AsSpan(52), EntryBytes);
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(56), header.LrsDepth);
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(64), header.LrsRank);
        BinaryPrimitives.WriteInt32LittleEndian(page.AsSpan(72), header.PosWidth);
        BinaryPrimitives.WriteInt32LittleEndian(page.AsSpan(76), header.Sigma);
        header.TextSha256.CopyTo(page.AsSpan(80));
        BinaryPrimitives.WriteInt64LittleEndian(page.AsSpan(112), header.BuildFlags);
        for (int i = 0; i < sections.Count; i++)
        {
            SesaSection s = sections[i];
            Span<byte> e = page.AsSpan(HeaderBytes + (EntryBytes * i), EntryBytes);
            BinaryPrimitives.WriteInt32LittleEndian(e, s.Kind);
            BinaryPrimitives.WriteInt32LittleEndian(e[4..], s.Flags);
            BinaryPrimitives.WriteInt64LittleEndian(e[8..], s.Offset);
            BinaryPrimitives.WriteInt64LittleEndian(e[16..], s.Length);
            BinaryPrimitives.WriteInt64LittleEndian(e[24..], s.Count);
            BinaryPrimitives.WriteInt32LittleEndian(e[32..], s.ElemWidth);
            BinaryPrimitives.WriteInt32LittleEndian(e[36..], s.Codec);
            BinaryPrimitives.WriteInt64LittleEndian(e[40..], s.Param0);
            BinaryPrimitives.WriteInt64LittleEndian(e[48..], s.Param1);
            BinaryPrimitives.WriteUInt32LittleEndian(e[56..], s.Crc);
        }
        uint crc = Crc32C.Append(Crc32C.Append(0, page.AsSpan(0, CrcOffset)), page.AsSpan(HeaderBytes, EntryBytes * sections.Count));
        BinaryPrimitives.WriteUInt32LittleEndian(page.AsSpan(CrcOffset), crc);
        if (!withMagic) page.AsSpan(0, Magic.Length).Clear();
        return page;
    }
}
