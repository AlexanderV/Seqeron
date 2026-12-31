using System.Buffers.Binary;
using System.Globalization;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Writer for BAM, the binary alignment format (SAM specification, SAMv1 section 4), from SAM records or SAM text lines:
/// the BGZF stream <c>"BAM\1"</c>, header text, reference list (the <c>@SQ</c> lines) and the records with the 4-bit <c>SEQ</c>,
/// the smallest integer type of each <c>i</c> tag (as htslib <c>sam_parse1</c>), the UCSC bin of the reference span and, for more than
/// 65535 CIGAR operations, the <c>kSmN</c> placeholder with the CIGAR in a <c>CG:B:I</c> tag.
/// </summary>
/// <remarks>
/// The uncompressed content equals <c>samtools view -b -u</c> of the same SAM text (compared byte for byte in the unit tests); the
/// compressed bytes depend on the deflate implementation and level. The reference list comes from the <c>@SQ</c> lines of the header text;
/// a record naming a reference that no <c>@SQ</c> line declares raises <see cref="FormatException"/>, as samtools refuses it.
/// </remarks>
public static class BamWriter
{
    private const string SeqAlphabet = "=ACMGRSVTWYHKDBN";

    /// <summary>The BAM bytes of SAM text lines (header lines starting with <c>@</c> first, then records).</summary>
    /// <param name="lines">SAM lines without line terminators; empty lines are skipped.</param>
    /// <param name="level">The deflate level of the BGZF blocks.</param>
    /// <exception cref="FormatException">A record with fewer than 11 fields or a non-integer numeric field, an unknown reference or an invalid tag.</exception>
    public static byte[] FromSamLines(IEnumerable<string> lines, CompressionLevel level = CompressionLevel.Optimal)
    {
        using var output = new MemoryStream();
        WriteSamLines(output, lines, level);
        return output.ToArray();
    }

    /// <summary>The BAM bytes of SAM text.</summary>
    public static byte[] FromSamText(string samText, CompressionLevel level = CompressionLevel.Optimal)
    {
        ArgumentNullException.ThrowIfNull(samText);
        return FromSamLines(samText.Split('\n').Select(l => l.TrimEnd('\r')), level);
    }

    /// <summary>Writes SAM text lines as a BAM stream (see <see cref="FromSamLines"/>).</summary>
    public static void WriteSamLines(Stream output, IEnumerable<string> lines, CompressionLevel level = CompressionLevel.Optimal)
    {
        ArgumentNullException.ThrowIfNull(output);
        ArgumentNullException.ThrowIfNull(lines);
        var header = new StringBuilder();
        var records = new List<SequenceIO.SamRecord>();
        foreach (var line in lines)
        {
            if (line.Length == 0)
                continue;
            if (line[0] == '@')
                header.Append(line).Append('\n');
            else
                records.Add(ParseLine(line));
        }

        string text = header.ToString();
        Write(output, text, ReferencesOf(text), records, level);
    }

    /// <summary>Writes a decoded file again (header text, references and records as they are).</summary>
    public static void Write(Stream output, BamFile file, CompressionLevel level = CompressionLevel.Optimal)
    {
        ArgumentNullException.ThrowIfNull(file);
        Write(output, file.HeaderText, file.References, file.Records, level);
    }

    /// <summary>Writes a BAM stream.</summary>
    /// <param name="output">The destination; left open.</param>
    /// <param name="headerText">The SAM header text (lines ended by a line feed); may be empty.</param>
    /// <param name="references">The reference list that <c>refID</c> indexes (normally the <c>@SQ</c> lines of the header).</param>
    /// <param name="records">The records; positions 1-based, "*" for an unavailable name, RNEXT "=" for the same reference.</param>
    /// <param name="level">The deflate level of the BGZF blocks.</param>
    public static void Write(
        Stream output, string headerText, IReadOnlyList<BamReference> references,
        IEnumerable<SequenceIO.SamRecord> records, CompressionLevel level = CompressionLevel.Optimal)
    {
        ArgumentNullException.ThrowIfNull(output);
        ArgumentNullException.ThrowIfNull(headerText);
        ArgumentNullException.ThrowIfNull(references);
        ArgumentNullException.ThrowIfNull(records);
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < references.Count; i++)
            index.TryAdd(references[i].Name, i);

        using var bgzf = new BgzfWriter(output, level, leaveOpen: true);
        WriteHeader(bgzf, Encoding.UTF8.GetBytes(headerText), references);

        var buffer = new MemoryStream();
        foreach (var record in records)
        {
            buffer.SetLength(0);
            EncodeRecord(buffer, record, index);
            bgzf.FlushBlockIfNeeded(buffer.Length);
            bgzf.Write(buffer.GetBuffer().AsSpan(0, (int)buffer.Length));
        }
    }

    /// <summary>Writes a BAM stream from header text bytes, references and record blocks as <see cref="BamReader.ReadRaw"/> returns them.</summary>
    public static void WriteRaw(
        Stream output, ReadOnlySpan<byte> headerText, IReadOnlyList<BamReference> references, IEnumerable<byte[]> records,
        CompressionLevel level = CompressionLevel.Optimal)
    {
        ArgumentNullException.ThrowIfNull(output);
        ArgumentNullException.ThrowIfNull(references);
        ArgumentNullException.ThrowIfNull(records);
        using var bgzf = new BgzfWriter(output, level, leaveOpen: true);
        WriteHeader(bgzf, headerText, references);
        Span<byte> size = stackalloc byte[4];
        foreach (var block in records)
        {
            BinaryPrimitives.WriteInt32LittleEndian(size, block.Length);
            bgzf.FlushBlockIfNeeded(4 + block.Length);
            bgzf.Write(size);
            bgzf.Write(block);
        }
    }

    private static void WriteHeader(BgzfWriter bgzf, ReadOnlySpan<byte> headerText, IReadOnlyList<BamReference> references)
    {
        var head = new MemoryStream();
        head.Write("BAM\u0001"u8);
        WriteInt(head, headerText.Length);
        head.Write(headerText);
        WriteInt(head, references.Count);
        foreach (var reference in references)
        {
            var name = Encoding.UTF8.GetBytes(reference.Name);
            WriteInt(head, name.Length + 1);
            head.Write(name);
            head.WriteByte(0);
            WriteInt(head, reference.Length);
        }

        bgzf.Write(head.GetBuffer().AsSpan(0, (int)head.Length));
        bgzf.Flush(); // the header ends its own block, as htslib bam_hdr_write
    }

    private static List<BamReference> ReferencesOf(string headerText)
    {
        var references = new List<BamReference>();
        foreach (var line in headerText.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            if (!line.StartsWith("@SQ\t", StringComparison.Ordinal))
                continue;
            string? name = null, length = null;
            foreach (var field in line.Split('\t').Skip(1))
            {
                if (field.StartsWith("SN:", StringComparison.Ordinal)) name = field[3..];
                else if (field.StartsWith("LN:", StringComparison.Ordinal)) length = field[3..];
            }

            if (name is null || length is null || !int.TryParse(length, NumberStyles.None, CultureInfo.InvariantCulture, out int n))
                throw new FormatException($"Malformed @SQ header line (needs SN and an integer LN): '{line}'.");
            references.Add(new BamReference(name, n));
        }

        return references;
    }

    private static SequenceIO.SamRecord ParseLine(string line)
    {
        var f = line.TrimEnd('\r').Split('\t');
        if (f.Length < 11)
            throw new FormatException($"SAM record has fewer than 11 fields: '{line}'.");
        int Int(int i)
        {
            if (!int.TryParse(f[i], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int v))
                throw new FormatException($"SAM field {i + 1} is not an integer: '{line}'.");
            return v;
        }

        var tags = new List<SequenceIO.SamTag>();
        for (int i = 11; i < f.Length; i++)
        {
            var t = f[i];
            if (t.Length < 5 || t[2] != ':' || t[4] != ':')
                throw new FormatException($"Malformed SAM tag '{t}'.");
            tags.Add(new SequenceIO.SamTag(t[..2], t[3], t[5..]));
        }

        return new SequenceIO.SamRecord(f[0], Int(1), f[2], Int(3), Int(4), f[5], f[9], f[10])
        {
            MateReferenceName = f[6],
            MatePosition = Int(7),
            TemplateLength = Int(8),
            Tags = tags,
        };
    }

    private static void WriteInt(Stream s, int value)
    {
        Span<byte> b = stackalloc byte[4];
        BinaryPrimitives.WriteInt32LittleEndian(b, value);
        s.Write(b);
    }

    private static void EncodeRecord(MemoryStream s, SequenceIO.SamRecord r, Dictionary<string, int> index)
    {
        int Reference(string name, string field)
        {
            if (name == "*")
                return -1;
            return index.TryGetValue(name, out int id)
                ? id
                : throw new FormatException($"{field} '{name}' of read '{r.ReadName}' is not declared by an @SQ header line.");
        }

        int refId = Reference(r.ReferenceName, "Reference");
        int mateRefId = r.MateReferenceName == "=" ? refId : Reference(r.MateReferenceName, "Mate reference");
        if (r.MateReferenceName == "=" && refId < 0)
            throw new FormatException($"Read '{r.ReadName}' has RNEXT '=' but RNAME '*'.");
        var name = Encoding.UTF8.GetBytes(r.ReadName);
        if (name.Length is 0 or > 254)
            throw new FormatException($"Read name of {name.Length} bytes (1 to 254 allowed): '{r.ReadName}'.");

        var cigar = r.Cigar == "*" ? [] : ParseCigar(r.Cigar);
        long referenceSpan = 0;
        foreach (uint op in cigar)
            if ((op & 15) is 0 or 2 or 3 or 7 or 8)
                referenceSpan += op >> 4;
        bool seqMissing = r.Sequence == "*";
        int length = seqMissing ? 0 : r.Sequence.Length;
        if (r.Quality != "*" && r.Quality.Length != length)
            throw new FormatException($"Read '{r.ReadName}': QUAL length {r.Quality.Length} differs from SEQ length {length}.");

        int position = r.Position - 1;
        long end = referenceSpan > 0 ? position + referenceSpan : position + 1L;
        int bin = Reg2Bin(position, (int)Math.Min(end, int.MaxValue));

        bool longCigar = cigar.Length > ushort.MaxValue;
        var storedCigar = longCigar ? new[] { ((uint)length << 4) | 4u, ((uint)referenceSpan << 4) | 3u } : cigar;

        int blockSizePosition = (int)s.Length;
        WriteInt(s, 0);
        WriteInt(s, refId);
        WriteInt(s, position);
        s.WriteByte((byte)(name.Length + 1));
        s.WriteByte((byte)r.MappingQuality);
        Span<byte> two = stackalloc byte[2];
        BinaryPrimitives.WriteUInt16LittleEndian(two, (ushort)bin);
        s.Write(two);
        BinaryPrimitives.WriteUInt16LittleEndian(two, (ushort)storedCigar.Length);
        s.Write(two);
        BinaryPrimitives.WriteUInt16LittleEndian(two, (ushort)r.Flag);
        s.Write(two);
        WriteInt(s, length);
        WriteInt(s, mateRefId);
        WriteInt(s, r.MatePosition - 1);
        WriteInt(s, r.TemplateLength);
        s.Write(name);
        s.WriteByte(0);
        foreach (uint op in storedCigar)
            WriteInt(s, unchecked((int)op));

        for (int i = 0; i < length; i += 2)
        {
            int high = SeqCode(r.Sequence[i]);
            int low = i + 1 < length ? SeqCode(r.Sequence[i + 1]) : 0;
            s.WriteByte((byte)(high << 4 | low));
        }

        for (int i = 0; i < length; i++)
            s.WriteByte(r.Quality == "*" ? (byte)0xff : checked((byte)(r.Quality[i] - 33)));

        foreach (var tag in r.Tags)
            EncodeTag(s, tag);
        if (longCigar)
            EncodeTag(s, new SequenceIO.SamTag("CG", 'B', "I," + string.Join(',', cigar.Select(c => c.ToString(CultureInfo.InvariantCulture)))));

        int total = (int)s.Length - blockSizePosition - 4;
        BinaryPrimitives.WriteInt32LittleEndian(s.GetBuffer().AsSpan(blockSizePosition), total);
    }

    private static int SeqCode(char c)
    {
        int i = SeqAlphabet.IndexOf(char.ToUpperInvariant(c));
        return i < 0 ? 15 : i;
    }

    private static uint[] ParseCigar(string cigar)
    {
        var ops = new List<uint>();
        long count = 0;
        bool digits = false;
        foreach (char c in cigar)
        {
            if (c is >= '0' and <= '9')
            {
                count = count * 10 + (c - '0');
                digits = true;
                if (count > (1L << 28) - 1)
                    throw new FormatException($"CIGAR operation length too large: '{cigar}'.");
                continue;
            }

            int code = "MIDNSHP=X".IndexOf(c);
            if (!digits || code < 0)
                throw new FormatException($"Invalid CIGAR '{cigar}'.");
            ops.Add((uint)count << 4 | (uint)code);
            count = 0;
            digits = false;
        }

        return digits ? throw new FormatException($"Invalid CIGAR '{cigar}'.") : [.. ops];
    }

    // SAMv1 section 5.3 reg2bin, 0-based half-open [beg, end).
    private static int Reg2Bin(int beg, int end)
    {
        --end;
        if (beg >> 14 == end >> 14) return ((1 << 15) - 1) / 7 + (beg >> 14);
        if (beg >> 17 == end >> 17) return ((1 << 12) - 1) / 7 + (beg >> 17);
        if (beg >> 20 == end >> 20) return ((1 << 9) - 1) / 7 + (beg >> 20);
        if (beg >> 23 == end >> 23) return ((1 << 6) - 1) / 7 + (beg >> 23);
        if (beg >> 26 == end >> 26) return ((1 << 3) - 1) / 7 + (beg >> 26);
        return 0;
    }

    private static void EncodeTag(MemoryStream s, SequenceIO.SamTag tag)
    {
        var culture = CultureInfo.InvariantCulture;
        if (tag.Name.Length != 2)
            throw new FormatException($"Tag name '{tag.Name}' is not two characters.");
        s.WriteByte((byte)tag.Name[0]);
        s.WriteByte((byte)tag.Name[1]);
        switch (tag.Type)
        {
            case 'A':
                if (tag.Value.Length != 1)
                    throw new FormatException($"Tag {tag.Name}:A needs one character.");
                s.WriteByte((byte)'A');
                s.WriteByte((byte)tag.Value[0]);
                break;
            case 'i':
                WriteInteger(s, long.Parse(tag.Value, NumberStyles.AllowLeadingSign, culture));
                break;
            case 'f':
                s.WriteByte((byte)'f');
                WriteFloat(s, tag.Value);
                break;
            case 'Z':
            case 'H':
                s.WriteByte((byte)tag.Type);
                s.Write(Encoding.UTF8.GetBytes(tag.Value));
                s.WriteByte(0);
                break;
            case 'B':
                var items = tag.Value.Split(',');
                char sub = items[0].Length == 1 ? items[0][0] : throw new FormatException($"Malformed B tag {tag.Name}.");
                s.WriteByte((byte)'B');
                s.WriteByte((byte)sub);
                WriteInt(s, items.Length - 1);
                var b = new byte[4];
                foreach (var item in items.Skip(1))
                {
                    if (sub == 'f')
                    {
                        WriteFloat(s, item);
                        continue;
                    }

                    long v = long.Parse(item, NumberStyles.AllowLeadingSign, culture);
                    switch (sub)
                    {
                        case 'c' or 'C': s.WriteByte(unchecked((byte)v)); break;
                        case 's' or 'S':
                            BinaryPrimitives.WriteUInt16LittleEndian(b, unchecked((ushort)v));
                            s.Write(b.AsSpan(0, 2));
                            break;
                        case 'i' or 'I':
                            BinaryPrimitives.WriteUInt32LittleEndian(b, unchecked((uint)v));
                            s.Write(b);
                            break;
                        default: throw new FormatException($"Unknown B array subtype '{sub}'.");
                    }
                }

                break;
            default:
                throw new FormatException($"Unknown SAM tag type '{tag.Type}'.");
        }
    }

    // htslib sam_parse1: the smallest of c, C, s, S, i, I that holds the value.
    private static void WriteInteger(MemoryStream s, long v)
    {
        Span<byte> b = stackalloc byte[4];
        if (v < 0)
        {
            if (v >= sbyte.MinValue) { s.WriteByte((byte)'c'); s.WriteByte(unchecked((byte)(sbyte)v)); }
            else if (v >= short.MinValue) { s.WriteByte((byte)'s'); BinaryPrimitives.WriteInt16LittleEndian(b, (short)v); s.Write(b[..2]); }
            else if (v >= int.MinValue) { s.WriteByte((byte)'i'); BinaryPrimitives.WriteInt32LittleEndian(b, (int)v); s.Write(b); }
            else throw new FormatException($"Integer tag value {v} does not fit 32 bits.");
        }
        else if (v <= byte.MaxValue) { s.WriteByte((byte)'C'); s.WriteByte((byte)v); }
        else if (v <= ushort.MaxValue) { s.WriteByte((byte)'S'); BinaryPrimitives.WriteUInt16LittleEndian(b, (ushort)v); s.Write(b[..2]); }
        else if (v <= uint.MaxValue) { s.WriteByte((byte)'I'); BinaryPrimitives.WriteUInt32LittleEndian(b, (uint)v); s.Write(b); }
        else throw new FormatException($"Integer tag value {v} does not fit 32 bits.");
    }

    private static void WriteFloat(MemoryStream s, string text)
    {
        Span<byte> b = stackalloc byte[4];
        BinaryPrimitives.WriteSingleLittleEndian(b, float.Parse(text, NumberStyles.Float, CultureInfo.InvariantCulture));
        s.Write(b);
    }
}
