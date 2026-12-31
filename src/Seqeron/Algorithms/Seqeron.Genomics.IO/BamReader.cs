using System.Buffers.Binary;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>A reference sequence of a BAM header (<c>l_name</c>, <c>name</c>, <c>l_ref</c>).</summary>
/// <param name="Name">The reference name (<c>SN</c>).</param>
/// <param name="Length">The reference length (<c>LN</c>).</param>
public readonly record struct BamReference(string Name, int Length);

/// <summary>
/// A decoded BAM file: the header text, the binary reference list and the alignment records in file order.
/// </summary>
public sealed class BamFile
{
    internal BamFile(string headerText, IReadOnlyList<BamReference> references, IReadOnlyList<SequenceIO.SamRecord> records)
    {
        HeaderText = headerText;
        References = references;
        Records = records;
    }

    /// <summary>The header text (the SAM header lines, <c>@HD</c>, <c>@SQ</c>, ... with line breaks), as stored in the file.</summary>
    public string HeaderText { get; }

    /// <summary>The reference sequences of the binary header, in the order that <c>refID</c> indexes.</summary>
    public IReadOnlyList<BamReference> References { get; }

    /// <summary>The alignment records. Positions are 1-based as in SAM (0 = unavailable), names "*" when unavailable.</summary>
    public IReadOnlyList<SequenceIO.SamRecord> Records { get; }

    /// <summary>
    /// The header lines as <c>samtools view -h</c> prints them: the header text, followed by an <c>@SQ</c> line per binary reference
    /// when the text holds none.
    /// </summary>
    public IReadOnlyList<string> HeaderLines()
    {
        var lines = HeaderText.Split('\n', StringSplitOptions.RemoveEmptyEntries).ToList();
        if (References.Count > 0 && !lines.Any(l => l.StartsWith("@SQ\t", StringComparison.Ordinal)))
            lines.AddRange(References.Select(r => $"@SQ\tSN:{r.Name}\tLN:{r.Length.ToString(CultureInfo.InvariantCulture)}"));
        return lines;
    }

    /// <summary>The SAM text lines of the file (without line terminators), as <c>samtools view</c> (<c>-h</c> with <paramref name="includeHeader"/>) prints them.</summary>
    /// <remarks>
    /// A <c>float</c> tag is printed with six significant digits (<c>%g</c>) as htslib does; the records keep the shortest text that
    /// reads back as the same single-precision value.
    /// </remarks>
    public IReadOnlyList<string> ToSamLines(bool includeHeader = true)
    {
        var lines = new List<string>(Records.Count + 8);
        if (includeHeader)
            lines.AddRange(HeaderLines());
        foreach (var record in Records)
            lines.Add(SequenceIO.FormatSamLineUnchecked(BamReader.ForSamText(record)));
        return lines;
    }

    /// <summary>The text of <see cref="ToSamLines"/>, each line ended by a line feed.</summary>
    public string ToSamText(bool includeHeader = true)
    {
        var sb = new StringBuilder();
        foreach (var line in ToSamLines(includeHeader))
            sb.Append(line).Append('\n');
        return sb.ToString();
    }
}

/// <summary>
/// Reader for BAM, the binary alignment format (SAM specification, SAMv1 section 4): the BGZF-compressed stream <c>"BAM\1"</c>,
/// <c>l_text</c> / <c>text</c>, the reference list and the alignment records (<c>refID</c>, <c>pos</c>, <c>MAPQ</c>, <c>flag</c>, the
/// packed CIGAR, the 4-bit <c>SEQ</c>, <c>QUAL</c>, the mate fields and the auxiliary fields of types <c>A c C s S i I f Z H B</c>).
/// </summary>
/// <remarks>
/// A record of more than 65535 CIGAR operations (stored as <c>kSmN</c> with the CIGAR in a <c>CG:B:I</c> tag, section 4.2.2) is
/// restored to its CIGAR and the <c>CG</c> tag dropped, as htslib does. Integer tags of every width read as SAM type <c>i</c>.
/// Malformed, truncated or non-BAM input raises <see cref="InvalidDataException"/>. The decoded content equals <c>samtools view</c>
/// (checked on generated BAMs, see the unit tests).
/// </remarks>
public static class BamReader
{
    private const string SeqAlphabet = "=ACMGRSVTWYHKDBN";

    /// <summary>Reads a BAM file.</summary>
    /// <exception cref="InvalidDataException">The file is not BGZF-compressed BAM or is truncated or malformed.</exception>
    public static BamFile ReadFile(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        using var stream = File.OpenRead(path);
        return Read(stream);
    }

    /// <summary>Reads a BAM file held in memory.</summary>
    public static BamFile Read(byte[] data)
    {
        ArgumentNullException.ThrowIfNull(data);
        return Read(new MemoryStream(data, writable: false));
    }

    /// <summary>Reads a BAM stream from its current position to the end.</summary>
    public static BamFile Read(Stream stream)
    {
        var raw = ReadRaw(stream);
        string text = Encoding.UTF8.GetString(raw.HeaderText).TrimEnd('\0');
        var references = raw.References.ToList();
        return new BamFile(text, references, raw.Records.Select(block => DecodeRecord(block, references)).ToList());
    }

    /// <summary>
    /// Reads a BAM stream without decoding the records: the header text bytes, the reference list and every record block
    /// (the <c>block_size</c> bytes after the size word), for tools that must keep the stored field and tag types.
    /// </summary>
    /// <exception cref="InvalidDataException">The stream is not BGZF-compressed BAM or is truncated or malformed.</exception>
    public static (byte[] HeaderText, IReadOnlyList<BamReference> References, IReadOnlyList<byte[]> Records) ReadRaw(Stream stream)
    {
        ArgumentNullException.ThrowIfNull(stream);
        using var bgzf = new BgzfReader(stream, leaveOpen: true);
        var magic = Exact(bgzf, 4);
        if (!magic.AsSpan().SequenceEqual("BAM\u0001"u8))
            throw new InvalidDataException("Not a BAM file (missing the BAM\\1 magic).");
        int headerLength = Int32(bgzf);
        if (headerLength < 0)
            throw new InvalidDataException("Malformed BAM header (negative l_text).");
        byte[] text = Exact(bgzf, headerLength);
        int referenceCount = Int32(bgzf);
        if (referenceCount < 0)
            throw new InvalidDataException("Malformed BAM header (negative n_ref).");
        var references = new List<BamReference>(Math.Min(referenceCount, 1 << 16));
        for (int i = 0; i < referenceCount; i++)
        {
            int nameLength = Int32(bgzf);
            if (nameLength < 1)
                throw new InvalidDataException("Malformed BAM header (reference name length < 1).");
            var name = Exact(bgzf, nameLength);
            references.Add(new BamReference(Encoding.UTF8.GetString(name, 0, nameLength - 1), Int32(bgzf)));
        }

        var records = new List<byte[]>();
        Span<byte> size = stackalloc byte[4];
        while (true)
        {
            int got = bgzf.ReadAtLeast(size, 4, throwOnEndOfStream: false);
            if (got == 0)
                break;
            if (got != 4)
                throw new InvalidDataException("Truncated BAM file (partial record size).");
            int blockSize = BinaryPrimitives.ReadInt32LittleEndian(size);
            if (blockSize < 32)
                throw new InvalidDataException("Malformed BAM record (block_size < 32).");
            records.Add(Exact(bgzf, blockSize));
        }

        return (text, references, records);
    }

    private static byte[] Exact(Stream stream, int count)
    {
        var bytes = new byte[count];
        if (stream.ReadAtLeast(bytes, count, throwOnEndOfStream: false) != count)
            throw new InvalidDataException("Truncated BAM file.");
        return bytes;
    }

    private static int Int32(Stream stream) => BinaryPrimitives.ReadInt32LittleEndian(Exact(stream, 4));

    private static string ReferenceName(int id, List<BamReference> references)
    {
        if (id == -1)
            return "*";
        if (id < 0 || id >= references.Count)
            throw new InvalidDataException($"Malformed BAM record (reference id {id} outside the {references.Count} references).");
        return references[id].Name;
    }

    private static SequenceIO.SamRecord DecodeRecord(byte[] block, List<BamReference> references)
    {
        var data = block.AsSpan();
        int refId = BinaryPrimitives.ReadInt32LittleEndian(data);
        int pos = BinaryPrimitives.ReadInt32LittleEndian(data[4..]);
        int nameLength = block[8];
        int mapq = block[9];
        int cigarCount = BinaryPrimitives.ReadUInt16LittleEndian(data[12..]);
        int flag = BinaryPrimitives.ReadUInt16LittleEndian(data[14..]);
        int length = BinaryPrimitives.ReadInt32LittleEndian(data[16..]);
        int mateRefId = BinaryPrimitives.ReadInt32LittleEndian(data[20..]);
        int matePos = BinaryPrimitives.ReadInt32LittleEndian(data[24..]);
        int templateLength = BinaryPrimitives.ReadInt32LittleEndian(data[28..]);
        if (length < 0 || nameLength < 1)
            throw new InvalidDataException("Malformed BAM record (negative l_seq or empty read name).");
        long cigarAt = 32L + nameLength;
        long seqAt = cigarAt + 4L * cigarCount;
        long qualAt = seqAt + (length + 1L) / 2;
        long auxAt = qualAt + length;
        if (auxAt > block.Length)
            throw new InvalidDataException("Malformed BAM record (fields exceed block_size).");

        string name = Encoding.UTF8.GetString(block, 32, nameLength - 1);
        var cigar = new StringBuilder();
        var cigarOperations = new uint[cigarCount];
        for (int i = 0; i < cigarCount; i++)
            cigarOperations[i] = BinaryPrimitives.ReadUInt32LittleEndian(data[(int)(cigarAt + 4L * i)..]);

        var tags = DecodeTags(block, (int)auxAt);
        if (cigarCount == 2 && length > 0
            && cigarOperations[0] == ((uint)length << 4 | 4) && (cigarOperations[1] & 15) == 3
            && TryTakeLongCigar(tags, out var longCigar))
            cigarOperations = longCigar;

        foreach (uint operation in cigarOperations)
        {
            uint code = operation & 15;
            if (code > 8)
                throw new InvalidDataException($"Malformed BAM record (CIGAR operation code {code}).");
            cigar.Append(operation >> 4).Append("MIDNSHP=X"[(int)code]);
        }

        var sequence = new char[length];
        for (int i = 0; i < length; i++)
            sequence[i] = SeqAlphabet[(block[seqAt + i / 2] >> ((~i & 1) * 4)) & 15];
        var quality = new char[length];
        bool qualityMissing = length > 0 && block[qualAt] == 0xff;
        for (int i = 0; i < length; i++)
            quality[i] = (char)Math.Min(block[qualAt + i] + 33, 255);

        string mateName = mateRefId == refId && refId != -1 ? "=" : ReferenceName(mateRefId, references);
        return new SequenceIO.SamRecord(
            name, flag, ReferenceName(refId, references), pos + 1, mapq,
            cigarCount == 0 ? "*" : cigar.ToString(),
            length == 0 ? "*" : new string(sequence),
            length == 0 || qualityMissing ? "*" : new string(quality))
        {
            MateReferenceName = mateName,
            MatePosition = matePos + 1,
            TemplateLength = templateLength,
            Tags = tags,
        };
    }

    // Section 4.2.2: the CIGAR of more than 65535 operations is in the CG:B:I tag; the BAM field holds <l_seq>S<ref_len>N.
    private static bool TryTakeLongCigar(List<SequenceIO.SamTag> tags, out uint[] cigar)
    {
        cigar = [];
        int index = tags.FindIndex(t => t.Name == "CG" && t.Type == 'B' && t.Value.StartsWith("I", StringComparison.Ordinal));
        if (index < 0)
            return false;
        cigar = tags[index].Value.Split(',').Skip(1).Select(v => uint.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        tags.RemoveAt(index);
        return true;
    }

    private static List<SequenceIO.SamTag> DecodeTags(byte[] block, int at)
    {
        var tags = new List<SequenceIO.SamTag>();
        var culture = CultureInfo.InvariantCulture;
        while (at < block.Length)
        {
            if (at + 3 > block.Length)
                throw new InvalidDataException("Malformed BAM record (truncated auxiliary field).");
            string tag = new([(char)block[at], (char)block[at + 1]]);
            char type = (char)block[at + 2];
            at += 3;
            switch (type)
            {
                case 'A':
                    tags.Add(new(tag, 'A', ((char)Take(block, ref at, 1)[0]).ToString()));
                    break;
                case 'c' or 'C' or 's' or 'S' or 'i' or 'I':
                    tags.Add(new(tag, 'i', Integer(type, Take(block, ref at, Width(type))).ToString(culture)));
                    break;
                case 'f':
                    tags.Add(new(tag, 'f', Float(Take(block, ref at, 4)).ToString("R", culture)));
                    break;
                case 'Z' or 'H':
                    int end = Array.IndexOf(block, (byte)0, at);
                    if (end < 0)
                        throw new InvalidDataException("Malformed BAM record (unterminated string tag).");
                    string value = Encoding.ASCII.GetString(block, at, end - at);
                    at = end + 1;
                    tags.Add(new(tag, type, value));
                    break;
                case 'B':
                    char sub = (char)Take(block, ref at, 1)[0];
                    if ("cCsSiIf".IndexOf(sub) < 0)
                        throw new InvalidDataException($"Malformed BAM record (array subtype '{sub}').");
                    int count = BinaryPrimitives.ReadInt32LittleEndian(Take(block, ref at, 4));
                    if (count < 0 || (long)count * Width(sub) > block.Length - at)
                        throw new InvalidDataException("Malformed BAM record (array length).");
                    var sb = new StringBuilder().Append(sub);
                    for (int i = 0; i < count; i++)
                    {
                        var bytes = Take(block, ref at, Width(sub));
                        sb.Append(',').Append(sub == 'f' ? Float(bytes).ToString("R", culture) : Integer(sub, bytes).ToString(culture));
                    }

                    tags.Add(new(tag, 'B', sb.ToString()));
                    break;
                default:
                    throw new InvalidDataException($"Malformed BAM record (auxiliary type '{type}').");
            }
        }

        return tags;
    }

    private static int Width(char type) => type switch { 'c' or 'C' => 1, 's' or 'S' => 2, _ => 4 };

    private static ReadOnlySpan<byte> Take(byte[] block, ref int at, int count)
    {
        if (at + count > block.Length)
            throw new InvalidDataException("Malformed BAM record (truncated auxiliary field).");
        var span = block.AsSpan(at, count);
        at += count;
        return span;
    }

    private static long Integer(char type, ReadOnlySpan<byte> bytes) => type switch
    {
        'c' => (sbyte)bytes[0],
        'C' => bytes[0],
        's' => BinaryPrimitives.ReadInt16LittleEndian(bytes),
        'S' => BinaryPrimitives.ReadUInt16LittleEndian(bytes),
        'i' => BinaryPrimitives.ReadInt32LittleEndian(bytes),
        _ => BinaryPrimitives.ReadUInt32LittleEndian(bytes),
    };

    private static float Float(ReadOnlySpan<byte> bytes) => BinaryPrimitives.ReadSingleLittleEndian(bytes);

    // The record with its float tags printed as htslib does (%g of the value as double).
    internal static SequenceIO.SamRecord ForSamText(SequenceIO.SamRecord record)
    {
        if (!record.Tags.Any(t => t.Type == 'f' || (t.Type == 'B' && t.Value.StartsWith("f", StringComparison.Ordinal))))
            return record;
        return record with
        {
            Tags = record.Tags.Select(t => t.Type switch
            {
                'f' => t with { Value = PercentG(float.Parse(t.Value, CultureInfo.InvariantCulture)) },
                'B' when t.Value.StartsWith('f') => t with
                {
                    Value = string.Join(',', t.Value.Split(',').Select((v, i) => i == 0 ? v : PercentG(float.Parse(v, CultureInfo.InvariantCulture)))),
                },
                _ => t,
            }).ToList(),
        };
    }

    // C printf("%g", (double)value): six significant digits, trailing zeros removed, exponent form below 1e-4 and from 1e6.
    internal static string PercentG(float value)
    {
        if (float.IsNaN(value))
            return "nan";
        if (float.IsInfinity(value))
            return value > 0 ? "inf" : "-inf";
        return ((double)value).ToString("G6", CultureInfo.InvariantCulture).Replace('E', 'e');
    }
}
