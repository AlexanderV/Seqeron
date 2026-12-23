using System.Buffers.Binary;
using System.Globalization;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Sequential reader for BCF2.2, the binary form of VCF (VCF 4.3 specification §6). BGZF, plain gzip and
/// uncompressed input are read. Each record is turned into the VCF text line that htslib 1.24
/// (<c>vcf_format</c>, i.e. <c>bcftools view</c>) writes for it and parsed by <see cref="VcfParser"/>, so
/// <see cref="Header"/> and the records equal what <see cref="VcfParser"/> gives for that text VCF.
/// For region queries use <see cref="IndexedVcfReader"/>.
/// </summary>
/// <remarks>BCF stores floats in single precision and only header-declared fields; the values are those of the
/// BCF, not of a VCF it may have been converted from. Malformed or truncated input raises
/// <see cref="InvalidDataException"/>. Not thread-safe.</remarks>
public sealed class BcfReader : IDisposable
{
    private const uint FloatMissing = 0x7F800001;
    private const uint FloatVectorEnd = 0x7F800002;
    private const int TypeNull = 0, TypeInt8 = 1, TypeInt16 = 2, TypeInt32 = 3, TypeFloat = 5, TypeChar = 7;

    private readonly Stream _stream;
    private readonly IDisposable? _owned;
    private readonly string?[] _strings;
    private readonly string?[] _contigs;
    private readonly HashSet<string> _infoFlags = new(StringComparer.Ordinal);
    private readonly string[] _sampleNames;
    private readonly bool _prefixedPhasing; // VCF 4.4+
    private byte[] _buffer = new byte[4096];

    /// <summary>Header, as <see cref="VcfParser"/> reads <see cref="HeaderText"/>.</summary>
    public VcfParser.VcfHeader Header { get; }

    /// <summary>The VCF header text stored in the file, without the BCF-only <c>IDX</c> attributes.</summary>
    public string HeaderText { get; }

    /// <summary>Contig names by BCF contig index (the CHROM code); null for unused indexes.</summary>
    public IReadOnlyList<string?> Contigs => _contigs;

    /// <summary>Opens a BCF file (BGZF, gzip or uncompressed).</summary>
    public static BcfReader Open(string filePath)
    {
        Stream file = File.OpenRead(filePath);
        try
        {
            return new BcfReader(Decompressed(file));
        }
        catch
        {
            file.Dispose();
            throw;
        }
    }

    /// <summary>Reads BCF from a stream of the <em>uncompressed</em> data (for example a <see cref="BgzfReader"/>).</summary>
    public BcfReader(Stream uncompressed, bool leaveOpen = false)
    {
        ArgumentNullException.ThrowIfNull(uncompressed);
        _stream = uncompressed;
        _owned = leaveOpen ? null : uncompressed;

        Span<byte> prefix = stackalloc byte[9];
        ReadExactly(prefix);
        if (prefix[0] != 'B' || prefix[1] != 'C' || prefix[2] != 'F')
            throw new InvalidDataException("Not a BCF file (wrong magic).");
        if (prefix[3] != 2 || prefix[4] != 2)
            throw new InvalidDataException($"Unsupported BCF version {prefix[3]}.{prefix[4]}: only BCF 2.2 is read.");

        uint textLength = BinaryPrimitives.ReadUInt32LittleEndian(prefix[5..]);
        var text = ReadBlock(textLength);
        int nul = text.IndexOf((byte)0);
        var rawHeader = Encoding.UTF8.GetString(nul < 0 ? text : text[..nul]);

        var lines = new List<string>();
        var strings = new List<string?> { "PASS" };
        var stringIds = new Dictionary<string, int>(StringComparer.Ordinal) { ["PASS"] = 0 };
        var contigs = new List<string?>();
        var contigNames = new HashSet<string>(StringComparer.Ordinal);
        bool hasPass = false;

        foreach (var rawLine in rawHeader.Split('\n'))
        {
            var line = rawLine.TrimEnd('\r');
            if (line.Length == 0)
                continue;

            int eq = line.IndexOf('=');
            var key = line.StartsWith("##", StringComparison.Ordinal) && eq > 2 ? line[2..eq] : null;
            if (key is "INFO" or "FORMAT" or "FILTER" or "contig"
                && VcfParser.ParseMetadataLine(line[(eq + 1)..]) is { } fields
                && fields.TryGetValue("ID", out var id))
            {
                int? index = null;
                if (fields.TryGetValue("IDX", out var idx))
                {
                    if (!int.TryParse(idx, NumberStyles.None, CultureInfo.InvariantCulture, out int n) || n > 1_000_000)
                        throw new InvalidDataException($"Invalid IDX in BCF header line: {line}");
                    index = n;
                    line = RemoveIdx(line);
                }

                if (key == "contig")
                {
                    if (contigNames.Add(id))
                        Assign(contigs, index ?? contigs.Count, id);
                }
                else
                {
                    hasPass |= key == "FILTER" && id == "PASS";
                    if (key == "INFO" && fields.GetValueOrDefault("Type") == "Flag")
                        _infoFlags.Add(id);
                    // INFO, FORMAT and FILTER share one dictionary; a repeated ID keeps its index.
                    if (!stringIds.ContainsKey(id))
                    {
                        int position = index ?? strings.Count;
                        Assign(strings, position, id);
                        stringIds[id] = position;
                    }
                }
            }

            lines.Add(line);
        }

        // htslib adds the implicit PASS filter right after ##fileformat.
        if (!hasPass)
            lines.Insert(Math.Min(1, lines.Count), "##FILTER=<ID=PASS,Description=\"All filters passed\">");

        _strings = [.. strings];
        _contigs = [.. contigs];
        HeaderText = string.Join('\n', lines) + "\n";
        Header = VcfParser.ParseWithHeader(HeaderText).Header;
        _sampleNames = [.. Header.SampleNames];
        _prefixedPhasing = Header.FileFormat.StartsWith("VCFv", StringComparison.Ordinal)
            && double.TryParse(Header.FileFormat.AsSpan(4), NumberStyles.AllowDecimalPoint, CultureInfo.InvariantCulture, out var v)
            && v >= 4.4;
    }

    /// <summary>The records from the current position to the end of the file.</summary>
    public IEnumerable<VcfParser.VcfRecord> ReadRecords()
    {
        while (ReadNext() is { } item)
            yield return ToRecord(item.Line);
    }

    /// <summary>The VCF text lines from the current position (what <c>bcftools view -H</c> prints).</summary>
    public IEnumerable<string> ReadVcfLines()
    {
        while (ReadNext() is { } item)
            yield return item.Line;
    }

    internal VcfParser.VcfRecord ToRecord(string line) =>
        VcfParser.ParseLine(line, _sampleNames)
        ?? throw new InvalidDataException($"BCF record is not a valid VCF record: {line}");

    // One record: its text line, contig index, 0-based start and reference length (rlen); null at the end.
    internal (string Line, int Contig, long Start, long Length)? ReadNext()
    {
        Span<byte> sizes = stackalloc byte[8];
        int read = _stream.ReadAtLeast(sizes, sizes.Length, throwOnEndOfStream: false);
        if (read == 0)
            return null;
        if (read < sizes.Length)
            throw new InvalidDataException("Truncated BCF record.");

        uint shared = BinaryPrimitives.ReadUInt32LittleEndian(sizes);
        uint individual = BinaryPrimitives.ReadUInt32LittleEndian(sizes[4..]);
        if (shared < 24 || (ulong)shared + individual > int.MaxValue / 2)
            throw new InvalidDataException("Invalid BCF record length.");

        var data = ReadBlock(shared + individual);
        int contig = BinaryPrimitives.ReadInt32LittleEndian(data);
        int position = BinaryPrimitives.ReadInt32LittleEndian(data[4..]);
        int length = BinaryPrimitives.ReadInt32LittleEndian(data[8..]);
        var line = Format(data[..(int)shared], data[(int)shared..]);
        // htslib repairs a negative rlen from the record; the REF length is its lower bound.
        return (line, contig, position, Math.Max(length, 0));
    }

    // htslib vcf_format.
    private string Format(ReadOnlySpan<byte> shared, ReadOnlySpan<byte> individual)
    {
        int contig = BinaryPrimitives.ReadInt32LittleEndian(shared);
        if (contig < 0 || contig >= _contigs.Length || _contigs[contig] is not { } chrom)
            throw new InvalidDataException($"BCF contig index {contig} is not in the header.");
        int position = BinaryPrimitives.ReadInt32LittleEndian(shared[4..]);
        uint quality = BinaryPrimitives.ReadUInt32LittleEndian(shared[12..]);
        int infoCount = BinaryPrimitives.ReadUInt16LittleEndian(shared[16..]);
        int alleleCount = BinaryPrimitives.ReadUInt16LittleEndian(shared[18..]);
        uint packed = BinaryPrimitives.ReadUInt32LittleEndian(shared[20..]);
        int sampleCount = (int)(packed & 0xffffff);
        int formatCount = (int)(packed >> 24);
        if (sampleCount != _sampleNames.Length)
            throw new InvalidDataException($"BCF record has {sampleCount} samples, the header {_sampleNames.Length}.");
        if (individual.Length == 0 || sampleCount == 0)
            formatCount = 0;

        var text = new StringBuilder();
        int offset = 24;

        text.Append(chrom).Append('\t').Append((position + 1L).ToString(CultureInfo.InvariantCulture)).Append('\t');
        AppendString(text, shared, ref offset);
        text.Append('\t');
        if (alleleCount > 0)
            AppendString(text, shared, ref offset);
        else
            text.Append('.');
        text.Append('\t');
        if (alleleCount > 1)
        {
            for (int i = 1; i < alleleCount; i++)
            {
                if (i > 1) text.Append(',');
                AppendString(text, shared, ref offset);
            }
        }
        else
        {
            text.Append('.');
        }

        text.Append('\t');
        if (quality == FloatMissing) text.Append('.');
        else AppendFloat(text, BitConverter.UInt32BitsToSingle(quality));

        text.Append('\t');
        var (filterType, filterCount) = ReadDescriptor(shared, ref offset);
        var filters = Take(shared, ref offset, filterType, filterCount);
        for (int i = 0; i < filterCount; i++)
        {
            if (i > 0) text.Append(';');
            text.Append(Key(ReadInt(filters, filterType, i)));
        }

        if (filterCount == 0) text.Append('.');

        text.Append('\t');
        for (int i = 0; i < infoCount; i++)
        {
            var key = Key(ReadTypedInt(shared, ref offset));
            var (type, count) = ReadDescriptor(shared, ref offset);
            var values = Take(shared, ref offset, type, count);
            if (i > 0) text.Append(';');
            text.Append(key);
            // A Flag may be encoded with any value (spec §6.3.3); htslib writes it without one.
            if (count == 0 || _infoFlags.Contains(key))
                continue;
            text.Append('=');
            AppendArray(text, values, type, count);
        }

        if (infoCount == 0) text.Append('.');

        if (sampleCount > 0)
            FormatSamples(text, individual, sampleCount, formatCount);
        return text.ToString();
    }

    private void FormatSamples(StringBuilder text, ReadOnlySpan<byte> individual, int sampleCount, int formatCount)
    {
        if (formatCount == 0)
        {
            for (int j = 0; j <= sampleCount; j++)
                text.Append("\t.");
            return;
        }

        var fields = new (int Type, int Count, int Offset, int Size)[formatCount];
        int offset = 0;
        int genotype = -1;
        for (int i = 0; i < formatCount; i++)
        {
            var key = Key(ReadTypedInt(individual, ref offset));
            var (type, count) = ReadDescriptor(individual, ref offset);
            long total = (long)count * TypeWidth(type) * sampleCount;
            if (total > individual.Length - offset)
                throw new InvalidDataException("BCF FORMAT field exceeds its record.");
            fields[i] = (type, count, offset, count * TypeWidth(type));
            offset += (int)total;
            text.Append(i == 0 ? '\t' : ':').Append(key);
            if (key == "GT")
                genotype = i;
        }

        for (int j = 0; j < sampleCount; j++)
        {
            text.Append('\t');
            for (int i = 0; i < formatCount; i++)
            {
                var (type, count, start, size) = fields[i];
                var values = individual.Slice(start + j * size, size);
                if (i > 0) text.Append(':');
                if (i == genotype)
                    AppendGenotype(text, values, type, count);
                else if (count == 1)
                    AppendSingle(text, values, type);
                else
                    AppendArray(text, values, type, count);
            }
        }
    }

    // htslib bcf_format_gt_v2: (allele + 1) << 1 | phased.
    private void AppendGenotype(StringBuilder text, ReadOnlySpan<byte> values, int type, int count)
    {
        if (type == TypeNull)
        {
            text.Append('.');
            return;
        }

        if (type is not (TypeInt8 or TypeInt16 or TypeInt32))
            throw new InvalidDataException("BCF GT must be an integer vector.");

        int start = text.Length;
        int first = 0, ploidy = 0;
        bool anyUnphased = false;
        for (; ploidy < count; ploidy++)
        {
            int value = ReadInt(values, type, ploidy);
            if (value == VectorEnd(type))
                break;
            if (ploidy == 0)
            {
                first = value;
            }
            else
            {
                text.Append((value & 1) != 0 ? '|' : '/');
                anyUnphased |= (value & 1) == 0;
            }

            if (value >> 1 == 0) text.Append('.');
            else text.Append(((value >> 1) - 1).ToString(CultureInfo.InvariantCulture));
        }

        if (ploidy == 0)
            text.Append('.');
        if (!_prefixedPhasing)
            return;

        // VCF 4.4 prefixed phasing, only where the implied phasing of the first allele would be wrong.
        if ((first & 1) != 0)
        {
            if ((ploidy > 1 && anyUnphased) || (ploidy <= 1 && first >> 1 == 0))
                text.Insert(start, '|');
        }
        else if ((ploidy <= 1 && first != 0) || (ploidy > 1 && !anyUnphased))
        {
            text.Insert(start, '/');
        }
    }

    // htslib bcf_fmt_array1.
    private static void AppendSingle(StringBuilder text, ReadOnlySpan<byte> values, int type)
    {
        switch (type)
        {
            case TypeChar:
                if (values[0] == 0x07) text.Append('.');
                else AppendText(text, values);
                break;
            case TypeInt8 or TypeInt16 or TypeInt32:
                int value = ReadInt(values, type, 0);
                if (value == VectorEnd(type)) break;
                if (value == Missing(type)) text.Append('.');
                else text.Append(value.ToString(CultureInfo.InvariantCulture));
                break;
            case TypeFloat:
                uint bits = BinaryPrimitives.ReadUInt32LittleEndian(values);
                if (bits == FloatVectorEnd) break;
                if (bits == FloatMissing) text.Append('.');
                else AppendFloat(text, BitConverter.UInt32BitsToSingle(bits));
                break;
            default:
                throw new InvalidDataException($"Unexpected BCF type {type}.");
        }
    }

    // htslib bcf_fmt_array.
    private static void AppendArray(StringBuilder text, ReadOnlySpan<byte> values, int type, int count)
    {
        if (count == 0)
        {
            text.Append('.');
            return;
        }

        if (type == TypeChar)
        {
            AppendText(text, values);
            return;
        }

        for (int i = 0; i < count; i++)
        {
            if (type == TypeFloat)
            {
                uint bits = BinaryPrimitives.ReadUInt32LittleEndian(values[(4 * i)..]);
                if (bits == FloatVectorEnd) break;
                if (i > 0) text.Append(',');
                if (bits == FloatMissing) text.Append('.');
                else AppendFloat(text, BitConverter.UInt32BitsToSingle(bits));
            }
            else
            {
                int value = ReadInt(values, type, i);
                if (value == VectorEnd(type)) break;
                if (i > 0) text.Append(',');
                if (value == Missing(type)) text.Append('.');
                else text.Append(value.ToString(CultureInfo.InvariantCulture));
            }
        }
    }

    // A character vector ends at its first NUL. Field and line separators cannot be part of a VCF value.
    private static void AppendText(StringBuilder text, ReadOnlySpan<byte> bytes)
    {
        int nul = bytes.IndexOf((byte)0);
        if (nul >= 0)
            bytes = bytes[..nul];
        if (bytes.IndexOfAny((byte)'\t', (byte)'\n', (byte)'\r') >= 0)
            throw new InvalidDataException("BCF string contains a tab or line break.");
        text.Append(Encoding.UTF8.GetString(bytes));
    }

    private static void AppendString(StringBuilder text, ReadOnlySpan<byte> data, ref int offset)
    {
        var (type, count) = ReadDescriptor(data, ref offset);
        if (type != TypeChar && count > 0)
            throw new InvalidDataException("BCF ID/REF/ALT must be a character vector.");
        var bytes = Take(data, ref offset, type, count);
        if (count == 0) text.Append('.');
        else AppendText(text, bytes);
    }

    private static readonly double[] DecadeBounds = [0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000, 100000];

    // htslib kputd: 6 significant digits, fixed notation in [0.0001, 999999], otherwise C "%g".
    internal static void AppendFloat(StringBuilder text, double value)
    {
        if (value == 0)
        {
            text.Append(double.IsNegative(value) ? "-0" : "0");
            return;
        }

        if (value < 0)
        {
            text.Append('-');
            value = -value;
        }

        if (double.IsNaN(value))
        {
            text.Append(double.IsNegative(value) ? "-nan" : "nan");
            return;
        }

        if (double.IsPositiveInfinity(value))
        {
            text.Append("inf");
            return;
        }

        if (value >= 0.0001 && value <= 999999)
        {
            int decimals = 9 - DecadeBounds.Count(bound => value >= bound);
            // i = rint(value * 10^decimals), printed with the decimal point put back.
            long scaled = (long)Math.Round(value * Math.Pow(10, decimals), MidpointRounding.ToEven);
            var digits = scaled.ToString(CultureInfo.InvariantCulture).PadLeft(decimals + 1, '0');
            var whole = digits[..^decimals];
            var fraction = digits[^decimals..].TrimEnd('0');
            text.Append(whole);
            if (fraction.Length > 0)
                text.Append('.').Append(fraction);
            return;
        }

        // %g: 6 significant digits.
        var scientific = value.ToString("E5", CultureInfo.InvariantCulture);
        int e = scientific.IndexOf('E');
        int exponent = int.Parse(scientific.AsSpan(e + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        if (exponent < -4 || exponent >= 6)
        {
            text.Append(scientific[..e].TrimEnd('0').TrimEnd('.'))
                .Append(exponent < 0 ? "e-" : "e+")
                .Append(Math.Abs(exponent).ToString("00", CultureInfo.InvariantCulture));
        }
        else
        {
            var fixedText = value.ToString("F" + (5 - exponent).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
            text.Append(fixedText.Contains('.') ? fixedText.TrimEnd('0').TrimEnd('.') : fixedText);
        }
    }

    private string Key(int index) =>
        index >= 0 && index < _strings.Length && _strings[index] is { } key
            ? key
            : throw new InvalidDataException($"BCF dictionary index {index} is not in the header.");

    private static int TypeWidth(int type) => type switch
    {
        TypeNull => 0,
        TypeInt8 or TypeChar => 1,
        TypeInt16 => 2,
        TypeInt32 or TypeFloat => 4,
        _ => throw new InvalidDataException($"Reserved BCF type {type}.")
    };

    private static int Missing(int type) => type switch
    {
        TypeInt8 => sbyte.MinValue,
        TypeInt16 => short.MinValue,
        _ => int.MinValue
    };

    private static int VectorEnd(int type) => Missing(type) + 1;

    private static (int Type, int Count) ReadDescriptor(ReadOnlySpan<byte> data, ref int offset)
    {
        if (offset >= data.Length)
            throw new InvalidDataException("Truncated BCF typed value.");
        int descriptor = data[offset++];
        int type = descriptor & 0x0f;
        int count = descriptor >> 4;
        _ = TypeWidth(type);
        if (count == 15)
            count = ReadTypedInt(data, ref offset);
        if (count < 0 || (type == TypeNull && count > 0))
            throw new InvalidDataException("Invalid BCF vector length.");
        return (type, count);
    }

    private static int ReadTypedInt(ReadOnlySpan<byte> data, ref int offset)
    {
        if (offset >= data.Length)
            throw new InvalidDataException("Truncated BCF typed value.");
        int descriptor = data[offset++];
        int type = descriptor & 0x0f;
        if (descriptor >> 4 != 1 || type is not (TypeInt8 or TypeInt16 or TypeInt32))
            throw new InvalidDataException("Expected a BCF typed integer.");
        return ReadInt(Take(data, ref offset, type, 1), type, 0);
    }

    private static ReadOnlySpan<byte> Take(ReadOnlySpan<byte> data, ref int offset, int type, int count)
    {
        long length = (long)count * TypeWidth(type);
        if (length > data.Length - offset)
            throw new InvalidDataException("BCF value exceeds its record.");
        var values = data.Slice(offset, (int)length);
        offset += (int)length;
        return values;
    }

    private static int ReadInt(ReadOnlySpan<byte> values, int type, int index) => type switch
    {
        TypeInt8 => (sbyte)values[index],
        TypeInt16 => BinaryPrimitives.ReadInt16LittleEndian(values[(2 * index)..]),
        TypeInt32 => BinaryPrimitives.ReadInt32LittleEndian(values[(4 * index)..]),
        _ => throw new InvalidDataException($"Expected a BCF integer, found type {type}.")
    };

    private static void Assign(List<string?> dictionary, int index, string name)
    {
        while (dictionary.Count <= index)
            dictionary.Add(null);
        if (dictionary[index] != null)
            throw new InvalidDataException($"Conflicting IDX={index} in the BCF header.");
        dictionary[index] = name;
    }

    // Removes the IDX attribute of a structured header line (outside quoted values).
    private static string RemoveIdx(string line)
    {
        bool quoted = false;
        bool escaped = false;
        for (int i = 0; i < line.Length; i++)
        {
            if (escaped) { escaped = false; continue; }
            if (quoted && line[i] == '\\') { escaped = true; continue; }
            if (line[i] == '"') { quoted = !quoted; continue; }
            if (!quoted && line[i] == ',' && string.CompareOrdinal(line, i + 1, "IDX=", 0, 4) == 0)
            {
                int end = i + 5;
                while (end < line.Length && line[end] is not (',' or '>'))
                    end++;
                return line.Remove(i, end - i);
            }
        }

        return line;
    }

    // Reads exactly length bytes into the reused buffer, growing it as data arrives (a corrupt length
    // cannot force a huge allocation).
    private ReadOnlySpan<byte> ReadBlock(uint length)
    {
        if (length > int.MaxValue / 2)
            throw new InvalidDataException("BCF block is too long.");
        int done = 0;
        while (done < length)
        {
            if (done == _buffer.Length)
                Array.Resize(ref _buffer, (int)Math.Min(length, 2L * _buffer.Length));
            int step = (int)Math.Min(length, _buffer.Length) - done;
            ReadExactly(_buffer.AsSpan(done, step));
            done += step;
        }

        return _buffer.AsSpan(0, (int)length);
    }

    private void ReadExactly(Span<byte> buffer)
    {
        if (_stream.ReadAtLeast(buffer, buffer.Length, throwOnEndOfStream: false) < buffer.Length)
            throw new InvalidDataException("Truncated BCF file.");
    }

    // The uncompressed view of a file: gzip (including BGZF) is detected by its magic bytes.
    private static Stream Decompressed(Stream file)
    {
        int first = file.ReadByte();
        int second = file.ReadByte();
        file.Position = 0;
        return first == 0x1f && second == 0x8b
            ? new GZipStream(file, CompressionMode.Decompress)
            : new BufferedStream(file);
    }

    /// <inheritdoc />
    public void Dispose() => _owned?.Dispose();
}
