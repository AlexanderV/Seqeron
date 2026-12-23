using System.Buffers.Binary;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Writer for BCF2.2, the binary form of VCF (VCF 4.3 specification §6). Each record is formatted as the VCF
/// line <see cref="VcfParser.WriteToStream"/> writes and encoded as htslib 1.24 <c>vcf_parse</c> encodes that
/// line (dictionary indexes, smallest integer types, vector padding, <c>rlen</c>), so the output equals what
/// <c>bcftools view -Ob</c> writes for the same VCF. Index the file with
/// <see cref="TabixIndexWriter.BuildBcf"/>.
/// </summary>
/// <remarks>As htslib, the writer needs every contig, FILTER, INFO and FORMAT identifier declared in the header
/// and refuses a record that uses an undeclared one. Not thread-safe.</remarks>
public sealed class BcfWriter : IDisposable
{
    private const uint FloatMissing = 0x7F800001;
    private const uint FloatVectorEnd = 0x7F800002;
    private const int Int32Missing = int.MinValue;
    private const int Int32VectorEnd = int.MinValue + 1;
    private const int TypeInt8 = 1, TypeInt16 = 2, TypeInt32 = 3, TypeFloat = 5, TypeChar = 7;
    private const int MaxVectorLength = 1 << 28;

    private enum ValueType { Flag, Integer, Float, String }

    private readonly Stream _stream;
    private readonly bool _leaveOpen;
    private readonly string[] _sampleNames;
    private readonly bool _prefixedPhasing; // VCF 4.4+
    private readonly Dictionary<string, int> _ids = new(StringComparer.Ordinal);
    private readonly Dictionary<string, int> _contigs = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ValueType> _infoTypes = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ValueType> _formatTypes = new(StringComparer.Ordinal);
    private readonly HashSet<string> _valueKeys = new(StringComparer.Ordinal);
    private readonly MemoryStream _shared = new();
    private readonly MemoryStream _individual = new();
    private bool _closed;

    /// <summary>
    /// Creates a BCF file, BGZF-compressed (<c>-Ob</c>) or uncompressed (<c>-Ou</c>).
    /// </summary>
    public static BcfWriter Create(string filePath, VcfParser.VcfHeader header,
        IReadOnlyList<string>? sampleNames = null, bool compressed = true)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        var prepared = Prepare(header, sampleNames);
        Stream stream = compressed ? BgzfWriter.Create(filePath) : File.Create(filePath);
        try
        {
            return new BcfWriter(stream, prepared, leaveOpen: false);
        }
        catch
        {
            stream.Dispose();
            throw;
        }
    }

    /// <summary>Writes a whole BCF file.</summary>
    public static void WriteToFile(string filePath, IEnumerable<VcfParser.VcfRecord> records,
        VcfParser.VcfHeader header, IReadOnlyList<string>? sampleNames = null, bool compressed = true)
    {
        ArgumentNullException.ThrowIfNull(records);
        OutputFile.Write(filePath, file =>
        {
            Stream stream = compressed ? new BgzfWriter(file, leaveOpen: true) : file;
            using var writer = new BcfWriter(stream, header, sampleNames, leaveOpen: !compressed);
            foreach (var record in records)
                writer.Write(record);
        });
    }

    /// <summary>
    /// Writes the BCF header to <paramref name="output"/>, which receives the uncompressed BCF bytes (pass a
    /// <see cref="BgzfWriter"/> for a compressed file).
    /// </summary>
    public BcfWriter(Stream output, VcfParser.VcfHeader header, IReadOnlyList<string>? sampleNames = null, bool leaveOpen = false)
        : this(output, Prepare(header, sampleNames), leaveOpen)
    {
    }

    private readonly record struct Prepared(VcfParser.VcfHeader Header, string[] SampleNames);

    private static Prepared Prepare(VcfParser.VcfHeader header, IReadOnlyList<string>? sampleNames) =>
        new(header, [.. sampleNames ?? header.SampleNames ?? []]);

    private BcfWriter(Stream output, Prepared prepared, bool leaveOpen)
    {
        ArgumentNullException.ThrowIfNull(output);
        if (!output.CanWrite)
            throw new ArgumentException("The BCF output stream must be writable.", nameof(output));
        _stream = output;
        _leaveOpen = leaveOpen;
        _sampleNames = prepared.SampleNames;
        var header = prepared.Header;
        foreach (var info in header.InfoFields ?? [])
        {
            if (info.Type != "Flag")
                _valueKeys.Add(info.Id);
        }

        var text = BuildHeader(header);
        var version = header.FileFormat ?? "VCFv4.3";
        _prefixedPhasing = version.StartsWith("VCFv", StringComparison.Ordinal)
            && double.TryParse(version.AsSpan(4), NumberStyles.AllowDecimalPoint, CultureInfo.InvariantCulture, out var v)
            && v >= 4.4;

        var bytes = Encoding.UTF8.GetBytes(text);
        Span<byte> prefix = [(byte)'B', (byte)'C', (byte)'F', 2, 2, 0, 0, 0, 0];
        BinaryPrimitives.WriteUInt32LittleEndian(prefix[5..], (uint)(bytes.Length + 1));
        _stream.Write(prefix);
        _stream.Write(bytes);
        _stream.WriteByte(0);
        // bcf_hdr_write ends the BGZF block after the header.
        if (_stream is BgzfWriter bgzf)
            bgzf.Flush();
    }

    // The header text of a BCF file as htslib writes it: the VCF header with PASS first and IDX attributes.
    private string BuildHeader(VcfParser.VcfHeader header)
    {
        var vcf = new StringWriter { NewLine = "\n" };
        VcfParser.WriteToStream(vcf, [], header, _sampleNames);
        var lines = vcf.ToString().Split('\n', StringSplitOptions.RemoveEmptyEntries).ToList();
        lines.Insert(1, "##FILTER=<ID=PASS,Description=\"All filters passed\">");

        var result = new StringBuilder();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        int nextId = 0, nextContig = 0;
        var usedIds = new HashSet<int>();
        var usedContigs = new HashSet<int>();
        foreach (var rawLine in lines)
        {
            var line = rawLine.TrimEnd('\r');
            if (!line.StartsWith("##", StringComparison.Ordinal))
            {
                result.Append(line).Append('\n');
                continue;
            }

            if (line.Contains('\0'))
                throw new InvalidDataException("A header line contains a NUL character.");
            int eq = line.IndexOf('=');
            var key = eq > 2 ? line[2..eq] : null;
            var fields = key != null ? VcfParser.ParseMetadataLine(line[(eq + 1)..]) : null;
            if (fields == null || !fields.TryGetValue("ID", out var id))
            {
                if (seen.Add(line))
                    result.Append(line).Append('\n');
                continue;
            }

            int? given = null;
            if (fields.TryGetValue("IDX", out var idx))
            {
                if (!int.TryParse(idx, NumberStyles.None, CultureInfo.InvariantCulture, out int n) || n > 1_000_000)
                    throw new InvalidDataException($"Invalid IDX in header line: {line}");
                given = n;
            }

            if (key is "INFO" or "FORMAT" or "FILTER")
            {
                if (!seen.Add(key + "\u0001" + id))
                    continue;
                if (key != "FILTER")
                {
                    var type = fields.GetValueOrDefault("Type") switch
                    {
                        "Integer" => ValueType.Integer,
                        "Float" => ValueType.Float,
                        "Flag" => ValueType.Flag,
                        _ => ValueType.String
                    };
                    (key == "INFO" ? _infoTypes : _formatTypes).Add(id, type);
                }

                if (!_ids.TryGetValue(id, out int index))
                {
                    index = given ?? nextId;
                    if (!usedIds.Add(index))
                        throw new InvalidDataException($"Conflicting IDX={index} in the header.");
                    nextId = Math.Max(nextId, index + 1);
                    _ids.Add(id, index);
                }

                Append(result, line, given, index);
            }
            else if (key == "contig")
            {
                if (_contigs.ContainsKey(id))
                    continue;
                int index = given ?? nextContig;
                if (!usedContigs.Add(index))
                    throw new InvalidDataException($"Conflicting IDX={index} in the header.");
                nextContig = Math.Max(nextContig, index + 1);
                _contigs.Add(id, index);
                Append(result, line, given, index);
            }
            else if (seen.Add(key + "\u0001" + id))
            {
                result.Append(line).Append('\n');
            }
        }

        return result.ToString();

        static void Append(StringBuilder text, string line, int? given, int index)
        {
            if (given != null)
                text.Append(line);
            else
                text.Append(line, 0, line.LastIndexOf('>')).Append(",IDX=")
                    .Append(index.ToString(CultureInfo.InvariantCulture)).Append('>');
            text.Append('\n');
        }
    }

    /// <summary>Writes one record.</summary>
    public void Write(VcfParser.VcfRecord record)
    {
        if (record.Ref is null || record.Alt is null || record.Filter is null || record.Info is null)
            throw new ArgumentException("REF, ALT, FILTER and INFO of a record must not be null.", nameof(record));
        var line = VcfParser.FormatRecord(record, _sampleNames, _valueKeys);
        if (line.AsSpan().Count('\t') != (_sampleNames.Length > 0 ? 8 + _sampleNames.Length : 7)
            || line.AsSpan().IndexOfAny('\n', '\r', '\0') >= 0)
            throw new InvalidDataException("A record field contains a tab or line break.");
        WriteVcfLine(line);
    }

    /// <summary>Writes one record given as a VCF data line, without converting it to a record first.</summary>
    public void WriteVcfLine(string line)
    {
        ArgumentNullException.ThrowIfNull(line);
        ObjectDisposedException.ThrowIf(_closed, this);
        var columns = line.TrimEnd('\n').TrimEnd('\r').Split('\t');
        if (columns.Length < 8)
            throw new InvalidDataException($"A VCF data line needs at least 8 columns: {line}");

        _shared.SetLength(0);
        _individual.SetLength(0);

        if (!_contigs.TryGetValue(columns[0], out int contig))
            throw new InvalidDataException($"Contig '{columns[0]}' is not declared in the header (##contig).");
        if (!long.TryParse(columns[1], NumberStyles.None, CultureInfo.InvariantCulture, out long pos) || pos > int.MaxValue)
            throw new InvalidDataException($"POS '{columns[1]}' cannot be stored in BCF.");
        int position = (int)(pos - 1);

        WriteString(_shared, columns[2] == "." ? "" : columns[2]);
        var alleles = new List<string> { columns[3] };
        if (columns[4] != ".")
            alleles.AddRange(columns[4].Split(','));
        if (alleles.Count > ushort.MaxValue)
            throw new InvalidDataException("Too many ALT alleles for BCF.");
        foreach (var allele in alleles)
            WriteString(_shared, allele);

        uint quality = columns[5] == "." ? FloatMissing : FloatBits(ParsePrefix(columns[5], 0).Value);
        WriteFilters(columns[6]);

        var lengths = new RecordLength { ReferenceLength = Encoding.UTF8.GetByteCount(columns[3]) };
        foreach (var allele in alleles.Skip(1))
        {
            lengths.SpansReference.Add(VcfParser.SpansReference(allele));
            lengths.ReferenceBlock |= allele is "<*>" or "<NON_REF>";
        }

        int infoCount = columns[7] == "." ? 0 : WriteInfo(columns[7], lengths);

        int sampleCount = 0, formatCount = 0;
        if (_sampleNames.Length > 0)
        {
            if (columns.Length < 9)
                throw new InvalidDataException($"The record has no FORMAT column, the header {_sampleNames.Length} samples.");
            sampleCount = _sampleNames.Length;
            if (columns[8] != ".")
                formatCount = WriteSamples(columns, lengths);
        }

        Span<byte> fixedPart = stackalloc byte[32];
        BinaryPrimitives.WriteUInt32LittleEndian(fixedPart, checked((uint)(_shared.Length + 24)));
        BinaryPrimitives.WriteUInt32LittleEndian(fixedPart[4..], checked((uint)_individual.Length));
        BinaryPrimitives.WriteInt32LittleEndian(fixedPart[8..], contig);
        BinaryPrimitives.WriteInt32LittleEndian(fixedPart[12..], position);
        BinaryPrimitives.WriteInt32LittleEndian(fixedPart[16..], (int)Math.Min(lengths.Compute(position), int.MaxValue));
        BinaryPrimitives.WriteUInt32LittleEndian(fixedPart[20..], quality);
        BinaryPrimitives.WriteUInt16LittleEndian(fixedPart[24..], (ushort)infoCount);
        BinaryPrimitives.WriteUInt16LittleEndian(fixedPart[26..], (ushort)alleles.Count);
        BinaryPrimitives.WriteUInt32LittleEndian(fixedPart[28..], (uint)formatCount << 24 | (uint)sampleCount);
        _stream.Write(fixedPart);
        _stream.Write(_shared.GetBuffer(), 0, (int)_shared.Length);
        _stream.Write(_individual.GetBuffer(), 0, (int)_individual.Length);
    }

    private void WriteFilters(string column)
    {
        if (column == ".")
        {
            _shared.WriteByte(0);
            return;
        }

        if (column.EndsWith(';'))
            column = column[..^1];
        var names = column.Split(';');
        var values = new int[names.Length];
        for (int i = 0; i < names.Length; i++)
        {
            if (!_ids.TryGetValue(names[i], out values[i]))
                throw new InvalidDataException($"FILTER '{names[i]}' is not declared in the header.");
        }

        WriteIntVector(_shared, values, values.Length);
    }

    // htslib vcf_parse_info; returns n_info and collects END / SVLEN for rlen.
    private int WriteInfo(string column, RecordLength lengths)
    {
        int count = 0;
        foreach (var entry in column.Split(';'))
        {
            if (entry.Length == 0)
                continue;
            int eq = entry.IndexOf('=');
            var key = eq < 0 ? entry : entry[..eq];
            var value = eq < 0 ? null : entry[(eq + 1)..];
            if (!_infoTypes.TryGetValue(key, out var type))
                throw new InvalidDataException($"INFO '{key}' is not declared in the header.");
            if (++count > ushort.MaxValue)
                throw new InvalidDataException("Too many INFO entries for BCF.");
            WriteInt(_shared, _ids[key]);

            if (value == null)
            {
                _shared.WriteByte(0);
            }
            else if (type is ValueType.Flag or ValueType.String)
            {
                WriteString(_shared, value);
            }
            else if (type == ValueType.Integer)
            {
                var values = value.Split(',').Select(ParseInteger).ToArray();
                if (values.Length == 1)
                    WriteInt(_shared, values[0]);
                else
                    WriteIntVector(_shared, values, values.Length);
                if (key == "END")
                    lengths.End = values.Length == 1 && values[0] != Int32Missing ? values[0] : 0;
                else if (key == "SVLEN")
                    lengths.SvLengths = values;
            }
            else
            {
                var values = value.Split(',');
                WriteSize(_shared, values.Length, TypeFloat);
                foreach (var item in values)
                {
                    var (number, length) = ParsePrefix(item, 0);
                    WriteUInt32(_shared, length == 0 ? FloatMissing : FloatBits(number));
                }

                if (key == "SVLEN")
                    lengths.SvLengths = null; // htslib uses integer SVLEN only
            }
        }

        return count;
    }

    private sealed class Field
    {
        public required string Name;
        public int Id;
        public ValueType Type;
        public bool IsGenotype;
        public int MaxValues;
        public int MaxBytes;
        public int MaxPloidy;
        public int Width; // values (numbers) or bytes (strings) per sample
        public int[]? Integers;
        public uint[]? Floats;
        public byte[]? Bytes;
    }

    // htslib vcf_parse_format: measure every field over the samples, then fill fixed-width arrays.
    private int WriteSamples(string[] columns, RecordLength lengths)
    {
        int samples = _sampleNames.Length;
        if (columns.Length < 9 + samples)
            throw new InvalidDataException($"The record has {columns.Length - 9} sample columns, the header {samples}.");

        var names = columns[8].Split(':', StringSplitOptions.RemoveEmptyEntries);
        if (names.Length > 255)
            throw new InvalidDataException("Too many FORMAT fields for BCF.");
        var fields = new Field[names.Length];
        for (int j = 0; j < names.Length; j++)
        {
            var name = names[j];
            if (!_formatTypes.TryGetValue(name, out var type))
                throw new InvalidDataException($"FORMAT '{name}' is not declared in the header.");
            if (Array.IndexOf(names, name) != j)
                throw new InvalidDataException($"Duplicate FORMAT tag '{name}'.");
            if (type == ValueType.Flag)
                throw new InvalidDataException($"FORMAT '{name}' has Type=Flag, which BCF cannot store.");
            fields[j] = new Field { Name = name, Id = _ids[name], Type = type, IsGenotype = name == "GT" };
        }

        var values = new string[samples][];
        for (int m = 0; m < samples; m++)
        {
            values[m] = columns[9 + m].Split(':');
            if (values[m].Length > fields.Length)
                throw new InvalidDataException($"Sample '{_sampleNames[m]}' has more values than FORMAT fields.");
            for (int j = 0; j < values[m].Length; j++)
            {
                var text = values[m][j];
                var field = fields[j];
                field.MaxValues = Math.Max(field.MaxValues, text.AsSpan().Count(',') + 1);
                // htslib counts the preceding ':' into the length of every field but the first.
                field.MaxBytes = Math.Max(field.MaxBytes, Encoding.UTF8.GetByteCount(text) + (j > 0 ? 1 : 0));
                if (field.IsGenotype)
                    field.MaxPloidy = Math.Max(field.MaxPloidy, text.AsSpan().Count('|') + text.AsSpan().Count('/') + 1);
            }
        }

        long total = 0;
        foreach (var field in fields)
        {
            int count = Math.Max(field.MaxValues, 1);
            if (field.Type != ValueType.String)
                field.Width = count;
            else
                field.Width = field.IsGenotype ? field.MaxPloidy : field.MaxBytes;
            total += (long)field.Width * samples;
            if (total > MaxVectorLength)
                throw new InvalidDataException("The FORMAT fields of the record are too large.");
            if (field.Type == ValueType.Float)
                field.Floats = new uint[field.Width * samples];
            else if (field.Type == ValueType.Integer || field.IsGenotype)
                field.Integers = new int[field.Width * samples];
            else
                field.Bytes = new byte[field.Width * samples];
        }

        for (int m = 0; m < samples; m++)
        {
            for (int j = 0; j < fields.Length; j++)
            {
                var field = fields[j];
                string? text = j < values[m].Length ? values[m][j] : null;
                int at = m * field.Width;
                if (field.Floats != null)
                    FillFloats(field.Floats.AsSpan(at, field.Width), text, field.Name);
                else if (field.Integers != null)
                {
                    if (field.IsGenotype && field.Type == ValueType.String)
                        FillGenotype(field.Integers.AsSpan(at, field.Width), text);
                    else
                        FillIntegers(field.Integers.AsSpan(at, field.Width), text, field.Name);
                }
                else if (field.Width > 0)
                {
                    Encoding.UTF8.GetBytes(text ?? ".", field.Bytes.AsSpan(at, field.Width));
                }
            }
        }

        foreach (var field in fields)
        {
            WriteInt(_individual, field.Id);
            if (field.Floats != null)
            {
                WriteSize(_individual, field.Width, TypeFloat);
                foreach (var bits in field.Floats)
                    WriteUInt32(_individual, bits);
            }
            else if (field.Integers != null)
            {
                WriteIntVector(_individual, field.Integers, field.Width);
                if (field.Name == "LEN")
                    lengths.FormatLength = Math.Max(0, field.Integers.DefaultIfEmpty(0).Max());
            }
            else
            {
                WriteSize(_individual, field.Width, TypeChar);
                _individual.Write(field.Bytes);
            }
        }

        return fields.Length;
    }

    // htslib GT parsing: (allele + 1) << 1 | phased, '.' = 0 | phased, padded with vector-end.
    private void FillGenotype(Span<int> values, string? text)
    {
        if (text == null)
        {
            if (values.Length > 0)
            {
                values.Fill(Int32VectorEnd);
                values[0] = Int32Missing;
            }

            return;
        }

        int t = 0, count = 0, phased = 0;
        bool prefixed = false, anyUnphased = false, unknownFirst = false;
        if (_prefixedPhasing && t < text.Length && text[t] is '|' or '/')
        {
            phased = text[t++] == '|' ? 1 : 0;
            prefixed = true;
        }

        bool more = true;
        while (more)
        {
            int ploidy = count + 1;
            if (t < text.Length && text[t] == '.')
            {
                t++;
                unknownFirst |= count == 0;
                values[count++] = phased;
            }
            else
            {
                long allele = 0;
                int digits = 0;
                for (; t < text.Length && char.IsAsciiDigit(text[t]); t++, digits++)
                {
                    allele = allele * 10 + (text[t] - '0');
                    if (allele > (int.MaxValue >> 1) - 1)
                        throw new InvalidDataException($"GT allele is too large: {text}");
                }

                if (digits == 0)
                    throw new InvalidDataException($"GT is not a number or '.': {text}");
                values[count++] = (int)((allele + 1) << 1) | phased;
            }

            anyUnphased |= ploidy != 1 && phased == 0;
            phased = t < text.Length && text[t] == '|' ? 1 : 0;
            more = t < text.Length && text[t] is '|' or '/';
            if (more)
                t++;
        }

        if (t < text.Length)
            throw new InvalidDataException($"Invalid character in GT: {text}");
        if (!prefixed)
        {
            if (count == 1)
            {
                if (!unknownFirst) values[0] |= 1;
            }
            else if (!anyUnphased)
            {
                values[0] |= 1;
            }
        }

        values[count..].Fill(Int32VectorEnd);
    }

    private static void FillIntegers(Span<int> values, string? text, string name)
    {
        int count = 0;
        if (text != null)
        {
            foreach (var item in text.Split(','))
            {
                var (value, length) = ParseIntegerPrefix(item);
                // An empty value is missing; other characters are an error.
                if (length != item.Length && item != ".")
                    throw new InvalidDataException($"Invalid FORMAT/{name} integer: {item}");
                values[count++] = value;
            }
        }
        else
        {
            values[count++] = Int32Missing;
        }

        values[count..].Fill(Int32VectorEnd);
    }

    private static void FillFloats(Span<uint> values, string? text, string name)
    {
        int count = 0;
        if (text != null)
        {
            foreach (var item in text.Split(','))
            {
                if (item == ".")
                {
                    values[count++] = FloatMissing;
                    continue;
                }

                var (value, length) = ParsePrefix(item, 0);
                if (length != item.Length)
                    throw new InvalidDataException($"Invalid FORMAT/{name} number: {item}");
                values[count++] = FloatBits(value);
            }
        }
        else
        {
            values[count++] = FloatMissing;
        }

        values[count..].Fill(FloatVectorEnd);
    }

    // htslib get_rlen (VCF 4.5 rules: REF, END, SVLEN of <DEL>/<DUP>/<CNV>/<INV>, FORMAT LEN of <*> blocks).
    private sealed class RecordLength
    {
        public long ReferenceLength;
        public long End;
        public int[]? SvLengths;
        public long FormatLength;
        public bool ReferenceBlock;
        public readonly List<bool> SpansReference = [];

        public long Compute(long position)
        {
            bool useSvLength = SpansReference.Contains(true) && SvLengths != null;
            long length = 0;
            if (useSvLength)
            {
                for (int i = 0; i < SvLengths!.Length && i < SpansReference.Count; i++)
                {
                    if (SpansReference[i] && SvLengths[i] != Int32Missing)
                        length = Math.Max(length, Math.Abs((long)SvLengths[i]));
                }
            }

            if ((!useSvLength || length == 0) && End != 0)
                length = End > position ? End - position - 1 : 0;
            long endBySvLength = position + length + 1;

            length = ReferenceBlock ? FormatLength : 0;
            if (length == 0 && End != 0)
                length = End > position ? End - position : 0;
            long endByFormat = position + length;

            long end = Math.Max(End, Math.Max(endBySvLength, endByFormat));
            return Math.Max(end - position, ReferenceLength);
        }
    }

    // ------------------------------------------------------------------ typed values (htslib bcf_enc_*)

    private static void WriteSize(MemoryStream output, int size, int type)
    {
        if (size < 15)
        {
            output.WriteByte((byte)(size << 4 | type));
            return;
        }

        output.WriteByte((byte)(15 << 4 | type));
        Span<byte> value = stackalloc byte[4];
        if (size < 128)
        {
            output.WriteByte(1 << 4 | TypeInt8);
            output.WriteByte((byte)size);
        }
        else if (size < 32768)
        {
            output.WriteByte(1 << 4 | TypeInt16);
            BinaryPrimitives.WriteInt16LittleEndian(value, (short)size);
            output.Write(value[..2]);
        }
        else
        {
            output.WriteByte(1 << 4 | TypeInt32);
            BinaryPrimitives.WriteInt32LittleEndian(value, size);
            output.Write(value);
        }
    }

    private static void WriteString(MemoryStream output, string value)
    {
        var bytes = Encoding.UTF8.GetBytes(value);
        WriteSize(output, bytes.Length, TypeChar);
        output.Write(bytes);
    }

    private static int IntegerType(int minimum, int maximum)
    {
        if (maximum <= sbyte.MaxValue && minimum >= sbyte.MinValue + 8)
            return TypeInt8;
        if (maximum <= short.MaxValue && minimum >= short.MinValue + 8)
            return TypeInt16;
        return TypeInt32;
    }

    private static void WriteRawInt(MemoryStream output, int value, int type)
    {
        Span<byte> bytes = stackalloc byte[4];
        switch (type)
        {
            case TypeInt8:
                output.WriteByte(value switch
                {
                    Int32Missing => 0x80,
                    Int32VectorEnd => 0x81,
                    _ => (byte)value
                });
                break;
            case TypeInt16:
                BinaryPrimitives.WriteInt16LittleEndian(bytes, value switch
                {
                    Int32Missing => short.MinValue,
                    Int32VectorEnd => short.MinValue + 1,
                    _ => (short)value
                });
                output.Write(bytes[..2]);
                break;
            default:
                BinaryPrimitives.WriteInt32LittleEndian(bytes, value);
                output.Write(bytes);
                break;
        }
    }

    // bcf_enc_int1
    private static void WriteInt(MemoryStream output, int value)
    {
        int type = value is Int32Missing or Int32VectorEnd ? TypeInt8 : IntegerType(value, value);
        output.WriteByte((byte)(1 << 4 | type));
        WriteRawInt(output, value, type);
    }

    // bcf_enc_vint: n values in groups of 'perSample'.
    private static void WriteIntVector(MemoryStream output, int[] values, int perSample)
    {
        if (values.Length == 0)
        {
            output.WriteByte(0);
            return;
        }

        if (values.Length == 1)
        {
            WriteInt(output, values[0]);
            return;
        }

        int minimum = int.MaxValue, maximum = int.MinValue;
        foreach (var value in values)
        {
            maximum = Math.Max(maximum, value);
            if (value > Int32VectorEnd)
                minimum = Math.Min(minimum, value);
        }

        int type = IntegerType(minimum, maximum);
        WriteSize(output, perSample, type);
        foreach (var value in values)
            WriteRawInt(output, value, type);
    }

    private static void WriteUInt32(MemoryStream output, uint value)
    {
        Span<byte> bytes = stackalloc byte[4];
        BinaryPrimitives.WriteUInt32LittleEndian(bytes, value);
        output.Write(bytes);
    }

    // ------------------------------------------------------------------ number parsing (C strtol / strtod)

    // A value htslib cannot read, or one outside the BCF int32 range, is missing.
    private static int ParseInteger(string text) => ParseIntegerPrefix(text).Value;

    private static (int Value, int Length) ParseIntegerPrefix(string text)
    {
        int i = 0;
        bool negative = false;
        if (i < text.Length && text[i] is '+' or '-')
            negative = text[i++] == '-';
        long value = 0;
        int first = i;
        for (; i < text.Length && char.IsAsciiDigit(text[i]); i++)
            value = Math.Min(value * 10 + (text[i] - '0'), 1L << 40);
        if (i == first)
            return (Int32Missing, 0);
        if (negative)
            value = -value;
        return (value is < int.MinValue + 8 or > int.MaxValue ? Int32Missing : (int)value, i);
    }

    private static (double Value, int Length) ParsePrefix(string text, int start)
    {
        int i = start;
        while (i < text.Length && char.IsWhiteSpace(text[i])) i++;
        int sign = i;
        bool negative = i < text.Length && text[i] == '-';
        if (i < text.Length && text[i] is '+' or '-') i++;

        foreach (var (word, number) in new[] { ("infinity", double.PositiveInfinity), ("inf", double.PositiveInfinity), ("nan", double.NaN) })
        {
            if (string.Compare(text, i, word, 0, word.Length, StringComparison.OrdinalIgnoreCase) != 0)
                continue;
            // .NET's NaN has the sign bit set; C's "nan" does not.
            double value = double.IsNaN(number) ? BitConverter.Int64BitsToDouble(0x7FF8000000000000) : number;
            return (negative ? -value : value, i + word.Length);
        }

        int digits = 0;
        while (i < text.Length && char.IsAsciiDigit(text[i])) { i++; digits++; }
        if (i < text.Length && text[i] == '.')
        {
            i++;
            while (i < text.Length && char.IsAsciiDigit(text[i])) { i++; digits++; }
        }

        if (digits == 0)
            return (0, 0);
        if (i < text.Length && text[i] is 'e' or 'E')
        {
            int e = i + 1;
            if (e < text.Length && text[e] is '+' or '-') e++;
            if (e < text.Length && char.IsAsciiDigit(text[e]))
            {
                i = e;
                while (i < text.Length && char.IsAsciiDigit(text[i])) i++;
            }
        }

        return (double.Parse(text.AsSpan(sign, i - sign), NumberStyles.Float, CultureInfo.InvariantCulture), i);
    }

    private static uint FloatBits(double value) => BitConverter.SingleToUInt32Bits((float)value);

    /// <summary>Finishes the file (a BGZF output gets its end-of-file marker).</summary>
    public void Dispose()
    {
        if (_closed)
            return;
        _closed = true;
        if (!_leaveOpen)
            _stream.Dispose();
    }
}
