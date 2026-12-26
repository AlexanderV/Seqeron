using System.Collections;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.IO;

/// <summary>
/// SAM (SAMv1 specification, hts-specs <c>SAMv1.tex</c> §1) reading and writing.
/// </summary>
public static partial class SequenceIO
{
    #region SAM Types

    /// <summary>
    /// One alignment line of a SAM file: the eleven mandatory fields and the optional fields (SAMv1 §1.4, §1.5).
    /// Values are kept as written (POS and PNEXT are 1-based, 0 = unavailable; "*" = unavailable;
    /// RNEXT "=" = same as RNAME).
    /// </summary>
    public readonly record struct SamRecord(
        string ReadName,
        int Flag,
        string ReferenceName,
        int Position,
        int MappingQuality,
        string Cigar,
        string Sequence,
        string Quality)
    {
        private readonly string? _mateReferenceName;
        private readonly IReadOnlyList<SamTag>? _tags;

        /// <summary>RNEXT: reference name of the mate / next read; "=" or "*" (default).</summary>
        public string MateReferenceName
        {
            get => _mateReferenceName ?? "*";
            init => _mateReferenceName = value;
        }

        /// <summary>PNEXT: 1-based position of the mate / next read; 0 = unavailable.</summary>
        public int MatePosition { get; init; }

        /// <summary>TLEN: signed observed template length; 0 = unavailable.</summary>
        public int TemplateLength { get; init; }

        /// <summary>The optional TAG:TYPE:VALUE fields, in file order.</summary>
        public IReadOnlyList<SamTag> Tags
        {
            get => _tags ?? Array.Empty<SamTag>();
            init => _tags = value;
        }

        /// <summary>RNEXT with "=" replaced by RNAME.</summary>
        public string ResolvedMateReferenceName => MateReferenceName == "=" ? ReferenceName : MateReferenceName;

        /// <summary>The optional field named <paramref name="name"/>, or null.</summary>
        public SamTag? GetTag(string name)
        {
            foreach (var tag in Tags)
            {
                if (tag.Name == name)
                    return tag;
            }

            return null;
        }

        /// <summary>Field-wise equality, including the optional fields in order.</summary>
        public bool Equals(SamRecord other) =>
            ReadName == other.ReadName && Flag == other.Flag && ReferenceName == other.ReferenceName &&
            Position == other.Position && MappingQuality == other.MappingQuality && Cigar == other.Cigar &&
            MateReferenceName == other.MateReferenceName && MatePosition == other.MatePosition &&
            TemplateLength == other.TemplateLength && Sequence == other.Sequence && Quality == other.Quality &&
            Tags.SequenceEqual(other.Tags);

        /// <inheritdoc />
        public override int GetHashCode() =>
            HashCode.Combine(ReadName, Flag, ReferenceName, Position, Cigar, Sequence, Tags.Count);
    }

    /// <summary>
    /// A SAM optional field (SAMv1 §1.5). <paramref name="Type"/> is one of A, i, f, Z, H, B;
    /// <paramref name="Value"/> is the text as written (for B it starts with the element type, e.g. "c,1,-2").
    /// </summary>
    public readonly record struct SamTag(string Name, char Type, string Value)
    {
        /// <summary>
        /// The typed value: A → <see cref="char"/>, i → <see cref="long"/>, f → <see cref="float"/>, Z → <see cref="string"/>,
        /// H → <see cref="byte"/>[], B → <c>sbyte[]</c> (c), <c>byte[]</c> (C), <c>short[]</c> (s), <c>ushort[]</c> (S),
        /// <c>int[]</c> (i), <c>uint[]</c> (I) or <c>float[]</c> (f).
        /// </summary>
        public object GetValue()
        {
            var culture = CultureInfo.InvariantCulture;
            switch (Type)
            {
                case 'A': return Value[0];
                case 'i': return long.Parse(Value, NumberStyles.AllowLeadingSign, culture);
                case 'f': return float.Parse(Value, NumberStyles.Float, culture);
                case 'Z': return Value;
                case 'H': return Convert.FromHexString(Value);
                case 'B':
                    var items = Value.Split(',').Skip(1).ToArray();
                    return Value[0] switch
                    {
                        'c' => Array.ConvertAll(items, x => sbyte.Parse(x, culture)),
                        'C' => Array.ConvertAll(items, x => byte.Parse(x, culture)),
                        's' => Array.ConvertAll(items, x => short.Parse(x, culture)),
                        'S' => Array.ConvertAll(items, x => ushort.Parse(x, culture)),
                        'i' => Array.ConvertAll(items, x => int.Parse(x, culture)),
                        'I' => Array.ConvertAll(items, x => uint.Parse(x, culture)),
                        'f' => Array.ConvertAll(items, x => float.Parse(x, NumberStyles.Float, culture)),
                        _ => throw new FormatException($"Unknown B array subtype '{Value[0]}'.")
                    };
                default:
                    throw new FormatException($"Unknown SAM tag type '{Type}'.");
            }
        }

        /// <summary>The <c>TAG:TYPE:VALUE</c> text.</summary>
        public override string ToString() => $"{Name}:{Type}:{Value}";
    }

    /// <summary>
    /// One SAM header line: <paramref name="RecordType"/> is HD, SQ, RG, PG or CO; CO lines carry
    /// <paramref name="Comment"/> and no fields.
    /// </summary>
    public sealed record SamHeaderLine(
        string RecordType,
        IReadOnlyList<KeyValuePair<string, string>> Fields,
        string? Comment = null)
    {
        /// <summary>The value of the header tag <paramref name="tag"/>, or null.</summary>
        public string? this[string tag]
        {
            get
            {
                foreach (var field in Fields)
                {
                    if (field.Key == tag)
                        return field.Value;
                }

                return null;
            }
        }

        /// <summary>The header line text.</summary>
        public override string ToString() => RecordType == "CO"
            ? "@CO\t" + Comment
            : "@" + RecordType + string.Concat(Fields.Select(f => $"\t{f.Key}:{f.Value}"));
    }

    /// <summary>The header section of a SAM file (SAMv1 §1.3), lines in file order.</summary>
    public sealed record SamHeader(IReadOnlyList<SamHeaderLine> Lines)
    {
        /// <summary>A header with no lines (the header section is optional).</summary>
        public static SamHeader Empty { get; } = new(Array.Empty<SamHeaderLine>());

        /// <summary>The reference dictionary (@SQ SN and LN), in order.</summary>
        public IReadOnlyList<(string Name, int Length)> GetReferenceSequences() => Lines
            .Where(l => l.RecordType == "SQ")
            .Select(l => (l["SN"]!, int.Parse(l["LN"]!, CultureInfo.InvariantCulture)))
            .ToList();
    }

    #endregion

    #region SAM Reading

    /// <summary>
    /// Parses the alignment lines of a SAM file. The header is validated and not returned
    /// (use <see cref="ReadSam"/> to get it).
    /// </summary>
    /// <returns>The records, read once from <paramref name="reader"/> as they are enumerated (see <see cref="ReadSam"/>).</returns>
    /// <exception cref="FormatException">A header or alignment line violates SAMv1 (nothing is skipped silently).</exception>
    public static IEnumerable<SamRecord> ParseSam(TextReader reader)
    {
        return new SamRecordStream(HeaderAndRecords());

        IEnumerable<SamRecord> HeaderAndRecords()
        {
            foreach (var record in ReadSam(reader).Records)
                yield return record;
        }
    }

    /// <summary>
    /// Parses a SAM format string.
    /// </summary>
    public static IEnumerable<SamRecord> ParseSamString(string content)
    {
        using var reader = new StringReader(content);
        foreach (var record in ParseSam(reader))
            yield return record;
    }

    /// <summary>
    /// Reads a SAM file: the header section at once, the alignment records lazily from <paramref name="reader"/>.
    /// Every line is validated against the SAMv1 field grammar and ranges; if the header has @SQ lines,
    /// RNAME and RNEXT must name one of them.
    /// </summary>
    /// <returns>
    /// The header and the records. The records can be enumerated once, because the reader cannot go back; a second
    /// enumeration throws <see cref="InvalidOperationException"/>. <c>ToList()</c> keeps them for repeated use.
    /// </returns>
    /// <exception cref="FormatException">A line violates SAMv1; the message gives the line number.</exception>
    public static (SamHeader Header, IEnumerable<SamRecord> Records) ReadSam(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);

        var lines = new List<SamHeaderLine>();
        var check = new SamHeaderCheck();
        int lineNumber = 0;
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            lineNumber++;
            if (!line.StartsWith('@'))
                break;
            var header = ParseSamHeaderLine(line, lineNumber);
            check.Add(header, lineNumber);
            lines.Add(header);
        }

        return (new SamHeader(lines), new SamRecordStream(ReadSamRecords(reader, line, lineNumber, check.References)));
    }

    /// <summary>Records that come from a reader: a second enumeration would find the reader at its end.</summary>
    private sealed class SamRecordStream(IEnumerable<SamRecord> records) : IEnumerable<SamRecord>
    {
        private int _isStarted;

        public IEnumerator<SamRecord> GetEnumerator() => Interlocked.Exchange(ref _isStarted, 1) == 0
            ? records.GetEnumerator()
            : throw new InvalidOperationException("The SAM records are read once from the reader; call ToList() on them to use them more than once.");

        IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    }

    private static IEnumerable<SamRecord> ReadSamRecords(
        TextReader reader, string? line, int lineNumber, HashSet<string> references)
    {
        while (line != null)
        {
            yield return ParseSamLine(line, lineNumber, references);
            line = reader.ReadLine();
            lineNumber++;
        }
    }

    private static SamHeaderLine ParseSamHeaderLine(string line, int lineNumber)
    {
        var parts = line.Split('\t');
        var type = parts[0][1..];
        if (type == "CO")
        {
            if (parts.Length < 2)
                throw SamError(lineNumber, "@CO must be followed by a TAB and the comment");
            return new SamHeaderLine(type, Array.Empty<KeyValuePair<string, string>>(), line[4..]);
        }

        var fields = new List<KeyValuePair<string, string>>(parts.Length - 1);
        for (int i = 1; i < parts.Length; i++)
        {
            var part = parts[i];
            if (part.Length < 4 || part[2] != ':')
                throw SamError(lineNumber, $"header field '{part}' is not TAG:VALUE");
            fields.Add(new KeyValuePair<string, string>(part[..2], part[3..]));
        }

        return new SamHeaderLine(type, fields);
    }

    /// <summary>The cross-line rules of the header section, shared by the reader and the writer.</summary>
    private sealed class SamHeaderCheck
    {
        private readonly HashSet<string> _alternativeNames = new(StringComparer.Ordinal);
        private readonly HashSet<string> _readGroups = new(StringComparer.Ordinal);
        private readonly HashSet<string> _programs = new(StringComparer.Ordinal);
        private int _count;

        public HashSet<string> References { get; } = new(StringComparer.Ordinal);

        public void Add(SamHeaderLine line, int lineNumber)
        {
            bool first = _count++ == 0;
            if (line.RecordType == "CO")
            {
                if (line.Comment is null || line.Comment.AsSpan().IndexOfAny('\r', '\n') >= 0)
                    throw SamError(lineNumber, "@CO requires a one-line comment");
                return;
            }

            if (line.RecordType is not ("HD" or "SQ" or "RG" or "PG"))
                throw SamError(lineNumber, $"unknown header record type '@{line.RecordType}'");

            var tags = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (tag, value) in line.Fields)
            {
                if (!IsSamTagName(tag))
                    throw SamError(lineNumber, $"invalid header tag '{tag}'");
                if (value.Length == 0 || value.Any(char.IsControl))
                    throw SamError(lineNumber, $"empty or non-printable value of header tag '{tag}'");
                if (!tags.Add(tag))
                    throw SamError(lineNumber, $"header tag '{tag}' appears twice");
            }

            string Required(string tag) =>
                line[tag] ?? throw SamError(lineNumber, $"@{line.RecordType} requires the {tag} tag");

            switch (line.RecordType)
            {
                case "HD":
                    if (!first)
                        throw SamError(lineNumber, "@HD must be the only one and the first line");
                    if (!SamVersionRegex().IsMatch(Required("VN")))
                        throw SamError(lineNumber, "@HD VN must be <major>.<minor>");
                    break;
                case "SQ":
                    var name = Required("SN");
                    if (!SamReferenceNameRegex().IsMatch(name))
                        throw SamError(lineNumber, $"invalid reference name '{name}'");
                    if (!int.TryParse(Required("LN"), NumberStyles.None, CultureInfo.InvariantCulture, out var length) || length < 1)
                        throw SamError(lineNumber, "@SQ LN must be in [1, 2^31-1]");
                    if (_alternativeNames.Contains(name) || !References.Add(name))
                        throw SamError(lineNumber, $"reference name '{name}' is not unique");
                    foreach (var alternative in line["AN"]?.Split(',') ?? Array.Empty<string>())
                    {
                        if (References.Contains(alternative) || !_alternativeNames.Add(alternative))
                            throw SamError(lineNumber, $"alternative reference name '{alternative}' is not unique");
                    }

                    break;
                case "RG":
                    if (!_readGroups.Add(Required("ID")))
                        throw SamError(lineNumber, "@RG ID is not unique");
                    break;
                case "PG":
                    if (!_programs.Add(Required("ID")))
                        throw SamError(lineNumber, "@PG ID is not unique");
                    break;
            }
        }
    }

    private static SamRecord ParseSamLine(string line, int lineNumber, HashSet<string> references)
    {
        if (line.StartsWith('@'))
            throw SamError(lineNumber, "header line after the first alignment line");

        var fields = line.Split('\t');
        int count = fields.Length;
        if (count > 11 && fields[count - 1].Length == 0)
            count--; // a single trailing TAB (accepted by htslib)
        if (count < 11)
            throw SamError(lineNumber, $"an alignment line has at least 11 TAB-separated fields, found {count}");

        int Number(int index, string name, int min, int max)
        {
            if (!int.TryParse(fields[index], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var value) ||
                value < min || value > max)
                throw SamError(lineNumber, $"{name} '{fields[index]}' is not an integer in [{min}, {max}]");
            return value;
        }

        var tags = new SamTag[count - 11];
        for (int i = 11; i < count; i++)
        {
            var field = fields[i];
            if (field.Length < 5 || field[2] != ':' || field[4] != ':')
                throw SamError(lineNumber, $"optional field '{field}' is not TAG:TYPE:VALUE");
            tags[i - 11] = new SamTag(field[..2], field[3], field[5..]);
        }

        var record = new SamRecord(
            ReadName: fields[0],
            Flag: Number(1, "FLAG", 0, ushort.MaxValue),
            ReferenceName: fields[2],
            Position: Number(3, "POS", 0, int.MaxValue),
            MappingQuality: Number(4, "MAPQ", 0, byte.MaxValue),
            Cigar: fields[5],
            Sequence: fields[9],
            Quality: fields[10])
        {
            MateReferenceName = fields[6],
            MatePosition = Number(7, "PNEXT", 0, int.MaxValue),
            TemplateLength = Number(8, "TLEN", -int.MaxValue, int.MaxValue),
            Tags = tags
        };

        ValidateSamRecord(record, lineNumber, references);
        return record;
    }

    #endregion

    #region SAM Writing

    /// <summary>
    /// Formats one alignment line (without line terminator).
    /// </summary>
    /// <exception cref="FormatException">The record violates SAMv1.</exception>
    public static string FormatSamLine(SamRecord record)
    {
        ValidateSamRecord(record, 0, null);
        return FormatValidatedSamLine(record);
    }

    /// <summary>
    /// Writes a SAM file (LF line ends): the header lines, then one line per record. The same rules as
    /// <see cref="ReadSam"/> are enforced.
    /// </summary>
    /// <exception cref="FormatException">The header or a record violates SAMv1.</exception>
    public static void WriteSam(TextWriter writer, IEnumerable<SamRecord> records, SamHeader? header = null)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(records);

        var check = new SamHeaderCheck();
        int lineNumber = 0;
        foreach (var line in (header ?? SamHeader.Empty).Lines)
        {
            check.Add(line, ++lineNumber);
            var text = line.ToString();
            if (text.AsSpan().IndexOfAny('\r', '\n') >= 0)
                throw SamError(lineNumber, "header line contains a line break");
            writer.Write(text);
            writer.Write('\n');
        }

        foreach (var record in records)
        {
            ValidateSamRecord(record, ++lineNumber, check.References);
            writer.Write(FormatValidatedSamLine(record));
            writer.Write('\n');
        }
    }

    /// <summary>
    /// Returns the SAM text of <see cref="WriteSam"/>.
    /// </summary>
    public static string ToSam(IEnumerable<SamRecord> records, SamHeader? header = null)
    {
        using var writer = new StringWriter();
        WriteSam(writer, records, header);
        return writer.ToString();
    }

    private static string FormatValidatedSamLine(SamRecord record)
    {
        var sb = new StringBuilder();
        sb.Append(CultureInfo.InvariantCulture,
            $"{record.ReadName}\t{record.Flag}\t{record.ReferenceName}\t{record.Position}\t{record.MappingQuality}\t{record.Cigar}\t{record.MateReferenceName}\t{record.MatePosition}\t{record.TemplateLength}\t{record.Sequence}\t{record.Quality}");
        foreach (var tag in record.Tags)
            sb.Append('\t').Append(tag.Name).Append(':').Append(tag.Type).Append(':').Append(tag.Value);
        return sb.ToString();
    }

    #endregion

    #region SAM Validation

    // SAMv1 §1.4 regular expressions; \z so that a trailing line break is not accepted.
    [GeneratedRegex(@"^[!-?A-~]{1,254}\z")]
    private static partial Regex SamQueryNameRegex();

    [GeneratedRegex(@"^[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*\z")]
    private static partial Regex SamReferenceNameRegex();

    [GeneratedRegex(@"^(\*|[A-Za-z=.]+)\z")]
    private static partial Regex SamSequenceRegex();

    [GeneratedRegex(@"^[0-9]+\.[0-9]+\z")]
    private static partial Regex SamVersionRegex();

    // Type f of §1.5, plus inf / nan, which htslib writes and reads.
    // [0-9]*\.?[0-9]+ is written as ([0-9]+(\.[0-9]+)?|\.[0-9]+): the same set without quadratic backtracking.
    [GeneratedRegex(@"^[-+]?(([0-9]+(\.[0-9]+)?|\.[0-9]+)([eE][-+]?[0-9]+)?|inf|infinity|nan)\z", RegexOptions.IgnoreCase)]
    private static partial Regex SamFloatRegex();

    private static FormatException SamError(int lineNumber, string message) =>
        new(lineNumber > 0 ? $"SAM line {lineNumber}: {message}." : $"SAM: {message}.");

    private static bool IsSamTagName(string name) =>
        name is { Length: 2 } && char.IsAsciiLetter(name[0]) && char.IsAsciiLetterOrDigit(name[1]);

    private static void ValidateSamRecord(SamRecord record, int lineNumber, HashSet<string>? references)
    {
        void Require(bool condition, string message)
        {
            if (!condition)
                throw SamError(lineNumber, message);
        }

        Require(record.ReadName != null && SamQueryNameRegex().IsMatch(record.ReadName), $"invalid QNAME '{record.ReadName}'");
        Require(record.Flag is >= 0 and <= ushort.MaxValue, "FLAG outside [0, 65535]");
        Require(record.Position >= 0 && record.MatePosition >= 0, "negative POS or PNEXT");
        Require(record.MappingQuality is >= 0 and <= byte.MaxValue, "MAPQ outside [0, 255]");
        Require(record.TemplateLength != int.MinValue, "TLEN outside [-2^31+1, 2^31-1]");

        void Reference(string? name, string field, bool allowEquals)
        {
            if (name == "*" || (allowEquals && name == "="))
                return;
            Require(name != null && SamReferenceNameRegex().IsMatch(name), $"invalid {field} '{name}'");
            Require(references is not { Count: > 0 } || references.Contains(name!), $"{field} '{name}' is not in any @SQ SN");
        }

        Reference(record.ReferenceName, "RNAME", allowEquals: false);
        Reference(record.MateReferenceName, "RNEXT", allowEquals: true);

        Require(record.Sequence != null && SamSequenceRegex().IsMatch(record.Sequence), "invalid SEQ");
        Require(record.Quality is { Length: > 0 } && record.Quality.All(c => c is >= '!' and <= '~'), "invalid QUAL");
        if (record.Quality != "*")
        {
            Require(record.Sequence != "*", "QUAL without SEQ");
            Require(record.Quality!.Length == record.Sequence!.Length, "SEQ and QUAL are of different length");
        }

        ValidateSamCigar(record.Cigar, record.Sequence!, lineNumber);

        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var tag in record.Tags)
        {
            Require(IsSamTagName(tag.Name), $"invalid tag name '{tag.Name}'");
            Require(seen.Add(tag.Name), $"tag '{tag.Name}' appears twice");
            Require(IsSamTagValue(tag.Type, tag.Value), $"invalid value of tag '{tag}'");
        }
    }

    // SAMv1 §1.4.6 through the canonical Core.Cigar: grammar, clip placement, query length = SEQ length.
    private static void ValidateSamCigar(string? cigar, string sequence, int lineNumber)
    {
        if (!Cigar.TryParse(cigar, out var operations, out var error))
            throw SamError(lineNumber, error!);
        if (cigar == "*")
            return;
        if (!Cigar.HasValidClipping(operations))
            throw SamError(lineNumber, $"misplaced clipping operation in CIGAR '{cigar}'");
        if (sequence != "*" && Cigar.QueryLength(operations) != sequence.Length)
            throw SamError(lineNumber, "CIGAR and query sequence are of different length");
    }

    private static bool IsSamTagValue(char type, string? value)
    {
        if (value is null)
            return false;

        switch (type)
        {
            case 'A':
                return value.Length == 1 && value[0] is >= '!' and <= '~';
            case 'i':
                // The range BAM can hold: [-2^31, 2^32).
                return IsSamInteger(value, int.MinValue, uint.MaxValue);
            case 'f':
                return SamFloatRegex().IsMatch(value);
            case 'Z':
                return value.All(c => c is >= ' ' and <= '~');
            case 'H':
                return value.Length % 2 == 0 && value.All(c => c is (>= '0' and <= '9') or (>= 'A' and <= 'F'));
            case 'B':
                if (value.Length == 0 || (value.Length > 1 && value[1] != ','))
                    return false;
                var items = value.Split(',').Skip(1);
                return value[0] switch
                {
                    'c' => items.All(x => IsSamInteger(x, sbyte.MinValue, sbyte.MaxValue)),
                    'C' => items.All(x => IsSamInteger(x, 0, byte.MaxValue)),
                    's' => items.All(x => IsSamInteger(x, short.MinValue, short.MaxValue)),
                    'S' => items.All(x => IsSamInteger(x, 0, ushort.MaxValue)),
                    'i' => items.All(x => IsSamInteger(x, int.MinValue, int.MaxValue)),
                    'I' => items.All(x => IsSamInteger(x, 0, uint.MaxValue)),
                    'f' => items.All(x => SamFloatRegex().IsMatch(x)),
                    _ => false
                };
            default:
                return false;
        }
    }

    private static bool IsSamInteger(string text, long min, long max) =>
        long.TryParse(text, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var value) &&
        value >= min && value <= max;

    #endregion

    #region SAM Flags

    /// <summary>
    /// Checks SAM flags for specific properties.
    /// </summary>
    public static bool IsPaired(int flag) => (flag & 0x1) != 0;
    public static bool IsProperPair(int flag) => (flag & 0x2) != 0;
    public static bool IsUnmapped(int flag) => (flag & 0x4) != 0;
    public static bool IsMateUnmapped(int flag) => (flag & 0x8) != 0;
    public static bool IsReverse(int flag) => (flag & 0x10) != 0;
    public static bool IsMateReverse(int flag) => (flag & 0x20) != 0;
    public static bool IsRead1(int flag) => (flag & 0x40) != 0;
    public static bool IsRead2(int flag) => (flag & 0x80) != 0;
    public static bool IsSecondary(int flag) => (flag & 0x100) != 0;
    public static bool IsQcFail(int flag) => (flag & 0x200) != 0;
    public static bool IsDuplicate(int flag) => (flag & 0x400) != 0;
    public static bool IsSupplementary(int flag) => (flag & 0x800) != 0;

    #endregion
}
