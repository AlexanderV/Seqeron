using System.Buffers;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using System.Text.Unicode;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.IO;

// Percent encoding (VCF 4.3 §1.2) and opt-in validation against VCF 4.3 §1.2-§1.6 and §5.4, plus the record
// rules EBI vcf-validator 0.10.2 adds (duplicate and ALT = REF alleles, AF range, INFO CIGAR). Rules that depend
// on the declared version are in VcfParser.Validation.Versions.cs.
public static partial class VcfParser
{
    #region Percent encoding

    // VCF 4.3 §1.2: the characters that have a capitalised percent encoding.
    private static readonly (string Code, char Character)[] PercentCodes =
    [
        ("%3A", ':'), ("%3B", ';'), ("%3D", '='), ("%25", '%'), ("%2C", ','), ("%0D", '\r'), ("%0A", '\n'), ("%09", '\t')
    ];

    /// <summary>
    /// Decodes the percent encodings VCF 4.3 §1.2 defines (<c>%3A %3B %3D %25 %2C %0D %0A %09</c>); any other
    /// <c>%</c> sequence is kept. The parser keeps values as written (as htslib does), so decoding is opt-in.
    /// Split a list at its commas <em>before</em> decoding (see <see cref="GetInfoValues"/>).
    /// </summary>
    public static string DecodePercentEncoding(string value)
    {
        ArgumentNullException.ThrowIfNull(value);
        if (!value.Contains('%'))
            return value;

        var result = new StringBuilder(value.Length);
        int i = 0;
        while (i < value.Length)
        {
            var match = i + 3 <= value.Length
                ? Array.Find(PercentCodes, p => value.AsSpan(i, 3).SequenceEqual(p.Code))
                : default;
            result.Append(match.Code == null ? value[i] : match.Character);
            i += match.Code == null ? 1 : 3;
        }

        return result.ToString();
    }

    /// <summary>
    /// Percent-encodes the characters of VCF 4.3 §1.2 (<c>: ; = % , CR LF TAB</c>) in one value, so that it can
    /// be stored in an INFO or sample field (join list values with ',' after encoding each).
    /// </summary>
    public static string EncodePercentEncoding(string value)
    {
        ArgumentNullException.ThrowIfNull(value);
        var result = new StringBuilder(value.Length);
        foreach (char c in value)
        {
            int match = Array.FindIndex(PercentCodes, p => p.Character == c);
            if (match >= 0)
                result.Append(PercentCodes[match].Code);
            else
                result.Append(c);
        }

        return result.ToString();
    }

    /// <summary>
    /// Gets the values of an INFO field: split at ',', each percent-decoded, missing (<c>.</c>) as null.
    /// Returns null when the key is absent. A flag has the single value "true".
    /// </summary>
    public static string?[]? GetInfoValues(VcfRecord record, string key) =>
        record.Info.TryGetValue(key, out var value) ? SplitValues(value) : null;

    /// <summary>
    /// Gets the values of a sample field: split at ',', each percent-decoded, missing (<c>.</c>) as null.
    /// Returns null when the sample or the field is absent.
    /// </summary>
    public static string?[]? GetSampleValues(VcfRecord record, int sampleIndex, string key) =>
        GetSampleValue(record, sampleIndex, key) is { } value ? SplitValues(value) : null;

    private static string?[] SplitValues(string value) =>
        value.Split(',').Select(v => v == "." ? null : DecodePercentEncoding(v)).ToArray();

    #endregion

    #region Validation

    /// <summary>Kind of a VCF 4.3 violation reported by <see cref="Validate(string)"/>.</summary>
    public enum VcfDiagnosticKind
    {
        /// <summary>A data line has too few columns, or a column count that differs from the #CHROM line.</summary>
        ColumnCount,
        /// <summary>CHROM is empty or contains white space.</summary>
        InvalidChrom,
        /// <summary>POS is not a non-negative integer.</summary>
        InvalidPosition,
        /// <summary>ID contains white space or repeats an identifier.</summary>
        InvalidId,
        /// <summary>REF is not a string of A, C, G, T, N (any case).</summary>
        InvalidRef,
        /// <summary>An ALT allele is not bases, '*', a lone '.', a &lt;ID&gt; or a breakend.</summary>
        InvalidAlt,
        /// <summary>QUAL is neither '.' nor a Float.</summary>
        InvalidQual,
        /// <summary>A FILTER is the reserved '0', empty, repeated or contains white space.</summary>
        InvalidFilter,
        /// <summary>An INFO or FORMAT key is not an identifier, or GT is not the first FORMAT key.</summary>
        InvalidKey,
        /// <summary>An INFO or FORMAT key occurs twice.</summary>
        DuplicateKey,
        /// <summary>An INFO, FORMAT or FILTER identifier is not defined in the header.</summary>
        UndeclaredField,
        /// <summary>The number of values differs from the header Number (integer, A, R, G), or a Flag has a value.</summary>
        ValueCount,
        /// <summary>A value does not match the header Type.</summary>
        ValueType,
        /// <summary>GT is malformed or refers to an allele the record does not have.</summary>
        InvalidGenotype,
        /// <summary>The first line is not <c>##fileformat=VCFvX.Y</c>, or the line occurs again.</summary>
        InvalidFileFormat,
        /// <summary>A <c>##</c> line is not <c>##key=value</c> or a well-formed <c>##key=&lt;k=v,…&gt;</c>.</summary>
        InvalidMetaLine,
        /// <summary>A structured line lacks a required attribute (ID, Number, Type, Description).</summary>
        MissingMetaAttribute,
        /// <summary>An attribute of a structured line breaks its rule (ID, Number, Type, quoting, contig length or md5).</summary>
        InvalidMetaValue,
        /// <summary>Two structured lines of one kind have the same ID.</summary>
        DuplicateMetaId,
        /// <summary>A reserved INFO or FORMAT key is declared with another Number or Type than the file's version gives it.</summary>
        ReservedKeyMismatch,
        /// <summary>The <c>#CHROM</c> header line is missing, repeated, not the first non-meta line or malformed.</summary>
        InvalidHeaderLine,
        /// <summary>The file starts with a byte order mark.</summary>
        ByteOrderMark,
        /// <summary>The last line has no line separator.</summary>
        MissingFinalNewline,
        /// <summary>A line ends with a lone CR (VCF 4.3 allows CR+LF and LF).</summary>
        InvalidLineSeparator,
        /// <summary>A control character VCF 4.3 disallows, bytes that are not UTF-8, '=' in an INFO AA value, or
        /// white space in an INFO value of a VCF 4.1 / 4.2 file.</summary>
        InvalidCharacter,
        /// <summary>The records of a CHROM do not form one contiguous block.</summary>
        NonContiguousChrom,
        /// <summary>POS is lower than that of an earlier record of the same CHROM.</summary>
        UnsortedPosition,
        /// <summary>An ALT allele is listed twice in a record.</summary>
        DuplicateAltAllele,
        /// <summary>An ALT allele equals REF.</summary>
        AltEqualsRef,
        /// <summary>A variant (CHROM, POS, REF, ALT after trimming shared bases) repeats in a later record.</summary>
        DuplicateVariant,
        /// <summary>An AF, GP or CNP value lies outside [0, 1].</summary>
        ValueOutOfRange,
        /// <summary>An INFO CIGAR value is not a SAM CIGAR string.</summary>
        InvalidCigar,
        /// <summary>A structural-variant or tandem-repeat INFO/FORMAT rule is broken: SVTYPE, END (all versions),
        /// SVLEN (before 4.4) or the rules added by VCF 4.4.</summary>
        InvalidStructuralVariant,
        /// <summary>A PSL, PSO or PSQ sample value breaks the phasing rules of VCF 4.4.</summary>
        InvalidPhasing
    }

    /// <summary>One violation of VCF 4.3 on one line.</summary>
    /// <param name="Line">1-based line number in the input.</param>
    /// <param name="Kind">The rule that is violated.</param>
    /// <param name="Field">The column, INFO key or FORMAT key concerned.</param>
    /// <param name="SampleIndex">0-based sample of a FORMAT value, otherwise null.</param>
    /// <param name="RejectedByHtslib">htslib (1.24) refuses to read such a line; otherwise it reads it.</param>
    /// <param name="Message">Description.</param>
    public readonly record struct VcfDiagnostic(
        int Line,
        VcfDiagnosticKind Kind,
        string Field,
        int? SampleIndex,
        bool RejectedByHtslib,
        string Message);

    /// <summary>
    /// Validates a VCF file (plain or gzip/BGZF, or BCF through its VCF text); see <see cref="Validate(string)"/>.
    /// The bytes are inspected as stored: a byte order mark and bytes that are not UTF-8 are reported.
    /// </summary>
    /// <remarks>
    /// The file is read line by line, once, so a pipe or FIFO can be validated. Memory holds the header, the
    /// diagnostics and the variants at or after the current position (for the duplicate-variant rule); earlier ones
    /// go to a temporary file, deleted on close, and are read back if the records of a CHROM turn out unsorted.
    /// </remarks>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    public static IReadOnlyList<VcfDiagnostic> ValidateFile(string filePath)
    {
        var data = OpenContent(filePath, out _, out var bcf);
        if (bcf != null)
        {
            using (bcf)
                return ValidateLines(BcfLines(bcf), byteOrderMark: false, boundedMemory: true);
        }

        var input = CompressedTextInput.Peek(data, 2, out var head);
        using (input)
        {
            // UTF-16: decode it, so that the only complaint about the encoding is the byte order mark.
            if (head is [0xFF, 0xFE] or [0xFE, 0xFF])
            {
                using var reader = new StreamReader(input);
                return ValidateLines(SplitLines(reader), byteOrderMark: true, boundedMemory: true);
            }

            var encoding = new Utf8Check();
            var diagnostics = ValidateLines(Utf8Lines(input, encoding), byteOrderMark: false, boundedMemory: true);
            if (encoding.Invalid)
            {
                diagnostics.Add(new VcfDiagnostic(encoding.FirstReplacementLine ?? encoding.Lines + 1,
                    VcfDiagnosticKind.InvalidCharacter, "encoding", null, false, "The file is not UTF-8."));
            }

            return diagnostics;
        }
    }

    private sealed class Utf8Check
    {
        public bool Invalid;
        public int Lines;
        public int? FirstReplacementLine;
    }

    // The lines of UTF-8 bytes. CR and LF are never part of a longer sequence, so each line decodes on its own.
    // A byte order mark stays, as U+FEFF, which ValidateLines reports.
    private static IEnumerable<(string Line, string Separator)> Utf8Lines(Stream input, Utf8Check check)
    {
        foreach (var (bytes, separator) in SplitLines<byte>(input.Read, (byte)'\r', (byte)'\n'))
        {
            string line = Encoding.UTF8.GetString(bytes.Span);
            check.Lines++;
            check.Invalid |= !Utf8.IsValid(bytes.Span);
            if (check.FirstReplacementLine == null && line.Contains('\uFFFD'))
                check.FirstReplacementLine = check.Lines;
            yield return (line, separator);
        }
    }

    /// <summary>
    /// Checks VCF content against VCF 4.3 and the version-dependent rules of VCF 4.1-4.4. File (§1.2): not empty, no byte order mark, a line separator after the
    /// last line, and (files declaring VCFv4.3 or later) only CR+LF or LF separators and no disallowed control
    /// characters. Header (§1.4, §1.5): <c>##fileformat</c> first, well-formed meta-information lines, the
    /// required attributes and value rules of INFO, FORMAT, FILTER, ALT, contig and other structured lines, unique
    /// IDs, the reserved key definitions of the declared version (4.1 to 4.4), <c>assembly</c> / <c>pedigreeDB</c>
    /// URLs, META / SAMPLE / PEDIGREE rules, structural variant types of colon-separated ALT IDs and the
    /// <c>#CHROM</c> line. Data lines: fixed
    /// columns, each CHROM in one block sorted by POS (§1.6.1), REF/ALT alphabet and syntax, INFO/FORMAT/FILTER
    /// declarations, value counts (<c>Number</c>) and types (<c>Type</c>), genotypes, and GP/CNP in [0, 1] (VCFv4.3
    /// or later). As EBI vcf-validator does, also: no repeated or ALT = REF allele, no variant listed twice
    /// (symbolic alleles are not compared), AF in [0, 1] and INFO CIGAR values that are SAM CIGAR strings.
    /// From VCFv4.4 on, the structural variant, tandem repeat and phase-set rules of that version are checked too
    /// (SVLEN, SVCLAIM, confidence intervals, RN / RUS / RUL / RUC / RB / RUB, PSL / PSO / PSQ).
    /// Parsing is not affected: <see cref="Parse"/> stays lenient and keeps values as written. An empty
    /// result means that no violation was found.
    /// </summary>
    public static IReadOnlyList<VcfDiagnostic> Validate(string content) =>
        ValidateLines(SplitLines(new StringReader(content ?? "")), byteOrderMark: false, boundedMemory: false);

    // One pass over the lines. byteOrderMark: the input had one and it is already removed.
    private static List<VcfDiagnostic> ValidateLines(
        IEnumerable<(string Line, string Separator)> lines, bool byteOrderMark, bool boundedMemory)
    {
        var diagnostics = new List<VcfDiagnostic>();
        using var source = lines.GetEnumerator();

        // The next line; a byte order mark in front of the first is noted and removed.
        bool first = true;
        bool Next(out (string Line, string Separator) item)
        {
            item = default;
            if (!source.MoveNext())
                return false;

            item = source.Current;
            if (first)
            {
                first = false;
                if (!byteOrderMark && item.Line.StartsWith('\uFEFF'))
                {
                    byteOrderMark = true;
                    item.Line = item.Line[1..];
                    if (item.Line.Length == 0 && item.Separator.Length == 0)
                        return false; // nothing but the mark
                }
            }

            return true;
        }

        // The checks need the whole header: its lines are kept until ParseHeader has read them.
        var head = new List<(string Line, string Separator)>();
        IEnumerable<string> HeaderLines()
        {
            while (Next(out var item))
            {
                head.Add(item);
                yield return item.Line;
            }
        }

        var header = ParseHeader(new LineReader(HeaderLines()), out _);
        if (byteOrderMark)
        {
            diagnostics.Add(new VcfDiagnostic(1, VcfDiagnosticKind.ByteOrderMark, "file", null, true,
                "VCF files must not contain a byte order mark."));
        }

        if (head.Count == 0)
        {
            diagnostics.Add(new VcfDiagnostic(1, VcfDiagnosticKind.InvalidFileFormat, "fileformat", null, true,
                "The file is empty; the ##fileformat line is required."));
            return diagnostics;
        }

        using var context = new ValidationContext(header, diagnostics, boundedMemory);
        bool version43 = IsVersionAtLeast(header.FileFormat, "VCFv4.3");

        var headerCheck = new HeaderValidation(header.FileFormat, diagnostics);
        int number = 0;
        int columns = 0;
        void Check(string line, string separator)
        {
            number++;
            if (version43 && line.AsSpan().IndexOfAny(DisallowedCharacters) is int bad and >= 0)
            {
                diagnostics.Add(new VcfDiagnostic(number, VcfDiagnosticKind.InvalidCharacter, "line", null, false,
                    $"Control character U+{(int)line[bad]:X4} is not allowed."));
            }

            headerCheck.CheckLine(number, line);
            if (line.StartsWith("#CHROM", StringComparison.Ordinal))
                columns = line.Split('\t').Length;
            else if (!string.IsNullOrWhiteSpace(line) && line[0] != '#')
                context.CheckLine(number, line.Split('\t'), columns);

            if (separator.Length == 0)
            {
                diagnostics.Add(new VcfDiagnostic(number, VcfDiagnosticKind.MissingFinalNewline, "line", null, false,
                    "The last line must end with a line separator."));
            }
            else if (version43 && separator == "\r")
            {
                diagnostics.Add(new VcfDiagnostic(number, VcfDiagnosticKind.InvalidLineSeparator, "line", null, false,
                    "Line separators must be CR+LF or LF."));
            }
        }

        foreach (var (line, separator) in head)
            Check(line, separator);
        while (Next(out var item))
            Check(item.Line, item.Separator);

        headerCheck.Finish(number);
        return diagnostics;
    }

    // VCF 4.3 §1.2: U+0000-U+0008, U+000B-U+000C and U+000E-U+001F are disallowed.
    private static readonly SearchValues<char> DisallowedCharacters = SearchValues.Create(
        Enumerable.Range(0, 0x20).Where(c => c is not ('\t' or '\n' or '\r')).Select(c => (char)c).ToArray());

    private static bool IsVersionAtLeast(string fileFormat, string version) =>
        fileFormat.StartsWith("VCFv4.", StringComparison.Ordinal) && string.CompareOrdinal(fileFormat, version) >= 0;

    // The lines StringReader yields, each with its separator ("" for a last line without one).
    private static IEnumerable<(string Line, string Separator)> SplitLines(TextReader reader) =>
        SplitLines<char>(reader.Read, '\r', '\n').Select(l => (new string(l.Line.Span), l.Separator));

    // The same over characters or bytes; a line is valid until the next one is asked for.
    private static IEnumerable<(ReadOnlyMemory<T> Line, string Separator)> SplitLines<T>(
        Func<T[], int, int, int> read, T cr, T lf)
        where T : IEquatable<T>
    {
        var buffer = new T[1 << 16];
        int start = 0, scanned = 0, end = 0;
        bool complete = false;
        while (true)
        {
            int found = buffer.AsSpan(scanned, end - scanned).IndexOfAny(cr, lf);
            scanned = found < 0 ? end : scanned + found;

            // A CR at the end of what has been read may be the first half of CR LF.
            if (found >= 0 && (complete || scanned + 1 < end || !buffer[scanned].Equals(cr)))
            {
                string separator = "\n";
                if (buffer[scanned].Equals(cr))
                    separator = scanned + 1 < end && buffer[scanned + 1].Equals(lf) ? "\r\n" : "\r";
                yield return (buffer.AsMemory(start, scanned - start), separator);
                start = scanned += separator.Length;
                continue;
            }

            if (complete)
            {
                if (start < end)
                    yield return (buffer.AsMemory(start, end - start), "");
                yield break;
            }

            if (start > 0)
            {
                Array.Copy(buffer, start, buffer, 0, end - start);
                end -= start;
                scanned -= start;
                start = 0;
            }

            if (end == buffer.Length)
                Array.Resize(ref buffer, buffer.Length * 2);
            int count = read(buffer, end, buffer.Length - end);
            complete = count == 0;
            end += count;
        }
    }

    #region Header validation

    // VCF 4.3 §1.4.2: a "fileformat" line is required and must be the first line.
    [GeneratedRegex(@"^##fileformat=VCFv[0-9]+\.[0-9]+$")]
    private static partial Regex FileFormatRegex();

    // VCF 4.3 §1.4.7: contig names.
    [GeneratedRegex(@"^[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*$")]
    private static partial Regex ContigNameRegex();

    [GeneratedRegex("^[0-9a-f]{32}$")]
    private static partial Regex Md5Regex();

    [GeneratedRegex(@"^([0-9]+|A|R|G|\.)$")]
    private static partial Regex NumberRegex();

    private readonly record struct MetaAttribute(string Value, bool Quoted);

    private sealed partial class HeaderValidation(string fileFormat, List<VcfDiagnostic> diagnostics)
    {
        private static readonly string[] FixedColumns =
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"];

        private readonly HashSet<(string Key, string Id)> _ids = new();
        private bool _headerSeen;
        private bool _dataSeen;
        private bool _missingHeaderReported;
        private int _line;

        private void Add(VcfDiagnosticKind kind, string field, string message, bool rejected = false) =>
            diagnostics.Add(new VcfDiagnostic(_line, kind, field, null, rejected, message));

        public void CheckLine(int number, string line)
        {
            _line = number;
            if (number == 1 && !line.StartsWith("##fileformat=", StringComparison.Ordinal))
                Add(VcfDiagnosticKind.InvalidFileFormat, "fileformat", "The first line must be ##fileformat.", rejected: true);

            if (line.StartsWith("##", StringComparison.Ordinal))
            {
                if (_headerSeen || _dataSeen)
                    Add(VcfDiagnosticKind.InvalidMetaLine, "line", "Meta-information lines must precede the #CHROM line.", rejected: true);
                else
                    CheckMeta(line);
            }
            else if (line.StartsWith('#'))
            {
                CheckColumnLine(line);
            }
            else if (!string.IsNullOrWhiteSpace(line))
            {
                _dataSeen = true;
                if (!_headerSeen && !_missingHeaderReported)
                {
                    _missingHeaderReported = true;
                    Add(VcfDiagnosticKind.InvalidHeaderLine, "#CHROM", "A data line precedes the #CHROM line.", rejected: true);
                }
            }
        }

        public void Finish(int lineCount)
        {
            _line = lineCount;
            if (!_headerSeen && !_missingHeaderReported)
                Add(VcfDiagnosticKind.InvalidHeaderLine, "#CHROM", "The #CHROM header line is missing.", rejected: true);
        }

        // VCF 4.3 §1.5: 8 fixed tab-delimited columns, then FORMAT and unique sample names, no trailing tab.
        private void CheckColumnLine(string line)
        {
            if (_headerSeen || _dataSeen)
            {
                Add(VcfDiagnosticKind.InvalidHeaderLine, "#CHROM", "Only one #CHROM line, before the data, is allowed.", rejected: true);
                return;
            }

            _headerSeen = true;
            var names = line.Split('\t');
            if (names.Length < FixedColumns.Length || !names.Take(FixedColumns.Length).SequenceEqual(FixedColumns))
            {
                Add(VcfDiagnosticKind.InvalidHeaderLine, "#CHROM",
                    "The header line must name the tab-delimited columns " + string.Join(' ', FixedColumns) + ".", rejected: true);
                return;
            }

            if (names.Length > 8 && (names[8] != "FORMAT" || names.Length == 9))
                Add(VcfDiagnosticKind.InvalidHeaderLine, "FORMAT", "Column 9 must be FORMAT, followed by sample names.", rejected: true);

            var samples = new HashSet<string>(StringComparer.Ordinal);
            foreach (var sample in names.Skip(9))
            {
                if (sample.Length == 0)
                    Add(VcfDiagnosticKind.InvalidHeaderLine, "sample", "Empty sample name (or trailing tab).", rejected: true);
                else if (!samples.Add(sample))
                    Add(VcfDiagnosticKind.InvalidHeaderLine, sample, $"Sample '{sample}' is repeated.", rejected: true);
            }
        }

        private void CheckMeta(string line)
        {
            int eq = line.IndexOf('=');
            if (eq <= 2 || eq == line.Length - 1)
            {
                Add(VcfDiagnosticKind.InvalidMetaLine, "line", "A meta-information line is ##key=value with a non-empty key and value.");
                return;
            }

            string key = line[2..eq], value = line[(eq + 1)..];
            if (key == "fileformat")
            {
                if (_line != 1)
                    Add(VcfDiagnosticKind.InvalidFileFormat, key, "A single ##fileformat line, the first one, is allowed.", rejected: false);
                else if (!FileFormatRegex().IsMatch(line))
                    Add(VcfDiagnosticKind.InvalidFileFormat, key, $"'{value}' is not VCFvX.Y.");
                return;
            }

            // "##assembly=url" (§1.4.6) and "##pedigreeDB=URL" (§1.4.9); VCF 4.1/4.2 and vcf-validator write the
            // latter as <URL>.
            if (key is "pedigreeDB" or "assembly")
            {
                var url = key == "pedigreeDB" && value is ['<', .., '>'] ? value[1..^1] : value;
                if (value == "<>")
                    Add(VcfDiagnosticKind.InvalidMetaLine, key, $"##{key} has an empty URL.");
                else if (!UrlRegex().IsMatch(url))
                    Add(VcfDiagnosticKind.InvalidMetaValue, key, $"##{key} value '{value}' is not a URL (scheme://…).");
                return;
            }

            if (value[0] != '<')
            {
                if (key is "INFO" or "FORMAT" or "FILTER" or "ALT" or "contig" or "META" or "SAMPLE" or "PEDIGREE")
                    Add(VcfDiagnosticKind.InvalidMetaLine, key, $"##{key} must be a structured <…> line.");
                return;
            }

            if (ParseStructured(value) is not { } attributes)
            {
                Add(VcfDiagnosticKind.InvalidMetaLine, key, $"##{key} is not a well-formed <key=value,…> list.");
                return;
            }

            CheckStructured(key, attributes);
        }

        // §1.4: the default fields come first ("extra fields can be included after the default fields").
        private void CheckOrder(string key, Dictionary<string, MetaAttribute> attributes)
        {
            string[] defaults = key switch
            {
                "INFO" or "FORMAT" => ["ID", "Number", "Type", "Description"],
                "FILTER" or "ALT" => ["ID", "Description"],
                "contig" or "META" or "SAMPLE" => ["ID"],
                // VCF 4.1 / 4.2 write "##PEDIGREE=<Name_0=G0-ID,Name_1=G1-ID,...>", without an ID.
                "PEDIGREE" when !PedigreeWithoutId => ["ID"],
                _ => []
            };

            // Attributes are only added to the dictionary, so it enumerates them in the order written.
            if (defaults.All(attributes.ContainsKey) && !attributes.Keys.Take(defaults.Length).SequenceEqual(defaults))
            {
                Add(VcfDiagnosticKind.InvalidMetaLine, key,
                    $"##{key} must start with {string.Join(", ", defaults)}, in this order.");
            }
        }

        // <k=v,k="v \" w",k=[a, b]>: null when not well-formed or a key repeats.
        private static Dictionary<string, MetaAttribute>? ParseStructured(string value)
        {
            if (value.Length < 2 || value[^1] != '>')
                return null;

            string body = value[1..^1];
            var result = new Dictionary<string, MetaAttribute>(StringComparer.Ordinal);
            int i = 0;
            while (i < body.Length)
            {
                int eq = body.IndexOf('=', i);
                if (eq <= i)
                    return null;
                string name = body[i..eq];
                if (name.IndexOfAny([',', '"']) >= 0 || name.Any(char.IsWhiteSpace))
                    return null;

                i = eq + 1;
                bool quoted = i < body.Length && body[i] == '"';
                int end;
                if (quoted)
                {
                    end = i + 1;
                    while (end < body.Length && body[end] != '"')
                        end += body[end] == '\\' ? 2 : 1;
                    if (end >= body.Length)
                        return null;
                    end++; // past the closing quote
                }
                else
                {
                    // META lines list their Values as [a, b].
                    int close = i < body.Length && body[i] == '[' ? body.IndexOf(']', i) : -1;
                    end = body.IndexOf(',', close < 0 ? i : close);
                    if (end < 0)
                        end = body.Length;
                }

                string text = quoted ? body[(i + 1)..(end - 1)] : body[i..end];
                if (!result.TryAdd(name, new MetaAttribute(text, quoted)))
                    return null;

                if (end < body.Length && (body[end] != ',' || end == body.Length - 1))
                    return null;
                i = end + 1;
            }

            return result;
        }

        private void CheckStructured(string key, Dictionary<string, MetaAttribute> attributes)
        {
            CheckOrder(key, attributes);

            if (key == "PEDIGREE")
                CheckPedigree(attributes);

            if (!attributes.TryGetValue("ID", out var idAttribute) || idAttribute.Value.Length == 0)
            {
                if (key == "PEDIGREE" && PedigreeWithoutId && idAttribute.Value == null)
                    return;

                Add(VcfDiagnosticKind.MissingMetaAttribute, key, $"##{key} has no ID.");
                return;
            }

            string id = idAttribute.Value;
            if (!_ids.Add((key, id)))
                Add(VcfDiagnosticKind.DuplicateMetaId, id, $"##{key} ID '{id}' is repeated.");

            switch (key)
            {
                case "INFO" or "FORMAT":
                    CheckField(key, id, attributes);
                    break;
                case "FILTER" or "ALT":
                    Require(key, id, attributes, "Description");
                    CheckQuoting(key, id, attributes);
                    if (key == "FILTER" && (id == "0" || id.Any(c => char.IsWhiteSpace(c) || c == ';')))
                        Add(VcfDiagnosticKind.InvalidMetaValue, id, $"FILTER ID '{id}' is '0' or holds white space or ';'.");
                    if (key == "ALT" && id.Any(c => char.IsWhiteSpace(c) || c is ',' or '<' or '>'))
                        Add(VcfDiagnosticKind.InvalidMetaValue, id, $"ALT ID '{id}' holds white space, a comma or an angle bracket.");
                    if (key == "ALT" && !HasValidSvType(id, fileFormat))
                        Add(VcfDiagnosticKind.InvalidMetaValue, id, $"ALT ID '{id}' does not start with a structural variant type.");
                    break;
                case "META":
                    // vcf-validator applies these rules to 4.3+ only (4.1/4.2 have no META line).
                    if (IsVersionAtLeast(fileFormat, "VCFv4.3"))
                        CheckMetaLine(id, attributes);
                    break;
                case "SAMPLE":
                    CheckSampleLine(id, attributes);
                    break;
                case "contig":
                    if (!ContigNameRegex().IsMatch(id))
                        Add(VcfDiagnosticKind.InvalidMetaValue, id, $"'{id}' is not a contig name.");
                    if (attributes.TryGetValue("length", out var length) &&
                        !long.TryParse(length.Value, NumberStyles.None, CultureInfo.InvariantCulture, out _))
                        Add(VcfDiagnosticKind.InvalidMetaValue, id, $"contig length '{length.Value}' is not a non-negative integer.");
                    if (attributes.TryGetValue("md5", out var md5) && !Md5Regex().IsMatch(md5.Value))
                        Add(VcfDiagnosticKind.InvalidMetaValue, id, "contig md5 is not 32 lower-case hexadecimal digits.");
                    break;
            }
        }

        private void CheckField(string key, string id, Dictionary<string, MetaAttribute> attributes)
        {
            bool info = key == "INFO";
            if (!(info ? InfoKeyRegex() : FormatKeyRegex()).IsMatch(id))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"'{id}' is not a valid {key} key.");

            bool hasNumber = Require(key, id, attributes, "Number");
            bool hasType = Require(key, id, attributes, "Type");
            Require(key, id, attributes, "Description");
            CheckQuoting(key, id, attributes);

            string number = hasNumber ? attributes["Number"].Value : "";
            string type = hasType ? attributes["Type"].Value : "";
            if (hasNumber && !NumberRegex().IsMatch(number) && !(!info && IsFormatOnlyNumber(number, fileFormat)))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"Number='{number}' is not an integer, A, R, G or '.'.");
            // VCF 4.5: "The ID of all M fields must end with A, C, G, T, U, or N".
            if (!info && number == "M" && IsFormatOnlyNumber(number, fileFormat) && !IsModificationBase(id))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"A Number=M ID ends with A, C, G, T, U or N, not '{id}'.");
            if (hasType && type is not ("Integer" or "Float" or "Character" or "String") && !(info && type == "Flag"))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"Type='{type}' is not allowed in {key}.");
            if (info && type == "Flag" && hasNumber && number != "0")
                Add(VcfDiagnosticKind.InvalidMetaValue, id, "A Flag has Number=0.");

            if (hasNumber && hasType && TryGetReserved(fileFormat, info, id, out var reserved) &&
                ((reserved.Number != "." && reserved.Number != number) || (reserved.Type != "." && reserved.Type != type)))
            {
                Add(VcfDiagnosticKind.ReservedKeyMismatch, id,
                    $"{key} '{id}' is reserved with Number={reserved.Number}, Type={reserved.Type}.");
            }
        }

        private bool Require(string key, string id, Dictionary<string, MetaAttribute> attributes, string name)
        {
            if (attributes.ContainsKey(name))
                return true;
            Add(VcfDiagnosticKind.MissingMetaAttribute, id, $"##{key} '{id}' has no {name}.");
            return false;
        }

        // §1.4: Description and every extra field of these lines is a quoted string (IDX is the BCF dictionary index).
        private void CheckQuoting(string key, string id, Dictionary<string, MetaAttribute> attributes)
        {
            bool field = key is "INFO" or "FORMAT";
            foreach (var (name, attribute) in attributes)
            {
                if (!attribute.Quoted && name is not ("ID" or "IDX") && !(field && name is "Number" or "Type"))
                    Add(VcfDiagnosticKind.InvalidMetaValue, id, $"{name} of ##{key} '{id}' must be a quoted string.");
            }
        }
    }

    #endregion

    private const string Bases = "[ACGTNacgtn]+";
    private const string Mate = @"(<[^\s,<>\[\]:]+>|[^\s,<>\[\]]+):[0-9]+";

    [GeneratedRegex("^" + Bases + "$")]
    private static partial Regex BasesRegex();

    // VCF 4.3 §1.6.1 and §5.4: bases, '*', <ID>, mate breakends (t[p[ t]p] ]p]t [p[t, where t may be '.' for a
    // telomere) and single breakends (.t t.).
    private const string Join = @"(\[" + Mate + @"\[|\]" + Mate + @"\])";

    [GeneratedRegex("^(" + Bases + @"|\*|<[^\s,<>]+>" +
        "|(" + Bases + @"|\.)" + Join + "|" + Join + "(" + Bases + @"|\.)" +
        @"|\." + Bases + "|" + Bases + @"\.)$")]
    private static partial Regex AltRegex();

    // VCF 4.3 §1.6.1 (INFO keys, "1000G" allowed) and §1.6.2 (FORMAT keys).
    [GeneratedRegex(@"^([A-Za-z_][0-9A-Za-z_.]*|1000G)$")]
    private static partial Regex InfoKeyRegex();

    [GeneratedRegex(@"^[A-Za-z_][0-9A-Za-z_.]*$")]
    private static partial Regex FormatKeyRegex();

    // VCF 4.3 §1.3. The specification writes the number as [0-9]*\.?[0-9]+, whose two adjacent digit runs make a
    // long malformed value take quadratic time; ([0-9]+(\.[0-9]+)?|\.[0-9]+) is the same set, matched in one pass.
    [GeneratedRegex(@"^([-+]?([0-9]+(\.[0-9]+)?|\.[0-9]+)([eE][-+]?[0-9]+)?|[-+]?([Ii][Nn][Ff]([Ii][Nn][Ii][Tt][Yy])?|[Nn][Aa][Nn]))$")]
    private static partial Regex FloatRegex();

    [GeneratedRegex(@"^[-+]?[0-9]+$")]
    private static partial Regex IntegerRegex();

    [GeneratedRegex(@"^[/|]?([0-9]+|\.)([/|]([0-9]+|\.))*$")]
    private static partial Regex GenotypeRegex();

    // VCF 4.3 §1.3: the eight smallest 32-bit values are reserved by BCF.
    private const long MinVcfInteger = int.MinValue + 8L;

    private sealed partial class ValidationContext : IDisposable
    {
        private readonly Dictionary<string, (string Number, string Type)> _info = new(StringComparer.Ordinal);
        private readonly Dictionary<string, (string Number, string Type)> _format = new(StringComparer.Ordinal);
        private readonly HashSet<string> _filters = new(StringComparer.Ordinal) { "PASS" };
        private readonly List<VcfDiagnostic> _diagnostics;
        private readonly bool _leadingPhase;
        private readonly bool _probabilityRange;
        private readonly string _version;
        private readonly bool _structuralVariantRules;
        private readonly bool _localAlleles;
        private int _line;

        // Order of the records (§1.6.1) and variants already seen on the current CHROM.
        private readonly HashSet<string> _chroms = new(StringComparer.Ordinal);
        private readonly HashSet<(long Position, string Ref, string Alt)> _variants = new();
        private string? _chrom;
        private int _previousPosition;

        // Bounded memory: while the positions of a CHROM increase, a variant before the current position cannot
        // repeat, so it leaves _variants for a temporary file. An unsorted record brings them all back.
        private readonly PriorityQueue<(long Position, string Ref, string Alt), long> _window = new();
        private readonly bool _boundedMemory;
        private bool _evicting;
        private BinaryWriter? _evicted;

        public ValidationContext(VcfHeader header, List<VcfDiagnostic> diagnostics, bool boundedMemory)
        {
            _boundedMemory = boundedMemory;
            foreach (var f in header.InfoFields) _info[f.Id] = (f.Number, f.Type);
            foreach (var f in header.FormatFields) _format[f.Id] = (f.Number, f.Type);
            foreach (var f in header.FilterFields) _filters.Add(f.Id);
            _diagnostics = diagnostics;
            _version = header.FileFormat;
            _structuralVariantRules = IsVersionAtLeast(header.FileFormat, "VCFv4.4");
            _leadingPhase = IsVersionAtLeast(header.FileFormat, "VCFv4.4");
            _localAlleles = IsVersionAtLeast(header.FileFormat, "VCFv4.5");
            // VCF 4.1 and 4.2 define GP as phred-scaled; from 4.3 it is a probability.
            _probabilityRange = IsVersionAtLeast(header.FileFormat, "VCFv4.3");
        }

        private void Add(VcfDiagnosticKind kind, string field, string message, bool rejected = false, int? sample = null) =>
            _diagnostics.Add(new VcfDiagnostic(_line, kind, field, sample, rejected, message));

        public void CheckLine(int line, string[] fields, int headerColumns)
        {
            _line = line;
            if (fields.Length < 8)
            {
                Add(VcfDiagnosticKind.ColumnCount, "line", $"{fields.Length} columns; 8 are required.", rejected: true);
                return;
            }

            if (headerColumns > 0 && fields.Length != headerColumns)
            {
                // htslib ignores surplus sample columns but refuses a line with too few of them.
                Add(VcfDiagnosticKind.ColumnCount, "line",
                    $"{fields.Length} columns; the #CHROM line has {headerColumns}.",
                    rejected: fields.Length > 8 && fields.Length < headerColumns);
            }

            if (fields[0].Length == 0 || fields[0].Any(char.IsWhiteSpace))
                Add(VcfDiagnosticKind.InvalidChrom, "CHROM", $"'{fields[0]}' is empty or contains white space.");
            bool hasPosition = int.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out int position);
            if (!hasPosition)
                Add(VcfDiagnosticKind.InvalidPosition, "POS", $"'{fields[1]}' is not a non-negative integer.", rejected: true);
            CheckOrder(fields[0], hasPosition ? position : null);

            CheckList(fields[2], "ID", VcfDiagnosticKind.InvalidId);

            if (!BasesRegex().IsMatch(fields[3]))
                Add(VcfDiagnosticKind.InvalidRef, "REF", $"'{fields[3]}' is not a string of A, C, G, T, N.");

            var alts = fields[4] == "." ? [] : fields[4].Split(',');
            foreach (var alt in alts)
            {
                if (!AltRegex().IsMatch(alt))
                    Add(VcfDiagnosticKind.InvalidAlt, "ALT", $"'{alt}' is not a VCF 4.3 allele.");
                else if (alt is ['<', .., '>'] && !HasValidSvType(alt[1..^1], _version))
                    Add(VcfDiagnosticKind.InvalidAlt, "ALT", $"'{alt}' does not start with a structural variant type.");
            }

            CheckAlleles(fields[3], fields[4].Split(','), hasPosition ? position : null);

            if (fields[5] != "." && !FloatRegex().IsMatch(fields[5]))
                Add(VcfDiagnosticKind.InvalidQual, "QUAL", $"'{fields[5]}' is not a Float.");

            CheckList(fields[6], "FILTER", VcfDiagnosticKind.InvalidFilter);
            if (fields[6] != ".")
            {
                foreach (var filter in fields[6].Split(';'))
                {
                    if (filter == "0")
                        Add(VcfDiagnosticKind.InvalidFilter, "FILTER", "'0' is reserved.");
                    else if (!_filters.Contains(filter))
                        Add(VcfDiagnosticKind.UndeclaredField, filter, $"FILTER '{filter}' is not defined in the header.");
                }
            }

            var info = CheckInfo(fields[7], alts.Length);
            if (_version.StartsWith("VCFv4.", StringComparison.Ordinal))
            {
                CheckSvType(info);
                if (!_structuralVariantRules)
                    CheckSvLengthDifference(fields[3], alts, info);
                if (hasPosition && BasesRegex().IsMatch(fields[3]))
                    CheckEnd(position, fields, alts, info);
            }

            if (_structuralVariantRules)
                CheckStructuralVariants(alts, info, fields.Length > 8 ? fields[8].Split(':') : []);
            if (fields.Length > 8)
                CheckSamples(fields, alts.Length, headerColumns);
        }

        // §1.6.1: "All entries for a specific CHROM must form a contiguous block" and "Positions are sorted
        // numerically, in increasing order, within each reference sequence CHROM" (equal positions are allowed).
        // vcf-validator compares an angle-bracketed CHROM "<ID>" as ID (its corpus has "<1>" inside the block of "1").
        private void CheckOrder(string chrom, int? position)
        {
            if (chrom is ['<', .., '>'])
                chrom = chrom[1..^1];

            if (!string.Equals(chrom, _chrom, StringComparison.Ordinal))
            {
                if (!_chroms.Add(chrom))
                    Add(VcfDiagnosticKind.NonContiguousChrom, "CHROM", $"The records of '{chrom}' are not contiguous.");
                _chrom = chrom;
                _previousPosition = 0;
                _variants.Clear();
                _window.Clear();
                _evicted?.BaseStream.SetLength(0);
                _evicting = _boundedMemory;
            }

            if (position is not int current)
                return;
            if (current < _previousPosition)
            {
                Add(VcfDiagnosticKind.UnsortedPosition, "POS", $"Position {current} follows {_previousPosition} on '{chrom}'.");
                Restore();
            }
            else
            {
                _previousPosition = current;
                Evict(current);
            }
        }

        private void Evict(long current)
        {
            while (_window.TryPeek(out var variant, out long position) && position < current)
            {
                _window.Dequeue();
                _variants.Remove(variant);
                _evicted ??= new BinaryWriter(CompressedTextInput.CreateTemporaryFile());
                _evicted.Write(variant.Position);
                _evicted.Write(variant.Ref);
                _evicted.Write(variant.Alt);
            }
        }

        private void Restore()
        {
            if (!_evicting)
                return;

            _evicting = false;
            _window.Clear();
            if (_evicted == null)
                return;

            _evicted.Flush();
            var stream = _evicted.BaseStream;
            stream.Position = 0;
            using (var reader = new BinaryReader(stream, Encoding.UTF8, leaveOpen: true))
            {
                while (stream.Position < stream.Length)
                    _variants.Add((reader.ReadInt64(), reader.ReadString(), reader.ReadString()));
            }

            stream.SetLength(0);
        }

        public void Dispose() => _evicted?.Dispose();

        // Rules of EBI vcf-validator 0.10.2 (Record::check_alternate_allele_structure and the duplicate variant
        // cache). Allele case is not significant (§1.6.1). Symbolic <ID> alleles are not compared: records may list
        // them more than once (SVLEN tells them apart), and vcf-validator only warns.
        private void CheckAlleles(string reference, string[] alts, int? position)
        {
            var seen = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
            foreach (var alt in alts)
            {
                if (alt.Length == 0 || alt[0] == '<')
                    continue;

                if (!seen.Add(alt))
                {
                    Add(VcfDiagnosticKind.DuplicateAltAllele, "ALT", $"Allele '{alt}' is listed twice.");
                }
                else if (string.Equals(alt, reference, StringComparison.OrdinalIgnoreCase))
                {
                    Add(VcfDiagnosticKind.AltEqualsRef, "ALT", $"Allele '{alt}' equals REF.");
                }
                else if (position is int pos)
                {
                    var variant = Trim(pos, reference.ToUpperInvariant(), alt.ToUpperInvariant());
                    if (_variants.Add(variant))
                    {
                        if (_evicting)
                            _window.Enqueue(variant, variant.Position);
                    }
                    else
                    {
                        Add(VcfDiagnosticKind.DuplicateVariant, "ALT",
                            $"Variant {_chrom}:{variant.Position}:{variant.Ref}>{variant.Alt} occurs in an earlier record.");
                    }
                }
            }
        }

        // Removes the shared suffix, then the shared prefix, of REF and ALT (vcf-validator's normalize).
        private static (long Position, string Ref, string Alt) Trim(long position, string reference, string alt)
        {
            int end = 0;
            while (end < reference.Length && end < alt.Length && reference[^(end + 1)] == alt[^(end + 1)])
                end++;
            reference = reference[..^end];
            alt = alt[..^end];

            int start = 0;
            while (start < reference.Length && start < alt.Length && reference[start] == alt[start])
                start++;
            return (position + start, reference[start..], alt[start..]);
        }

        // Every value of AF (vcf-validator) and of GP / CNP (§1.6.2) lies in [0, 1]; non-numbers are a Type matter.
        private void CheckProbabilities(string key, string value, int? sample)
        {
            foreach (var item in value.Split(','))
            {
                if (!FloatRegex().IsMatch(item))
                    continue;

                bool outside = item.Contains("inf", StringComparison.OrdinalIgnoreCase) ||
                    double.TryParse(item, NumberStyles.Float, CultureInfo.InvariantCulture, out double number) &&
                    (number < 0 || number > 1);
                if (outside)
                    Add(VcfDiagnosticKind.ValueOutOfRange, key, $"'{key}' value {item} is not in [0, 1].", sample: sample);
            }
        }

        // vcf-validator: each INFO CIGAR value is a SAM CIGAR string ('*' is not one here; '.' is missing).
        private void CheckCigars(string value)
        {
            foreach (var item in value.Split(','))
            {
                if (item == ".")
                    continue;

                var cigar = DecodePercentEncoding(item);
                if (cigar == "*" || !Cigar.TryParse(cigar, out _, out _))
                    Add(VcfDiagnosticKind.InvalidCigar, "CIGAR", $"'{item}' is not a CIGAR string.");
            }
        }

        // ID and FILTER: ';'-separated, no white space, no repeats.
        private void CheckList(string column, string name, VcfDiagnosticKind kind)
        {
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var item in column.Split(';'))
            {
                if (item.Length == 0 || item.Any(char.IsWhiteSpace))
                    Add(kind, name, $"'{item}' is empty or contains white space.");
                else if (!seen.Add(item))
                    Add(kind, name, $"'{item}' is repeated.");
            }
        }

        private Dictionary<string, string?> CheckInfo(string column, int altCount)
        {
            var info = new Dictionary<string, string?>(StringComparer.Ordinal);
            if (column == ".")
                return info;

            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var part in column.Split(';'))
            {
                int eq = part.IndexOf('=');
                var key = eq < 0 ? part : part[..eq];
                var value = eq < 0 ? null : part[(eq + 1)..];

                if (!InfoKeyRegex().IsMatch(key))
                    Add(VcfDiagnosticKind.InvalidKey, key, $"'{key}' is not a valid INFO key.");
                if (!seen.Add(key))
                    Add(VcfDiagnosticKind.DuplicateKey, key, $"INFO key '{key}' is repeated.");
                info.TryAdd(key, value);

                if (value != null)
                    CheckInfoCharacters(key, value);
                if (value != null && key == "AF")
                    CheckProbabilities(key, value, sample: null);
                else if (value != null && key == "CIGAR")
                    CheckCigars(value);

                if (!_info.TryGetValue(key, out var definition))
                {
                    Add(VcfDiagnosticKind.UndeclaredField, key, $"INFO '{key}' is not defined in the header.");
                }
                else if (definition.Type == "Flag")
                {
                    if (value != null)
                        Add(VcfDiagnosticKind.ValueCount, key, $"Flag '{key}' has a value.");
                }
                else if (value == null)
                {
                    Add(VcfDiagnosticKind.ValueCount, key, $"'{key}' (Type={definition.Type}) has no value.");
                }
                else
                {
                    // Number=G without a genotype: the ploidy is unknown, so haploid and diploid counts pass.
                    CheckValues(key, value, definition, altCount, ploidy: null, sample: null);
                }
            }

            return info;
        }

        private void CheckSamples(string[] fields, int altCount, int headerColumns)
        {
            var keys = fields[8] == "." ? [] : fields[8].Split(':');
            if (fields.Length == 9)
            {
                Add(VcfDiagnosticKind.ColumnCount, "FORMAT", "FORMAT column without sample columns.", rejected: true);
                return;
            }

            var seen = new HashSet<string>(StringComparer.Ordinal);
            for (int k = 0; k < keys.Length; k++)
            {
                var key = keys[k];
                if (!FormatKeyRegex().IsMatch(key))
                    Add(VcfDiagnosticKind.InvalidKey, key, $"'{key}' is not a valid FORMAT key.");
                if (!seen.Add(key))
                    Add(VcfDiagnosticKind.DuplicateKey, key, $"FORMAT key '{key}' is repeated.", rejected: true);
                if (key == "GT" && k > 0)
                    Add(VcfDiagnosticKind.InvalidKey, key, "GT must be the first FORMAT key.");
                if (!_format.ContainsKey(key))
                    Add(VcfDiagnosticKind.UndeclaredField, key, $"FORMAT '{key}' is not defined in the header.");
            }

            int gt = Array.IndexOf(keys, "GT");
            // Surplus sample columns (reported as ColumnCount) are not read.
            int end = headerColumns > 9 ? Math.Min(fields.Length, headerColumns) : fields.Length;
            for (int s = 9; s < end; s++)
            {
                int sample = s - 9;
                var values = fields[s].Split(':');
                if (values.Length > Math.Max(keys.Length, 1))
                {
                    Add(VcfDiagnosticKind.ColumnCount, "FORMAT",
                        $"{values.Length} sample values for {keys.Length} FORMAT keys.", rejected: true, sample: sample);
                }

                int? ploidy = null;
                if (gt >= 0 && gt < values.Length)
                    ploidy = CheckGenotype(values[gt], altCount, sample);
                int? localAlts = _localAlleles ? CheckLocalAlleles(keys, values, altCount, sample) : null;
                if (_localAlleles)
                    CheckBaseModifications(keys, values, fields, sample);

                for (int k = 0; k < keys.Length && k < values.Length; k++)
                {
                    if (_probabilityRange && keys[k] is "GP" or "CNP")
                        CheckProbabilities(keys[k], values[k], sample);
                    // An empty LAA is the empty list (the specification's "0/0::30:0").
                    if (k != gt && !(_localAlleles && keys[k] == "LAA" && values[k].Length == 0) &&
                        _format.TryGetValue(keys[k], out var definition))
                        CheckValues(keys[k], values[k], definition, altCount, ploidy, sample, localAlts);
                }

                if (_structuralVariantRules && gt == 0)
                    CheckPhasing(keys, values, sample);
            }
        }

        // VCF 4.5 base modifications (Number=M): a key with values needs GT, has one value for every base of the
        // genotype's alleles that can carry the modification, and M<id> fractions lie in 0..1.
        private void CheckBaseModifications(string[] keys, string[] values, string[] fields, int sample)
        {
            var alts = fields[4] == "." ? [] : fields[4].Split(',');
            // A reference block's values apply to the bases of the whole block, which the record does not spell out.
            bool referenceBlock = alts.Any(a => a is "<*>" or "<NON_REF>");
            int gt = Array.IndexOf(keys, "GT");
            bool missingGt = false;

            for (int k = 0; k < keys.Length && k < values.Length; k++)
            {
                var key = keys[k];
                if (values[k] is "" or "." || !_format.TryGetValue(key, out var definition) ||
                    definition.Number != "M" || !IsModificationBase(key))
                    continue;

                if (BaseModificationRegex().Match(key) is { Success: true } m && !m.Groups[1].Success)
                    CheckProbabilities(key, values[k], sample);

                if (gt < 0 || gt >= values.Length || values[gt].Length == 0)
                {
                    missingGt = true;
                    continue;
                }

                int count = values[k].Split(',').Length;
                if (!referenceBlock &&
                    ModificationValueCount(values[gt], fields[3], alts, key[^1]) is long expected && count != expected)
                {
                    Add(VcfDiagnosticKind.ValueCount, key,
                        $"'{key}={values[k]}' has {count} values; GT {values[gt]} has {expected} bases that can carry it.",
                        sample: sample);
                }
            }

            if (missingGt)
                Add(VcfDiagnosticKind.InvalidGenotype, "GT", "A base modification field needs GT.", sample: sample);
        }

        // The number of values of one Number=M field: over the GT allele values in order (unphased repeats of an
        // allele are encoded once, at their first occurrence; missing and symbolic alleles and '*' have no bases),
        // the bases of the allele that hold the modified base on either strand; 'N' counts both strands of every
        // base. Null when the number cannot be told (unreadable genotype, a breakend, or an 'N' in the allele).
        private static long? ModificationValueCount(string genotype, string reference, string[] alts, char modified)
        {
            if (!GenotypeRegex().IsMatch(genotype))
                return null;

            var alleles = SplitAlleles(genotype);
            var phased = genotype.Where(c => c is '/' or '|').Select(c => c == '|').ToList();
            // "The first phasing indicator may be omitted and is implicitly defined as / if any phasing indicators
            // are / and | otherwise."
            if (genotype[0] is not ('/' or '|'))
                phased.Insert(0, !genotype.Contains('/'));

            char forward = modified == 'U' ? 'T' : modified;
            char reverse = SequenceExtensions.GetComplementBase(forward);
            var unphased = new HashSet<int>();
            long total = 0;
            for (int i = 0; i < alleles.Length; i++)
            {
                if (alleles[i] == ".")
                    continue;
                if (!int.TryParse(alleles[i], NumberStyles.None, CultureInfo.InvariantCulture, out int a) || a > alts.Length)
                    return null;
                if (!phased[i] && !unphased.Add(a))
                    continue;

                var allele = a == 0 ? reference : alts[a - 1];
                if (allele == "*" || allele.StartsWith('<'))
                    continue;
                if (IsBreakend(allele))
                    return null;

                if (modified == 'N')
                {
                    total += 2L * allele.Length;
                    continue;
                }

                foreach (char c in allele)
                {
                    char upper = char.ToUpperInvariant(c);
                    if (upper == 'N')
                        return null;
                    if (upper == forward || upper == reverse)
                        total++;
                }
            }

            return total;
        }

        private int? CheckGenotype(string genotype, int altCount, int sample)
        {
            // A leading phasing indicator ("|0|1") exists from VCF 4.4 on.
            if (!GenotypeRegex().IsMatch(genotype) || (!_leadingPhase && genotype[0] is '/' or '|'))
            {
                Add(VcfDiagnosticKind.InvalidGenotype, "GT", $"'{genotype}' is not a genotype.", rejected: true, sample: sample);
                return null;
            }

            var alleles = SplitAlleles(genotype);
            foreach (var allele in alleles)
            {
                if (allele != "." && (!int.TryParse(allele, NumberStyles.None, CultureInfo.InvariantCulture, out int a) || a > altCount))
                    Add(VcfDiagnosticKind.InvalidGenotype, "GT", $"Allele {allele} of '{genotype}' does not exist.", sample: sample);
            }

            // A lone '.' says nothing about the ploidy.
            return genotype == "." ? null : alleles.Length;
        }

        private void CheckValues(
            string key, string value, (string Number, string Type) definition, int altCount, int? ploidy, int? sample,
            int? localAlts = null)
        {
            // A single '.' stands for the whole missing field, whatever its Number (VCF 4.3 §1.6.2).
            if (value == ".")
                return;

            var values = value.Split(',');
            bool countOk = definition.Number switch
            {
                "LA" => localAlts is not int la || values.Length == la,
                "LR" => localAlts is not int lr || values.Length == lr + 1,
                "LG" => localAlts is not int lg || (ploidy is int lp
                    ? values.Length == GenotypeCount(lg + 1, lp)
                    : values.Length == lg + 1 || values.Length == GenotypeCount(lg + 1, 2)),
                "A" => values.Length == altCount,
                "R" => values.Length == altCount + 1,
                "P" => ploidy is not int alleles || values.Length == alleles,
                "G" => ploidy is int p
                    ? values.Length == GenotypeCount(altCount + 1, p)
                    : values.Length == altCount + 1 || values.Length == GenotypeCount(altCount + 1, 2),
                _ => !int.TryParse(definition.Number, NumberStyles.None, CultureInfo.InvariantCulture, out int n)
                     || values.Length == n
            };
            if (!countOk)
            {
                Add(VcfDiagnosticKind.ValueCount, key,
                    $"'{key}={value}' has {values.Length} values; Number={definition.Number} with {altCount} ALT.",
                    sample: sample);
            }

            foreach (var item in values)
            {
                if (item == ".")
                    continue;

                bool typeOk = definition.Type switch
                {
                    "Integer" => IntegerRegex().IsMatch(item) &&
                                 long.TryParse(item, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long i) &&
                                 i is >= MinVcfInteger and <= int.MaxValue,
                    "Float" => FloatRegex().IsMatch(item),
                    "Character" => DecodePercentEncoding(item).Length == 1,
                    _ => true
                };
                if (!typeOk)
                {
                    // htslib sets an unreadable INFO number to missing but refuses one in a sample column.
                    bool rejected = sample != null && item.Length > 0 &&
                        (definition.Type == "Integer" && !IntegerRegex().IsMatch(item) ||
                         definition.Type == "Float" && !double.TryParse(item, NumberStyles.Float, CultureInfo.InvariantCulture, out _)
                                                    && !FloatRegex().IsMatch(item));
                    Add(VcfDiagnosticKind.ValueType, key, $"'{item}' is not a {definition.Type}.", rejected, sample);
                }
            }
        }

        // Number of unordered genotypes of the given ploidy: C(alleles + ploidy - 1, ploidy).
        private static long GenotypeCount(int alleles, int ploidy)
        {
            long count = 1;
            for (int i = 1; i <= ploidy && count < int.MaxValue; i++)
                count = count * (alleles - 1 + i) / i;
            return count;
        }
    }

    #endregion
}
