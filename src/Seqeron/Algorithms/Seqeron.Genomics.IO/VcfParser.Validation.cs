using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO;

// Percent encoding (VCF 4.3 §1.2) and opt-in validation against VCF 4.3 §1.3-§1.6 and §5.4.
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
        /// <summary>A reserved INFO or FORMAT key is declared with another Number or Type than VCF 4.3 gives it.</summary>
        ReservedKeyMismatch,
        /// <summary>The <c>#CHROM</c> header line is missing, repeated, not the first non-meta line or malformed.</summary>
        InvalidHeaderLine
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
    /// Validates a VCF file (plain or gzip/BGZF); see <see cref="Validate(string)"/>.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    public static IReadOnlyList<VcfDiagnostic> ValidateFile(string filePath) => Validate(ReadText(filePath));

    /// <summary>
    /// Checks VCF content against VCF 4.3. Header (§1.4, §1.5): <c>##fileformat</c> first, well-formed
    /// meta-information lines, the required attributes and value rules of INFO, FORMAT, FILTER, ALT, contig and
    /// other structured lines, unique IDs, the reserved key definitions (files declaring VCFv4.3) and the
    /// <c>#CHROM</c> line. Data lines: fixed columns, REF/ALT alphabet and syntax, INFO/FORMAT/FILTER
    /// declarations, value counts (<c>Number</c>) and types (<c>Type</c>), and genotypes.
    /// Parsing is not affected: <see cref="Parse"/> stays lenient and keeps values as written. An empty
    /// result means that no violation was found.
    /// </summary>
    public static IReadOnlyList<VcfDiagnostic> Validate(string content)
    {
        var diagnostics = new List<VcfDiagnostic>();
        if (string.IsNullOrEmpty(content))
            return diagnostics;

        using var reader = new StringReader(content);
        var header = ParseHeader(reader, out _);
        var context = new ValidationContext(header, diagnostics);

        var headerCheck = new HeaderValidation(header.FileFormat, diagnostics);
        using var lines = new StringReader(content);
        int number = 0;
        int columns = 0;
        while (lines.ReadLine() is { } line)
        {
            number++;
            headerCheck.CheckLine(number, line);
            if (line.StartsWith("#CHROM", StringComparison.Ordinal))
                columns = line.Split('\t').Length;
            else if (!string.IsNullOrWhiteSpace(line) && line[0] != '#')
                context.CheckLine(number, line.Split('\t'), columns);
        }

        headerCheck.Finish(number);
        return diagnostics;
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

    // Reserved keys: VCF 4.3 tables "Reserved INFO keys" / "Reserved genotype keys" and the structural-variant
    // keys of §3 and §4 ("key Number Type"). Keys that EBI vcf-validator 0.10.2 does not check (INFO SB and MQ,
    // FORMAT PP) are left out; a '.' Number admits any declared Number, as that tool does.
    private static readonly Dictionary<string, (string Number, string Type)> ReservedInfo = ReservedKeys(
        "AA 1 String,AC A Integer,AD R Integer,ADF R Integer,ADR R Integer,AF A Float,AN 1 Integer,BQ 1 Float," +
        "CIGAR A String,DB 0 Flag,DP 1 Integer,END 1 Integer,H2 0 Flag,H3 0 Flag,MQ0 1 Integer," +
        "NS 1 Integer,SOMATIC 0 Flag,VALIDATED 0 Flag,1000G 0 Flag," +
        "IMPRECISE 0 Flag,NOVEL 0 Flag,SVTYPE 1 String,SVLEN . Integer,CIPOS 2 Integer,CIEND 2 Integer," +
        "HOMLEN . Integer,HOMSEQ . String,BKPTID . String,MEINFO 4 String,METRANS 4 String,DGVID 1 String," +
        "DBVARID 1 String,DBRIPID 1 String,MATEID . String,PARID 1 String,EVENT 1 String,CILEN 2 Integer," +
        "DPADJ . Integer,CN 1 Integer,CNADJ . Integer,CICN 2 Integer,CICNADJ . Integer");

    private static readonly Dictionary<string, (string Number, string Type)> ReservedFormat = ReservedKeys(
        "AD R Integer,ADF R Integer,ADR R Integer,DP 1 Integer,EC A Integer,FT 1 String,GL G Float,GP G Float," +
        "GQ 1 Integer,GT 1 String,HQ 2 Integer,MQ 1 Integer,PL G Integer,PQ 1 Integer,PS 1 Integer," +
        "CN 1 Integer,CNQ 1 Float,CNL G Float,CNP G Float,NQ 1 Integer,HAP 1 Integer,AHAP 1 Integer");

    private static Dictionary<string, (string Number, string Type)> ReservedKeys(string table) =>
        table.Split(',').Select(e => e.Split(' '))
            .ToDictionary(e => e[0], e => (e[1], e[2]), StringComparer.Ordinal);

    private readonly record struct MetaAttribute(string Value, bool Quoted);

    private sealed class HeaderValidation(string fileFormat, List<VcfDiagnostic> diagnostics)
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

            // §1.4.9: "##pedigreeDB=URL"; VCF 4.2 and the reference validator also take the URL in angle brackets.
            if (key is "pedigreeDB" or "assembly" && (value[0] != '<' || value[^1] == '>'))
            {
                if (value == "<>")
                    Add(VcfDiagnosticKind.InvalidMetaLine, key, $"##{key} has an empty URL.");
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
                "contig" or "META" or "SAMPLE" or "PEDIGREE" => ["ID"],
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

            if (!attributes.TryGetValue("ID", out var idAttribute) || idAttribute.Value.Length == 0)
            {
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
            if (hasNumber && !NumberRegex().IsMatch(number))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"Number='{number}' is not an integer, A, R, G or '.'.");
            if (hasType && type is not ("Integer" or "Float" or "Character" or "String") && !(info && type == "Flag"))
                Add(VcfDiagnosticKind.InvalidMetaValue, id, $"Type='{type}' is not allowed in {key}.");
            if (info && type == "Flag" && hasNumber && number != "0")
                Add(VcfDiagnosticKind.InvalidMetaValue, id, "A Flag has Number=0.");

            if (fileFormat == "VCFv4.3" && hasNumber && hasType &&
                (info ? ReservedInfo : ReservedFormat).TryGetValue(id, out var reserved) &&
                ((reserved.Number != "." && reserved.Number != number) || reserved.Type != type))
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

    private sealed class ValidationContext
    {
        private readonly Dictionary<string, (string Number, string Type)> _info = new(StringComparer.Ordinal);
        private readonly Dictionary<string, (string Number, string Type)> _format = new(StringComparer.Ordinal);
        private readonly HashSet<string> _filters = new(StringComparer.Ordinal) { "PASS" };
        private readonly List<VcfDiagnostic> _diagnostics;
        private readonly bool _leadingPhase;
        private int _line;

        public ValidationContext(VcfHeader header, List<VcfDiagnostic> diagnostics)
        {
            foreach (var f in header.InfoFields) _info[f.Id] = (f.Number, f.Type);
            foreach (var f in header.FormatFields) _format[f.Id] = (f.Number, f.Type);
            foreach (var f in header.FilterFields) _filters.Add(f.Id);
            _diagnostics = diagnostics;
            _leadingPhase = header.FileFormat.StartsWith("VCFv4.", StringComparison.Ordinal) &&
                            string.CompareOrdinal(header.FileFormat, "VCFv4.4") >= 0;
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
            if (!int.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out _))
                Add(VcfDiagnosticKind.InvalidPosition, "POS", $"'{fields[1]}' is not a non-negative integer.", rejected: true);

            CheckList(fields[2], "ID", VcfDiagnosticKind.InvalidId);

            if (!BasesRegex().IsMatch(fields[3]))
                Add(VcfDiagnosticKind.InvalidRef, "REF", $"'{fields[3]}' is not a string of A, C, G, T, N.");

            var alts = fields[4] == "." ? [] : fields[4].Split(',');
            foreach (var alt in alts)
            {
                if (!AltRegex().IsMatch(alt))
                    Add(VcfDiagnosticKind.InvalidAlt, "ALT", $"'{alt}' is not a VCF 4.3 allele.");
            }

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

            CheckInfo(fields[7], alts.Length);
            if (fields.Length > 8)
                CheckSamples(fields, alts.Length, headerColumns);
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

        private void CheckInfo(string column, int altCount)
        {
            if (column == ".")
                return;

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

                for (int k = 0; k < keys.Length && k < values.Length; k++)
                {
                    if (k != gt && _format.TryGetValue(keys[k], out var definition))
                        CheckValues(keys[k], values[k], definition, altCount, ploidy, sample);
                }
            }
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
            string key, string value, (string Number, string Type) definition, int altCount, int? ploidy, int? sample)
        {
            // A single '.' stands for the whole missing field, whatever its Number (VCF 4.3 §1.6.2).
            if (value == ".")
                return;

            var values = value.Split(',');
            bool countOk = definition.Number switch
            {
                "A" => values.Length == altCount,
                "R" => values.Length == altCount + 1,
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
