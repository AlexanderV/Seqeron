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
        InvalidGenotype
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
    /// Checks the data lines of VCF content against VCF 4.3: fixed columns, REF/ALT alphabet and syntax,
    /// INFO/FORMAT/FILTER declarations, value counts (<c>Number</c>) and types (<c>Type</c>), and genotypes.
    /// Parsing is not affected: <see cref="Parse"/> stays lenient and keeps values as written. An empty
    /// result means that no violation was found; the header lines themselves are not checked.
    /// </summary>
    public static IReadOnlyList<VcfDiagnostic> Validate(string content)
    {
        var diagnostics = new List<VcfDiagnostic>();
        if (string.IsNullOrEmpty(content))
            return diagnostics;

        using var reader = new StringReader(content);
        var header = ParseHeader(reader, out _);
        var context = new ValidationContext(header, diagnostics);

        using var lines = new StringReader(content);
        int number = 0;
        int columns = 0;
        while (lines.ReadLine() is { } line)
        {
            number++;
            if (line.StartsWith("#CHROM", StringComparison.Ordinal))
                columns = line.Split('\t').Length;
            else if (!string.IsNullOrWhiteSpace(line) && line[0] != '#')
                context.CheckLine(number, line.Split('\t'), columns);
        }

        return diagnostics;
    }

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
