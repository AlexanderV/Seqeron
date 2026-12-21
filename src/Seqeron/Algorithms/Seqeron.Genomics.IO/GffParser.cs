using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for GFF3 (General Feature Format) and GTF (Gene Transfer Format) files.
/// These formats describe gene annotations and other genomic features.
/// </summary>
public static class GffParser
{
    #region Records

    /// <summary>Represents a GFF/GTF feature record</summary>
    /// <param name="Attributes">
    /// Column 9 as tag → percent-decoded value text. For a multi-valued GFF3 tag the decoded values are
    /// joined with ',' (so <c>Note=a%2Cb</c> and <c>Note=a,b</c> both read "a,b" here); use
    /// <paramref name="AttributeValues"/> to tell them apart.
    /// </param>
    /// <param name="AttributeValues">
    /// GFF3 only: column 9 as tag → value list (the raw value is split on the unescaped ',' and each
    /// value is percent-decoded separately; GFF3 Spec v1.26, column 9). <c>null</c> for GTF/GFF2 records
    /// and for records built by hand.
    /// </param>
    public readonly record struct GffRecord(
        string Seqid,
        string Source,
        string Type,
        int Start,
        int End,
        double? Score,
        char Strand,
        int? Phase,
        IReadOnlyDictionary<string, string> Attributes,
        IReadOnlyDictionary<string, IReadOnlyList<string>>? AttributeValues = null);

    /// <summary>GFF file format version</summary>
    public enum GffFormat
    {
        GFF3,
        GTF,
        GFF2,
        Auto
    }

    /// <summary>Hierarchical gene model</summary>
    public readonly record struct GeneModel(
        GffRecord Gene,
        IReadOnlyList<GffRecord> Transcripts,
        IReadOnlyList<GffRecord> Exons,
        IReadOnlyList<GffRecord> CDS,
        IReadOnlyList<GffRecord> UTRs);

    #endregion

    #region Parsing Methods

    /// <summary>
    /// Parses GFF/GTF records from a file.
    /// </summary>
    public static IEnumerable<GffRecord> ParseFile(string filePath, GffFormat format = GffFormat.Auto)
    {
        if (string.IsNullOrEmpty(filePath) || !File.Exists(filePath))
            yield break;

        using var reader = new StreamReader(filePath);
        foreach (var record in Parse(reader, format))
        {
            yield return record;
        }
    }

    /// <summary>
    /// Parses GFF/GTF records from text content.
    /// </summary>
    public static IEnumerable<GffRecord> Parse(string content, GffFormat format = GffFormat.Auto)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        using var reader = new StringReader(content);
        foreach (var record in Parse(reader, format))
        {
            yield return record;
        }
    }

    /// <summary>
    /// Parses GFF/GTF records from a TextReader.
    /// </summary>
    public static IEnumerable<GffRecord> Parse(TextReader reader, GffFormat format = GffFormat.Auto)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ParseLines(ReadLines(reader), format, lockFormat: false);
    }

    private static IEnumerable<string> ReadLines(TextReader reader)
    {
        string? line;
        while ((line = reader.ReadLine()) != null)
            yield return line;
    }

    /// <summary>
    /// Parses the feature lines of a GFF3 document (Sequence Ontology GFF3 Spec v1.26) from already
    /// split lines. A <c>##gff-version</c> directive does not change the format here; use
    /// <see cref="Parse(TextReader, GffFormat)"/> for version-driven detection.
    /// <para>
    /// Blank lines, <c>#</c> comments and <c>##</c> directives are skipped; a trailing CR is not part of
    /// the last column; the annotation section ends at <c>##FASTA</c> or at a line beginning with
    /// <c>&gt;</c> (the implied ##FASTA directive). A malformed feature line (see
    /// <see cref="TryParseGff3Line"/>) is skipped without aborting the parse — the library's
    /// parser-wide convention.
    /// </para>
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    public static IEnumerable<GffRecord> ParseGff3(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        return ParseLines(lines, GffFormat.GFF3, lockFormat: true);
    }

    private const string Gff3FastaDirective = "##FASTA";

    private static IEnumerable<GffRecord> ParseLines(IEnumerable<string> lines, GffFormat format, bool lockFormat)
    {
        var detectedFormat = format;

        foreach (var rawLine in lines)
        {
            if (rawLine is null)
                continue;

            string line = rawLine.EndsWith('\r') ? rawLine[..^1] : rawLine;

            // Skip empty lines
            if (string.IsNullOrWhiteSpace(line))
                continue;

            bool gff3 = detectedFormat is GffFormat.GFF3 or GffFormat.Auto;

            // End of the annotation section: explicit ##FASTA or the implied one ('>' line).
            if (gff3 && (line[0] == '>' || line.TrimEnd() == Gff3FastaDirective))
                yield break;

            // Handle directives
            if (line.StartsWith("##", StringComparison.Ordinal))
            {
                if (!lockFormat && line.StartsWith("##gff-version", StringComparison.OrdinalIgnoreCase))
                {
                    var versionPart = line.AsSpan("##gff-version".Length).Trim();
                    if (versionPart.Length > 0 && versionPart[0] == '3')
                        detectedFormat = GffFormat.GFF3;
                    else
                        detectedFormat = GffFormat.GFF2;
                }
                continue;
            }

            // Skip comments
            if (line[0] == '#')
                continue;

            if (gff3)
            {
                if (TryParseGff3Line(line, out var gff3Record))
                    yield return gff3Record;
            }
            else
            {
                var record = ParseLegacyLine(line, detectedFormat);
                if (record.HasValue)
                    yield return record.Value;
            }
        }
    }

    #region GFF3 line parser

    private const int Gff3ColumnCount = 9;
    private const string Gff3StrandSymbols = "+-.?";

    /// <summary>
    /// The GFF3 undefined-field placeholder: "Undefined fields are replaced with the '.' character"
    /// (Sequence Ontology GFF3 Spec v1.26, column-definition preamble).
    /// </summary>
    public const string UndefinedField = ".";

    /// <summary>
    /// Parses one GFF3 feature line (Sequence Ontology GFF3 Spec v1.26). Returns false — and leaves
    /// <paramref name="record"/> default — for a line that is not a valid feature line; this is the
    /// same acceptance rule as GenomeTools <c>gt gff3validator</c>:
    /// exactly nine tab-separated columns; start and end positive integers with start ≤ end; score
    /// "." or a floating-point number; strand one of <c>+ - . ?</c>; phase "." or one of
    /// <c>0 1 2</c>; column 9 "." (or empty) or ';'-separated tag=value pairs with non-empty tag and
    /// value and no tag repeated. A CDS line with phase "." is accepted (the spec requires a phase for
    /// CDS, <c>gt gff3validator</c> accepts it too).
    /// <para>
    /// Decoding: columns 1–3 and every tag and value are RFC 3986 percent-decoded. The first '='
    /// separates tag from value; surrounding whitespace of a tag is dropped, value text is kept
    /// verbatim ("unescaped spaces are allowed within fields"); each value list is split on the
    /// unescaped ',' before decoding, so <c>Parent=a,b</c> is two values and <c>Note=a%2Cb</c> is one.
    /// Numbers are parsed culture-invariantly. Coordinates stay in GFF3 space (1-based, inclusive).
    /// </para>
    /// The caller is responsible for skipping blank, comment and directive lines.
    /// </summary>
    public static bool TryParseGff3Line(string line, out GffRecord record)
    {
        record = default;
        if (line is null)
            return false;

        string[] parts = line.Split('\t');
        if (parts.Length != Gff3ColumnCount)
            return false;

        var invariant = CultureInfo.InvariantCulture;

        // Columns 4/5: "positive 1-based integer coordinates … Start is always less than or equal to end".
        if (!int.TryParse(parts[3], NumberStyles.None, invariant, out int start) ||
            !int.TryParse(parts[4], NumberStyles.None, invariant, out int end) ||
            start < 1 || end < start)
            return false;

        double? score = null;
        if (parts[5] != UndefinedField)
        {
            if (!double.TryParse(parts[5], NumberStyles.Float, invariant, out double parsedScore))
                return false;
            score = parsedScore;
        }

        // Column 7: one of '+', '-', '.', '?'.
        if (parts[6].Length != 1 || !Gff3StrandSymbols.Contains(parts[6][0]))
            return false;
        char strand = parts[6][0];

        // Column 8: "The phase is one of the integers 0, 1, or 2" ('.' when undefined).
        int? phase = null;
        if (parts[7] != UndefinedField)
        {
            if (parts[7].Length != 1 || parts[7][0] < '0' || parts[7][0] > '2')
                return false;
            phase = parts[7][0] - '0';
        }

        if (!TryParseGff3Attributes(parts[8], out var attributeValues))
            return false;

        var attributes = new Dictionary<string, string>(attributeValues.Count, StringComparer.Ordinal);
        foreach (var (tag, values) in attributeValues)
            attributes[tag] = string.Join(',', values);

        record = new GffRecord(
            DecodeGff3Field(parts[0]), DecodeGff3Field(parts[1]), DecodeGff3Field(parts[2]),
            start, end, score, strand, phase, attributes, attributeValues);
        return true;
    }

    /// <summary>
    /// Splits GFF3 column 9 into tag → decoded value list. Returns false — as
    /// <c>gt gff3validator</c> does — for a token that is not tag=value, an empty tag or value, or
    /// a tag that occurs twice (multiple values of one tag must be comma-separated in a single
    /// tag=value pair).
    /// </summary>
    private static bool TryParseGff3Attributes(
        string column,
        out Dictionary<string, IReadOnlyList<string>> attributeValues)
    {
        attributeValues = new Dictionary<string, IReadOnlyList<string>>(StringComparer.Ordinal);
        if (column == UndefinedField)
            return true;

        foreach (string pair in column.Split(';'))
        {
            // Empty tokens come from a trailing ';' or "; " separators and carry nothing.
            if (string.IsNullOrWhiteSpace(pair))
                continue;

            // Every token must be tag=value with a non-empty tag and value.
            int eqPos = pair.IndexOf('=');
            if (eqPos < 0 || eqPos == pair.Length - 1)
                return false;

            string tag = DecodeGff3Field(pair[..eqPos].Trim());
            if (tag.Length == 0)
                return false;

            string[] values = pair[(eqPos + 1)..].Split(',');
            for (int i = 0; i < values.Length; i++)
                values[i] = DecodeGff3Field(values[i]);

            if (!attributeValues.TryAdd(tag, values))
                return false;
        }

        return true;
    }

    /// <summary>RFC 3986 percent-decoding of one GFF3 field (GFF3 Spec v1.26, "Description of the Format").</summary>
    public static string DecodeGff3Field(string value) => Uri.UnescapeDataString(value);

    #endregion

    #region Legacy (GTF / GFF2) line parser

    private static GffRecord? ParseLegacyLine(string line, GffFormat format)
    {
        var fields = line.Split('\t');
        if (fields.Length < 8)
            return null;

        var seqid = DecodeGff3Field(fields[0]);
        var source = DecodeGff3Field(fields[1]);
        var type = DecodeGff3Field(fields[2]);

        if (!int.TryParse(fields[3], NumberStyles.Integer, CultureInfo.InvariantCulture, out int start))
            return null;
        if (!int.TryParse(fields[4], NumberStyles.Integer, CultureInfo.InvariantCulture, out int end))
            return null;

        double? score = null;
        if (fields[5] != "." &&
            double.TryParse(fields[5], NumberStyles.Float, CultureInfo.InvariantCulture, out double s))
            score = s;

        char strand = fields[6].Length > 0 ? fields[6][0] : '.';

        int? phase = null;
        if (fields[7] != "." && int.TryParse(fields[7], NumberStyles.Integer, CultureInfo.InvariantCulture, out int p))
            phase = p;

        var attributes = fields.Length > 8
            ? ParseLegacyAttributes(fields[8], format)
            : new Dictionary<string, string>();

        return new GffRecord(seqid, source, type, start, end, score, strand, phase, attributes);
    }

    private static Dictionary<string, string> ParseLegacyAttributes(string attrString, GffFormat format)
    {
        // GTF / GFF2 keep the historical lenient reading: case-insensitive tags.
        var attributes = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);

        if (string.IsNullOrWhiteSpace(attrString))
            return attributes;

        var parts = attrString.Split(';', StringSplitOptions.RemoveEmptyEntries);
        foreach (var part in parts)
        {
            if (format == GffFormat.GTF)
            {
                // GTF format: key "value"; key "value";
                var trimmed = part.Trim();
                var spaceIdx = trimmed.IndexOf(' ');
                if (spaceIdx > 0)
                {
                    var key = trimmed[..spaceIdx].Trim();
                    var value = trimmed[(spaceIdx + 1)..].Trim().Trim('"');
                    attributes[key] = value;
                }
            }
            else
            {
                // GFF2 as read so far: key=value
                var eqIdx = part.IndexOf('=');
                if (eqIdx > 0)
                {
                    var key = DecodeGff3Field(part[..eqIdx].Trim());
                    var value = DecodeGff3Field(part[(eqIdx + 1)..].Trim());
                    attributes[key] = value;
                }
            }
        }

        return attributes;
    }

    #endregion

    #endregion

    #region Filtering Methods

    /// <summary>
    /// Filters records by feature type.
    /// </summary>
    public static IEnumerable<GffRecord> FilterByType(IEnumerable<GffRecord> records, params string[] types)
    {
        var typeSet = new HashSet<string>(types, StringComparer.OrdinalIgnoreCase);
        return records.Where(r => typeSet.Contains(r.Type));
    }

    /// <summary>
    /// Filters records by sequence ID.
    /// </summary>
    public static IEnumerable<GffRecord> FilterBySeqid(IEnumerable<GffRecord> records, string seqid)
    {
        return records.Where(r => r.Seqid.Equals(seqid, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>
    /// Filters records by genomic region.
    /// </summary>
    public static IEnumerable<GffRecord> FilterByRegion(
        IEnumerable<GffRecord> records,
        string seqid,
        int start,
        int end)
    {
        return records.Where(r =>
            r.Seqid.Equals(seqid, StringComparison.OrdinalIgnoreCase) &&
            r.Start <= end && r.End >= start);
    }

    /// <summary>
    /// Gets all gene features.
    /// </summary>
    public static IEnumerable<GffRecord> GetGenes(IEnumerable<GffRecord> records)
    {
        return FilterByType(records, "gene");
    }

    /// <summary>
    /// Gets all exon features.
    /// </summary>
    public static IEnumerable<GffRecord> GetExons(IEnumerable<GffRecord> records)
    {
        return FilterByType(records, "exon");
    }

    /// <summary>
    /// Gets all CDS features.
    /// </summary>
    public static IEnumerable<GffRecord> GetCDS(IEnumerable<GffRecord> records)
    {
        return FilterByType(records, "CDS");
    }

    #endregion

    #region Gene Model Building

    /// <summary>
    /// Builds hierarchical gene models from GFF records.
    /// </summary>
    public static IEnumerable<GeneModel> BuildGeneModels(IEnumerable<GffRecord> records)
    {
        var recordsList = records.ToList();

        // Index records by Parent attribute
        var childrenByParent = new Dictionary<string, List<GffRecord>>(StringComparer.OrdinalIgnoreCase);
        var recordsById = new Dictionary<string, GffRecord>(StringComparer.OrdinalIgnoreCase);

        foreach (var record in recordsList)
        {
            if (record.Attributes.TryGetValue("ID", out var id))
            {
                recordsById[id] = record;
            }

            if (record.Attributes.TryGetValue("Parent", out var parentValue))
            {
                IEnumerable<string> parents =
                    record.AttributeValues is not null && record.AttributeValues.TryGetValue("Parent", out var parentList)
                        ? parentList
                        : parentValue.Split(',');
                foreach (var parent in parents)
                {
                    var trimmed = parent.Trim();
                    if (!childrenByParent.ContainsKey(trimmed))
                        childrenByParent[trimmed] = new List<GffRecord>();
                    childrenByParent[trimmed].Add(record);
                }
            }
        }

        // Find top-level genes
        var genes = recordsList.Where(r =>
            r.Type.Equals("gene", StringComparison.OrdinalIgnoreCase)).ToList();

        foreach (var gene in genes)
        {
            if (!gene.Attributes.TryGetValue("ID", out var geneId))
                continue;

            var transcripts = new List<GffRecord>();
            var exons = new List<GffRecord>();
            var cds = new List<GffRecord>();
            var utrs = new List<GffRecord>();

            // Get direct children of gene
            if (childrenByParent.TryGetValue(geneId, out var geneChildren))
            {
                foreach (var child in geneChildren)
                {
                    var type = child.Type.ToLowerInvariant();

                    if (type == "mrna" || type == "transcript" || type == "ncrna")
                    {
                        transcripts.Add(child);

                        // Get children of transcript
                        if (child.Attributes.TryGetValue("ID", out var transcriptId) &&
                            childrenByParent.TryGetValue(transcriptId, out var transcriptChildren))
                        {
                            foreach (var tChild in transcriptChildren)
                            {
                                var tType = tChild.Type.ToLowerInvariant();
                                if (tType == "exon")
                                    exons.Add(tChild);
                                else if (tType == "cds")
                                    cds.Add(tChild);
                                else if (tType.Contains("utr"))
                                    utrs.Add(tChild);
                            }
                        }
                    }
                    else if (type == "exon")
                        exons.Add(child);
                    else if (type == "cds")
                        cds.Add(child);
                    else if (type.Contains("utr"))
                        utrs.Add(child);
                }
            }

            yield return new GeneModel(gene, transcripts, exons, cds, utrs);
        }
    }

    /// <summary>
    /// Gets attribute value from a record.
    /// </summary>
    public static string? GetAttribute(GffRecord record, string attributeName)
    {
        return record.Attributes.TryGetValue(attributeName, out var value) ? value : null;
    }

    /// <summary>
    /// Gets gene name from a record.
    /// </summary>
    public static string? GetGeneName(GffRecord record)
    {
        return GetAttribute(record, "gene_name") ??
               GetAttribute(record, "Name") ??
               GetAttribute(record, "gene_id") ??
               GetAttribute(record, "ID");
    }

    #endregion

    #region Statistics

    /// <summary>
    /// Calculates statistics for GFF records.
    /// </summary>
    public static GffStatistics CalculateStatistics(IEnumerable<GffRecord> records)
    {
        var recordsList = records.ToList();
        var featureTypeCounts = recordsList
            .GroupBy(r => r.Type, StringComparer.OrdinalIgnoreCase)
            .ToDictionary(g => g.Key, g => g.Count());

        var seqids = recordsList.Select(r => r.Seqid).Distinct().ToList();
        var sources = recordsList.Select(r => r.Source).Distinct().ToList();

        int geneCount = recordsList.Count(r =>
            r.Type.Equals("gene", StringComparison.OrdinalIgnoreCase));
        int exonCount = recordsList.Count(r =>
            r.Type.Equals("exon", StringComparison.OrdinalIgnoreCase));

        return new GffStatistics(
            recordsList.Count,
            featureTypeCounts,
            seqids,
            sources,
            geneCount,
            exonCount);
    }

    /// <summary>GFF file statistics</summary>
    public readonly record struct GffStatistics(
        int TotalFeatures,
        IReadOnlyDictionary<string, int> FeatureTypeCounts,
        IReadOnlyList<string> SequenceIds,
        IReadOnlyList<string> Sources,
        int GeneCount,
        int ExonCount);

    #endregion

    #region Writing

    /// <summary>
    /// Writes GFF records to a file (UTF-8 without a byte-order mark).
    /// </summary>
    public static void WriteToFile(string filePath, IEnumerable<GffRecord> records, GffFormat format = GffFormat.GFF3)
    {
        using var writer = new StreamWriter(filePath, false, new UTF8Encoding(encoderShouldEmitUTF8Identifier: false));
        WriteToStream(writer, records, format);
    }

    /// <summary>
    /// Writes GFF records to a TextWriter. GFF3 output goes through <see cref="FormatGff3Line(GffRecord)"/>
    /// (spec-complete encoding; throws <see cref="ArgumentException"/> for a record that has no GFF3
    /// representation).
    /// </summary>
    public static void WriteToStream(TextWriter writer, IEnumerable<GffRecord> records, GffFormat format = GffFormat.GFF3)
    {
        // Write header
        if (format == GffFormat.GFF3)
            writer.WriteLine("##gff-version 3");

        foreach (var record in records)
        {
            writer.WriteLine(format == GffFormat.GFF3 || format == GffFormat.Auto
                ? FormatGff3Line(record)
                : FormatLegacyRecord(record, format));
        }
    }

    private static string FormatLegacyRecord(GffRecord record, GffFormat format)
    {
        var invariant = CultureInfo.InvariantCulture;
        var sb = new StringBuilder();

        sb.Append(EncodeGff3Field(record.Seqid)).Append('\t');
        sb.Append(EncodeGff3Field(record.Source)).Append('\t');
        sb.Append(EncodeGff3Field(record.Type)).Append('\t');
        sb.Append(record.Start.ToString(invariant)).Append('\t');
        sb.Append(record.End.ToString(invariant)).Append('\t');
        sb.Append(record.Score?.ToString("G", invariant) ?? UndefinedField).Append('\t');
        sb.Append(record.Strand).Append('\t');
        sb.Append(record.Phase?.ToString(invariant) ?? UndefinedField).Append('\t');

        if (record.Attributes.Count > 0)
        {
            var attrs = new List<string>();
            foreach (var (key, value) in record.Attributes)
            {
                if (format == GffFormat.GTF)
                    attrs.Add($"{key} \"{value}\"");
                else
                    attrs.Add($"{EncodeGff3Field(key, attributeReserved: true)}={EncodeGff3Field(value, attributeReserved: true)}");
            }
            sb.Append(string.Join(format == GffFormat.GTF ? "; " : ";", attrs));
            if (format == GffFormat.GTF)
                sb.Append(';');
        }

        return sb.ToString();
    }

    #endregion

    #region GFF3 line encoder

    /// <summary>
    /// Formats one GFF3 feature line (nine tab-separated columns, no trailing newline) from a record.
    /// For each tag in <see cref="GffRecord.AttributeValues"/> whose joined values equal the tag's
    /// <see cref="GffRecord.Attributes"/> text the value list is written (so a parsed multi-value tag
    /// round-trips); every other tag is written as one value ("," inside it is percent-encoded). A tag
    /// with an empty value is omitted (the parser rejects it), and "." is written when no tag remains.
    /// </summary>
    /// <exception cref="ArgumentException">The record has no GFF3 representation (see the other overload).</exception>
    public static string FormatGff3Line(GffRecord record)
    {
        var pairs = new List<KeyValuePair<string, IReadOnlyList<string>>>();
        foreach (var (tag, value) in record.Attributes)
        {
            if (record.AttributeValues is not null &&
                record.AttributeValues.TryGetValue(tag, out var list) &&
                list is not null && string.Join(',', list) == value)
                pairs.Add(new(tag, list));
            else
                pairs.Add(new(tag, new[] { value }));
        }

        return FormatGff3Line(record.Seqid, record.Source, record.Type, record.Start, record.End,
            record.Score, record.Strand, record.Phase, pairs);
    }

    /// <summary>
    /// Formats one GFF3 feature line (Sequence Ontology GFF3 Spec v1.26).
    /// <para>
    /// Encoding: tab, newline, CR, '%' and control characters are percent-encoded in every column,
    /// "no other characters may be encoded"; in column 9 tags and values also encode ';', '=', '&amp;'
    /// and ','; column 1 (seqid) encodes every character outside <c>[a-zA-Z0-9.:^*$@!+_?-|]</c>
    /// (UTF-8 bytes). A null or empty source is written as "."; a null value in
    /// <paramref name="attributes"/> or an empty value is skipped, a tag left with no value is
    /// omitted, and "." is written when no tag remains. Numbers are written culture-invariantly.
    /// </para>
    /// </summary>
    /// <exception cref="ArgumentException">
    /// <paramref name="seqid"/> or <paramref name="type"/> is null or empty, <paramref name="strand"/>
    /// is not one of <c>+ - . ?</c>, <paramref name="start"/> is below 1 or <paramref name="end"/> is
    /// below <paramref name="start"/>, or <paramref name="phase"/> is not 0, 1 or 2.
    /// </exception>
    public static string FormatGff3Line(
        string seqid, string? source, string type, int start, int end,
        double? score, char strand, int? phase,
        IEnumerable<KeyValuePair<string, IReadOnlyList<string>>> attributes)
    {
        ArgumentException.ThrowIfNullOrEmpty(seqid);
        ArgumentException.ThrowIfNullOrEmpty(type);
        ArgumentNullException.ThrowIfNull(attributes);
        if (!Gff3StrandSymbols.Contains(strand))
            throw new ArgumentException($"Strand '{strand}' is not allowed; GFF3 column 7 allows only '+', '-', '.', '?'.", nameof(strand));
        if (start < 1 || end < start)
            throw new ArgumentException($"Interval {start}..{end} has no GFF3 representation (positive 1-based start <= end).", nameof(start));
        if (phase is < 0 or > 2)
            throw new ArgumentException($"Phase {phase} is not allowed; GFF3 column 8 is 0, 1, 2 or '.'.", nameof(phase));

        var invariant = CultureInfo.InvariantCulture;
        var pairs = new List<string>();
        foreach (var (tag, values) in attributes)
        {
            if (string.IsNullOrEmpty(tag) || values is null)
                continue;
            var encoded = values
                .Where(v => !string.IsNullOrEmpty(v))
                .Select(v => EncodeGff3Field(v, attributeReserved: true))
                .ToList();
            if (encoded.Count > 0)
                pairs.Add($"{EncodeGff3Field(tag, attributeReserved: true)}={string.Join(',', encoded)}");
        }

        return string.Join('\t',
            EncodeGff3Seqid(seqid),
            string.IsNullOrEmpty(source) ? UndefinedField : EncodeGff3Field(source),
            EncodeGff3Field(type),
            start.ToString(invariant),
            end.ToString(invariant),
            score.HasValue ? score.Value.ToString(invariant) : UndefinedField,
            strand.ToString(),
            phase.HasValue ? phase.Value.ToString(invariant) : UndefinedField,
            pairs.Count == 0 ? UndefinedField : string.Join(';', pairs));
    }

    /// <summary>
    /// Percent-encodes a GFF3 field per the GFF3 Specification v1.26: tab (%09), newline (%0A),
    /// CR (%0D), percent (%25) and control characters (%00–%1F, %7F) everywhere; with
    /// <paramref name="attributeReserved"/> also the column-9 reserved characters
    /// ';' (%3B), '=' (%3D), '&amp;' (%26), ',' (%2C). "No other characters may be encoded" —
    /// in particular spaces stay literal ("unescaped spaces are allowed within fields").
    /// </summary>
    public static string EncodeGff3Field(string value, bool attributeReserved = false)
    {
        ArgumentNullException.ThrowIfNull(value);
        var sb = new StringBuilder(value.Length);
        foreach (char c in value)
        {
            bool encode = c < 0x20 || c == 0x7F || c == '%'
                || (attributeReserved && c is ';' or '=' or '&' or ',');
            if (encode)
                sb.Append('%').Append(((int)c).ToString("X2", CultureInfo.InvariantCulture));
            else
                sb.Append(c);
        }
        return sb.ToString();
    }

    /// <summary>
    /// Encodes GFF3 column 1: "IDs may contain any characters, but must escape any characters not
    /// in the set [a-zA-Z0-9.:^*$@!+_?-|]. In particular, IDs may not contain unescaped whitespace
    /// and must not begin with an unescaped '&gt;'" (GFF3 Spec v1.26). Characters outside the set
    /// are written as the percent-encoded bytes of their UTF-8 form (RFC 3986 §2.1).
    /// </summary>
    public static string EncodeGff3Seqid(string seqId)
    {
        ArgumentNullException.ThrowIfNull(seqId);
        var sb = new StringBuilder(seqId.Length);
        Span<byte> utf8 = stackalloc byte[4];
        foreach (Rune rune in seqId.EnumerateRunes())
        {
            if (rune.IsAscii && IsGff3SeqidChar((char)rune.Value))
            {
                sb.Append((char)rune.Value);
                continue;
            }

            int count = rune.EncodeToUtf8(utf8);
            for (int i = 0; i < count; i++)
                sb.Append('%').Append(utf8[i].ToString("X2", CultureInfo.InvariantCulture));
        }
        return sb.ToString();
    }

    private static bool IsGff3SeqidChar(char c) =>
        char.IsAsciiLetterOrDigit(c) || ".:^*$@!+_?-|".Contains(c);

    #endregion

    #region Utility Methods

    /// <summary>
    /// Extracts sequence for a feature from reference genome.
    /// </summary>
    public static string ExtractSequence(GffRecord record, string referenceSequence)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            return "";

        int start = Math.Max(0, record.Start - 1); // GFF is 1-based
        int end = Math.Min(referenceSequence.Length, record.End);

        if (start >= end)
            return "";

        var sequence = referenceSequence[start..end];

        // Reverse complement if on minus strand
        if (record.Strand == '-')
        {
            return new DnaSequence(sequence).ReverseComplement().Sequence;
        }

        return sequence;
    }

    /// <summary>
    /// Merges overlapping features.
    /// </summary>
    public static IEnumerable<GffRecord> MergeOverlapping(IEnumerable<GffRecord> records)
    {
        var sorted = records
            .OrderBy(r => r.Seqid)
            .ThenBy(r => r.Start)
            .ToList();

        if (sorted.Count == 0)
            yield break;

        var current = sorted[0];

        for (int i = 1; i < sorted.Count; i++)
        {
            var next = sorted[i];

            if (next.Seqid == current.Seqid &&
                next.Start <= current.End + 1)
            {
                // Merge
                current = new GffRecord(
                    current.Seqid,
                    current.Source,
                    current.Type,
                    current.Start,
                    Math.Max(current.End, next.End),
                    null,
                    current.Strand,
                    null,
                    current.Attributes);
            }
            else
            {
                yield return current;
                current = next;
            }
        }

        yield return current;
    }

    #endregion
}

