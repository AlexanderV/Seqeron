using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for GFF3 (General Feature Format), GTF 2.2 (Gene Transfer Format) and GFF2 files.
/// These formats describe gene annotations and other genomic features.
/// </summary>
public static partial class GffParser
{
    #region Records

    /// <summary>Represents a GFF/GTF feature record</summary>
    /// <param name="Attributes">
    /// Column 9 as tag → percent-decoded value text. For a multi-valued GFF3 tag the decoded values are
    /// joined with ',' (so <c>Note=a%2Cb</c> and <c>Note=a,b</c> both read "a,b" here); use
    /// <paramref name="AttributeValues"/> to tell them apart.
    /// </param>
    /// <param name="AttributeValues">
    /// Column 9 as tag → value list. GFF3: the raw value is split on the unescaped ',' and each value is
    /// percent-decoded separately (GFF3 Spec v1.26, column 9). GTF / GFF2: one entry per value of
    /// <c>tag value value…</c>; a repeated tag (GENCODE <c>tag "basic"; tag "CCDS";</c>) appends.
    /// <c>null</c> for records built by hand.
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
    /// <exception cref="FileNotFoundException">The file does not exist (raised on enumeration).</exception>
    public static IEnumerable<GffRecord> ParseFile(string filePath, GffFormat format = GffFormat.Auto)
    {
        using var reader = CompressedTextInput.OpenText(filePath);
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
    private const string Gff3ResolutionDirective = "###";

    /// <summary>
    /// Line loop shared by every entry point. With <see cref="GffFormat.Auto"/> (and
    /// <paramref name="lockFormat"/> false) the dialect is taken from <c>##gff-version</c> and, when the
    /// document has none, from the column-9 syntax of the first feature line that shows one
    /// (<see cref="DetectDialect"/>); until then lines are read as GFF3. An explicit format is never
    /// overridden by the file's directive.
    /// </summary>
    private static IEnumerable<GffRecord> ParseLines(IEnumerable<string> lines, GffFormat format, bool lockFormat)
    {
        var detectedFormat = format;
        bool autoDetect = !lockFormat && format == GffFormat.Auto;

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
                if (autoDetect && TryGetGffVersion(line, out var version))
                {
                    detectedFormat = version.StartsWith('3') ? GffFormat.GFF3 : GffFormat.GFF2;
                    autoDetect = false;
                }
                continue;
            }

            // Skip comments
            if (line[0] == '#')
                continue;

            if (autoDetect && DetectDialect(line) is { } dialect)
            {
                detectedFormat = dialect;
                autoDetect = false;
                gff3 = dialect == GffFormat.GFF3;
            }

            if (gff3)
            {
                if (TryParseGff3Line(line, out var gff3Record))
                    yield return gff3Record;
            }
            else
            {
                var record = ParseLegacyLine(line);
                if (record.HasValue)
                    yield return record.Value;
            }
        }
    }

    private const string GffVersionDirective = "##gff-version";

    private static bool TryGetGffVersion(string line, out string version)
    {
        version = "";
        if (!line.StartsWith(GffVersionDirective, StringComparison.OrdinalIgnoreCase))
            return false;
        version = line[GffVersionDirective.Length..].Trim();
        return version.Length > 0;
    }

    /// <summary>
    /// Dialect shown by one feature line's column 9: GFF3 for <c>tag=value</c>; GTF for
    /// <c>tag value</c> syntax with a <c>gene_id</c>/<c>transcript_id</c> tag; GFF2 for any other
    /// <c>tag value</c> (or bare group name) syntax. <c>null</c> when the line carries no evidence
    /// (fewer than nine columns, or an empty or "." column 9).
    /// </summary>
    private static GffFormat? DetectDialect(string line)
    {
        var fields = line.Split('\t');
        if (fields.Length < 9)
            return null;

        string column = fields[8].Trim();
        if (column.Length == 0 || column == UndefinedField)
            return null;

        int i = 0;
        while (i < column.Length && !char.IsWhiteSpace(column[i]) && column[i] is not (';' or '=' or '"'))
            i++;
        if (i < column.Length && column[i] == '=')
            return GffFormat.GFF3;

        var tags = ParseLegacyAttributes(column);
        return tags.ContainsKey("gene_id") || tags.ContainsKey("transcript_id")
            ? GffFormat.GTF
            : GffFormat.GFF2;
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

    private const string LegacyStrandSymbols = "+-.";

    /// <summary>
    /// One GTF 2.2 / GFF2 feature line. Columns 1–3 are literal (neither format has percent
    /// escaping). start/end are positive integers with start ≤ end, score "." or a number, strand
    /// one of <c>+ - .</c>, frame "." or 0/1/2 (GTF2.2 field definitions; UCSC format3/4). Column 9 may
    /// be absent (GFF2 attributes are optional). Returns null for any other line.
    /// </summary>
    private static GffRecord? ParseLegacyLine(string line)
    {
        var fields = line.Split('\t');
        if (fields.Length < 8)
            return null;

        var invariant = CultureInfo.InvariantCulture;
        if (!int.TryParse(fields[3], NumberStyles.None, invariant, out int start) ||
            !int.TryParse(fields[4], NumberStyles.None, invariant, out int end) ||
            start < 1 || end < start)
            return null;

        double? score = null;
        if (fields[5] != UndefinedField)
        {
            if (!double.TryParse(fields[5], NumberStyles.Float, invariant, out double parsedScore))
                return null;
            score = parsedScore;
        }

        if (fields[6].Length != 1 || !LegacyStrandSymbols.Contains(fields[6][0]))
            return null;

        int? phase = null;
        // A trailing "# comment" may follow the last present column (GTF2.2 "[comments]").
        string frame = fields.Length == 8 ? fields[7].Split('#')[0].TrimEnd() : fields[7];
        if (frame != UndefinedField)
        {
            if (frame.Length != 1 || frame[0] < '0' || frame[0] > '2')
                return null;
            phase = frame[0] - '0';
        }

        var attributeValues = ParseLegacyAttributes(fields.Length > 8 ? string.Join(' ', fields[8..]) : "");
        var attributes = new Dictionary<string, string>(attributeValues.Count, StringComparer.OrdinalIgnoreCase);
        foreach (var (tag, values) in attributeValues)
            attributes[tag] = string.Join(',', values);

        return new GffRecord(fields[0], fields[1], fields[2], start, end, score, fields[6][0], phase,
            attributes, attributeValues);
    }

    /// <summary>
    /// Column 9 of GTF 2.2 / GFF2: ';'-terminated <c>tag value [value…]</c> attributes, free text in
    /// double quotes (which may contain ';' and '#'), '#' outside quotes starts a comment (GTF2.2;
    /// same tokenisation as BioPerl <c>Bio::Tools::GFF</c>). A <c>tag=value</c> token (GFF3-style
    /// attribute in a version-2 file) is read as a percent-decoded pair. Tags are case-insensitive.
    /// </summary>
    private static Dictionary<string, IReadOnlyList<string>> ParseLegacyAttributes(string column)
    {
        var result = new Dictionary<string, IReadOnlyList<string>>(StringComparer.OrdinalIgnoreCase);
        var tokens = new List<(string Text, bool Quoted)>();
        var token = new StringBuilder();
        if (column.Trim() == UndefinedField)
            return result;

        void EndToken()
        {
            if (token.Length > 0)
                tokens.Add((token.ToString(), false));
            token.Clear();
        }

        void EndAttribute()
        {
            EndToken();
            if (tokens.Count == 0)
                return;

            string tag = tokens[0].Text;
            IEnumerable<string> values = tokens.Skip(1).Select(t => t.Text);
            int eq = tokens[0].Quoted ? -1 : tag.IndexOf('=');
            if (eq > 0)
            {
                string first = tag[(eq + 1)..];
                tag = DecodeGff3Field(tag[..eq]);
                var rest = string.Join(' ', values.Prepend(first).Where(v => v.Length > 0));
                values = new[] { DecodeGff3Field(rest) };
            }

            if (!result.TryGetValue(tag, out var list))
                result[tag] = list = new List<string>();
            ((List<string>)list).AddRange(values);
            tokens.Clear();
        }

        int position = 0;
        while (position < column.Length)
        {
            char c = column[position];
            if (c == '"')
            {
                EndToken();
                int close = column.IndexOf('"', position + 1);
                if (close < 0)
                    close = column.Length; // unterminated quote: the rest is the value
                tokens.Add((column[(position + 1)..close], true));
                position = close;
            }
            else if (c == '#')
                break;
            else if (c == ';')
                EndAttribute();
            else if (char.IsWhiteSpace(c))
                EndToken();
            else
                token.Append(c);

            position++;
        }

        EndAttribute();
        return result;
    }

    #endregion

    #endregion

    #region Document (directives and ##FASTA section)

    /// <summary>A <c>##sequence-region seqid start end</c> directive (GFF3 Spec v1.26).</summary>
    public readonly record struct SequenceRegion(string Seqid, int Start, int End);

    /// <summary>A whole GFF document: features plus the directives and sequences that accompany them.</summary>
    /// <param name="Version">Text of <c>##gff-version</c>, or null.</param>
    /// <param name="SequenceRegions">The well-formed <c>##sequence-region</c> directives.</param>
    /// <param name="Directives">Every other <c>##</c> line, verbatim (<c>###</c> and <c>##FASTA</c> excluded).</param>
    /// <param name="Records">The feature lines.</param>
    /// <param name="Sequences">The sequences after <c>##FASTA</c> (or the implied one).</param>
    public sealed record GffDocument(
        string? Version,
        IReadOnlyList<SequenceRegion> SequenceRegions,
        IReadOnlyList<string> Directives,
        IReadOnlyList<GffRecord> Records,
        IReadOnlyList<FastaRecord> Sequences)
    {
        /// <summary>
        /// The <c>#</c> comment lines and <c>###</c> directives of the annotation section, in file order,
        /// each with its position among <see cref="Records"/>.
        /// </summary>
        public IReadOnlyList<GffDocumentLine> Comments { get; init; } = Array.Empty<GffDocumentLine>();

        /// <summary>
        /// Where the <c>##</c> directives of the annotation section stood (all of <see cref="SequenceRegions"/>
        /// and <see cref="Directives"/>), in file order. <see cref="WriteDocument(TextWriter, GffDocument)"/>
        /// writes a directive at its position while it is still listed in one of those two collections; a listed
        /// directive without a position is written in the header.
        /// </summary>
        public IReadOnlyList<GffDirectiveLine> DirectivePositions { get; init; } = Array.Empty<GffDirectiveLine>();
    }

    /// <summary>A <c>#</c> comment line or a <c>###</c> directive kept by <see cref="ParseDocument"/>.</summary>
    /// <param name="RecordIndex">The line stands before <c>Records[RecordIndex]</c>; <c>Records.Count</c> = after the last record.</param>
    /// <param name="Text">The line, verbatim without trailing white space; it begins with '#'.</param>
    public readonly record struct GffDocumentLine(int RecordIndex, string Text);

    /// <summary>The position of a <c>##</c> directive kept by <see cref="ParseDocument"/>.</summary>
    /// <param name="RecordIndex">The directive stands before <c>Records[RecordIndex]</c>; <c>Records.Count</c> = after the last record.</param>
    /// <param name="CommentIndex">Number of <see cref="GffDocument.Comments"/> entries that precede it.</param>
    /// <param name="Text">The line, verbatim without trailing white space.</param>
    public readonly record struct GffDirectiveLine(int RecordIndex, int CommentIndex, string Text);

    /// <summary>
    /// Parses a complete document. The <c>##FASTA</c> section (GFF3 Spec v1.26; a line beginning with
    /// '&gt;' implies it) is read by <see cref="FastaParser"/> under <paramref name="alphabet"/>. Comment lines
    /// and <c>###</c> directives are kept with their positions in <see cref="GffDocument.Comments"/>, the other
    /// directives' positions in <see cref="GffDocument.DirectivePositions"/>. In a GFF version 2 document
    /// (explicit format, or no <c>##gff-version 3</c> with <see cref="GffFormat.Auto"/>) the
    /// <c>##DNA</c> / <c>##RNA</c> / <c>##Protein name</c> … <c>##end-…</c> sequence blocks of the GFF2
    /// specification are read into <see cref="GffDocument.Sequences"/> (protein blocks as
    /// <see cref="SequenceAlphabet.Protein"/>).
    /// </summary>
    /// <exception cref="ArgumentException">A sequence holds a character outside the alphabet.</exception>
    public static GffDocument ParseDocument(
        string content,
        GffFormat format = GffFormat.Auto,
        SequenceAlphabet alphabet = SequenceAlphabet.IupacNucleotide)
    {
        ArgumentNullException.ThrowIfNull(content);

        string? version = null;
        var regions = new List<SequenceRegion>();
        var directives = new List<string>();
        var annotation = new List<string>();
        var fasta = new StringBuilder();
        var blocks = new List<FastaRecord>();
        bool inFasta = false;

        var lines = new List<string>();
        using (var reader = new StringReader(content))
            lines.AddRange(ReadLines(reader));

        for (int i = 0; i < lines.Count; i++)
        {
            string line = lines[i];
            if (inFasta)
            {
                fasta.Append(line).Append('\n');
            }
            else if (line.StartsWith('>'))
            {
                inFasta = true;
                fasta.Append(line).Append('\n');
            }
            else if (line.TrimEnd() == Gff3FastaDirective)
            {
                inFasta = true;
            }
            else if ((format == GffFormat.GFF2 ||
                      (format == GffFormat.Auto && version?.StartsWith('3') != true)) &&
                     TryReadGff2Sequence(lines, ref i, alphabet, blocks))
            {
                // consumed through its ##end- line
            }
            else
            {
                annotation.Add(line);
                if (!IsDirective(line))
                    continue; // comments and ### are positioned below

                if (TryGetGffVersion(line, out var v))
                    version = v;
                else if (TryParseSequenceRegion(line, out var region))
                    regions.Add(region);
                else
                    directives.Add(line.TrimEnd());
            }
        }

        // ParseLines pulls one line at a time and yields its record before pulling the next, so the number
        // of records collected when a comment or directive is pulled is its position.
        var records = new List<GffRecord>();
        var comments = new List<GffDocumentLine>();
        var positions = new List<GffDirectiveLine>();
        IEnumerable<string> Positioned()
        {
            foreach (var line in annotation)
            {
                if (IsDirective(line))
                {
                    if (!TryGetGffVersion(line, out _))
                        positions.Add(new GffDirectiveLine(records.Count, comments.Count, line.TrimEnd()));
                }
                else if (line.StartsWith('#'))
                {
                    comments.Add(new GffDocumentLine(records.Count, line.TrimEnd()));
                }

                yield return line;
            }
        }

        foreach (var record in ParseLines(Positioned(), format, lockFormat: false))
            records.Add(record);

        var sequences = blocks.Concat(FastaParser.Parse(fasta.ToString(), alphabet)).ToList();
        return new GffDocument(version, regions, directives, records, sequences)
        {
            Comments = comments,
            DirectivePositions = positions
        };
    }

    // A "##" line other than "###" (which is positioned like a comment).
    private static bool IsDirective(string line) =>
        line.StartsWith("##", StringComparison.Ordinal) && line.TrimEnd() != Gff3ResolutionDirective;

    private static readonly string[] Gff2SequenceTypes = { "DNA", "RNA", "Protein" };

    // GFF2 specification, "## comment lines for meta information": "##DNA {seqname}", sequence lines
    // prefixed "##", "##end-DNA". An unterminated block is left to the directive handling.
    private static bool TryReadGff2Sequence(
        List<string> lines, ref int index, SequenceAlphabet alphabet, List<FastaRecord> sequences)
    {
        var header = lines[index].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (header.Length != 2 || !header[0].StartsWith("##", StringComparison.Ordinal))
            return false;
        string? type = Gff2SequenceTypes.FirstOrDefault(t => header[0].AsSpan(2).SequenceEqual(t));
        if (type is null)
            return false;

        var sequence = new StringBuilder();
        for (int i = index + 1; i < lines.Count && lines[i].StartsWith("##", StringComparison.Ordinal); i++)
        {
            string body = lines[i][2..].Trim();
            if (body.StartsWith("end-", StringComparison.Ordinal))
            {
                if (!body.AsSpan(4).SequenceEqual(type))
                    return false;
                var blockAlphabet = type == "Protein" && alphabet != SequenceAlphabet.Any
                    ? SequenceAlphabet.Protein
                    : alphabet;
                sequences.AddRange(FastaParser.Parse($">{header[1]}\n{sequence}\n", blockAlphabet));
                index = i;
                return true;
            }

            sequence.Append(body).Append('\n');
        }

        return false;
    }

    private static bool TryParseSequenceRegion(string line, out SequenceRegion region)
    {
        region = default;
        var parts = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (parts.Length != 4 || parts[0] != "##sequence-region" ||
            !int.TryParse(parts[2], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int start) ||
            !int.TryParse(parts[3], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int end) ||
            end < start)
            return false;
        region = new SequenceRegion(DecodeGff3Field(parts[1]), start, end);
        return true;
    }

    /// <summary>
    /// Writes a complete GFF3 document: version, directives, features with the comments, <c>###</c> and
    /// <c>##</c> directives at their positions and, when present, <c>##FASTA</c> with the sequences. A
    /// <c>##sequence-region</c> line or directive without a recorded position is written in the header
    /// (sequence regions first); a position beyond the last record is written after it.
    /// </summary>
    /// <exception cref="ArgumentException">A record or a comment line cannot be written.</exception>
    public static void WriteDocument(TextWriter writer, GffDocument document) =>
        WriteDocument(writer, document, GffFormat.GFF3);

    /// <summary>
    /// Writes a complete document in the chosen format, keeping comments and <c>##</c> lines at their
    /// positions.
    /// <list type="bullet">
    /// <item><description><see cref="GffFormat.GFF3"/> / <see cref="GffFormat.Auto"/>: see
    /// <see cref="WriteDocument(TextWriter, GffDocument)"/>.</description></item>
    /// <item><description><see cref="GffFormat.GTF"/>: GTF2.2 has no directives, but "comments begin with a hash"
    /// and "may occur anywhere in the file", so comment and <c>##</c> lines are kept as comments (no version
    /// line is added). GTF has no sequence section: a document with sequences is rejected.</description></item>
    /// <item><description><see cref="GffFormat.GFF2"/>: <c>##gff-version 2</c>, the same lines, and the sequences
    /// as <c>##DNA</c> / <c>##RNA</c> / <c>##Protein</c> blocks (GFF2 specification; FASTA descriptions have no
    /// place there and are not written).</description></item>
    /// </list>
    /// Records are written as by <see cref="WriteToStream"/>.
    /// </summary>
    /// <exception cref="ArgumentException">A record, line or sequence cannot be written in the format.</exception>
    public static void WriteDocument(TextWriter writer, GffDocument document, GffFormat format)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(document);

        bool gff3 = format is GffFormat.GFF3 or GffFormat.Auto;
        if (format == GffFormat.GTF && document.Sequences.Count > 0)
            throw new ArgumentException("GTF has no sequence section; remove Sequences to write GTF.", nameof(document));

        var comments = document.Comments.OrderBy(c => c.RecordIndex).ToList(); // stable
        foreach (var comment in comments)
        {
            if (comment.Text is null || !comment.Text.StartsWith('#') || !IsSingleLine(comment.Text))
                throw new ArgumentException($"'{comment.Text}' is not a comment or ### line.", nameof(document));
        }

        string Region(SequenceRegion region) => string.Create(CultureInfo.InvariantCulture,
            $"##sequence-region {(gff3 ? EncodeGff3Seqid(region.Seqid) : Literal(region.Seqid, " \t\r\n"))} {region.Start} {region.End}");

        // Directives keep their recorded positions; what has none goes to the header.
        var regions = document.SequenceRegions.ToList();
        var directives = document.Directives.ToList();
        var body = new List<(int RecordIndex, int Order, string Text)>();
        foreach (var position in document.DirectivePositions)
        {
            if (position.Text is null)
                continue;
            if (TryParseSequenceRegion(position.Text, out var region) && regions.Remove(region))
                body.Add((position.RecordIndex, 2 * position.CommentIndex, Region(region)));
            else if (directives.Remove(position.Text))
                body.Add((position.RecordIndex, 2 * position.CommentIndex, position.Text));
        }

        for (int i = 0; i < comments.Count; i++)
            body.Add((comments[i].RecordIndex, 2 * i + 1, comments[i].Text));
        body = body.OrderBy(l => l.RecordIndex).ThenBy(l => l.Order).ToList(); // stable

        var header = regions.Select(Region).Concat(directives).ToList();
        if (header.Concat(body.Select(l => l.Text)).FirstOrDefault(l => !l.StartsWith('#') || !IsSingleLine(l)) is { } invalid)
            throw new ArgumentException($"'{invalid}' is not a directive line.", nameof(document));

        if (gff3)
            writer.WriteLine($"{GffVersionDirective} {(document.Version?.StartsWith('3') == true ? document.Version : "3")}");
        else if (format == GffFormat.GFF2)
            writer.WriteLine($"{GffVersionDirective} 2");
        foreach (var line in header)
            writer.WriteLine(line);

        var hierarchy = format == GffFormat.GTF ? new GtfHierarchy(document.Records) : null;
        int next = 0;
        for (int i = 0; i < document.Records.Count; i++)
        {
            while (next < body.Count && body[next].RecordIndex <= i)
                writer.WriteLine(body[next++].Text);

            var record = document.Records[i];
            if (hierarchy is not null)
            {
                foreach (var ids in hierarchy.Resolve(record))
                    writer.WriteLine(FormatLegacyRecord(record, format, ids));
            }
            else
            {
                writer.WriteLine(gff3 ? FormatGff3Line(record) : FormatLegacyRecord(record, format));
            }
        }

        while (next < body.Count)
            writer.WriteLine(body[next++].Text);

        if (document.Sequences.Count == 0)
            return;

        if (gff3)
        {
            writer.WriteLine(Gff3FastaDirective);
            writer.Write(FastaParser.ToFasta(document.Sequences));
        }
        else
        {
            foreach (var sequence in document.Sequences)
                WriteGff2Sequence(writer, sequence);
        }
    }

    private static bool IsSingleLine(string text) => text.AsSpan().IndexOfAny('\r', '\n') < 0;

    private static void WriteGff2Sequence(TextWriter writer, FastaRecord record)
    {
        const int width = 60;
        ArgumentException.ThrowIfNullOrEmpty(record.Id);
        string name = Literal(record.Id, " \t\r\n");
        string sequence = record.Sequence;

        bool nucleotide = record.Alphabet != SequenceAlphabet.Protein &&
            sequence.All(c => IupacHelper.IsNucleotideCode(char.ToUpperInvariant(c)) || c is 'U' or 'u' or '-');
        bool rna = sequence.AsSpan().IndexOfAny('U', 'u') >= 0 && sequence.AsSpan().IndexOfAny('T', 't') < 0;
        string type = "Protein";
        if (nucleotide)
            type = rna ? "RNA" : "DNA";

        writer.WriteLine($"##{type} {name}");
        for (int i = 0; i < sequence.Length; i += width)
            writer.WriteLine(string.Concat("##", sequence.AsSpan(i, Math.Min(width, sequence.Length - i))));
        writer.WriteLine($"##end-{type}");
    }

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
    /// Filters records by sequence ID. Sequence IDs are compared exactly (case-sensitive).
    /// </summary>
    public static IEnumerable<GffRecord> FilterBySeqid(IEnumerable<GffRecord> records, string seqid)
    {
        return records.Where(r => r.Seqid.Equals(seqid, StringComparison.Ordinal));
    }

    /// <summary>
    /// Filters records by genomic region: features on <paramref name="seqid"/> (exact match) sharing at
    /// least one base with the 1-based closed interval <c>[start, end]</c>.
    /// </summary>
    /// <exception cref="ArgumentException"><paramref name="end"/> is below <paramref name="start"/>.</exception>
    public static IEnumerable<GffRecord> FilterByRegion(
        IEnumerable<GffRecord> records,
        string seqid,
        int start,
        int end)
    {
        if (end < start)
            throw new ArgumentException($"Region end {end} is below start {start}.", nameof(end));

        return records.Where(r =>
            r.Seqid.Equals(seqid, StringComparison.Ordinal) &&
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

    private static readonly HashSet<string> GeneTypes = new(StringComparer.OrdinalIgnoreCase)
    {
        "gene", "ncRNA_gene", "protein_coding_gene", "pseudogene", "transposable_element_gene"
    };

    private static readonly HashSet<string> TranscriptTypes = new(StringComparer.OrdinalIgnoreCase)
    {
        "mRNA", "transcript", "ncRNA", "rRNA", "tRNA", "lnc_RNA", "lncRNA", "miRNA", "snRNA", "snoRNA",
        "scRNA", "SRP_RNA", "RNase_P_RNA", "pseudogenic_transcript", "primary_transcript", "guide_RNA",
        "antisense_RNA", "telomerase_RNA", "Y_RNA", "vault_RNA", "piRNA", "tmRNA"
    };

    /// <summary>
    /// Builds gene → transcript → exon/CDS/UTR models.
    /// <para>
    /// GFF3: the <c>ID</c>/<c>Parent</c> graph (case-sensitive IDs). Every gene-level feature with an ID
    /// is a model; its transcripts are the direct children that are SO transcript types or have children
    /// of their own; exons, CDS and UTRs are collected from all descendants (an exon shared by two
    /// transcripts is listed once per transcript). Lines repeating a gene ID are one gene.
    /// </para>
    /// <para>
    /// GTF (features with <c>gene_id</c> and neither <c>ID</c> nor <c>Parent</c>): grouped by sequence
    /// and <c>gene_id</c>, transcripts by <c>transcript_id</c>; a missing "gene" or "transcript" line is
    /// inferred with the extent of its features (as gffutils does), source ".".
    /// </para>
    /// </summary>
    public static IEnumerable<GeneModel> BuildGeneModels(IEnumerable<GffRecord> records)
    {
        var recordsList = records.ToList();
        foreach (var model in BuildModelsFromParents(recordsList))
            yield return model;
        foreach (var model in BuildModelsFromGeneIds(recordsList))
            yield return model;
    }

    private static IEnumerable<string> ParentsOf(GffRecord record)
    {
        if (!record.Attributes.TryGetValue("Parent", out var parentValue))
            return Array.Empty<string>();

        IEnumerable<string> parents =
            record.AttributeValues is not null && record.AttributeValues.TryGetValue("Parent", out var list)
                ? list
                : parentValue.Split(',');
        return parents.Select(p => p.Trim()).Distinct(StringComparer.Ordinal);
    }

    private static bool IsPart(string type) =>
        type.Equals("exon", StringComparison.OrdinalIgnoreCase) ||
        type.Equals("CDS", StringComparison.OrdinalIgnoreCase) ||
        type.Contains("utr", StringComparison.OrdinalIgnoreCase);

    private static void AddPart(GffRecord record, List<GffRecord> exons, List<GffRecord> cds, List<GffRecord> utrs)
    {
        if (record.Type.Equals("exon", StringComparison.OrdinalIgnoreCase))
            exons.Add(record);
        else if (record.Type.Equals("CDS", StringComparison.OrdinalIgnoreCase))
            cds.Add(record);
        else if (record.Type.Contains("utr", StringComparison.OrdinalIgnoreCase))
            utrs.Add(record);
    }

    private static IEnumerable<GeneModel> BuildModelsFromParents(List<GffRecord> records)
    {
        var childrenByParent = new Dictionary<string, List<GffRecord>>(StringComparer.Ordinal);
        foreach (var record in records)
        {
            foreach (var parent in ParentsOf(record))
            {
                if (!childrenByParent.TryGetValue(parent, out var children))
                    childrenByParent[parent] = children = new List<GffRecord>();
                children.Add(record);
            }
        }

        var geneIds = new HashSet<string>(
            records.Where(r => GeneTypes.Contains(r.Type) && r.Attributes.ContainsKey("ID"))
                .Select(r => r.Attributes["ID"]),
            StringComparer.Ordinal);
        var seen = new HashSet<string>(StringComparer.Ordinal);

        foreach (var gene in records)
        {
            if (!GeneTypes.Contains(gene.Type) ||
                !gene.Attributes.TryGetValue("ID", out var geneId) ||
                ParentsOf(gene).Any(geneIds.Contains) ||
                !seen.Add(geneId))
                continue;

            var transcripts = new List<GffRecord>();
            var exons = new List<GffRecord>();
            var cds = new List<GffRecord>();
            var utrs = new List<GffRecord>();
            // Each ID is expanded once, so a part is listed once per Parent it names: no recursion (a Parent
            // chain may be arbitrarily long) and no walk per path (shared ancestors), and a cycle ends.
            var expanded = new HashSet<string>(StringComparer.Ordinal) { geneId };

            void Visit(GffRecord root)
            {
                var pending = new Stack<GffRecord>();
                pending.Push(root);
                while (pending.TryPop(out var record))
                {
                    AddPart(record, exons, cds, utrs);
                    if (record.Attributes.TryGetValue("ID", out var id) &&
                        childrenByParent.TryGetValue(id, out var children) &&
                        expanded.Add(id))
                    {
                        for (int i = children.Count - 1; i >= 0; i--)
                            pending.Push(children[i]); // pre-order, children in file order
                    }
                }
            }

            if (childrenByParent.TryGetValue(geneId, out var geneChildren))
            {
                foreach (var child in geneChildren)
                {
                    if (!IsPart(child.Type) &&
                        (TranscriptTypes.Contains(child.Type) ||
                         (child.Attributes.TryGetValue("ID", out var childId) && childrenByParent.ContainsKey(childId))))
                        transcripts.Add(child);
                    Visit(child);
                }
            }

            yield return new GeneModel(gene, transcripts, exons, cds, utrs);
        }
    }

    private static IEnumerable<GeneModel> BuildModelsFromGeneIds(List<GffRecord> records)
    {
        var genes = records
            .Where(r => !r.Attributes.ContainsKey("ID") && !r.Attributes.ContainsKey("Parent") &&
                        !string.IsNullOrEmpty(GetAttribute(r, "gene_id")))
            .GroupBy(r => (r.Seqid, GeneId: r.Attributes["gene_id"]));

        foreach (var group in genes)
        {
            var features = group.ToList();
            var transcripts = new List<GffRecord>();
            var exons = new List<GffRecord>();
            var cds = new List<GffRecord>();
            var utrs = new List<GffRecord>();

            foreach (var transcript in features
                         .Where(r => !string.IsNullOrEmpty(GetAttribute(r, "transcript_id")))
                         .GroupBy(r => r.Attributes["transcript_id"], StringComparer.Ordinal))
            {
                var members = transcript.ToList();
                int explicitLine = members.FindIndex(r =>
                    !IsPart(r.Type) && TranscriptTypes.Contains(r.Type));
                transcripts.Add(explicitLine >= 0
                    ? members[explicitLine]
                    : InferFeature("transcript", members, "gene_id", "transcript_id", "gene_name"));
            }

            foreach (var feature in features)
                AddPart(feature, exons, cds, utrs);

            int geneLine = features.FindIndex(r => GeneTypes.Contains(r.Type));
            var gene = geneLine >= 0
                ? features[geneLine]
                : InferFeature("gene", features, "gene_id", "gene_name");

            yield return new GeneModel(gene, transcripts, exons, cds, utrs);
        }
    }

    private static GffRecord InferFeature(string type, List<GffRecord> members, params string[] tags)
    {
        var attributes = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        foreach (var tag in tags)
        {
            if (members[0].Attributes.TryGetValue(tag, out var value))
                attributes[tag] = value;
        }

        char strand = members.All(m => m.Strand == members[0].Strand) ? members[0].Strand : '.';
        return new GffRecord(members[0].Seqid, UndefinedField, type,
            members.Min(m => m.Start), members.Max(m => m.End), null, strand, null, attributes);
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
    /// Writes GFF records to a TextWriter.
    /// <list type="bullet">
    /// <item><description><see cref="GffFormat.GFF3"/> / <see cref="GffFormat.Auto"/>:
    /// <c>##gff-version 3</c> and <see cref="FormatGff3Line(GffRecord)"/> lines.</description></item>
    /// <item><description><see cref="GffFormat.GTF"/> (GTF 2.2): no header; <c>gene_id</c> and
    /// <c>transcript_id</c> first, every value quoted and terminated by ';', one space between
    /// attributes; a multi-valued tag is repeated. For records linked by GFF3 <c>ID</c>/<c>Parent</c> the two
    /// identifiers are derived from that hierarchy as <c>gffread -T</c> does (the whole
    /// <paramref name="records"/> sequence is read first), and a line with several parent transcripts is
    /// written once per transcript; otherwise the record's own attributes are written ("" when absent).
    /// A gene line without a <c>transcript_id</c> has none (Ensembl / GENCODE).
    /// </description></item>
    /// <item><description><see cref="GffFormat.GFF2"/>: <c>##gff-version 2</c>;
    /// <c>tag "value" "value"; tag "value"</c>.</description></item>
    /// </list>
    /// GTF and GFF2 have no escaping and no '?' strand ('?' is written as ".").
    /// </summary>
    /// <exception cref="ArgumentException">A record cannot be represented in the chosen format.</exception>
    public static void WriteToStream(TextWriter writer, IEnumerable<GffRecord> records, GffFormat format = GffFormat.GFF3)
    {
        bool gff3 = format is GffFormat.GFF3 or GffFormat.Auto;

        // Write header
        if (gff3)
            writer.WriteLine($"{GffVersionDirective} 3");
        else if (format == GffFormat.GFF2)
            writer.WriteLine($"{GffVersionDirective} 2");

        if (format == GffFormat.GTF)
        {
            var list = records.ToList();
            var hierarchy = new GtfHierarchy(list);
            foreach (var record in list)
            {
                foreach (var ids in hierarchy.Resolve(record))
                    writer.WriteLine(FormatLegacyRecord(record, format, ids));
            }

            return;
        }

        foreach (var record in records)
        {
            writer.WriteLine(gff3 ? FormatGff3Line(record) : FormatLegacyRecord(record, format));
        }
    }

    private static string Literal(string value, string forbidden)
    {
        if (value.AsSpan().IndexOfAny(forbidden) >= 0)
            throw new ArgumentException($"'{value}' cannot be written: GTF/GFF2 have no escaping.", nameof(value));
        return value;
    }

    private static string FormatLegacyRecord(GffRecord record, GffFormat format, GtfIds ids = default)
    {
        var invariant = CultureInfo.InvariantCulture;
        ArgumentException.ThrowIfNullOrEmpty(record.Seqid);
        ArgumentException.ThrowIfNullOrEmpty(record.Type);
        if (record.Start < 1 || record.End < record.Start)
            throw new ArgumentException($"Interval {record.Start}..{record.End} is not a 1-based start <= end interval.", nameof(record));
        if (record.Phase is < 0 or > 2)
            throw new ArgumentException($"Frame {record.Phase} is not 0, 1 or 2.", nameof(record));
        if (!Gff3StrandSymbols.Contains(record.Strand))
            throw new ArgumentException($"Strand '{record.Strand}' is not allowed.", nameof(record));

        var line = string.Join('\t',
            Literal(record.Seqid, "\t\r\n"),
            string.IsNullOrEmpty(record.Source) ? UndefinedField : Literal(record.Source, "\t\r\n"),
            Literal(record.Type, "\t\r\n"),
            record.Start.ToString(invariant),
            record.End.ToString(invariant),
            record.Score?.ToString("G", invariant) ?? UndefinedField,
            record.Strand == '?' ? UndefinedField : record.Strand.ToString(),
            record.Phase?.ToString(invariant) ?? UndefinedField);

        var pairs = AttributePairs(record);
        if (format == GffFormat.GTF)
            pairs = GtfAttributePairs(record.Type, pairs, ids);

        var attributes = new List<string>();
        foreach (var (tag, values) in pairs)
        {
            if (tag.Length == 0 || tag.Any(c => char.IsWhiteSpace(c) || c is ';' or '"' or '#' or '='))
                throw new ArgumentException($"'{tag}' is not a valid GTF/GFF2 attribute name.", nameof(record));

            var quoted = values.Select(v => $"\"{Literal(v, "\"\t\r\n")}\"").ToList();
            if (format == GffFormat.GTF)
                attributes.AddRange((quoted.Count == 0 ? new List<string> { "\"\"" } : quoted).Select(v => $"{tag} {v};"));
            else
                attributes.Add(string.Join(' ', quoted.Prepend(tag)) + ";");
        }

        return attributes.Count == 0 ? line : line + '\t' + string.Join(' ', attributes);
    }

    /// <summary>
    /// The record's tags with their value lists: the list in <see cref="GffRecord.AttributeValues"/> when
    /// its joined text still equals the tag's <see cref="GffRecord.Attributes"/> text, else that text.
    /// </summary>
    private static List<KeyValuePair<string, IReadOnlyList<string>>> AttributePairs(GffRecord record)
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

        return pairs;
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
    public static string FormatGff3Line(GffRecord record) =>
        FormatGff3Line(record.Seqid, record.Source, record.Type, record.Start, record.End,
            record.Score, record.Strand, record.Phase, AttributePairs(record));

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
    /// Extracts the sequence of a feature from its landmark sequence (1-based closed coordinates, clipped
    /// to the reference). A '-' strand feature is reverse-complemented with the canonical IUPAC complement
    /// and every base keeps its case, as <c>bedtools getfasta -s</c> does
    /// (<see cref="BedParser.ExtractSequence(BedParser.BedRecord, string)"/>).
    /// </summary>
    public static string ExtractSequence(GffRecord record, string referenceSequence) =>
        ExtractSequence(record, referenceSequence, circular: false);

    /// <summary>
    /// As <see cref="ExtractSequence(GffRecord, string)"/>; with <paramref name="circular"/> the landmark
    /// is circular and a feature crossing the origin (GFF3: <c>end = origin-relative end + landmark
    /// length</c>) wraps around.
    /// </summary>
    public static string ExtractSequence(GffRecord record, string referenceSequence, bool circular)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            return "";

        int end = record.End;
        if (circular && end > referenceSequence.Length && record.Start <= referenceSequence.Length)
        {
            // Append the wrapped part; a feature is at most one turn of the circle here.
            int wrap = Math.Min(end - referenceSequence.Length, referenceSequence.Length);
            referenceSequence += referenceSequence[..wrap];
        }

        return BedParser.ExtractSequence(
            new BedParser.BedRecord(record.Seqid, record.Start - 1, end, Strand: record.Strand),
            referenceSequence);
    }

    /// <summary>
    /// Merges overlapping and adjacent features (<c>bedtools merge</c> on the GFF intervals).
    /// </summary>
    public static IEnumerable<GffRecord> MergeOverlapping(IEnumerable<GffRecord> records) =>
        MergeOverlapping(records, maxDistance: 0, strandSpecific: false);

    /// <summary>
    /// Merges features the way <c>bedtools merge</c> does (same clustering as
    /// <see cref="BedParser.MergeOverlapping(IEnumerable{BedParser.BedRecord}, int, bool)"/>).
    /// </summary>
    /// <param name="records">Input features.</param>
    /// <param name="maxDistance">bedtools <c>-d</c>: maximum gap in bases between merged features
    /// (0 = overlapping or adjacent).</param>
    /// <param name="strandSpecific">bedtools <c>-s</c>: merge per strand; features not on '+' or '-' are left out.</param>
    /// <returns>Sorted by sequence ID (ordinal) and start. A feature merged with nothing is returned
    /// unchanged. A merged feature keeps what all members share: source (else "."), type (else
    /// "region"), strand (else '.') and identical attributes; score and phase are undefined.</returns>
    public static IEnumerable<GffRecord> MergeOverlapping(
        IEnumerable<GffRecord> records,
        int maxDistance,
        bool strandSpecific = false)
    {
        ArgumentNullException.ThrowIfNull(records);

        var input = strandSpecific ? records.Where(r => r.Strand is '+' or '-') : records;
        return input
            .GroupBy(r => (r.Seqid, Strand: strandSpecific ? r.Strand : '.'))
            .SelectMany(g => BedParser.ClusterIntervals(g, r => r.Start - 1, r => r.End, maxDistance))
            .Select(Combine)
            .OrderBy(r => r.Seqid, StringComparer.Ordinal)
            .ThenBy(r => r.Start)
            .ThenBy(r => r.End)
            .ThenBy(r => r.Strand);
    }

    private static GffRecord Combine((long Start, long End, List<GffRecord> Members) cluster)
    {
        var members = cluster.Members;
        var first = members[0];
        if (members.Count == 1)
            return first;

        var attributes = first.Attributes
            .Where(kv => members.All(m => m.Attributes.TryGetValue(kv.Key, out var v) && v == kv.Value))
            .ToDictionary(kv => kv.Key, kv => kv.Value, StringComparer.Ordinal);

        return new GffRecord(
            first.Seqid,
            members.All(m => m.Source == first.Source) ? first.Source : UndefinedField,
            members.All(m => m.Type == first.Type) ? first.Type : "region",
            (int)cluster.Start + 1,
            (int)cluster.End,
            null,
            members.All(m => m.Strand == first.Strand) ? first.Strand : '.',
            null,
            attributes);
    }

    #endregion
}
