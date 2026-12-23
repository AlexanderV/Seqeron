using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for GenBank flat file format (.gb, .gbk, .genbank).
/// Supports parsing of sequence records with annotations, features, and references.
/// </summary>
public static partial class GenBankParser
{
    #region Records

    /// <summary>Represents a complete GenBank record</summary>
    public readonly record struct GenBankRecord(
        string Locus,
        int SequenceLength,
        string MoleculeType,
        string Topology,
        string Division,
        DateTime? Date,
        string Definition,
        string Accession,
        string Version,
        IReadOnlyList<string> Keywords,
        string Organism,
        string Taxonomy,
        IReadOnlyList<Reference> References,
        IReadOnlyList<Feature> Features,
        string Sequence,
        IReadOnlyDictionary<string, string> AdditionalFields)
    {
        private readonly IReadOnlyList<string>? _accessions;
        private readonly IReadOnlyList<string>? _dbLinks;
        private readonly string? _lengthUnit;

        /// <summary>Primary accession followed by the secondary accessions of the ACCESSION line(s).</summary>
        public IReadOnlyList<string> Accessions
        {
            get => _accessions ?? (string.IsNullOrEmpty(Accession) ? Array.Empty<string>() : new[] { Accession });
            init => _accessions = value;
        }

        /// <summary>Unit of the LOCUS length: "bp", or "aa" for protein records.</summary>
        public string LengthUnit
        {
            get => _lengthUnit ?? "bp";
            init => _lengthUnit = value;
        }

        /// <summary>Legacy NCBI GI number from the VERSION line, or null.</summary>
        public string? GenInfoIdentifier { get; init; }

        /// <summary>DBLINK cross-references, one entry per line (e.g. "BioProject: PRJNA230512").</summary>
        public IReadOnlyList<string> DbLinks
        {
            get => _dbLinks ?? Array.Empty<string>();
            init => _dbLinks = value;
        }

        /// <summary>DBSOURCE text (protein records), or null.</summary>
        public string? DbSource { get; init; }

        /// <summary>COMMENT text with its line breaks, or null.</summary>
        public string? Comment { get; init; }

        /// <summary>Free-format text of the SOURCE line (abbreviated / common organism name), or null.</summary>
        public string? SourceName { get; init; }

        private readonly IReadOnlyList<FlatFileDiagnostic>? _diagnostics;

        /// <summary>
        /// The CONTIG join() of a CON-division record, continuation lines joined, or null.
        /// <see cref="AssembleContig"/> builds its sequence.
        /// </summary>
        public string? Contig { get; init; }

        /// <summary>
        /// Non-fatal inconsistencies, e.g. a LOCUS length that differs from the ORIGIN sequence
        /// (Biopython warns "Expected sequence length"). Empty for a consistent record.
        /// </summary>
        public IReadOnlyList<FlatFileDiagnostic> Diagnostics
        {
            get => _diagnostics ?? Array.Empty<FlatFileDiagnostic>();
            init => _diagnostics = value;
        }
    }

    /// <summary>Literature reference</summary>
    public readonly record struct Reference(
        int Number,
        string Authors,
        string Title,
        string Journal,
        string PubMed,
        int? BaseFrom,
        int? BaseTo)
    {
        /// <summary>CONSRTM (collective author) line, or null.</summary>
        public string? Consortium { get; init; }

        /// <summary>Obsolete MEDLINE identifier, or null.</summary>
        public string? Medline { get; init; }

        /// <summary>REMARK line, or null.</summary>
        public string? Remark { get; init; }

        /// <summary>Full parenthesised text of the REFERENCE line, e.g. "bases 1 to 10; 20 to 30" or "sites".</summary>
        public string? BaseRange { get; init; }
    }

    /// <summary>Sequence feature with location and qualifiers</summary>
    /// <remarks>
    /// <see cref="Qualifiers"/> holds one value per qualifier name (the last occurrence);
    /// <see cref="QualifierValues"/> keeps every occurrence of repeatable qualifiers
    /// (/db_xref, /note, /EC_number, ...) in file order. A valueless qualifier has the value "true".
    /// </remarks>
    public readonly record struct Feature(
        string Key,
        Location Location,
        IReadOnlyDictionary<string, string> Qualifiers)
    {
        private readonly IReadOnlyDictionary<string, IReadOnlyList<string>>? _values;

        /// <summary>All values of each qualifier, in file order.</summary>
        public IReadOnlyDictionary<string, IReadOnlyList<string>> QualifierValues
        {
            get => _values ?? (Qualifiers ?? new Dictionary<string, string>())
                .ToDictionary(kv => kv.Key, kv => (IReadOnlyList<string>)new[] { kv.Value });
            init => _values = value;
        }
    }

    /// <summary>Feature location (supports joins, complements, orders, and partial indicators)</summary>
    /// <remarks>
    /// <see cref="IsComplement"/> is true when every segment is on the complementary strand; a mixed-strand
    /// join (trans-splicing) is false there and carries the strands in <see cref="Segments"/>.
    /// A malformed location string has no <see cref="Parts"/> and Start = End = 0.
    /// </remarks>
    public readonly record struct Location(
        int Start,
        int End,
        bool IsComplement,
        bool IsJoin,
        bool IsOrder,
        bool Is5PrimePartial,
        bool Is3PrimePartial,
        IReadOnlyList<(int Start, int End)> Parts,
        string RawLocation)
    {
        private readonly IReadOnlyList<FeatureLocationHelper.LocationSegment>? _segments;

        /// <summary>
        /// The segments in biological (5'-to-3') order with per-segment strand, remote accession,
        /// between-site and fuzzy-end information (<see cref="FeatureLocationHelper.TryParseLocation"/>).
        /// </summary>
        public IReadOnlyList<FeatureLocationHelper.LocationSegment> Segments
        {
            get => _segments ?? Array.Empty<FeatureLocationHelper.LocationSegment>();
            init => _segments = value;
        }
    }

    #endregion

    #region Main Parsing Methods

    /// <summary>
    /// Parses GenBank records from a file.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist (raised on enumeration).</exception>
    public static IEnumerable<GenBankRecord> ParseFile(string filePath)
    {
        using var reader = CompressedTextInput.OpenText(filePath);
        foreach (var record in ReadRecords(reader))
        {
            yield return record;
        }
    }

    /// <summary>
    /// Parses GenBank records from text content.
    /// Multiple records are separated by // delimiter.
    /// </summary>
    public static IEnumerable<GenBankRecord> Parse(string content)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        using var reader = new StringReader(content);
        foreach (var record in ReadRecords(reader))
            yield return record;
    }

    /// <summary>
    /// Parses GenBank records from a reader, one record at a time. A record starts at a line beginning
    /// "LOCUS" and ends at "//"; any text before a LOCUS line (such as the header of the NCBI
    /// release files) is ignored.
    /// </summary>
    public static IEnumerable<GenBankRecord> ReadRecords(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ReadRecordsCore(reader);
    }

    private static IEnumerable<GenBankRecord> ReadRecordsCore(TextReader reader)
    {
        var lines = new List<string>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (lines.Count == 0)
            {
                var candidate = line.TrimStart('\uFEFF', ' ', '\t');
                if (candidate.StartsWith("LOCUS", StringComparison.Ordinal))
                    lines.Add(candidate);
            }
            else if (line.StartsWith("//", StringComparison.Ordinal))
            {
                yield return ParseRecord(lines);
                lines = new List<string>();
            }
            else
            {
                lines.Add(line);
            }
        }

        if (lines.Count > 0)
            yield return ParseRecord(lines);
    }

    // The period closing DEFINITION is flat-file syntax, not data (release notes 3.4.5; Biopython
    // GenBankScanner removes it, and the writer puts it back).
    private static string WithoutFinalPeriod(string text) => text.EndsWith('.') ? text[..^1] : text;

    private sealed record Section(string Name, List<string> Lines)
    {
        /// <summary>The value columns (13 onwards) of each line, trimmed.</summary>
        public IEnumerable<string> Values => Lines.Select((l, i) => i == 0 ? FirstValue(l) : l.Trim());

        private static string FirstValue(string line) => line.Length > 12 ? line[12..].Trim() : "";

        public string Joined => string.Join(" ", Values.Where(v => v.Length > 0));
    }

    /// <summary>
    /// Parses a single GenBank record.
    /// </summary>
    private static GenBankRecord ParseRecord(List<string> lines)
    {
        var locusInfo = ParseLocusLine(lines[0]);
        var sections = ExtractSections(lines);

        Section? Find(string name) => sections.LastOrDefault(s => s.Name == name);
        string Text(string name) => Find(name)?.Joined ?? "";

        var accessions = sections.Where(s => s.Name == "ACCESSION")
            .SelectMany(s => s.Joined.Split(new[] { ' ', ';' }, StringSplitOptions.RemoveEmptyEntries))
            .ToList();

        // VERSION: "ACCESSION.N" optionally followed by the legacy "GI:number".
        var versionTokens = Text("VERSION").Split(' ', StringSplitOptions.RemoveEmptyEntries);
        var version = versionTokens.Length > 0 ? versionTokens[0] : "";
        var gi = versionTokens.FirstOrDefault(v => v.StartsWith("GI:", StringComparison.Ordinal))?[3..];

        var source = Find("SOURCE");
        var (sourceName, organism, taxonomy) = ParseSource(source?.Lines);

        var references = sections.Where(s => s.Name == "REFERENCE").Select(ParseReference).ToList();
        var features = ParseFeatures(Find("FEATURES")?.Lines,
            new LocationContext(locusInfo.Length, locusInfo.Topology == "circular"));
        var sequence = ParseSequence(Find("ORIGIN")?.Lines);

        var additionalFields = new Dictionary<string, string>();
        foreach (var section in sections)
        {
            if (!IsStandardField(section.Name))
                additionalFields[section.Name] = string.Join("\n", section.Values).Trim();
        }

        var comments = sections.Where(s => s.Name == "COMMENT")
            .Select(s => string.Join("\n", s.Lines.Select(l => l.Length > 12 ? l[12..].TrimEnd() : "")))
            .ToList();

        return new GenBankRecord(
            locusInfo.Locus,
            locusInfo.Length,
            locusInfo.MoleculeType,
            locusInfo.Topology,
            locusInfo.Division,
            locusInfo.Date,
            WithoutFinalPeriod(Text("DEFINITION")),
            accessions.Count > 0 ? accessions[0] : "",
            version,
            ParseKeywords(Text("KEYWORDS")),
            organism,
            taxonomy,
            references,
            features,
            sequence,
            additionalFields)
        {
            Accessions = accessions,
            LengthUnit = lines[0].Split(' ', StringSplitOptions.RemoveEmptyEntries).Skip(3).FirstOrDefault() == "aa"
                ? "aa" : "bp",
            GenInfoIdentifier = gi,
            DbLinks = sections.Where(s => s.Name == "DBLINK").SelectMany(s => s.Values)
                .Where(v => v.Length > 0).ToList(),
            DbSource = Find("DBSOURCE") is null ? null : Text("DBSOURCE"),
            Comment = comments.Count > 0 ? string.Join("\n", comments) : null,
            SourceName = sourceName.Length > 0 ? sourceName : null,
            Contig = Find("CONTIG") is { } contig && string.Concat(contig.Values) is { Length: > 0 } expression
                ? expression
                : null,
            Diagnostics = CheckLength(locusInfo.HasLength, locusInfo.Length, sequence.Length)
        };
    }

    // Biopython record_end: compared only when a length is declared and a sequence is present.
    private static IReadOnlyList<FlatFileDiagnostic> CheckLength(bool declared, int expected, int found) =>
        declared && found != 0 && found != expected
            ? new[]
            {
                new FlatFileDiagnostic(FlatFileDiagnosticKind.SequenceLengthMismatch,
                    $"Expected sequence length {expected}, found {found} (LOCUS).")
            }
            : Array.Empty<FlatFileDiagnostic>();

    /// <summary>
    /// Returns the CON record with <see cref="GenBankRecord.Sequence"/> assembled (upper case, as
    /// ORIGIN sequences) from its CONTIG join() through <paramref name="resolver"/>; see
    /// <see cref="FeatureLocationHelper.AssembleContig"/>. A difference from the LOCUS length is reported
    /// in <see cref="GenBankRecord.Diagnostics"/>.
    /// </summary>
    /// <exception cref="InvalidOperationException">
    /// The record has no CONTIG line, or an element cannot be assembled.
    /// </exception>
    public static GenBankRecord AssembleContig(
        GenBankRecord record,
        FeatureLocationHelper.RemoteSequenceResolver resolver,
        int? unknownGapLength = null)
    {
        if (record.Contig is null)
            throw new InvalidOperationException("The record has no CONTIG line.");

        var sequence = SequenceExtensions.ToUpperAscii(
            FeatureLocationHelper.AssembleContig(record.Contig, resolver, unknownGapLength));
        return record with
        {
            Sequence = sequence,
            Diagnostics = record.Diagnostics
                .Where(d => d.Kind != FlatFileDiagnosticKind.SequenceLengthMismatch)
                .Concat(CheckLength(true, record.SequenceLength, sequence.Length))
                .ToList()
        };
    }

    #endregion

    #region Section Parsing

    // A section starts with a keyword in column 1; indented lines (sub-keywords, feature table,
    // sequence, continuation lines) belong to it (GenBank release notes 3.4.2).
    private static List<Section> ExtractSections(List<string> lines)
    {
        var sections = new List<Section>();
        foreach (var line in lines)
        {
            if (line.Length > 0 && !char.IsWhiteSpace(line[0]))
            {
                var name = line.Length > 12 ? line[..12].Trim() : line.Trim();
                // Keywords are one word except "BASE COUNT".
                if (!name.StartsWith("BASE COUNT", StringComparison.Ordinal))
                {
                    int space = name.IndexOf(' ');
                    if (space > 0) name = name[..space];
                }
                sections.Add(new Section(name, new List<string> { line }));
            }
            else if (sections.Count > 0)
            {
                sections[^1].Lines.Add(line);
            }
        }
        return sections;
    }

    // NCBI GenBank division codes
    // Source: GenBank release notes 3.3 / 3.4.4.2.
    // "UNK" is not an official INSDC code but appears in real-world GenBank files for unclassified entries.
    private static readonly HashSet<string> KnownDivisionCodes = new(StringComparer.Ordinal)
    {
        "PRI", "ROD", "MAM", "VRT", "INV", "PLN", "BCT", "VRL", "PHG",
        "SYN", "UNA", "EST", "PAT", "STS", "GSS", "HTG", "HTC", "ENV",
        "CON", "TSA", "UNK"
    };

    private static (string Locus, int Length, string MoleculeType, string Topology, string Division, DateTime? Date,
        bool HasLength) ParseLocusLine(string line)
    {
        // The release notes (3.4.4.1) require token-based parsing: column positions are not guaranteed.
        var parts = line.Split(new[] { ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries);

        string locus = parts.Length > 1 ? parts[1] : "";
        int length = 0;
        string moleculeType = "";
        string topology = "";
        string division = "";
        DateTime? date = null;
        bool hasLength = false;

        if (parts.Length > 2 && int.TryParse(parts[2], NumberStyles.None, CultureInfo.InvariantCulture, out var len))
        {
            length = len;
            hasLength = true;
        }

        // Tokens after the length: unit, [molecule type], [topology], [division], [date].
        foreach (var part in parts.Skip(3))
        {
            if (part is "bp" or "aa" or "rc")
                continue;

            if (part is "linear" or "circular")
            {
                topology = part;
            }
            else if (DateTime.TryParseExact(part, new[] { "dd-MMM-yyyy", "dd-MMM-yy" },
                     CultureInfo.InvariantCulture, DateTimeStyles.None, out var d))
            {
                date = d;
            }
            else if (KnownDivisionCodes.Contains(part))
            {
                division = part;
            }
            else if (moleculeType.Length == 0 && part.Contains("NA", StringComparison.Ordinal))
            {
                // [ss-|ds-|ms-] NA, DNA, RNA, tRNA, rRNA, mRNA, uRNA, cRNA, cDNA, ... (3.4.4.2)
                moleculeType = part;
            }
        }

        return (locus, length, moleculeType, topology, division, date, hasLength);
    }

    // Keywords are phrases separated by semicolons; the list ends with a period (3.4.8).
    private static IReadOnlyList<string> ParseKeywords(string text)
    {
        text = text.Trim();
        if (text.EndsWith('.'))
            text = text[..^1];

        return text.Split(';', StringSplitOptions.RemoveEmptyEntries)
            .Select(k => k.Trim())
            .Where(k => k.Length > 0)
            .ToList();
    }

    // Lineage first lines that carry no ';' (same list as Biopython's scanner).
    private static readonly HashSet<string> SingleRankLineages = new(StringComparer.Ordinal)
    {
        "Bacteria.", "Archaea.", "Eukaryota.", "Unclassified.", "Viruses.",
        "cellular organisms.", "other sequences.", "unclassified sequences."
    };

    private static (string SourceName, string Organism, string Taxonomy) ParseSource(List<string>? lines)
    {
        if (lines is null)
            return ("", "", "");

        var sourceName = new StringBuilder();
        var organism = new StringBuilder();
        var taxonomy = new StringBuilder();
        var inOrganism = false;

        static void Append(StringBuilder sb, string value)
        {
            if (value.Length == 0) return;
            if (sb.Length > 0) sb.Append(' ');
            sb.Append(value);
        }

        for (int i = 0; i < lines.Count; i++)
        {
            var trimmed = lines[i].Trim();
            if (i == 0)
            {
                Append(sourceName, lines[0].Length > 12 ? lines[0][12..].Trim() : "");
            }
            else if (trimmed.StartsWith("ORGANISM", StringComparison.Ordinal))
            {
                Append(organism, trimmed.Length > 8 ? trimmed[8..].Trim() : "");
                inOrganism = true;
            }
            else if (!inOrganism)
            {
                Append(sourceName, trimmed);
            }
            else if (taxonomy.Length > 0 || trimmed.Contains(';') || SingleRankLineages.Contains(trimmed))
            {
                Append(taxonomy, trimmed);
            }
            else if (trimmed != ".")
            {
                // A long organism name wraps before the ';'-delimited lineage (3.4.2).
                Append(organism, trimmed);
            }
        }

        return (sourceName.ToString(), organism.ToString(), taxonomy.ToString().TrimEnd('.'));
    }

    private static Reference ParseReference(Section section)
    {
        var fields = new List<(string Name, StringBuilder Value)>();
        foreach (var line in section.Lines)
        {
            // Keyword / sub-keywords start within the first 12 columns; continuation lines do not.
            int indent = line.Length - line.TrimStart().Length;
            var trimmed = line.Trim();
            if (trimmed.Length == 0)
                continue;

            if (indent < 12 || fields.Count == 0)
            {
                int space = trimmed.IndexOf(' ');
                fields.Add((space > 0 ? trimmed[..space] : trimmed,
                    new StringBuilder(space > 0 ? trimmed[space..].TrimStart() : "")));
            }
            else
            {
                fields[^1].Value.Append(' ').Append(trimmed);
            }
        }

        string Field(string name) =>
            fields.LastOrDefault(f => f.Name == name).Value?.ToString().Trim() ?? "";
        string? Optional(string name) => Field(name) is { Length: > 0 } v ? v : null;

        int number = 0;
        int? baseFrom = null, baseTo = null;
        string? baseRange = null;

        var header = ReferenceNumberRegex().Match(Field("REFERENCE"));
        if (header.Success)
        {
            _ = int.TryParse(header.Groups["number"].Value, NumberStyles.None, CultureInfo.InvariantCulture, out number);
            if (header.Groups["range"].Success)
            {
                baseRange = header.Groups["range"].Value.Trim();
                var bases = ReferenceBasesRegex().Match(baseRange);
                if (bases.Success &&
                    int.TryParse(bases.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out var from) &&
                    int.TryParse(bases.Groups[2].Value, NumberStyles.None, CultureInfo.InvariantCulture, out var to))
                {
                    baseFrom = from;
                    baseTo = to;
                }
            }
        }

        return new Reference(number, Field("AUTHORS"), Field("TITLE"), Field("JOURNAL"), Field("PUBMED"),
            baseFrom, baseTo)
        {
            Consortium = Optional("CONSRTM"),
            Medline = Optional("MEDLINE"),
            Remark = Optional("REMARK"),
            BaseRange = baseRange
        };
    }

    internal static IReadOnlyList<Feature> ParseFeatures(List<string>? lines, LocationContext context)
    {
        var features = new List<Feature>();
        if (lines is null)
            return features;

        // lines[0] is the "FEATURES             Location/Qualifiers" header.
        int i = 1;
        while (i < lines.Count)
        {
            var line = lines[i];
            // A feature key starts in column 6 (3.4.12.1).
            if (!IsFeatureKeyLine(line))
            {
                i++;
                continue;
            }

            var head = line.Trim();
            int space = head.AsSpan().IndexOfAny(KeySeparatorValues);
            string key = space > 0 ? head[..space] : head;
            var location = new StringBuilder(space > 0 ? head[space..].Trim() : "");
            i++;

            // A long location continues on following lines until it is syntactically complete (3.4.12).
            while (i < lines.Count && !IsFeatureKeyLine(lines[i]) && LocationIsIncomplete(location) &&
                   !lines[i].TrimStart().StartsWith('/'))
            {
                location.Append(lines[i].Trim());
                i++;
            }

            var qualifiers = new Dictionary<string, string>();
            var values = new Dictionary<string, List<string>>();
            while (i < lines.Count && !IsFeatureKeyLine(lines[i]))
            {
                var text = lines[i].Trim();
                i++;
                if (text.Length == 0)
                    continue;

                if (text[0] != '/')
                {
                    if (text[0] == ')' && qualifiers.Count == 0)
                        location.Append(text);
                    continue;
                }

                string name, value;
                int equals = text.IndexOf('=');
                if (equals > 1)
                {
                    name = text[1..equals];
                    var raw = new StringBuilder(text[(equals + 1)..].Trim());
                    bool quoted = raw.Length > 0 && raw[0] == '"';
                    // A quoted value runs to its closing quote (embedded quotes are doubled), so a
                    // continuation line may itself start with '/'. An unquoted value runs to the next '/'.
                    while (i < lines.Count && !IsFeatureKeyLine(lines[i]))
                    {
                        var next = lines[i].Trim();
                        if (quoted ? QuoteIsClosed(raw, next) : next.StartsWith('/'))
                            break;
                        if (next.Length > 0)
                            raw.Append('\n').Append(next);
                        i++;
                    }
                    value = FinalizeQualifierValue(name, raw.ToString());
                }
                else
                {
                    name = text[1..];
                    value = "true";
                }

                qualifiers[name] = value;
                if (!values.TryGetValue(name, out var list))
                    values[name] = list = new List<string>();
                list.Add(value);
            }

            features.Add(new Feature(key, ParseLocation(location.ToString(), context), qualifiers)
            {
                QualifierValues = values.ToDictionary(kv => kv.Key, kv => (IReadOnlyList<string>)kv.Value)
            });
        }

        return features;
    }

    private static readonly System.Buffers.SearchValues<char> KeySeparatorValues =
        System.Buffers.SearchValues.Create(" \t");

    private static bool IsFeatureKeyLine(string line) =>
        line.Length > 5 && !char.IsWhiteSpace(line[5]) && string.IsNullOrWhiteSpace(line[..5]);

    private static bool LocationIsIncomplete(StringBuilder location)
    {
        if (location.Length == 0 || location[^1] == ',')
            return true;
        int depth = 0;
        for (int i = 0; i < location.Length; i++)
        {
            if (location[i] == '(') depth++;
            else if (location[i] == ')') depth--;
        }
        return depth > 0;
    }

    private static bool QuoteIsClosed(StringBuilder raw, string nextLine)
    {
        if (raw.Length < 2 || raw[^1] != '"')
            return false;

        int quotes = 0;
        for (int i = 0; i < raw.Length; i++)
        {
            if (raw[i] == '"') quotes++;
        }
        // Escaped quotes come in pairs, so a closed value has an even count. Records with an
        // unescaped quote are still closed when the next line opens another qualifier.
        return quotes % 2 == 0 || nextLine.StartsWith('/');
    }

    // Qualifiers whose value is a contiguous biological sequence with no internal
    // whitespace: line wraps must be collapsed entirely (no inserted space), per
    // Biopython's _BaseGenBankConsumer.remove_space_keys.
    private static readonly HashSet<string> NoSpaceQualifierKeys =
        new(StringComparer.Ordinal) { "translation" };

    /// <summary>
    /// Finalizes a (possibly multi-line) raw qualifier value. Continuation wraps
    /// (encoded as '\n') become a single space; the outer quote pair is removed and
    /// INSDC-escaped embedded quotes ("") collapse to one; for sequence qualifiers
    /// such as /translation all whitespace is removed so the value reassembles exactly.
    /// </summary>
    private static string FinalizeQualifierValue(string qualName, string rawValue)
    {
        // Wrap points -> single space (Biopython feature_qualifier: newline -> space).
        var joined = rawValue.Replace("\n", " ");
        var unquoted = UnquoteQualifierValue(joined);

        if (NoSpaceQualifierKeys.Contains(qualName))
        {
            // /translation etc.: strip every whitespace char so the amino-acid string
            // is contiguous regardless of where the flat file wrapped it.
            return new string(unquoted.Where(c => !char.IsWhiteSpace(c)).ToArray());
        }

        return unquoted;
    }

    /// <summary>
    /// Unquotes a free-text qualifier value. When the value is enclosed in double
    /// quotes, the single outer pair is removed and INSDC-escaped embedded quotes
    /// (a literal '"' encoded as two consecutive quotes "") are collapsed to one.
    /// Unquoted values are returned unchanged.
    /// </summary>
    /// <remarks>
    /// Per the INSDC Feature Table Definition (qualifier value format): free text is
    /// surrounded by double quotation marks and an embedded quotation mark is
    /// represented by a pair of adjacent quotation marks.
    /// </remarks>
    private static string UnquoteQualifierValue(string value)
    {
        if (value.Length >= 2 && value[0] == '"' && value[^1] == '"')
        {
            return value[1..^1].Replace("\"\"", "\"");
        }

        return value;
    }

    /// <summary>
    /// Parses a feature location string (INSDC Feature Table Definition 3.4).
    /// </summary>
    /// <remarks>Without a record the topology is unknown, so a descending span ("2644..159", which crosses
    /// the origin of a circular molecule) is kept as written; inside a linear record it is invalid.</remarks>
    public static Location ParseLocation(string locationStr) => ParseLocation(locationStr, context: null);

    internal readonly record struct LocationContext(int Length, bool IsCircular);

    internal static Location ParseLocation(string locationStr, LocationContext? context)
    {
        if (!FeatureLocationHelper.TryParseLocation(locationStr, out var segments) ||
            (context is { IsCircular: false } && segments.Any(FeatureLocationHelper.IsDescending)))
        {
            bool startsComplement = locationStr?.StartsWith("complement(", StringComparison.OrdinalIgnoreCase) == true;
            return new Location(0, 0, startsComplement, false, false, false, false,
                Array.Empty<(int, int)>(), locationStr!);
        }

        if (context is { IsCircular: true } circular)
            segments = FeatureLocationHelper.WrapOrigin(segments, circular.Length);

        bool complement = segments.All(s => s.IsComplement);
        // Parts are listed in the order they are written; complement(join(a,b)) is read b, a.
        var written = locationStr.TrimStart().StartsWith("complement(", StringComparison.OrdinalIgnoreCase)
            ? segments.Reverse()
            : segments;

        return new Location(
            segments.Min(s => Math.Min(s.Start, s.End)),
            segments.Max(s => Math.Max(s.Start, s.End)),
            complement,
            locationStr.Contains("join(", StringComparison.OrdinalIgnoreCase),
            locationStr.Contains("order(", StringComparison.OrdinalIgnoreCase),
            locationStr.Contains('<'),
            locationStr.Contains('>'),
            written.Select(s => (s.Start, s.End)).ToList(),
            locationStr)
        {
            Segments = segments
        };
    }

    // Sequence records follow the ORIGIN line; the ORIGIN line itself is free text (3.4.13).
    private static string ParseSequence(List<string>? lines)
    {
        if (lines is null)
            return "";

        var sb = new StringBuilder();
        foreach (var line in lines.Skip(1))
        {
            foreach (var c in line)
            {
                if (char.IsLetter(c))
                {
                    sb.Append(char.ToUpperInvariant(c));
                }
            }
        }
        return sb.ToString();
    }

    private static bool IsStandardField(string field)
    {
        return field is "LOCUS" or "DEFINITION" or "ACCESSION" or "VERSION" or
               "KEYWORDS" or "SOURCE" or "REFERENCE" or "FEATURES" or "ORIGIN" or
               "DBLINK" or "DBSOURCE" or "COMMENT";
    }

    #endregion

    #region Utility Methods

    /// <summary>
    /// Extracts a specific feature type from a GenBank record.
    /// </summary>
    public static IEnumerable<Feature> GetFeatures(GenBankRecord record, string featureKey)
    {
        return record.Features.Where(f =>
            f.Key.Equals(featureKey, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>
    /// Gets all CDS (coding sequence) features.
    /// </summary>
    public static IEnumerable<Feature> GetCDS(GenBankRecord record)
    {
        return GetFeatures(record, "CDS");
    }

    /// <summary>
    /// Gets all gene features.
    /// </summary>
    public static IEnumerable<Feature> GetGenes(GenBankRecord record)
    {
        return GetFeatures(record, "gene");
    }

    /// <summary>
    /// Extracts a subsequence based on a feature location. On a circular record a span written across
    /// the origin is read through it. Remote segments contribute nothing
    /// (see <see cref="ResolveLocationSequence"/>).
    /// </summary>
    public static string ExtractSequence(GenBankRecord record, Location location)
        => FeatureLocationHelper.ExtractSequence(record.Sequence, location, record.Topology == "circular");

    /// <summary>
    /// Assembles the full feature sequence of a location that may reference other entries, fetching
    /// them through <paramref name="remoteResolver"/> (no network I/O is done by the library).
    /// </summary>
    public static string ResolveLocationSequence(
        GenBankRecord record,
        Location location,
        FeatureLocationHelper.RemoteSequenceResolver? remoteResolver)
        => FeatureLocationHelper.ResolveLocationSequence(location.RawLocation, record.Sequence, remoteResolver);

    /// <summary>
    /// Gets qualifier value from a feature.
    /// </summary>
    public static string? GetQualifier(Feature feature, string qualifierName)
    {
        return feature.Qualifiers.TryGetValue(qualifierName, out var value) ? value : null;
    }

    /// <summary>
    /// Translates a CDS feature to protein sequence.
    /// </summary>
    /// <remarks>
    /// Returns the /translation qualifier when present. Otherwise the extracted sequence is translated
    /// with the genetic code of /transl_table (default 1), starting at /codon_start (default 1). As in a
    /// /translation and Biopython <c>SeqFeature.translate</c>: a start codon of that table at a 5' end not
    /// marked incomplete is read as M, and the final stop codon is not part of the protein. Internal stops are
    /// kept as '*'. Returns null when nothing can be extracted or the location needs a remote entry.
    /// </remarks>
    /// <exception cref="ArgumentException">Unknown /transl_table, /codon_start outside 1-3, or a
    /// non-IUPAC codon.</exception>
    public static string? TranslateCDS(GenBankRecord record, Feature cds)
        => TranslateCDS(record, cds, applyTranslationExceptions: false);

    /// <summary>
    /// <see cref="TranslateCDS(GenBankRecord, Feature)"/>, optionally applying the /transl_except
    /// qualifiers (INSDC: single-codon exceptions such as selenocysteine, or a stop completed by
    /// polyadenylation) to a translation computed from the sequence.
    /// </summary>
    public static string? TranslateCDS(GenBankRecord record, Feature cds, bool applyTranslationExceptions)
    {
        // Check if translation is already in qualifiers
        if (GetQualifier(cds, "translation") is { } existingTranslation)
            return existingTranslation;

        if (FeatureLocationHelper.TryParseLocation(cds.Location.RawLocation, out var segments) &&
            segments.Any(s => s.Accession is not null))
            return null;

        var dnaSeq = ExtractSequence(record, cds.Location);
        if (string.IsNullOrEmpty(dnaSeq))
            return null;

        var code = Core.GeneticCode.Standard;
        if (GetQualifier(cds, "transl_table") is { } table)
        {
            if (!int.TryParse(table, NumberStyles.Integer, CultureInfo.InvariantCulture, out var number))
                throw new ArgumentException($"Invalid /transl_table value '{table}'.", nameof(cds));
            code = Core.GeneticCode.GetByTableNumberOrThrow(number, nameof(cds));
        }

        int offset = 0;
        if (GetQualifier(cds, "codon_start") is { } codonStart)
        {
            if (codonStart.Trim() is not ("1" or "2" or "3"))
                throw new ArgumentException($"Invalid /codon_start value '{codonStart}'.", nameof(cds));
            offset = codonStart.Trim()[0] - '1';
        }
        if (offset >= dnaSeq.Length)
            return "";

        // Translation is the canonical Translator's job (IUPAC-ambiguous codons, RNA spelling,
        // trailing partial codon dropped, stops as '*').
        var protein = new StringBuilder(Core.Translator.Translate(dnaSeq, code, offset).Sequence);
        int codons = protein.Length;
        if (codons > 0 && !IsFivePrimeIncomplete(segments) &&
            code.IsStartCodon(dnaSeq.Substring(offset, 3).ToUpperInvariant().Replace('U', 'T')))
        {
            protein[0] = 'M';
        }

        bool terminalStop = codons > 0 && (dnaSeq.Length - offset) % 3 == 0 &&
            code.IsStopCodon(dnaSeq[^3..].ToUpperInvariant().Replace('U', 'T'));

        if (applyTranslationExceptions && cds.QualifierValues.TryGetValue("transl_except", out var exceptions))
            terminalStop = ApplyTranslationExceptions(protein, exceptions, cds.Location, offset, terminalStop);

        if (terminalStop)
            protein.Length--;

        return protein.ToString();
    }

    // "<"/">" mark coordinate ends: on the complementary strand the 5' end of the feature is the
    // higher coordinate.
    private static bool IsFivePrimeIncomplete(IReadOnlyList<FeatureLocationHelper.LocationSegment> segments)
    {
        if (segments.Count == 0)
            return false;
        var first = segments[0];
        return first.IsComplement ? first.IsEndAfter : first.IsStartBefore;
    }

    private static readonly Dictionary<string, char> ExceptionResidues = new(StringComparer.OrdinalIgnoreCase)
    {
        ["Ala"] = 'A', ["Arg"] = 'R', ["Asn"] = 'N', ["Asp"] = 'D', ["Cys"] = 'C', ["Gln"] = 'Q',
        ["Glu"] = 'E', ["Gly"] = 'G', ["His"] = 'H', ["Ile"] = 'I', ["Leu"] = 'L', ["Lys"] = 'K',
        ["Met"] = 'M', ["Phe"] = 'F', ["Pro"] = 'P', ["Ser"] = 'S', ["Thr"] = 'T', ["Trp"] = 'W',
        ["Tyr"] = 'Y', ["Val"] = 'V', ["Sec"] = 'U', ["Pyl"] = 'O', ["TERM"] = '*', ["OTHER"] = 'X'
    };

    // /transl_except=(pos:<location>,aa:<amino acid>), positions in record coordinates.
    private static bool ApplyTranslationExceptions(StringBuilder protein, IReadOnlyList<string> exceptions,
        Location location, int offset, bool terminalStop)
    {
        if (!FeatureLocationHelper.TryParseLocation(location.RawLocation, out var segments))
            return terminalStop;

        // Record position of every base of the extracted CDS, in reading order.
        var positions = new List<int>();
        foreach (var s in segments.Where(s => !s.IsBetween))
        {
            for (int p = s.Start; p <= s.End; p++)
                positions.Add(p);
            if (s.IsComplement)
                positions.Reverse(positions.Count - (s.End - s.Start + 1), s.End - s.Start + 1);
        }

        foreach (var exception in exceptions)
        {
            var match = TranslationExceptionRegex().Match(exception);
            if (!match.Success ||
                !ExceptionResidues.TryGetValue(match.Groups["aa"].Value, out var residue) ||
                !FeatureLocationHelper.TryParseLocation(match.Groups["pos"].Value, out var at))
                continue;

            int index = positions.IndexOf(at[0].Start);
            if (index < offset)
                continue;
            int codon = (index - offset) / 3;

            if (codon < protein.Length)
            {
                protein[codon] = residue;
                if (codon == protein.Length - 1)
                    terminalStop = residue == '*';
            }
            else if (codon == protein.Length && residue == '*')
            {
                protein.Append('*'); // stop completed by the poly(A) tail
                terminalStop = true;
            }
        }
        return terminalStop;
    }

    #endregion

    #region Regex Patterns

    [GeneratedRegex(@"^(?<number>\d+)(?:\s*\((?<range>.*)\))?")]
    private static partial Regex ReferenceNumberRegex();

    [GeneratedRegex(@"^(?:bases|residues)\s+(\d+)\s+to\s+(\d+)")]
    private static partial Regex ReferenceBasesRegex();

    [GeneratedRegex(@"^\(\s*pos:(?<pos>.+),\s*aa:(?<aa>[A-Za-z]+)\s*\)$")]
    private static partial Regex TranslationExceptionRegex();

    #endregion
}

