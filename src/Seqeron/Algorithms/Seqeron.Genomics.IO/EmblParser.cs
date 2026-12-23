using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for EMBL flat file format (.embl, .dat).
/// EMBL format uses two-letter line type prefixes.
/// </summary>
public static partial class EmblParser
{
    #region Records

    /// <summary>Represents a complete EMBL record</summary>
    public readonly record struct EmblRecord(
        string Accession,
        string SequenceVersion,
        string DataClass,
        string MoleculeType,
        string Topology,
        string TaxonomicDivision,
        int SequenceLength,
        string Description,
        IReadOnlyList<string> Keywords,
        string Organism,
        IReadOnlyList<string> OrganismClassification,
        IReadOnlyList<Reference> References,
        IReadOnlyList<Feature> Features,
        string Sequence,
        IReadOnlyDictionary<string, string> AdditionalFields)
    {
        private readonly IReadOnlyList<string>? _accessions;
        private readonly IReadOnlyList<string>? _dates;
        private readonly IReadOnlyList<DatabaseReference>? _databaseReferences;
        private readonly string? _lengthUnit;
        private readonly string? _entryName;

        /// <summary>First token of the ID line: the primary accession, or the entry name in pre-2006 records.</summary>
        public string EntryName
        {
            get => _entryName ?? Accession;
            init => _entryName = value;
        }

        /// <summary>Primary accession followed by the secondary accessions (AC lines; ranges kept as written).</summary>
        public IReadOnlyList<string> Accessions
        {
            get => _accessions ?? (string.IsNullOrEmpty(Accession) ? Array.Empty<string>() : new[] { Accession });
            init => _accessions = value;
        }

        /// <summary>Unit of the ID line length: "bp", or "aa" for protein (patent) records.</summary>
        public string LengthUnit
        {
            get => _lengthUnit ?? "bp";
            init => _lengthUnit = value;
        }

        /// <summary>DT lines, e.g. "12-SEP-1991 (Rel. 29, Created)".</summary>
        public IReadOnlyList<string> Dates
        {
            get => _dates ?? Array.Empty<string>();
            init => _dates = value;
        }

        /// <summary>PR line (INSDC project identifier), e.g. "Project:PRJNA60715", or null.</summary>
        public string? Project { get; init; }

        /// <summary>OG line (organelle or plasmid name), or null.</summary>
        public string? Organelle { get; init; }

        /// <summary>DR database cross-references.</summary>
        public IReadOnlyList<DatabaseReference> DatabaseReferences
        {
            get => _databaseReferences ?? Array.Empty<DatabaseReference>();
            init => _databaseReferences = value;
        }

        /// <summary>CC lines with their line breaks, or null.</summary>
        public string? Comment { get; init; }

        /// <summary>CO lines of a CON record joined into one location expression, or null.</summary>
        public string? Construct { get; init; }

        private readonly IReadOnlyList<FlatFileDiagnostic>? _diagnostics;

        /// <summary>
        /// Non-fatal inconsistencies: ID / SQ length or SQ base composition differing from the
        /// sequence, and line types occurring more or less often than User Manual 3.3 allows.
        /// Empty for a conforming record.
        /// </summary>
        public IReadOnlyList<FlatFileDiagnostic> Diagnostics
        {
            get => _diagnostics ?? Array.Empty<FlatFileDiagnostic>();
            init => _diagnostics = value;
        }
    }

    /// <summary>A DR line: "database_identifier; primary_identifier; secondary_identifier."</summary>
    public readonly record struct DatabaseReference(string Database, string PrimaryId, string? SecondaryId);

    /// <summary>Literature reference</summary>
    public readonly record struct Reference(
        int Number,
        string Citation,
        string Authors,
        string Title,
        string Journal,
        string CrossReference,
        string Comment,
        string Positions,
        string Group)
    {
        /// <summary>PubMed identifier from "RX   PUBMED; n.", or null.</summary>
        public string? PubMed { get; init; }

        /// <summary>DOI from "RX   DOI; x.", or null.</summary>
        public string? Doi { get; init; }

        /// <summary>AGRICOLA identifier from "RX   AGRICOLA; x.", or null.</summary>
        public string? Agricola { get; init; }
    }

    /// <summary>Sequence feature with location and qualifiers</summary>
    /// <remarks>
    /// <see cref="Qualifiers"/> holds one value per qualifier name (the last occurrence);
    /// <see cref="QualifierValues"/> keeps every occurrence of repeatable qualifiers
    /// (/db_xref, /note, ...) in file order. A valueless qualifier has the value "true".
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

    /// <summary>
    /// A single remote-entry segment of a feature location: a span that points into
    /// another INSDC entry's sequence (INSDC Feature Table 3.4.2.1(e),
    /// <c>accession[.version]:descriptor</c>). Used when a remote reference appears
    /// nested inside a <c>join</c>/<c>order</c>/<c>complement</c> operator, e.g. the span
    /// <c>J00194.1:100..202</c> inside <c>join(1..100,J00194.1:100..202)</c>.
    /// </summary>
    public readonly record struct RemotePart(string Accession, string? Version, int Start, int End);

    /// <summary>Feature location</summary>
    /// <remarks>
    /// The trailing members (<see cref="IsBetween"/>, <see cref="IsSingleBaseFromRange"/>,
    /// <see cref="RemoteAccession"/>, <see cref="RemoteVersion"/>, <see cref="RemoteParts"/>)
    /// support the rarer INSDC Feature Table location forms (section 3.4.2.1 / 3.4.3): the
    /// site-between operator <c>n^m</c>, the deprecated single-base-from-range <c>n.m</c>,
    /// top-level remote references <c>accession[.version]:descriptor</c>, and remote
    /// references nested inside a <c>join</c>/<c>order</c>/<c>complement</c> operator
    /// (captured per-segment in <see cref="RemoteParts"/>). They default to
    /// <c>false</c>/<c>null</c>/empty so ordinary local spans are reported exactly as before.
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
        string RawLocation,
        bool IsBetween = false,
        bool IsSingleBaseFromRange = false,
        string? RemoteAccession = null,
        string? RemoteVersion = null,
        IReadOnlyList<RemotePart>? RemoteParts = null)
    {
        private readonly IReadOnlyList<FeatureLocationHelper.LocationSegment>? _segments;

        /// <summary>
        /// The segments in biological (5'-to-3') order with per-segment strand, remote accession,
        /// between-site and fuzzy-end information (<see cref="FeatureLocationHelper.TryParseLocation"/>).
        /// <see cref="IsComplement"/> is true only when every segment is complemented.
        /// </summary>
        public IReadOnlyList<FeatureLocationHelper.LocationSegment> Segments
        {
            get => _segments ?? Array.Empty<FeatureLocationHelper.LocationSegment>();
            init => _segments = value;
        }

        /// <summary>
        /// True when this location points into another INSDC entry — either a top-level
        /// remote reference (such as <c>J00194.1:100..202</c>) or a remote reference
        /// nested inside an operator (captured in <see cref="RemoteParts"/>).
        /// </summary>
        public bool IsRemote => RemoteAccession is not null || (RemoteParts is { Count: > 0 });
    }

    #endregion

    #region Main Parsing Methods

    /// <summary>
    /// Parses EMBL records from a file.
    /// </summary>
    /// <exception cref="FileNotFoundException">The file does not exist (raised on enumeration).</exception>
    public static IEnumerable<EmblRecord> ParseFile(string filePath)
    {
        using var reader = CompressedTextInput.OpenText(filePath);
        foreach (var record in ReadRecords(reader))
        {
            yield return record;
        }
    }

    /// <summary>
    /// Parses EMBL records from text content.
    /// Multiple records are separated by // delimiter.
    /// </summary>
    public static IEnumerable<EmblRecord> Parse(string content)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        using var reader = new StringReader(content);
        foreach (var record in ReadRecords(reader))
            yield return record;
    }

    /// <summary>
    /// Parses EMBL records from a reader, one record at a time. A record starts at an "ID" line and
    /// ends at "//" (User Manual 3.3); text before an ID line is ignored. A last record without
    /// "//" is returned too.
    /// </summary>
    public static IEnumerable<EmblRecord> ReadRecords(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ReadRecordsCore(reader);
    }

    private static IEnumerable<EmblRecord> ReadRecordsCore(TextReader reader)
    {
        var lines = new List<string>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (lines.Count == 0)
            {
                var candidate = line.TrimStart('\uFEFF', ' ', '\t');
                if (candidate.StartsWith("ID", StringComparison.Ordinal) &&
                    (candidate.Length == 2 || char.IsWhiteSpace(candidate[2])))
                    lines.Add(candidate);
            }
            else if (line.StartsWith("//", StringComparison.Ordinal))
            {
                yield return ParseRecord(lines, terminated: true);
                lines = new List<string>();
            }
            else
            {
                lines.Add(line);
            }
        }

        if (lines.Count > 0)
            yield return ParseRecord(lines, terminated: false);
    }

    /// <summary>
    /// Parses a single EMBL record; lines[0] is the ID line.
    /// </summary>
    private static EmblRecord ParseRecord(List<string> lines, bool terminated)
    {
        // Header lines by two-letter code (the data starts in column 6, User Manual 3.4), feature
        // table lines and sequence data lines.
        var header = new List<(string Code, string Data)>();
        var featureLines = new List<string> { "FH" };
        var sequence = new StringBuilder();
        bool inSequence = false;
        var lineCounts = new Dictionary<string, int>(StringComparer.Ordinal);
        string? summaryLine = null;
        int dataLines = 0;

        foreach (var line in lines)
        {
            if (line.Length < 2)
                continue;

            var code = line[..2];
            if (!char.IsWhiteSpace(code[0]))
                lineCounts[code] = lineCounts.GetValueOrDefault(code) + 1;
            else if (inSequence && !string.IsNullOrWhiteSpace(line))
                dataLines++;

            if (code == "FT")
                featureLines.Add("  " + line[2..]);
            else if (code == "SQ")
            {
                inSequence = true;
                summaryLine ??= line;
            }
            else if (char.IsWhiteSpace(code[0]))
            {
                if (inSequence)
                    AppendBases(sequence, line);
            }
            else
                header.Add((code, line.Length > 5 ? line[5..].Trim() : ""));
        }

        IEnumerable<string> Data(string code) =>
            header.Where(h => h.Code == code && h.Data.Length > 0).Select(h => h.Data);
        string Joined(string code) => string.Join(" ", Data(code));
        string? Optional(string code, string separator) =>
            Data(code).Any() ? string.Join(separator, Data(code)) : null;

        var id = ParseIdLine(header[0].Data);

        // AC: accession numbers terminated by semicolons, primary first (3.4.2).
        var accessions = Data("AC")
            .SelectMany(l => l.Split(new[] { ';', ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries))
            .ToList();
        // In the current (seven-field) ID line the first token is the primary accession; before 2006
        // it was the entry name, so the AC line is authoritative.
        if (id.HasPrimaryAccession && id.Name.Length > 0)
            accessions.Insert(0, id.Name);
        else if (accessions.Count == 0 && id.Name.Length > 0)
            accessions.Add(id.Name);
        accessions = accessions.Distinct(StringComparer.Ordinal).ToList();

        // Sequence version: ID line "SV n", or the pre-2006 "SV   accession.n" line.
        var version = id.Version.Length > 0 ? id.Version : ParseVersionLine(Joined("SV"));

        var references = ParseReferences(header);

        var features = GenBankParser
            .ParseFeatures(featureLines,
                new GenBankParser.LocationContext(
                    sequence.Length > 0 ? sequence.Length : id.Length, id.Topology == "circular"))
            .Select(f => new Feature(f.Key, ToEmblLocation(f.Location), f.Qualifiers)
            {
                QualifierValues = f.QualifierValues
            })
            .ToList();

        // Lines without a dedicated property are kept verbatim by line code.
        var additionalFields = header
            .Where(h => !ConsumedCodes.Contains(h.Code))
            .GroupBy(h => h.Code, StringComparer.Ordinal)
            .ToDictionary(g => g.Key, g => string.Join(" ", g.Select(h => h.Data)).Trim(), StringComparer.Ordinal);

        return new EmblRecord(
            accessions.Count > 0 ? accessions[0] : "",
            version,
            id.DataClass,
            id.MoleculeType,
            id.Topology,
            id.Division,
            id.Length,
            Joined("DE"),
            SplitList(Data("KW")),
            Joined("OS"),
            SplitList(Data("OC")),
            references,
            features,
            sequence.ToString(),
            additionalFields)
        {
            EntryName = id.Name,
            Accessions = accessions,
            LengthUnit = id.LengthUnit,
            Dates = Data("DT").ToList(),
            Project = Optional("PR", " ")?.TrimEnd(';'),
            Organelle = Optional("OG", " "),
            DatabaseReferences = Data("DR").Select(ParseDatabaseReference).ToList(),
            Comment = header.Any(h => h.Code == "CC")
                ? string.Join("\n", header.Where(h => h.Code == "CC").Select(h => h.Data))
                : null,
            // Breaks fall after commas; the pieces are contiguous (3.4.14).
            Construct = Optional("CO", ""),
            Diagnostics = Validate(id, sequence, summaryLine, lineCounts, dataLines, terminated, header)
        };
    }

    /// <summary>
    /// Returns the CON record with <see cref="EmblRecord.Sequence"/> assembled (upper case) from its CO
    /// join() through <paramref name="resolver"/>; see
    /// <see cref="FeatureLocationHelper.AssembleContig"/>. A difference from the ID line length is
    /// reported in <see cref="EmblRecord.Diagnostics"/>.
    /// </summary>
    /// <exception cref="InvalidOperationException">
    /// The record has no CO line, or an element cannot be assembled.
    /// </exception>
    public static EmblRecord AssembleContig(
        EmblRecord record,
        FeatureLocationHelper.RemoteSequenceResolver resolver,
        int? unknownGapLength = null)
    {
        if (record.Construct is null)
            throw new InvalidOperationException("The record has no CO line.");

        var sequence = SequenceExtensions.ToUpperAscii(
            FeatureLocationHelper.AssembleContig(record.Construct, resolver, unknownGapLength));
        var diagnostics = record.Diagnostics
            .Where(d => d.Kind != FlatFileDiagnosticKind.SequenceLengthMismatch)
            .ToList();
        if (record.SequenceLength > 0 && sequence.Length != record.SequenceLength)
            diagnostics.Add(LengthMismatch(record.SequenceLength, sequence.Length, "ID"));
        return record with { Sequence = sequence, Diagnostics = diagnostics };
    }

    private static FlatFileDiagnostic LengthMismatch(int expected, int found, string line) =>
        new(FlatFileDiagnosticKind.SequenceLengthMismatch,
            $"Expected sequence length {expected}, found {found} ({line}).");

    // Occurrences per entry (User Manual 3.3). CON entries carry CO lines instead of SQ and sequence data.
    private static readonly (string Code, int Min, int Max)[] LineOccurrences =
    {
        ("ID", 1, 1), ("AC", 1, int.MaxValue), ("PR", 0, 1), ("DT", 2, 2), ("DE", 1, int.MaxValue),
        ("KW", 1, int.MaxValue), ("OS", 1, int.MaxValue), ("OC", 1, int.MaxValue), ("OG", 0, 1),
        ("RN", 1, int.MaxValue), ("RP", 1, int.MaxValue), ("RT", 1, int.MaxValue), ("RL", 1, int.MaxValue),
        ("AH", 0, 1), ("FH", 2, 2), ("FT", 2, int.MaxValue), ("SQ", 1, 1)
    };

    private static IReadOnlyList<FlatFileDiagnostic> Validate(
        IdLine id,
        StringBuilder sequence,
        string? summaryLine,
        Dictionary<string, int> lineCounts,
        int dataLines,
        bool terminated,
        List<(string Code, string Data)> header)
    {
        var diagnostics = new List<FlatFileDiagnostic>();
        void Occurrence(string message) =>
            diagnostics.Add(new FlatFileDiagnostic(FlatFileDiagnosticKind.LineOccurrence, message));

        bool isConstruct = lineCounts.ContainsKey("CO");
        foreach (var (code, min, max) in LineOccurrences)
        {
            if (code == "SQ" && isConstruct)
                continue;
            int count = lineCounts.GetValueOrDefault(code);
            if (count < min || count > max)
            {
                string allowed = max == int.MaxValue ? $"at least {min}" : $"{min}..{max}";
                Occurrence($"{code} line occurs {count} times; expected {allowed} per entry.");
            }
        }
        if (!isConstruct && dataLines == 0)
            Occurrence("No sequence data line; expected at least 1 per entry.");
        if (!terminated)
            Occurrence("// termination line is missing.");

        // 3.4.10: each reference block needs RA (or RG), RT and RL.
        int reference = 0;
        var block = new HashSet<string>(StringComparer.Ordinal);
        void CheckBlock()
        {
            if (reference == 0)
                return;
            if (!block.Contains("RA") && !block.Contains("RG"))
                Occurrence($"Reference block {reference} has no RA or RG line.");
            if (!block.Contains("RT"))
                Occurrence($"Reference block {reference} has no RT line.");
            if (!block.Contains("RL"))
                Occurrence($"Reference block {reference} has no RL line.");
        }
        foreach (var (code, _) in header)
        {
            if (code == "RN")
            {
                CheckBlock();
                reference++;
                block.Clear();
            }
            else if (reference > 0)
            {
                block.Add(code);
            }
        }
        CheckBlock();

        if (sequence.Length == 0)
            return diagnostics;

        if (id.HasLength && id.Length != sequence.Length)
            diagnostics.Add(LengthMismatch(id.Length, sequence.Length, "ID"));

        // 3.4.17: "SQ   Sequence 1859 BP; 609 A; 314 C; 355 G; 581 T; 0 other;"
        var summary = summaryLine is null ? Match.Empty : SequenceSummaryRegex().Match(summaryLine);
        if (!summary.Success || !int.TryParse(summary.Groups[1].Value, NumberStyles.None,
                CultureInfo.InvariantCulture, out int stated))
        {
            return diagnostics;
        }
        if (stated != sequence.Length)
            diagnostics.Add(LengthMismatch(stated, sequence.Length, "SQ"));
        if (!summary.Groups[2].Value.Equals("BP", StringComparison.OrdinalIgnoreCase))
            return diagnostics;

        var found = new Dictionary<string, int>(StringComparer.OrdinalIgnoreCase)
        {
            ["A"] = 0, ["C"] = 0, ["G"] = 0, ["T"] = 0, ["other"] = 0
        };
        for (int i = 0; i < sequence.Length; i++)
        {
            found[sequence[i] switch { 'A' => "A", 'C' => "C", 'G' => "G", 'T' => "T", _ => "other" }]++;
        }
        foreach (Match count in BaseCountRegex().Matches(summaryLine!))
        {
            string bases = count.Groups[2].Value;
            if (int.TryParse(count.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out int n) &&
                n != found[bases])
            {
                diagnostics.Add(new FlatFileDiagnostic(FlatFileDiagnosticKind.BaseCompositionMismatch,
                    $"SQ line states {n} {bases}, the sequence has {found[bases]}."));
            }
        }
        return diagnostics;
    }

    #endregion

    #region Line Parsing Helpers

    [GeneratedRegex(@"Sequence\s+(\d+)\s+(BP|AA)\b", RegexOptions.IgnoreCase)]
    private static partial Regex SequenceSummaryRegex();

    [GeneratedRegex(@";\s*(\d+)\s+(A|C|G|T|other)(?=\s*;)", RegexOptions.IgnoreCase)]
    private static partial Regex BaseCountRegex();

    private static readonly HashSet<string> ConsumedCodes = new(StringComparer.Ordinal)
    {
        "ID", "AC", "SV", "DE", "KW", "OS", "OC", "RN", "RC", "RP", "RX", "RG", "RA", "RT", "RL", "FH", "XX"
    };

    private readonly record struct IdLine(
        string Name, string Version, string Topology, string MoleculeType, string DataClass,
        string Division, int Length, string LengthUnit, bool HasPrimaryAccession, bool HasLength);

    /// <summary>
    /// Reads the ID line. Current layout (User Manual 3.4.1):
    /// "accession; SV n; topology; molecule type; data class; division; n BP."; the layouts used
    /// before 2006 and by the patent protein files (as in Biopython's EmblScanner):
    /// "name class; [circular] molecule; division; n BP.", "name; molecule; level; n SQ" and
    /// "name class; data class; n AA.". Fields are positional and kept as written.
    /// </summary>
    private static IdLine ParseIdLine(string data)
    {
        var fields = data.Split(';').Select(f => f.Trim()).ToArray();
        var head = fields[0].Split(new[] { ' ', '\t' }, 2, StringSplitOptions.RemoveEmptyEntries);
        var name = head.Length > 0 ? head[0] : "";
        var headRest = head.Length > 1 ? head[1].Trim() : "";

        string version = "", topology = "", molecule = "", dataClass = "", division = "", lengthField = "";
        bool hasPrimaryAccession = false;

        if (fields.Length == 7)
        {
            hasPrimaryAccession = true;
            version = fields[1].StartsWith("SV ", StringComparison.Ordinal) ? fields[1][3..].Trim() : "";
            topology = fields[2];
            molecule = fields[3];
            dataClass = fields[4];
            division = fields[5];
            lengthField = fields[6];
        }
        else if (fields.Length == 4 && fields[3].EndsWith(" SQ", StringComparison.Ordinal))
        {
            // Non-redundant patent protein clusters: the last field is a cluster size, not a length.
            molecule = fields[1];
            division = fields[2];
        }
        else if (fields.Length == 4)
        {
            dataClass = headRest;
            molecule = fields[1];
            foreach (var shape in new[] { "circular", "linear" })
            {
                if (molecule.Contains(shape, StringComparison.Ordinal))
                {
                    topology = shape;
                    molecule = molecule.Replace(shape, "", StringComparison.Ordinal).Trim();
                }
            }
            division = fields[2];
            lengthField = fields[3];
        }
        else if (fields.Length == 3)
        {
            // KIPO patent proteins: "DI500001  STANDARD;  PRT;  111 AA." (PRT is the data class).
            dataClass = fields[1];
            lengthField = fields[2];
        }
        else
        {
            lengthField = fields.Length > 1 ? fields[^1] : "";
        }

        int length = 0;
        var unit = "bp";
        var match = LengthRegex().Match(lengthField);
        bool hasLength = match.Success &&
            int.TryParse(match.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out length);
        if (hasLength && match.Groups[2].Value.Equals("AA", StringComparison.OrdinalIgnoreCase))
        {
            unit = "aa";
        }

        return new IdLine(name, version, topology, molecule, dataClass, division, length, unit,
            hasPrimaryAccession, hasLength);
    }

    // Pre-2006 "SV   X56734.1" line: the version is the number after the accession.
    private static string ParseVersionLine(string data)
    {
        var token = data.Split(new[] { ';', ' ' }, StringSplitOptions.RemoveEmptyEntries).FirstOrDefault() ?? "";
        int dot = token.LastIndexOf('.');
        return dot >= 0 ? token[(dot + 1)..] : token;
    }

    // KW and OC: items separated by ';', the list closed by one full stop (3.4.6, 3.4.8). Stops
    // inside an item ("sp.", "cv.") are data. An item is never split between lines, so a line end
    // also separates items (patent files omit the ';' there).
    private static IReadOnlyList<string> SplitList(IEnumerable<string> lines)
    {
        var items = lines
            .SelectMany(l => l.Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries))
            .ToList();

        if (items.Count > 0 && items[^1].EndsWith('.'))
        {
            items[^1] = items[^1][..^1].TrimEnd();
            if (items[^1].Length == 0)
                items.RemoveAt(items.Count - 1);
        }

        return items;
    }

    private static DatabaseReference ParseDatabaseReference(string data)
    {
        if (data.EndsWith('.'))
            data = data[..^1];
        var parts = data.Split(';', 3, StringSplitOptions.TrimEntries);
        return new DatabaseReference(parts[0], parts.Length > 1 ? parts[1] : "", parts.Length > 2 ? parts[2] : null);
    }

    private static IReadOnlyList<Reference> ParseReferences(List<(string Code, string Data)> header)
    {
        // A reference block starts with RN (3.4.10).
        var blocks = new List<List<(string Code, string Data)>>();
        foreach (var line in header)
        {
            if (line.Code == "RN")
                blocks.Add(new List<(string, string)> { line });
            else if (blocks.Count > 0 && line.Code is "RC" or "RP" or "RX" or "RG" or "RA" or "RT" or "RL")
                blocks[^1].Add(line);
        }

        return blocks.Select(block =>
        {
            string Field(string code, string separator = " ") =>
                string.Join(separator, block.Where(l => l.Code == code && l.Data.Length > 0).Select(l => l.Data));

            var number = ReferenceNumberRegex().Match(Field("RN"));
            _ = int.TryParse(number.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out var n);

            // RT   "title, possibly over several lines";   (a lone ";" when there is no title)
            var title = Field("RT").TrimEnd(';', ' ');
            if (title.Length >= 2 && title[0] == '"' && title[^1] == '"')
                title = title[1..^1];

            // RX   resource_identifier; identifier.
            string? Identifier(string resource)
            {
                foreach (var (code, data) in block)
                {
                    var parts = data.Split(';', 2, StringSplitOptions.TrimEntries);
                    if (code == "RX" && parts.Length == 2 &&
                        parts[0].Equals(resource, StringComparison.OrdinalIgnoreCase))
                    {
                        return parts[1].EndsWith('.') ? parts[1][..^1] : parts[1];
                    }
                }
                return null;
            }

            return new Reference(n, Field("RN"), Field("RA").TrimEnd(';', ' '), title,
                Field("RL").TrimEnd(';', ' '), Field("RX", "; "), Field("RC"), Field("RP"),
                Field("RG").TrimEnd(';', ' '))
            {
                PubMed = Identifier("PUBMED"),
                Doi = Identifier("DOI"),
                Agricola = Identifier("AGRICOLA")
            };
        }).ToList();
    }

    // Sequence data lines carry bases in blocks of ten and a base count (3.4.18).
    private static void AppendBases(StringBuilder sequence, string line)
    {
        foreach (var c in line)
        {
            if (char.IsLetter(c))
                sequence.Append(char.ToUpperInvariant(c));
        }
    }

    /// <summary>
    /// Parses a feature location string (INSDC Feature Table Definition 3.4) with the parser shared
    /// with GenBank (<see cref="FeatureLocationHelper.TryParseLocation"/>). A malformed location has
    /// no parts and Start = End = 0.
    /// </summary>
    public static Location ParseLocation(string locationStr)
    {
        if (string.IsNullOrEmpty(locationStr))
            return new Location(0, 0, false, false, false, false, false,
                Array.Empty<(int, int)>(), locationStr!);

        return ToEmblLocation(GenBankParser.ParseLocation(locationStr));
    }

    // Adds the EMBL-only views (between-site, single-base-from-range, remote references).
    private static Location ToEmblLocation(GenBankParser.Location location)
    {
        var raw = location.RawLocation ?? "";
        var segments = location.Segments;

        string? remoteAccession = null;
        string? remoteVersion = null;
        IReadOnlyList<RemotePart>? remoteParts = null;
        var descriptor = raw;

        var remoteMatch = RemoteReferenceRegex().Match(raw);
        if (remoteMatch.Success)
        {
            // Top-level "accession[.version]:descriptor" (3.4.2.1(e)).
            remoteAccession = remoteMatch.Groups["acc"].Value;
            remoteVersion = remoteMatch.Groups["ver"].Success ? remoteMatch.Groups["ver"].Value : null;
            descriptor = raw[remoteMatch.Length..];
        }
        else if (segments.Any(s => s.Accession is not null))
        {
            // Remote references nested in an operator, listed as written.
            var written = raw.TrimStart().StartsWith("complement(", StringComparison.OrdinalIgnoreCase)
                ? segments.Reverse()
                : segments;
            remoteParts = written.Where(s => s.Accession is not null)
                .Select(s => new RemotePart(s.Accession!, s.Version?.ToString(CultureInfo.InvariantCulture),
                    s.Start, s.End))
                .ToList();
        }

        return new Location(location.Start, location.End, location.IsComplement, location.IsJoin,
            location.IsOrder, location.Is5PrimePartial, location.Is3PrimePartial, location.Parts,
            location.RawLocation!,
            IsBetween: segments is [{ IsBetween: true }],
            IsSingleBaseFromRange: segments.Count == 1 && SingleBaseFromRangeRegex().IsMatch(descriptor),
            RemoteAccession: remoteAccession, RemoteVersion: remoteVersion, RemoteParts: remoteParts)
        {
            Segments = segments
        };
    }

    #endregion

    #region Utility Methods

    /// <summary>
    /// Converts an EMBL record to the GenBank record shape. Division codes and molecule types are
    /// mapped to the GenBank LOCUS vocabulary as Biopython's GenBank writer does
    /// (HUM→PRI, MUS→ROD, PRO→BCT, FUN→PLN, other EMBL-only codes→UNK; "genomic DNA"→"DNA").
    /// </summary>
    public static GenBankParser.GenBankRecord ToGenBank(EmblRecord embl)
    {
        var context = new GenBankParser.LocationContext(
            string.IsNullOrEmpty(embl.Sequence) ? embl.SequenceLength : embl.Sequence.Length,
            embl.Topology == "circular");

        var gbFeatures = embl.Features.Select(f => new GenBankParser.Feature(
            f.Key,
            string.IsNullOrEmpty(f.Location.RawLocation)
                ? new GenBankParser.Location(f.Location.Start, f.Location.End, f.Location.IsComplement,
                    f.Location.IsJoin, f.Location.IsOrder,
                    f.Location.Is5PrimePartial, f.Location.Is3PrimePartial,
                    f.Location.Parts, f.Location.RawLocation!)
                : GenBankParser.ParseLocation(f.Location.RawLocation, context),
            f.Qualifiers)
        {
            QualifierValues = f.QualifierValues
        }).ToList();

        var gbReferences = embl.References.Select(ToGenBankReference).ToList();

        var version = embl.SequenceVersion;
        if (!string.IsNullOrEmpty(version) && !string.IsNullOrEmpty(embl.Accession))
            version = $"{embl.Accession}.{version}";

        var additionalFields = new Dictionary<string, string>(embl.AdditionalFields);
        if (embl.Construct is { } construct)
            additionalFields["CONTIG"] = construct;

        var description = embl.Description ?? "";

        return new GenBankParser.GenBankRecord(
            string.IsNullOrEmpty(embl.EntryName) ? embl.Accession : embl.EntryName,
            embl.SequenceLength,
            ToGenBankMoleculeType(embl.MoleculeType),
            embl.Topology,
            ToGenBankDivision(embl.TaxonomicDivision),
            LastDate(embl.Dates),
            description.EndsWith('.') ? description[..^1] : description,
            embl.Accession,
            version,
            embl.Keywords,
            embl.Organism,
            string.Join("; ", embl.OrganismClassification),
            gbReferences,
            gbFeatures,
            embl.Sequence,
            additionalFields)
        {
            Contig = embl.Construct,
            Accessions = embl.Accessions,
            LengthUnit = embl.LengthUnit,
            Comment = embl.Comment,
            DbLinks = embl.Project is { } project && project.StartsWith("Project:", StringComparison.Ordinal)
                ? new[] { "BioProject: " + project["Project:".Length..] }
                : Array.Empty<string>()
        };
    }

    private static GenBankParser.Reference ToGenBankReference(Reference r)
    {
        // RP "1-4, 10-20" is the GenBank "(bases 1 to 4; 10 to 20)".
        var spans = (r.Positions ?? "").Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)
            .Select(p => p.Split('-', StringSplitOptions.TrimEntries))
            .Where(p => p.Length == 2 && p.All(v => int.TryParse(v, NumberStyles.None, CultureInfo.InvariantCulture, out _)))
            .Select(p => (From: int.Parse(p[0], CultureInfo.InvariantCulture),
                          To: int.Parse(p[1], CultureInfo.InvariantCulture)))
            .ToList();

        return new GenBankParser.Reference(r.Number, r.Authors, r.Title, r.Journal, r.PubMed ?? "",
            spans.Count > 0 ? spans[0].From : null, spans.Count > 0 ? spans[0].To : null)
        {
            Consortium = string.IsNullOrEmpty(r.Group) ? null : r.Group,
            Remark = string.IsNullOrEmpty(r.Comment) ? null : r.Comment,
            BaseRange = spans.Count > 0
                ? "bases " + string.Join("; ", spans.Select(s => string.Create(CultureInfo.InvariantCulture, $"{s.From} to {s.To}")))
                : null
        };
    }

    // GenBank LOCUS molecule types (release notes 3.4.4.2) have no "genomic"/"other"/"unassigned"
    // qualifier; protein records have none at all.
    private static string ToGenBankMoleculeType(string moleculeType)
    {
        if (string.IsNullOrEmpty(moleculeType) || moleculeType.Equals("protein", StringComparison.OrdinalIgnoreCase) ||
            moleculeType == "PRT")
            return "";
        if (moleculeType.Length <= 6)
            return moleculeType;
        if (moleculeType.EndsWith("cRNA", StringComparison.Ordinal))
            return "cRNA";
        return moleculeType.Contains("RNA", StringComparison.Ordinal) ? "RNA" : "DNA";
    }

    private static string ToGenBankDivision(string division) => division switch
    {
        "" or null => "",
        "FUN" => "PLN",
        "HUM" => "PRI",
        "MUS" => "ROD",
        "PRO" => "BCT",
        "PHG" or "ENV" or "INV" or "MAM" or "VRT" or "PLN" or "ROD" or "SYN" or "VRL" => division,
        _ => "UNK"
    };

    // The GenBank LOCUS date is the last modification date: the latest DT line.
    private static DateTime? LastDate(IReadOnlyList<string> dates)
    {
        DateTime? latest = null;
        foreach (var line in dates)
        {
            var token = line.Split(' ', 2)[0];
            if (DateTime.TryParseExact(token, "dd-MMM-yyyy", CultureInfo.InvariantCulture, DateTimeStyles.None,
                    out var date) && (latest is null || date > latest))
            {
                latest = date;
            }
        }
        return latest;
    }

    /// <summary>
    /// Extracts features by type.
    /// </summary>
    public static IEnumerable<Feature> GetFeatures(EmblRecord record, string featureKey)
    {
        return record.Features.Where(f =>
            f.Key.Equals(featureKey, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>
    /// Gets CDS features.
    /// </summary>
    public static IEnumerable<Feature> GetCDS(EmblRecord record)
    {
        return GetFeatures(record, "CDS");
    }

    /// <summary>
    /// Gets gene features.
    /// </summary>
    public static IEnumerable<Feature> GetGenes(EmblRecord record)
    {
        return GetFeatures(record, "gene");
    }

    /// <summary>
    /// Extracts subsequence based on location. On a circular record a span written across the origin
    /// is read through it. Remote segments contribute nothing
    /// (see <see cref="ResolveLocationSequence"/>).
    /// </summary>
    public static string ExtractSequence(EmblRecord record, Location location)
        => FeatureLocationHelper.ExtractSequence(record.Sequence, location, record.Topology == "circular");

    /// <summary>
    /// Assembles the FULL feature sequence for a location that may reference remote entries,
    /// splicing the local spans of <paramref name="record"/> together with remote spans fetched
    /// through the caller-supplied <paramref name="remoteResolver"/> (INSDC FT 3.4 / 3.5).
    /// </summary>
    /// <remarks>
    /// Opt-in companion to <see cref="ExtractSequence(EmblRecord, Location)"/>. The library does
    /// no network I/O itself: the caller's <paramref name="remoteResolver"/> supplies the remote
    /// entry's sequence (from a database/network); this method performs the assembly — segment
    /// order under <c>join</c>/<c>order</c>, reverse-complement under <c>complement(...)</c>,
    /// 1-based inclusive slicing, and the <c>&lt;</c>/<c>&gt;</c> partials. When the location is
    /// local-only the resolver is never invoked. See
    /// <see cref="FeatureLocationHelper.ResolveLocationSequence(string, string, FeatureLocationHelper.RemoteSequenceResolver?)"/>.
    /// </remarks>
    public static string ResolveLocationSequence(
        EmblRecord record,
        Location location,
        FeatureLocationHelper.RemoteSequenceResolver? remoteResolver)
        => FeatureLocationHelper.ResolveLocationSequence(location, record.Sequence, remoteResolver);

    #endregion

    #region Regex Patterns

    [GeneratedRegex(@"(\d+)\s*(BP|AA)\b", RegexOptions.IgnoreCase)]
    private static partial Regex LengthRegex();

    [GeneratedRegex(@"\[(\d+)\]")]
    private static partial Regex ReferenceNumberRegex();

    // INSDC FT 3.4.2.1(e): remote entry identifier "accession[.version]" then ':'.
    [GeneratedRegex(@"^(?<acc>[A-Za-z][A-Za-z0-9_]*)(?:\.(?<ver>\d+))?:")]
    private static partial Regex RemoteReferenceRegex();

    // INSDC FT 3.4.2.1(c): deprecated single base from a range, "n.m" (single period,
    // e.g. 102.110), possibly complemented.
    [GeneratedRegex(@"^(?:complement\()?\d+\.\d+\)?$", RegexOptions.IgnoreCase)]
    private static partial Regex SingleBaseFromRangeRegex();

    #endregion
}
