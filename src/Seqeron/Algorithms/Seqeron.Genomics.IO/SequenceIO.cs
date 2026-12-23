using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Provides parsers and writers for various bioinformatics file formats.
/// Supports GenBank, EMBL, GFF, BED, and other common formats.
/// </summary>
public static class SequenceIO
{
    #region Records and Types

    /// <summary>
    /// Represents a feature annotation on a sequence.
    /// </summary>
    public readonly record struct SequenceFeature(
        string Type,
        int Start,
        int End,
        char Strand,
        IReadOnlyDictionary<string, string> Qualifiers)
    {
        private readonly IReadOnlyDictionary<string, IReadOnlyList<string>>? _values;

        /// <summary>The INSDC location string (join/complement structure), when known.</summary>
        public string? Location { get; init; }

        /// <summary>All values of each qualifier, in file order.</summary>
        public IReadOnlyDictionary<string, IReadOnlyList<string>> QualifierValues
        {
            get => _values ?? (Qualifiers ?? new Dictionary<string, string>())
                .ToDictionary(kv => kv.Key, kv => (IReadOnlyList<string>)new[] { kv.Value });
            init => _values = value;
        }
    }

    /// <summary>
    /// Represents a reference citation.
    /// </summary>
    public readonly record struct Reference(
        int Number,
        string Authors,
        string Title,
        string Journal,
        string? PubMed = null);

    /// <summary>
    /// Represents a complete annotated sequence record.
    /// </summary>
    public readonly record struct SequenceRecord(
        string Id,
        string? Accession,
        string? Description,
        string Sequence,
        string? Organism,
        string? Taxonomy,
        DateTime? Date,
        IReadOnlyList<SequenceFeature> Features,
        IReadOnlyList<Reference> References,
        IReadOnlyDictionary<string, string> Metadata);

    /// <summary>
    /// Represents a BED format entry.
    /// </summary>
    public readonly record struct BedEntry(
        string Chromosome,
        int Start,
        int End,
        string? Name = null,
        int? Score = null,
        char? Strand = null,
        int? ThickStart = null,
        int? ThickEnd = null,
        string? ItemRgb = null);

    /// <summary>
    /// Represents a GFF/GTF format entry.
    /// </summary>
    public readonly record struct GffEntry(
        string SeqId,
        string Source,
        string Type,
        int Start,
        int End,
        double? Score,
        char Strand,
        int? Phase,
        IReadOnlyDictionary<string, string> Attributes);

    /// <summary>
    /// Represents a SAM/BAM alignment record (simplified).
    /// </summary>
    public readonly record struct SamRecord(
        string ReadName,
        int Flag,
        string ReferenceName,
        int Position,
        int MappingQuality,
        string Cigar,
        string Sequence,
        string Quality);

    #endregion

    #region GenBank Parser

    /// <summary>
    /// Parses a GenBank format file.
    /// </summary>
    public static IEnumerable<SequenceRecord> ParseGenBank(TextReader reader)
    {
        string? line;
        var currentRecord = new StringBuilder();

        while ((line = reader.ReadLine()) != null)
        {
            currentRecord.AppendLine(line);

            if (line.StartsWith("//"))
            {
                var record = ParseGenBankRecord(currentRecord.ToString());
                if (record != null)
                    yield return record.Value;
                currentRecord.Clear();
            }
        }
    }

    /// <summary>
    /// Parses a GenBank format string.
    /// </summary>
    public static IEnumerable<SequenceRecord> ParseGenBankString(string content)
    {
        using var reader = new StringReader(content);
        foreach (var record in ParseGenBank(reader))
            yield return record;
    }

    // Parsing and writing are GenBankParser's; this class only maps to its format-neutral records.
    private static SequenceRecord? ParseGenBankRecord(string content)
    {
        var records = GenBankParser.Parse(content).Take(1).ToList();
        return records.Count > 0 ? ToSequenceRecord(records[0]) : null;
    }

    private static SequenceRecord ToSequenceRecord(GenBankParser.GenBankRecord record)
    {
        var features = record.Features.Select(f => new SequenceFeature(
            f.Key,
            f.Location.Start,
            f.Location.End,
            f.Location.IsComplement ? '-' : '+',
            f.Qualifiers)
        {
            Location = f.Location.RawLocation,
            QualifierValues = f.QualifierValues
        }).ToList();

        var references = record.References.Select(r => new Reference(
            r.Number, r.Authors, r.Title, r.Journal, r.PubMed.Length > 0 ? r.PubMed : null)).ToList();

        var metadata = new Dictionary<string, string>(record.AdditionalFields);
        void Add(string key, string? value)
        {
            if (!string.IsNullOrEmpty(value)) metadata[key] = value;
        }
        Add("MoleculeType", record.MoleculeType);
        Add("Topology", record.Topology);
        Add("Division", record.Division);
        Add("Version", record.Version);
        Add("Keywords", string.Join("; ", record.Keywords));
        Add("Comment", record.Comment);
        if (record.LengthUnit == "aa") Add("LengthUnit", "aa");

        return new SequenceRecord(
            Id: record.Locus,
            Accession: record.Accession.Length > 0 ? record.Accession : null,
            Description: record.Definition.Length > 0 ? record.Definition : null,
            Sequence: record.Sequence,
            Organism: record.Organism.Length > 0 ? record.Organism : null,
            Taxonomy: record.Taxonomy,
            Date: record.Date,
            Features: features,
            References: references,
            Metadata: metadata);
    }

    /// <summary>
    /// Writes a sequence record in GenBank format (<see cref="GenBankParser.ToGenBankString"/>).
    /// </summary>
    public static string ToGenBank(SequenceRecord record)
    {
        var metadata = record.Metadata ?? new Dictionary<string, string>();
        string Meta(string key, string fallback = "") => metadata.GetValueOrDefault(key, fallback);

        var features = (record.Features ?? Array.Empty<SequenceFeature>()).Select(f =>
        {
            var location = f.Location;
            if (string.IsNullOrEmpty(location))
            {
                location = string.Create(CultureInfo.InvariantCulture, $"{f.Start}..{f.End}");
                if (f.Strand == '-')
                    location = $"complement({location})";
            }
            return new GenBankParser.Feature(f.Type, GenBankParser.ParseLocation(location), f.Qualifiers)
            {
                QualifierValues = f.QualifierValues
            };
        }).ToList();

        var references = (record.References ?? Array.Empty<Reference>()).Select(r =>
            new GenBankParser.Reference(r.Number, r.Authors, r.Title, r.Journal, r.PubMed ?? "", null, null)).ToList();

        var keywords = Meta("Keywords").Split(';', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        var comment = metadata.GetValueOrDefault("Comment");

        return GenBankParser.ToGenBankString(new GenBankParser.GenBankRecord(
            record.Id,
            record.Sequence.Length,
            Meta("MoleculeType", Meta("LengthUnit") == "aa" ? "" : "DNA"),
            Meta("Topology", "linear"),
            Meta("Division", "UNK"),
            record.Date,
            record.Description ?? "",
            record.Accession ?? "",
            Meta("Version"),
            keywords,
            record.Organism ?? "",
            record.Taxonomy ?? "",
            references,
            features,
            record.Sequence,
            new Dictionary<string, string>())
        {
            Comment = comment,
            LengthUnit = Meta("LengthUnit", "bp")
        });
    }

    #endregion

    #region EMBL Parser

    /// <summary>
    /// Parses an EMBL format file.
    /// </summary>
    public static IEnumerable<SequenceRecord> ParseEmbl(TextReader reader)
    {
        string? line;
        var currentRecord = new StringBuilder();

        while ((line = reader.ReadLine()) != null)
        {
            currentRecord.AppendLine(line);

            if (line.StartsWith("//"))
            {
                var record = ParseEmblRecord(currentRecord.ToString());
                if (record != null)
                    yield return record.Value;
                currentRecord.Clear();
            }
        }
    }

    /// <summary>
    /// Parses an EMBL format string.
    /// </summary>
    public static IEnumerable<SequenceRecord> ParseEmblString(string content)
    {
        using var reader = new StringReader(content);
        foreach (var record in ParseEmbl(reader))
            yield return record;
    }

    private static SequenceRecord? ParseEmblRecord(string content)
    {
        var lines = content.Split('\n');

        string? id = null;
        string? accession = null;
        string? description = null;
        string? organism = null;
        var features = new List<SequenceFeature>();
        var metadata = new Dictionary<string, string>();
        var sequence = new StringBuilder();

        bool inSequence = false;

        foreach (var rawLine in lines)
        {
            string line = rawLine.TrimEnd('\r');
            if (line.Length < 2) continue;

            string lineType = line.Length >= 2 ? line.Substring(0, 2) : "";
            string lineContent = line.Length > 5 ? line.Substring(5) : "";

            switch (lineType)
            {
                case "ID":
                    var idParts = lineContent.Split(';')[0].Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries);
                    if (idParts.Length > 0) id = idParts[0];
                    break;

                case "AC":
                    accession = lineContent.Split(';')[0].Trim();
                    break;

                case "DE":
                    description = (description ?? "") + lineContent.Trim() + " ";
                    break;

                case "OS":
                    organism = lineContent.Trim();
                    break;

                case "SQ":
                    inSequence = true;
                    break;

                case "  " when inSequence:
                    var seqLine = Regex.Replace(line, @"[\s\d]", "");
                    sequence.Append(seqLine);
                    break;
            }
        }

        if (id == null)
            return null;

        return new SequenceRecord(
            Id: id,
            Accession: accession,
            Description: description?.Trim(),
            Sequence: sequence.ToString().ToUpperInvariant(),
            Organism: organism,
            Taxonomy: null,
            Date: null,
            Features: features,
            References: new List<Reference>(),
            Metadata: metadata);
    }

    #endregion

    #region BED Parser

    /// <summary>
    /// Parses a BED format file. Each line is read by the canonical <see cref="BedParser"/> line parser (BEDv1 / UCSC
    /// validation, <c>[ \t]+</c> separators, skipped header and comment lines); unlike <see cref="BedParser.Parse(TextReader, BedParser.BedFormat)"/>
    /// the layout is taken from each line's own field count, so lines of different widths are all kept.
    /// </summary>
    public static IEnumerable<BedEntry> ParseBed(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ParseBedIterator(reader);
    }

    private static IEnumerable<BedEntry> ParseBedIterator(TextReader reader)
    {
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            line = line.Trim();
            if (BedParser.IsNonDataLine(line))
                continue;

            if (BedParser.ParseDataLine(line) is { } r)
            {
                yield return new BedEntry(
                    Chromosome: r.Chrom,
                    Start: r.ChromStart,
                    End: r.ChromEnd,
                    Name: r.Name,
                    Score: r.Score,
                    Strand: r.Strand,
                    ThickStart: r.ThickStart,
                    ThickEnd: r.ThickEnd,
                    ItemRgb: r.ItemRgb);
            }
        }
    }

    /// <summary>
    /// Parses a BED format string.
    /// </summary>
    public static IEnumerable<BedEntry> ParseBedString(string content)
    {
        using var reader = new StringReader(content);
        foreach (var entry in ParseBed(reader))
            yield return entry;
    }

    /// <summary>
    /// Writes BED entries to a string: BED3, or BED6 when a name is present, BED8 when a thickStart is also present,
    /// BED9 when an itemRgb is also present. Lines are formatted by the canonical <see cref="BedParser"/> writer
    /// (missing score <c>0</c>, strand <c>.</c>, thickEnd = End).
    /// </summary>
    public static string ToBed(IEnumerable<BedEntry> entries)
    {
        var sb = new StringBuilder();

        foreach (var entry in entries)
        {
            int fieldCount = 3;
            if (entry.Name != null)
            {
                fieldCount = 6;
                if (entry.ThickStart != null)
                    fieldCount = entry.ItemRgb == null ? 8 : 9;
            }

            var record = new BedParser.BedRecord(
                entry.Chromosome, entry.Start, entry.End, entry.Name, entry.Score, entry.Strand,
                entry.ThickStart, entry.ThickEnd, entry.ItemRgb);
            sb.Append(BedParser.FormatLine(record, fieldCount));
            sb.AppendLine();
        }

        return sb.ToString();
    }

    #endregion

    #region GFF Parser

    /// <summary>
    /// Parses GFF3 / GTF / GFF2 text. Delegates to the canonical
    /// <see cref="GffParser.Parse(TextReader, GffParser.GffFormat)"/> (dialect auto-detection).
    /// </summary>
    public static IEnumerable<GffEntry> ParseGff(TextReader reader)
    {
        foreach (var r in GffParser.Parse(reader))
        {
            yield return new GffEntry(r.Seqid, r.Source, r.Type, r.Start, r.End, r.Score, r.Strand, r.Phase,
                r.Attributes);
        }
    }

    /// <summary>
    /// Parses a GFF3/GTF format string.
    /// </summary>
    public static IEnumerable<GffEntry> ParseGffString(string content)
    {
        using var reader = new StringReader(content);
        foreach (var entry in ParseGff(reader))
            yield return entry;
    }

    /// <summary>
    /// Writes GFF entries to a string as GFF3, or as GTF 2.2 when <paramref name="gff3"/> is false.
    /// Delegates to <see cref="GffParser.WriteToStream"/>.
    /// </summary>
    public static string ToGff(IEnumerable<GffEntry> entries, bool gff3 = true)
    {
        using var writer = new StringWriter();
        GffParser.WriteToStream(
            writer,
            entries.Select(e => new GffParser.GffRecord(
                e.SeqId, e.Source, e.Type, e.Start, e.End, e.Score, e.Strand, e.Phase, e.Attributes)),
            gff3 ? GffParser.GffFormat.GFF3 : GffParser.GffFormat.GTF);
        return writer.ToString();
    }

    #endregion

    #region SAM Parser

    /// <summary>
    /// Parses a SAM format file (simplified, alignments only).
    /// </summary>
    public static IEnumerable<SamRecord> ParseSam(TextReader reader)
    {
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.StartsWith('@')) continue; // Skip header

            var record = ParseSamLine(line);
            if (record != null)
                yield return record.Value;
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

    private static SamRecord? ParseSamLine(string line)
    {
        var fields = line.Split('\t');
        if (fields.Length < 11) return null;

        if (!int.TryParse(fields[1], out int flag)) return null;
        if (!int.TryParse(fields[3], out int pos)) return null;
        if (!int.TryParse(fields[4], out int mapq)) return null;

        return new SamRecord(
            ReadName: fields[0],
            Flag: flag,
            ReferenceName: fields[2],
            Position: pos,
            MappingQuality: mapq,
            Cigar: fields[5],
            Sequence: fields[9],
            Quality: fields[10]);
    }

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

    #region VCF Parser

    /// <summary>
    /// Represents a VCF variant record.
    /// </summary>
    public readonly record struct VcfRecord(
        string Chromosome,
        int Position,
        string Id,
        string Reference,
        IReadOnlyList<string> Alternatives,
        double? Quality,
        string Filter,
        IReadOnlyDictionary<string, string> Info,
        IReadOnlyList<string> SampleData);

    /// <summary>
    /// Parses a VCF format file.
    /// </summary>
    public static IEnumerable<VcfRecord> ParseVcf(TextReader reader)
    {
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.StartsWith('#')) continue;

            var record = ParseVcfLine(line);
            if (record != null)
                yield return record.Value;
        }
    }

    /// <summary>
    /// Parses a VCF format string.
    /// </summary>
    public static IEnumerable<VcfRecord> ParseVcfString(string content)
    {
        using var reader = new StringReader(content);
        foreach (var record in ParseVcf(reader))
            yield return record;
    }

    // Field parsing is VcfParser's; only this record's raw FILTER and sample strings are kept here.
    private static VcfRecord? ParseVcfLine(string line)
    {
        if (VcfParser.ParseLine(line, sampleNames: null) is not { } parsed)
            return null;

        var fields = line.Split('\t');
        return new VcfRecord(
            Chromosome: parsed.Chrom,
            Position: parsed.Pos,
            Id: parsed.Id,
            Reference: parsed.Ref,
            Alternatives: parsed.Alt,
            Quality: parsed.Qual,
            Filter: fields[6],
            Info: parsed.Info,
            SampleData: fields.Skip(9).ToList());
    }

    #endregion

    #region Phylip Format

    /// <summary>
    /// Parses a Phylip format alignment (sequential or interleaved).
    /// </summary>
    public static IEnumerable<(string Name, string Sequence)> ParsePhylip(TextReader reader)
    {
        string? header = reader.ReadLine()?.Trim();
        if (header == null) yield break;

        var headerParts = header.Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries);
        if (headerParts.Length < 2) yield break;

        _ = int.Parse(headerParts[0]);
        // int seqLen = int.Parse(headerParts[1]); // Not strictly needed

        var names = new List<string>();
        var sequences = new List<StringBuilder>();

        string? line;
        int seqIndex = 0;
        bool firstBlock = true;

        while ((line = reader.ReadLine()) != null)
        {
            line = line.TrimEnd();
            if (string.IsNullOrWhiteSpace(line))
            {
                if (sequences.Count > 0)
                {
                    firstBlock = false;
                    seqIndex = 0;
                }
                continue;
            }

            if (firstBlock)
            {
                // First block: name + sequence
                string name = line.Length >= 10 ? line.Substring(0, 10).Trim() : line.Split(' ')[0];
                string seq = line.Length > 10 ? line.Substring(10).Replace(" ", "") : "";

                names.Add(name);
                sequences.Add(new StringBuilder(seq));
            }
            else
            {
                // Subsequent blocks: sequence continuation
                if (seqIndex < sequences.Count)
                {
                    sequences[seqIndex].Append(line.Replace(" ", ""));
                    seqIndex++;
                }
            }
        }

        for (int i = 0; i < names.Count; i++)
        {
            yield return (names[i], sequences[i].ToString());
        }
    }

    /// <summary>
    /// Writes sequences in Phylip format.
    /// </summary>
    public static string ToPhylip(IEnumerable<(string Name, string Sequence)> sequences, bool interleaved = false)
    {
        var seqList = sequences.ToList();
        if (seqList.Count == 0) return "";

        var sb = new StringBuilder();
        int seqLen = seqList[0].Sequence.Length;

        sb.AppendLine($" {seqList.Count} {seqLen}");

        if (!interleaved)
        {
            // Sequential format
            foreach (var (name, seq) in seqList)
            {
                string paddedName = name.PadRight(10).Substring(0, 10);
                sb.AppendLine($"{paddedName}{seq}");
            }
        }
        else
        {
            // Interleaved format
            int blockSize = 60;
            for (int pos = 0; pos < seqLen; pos += blockSize)
            {
                foreach (var (name, seq) in seqList)
                {
                    if (pos == 0)
                    {
                        string paddedName = name.PadRight(10).Substring(0, 10);
                        sb.Append(paddedName);
                    }
                    else
                    {
                        sb.Append("          "); // 10 spaces
                    }

                    int len = Math.Min(blockSize, seqLen - pos);
                    sb.AppendLine(seq.Substring(pos, len));
                }
                sb.AppendLine();
            }
        }

        return sb.ToString();
    }

    #endregion

    #region Clustal Format

    /// <summary>
    /// Parses a Clustal format alignment.
    /// </summary>
    public static IEnumerable<(string Name, string Sequence)> ParseClustal(TextReader reader)
    {
        var sequences = new Dictionary<string, StringBuilder>();
        var order = new List<string>();

        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (string.IsNullOrWhiteSpace(line) || line.StartsWith("CLUSTAL") ||
                line.Contains('*') || line.Contains(':') || line.Contains('.'))
            {
                // Skip header and conservation lines
                continue;
            }

            var parts = line.Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries);
            if (parts.Length >= 2)
            {
                string name = parts[0];
                string seq = parts[1];

                if (!sequences.TryGetValue(name, out StringBuilder? value))
                {
                    value = new StringBuilder();
                    sequences[name] = value;
                    order.Add(name);
                }

                value.Append(seq);
            }
        }

        foreach (string name in order)
        {
            yield return (name, sequences[name].ToString());
        }
    }

    #endregion
}

