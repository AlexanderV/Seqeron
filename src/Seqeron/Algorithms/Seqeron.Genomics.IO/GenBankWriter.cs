using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

public static partial class GenBankParser
{
    #region Writing

    private const int LineWidth = 80;
    private const int HeaderIndent = 12;
    private const int QualifierIndent = 21;

    // Qualifiers written without quotes (same set as Biopython's GenBank writer).
    private static readonly HashSet<string> UnquotedQualifiers = new(StringComparer.Ordinal)
    {
        "anticodon", "citation", "codon_start", "compare", "direction", "estimated_length", "number",
        "rpt_type", "rpt_unit_range", "tag_peptide", "transl_except", "transl_table"
    };

    // INSDC Feature Table: qualifiers that take no value.
    private static readonly HashSet<string> ValuelessQualifiers = new(StringComparer.Ordinal)
    {
        "environmental_sample", "focus", "germline", "macronuclear", "partial", "proviral", "pseudo",
        "rearranged", "ribosomal_slippage", "trans_splicing", "transgenic"
    };

    /// <summary>
    /// Writes a record in the GenBank flat file format (release notes 3.4; INSDC feature table):
    /// column-formatted LOCUS line, wrapped header fields, references, the feature table with
    /// the original location strings and all qualifier values, and the sequence, ended by "//".
    /// </summary>
    public static string ToGenBankString(GenBankRecord record)
    {
        var sb = new StringBuilder();

        WriteLocusLine(sb, record);
        var definition = record.Definition ?? "";
        WriteHeader(sb, "DEFINITION", definition.EndsWith('.') ? definition : definition + ".");
        WriteHeader(sb, "ACCESSION", string.Join(' ', record.Accessions));
        var version = record.Version ?? "";
        if (record.GenInfoIdentifier is { } gi)
            version += "  GI:" + gi;
        if (version.Length > 0)
            WriteRawLine(sb, "VERSION", version);
        for (int i = 0; i < record.DbLinks.Count; i++)
            WriteRawLine(sb, i == 0 ? "DBLINK" : "", record.DbLinks[i]);
        if (record.DbSource is { } dbSource)
            WriteHeader(sb, "DBSOURCE", dbSource);

        var keywords = record.Keywords is { Count: > 0 } ? string.Join("; ", record.Keywords) : "";
        WriteHeader(sb, "KEYWORDS", keywords + ".");

        if (record.AdditionalFields?.TryGetValue("SEGMENT", out var segment) == true)
            WriteRawLine(sb, "SEGMENT", segment);

        var organism = string.IsNullOrEmpty(record.Organism) ? "." : record.Organism;
        WriteHeader(sb, "SOURCE", record.SourceName ?? organism);
        WriteHeader(sb, "  ORGANISM", organism);
        var taxonomy = record.Taxonomy ?? "";
        WriteHeader(sb, "", taxonomy.EndsWith('.') ? taxonomy : taxonomy + ".");

        foreach (var reference in record.References ?? Array.Empty<Reference>())
            WriteReference(sb, reference);

        if (record.Comment is { } comment)
        {
            bool first = true;
            foreach (var line in comment.Split('\n'))
            {
                WriteRawLine(sb, first ? "COMMENT" : "", line.TrimEnd('\r'));
                first = false;
            }
        }

        if (record.Features is { Count: > 0 })
        {
            sb.AppendLine("FEATURES             Location/Qualifiers");
            foreach (var feature in record.Features)
                WriteFeature(sb, feature);
        }

        var sequence = record.Sequence ?? "";
        var contig = record.Contig ?? record.AdditionalFields?.GetValueOrDefault("CONTIG");
        if (sequence.Length == 0 && contig is not null)
        {
            WriteHeader(sb, "CONTIG", contig.Replace("\n", ""), breakAfter: ',');
        }
        else
        {
            sb.AppendLine("ORIGIN");
            for (int i = 0; i < sequence.Length; i += 60)
            {
                sb.Append((i + 1).ToString(CultureInfo.InvariantCulture).PadLeft(9));
                for (int j = i; j < i + 60 && j < sequence.Length; j += 10)
                {
                    int count = Math.Min(10, sequence.Length - j);
                    for (int k = j; k < j + count; k++)
                        sb.Append(k == j ? " " : "").Append(char.ToLowerInvariant(sequence[k]));
                }
                sb.AppendLine();
            }
        }
        sb.AppendLine("//");
        return sb.ToString();
    }

    // LOCUS columns (3.4.4.2): name 13-28, length right-justified to 40, "bp" 42-43, strandedness 45-47,
    // molecule type 48-53, topology 56-63, division 65-67, date 69-79.
    private static void WriteLocusLine(StringBuilder sb, GenBankRecord record)
    {
        var name = string.IsNullOrEmpty(record.Locus) ? "." : record.Locus.Replace(' ', '_');
        int length = string.IsNullOrEmpty(record.Sequence) ? record.SequenceLength : record.Sequence.Length;
        var lengthText = length.ToString(CultureInfo.InvariantCulture);
        var nameAndLength = name + " " + lengthText.PadLeft(Math.Max(0, 27 - name.Length));

        var molecule = record.MoleculeType ?? "";
        string strand = "";
        if (molecule.Length > 3 && molecule[2] == '-')
        {
            strand = molecule[..3];
            molecule = molecule[3..];
        }

        var date = (record.Date ?? new DateTime(1980, 1, 1, 0, 0, 0, DateTimeKind.Unspecified))
            .ToString("dd-MMM-yyyy", CultureInfo.InvariantCulture).ToUpperInvariant();
        var division = string.IsNullOrEmpty(record.Division) ? "UNK" : record.Division;

        sb.Append("LOCUS       ").Append(nameAndLength).Append(' ').Append(record.LengthUnit).Append(' ')
          .Append(strand.PadRight(3)).Append(molecule.PadRight(6)).Append("  ")
          .Append((record.Topology ?? "").PadRight(8)).Append(' ')
          .Append(division).Append(' ').AppendLine(date);
    }

    private static void WriteRawLine(StringBuilder sb, string keyword, string value) =>
        sb.AppendLine((keyword.PadRight(HeaderIndent) + value).TrimEnd());

    private static void WriteHeader(StringBuilder sb, string keyword, string value, char breakAfter = ' ')
    {
        bool first = true;
        foreach (var line in Wrap(value, LineWidth - HeaderIndent, breakAfter, hardBreak: false))
        {
            WriteRawLine(sb, first ? keyword : "", line);
            first = false;
        }
    }

    // Greedy wrapping. With breakAfter == ' ' a line is cut at a single space (which the reader puts
    // back); otherwise the line is cut after the separator. A token with no break point is kept whole
    // unless hardBreak (used for /translation, whose whitespace is not significant).
    private static IEnumerable<string> Wrap(string text, int width, char breakAfter, bool hardBreak)
    {
        int start = 0;
        while (text.Length - start > width)
        {
            var (cut, next) = FindBreak(text, start, width, breakAfter, hardBreak);
            if (cut < 0)
                break;
            yield return text[start..cut];
            start = next;
        }

        if (start < text.Length || start == 0)
            yield return text[start..];
    }

    // The last break point inside the width, else a hard cut, else the first break point after it.
    private static (int Cut, int Next) FindBreak(string text, int start, int width, char breakAfter, bool hardBreak)
    {
        for (int i = start + width; i > start; i--)
        {
            if (IsBreakPoint(text, i, breakAfter))
                return (breakAfter == ' ' ? i : i + 1, i + 1);
        }

        if (hardBreak)
            return (start + width, start + width);

        for (int i = start + width + 1; i < text.Length; i++)
        {
            if (IsBreakPoint(text, i, breakAfter))
                return (breakAfter == ' ' ? i : i + 1, i + 1);
        }

        return (-1, -1);
    }

    private static bool IsBreakPoint(string text, int i, char breakAfter)
    {
        if (text[i] != breakAfter || i + 1 >= text.Length)
            return false;
        if (breakAfter != ' ')
            return true;
        // Only a lone space survives the round trip, and a line must not end on a quote.
        return i > 0 && text[i - 1] != ' ' && text[i - 1] != '"' && text[i + 1] != ' ';
    }

    private static void WriteReference(StringBuilder sb, Reference reference)
    {
        var range = reference.BaseRange;
        if (range is null && reference is { BaseFrom: { } from, BaseTo: { } to })
            range = string.Create(CultureInfo.InvariantCulture, $"bases {from} to {to}");

        var number = reference.Number.ToString(CultureInfo.InvariantCulture);
        WriteHeader(sb, "REFERENCE", range is null ? number : $"{number.PadRight(3)}({range})");

        void Field(string keyword, string? value)
        {
            if (!string.IsNullOrEmpty(value))
                WriteHeader(sb, keyword, value);
        }

        Field("  AUTHORS", reference.Authors);
        Field("  CONSRTM", reference.Consortium);
        Field("  TITLE", reference.Title);
        Field("  JOURNAL", reference.Journal);
        Field("  MEDLINE", reference.Medline);
        Field("   PUBMED", reference.PubMed);
        Field("  REMARK", reference.Remark);
    }

    private static void WriteFeature(StringBuilder sb, Feature feature)
    {
        var location = feature.Location.RawLocation;
        if (string.IsNullOrEmpty(location))
        {
            location = string.Create(CultureInfo.InvariantCulture, $"{feature.Location.Start}..{feature.Location.End}");
            if (feature.Location.IsComplement)
                location = $"complement({location})";
        }

        var key = "     " + feature.Key.PadRight(15) + " ";
        foreach (var line in Wrap(location, LineWidth - QualifierIndent, ',', hardBreak: false))
        {
            sb.Append(key).AppendLine(line);
            key = new string(' ', QualifierIndent);
        }

        foreach (var (name, values) in feature.QualifierValues)
        {
            foreach (var value in values)
                WriteQualifier(sb, name, value);
        }
    }

    private static void WriteQualifier(StringBuilder sb, string name, string value)
    {
        string text;
        if (value == "true" && ValuelessQualifiers.Contains(name))
        {
            text = "/" + name;
        }
        else if (UnquotedQualifiers.Contains(name))
        {
            text = $"/{name}={value}";
        }
        else
        {
            // Embedded quotes are escaped by doubling them (3.4.12.3).
            text = $"/{name}=\"{value.Replace("\"", "\"\"")}\"";
        }

        bool sequenceValue = NoSpaceQualifierKeys.Contains(name);
        var indent = new string(' ', QualifierIndent);
        foreach (var line in Wrap(text, LineWidth - QualifierIndent, ' ', sequenceValue))
            sb.Append(indent).AppendLine(line);
    }

    #endregion
}
