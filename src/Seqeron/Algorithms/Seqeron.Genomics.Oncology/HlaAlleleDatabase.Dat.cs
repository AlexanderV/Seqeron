using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

// Reader of the EMBL flat file hla.dat (unit HLA-DB-001). Research-grade, alpha, not for clinical or diagnostic use.
public sealed partial class HlaAlleleDatabase
{
    /// <summary>
    /// Reads <c>hla.dat</c> (IPD-IMGT/HLA Manual, "based on the EMBL Nucleotide User Manual") entry by entry. Lazy: an entry is
    /// yielded as soon as its <c>//</c> line is read, so a 350 MB file is never held in memory. Per entry: <c>ID</c> (accession,
    /// <c>SV</c>, length), the <c>DE</c> lines, the <c>FT</c> feature table (key from column 6, text from column 22; unknown keys
    /// and qualifiers are kept, <c>/translation</c> and <c>join(</c> locations may span several lines) and the lower-case
    /// <c>SQ</c> block (returned upper-case). Deleted-allele stubs (<c>0 BP.</c>, no sequence) are returned with
    /// <see cref="HlaDatEntry.IsStub"/>. Other line codes are ignored.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file.</param>
    /// <returns>The entries in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">(on enumeration) A line outside an entry is not blank, an <c>ID</c> line lacks its accession,
    /// <c>SV</c> or length, a location is malformed, a CDS lies outside the sequence, the <c>SQ</c> block is not as long as the
    /// <c>ID</c> line declares, or an entry ends without <c>//</c>.</exception>
    public static IEnumerable<HlaDatEntry> ParseDat(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ReadDat(reader);
    }

    private sealed class DatEntryBuilder(string id, int version, int declaredLength, int line)
    {
        public string Id { get; } = id;

        public int Version { get; } = version;

        public int DeclaredLength { get; } = declaredLength;

        public int Line { get; } = line;

        public List<string> Description { get; } = [];

        public List<DatFeatureBuilder> Features { get; } = [];

        public StringBuilder Sequence { get; } = new();

        public bool InSequence { get; set; }
    }

    private sealed class DatFeatureBuilder(string key, string location, int line)
    {
        private readonly List<(string Name, StringBuilder Raw)> _qualifiers = [];
        private bool _openQuote;

        public string Key { get; } = key;

        public string Location { get; private set; } = location;

        public int Line { get; } = line;

        public void AddText(string text)
        {
            if (_openQuote)
            {
                (string name, StringBuilder raw) = _qualifiers[^1];
                if (name != "translation")
                {
                    raw.Append(' ');
                }

                raw.Append(text);
                _openQuote = ((text.Count(c => c == '"') & 1) == 1) ^ _openQuote;
            }
            else if (text.StartsWith('/'))
            {
                int eq = text.IndexOf('=');
                string name = (eq < 0 ? text[1..] : text[1..eq]).Trim();
                string raw = eq < 0 ? string.Empty : text[(eq + 1)..].Trim();
                _qualifiers.Add((name, new StringBuilder(raw)));
                _openQuote = (raw.Count(c => c == '"') & 1) == 1;
            }
            else if (_qualifiers.Count == 0)
            {
                Location += text;
            }
        }

        public List<KeyValuePair<string, string>> Qualifiers() =>
            _qualifiers.Select(q => new KeyValuePair<string, string>(q.Name, Unquote(q.Raw.ToString()))).ToList();

        private static string Unquote(string raw) =>
            raw.Length >= 2 && raw[0] == '"' && raw[^1] == '"' ? raw[1..^1].Replace("\"\"", "\"", StringComparison.Ordinal) : raw;
    }

    private static IEnumerable<HlaDatEntry> ReadDat(TextReader reader)
    {
        var lines = new NumberedReader(reader);
        DatEntryBuilder? entry = null;
        string? line;
        while ((line = lines.ReadLine()) is not null)
        {
            if (entry is null)
            {
                if (line.Trim().Length > 0)
                {
                    entry = StartEntry(line, lines.LineNumber);
                }

                continue;
            }

            if (line.StartsWith("//", StringComparison.Ordinal))
            {
                yield return FinishEntry(entry);
                entry = null;
            }
            else
            {
                ReadEntryLine(entry, line, lines.LineNumber);
            }
        }

        if (entry is not null)
        {
            throw new FormatException($"line {lines.LineNumber}: entry {entry.Id} (starting at line {entry.Line}) ends without '//'.");
        }
    }

    private static DatEntryBuilder StartEntry(string line, int number)
    {
        Match m = DatIdLine().Match(line);
        if (!line.StartsWith("ID", StringComparison.Ordinal) || !m.Success)
        {
            throw new FormatException($"line {number}: expected 'ID   <accession>; SV <n>; ...; <length> BP.' but found '{Shorten(line)}'.");
        }

        return new DatEntryBuilder(
            m.Groups[1].Value,
            int.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture),
            int.Parse(m.Groups[3].Value, CultureInfo.InvariantCulture),
            number);
    }

    [GeneratedRegex(@"^ID\s+([^;\s]+);\s*SV\s+(\d+);.*?(\d+)\s+BP\.?\s*$", RegexOptions.CultureInvariant)]
    private static partial Regex DatIdLine();

    private static void ReadEntryLine(DatEntryBuilder entry, string line, int number)
    {
        if (line.StartsWith("SQ", StringComparison.Ordinal))
        {
            entry.InSequence = true;
            return;
        }

        if (entry.InSequence)
        {
            foreach (char c in line)
            {
                if (char.IsAsciiLetter(c))
                {
                    entry.Sequence.Append(char.ToUpperInvariant(c));
                }
            }

            return;
        }

        if (line.StartsWith("DE", StringComparison.Ordinal))
        {
            entry.Description.Add(line.Length > 5 ? line[5..].Trim() : string.Empty);
        }
        else if (line.StartsWith("FT", StringComparison.Ordinal))
        {
            ReadFeatureLine(entry, line, number);
        }
    }

    private static void ReadFeatureLine(DatEntryBuilder entry, string line, int number)
    {
        if (line.Length <= 5)
        {
            return;
        }

        if (line[5] != ' ')
        {
            string[] parts = line[5..].Split((char[]?)null, 2, StringSplitOptions.RemoveEmptyEntries);
            entry.Features.Add(new DatFeatureBuilder(parts[0], parts.Length > 1 ? parts[1].Trim() : string.Empty, number));
            return;
        }

        string text = line[5..].Trim();
        if (text.Length > 0 && entry.Features.Count > 0)
        {
            entry.Features[^1].AddText(text);
        }
    }

    private static HlaDatEntry FinishEntry(DatEntryBuilder entry)
    {
        string sequence = entry.Sequence.ToString();
        if (sequence.Length != entry.DeclaredLength)
        {
            throw new FormatException($"line {entry.Line}: entry {entry.Id} declares {entry.DeclaredLength} BP but its SQ block has {sequence.Length}.");
        }

        var features = new List<HlaDatFeature>(entry.Features.Count);
        HlaCds? cds = null;
        string? translation = null;
        string? allele = null;
        bool stub = entry.DeclaredLength == 0;
        foreach (DatFeatureBuilder f in entry.Features)
        {
            List<KeyValuePair<string, string>> qualifiers = f.Qualifiers();
            ParsedLocation location = ParseLocation(f.Location, f.Line);
            features.Add(new HlaDatFeature(f.Key, f.Location, location.Start, location.End, qualifiers));
            if (f.Key != "CDS" || cds is not null || stub)
            {
                continue;
            }

            if (location.Complement)
            {
                throw new FormatException($"line {f.Line}: a complement CDS location is not supported (IPD-IMGT/HLA entries are forward-strand).");
            }

            if (location.End > sequence.Length)
            {
                throw new FormatException($"line {f.Line}: the CDS location '{f.Location}' lies outside the {sequence.Length} nt sequence.");
            }

            cds = new HlaCds(location.Segments, location.Partial5, location.Partial3, CodonStartOf(qualifiers, f.Line), qualifiers.Any(q => q.Key == "pseudo"));
            translation = qualifiers.FirstOrDefault(q => q.Key == "translation").Value;
            allele = qualifiers.FirstOrDefault(q => q.Key == "allele").Value;
        }

        return new HlaDatEntry(
            entry.Id,
            entry.Version,
            entry.DeclaredLength,
            string.Join(' ', entry.Description),
            allele,
            stub,
            cds,
            translation,
            sequence,
            features);
    }

    private static int CodonStartOf(List<KeyValuePair<string, string>> qualifiers, int line)
    {
        string? text = qualifiers.FirstOrDefault(q => q.Key == "codon_start").Value;
        if (text is null)
        {
            return 1;
        }

        return int.TryParse(text, NumberStyles.None, CultureInfo.InvariantCulture, out int value) && value is >= 1 and <= 3
            ? value
            : throw new FormatException($"line {line}: /codon_start '{text}' is not 1, 2 or 3.");
    }

    private readonly record struct ParsedLocation(IReadOnlyList<(int Start, int End)> Segments, bool Partial5, bool Partial3, bool Complement)
    {
        public int Start => Segments.Min(s => s.Start);

        public int End => Segments.Max(s => s.End);
    }

    // EMBL location: [complement(]join|order(a..b,c..d,...)[)] with optional '<' / '>' partial markers; a single base 'n' is n..n.
    private static ParsedLocation ParseLocation(string location, int line)
    {
        string text = location.Replace(" ", string.Empty, StringComparison.Ordinal);
        bool complement = false;
        while (WrappedLocation().Match(text) is { Success: true } wrapped)
        {
            complement |= wrapped.Groups[1].Value == "complement";
            text = wrapped.Groups[2].Value;
        }

        var segments = new List<(int Start, int End)>();
        bool partial5 = false;
        bool partial3 = false;
        foreach (string part in text.Split(','))
        {
            Match m = LocationRange().Match(part);
            if (!m.Success)
            {
                throw new FormatException($"line {line}: '{location}' is not an EMBL location (a..b, join(a..b,c..d)).");
            }

            int start = int.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture);
            int end = m.Groups[4].Success ? int.Parse(m.Groups[4].Value, CultureInfo.InvariantCulture) : start;
            if (start < 1 || end < start)
            {
                throw new FormatException($"line {line}: location range '{part}' is not an ascending 1-based range.");
            }

            partial5 |= m.Groups[1].Value == "<" || m.Groups[3].Value == "<";
            partial3 |= m.Groups[1].Value == ">" || m.Groups[3].Value == ">";
            segments.Add((start, end));
        }

        return new ParsedLocation(segments, partial5, partial3, complement);
    }

    [GeneratedRegex(@"^(join|order|complement)\((.*)\)$", RegexOptions.CultureInvariant)]
    private static partial Regex WrappedLocation();

    [GeneratedRegex(@"^([<>]?)(\d+)(?:\.\.([<>]?)(\d+))?$", RegexOptions.CultureInvariant)]
    private static partial Regex LocationRange();

    #region CDS and translation

    /// <summary>
    /// The coding sequence of an entry: the segments of its <c>CDS</c> <c>join(...)</c> cut from the <c>SQ</c> sequence and
    /// concatenated in location order (upper-case; the <c>/codon_start</c> offset is not applied). Equal to the
    /// <c>hla_nuc.fasta</c> record of the same AlleleID for a complete CDS. Empty for a stub or an entry without a CDS.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="entry">An entry returned by <see cref="ParseDat(TextReader)"/>.</param>
    /// <returns>The joined sequence.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="entry"/> is null.</exception>
    public static string GetCdsSequence(HlaDatEntry entry)
    {
        ArgumentNullException.ThrowIfNull(entry);
        if (entry.Cds is null)
        {
            return string.Empty;
        }

        var sb = new StringBuilder();
        foreach ((int start, int end) in entry.Cds.Segments)
        {
            sb.Append(entry.Sequence, start - 1, end - start + 1);
        }

        return sb.ToString();
    }

    /// <summary>
    /// Translates the CDS with the standard genetic code (NCBI table 1, through <see cref="Translator"/>): the first
    /// <c>/codon_start − 1</c> nucleotides are dropped, translation ends before the first stop codon (the stop is not part of the
    /// protein) and an incomplete last codon is ignored. For a complete CDS the result equals the entry's
    /// <c>/translation</c> and the <c>hla_prot.fasta</c> record; a null allele stops at its premature stop.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="entry">An entry returned by <see cref="ParseDat(TextReader)"/>.</param>
    /// <returns>The protein, or null for a stub or an entry without a CDS.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="entry"/> is null.</exception>
    public static string? TranslateCds(HlaDatEntry entry)
    {
        ArgumentNullException.ThrowIfNull(entry);
        if (entry.Cds is null)
        {
            return null;
        }

        string cds = GetCdsSequence(entry);
        int offset = Math.Min(entry.Cds.CodonStart - 1, cds.Length);
        int usable = (cds.Length - offset) / 3 * 3;
        return Translator.Translate(cds.Substring(offset, usable), toFirstStop: true).Sequence;
    }

    #endregion
}
