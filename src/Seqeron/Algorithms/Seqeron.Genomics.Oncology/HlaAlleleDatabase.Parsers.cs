using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

// Text-format readers of the IPD-IMGT/HLA list, group, nomenclature and FASTA files (unit HLA-DB-001).
// Research-grade, alpha, not for clinical or diagnostic use.
public sealed partial class HlaAlleleDatabase
{
    private const string DateFormat = "yyyy-MM-dd";
    private const string CompactDateFormat = "yyyyMMdd";
    private const string ListColumnTitles = "AlleleID,Allele";

    /// <summary>A line reader that counts the lines it returned (CRLF and LF both end a line).</summary>
    private sealed class NumberedReader(TextReader reader)
    {
        public int LineNumber { get; private set; }

        public bool PeekIsHash() => reader.Peek() == '#';

        public string? ReadLine()
        {
            string? line = reader.ReadLine();
            if (line is not null)
            {
                LineNumber++;
            }

            return line;
        }
    }

    #region Release header

    /// <summary>
    /// Reads the <c>#</c> header of <c>release_version.txt</c> (or of any IPD-IMGT/HLA list file): lines
    /// <c># file: / # date: / # version: / # origin: / # repository: / # author:</c>, with unknown keys kept. Only the leading <c>#</c>
    /// lines are consumed. The release number is <c>1000·major + 10·minor + patch</c> of the <c># version:</c> value
    /// (<c>IPD-IMGT/HLA 3.66.0 → 3660</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file (it need not end with a newline).</param>
    /// <returns>The release identity.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">There is no header line, no <c># version:</c> line, or the version or date is malformed.</exception>
    public static HlaReleaseInfo ParseReleaseHeader(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var lines = new NumberedReader(reader);
        HlaReleaseInfo? info = ReadHeader(lines);
        if (info is null || info.Version.Length == 0)
        {
            throw new FormatException($"line {lines.LineNumber + 1}: no '# version:' header line.");
        }

        return info;
    }

    // Reads the leading '#' lines; null when there are none.
    private static HlaReleaseInfo? ReadHeader(NumberedReader lines)
    {
        var header = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        var lineOf = new Dictionary<string, int>(StringComparer.OrdinalIgnoreCase);
        bool any = false;
        while (lines.PeekIsHash())
        {
            string line = lines.ReadLine() ?? string.Empty;
            any = true;
            string text = line.TrimStart('#').Trim();
            int colon = text.IndexOf(':');
            if (colon > 0)
            {
                string key = text[..colon].Trim();
                header[key] = text[(colon + 1)..].Trim();
                lineOf[key] = lines.LineNumber;
            }
        }

        if (!any)
        {
            return null;
        }

        string version = header.GetValueOrDefault("version", string.Empty);
        int release = version.Length == 0 ? 0 : ReleaseNumberOf(version, lineOf["version"]);
        DateOnly? date = null;
        if (header.TryGetValue("date", out string? dateText))
        {
            if (!DateOnly.TryParseExact(dateText, DateFormat, CultureInfo.InvariantCulture, DateTimeStyles.None, out DateOnly parsed))
            {
                throw new FormatException($"line {lineOf["date"]}: header date '{dateText}' is not {DateFormat}.");
            }

            date = parsed;
        }

        return new HlaReleaseInfo(version, release, date, header);
    }

    private static int ReleaseNumberOf(string version, int line)
    {
        Match m = VersionNumber().Match(version);
        if (!m.Success)
        {
            throw new FormatException($"line {line}: header version '{version}' does not end with 'major.minor.patch'.");
        }

        return (1000 * int.Parse(m.Groups[1].Value, CultureInfo.InvariantCulture))
            + (10 * int.Parse(m.Groups[2].Value, CultureInfo.InvariantCulture))
            + int.Parse(m.Groups[3].Value, CultureInfo.InvariantCulture);
    }

    [GeneratedRegex(@"(\d{1,4})\.(\d{1,3})\.(\d{1,3})\s*$", RegexOptions.CultureInvariant)]
    private static partial Regex VersionNumber();

    #endregion

    #region Allelelist.txt

    /// <summary>
    /// Reads <c>Allelelist.txt</c> (<c>AlleleID,Allele</c>, six <c>#</c> header lines, names without <c>HLA-</c>). Each name is parsed
    /// by <see cref="OncologyAnalyzer.ParseHlaAllele(string)"/> (as written, else with <c>HLA-</c> prepended, for genes outside its
    /// <c>HLA-</c>-less list), so MICA/MICB/HFE one-field names, long fields (<c>A*01:1040</c>) and the suffixes N/L/S/C/A/Q are
    /// accepted while <c>G</c>, <c>P</c> and other letters are not.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file.</param>
    /// <param name="release">The header, or null when the file has no <c>#</c> lines (releases before 3.32.0).</param>
    /// <returns>The rows in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A row does not have two fields or its name is not a WHO allele name.</exception>
    public static IReadOnlyList<HlaAlleleListEntry> ParseAlleleList(TextReader reader, out HlaReleaseInfo? release)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var lines = new NumberedReader(reader);
        release = ReadHeader(lines);
        var entries = new List<HlaAlleleListEntry>();
        bool first = true;
        string? line;
        while ((line = lines.ReadLine()) is not null)
        {
            string text = line.Trim();
            if (text.Length == 0 || text[0] == '#')
            {
                continue;
            }

            if (first)
            {
                first = false;
                if (text.Equals(ListColumnTitles, StringComparison.OrdinalIgnoreCase))
                {
                    continue;
                }
            }

            string[] cells = text.Split(',');
            if (cells.Length != 2 || cells[0].Trim().Length == 0)
            {
                throw new FormatException($"line {lines.LineNumber}: expected 'AlleleID,Allele' but found '{text}'.");
            }

            string name = cells[1].Trim();
            if (!OncologyAnalyzer.TryParseHlaAllele(name, out OncologyAnalyzer.HlaAllele allele)
                && !OncologyAnalyzer.TryParseHlaAllele(HlaPrefix + name, out allele))
            {
                throw new FormatException($"line {lines.LineNumber}: '{name}' is not a WHO HLA allele name.");
            }

            entries.Add(new HlaAlleleListEntry(cells[0].Trim(), name, allele));
        }

        return entries;
    }

    #endregion

    #region hla_nom_g.txt / hla_nom_p.txt

    /// <summary>
    /// Reads <c>hla_nom_g.txt</c> or <c>hla_nom_p.txt</c>: lines <c>GENE*;member/member/...;code</c> (three <c>;</c> fields, members
    /// in the 2-, 3- or 4-field form in which they are named, an empty code for an allele in no multi-allele group). The code is
    /// kept verbatim.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file (lines may be several thousand characters long).</param>
    /// <param name="release">The header, or null when the file has no <c>#</c> lines.</param>
    /// <returns>The lines in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A line does not have three fields, a gene ending in <c>*</c>, and at least one member.</exception>
    public static IReadOnlyList<HlaGroupLine> ParseGroupFile(TextReader reader, out HlaReleaseInfo? release)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var lines = new NumberedReader(reader);
        release = ReadHeader(lines);
        var groups = new List<HlaGroupLine>();
        string? line;
        while ((line = lines.ReadLine()) is not null)
        {
            string text = line.Trim();
            if (text.Length == 0 || text[0] == '#')
            {
                continue;
            }

            string[] fields = text.Split(';');
            string gene = fields.Length == 3 ? fields[0].Trim() : string.Empty;
            if (fields.Length != 3 || gene.Length < 2 || gene[^1] != '*' || fields[1].Trim().Length == 0)
            {
                throw new FormatException($"line {lines.LineNumber}: expected 'GENE*;members;code' with at least one member but found '{Shorten(text)}'.");
            }

            string[] members = fields[1].Split('/', StringSplitOptions.TrimEntries);
            if (members.Any(m => m.Length == 0))
            {
                throw new FormatException($"line {lines.LineNumber}: the member list has an empty member.");
            }

            string code = fields[2].Trim();
            groups.Add(new HlaGroupLine(gene[..^1], members, code.Length == 0 ? null : code));
        }

        return groups;
    }

    private static string Shorten(string text) => text.Length <= 80 ? text : text[..80] + "...";

    #endregion

    #region hla_nom.txt

    /// <summary>
    /// Reads <c>wmda/hla_nom.txt</c>: six <c>;</c>-separated fields (locus; name; date assigned <c>yyyyMMdd</c>; date deleted;
    /// identical-to / renamed-to; reason). Names, including legacy six-digit ones, are kept verbatim.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file.</param>
    /// <param name="release">The header, or null when the file has no <c>#</c> lines.</param>
    /// <returns>The lines in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A line does not have exactly six fields or a date is not eight digits.</exception>
    public static IReadOnlyList<HlaNomenclatureLine> ParseNomenclature(TextReader reader, out HlaReleaseInfo? release)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var lines = new NumberedReader(reader);
        release = ReadHeader(lines);
        var result = new List<HlaNomenclatureLine>();
        string? line;
        while ((line = lines.ReadLine()) is not null)
        {
            string text = line.Trim();
            if (text.Length == 0 || text[0] == '#')
            {
                continue;
            }

            string[] f = text.Split(';');
            if (f.Length != 6)
            {
                throw new FormatException($"line {lines.LineNumber}: expected six ';' separated fields but found {f.Length} in '{Shorten(text)}'.");
            }

            DateOnly assigned = ParseCompactDate(f[2], lines.LineNumber);
            DateOnly? deleted = f[3].Trim().Length == 0 ? null : ParseCompactDate(f[3], lines.LineNumber);
            result.Add(new HlaNomenclatureLine(f[0].Trim(), f[1].Trim(), assigned, deleted, NullIfEmpty(f[4]), NullIfEmpty(f[5])));
        }

        return result;
    }

    private static DateOnly ParseCompactDate(string field, int line)
    {
        string text = field.Trim();
        if (text.Length != 8 || !DateOnly.TryParseExact(text, CompactDateFormat, CultureInfo.InvariantCulture, DateTimeStyles.None, out DateOnly date))
        {
            throw new FormatException($"line {line}: '{text}' is not a {CompactDateFormat} date.");
        }

        return date;
    }

    private static string? NullIfEmpty(string field)
    {
        string text = field.Trim();
        return text.Length == 0 ? null : text;
    }

    #endregion

    #region FASTA

    /// <summary>
    /// Reads <c>hla_prot.fasta</c>, <c>hla_nuc.fasta</c> or <c>hla_gen.fasta</c>: header <c>&gt;HLA:&lt;id&gt; &lt;name&gt; &lt;length&gt; bp</c>
    /// (the protein file also labels its amino-acid count <c>bp</c>), residues on any number of lines (60 columns in the release),
    /// returned upper-case. The declared length is reported, not enforced. Lazy: a record is yielded when the next header or the
    /// end of the input is reached.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reader">The text of the file.</param>
    /// <returns>The records in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">(on enumeration) A residue line precedes the first header or a header does not have the four tokens.</exception>
    public static IEnumerable<HlaSequenceRecord> ParseFasta(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ReadFasta(reader);
    }

    private static IEnumerable<HlaSequenceRecord> ReadFasta(TextReader reader)
    {
        var lines = new NumberedReader(reader);
        (string Id, string Name, int Length)? current = null;
        var residues = new System.Text.StringBuilder();
        string? line;
        while ((line = lines.ReadLine()) is not null)
        {
            string text = line.Trim();
            if (text.Length == 0)
            {
                continue;
            }

            if (text[0] != '>')
            {
                if (current is null)
                {
                    throw new FormatException($"line {lines.LineNumber}: residues before the first '>' header.");
                }

                residues.Append(text.ToUpperInvariant());
                continue;
            }

            if (current is { } done)
            {
                yield return new HlaSequenceRecord(done.Id, done.Name, done.Length, residues.ToString());
                residues.Clear();
            }

            current = ParseFastaHeader(text, lines.LineNumber);
        }

        if (current is { } last)
        {
            yield return new HlaSequenceRecord(last.Id, last.Name, last.Length, residues.ToString());
        }
    }

    private static (string Id, string Name, int Length) ParseFastaHeader(string header, int line)
    {
        string[] tokens = header[1..].Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (tokens.Length != 4
            || !tokens[0].StartsWith("HLA:", StringComparison.Ordinal)
            || tokens[0].Length == 4
            || !tokens[3].Equals("bp", StringComparison.OrdinalIgnoreCase)
            || !int.TryParse(tokens[2], NumberStyles.None, CultureInfo.InvariantCulture, out int length))
        {
            throw new FormatException($"line {line}: expected '>HLA:<id> <name> <length> bp' but found '{Shorten(header)}'.");
        }

        return (tokens[0][4..], tokens[1], length);
    }

    #endregion
}
