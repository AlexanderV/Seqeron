using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// One repeat-library consensus (a RepeatMasker / Dfam family).
/// </summary>
/// <param name="Name">Family name (FASTA: text before '#'; EMBL: <c>NM</c> line, else the <c>ID</c> accession).</param>
/// <param name="RepeatClass">RepeatMasker class (text before the first '/' of the class label), e.g. SINE, LINE, LTR, DNA,
/// Satellite, rRNA, Unknown.</param>
/// <param name="Family">Sub-class after the first '/' (e.g. "Alu", "L1", "ERV1"), or null.</param>
/// <param name="Accession">Dfam accession (EMBL <c>AC</c>), or null (FASTA files carry none).</param>
/// <param name="Species">Taxon the family is specific to (FASTA: text after ' @', EMBL: <c>OS</c>), or null.</param>
/// <param name="Sequence">Upper-case consensus sequence (letters only).</param>
public sealed record RepeatConsensus(
    string Name,
    string RepeatClass,
    string? Family,
    string? Accession,
    string? Species,
    string Sequence)
{
    /// <summary>Full RepeatMasker class label, "Class/Family" (or just the class).</summary>
    public string Label => Family is null ? RepeatClass : RepeatClass + "/" + Family;
}

/// <summary>
/// Reader for locally downloaded repeat-consensus libraries in the formats Dfam distributes for consensus-based tools
/// (https://www.dfam.org/releases/current/families/): the RepeatMasker FASTA-like library
/// (<c>Dfam-RepeatMasker.lib</c>, header <c>&gt;name#Class/Family @species [S:stages]</c>) and the Dfam EMBL files
/// (<c>Dfam-curated_only-1.embl</c>, <c>Dfam-1.embl</c>; Dfam userman.txt). Either may be gzip-compressed (detected by
/// the gzip magic bytes, not the extension). The library is read from a path the caller supplies; nothing is
/// downloaded or embedded (Dfam is CC0 1.0 but too large to ship).
/// </summary>
public static class RepeatLibrary
{
    /// <summary>
    /// Loads a library from a file (FASTA-like RepeatMasker library or Dfam EMBL, optionally gzip-compressed).
    /// </summary>
    /// <exception cref="ArgumentException">path is null or empty.</exception>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    /// <exception cref="FormatException">The content is neither FASTA nor EMBL, or a record has no sequence.</exception>
    public static IReadOnlyList<RepeatConsensus> Load(string path)
    {
        if (string.IsNullOrWhiteSpace(path))
            throw new ArgumentException("Library path cannot be null or empty", nameof(path));
        if (!File.Exists(path))
            throw new FileNotFoundException("Repeat library file not found", path);

        using var file = File.OpenRead(path);
        int b0 = file.ReadByte();
        int b1 = file.ReadByte();
        file.Position = 0;
        Stream data = b0 == 0x1f && b1 == 0x8b ? new GZipStream(file, CompressionMode.Decompress) : file;
        using var reader = new StreamReader(data, Encoding.ASCII);
        return Parse(reader);
    }

    /// <summary>
    /// Parses a library from text. The format is detected from the first non-blank line: '&gt;' = RepeatMasker FASTA,
    /// otherwise Dfam EMBL (leading <c>CC</c> licence block allowed).
    /// </summary>
    /// <exception cref="ArgumentNullException">reader is null.</exception>
    /// <exception cref="FormatException">Unrecognised format, or a record without sequence.</exception>
    public static IReadOnlyList<RepeatConsensus> Parse(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        string? first;
        do { first = reader.ReadLine(); } while (first is not null && first.Trim().Length == 0);
        if (first is null) return Array.Empty<RepeatConsensus>();

        return first.StartsWith('>')
            ? ParseFasta(first, reader)
            : ParseEmbl(first, reader);
    }

    /// <summary>
    /// Splits a RepeatMasker class label into class and family at the first '/': "SINE/Alu" → (SINE, Alu);
    /// "LTR" → (LTR, null); "" → (Unknown, null).
    /// </summary>
    public static (string RepeatClass, string? Family) SplitLabel(string? label)
    {
        label = label?.Trim().TrimEnd('.');
        if (string.IsNullOrEmpty(label)) return ("Unknown", null);
        int slash = label.IndexOf('/');
        return slash < 0 ? (label, null) : (label[..slash], label[(slash + 1)..]);
    }

    private static List<RepeatConsensus> ParseFasta(string firstHeader, TextReader reader)
    {
        var result = new List<RepeatConsensus>();
        string? header = firstHeader;
        var seq = new StringBuilder();
        string? line;
        while (true)
        {
            line = reader.ReadLine();
            if (line is null || line.StartsWith('>'))
            {
                result.Add(BuildFasta(header!, seq));
                seq.Clear();
                if (line is null) break;
                header = line;
            }
            else
            {
                AppendLetters(seq, line);
            }
        }
        return result;
    }

    // ">name#Class/Family @species [S:..]" — name ends at the first '#', the label at the first space, the
    // species is the text between " @" and " [S:" (RepeatMasker Dfam library layout).
    private static RepeatConsensus BuildFasta(string header, StringBuilder seq)
    {
        string h = header.Substring(1).Trim();
        string? species = null;
        int at = h.IndexOf(" @", StringComparison.Ordinal);
        string head = h;
        if (at >= 0)
        {
            head = h[..at];
            string rest = h[(at + 2)..];
            int stage = rest.IndexOf(" [", StringComparison.Ordinal);
            species = (stage >= 0 ? rest[..stage] : rest).Trim();
        }
        else
        {
            int sp = h.IndexOf(' ');
            if (sp >= 0) head = h[..sp];
        }

        int hash = head.IndexOf('#');
        string name = hash < 0 ? head : head[..hash];
        var (cls, fam) = SplitLabel(hash < 0 ? null : head[(hash + 1)..]);
        if (name.Length == 0)
            throw new FormatException($"Repeat library record without a name: '{header}'");
        if (seq.Length == 0)
            throw new FormatException($"Repeat library record '{name}' has no sequence");
        return new RepeatConsensus(name, cls, fam, null, species, seq.ToString());
    }

    private static List<RepeatConsensus> ParseEmbl(string firstLine, TextReader reader)
    {
        var result = new List<RepeatConsensus>();
        string? id = null, nm = null, ac = null, kw = null, os = null, type = null, subType = null;
        var seq = new StringBuilder();
        bool inSeq = false;

        void Reset()
        {
            id = nm = ac = kw = os = type = subType = null;
            seq.Clear();
            inSeq = false;
        }

        void Flush()
        {
            if (id is null) return;
            string name = nm ?? id;
            string? label = kw;
            if (string.IsNullOrWhiteSpace(label) && type is not null)
                label = subType is null ? type : type + "/" + subType;
            var (cls, fam) = SplitLabel(label);
            if (seq.Length == 0)
                throw new FormatException($"Dfam EMBL record '{name}' has no sequence");
            result.Add(new RepeatConsensus(name, cls, fam, ac, os, seq.ToString()));
        }

        Reset();
        string? line = firstLine;
        bool started = false;
        while (line is not null)
        {
            if (line.StartsWith("//", StringComparison.Ordinal))
            {
                Flush();
                Reset();
            }
            else if (inSeq)
            {
                AppendLetters(seq, line);
            }
            else if (line.StartsWith("ID   ", StringComparison.Ordinal))
            {
                started = true;
                id = FirstToken(line);
            }
            else if (line.StartsWith("NM   ", StringComparison.Ordinal)) nm = line[5..].Trim();
            else if (line.StartsWith("AC   ", StringComparison.Ordinal)) ac = FirstToken(line);
            else if (line.StartsWith("KW   ", StringComparison.Ordinal)) kw = line[5..].Trim().TrimEnd('.');
            else if (line.StartsWith("OS   ", StringComparison.Ordinal)) os = line[5..].Trim();
            else if (line.StartsWith("SQ   ", StringComparison.Ordinal)) inSeq = true;
            else if (line.StartsWith("CC        Type:", StringComparison.Ordinal)) type = line[("CC        Type:".Length)..].Trim();
            else if (line.StartsWith("CC        SubType:", StringComparison.Ordinal)) subType = line[("CC        SubType:".Length)..].Trim();
            else if (!started && line.Trim().Length > 0 && !line.StartsWith("CC", StringComparison.Ordinal) &&
                     !line.StartsWith("XX", StringComparison.Ordinal))
                throw new FormatException("Unrecognised repeat library format (expected FASTA '>' or Dfam EMBL 'ID' records)");

            line = reader.ReadLine();
        }
        if (id is not null) Flush(); // tolerate a missing final "//"
        return result;
    }

    private static string FirstToken(string line)
    {
        string rest = line[5..].Trim();
        int end = rest.IndexOfAny([';', ' ']);
        return end < 0 ? rest : rest[..end];
    }

    private static void AppendLetters(StringBuilder sb, string line)
    {
        foreach (char c in line)
            if (char.IsAsciiLetter(c))
                sb.Append(char.ToUpperInvariant(c));
    }
}
