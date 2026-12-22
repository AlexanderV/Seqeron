using System.Text;

namespace Seqeron.Genomics.Alignment;

// The readers of ssearch36 for the query and the library (nmgetlib.c agetlib / qgetlib, B09 WP114g): FASTA files, one title line and the residues of the lines that follow.

/// <summary>The query: its title (the first line without <c>&gt;</c>), its residues and its type.</summary>
internal sealed record Ssearch36Query(string Title, string Residues, bool Nucleotide, long QOff);

/// <summary>The library: the entries in file order and the type of the residues.</summary>
internal sealed record Ssearch36Library(IReadOnlyList<Ssearch36Entry> Entries);

internal static class Ssearch36Reader
{
    private static string File(Ssearch36Request req, string name)
    {
        if (!req.Files.TryGetValue(name, out string? text))
            throw new NotSupportedException($"The file '{name}' is not part of the request (the program stops: cannot open).");
        return text;
    }

    private static IEnumerable<string> Lines(string text)
    {
        int i = 0;
        while (i < text.Length)
        {
            int nl = text.IndexOf('\n', i);
            if (nl < 0)
            {
                yield return text[i..];
                break;
            }

            yield return text[i..nl];
            i = nl + 1;
        }
    }

    // the title of agetlib: the line after the '>' (copied with fgets limit MAX_STR = 512), cut at CR / LF; tabs and \001 become blanks
    private static string TitleOf(string line, out long lOff)
    {
        lOff = 1;
        int at = line.IndexOf('@', StringComparison.Ordinal);
        if (at >= 0 && at + 2 < line.Length && line[at + 1] == 'C' && line[at + 2] == ':')
        {
            int j = at + 3;
            int k = j;
            while (k < line.Length && char.IsAsciiDigit(line[k]))
                k++;
            if (k > j && long.TryParse(line[j..k], out long v))
                lOff = v;
        }

        string t = line.Length > 0 ? line[1..] : string.Empty;
        if (t.Length > 510)
            t = t[..510];
        int cr = t.IndexOf('\r', StringComparison.Ordinal);
        if (cr >= 0)
            t = t[..cr];
        var sb = new StringBuilder(t.Length);
        for (int i = 0; i < t.Length; i++)
            sb.Append(i > 0 && (t[i] == '\t' || t[i] == '\u0001') ? ' ' : t[i]);
        return sb.ToString();
    }

    public static List<Ssearch36Entry> ReadEntries(string text)
    {
        var entries = new List<Ssearch36Entry>();
        string? title = null;
        long lOff = 1;
        var residues = new StringBuilder();
        bool started = false;
        foreach (string raw in Lines(text))
        {
            string line = raw;
            if (line.Length > 0 && (line[0] == '>' || line[0] == ';') && (line[0] == '>' || !started || title is null))
            {
                if (line[0] == ';' && title is not null && started)
                    continue;
                if (title is not null)
                    entries.Add(new Ssearch36Entry(title, residues.ToString(), lOff));
                title = TitleOf(line, out lOff);
                residues.Clear();
                started = line[0] == '>';
                if (line[0] == ';')
                    started = false;
                continue;
            }

            if (title is null)
                continue;
            if (line.Length > 0 && (line[0] == '#' || line[0] == ';'))
                continue;
            residues.Append(line);
        }

        if (title is not null)
            entries.Add(new Ssearch36Entry(title, residues.ToString(), lOff));
        return entries;
    }

    // initpam: a matrix file with fewer than 19 residue letters is a nucleotide matrix (the alphabet of the search follows it)
    private static bool MatrixFileIsNucleotide(string text)
    {
        foreach (string line in text.Replace("\r", string.Empty, StringComparison.Ordinal).Split('\n'))
        {
            if (line.StartsWith('#'))
                continue;
            return line.Count(c => char.IsAsciiLetter(c) || c == '*') < 19;
        }

        return false;
    }

    public static Ssearch36Query ReadQuery(Ssearch36Request req, Ssearch36Options o)
    {
        var entries = ReadEntries(File(req, o.QueryFile));
        if (entries.Count == 0)
            throw new NotSupportedException("The query file holds no sequence (the program stops).");
        var e = entries[0];
        bool nucleotide;
        if (o.DnaQuery || o.RnaQuery)
        {
            nucleotide = true;
        }
        else if (o.ProteinQuery)
        {
            nucleotide = false;
        }
        else
        {
            // comp_lib9.c: only when no matrix was set (-s), for queries of more than 20 residues, and when more than 85 % of the residues (float arithmetic) are A C G T U N
            int residues = 0, acgtun = 0;
            foreach (char c in e.Residues)
            {
                if (!char.IsAsciiLetter(c) && c != '*')
                    continue;
                residues++;
                if ("ACGTUNacgtun".Contains(c, StringComparison.Ordinal))
                    acgtun++;
            }

            nucleotide = o.MatrixSpec is null && residues > 20 && (float)acgtun / (float)residues > 0.85f;
            if (o.MatrixSpec is not null && req.Files.TryGetValue(o.MatrixSpec, out string? matrixText))
                nucleotide = MatrixFileIsNucleotide(matrixText);
        }

        return new Ssearch36Query(e.Title, e.Residues, nucleotide, e.LOff);
    }

    public static Ssearch36Library ReadLibrary(Ssearch36Request req, Ssearch36Options o, bool nucleotide)
    {
        _ = nucleotide;
        var entries = ReadEntries(File(req, o.LibraryFile));
        if (entries.Count == 0)
            throw new NotSupportedException("The library holds no sequence (the program stops).");
        return new Ssearch36Library(entries);
    }
}
