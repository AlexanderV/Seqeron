using System.Text;

namespace Seqeron.Genomics.Alignment;

// The readers of ssearch36 for the query and the library (nmgetlib.c agetlib / qgetlib, B09 WP114g): FASTA files, one title line and the residues of the lines that follow.

/// <summary>The query: its title (the first line without <c>&gt;</c>), its residues and its type.</summary>
internal sealed record Ssearch36Query(string Title, string Residues, bool Nucleotide, long QOff);

/// <summary>The library: the entries in file order and the subset of residues of <c>file:start-stop</c> (0-based start, exclusive stop) that the program applies to every sequence.</summary>
internal sealed record Ssearch36Library(IReadOnlyList<Ssearch36Entry> Entries, int SubStart = 0, int SubStop = int.MaxValue);

internal static class Ssearch36Reader
{
    private static string File(Ssearch36Request req, string name)
    {
        if (!req.Files.TryGetValue(name, out string? text))
            throw new NotSupportedException($"The file '{name}' is not part of the request (the program stops: cannot open).");
        return text;
    }

    private static string StripBlanks(string s) => string.Concat(s.Where(c => !char.IsWhiteSpace(c)));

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
        string? rawHeader = null;
        long lOff = 1;
        var residues = new StringBuilder();
        var lengths = new List<int>();
        bool started = false;
        foreach (string raw in Lines(text))
        {
            string line = raw;
            if (line.Length > 0 && (line[0] == '>' || line[0] == ';') && (line[0] == '>' || !started || title is null))
            {
                if (line[0] == ';' && title is not null && started)
                    continue;
                if (title is not null)
                    entries.Add(new Ssearch36Entry(title, residues.ToString(), lOff, null, rawHeader, [.. lengths]));
                title = TitleOf(line, out lOff);
                rawHeader = line[0] == '>' ? line : null;
                residues.Clear();
                lengths.Clear();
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
            lengths.Add(line.Length);
        }

        if (title is not null)
            entries.Add(new Ssearch36Entry(title, residues.ToString(), lOff, null, rawHeader, [.. lengths], text.Length == 0 || text[^1] == '\n'));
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

    /// <summary>open_lib: a library name may end in a type (<c>name 2</c> or <c>name^2</c>, a digit after the blank / caret) and in a subset of residues (<c>name:start-stop</c>).</summary>
    internal sealed record LibrarySpec(string FileName, int Type, int SubStart, int SubStop, bool HasSubset);

    internal static LibrarySpec ParseName(string raw)
    {
        string name = raw;
        int type = 0;
        int bp = name.IndexOf(' ', StringComparison.Ordinal);
        if (bp < 0)
            bp = name.IndexOf('^', StringComparison.Ordinal);
        if (bp >= 0 && bp + 1 < name.Length && char.IsAsciiDigit(name[bp + 1]))
        {
            int k = bp + 1;
            while (k < name.Length && char.IsAsciiDigit(name[k]))
                k++;
            type = int.TryParse(name[(bp + 1)..k], out int t) ? t : 0;
            name = name[..bp];
            if (type < 0 || type >= 10 + 1)
                type = 0;
        }

        int sstart = 0, sstop = int.MaxValue;
        bool has = false;
        int colon = name.IndexOf(':', StringComparison.Ordinal);
        if (colon >= 0 && colon + 1 < name.Length)
        {
            string opt = name[(colon + 1)..];
            name = name[..colon];
            has = true;
            if (opt[0] == '-')
            {
                sstart = 0;
                sstop = ScanInt(opt, 1, out _, 0);
            }
            else
            {
                int stop = -1;
                int start = ScanInt(opt, 0, out int next, 0);
                if (next < opt.Length && opt[next] == '-')
                    stop = ScanInt(opt, next + 1, out _, -1);
                sstart = start - 1;
                sstop = stop <= 0 ? int.MaxValue : stop;
            }
        }

        return new LibrarySpec(name, type, sstart, sstop, has);
    }

    // sscanf("%d"): optional blanks and sign, digits; the default when nothing converts
    private static int ScanInt(string s, int from, out int next, int fallback)
    {
        int i = from;
        while (i < s.Length && char.IsWhiteSpace(s[i]))
            i++;
        int begin = i;
        if (i < s.Length && (s[i] == '+' || s[i] == '-'))
            i++;
        int digits = i;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
            i++;
        next = begin;
        if (i == digits)
            return fallback;
        next = i;
        return long.TryParse(s[begin..i], out long v) ? (int)Math.Clamp(v, int.MinValue, int.MaxValue) : fallback;
    }

    /// <summary>Marks the title of an entry whose RANLIB the real program never leaves: it is refused where the title is shown.</summary>
    internal const string DoesNotEndMark = "\u0001does-not-end:";

    private static List<Ssearch36Entry> ReadAs(Ssearch36Request req, LibrarySpec spec, bool query = false, bool dna = false)
    {
        string text = File(req, spec.FileName);
        if (spec.Type == 0)
            return ReadEntries(text);
        if (spec.Type > 7)
            throw new NotSupportedException($"Library type {spec.Type}: the script and accession-list libraries are not part of a request (refused).");
        var list = new List<Ssearch36Entry>();
        foreach (var fe in Ssearch36FormatReader.Read(text, spec.Type, query ? Ssearch36FormatReader.MaxStr : 20, dna))
        {
            string title;
            if (query)
            {
                title = fe.ScanTitle;
            }
            else
            {
                try
                {
                    title = Ssearch36FormatReader.Title(text, spec.Type, fe.Position);
                }
                catch (Ssearch36FormatReader.DoesNotEndException ex)
                {
                    title = DoesNotEndMark + ex.Message;
                }
            }

            list.Add(new Ssearch36Entry(title, fe.Residues, 1, fe.ScanTitle));
        }

        return list;
    }

    public static Ssearch36Query ReadQuery(Ssearch36Request req, Ssearch36Options o)
    {
        var spec = ParseName(o.QueryFile);
        var entries = ReadAs(req, spec, query: true);
        if (entries.Count == 0)
            throw new NotSupportedException("The query file holds no sequence (the program stops).");
        var e = entries[0];
        string qres = e.Residues;
        if (o.DnaQuery || o.RnaQuery)
        {
            // -n / -U: the query is read with the nucleotide table of the program from the start: a star or a semicolon is the end code (the query ends there), a hyphen is the residue N (without the option the
            // query is read with the protein table and the type is decided afterwards: the star and the hyphen are then codes outside the nucleotide alphabet, see validate_params)
            int end = qres.IndexOfAny(['*', ';']);
            if (end >= 0)
                qres = qres[..end];
            qres = qres.Replace('-', 'N');
        }

        long qoff = e.LOff;
        if (spec.HasSubset)
        {
            string clean = StripBlanks(qres);
            int n = Math.Min(clean.Length, spec.SubStop);
            int start = spec.SubStart;
            if (start < 0 || start > n)
                throw new NotSupportedException("A query subset that starts before the first or behind the last residue: the program copies from outside its buffer (refused).");
            qres = clean[start..n];
            qoff += start;
        }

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
                if (!char.IsAsciiLetter(c) && c != '*' && c != '-')
                    continue;   // the reader keeps a hyphen (the value 45) in n0, the denominator of the test
                residues++;
                if ("ACGTUNacgtun".Contains(c, StringComparison.Ordinal))
                    acgtun++;
            }

            nucleotide = o.MatrixSpec is null && residues > 20 && (float)acgtun / (float)residues > 0.85f;
            if (o.MatrixSpec is not null && req.Files.TryGetValue(FastaProteinMatrix.PamOpts(o.MatrixSpec).Name, out string? matrixText))
                nucleotide = MatrixFileIsNucleotide(matrixText);
        }

        return new Ssearch36Query(e.ScanTitle ?? e.Title, qres, nucleotide, qoff);
    }

    public static Ssearch36Library ReadLibrary(Ssearch36Request req, Ssearch36Options o, bool nucleotide)
    {
        var spec = ParseName(o.LibraryFile);
        var entries = ReadAs(req, spec, dna: nucleotide);
        if (entries.Count == 0)
            throw new NotSupportedException("The library holds no sequence (the program stops).");
        return new Ssearch36Library(entries, spec.HasSubset ? spec.SubStart : 0, spec.HasSubset ? spec.SubStop : int.MaxValue);
    }
}
