// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary><c>strtod</c> as <c>ajStrToDouble</c> uses it: the whole text must be a number (decimal or hexadecimal integer / fraction, optional exponent) and in range; otherwise the value is 0 and the call fails.</summary>
public static class EmbossStrtod
{
    public static bool TryParse(string text, out double value)
    {
        value = 0.0;
        if (text.Length == 0)
            return false;
        string t = text;
        bool neg = false;
        if (t[0] is '+' or '-')
        {
            neg = t[0] == '-';
            t = t[1..];
        }

        double d;
        if (t.Length > 2 && t[0] == '0' && t[1] is 'x' or 'X' && long.TryParse(t[2..], NumberStyles.AllowHexSpecifier, CultureInfo.InvariantCulture, out long hex))
        {
            d = hex;
        }
        else
        {
            if (t.Length == 0 || !(char.IsAsciiDigit(t[0]) || t[0] == '.'))
                return false;
            foreach (char c in t)
            {
                if (!(char.IsAsciiDigit(c) || c is '.' or 'e' or 'E' or '+' or '-'))
                    return false;
            }

            if (!double.TryParse(t, NumberStyles.Float, CultureInfo.InvariantCulture, out d) || double.IsInfinity(d))
                return false;
            if (d == 0.0 && t.Any(c => c is >= '1' and <= '9') && !t.Contains('e', StringComparison.OrdinalIgnoreCase))
                return false;
        }

        value = neg ? -d : d;
        return true;
    }
}

/// <summary>
/// The string tokenizer of <c>ajstr.c</c> (<c>ajStrTokenAssignC</c>, <c>ajStrTokenNextParse</c>, <c>ajStrTokenNextParseC</c>, <c>ajStrParseCountC</c>): the delimiters in force at each call are skipped after a token (<c>strspn</c>), a
/// token ends at the next delimiter (<c>strcspn</c>); a call after the string is used up gives an empty token and false.
/// </summary>
internal sealed class EmbossStrTokenizer
{
    private string _text = "";
    private string _delim = "";
    private int _pos;

    private static int Spn(string s, int from, string set)
    {
        int i = from;
        while (i < s.Length && set.Contains(s[i], StringComparison.Ordinal))
            i++;
        return i - from;
    }

    private static int Cspn(string s, int from, string set)
    {
        int i = from;
        while (i < s.Length && !set.Contains(s[i], StringComparison.Ordinal))
            i++;
        return i - from;
    }

    /// <summary><c>ajStrTokenAssignC</c>.</summary>
    public void Assign(string text, string delimiters)
    {
        _text = text;
        _delim = delimiters;
        _pos = Spn(_text, 0, _delim);
    }

    /// <summary><c>ajStrTokenNextParse</c> (the delimiters of the last call).</summary>
    public bool Next(out string token)
    {
        if (_pos >= _text.Length)
        {
            token = "";
            _text = "";
            _delim = "";
            _pos = 0;
            return false;
        }

        int len = Cspn(_text, _pos, _delim);
        token = len > 0 ? _text.Substring(_pos, len) : "";
        _pos += len;
        _pos += Spn(_text, _pos, _delim);
        return true;
    }

    /// <summary><c>ajStrTokenNextParseC</c>: the delimiters change first.</summary>
    public bool Next(string delimiters, out string token)
    {
        _delim = delimiters;
        return Next(out token);
    }

    /// <summary><c>ajStrParseCountC</c>: the number of tokens of <paramref name="text"/> (0 for an empty string).</summary>
    public static int Count(string text, string delimiters)
    {
        if (text.Length == 0)
            return 0;
        var t = new EmbossStrTokenizer();
        t.Assign(text, delimiters);
        int count = 0;
        while (t._pos < t._text.Length)
        {
            t._pos += Cspn(t._text, t._pos, t._delim);
            t._pos += Spn(t._text, t._pos, t._delim);
            count++;
        }

        return count;
    }
}

/// <summary>
/// A codon usage table (<c>AjPCod</c> of <c>ajcod.c</c>, 6.6.0) as <c>makenucseq</c> uses it: the frequency per thousand of each of the 64 codons (<c>tcount</c>). <see cref="Read"/> is <c>ajCodRead</c>: the file is found as
/// <c>ajDatafileNewInNameS</c> finds it (the work directory, <c>.embossdata</c>, the data directory; a name that is not found is tried again in the directory <c>CODONS/</c>), then read by the format named by <c>-format</c> or, with none,
/// by each format that is tried for an unknown file in turn (emboss, gcg, cutg, spsum, codehop, staden); a reader that fails leaves nothing behind (<c>ajCodClear</c>, <c>ajFilebuffReset</c>). The readers are
/// <c>codReadEmboss</c> (also the format <c>cut</c>), <c>codReadGcg</c> (also <c>cherry</c>, <c>transterm</c>), <c>codReadCutg</c> (also <c>cutgaa</c>), <c>codReadSpsum</c>, <c>codReadCodehop</c>, <c>codReadStaden</c> (also <c>numstaden</c>).
/// </summary>
public sealed class EmbossCodonUsage
{
    private readonly double[] _tcount = new double[64];
    private readonly int[] _num = new int[64];
    private int _codonCount;
    private List<string> _lines = [];
    private int _next;

    // ajBuffreadLine: the next line with its end of line (a last line without one gets it); null at the end of the file (the line is then empty)
    private string? ReadLine() => _next < _lines.Count ? _lines[_next++] : null;

    private void Clear()
    {
        Array.Clear(_tcount);
        Array.Clear(_num);
        _codonCount = 0;
        _next = 0;
    }

    private static int Index(string codon) => Base(codon[0]) * 16 + Base(codon[1]) * 4 + Base(codon[2]);

    private static int Base(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

    private delegate bool Reader(EmbossCodonUsage cod);

    // codInFormatDef: the name, whether the format is tried when none is named, the reader
    private static readonly (string Name, bool Try, Reader Read)[] Formats =
    [
        ("emboss", true, c => c.ReadEmboss()),
        ("cut", false, c => c.ReadEmboss()),
        ("gcg", true, c => c.ReadGcg()),
        ("cutg", true, c => c.ReadCutg()),
        ("cutgaa", false, c => c.ReadCutg()),
        ("spsum", true, c => c.ReadSpsum()),
        ("cherry", false, c => c.ReadGcg()),
        ("transterm", false, c => c.ReadGcg()),
        ("codehop", true, c => c.ReadCodehop()),
        ("staden", true, c => c.ReadStaden()),
        ("numstaden", false, c => c.ReadStaden()),
    ];

    /// <summary>The names of the codon usage formats (the value of <c>-format</c>).</summary>
    public static IReadOnlyList<string> FormatNames => [.. Formats.Select(f => f.Name)];

    /// <summary>
    /// <c>ajCodRead</c> of the file <paramref name="name"/> in the format <paramref name="format"/> (empty: every format that is tried for an unknown file). Null when the file cannot be found or no reader accepts it.
    /// </summary>
    /// <exception cref="EmbossProgramFatalException">The name is that of a directory (a <c>format::</c> prefix leaves the file name empty, so the directory <c>CODONS/</c> is opened and reading it stops the program).</exception>
    public static EmbossCodonUsage? Read(string name, string format, IReadOnlyDictionary<string, string> files)
    {
        // ajStrFindC(fn, "::"): the prefix is the format, the name stays empty (the library takes the name from a string that was never set)
        // (a name that starts with :: gives the whole text, ajStrAssignSubS(.., 0, -1), as the format)
        int i = name.IndexOf("::", StringComparison.Ordinal);
        string filename = i == -1 ? name : "";
        string formatstr = format;
        if (i != -1)
            formatstr = i == 0 ? name : name[..i];

        // ajDatafileNewInNameS(fname), then CODONS/ + the name
        var found = DataFile(filename, files);
        if (found is null)
        {
            found = DataFile("CODONS/" + filename, files);
            if (found is null)
                return null;
        }

        if (found.Text is null && found.Held is null && found.Directory is null)
            return null;
        if (found.Directory is { } directory)
        {
            // the readers open the directory only when a format is read: a format name the library does not know never reads
            if (formatstr.Length > 0 && !Formats.Any(f => f.Name == formatstr))
                return null;
            throw new EmbossProgramFatalException($"\n   EMBOSS An error in ajfileio.c at line 289:\nError reading from file '{directory}' ferror:1 21: Is a directory\n");
        }

        var cod = new EmbossCodonUsage { _lines = found.Text is null ? [] : EmbossSequencePrograms.ReadLines(found.Text) };
        if (found.Held is not null)
            return cod.FromHeld(found.Held, formatstr);
        foreach (var (fname, tryIt, read) in Formats)
        {
            if (formatstr.Length > 0)
            {
                if (formatstr != fname)
                    continue;
            }
            else if (!tryIt)
            {
                continue;
            }

            if (read(cod))
            {
                cod.Fix();
                return cod;
            }

            cod.Clear();
        }

        return null;
    }

    /// <summary>A file the data lookup found: the text (null for a file of the data directory that is held as numbers: <see cref="Held"/>), or a directory.</summary>
    private sealed record Found(string? Text, string[]? Held, string? Directory);

    // ajDatafileNewInNameS: the work directory, ./.embossdata, the data directory of the run (EMBOSS_DATA), the installation (share/EMBOSS/data)
    private static Found? DataFile(string path, IReadOnlyDictionary<string, string> files)
    {
        if (path.Length == 0)
            return null;
        var dirs = EmbossReportArgs.ExistingDirectories(files);
        bool isDirectory(string p) => p.EndsWith('/') && (dirs.Contains(p.TrimEnd('/')) || files.Keys.Any(k => k.StartsWith(p, StringComparison.Ordinal)));
        foreach (string p in new[] { path, ".embossdata/" + path })
        {
            if (files.TryGetValue(p, out string? text))
                return new Found(text, null, null);
            if (isDirectory(p))
                return new Found(null, null, p);
        }

        string data = EmbossRunEnvironment.Current.DataDir;
        if (files.TryGetValue(data + path, out string? dataText))
            return new Found(dataText, null, null);
        if (EmbossRunEnvironment.Current.DataDirectory is not null)
            return isDirectory(data + path) ? new Found(null, null, data + path) : null;
        string install = EmbossRunEnvironment.DefaultDataDirectory;
        string rel = path.StartsWith(install, StringComparison.Ordinal) ? path[install.Length..] : path;
        if (!path.StartsWith(install, StringComparison.Ordinal) && path.StartsWith('/'))
            return null;
        // the path as the file system resolves it in the data directory of the installation (the only directory it holds that matters here is CODONS/)
        var names = new List<string>();
        foreach (string seg in rel.Split('/'))
        {
            if (seg.Length == 0 || seg == ".")
                continue;
            if (seg == "..")
            {
                if (names.Count == 0)
                    return null;
                names.RemoveAt(names.Count - 1);
                continue;
            }

            if (names.Count == 1 && names[0] != "CODONS" || names.Count == 2)
                return null;                                             // below a file, or in a directory the port does not know
            names.Add(seg);
        }

        bool slash = rel.EndsWith('/') || rel.EndsWith("/.", StringComparison.Ordinal) || rel.EndsWith("/..", StringComparison.Ordinal) || rel is "." or "..";
        if (names.Count == 0 || names is ["CODONS"])
            return new Found(null, null, install + rel);
        if (names is not ["CODONS", var file] || slash)
            return null;
        if (EmbossCodonData.Tcounts(file) is { } held)
            return new Found(null, held, null);
        return EmbossCodonData.Unreadable.Contains(file, StringComparer.Ordinal) ? new Found(null, null, null) : null;     // a file that no format reads
    }

    // a file of the installation that is held as the numbers of its lines (EMBOSS format): read by the format emboss / cut or with no format; every other format fails on it (checked by scripts/alignment/generate_emboss_codon_data.py)
    private EmbossCodonUsage? FromHeld(string[] tcounts, string format)
    {
        if (format.Length > 0 && format is not ("emboss" or "cut"))
            return null;
        for (int i = 0; i < 64; i++)
            EmbossStrtod.TryParse(tcounts[i], out _tcount[i]);
        return this;
    }

    private static string RemoveWhiteExcess(string s)
    {
        // ajStrRemoveWhiteExcess: tabs and line ends are blanks, blanks at both ends go, a run of blanks becomes one
        var parts = s.Replace('\t', ' ').Replace('\n', ' ').Replace('\r', ' ').Split(' ', StringSplitOptions.RemoveEmptyEntries);
        return string.Join(' ', parts);
    }

    // ajStrTrimWhite
    private static string TrimWhite(string s) => s.Trim('\t', ' ', '\n', '\r');

    // ajStrToInt: strtol of the whole string; the value is clamped to the range of an int, a value out of the range of a long is an error (0)
    private static bool ToInt(string s, out int value)
    {
        value = 0;
        if (s.Length == 0)
            return false;
        int p = 0;
        bool neg = false;
        while (p < s.Length && s[p] is (' ' or '\t' or '\n' or '\v' or '\f' or '\r'))
            p++;
        if (p < s.Length && s[p] is ('+' or '-'))
            neg = s[p++] == '-';
        int start = p;
        System.Numerics.BigInteger v = 0;
        while (p < s.Length && char.IsAsciiDigit(s[p]))
            v = (v * 10) + (s[p++] - '0');
        if (p == start || p != s.Length)
            return false;
        if (neg)
            v = -v;
        if (v > long.MaxValue || v < long.MinValue)
            return false;                                                    // ERANGE
        value = (int)Math.Clamp((long)v, int.MinValue, int.MaxValue);
        return true;
    }

    // codIsCodon: three of ACGTU in either case (U is T); the token is changed
    private static bool IsCodon(ref string token)
    {
        if (token.Length != 3)
            return false;
        var chars = token.ToCharArray();
        for (int i = 0; i < 3; i++)
        {
            char c = chars[i];
            if (c is >= 'a' and <= 'z')
                c = (char)(c - 32);
            if (c == 'U')
                c = 'T';
            chars[i] = c;
            if (c is not ('A' or 'C' or 'G' or 'T'))
            {
                token = new string(chars);
                return false;
            }
        }

        token = new string(chars);
        return true;
    }

    // codIsAa
    private static bool IsAa(ref string token)
    {
        if (token.Length != 1)
            return false;
        char c = token[0];
        if (c is >= 'a' and <= 'z')
            c = (char)(c - 32);
        token = c.ToString();
        return "ACDEFGHIKLMNPQRSTUVWY*".Contains(c, StringComparison.Ordinal);
    }

    private static readonly string[] Aa3 = ["Ala", "Asx", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile", "", "Lys", "Leu", "Met", "Asn", "", "Pro", "Gln", "Arg", "Ser", "Thr", "Sel", "Val", "Trp", "", "Tyr", "", "", "End"];

    // codIsAa3: a three-letter amino acid name in any case
    private static bool IsAa3(ref string token)
    {
        if (token.Length != 3)
            return false;
        foreach (string a in Aa3)
        {
            if (a.Length > 0 && string.Equals(token, a, StringComparison.OrdinalIgnoreCase))
            {
                token = a;
                return true;
            }
        }

        return false;
    }

    // codIsNumber: digits only (at least one)
    private static bool IsNumber(string token) => token.Length > 0 && token.All(char.IsAsciiDigit);

    // codIsNumberF: digits, or a number with trailing zeros and a point that are cut off (the token is changed)
    private static bool IsNumberF(ref string token)
    {
        if (token.Length == 0)
            return false;
        if (token.All(char.IsAsciiDigit))
            return true;
        string tmp = token.TrimEnd('0');
        int ilen = Math.Min(token.Length, tmp.Length);
        tmp = tmp.TrimEnd('.');
        if (tmp.Length < ilen)
        {
            token = tmp;
            return true;
        }

        return false;
    }

    private static bool IsFraction(string t)
    {
        int len = t.Length;
        if (len == 0)
            return false;
        int p = 0;
        bool startOne = false;
        if (t[0] == '0')
        {
            p++;
            len--;
        }
        else if (t[0] == '1')
        {
            p++;
            len--;
            startOne = true;
        }

        if (p < t.Length && t[p] == '.')
        {
            p++;
            len--;
        }

        if (p >= t.Length)
            return true;
        string rest = t[p..];
        return startOne ? rest.All(c => c == '0') && len == rest.Length : rest.All(char.IsAsciiDigit) && len == rest.Length;
    }

    // codIsFreq: digits and points that are a number from 0 to 1000 as a float
    private static bool IsFreq(string t)
    {
        if (t.Length == 0 || !t.All(c => char.IsAsciiDigit(c) || c == '.'))
            return false;
        if (!EmbossStrtod.TryParse(t, out double d) || d > float.MaxValue)
            return false;
        float f = (float)d;
        return f >= 0.0f && f <= 1000.0f;
    }

    // codReadEmboss: five fields per line (comment lines start with # or !)
    private bool ReadEmboss()
    {
        string? raw;
        while ((raw = ReadLine()) is not null)
        {
            if (raw[0] == '\n' || raw[0] == '#' || raw[0] == '!')
                continue;
            if (EmbossStrTokenizer.Count(raw, " \t\r\n") != 5)
                return false;
            var tok = new EmbossStrTokenizer();
            tok.Assign(raw, " \t\r\n");
            tok.Next(out string t);
            if (!IsCodon(ref t))
                return false;
            int idx = Index(t);
            tok.Next(out t);
            if (!IsAa(ref t))
                return false;
            tok.Next(out t);
            if (!IsFraction(t))
                return false;
            tok.Next(out t);
            if (!IsFreq(t))
                return false;
            EmbossStrtod.TryParse(t, out double tcount);
            tok.Next(out t);
            if (!IsNumber(t))
                return false;
            ToInt(t, out int num);
            _num[idx] = num;
            _tcount[idx] = tcount;
        }

        return true;
    }

    // codReadStaden: four (amino acid, codon, count) triples per line; lines of equal signs, comments and every line after the 64th codon are skipped
    private bool ReadStaden()
    {
        var tok = new EmbossStrTokenizer();
        int icod = 0;
        string? raw;
        while ((raw = ReadLine()) is not null)
        {
            string line = RemoveWhiteExcess(raw);
            if (line.Length == 0)
                continue;
            if (line[0] == '#' || line[0] == '!')
                continue;
            if (line.All(c => c == '='))
                continue;
            if (icod > 63)
                continue;
            if (EmbossStrTokenizer.Count(line, " \t\r\n") != 12)
                return false;
            tok.Assign(line, " \t\r\n");
            for (int i = 0; i < 4; i++)
            {
                tok.Next(out string t);
                if (!IsAa(ref t))
                    return false;
                tok.Next(out t);
                if (!IsCodon(ref t))
                    return false;
                int idx = Index(t);
                tok.Next(out t);
                if (!IsNumber(t))
                    return false;
                ToInt(t, out int num);
                _num[idx] = num;
                _tcount[idx] = 0.0;
                icod++;
            }
        }

        return true;
    }

    private static readonly string[] SpsumCodons =
    [
        "CGA", "CGC", "CGG", "CGT", "AGA", "AGG", "CTA", "CTC", "CTG", "CTT", "TTA", "TTG", "TCA", "TCC", "TCG", "TCT",
        "AGC", "AGT", "ACA", "ACC", "ACG", "ACT", "CCA", "CCC", "CCG", "CCT", "GCA", "GCC", "GCG", "GCT", "GGA", "GGC",
        "GGG", "GGT", "GTA", "GTC", "GTG", "GTT", "AAA", "AAG", "AAC", "AAT", "CAA", "CAG", "CAC", "CAT", "GAA", "GAG",
        "GAC", "GAT", "TAC", "TAT", "TGC", "TGT", "TTC", "TTT", "ATA", "ATC", "ATT", "ATG", "TGG", "TAA", "TAG", "TGA",
    ];

    // codReadSpsum: the species and the number of CDSs, then 64 numbers in the order of the species summary
    private bool ReadSpsum()
    {
        string? line = ReadLine();
        if (line is null)
            return false;
        if (EmbossStrTokenizer.Count(line, ":") != 2)
            return false;
        var tok = new EmbossStrTokenizer();
        tok.Assign(line, ":");
        tok.Next(out _);
        tok.Next(out string t);
        if (!ToInt(TrimWhite(t), out _))
            return false;
        line = ReadLine();
        if (line is null)
            return false;
        if (EmbossStrTokenizer.Count(line, " \t\n\r") != 64)
            return false;
        tok.Assign(line, " \t\r\n");
        for (int i = 0; i < 64; i++)
        {
            tok.Next(out t);
            if (!ToInt(t, out int num))
                return false;
            _num[Index(SpsumCodons[i])] = num;
        }

        return true;
    }

    // codReadCutg: the header line "species [division]: n CDS's (n codons)", then lines of four codons with or without the amino acid and the fraction
    private bool ReadCutg()
    {
        var tok = new EmbossStrTokenizer();
        string line = ReadLine() ?? "";
        if (!line.Contains("CDS's", StringComparison.Ordinal))
            return false;
        if (!line.Contains("codons)", StringComparison.Ordinal))
            return false;
        if (!line.Contains("]:", StringComparison.Ordinal))
            return false;
        tok.Assign(line, "[");
        tok.Next(out string t);
        if (t.Length == 0)
            return false;
        tok.Next("]: ", out t);
        if (t.Length == 0)
            return false;
        tok.Next("CDS's (", out t);
        if (!IsNumber(t))
            return false;
        tok.Next(" codons)", out t);
        if (!IsNumber(t))
            return false;
        _ = ToInt(t, out _codonCount);
        EmbossTrn? trn = null;
        int ilines = 0;
        string? raw;
        while ((raw = ReadLine()) is not null)
        {
            line = TrimWhite(raw);
            if (line.StartsWith("Coding GC ", StringComparison.Ordinal))
                continue;
            if (line.StartsWith("Genetic code ", StringComparison.Ordinal))
                continue;
            int n = EmbossStrTokenizer.Count(line, " ()");
            bool hasaa;
            if (n == 20)
                hasaa = true;
            else if (n == 12)
                hasaa = false;
            else
                continue;
            tok.Assign(line, " ");
            for (int j = 0; j < 4; j++)
            {
                tok.Next(out t);
                if (!IsCodon(ref t))
                    return false;
                int idx = Index(t);
                if (hasaa)
                {
                    tok.Next(out t);
                    if (!IsAa(ref t))
                        return false;
                    tok.Next(out t);
                    if (!IsFraction(t))
                        return false;
                }
                else
                {
                    trn ??= EmbossTrn.New(0);
                }

                tok.Next(" (", out t);
                if (!IsFreq(t))
                    return false;
                EmbossStrtod.TryParse(t, out double tcount);
                tok.Next(" )", out t);
                if (!IsNumber(t))
                    return false;
                ToInt(t, out int num);
                _num[idx] = num;
                _tcount[idx] = tcount;
            }

            ilines++;
        }

        return ilines != 0;
    }

    // codReadCodehop: "frequency -- [ index] CODON" lines up to the line of dashes, then the species and the codon count of the trailer
    private bool ReadCodehop()
    {
        var tok = new EmbossStrTokenizer();
        string? line;
        while ((line = ReadLine()) is not null)
        {
            if (line[0] == '-')
                break;
            if (EmbossStrTokenizer.Count(line, " \t\r\n[]") != 4)
                return false;
            tok.Assign(line, " \t\r\n[]");
            tok.Next(out string tok1);
            tok.Next(out _);
            tok.Next(out _);
            tok.Next(out string tok4);
            if (!IsFreq(tok1))
                return false;
            if (!IsCodon(ref tok4))
                return false;
            EmbossStrtod.TryParse(tok1, out double fraction);
            _tcount[Index(tok4)] = fraction * 1000.0;
        }

        _ = ReadLine();
        line = ReadLine() ?? "";
        line = RemoveWhiteExcess(line);
        if (line.StartsWith("Codon usage for ", StringComparison.Ordinal))
        {
            // the species and the number of CDSs: nothing of it is used
        }

        line = ReadLine() ?? "";
        line = RemoveWhiteExcess(line);
        if (line.StartsWith("from ", StringComparison.Ordinal))
        {
            line = RemoveWhiteExcess(line[5..]);
            int i = line.LastIndexOf(':');
            if (i > 0)
            {
                string tok1 = RemoveWhiteExcess(line[..i]);
                string tok2 = RemoveWhiteExcess(line[(i + 1)..]);
                int sp = tok2.IndexOf(' ', StringComparison.Ordinal);
                if (sp > 0)
                {
                    string tok3 = tok2[..sp];
                    if (IsNumber(tok3))
                        _ = ToInt(tok3, out _codonCount);
                }

                _ = tok1;
            }
        }

        if (_codonCount != 0)
        {
            for (int i = 0; i < 64; i++)
                _num[i] = EmbossSequencePrograms.CInt((_codonCount * _tcount[i] / 1000.0) + 0.1);
        }

        return true;
    }

    // codReadGcg: header lines up to the line that ends in two points, then lines of five fields (amino acid, codon, number, per thousand, fraction); a line that is not of that form is skipped
    private bool ReadGcg()
    {
        bool header = true;
        string? line;
        while ((line = ReadLine()) is not null)
        {
            if (line.EndsWith("..\n", StringComparison.Ordinal))
            {
                header = false;
                continue;
            }

            if (header)
                continue;
            GcgProcess(line);
        }

        return !header;
    }

    // codGcgProcess: the result is not looked at by the reader
    private void GcgProcess(string line)
    {
        if (EmbossStrTokenizer.Count(line, " \t\n\r") != 5)
            return;
        var tok = new EmbossStrTokenizer();
        tok.Assign(line, " \t\r\n");
        tok.Next(out string t);
        if (!IsAa3(ref t))
            return;
        tok.Next(out t);
        if (!IsCodon(ref t))
            return;
        int idx = Index(t);
        tok.Next(out t);
        if (!IsNumberF(ref t))
            return;
        ToInt(t, out int num);
        tok.Next(out t);
        if (!IsFreq(t))
            return;
        EmbossStrtod.TryParse(t, out double tcount);
        tok.Next(out t);
        if (!IsFraction(t))
            return;
        _tcount[idx] = tcount;
        _num[idx] = num;
    }

    // codFix: a table with no frequencies gets them from the numbers (per thousand of the total)
    private void Fix()
    {
        int totnum = 0;
        double totfreq = 0.0;
        for (int i = 0; i < 64; i++)
        {
            totnum = unchecked(totnum + _num[i]);
            totfreq += _tcount[i];
        }

        if (Math.Abs(totfreq) <= 2.22e-15)
        {
            for (int i = 0; i < 64; i++)
                _tcount[i] = 1000.0 * _num[i] / totnum;
        }
    }

    /// <summary><c>ajCodGetCodonlist</c>: every codon as many times as its frequency per thousand (rounded up), in the order AAA, AAC, ... TTT.</summary>
    public void AppendCodonList(List<string> list)
    {
        const string conv = "ACGT";
        for (int i = 0; i < 64; ++i)
        {
            for (int j = 0; j < _tcount[i]; j++)
                list.Add(new string([conv[i >> 4], conv[(i & 0xf) >> 2], conv[i & 3]]));
        }
    }
}
