// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.ClustalW;

/// <summary>The codes of <c>FileReader::readSeqs</c> that stop the command line (<c>Clustal::commandLineReadSeq</c> prints the matching message and exits with status 255).</summary>
public enum ClustalWInputProblem
{
    /// <summary>The file cannot be opened (<c>CANNOTOPENFILE</c>).</summary>
    CannotOpenFile,

    /// <summary>The format is not recognised, the file is empty, or its sequences are not counted (<c>NOSEQUENCESINFILE</c>: also PHYLIP and NEXUS, which the program cannot read).</summary>
    NoSequencesInFile,

    /// <summary>Two sequences have the same name (<c>ALLNAMESNOTDIFFERENT</c>).</summary>
    NamesNotDifferent,

    /// <summary>An entry without residues (<c>EMPTYSEQUENCE</c>).</summary>
    EmptySequence,

    /// <summary>A Pearson entry with a '&gt;' inside its sequence (<c>BADFORMAT</c>).</summary>
    BadFormat,
}

/// <summary>The program's refusal to read an input file.</summary>
public sealed class ClustalWInputException : ArgumentException
{
    /// <summary>Creates the refusal.</summary>
    public ClustalWInputException(ClustalWInputProblem problem, string offending, string stderrText, string format = "", string parserStderr = "")
        : base(stderrText.Trim())
    {
        Problem = problem;
        Offending = offending;
        StderrText = stderrText;
        Format = format;
        ParserStderr = parserStderr;
    }

    /// <summary>What the parser itself printed to the error stream before the refusal (the part of <see cref="StderrText"/> the profile commands keep: they print their own message instead of the one of <c>commandLineReadSeq</c>).</summary>
    public string ParserStderr { get; }

    /// <summary>The format the program announced before it refused the file ("" when it did not recognise one).</summary>
    public string Format { get; }

    /// <summary>The code.</summary>
    public ClustalWInputProblem Problem { get; }

    /// <summary>The name of the offending sequence (duplicate or empty), if any.</summary>
    public string Offending { get; }

    /// <summary>What the program prints to the error stream before it exits with status 255 (message of <c>Clustal::commandLineReadSeq</c>, with the text the parser itself printed before it).</summary>
    public string StderrText { get; }
}

/// <summary>An input file read the way <c>FileReader::readSeqs</c> reads it.</summary>
/// <param name="Format">The format the program announced (<c>Sequence format is X</c>): EMBL, CLUSTAL, MSF, RSF, PIR, Pearson, GDE.</param>
/// <param name="Sequences">The sequences: names as the program makes them (blanks and <c>; , ( ) :</c> become '_'), residues in upper case with '-' gaps.</param>
/// <param name="DnaFromFormat">The sequence type the format itself says (MSF <c>!!NA_</c> / <c>!!AA_</c> headers, GDE <c>#</c> / <c>%</c>), null when it says nothing.</param>
/// <param name="Structure">The first feature table / gap-penalty mask of a profile file (null when none), see <see cref="ClustalWProfileStructure"/>.</param>
/// <param name="StructureProblem">The text the program printed while reading the structure ("bad secondary structure format"), if any.</param>
/// <param name="Stderr">What the parser itself printed to the error stream (PIR: end marker missing).</param>
public sealed record ClustalWInputFile(string Format, IReadOnlyList<ClustalWSequence> Sequences, bool? DnaFromFormat, ClustalWProfileStructure? Structure, string? StructureProblem, string Stderr);

/// <summary>
/// <c>FileReader::readSeqs</c> / <c>checkInfile</c> of ClustalW 2.1 with the six file parsers it has: EMBL / Swiss-Prot (<c>ID</c>), CLUSTAL, GCG MSF, RSF, NBRF / PIR (<c>&gt;P1;</c>), Pearson (FASTA) and GDE; a file in any other
/// format (PHYLIP, NEXUS, text) has no sequences for the program ("No sequences in file. No alignment!"). Lines are read like <c>InFileStream::getline</c> (the line end character found at the start of the file, at most 5000
/// characters per line), the character table keeps the letters of the program's alphabet (A-Z without J) and '-'.
/// </summary>
public static class ClustalWInputReader
{
    private const int MaxLine = 5000;
    private const int MaxNames = 150;
    private const int MaxTitles = 60;

    /// <summary>Reads an input file.</summary>
    /// <param name="text">The file.</param>
    /// <param name="profileNumber">0 for the sequences of <c>-INFILE</c>, 1 / 2 for a profile file (a feature table or gap-penalty mask is looked for).</param>
    /// <param name="alignmentLongest">The length of the longest row already in the alignment object (profile 2 is appended to profile 1).</param>
    /// <param name="explicitDna">The sequence type flag the program holds when it reads the file (<c>-TYPE=DNA</c>: true; otherwise false): the GDE parser counts and reads the entries of this type only (<c>#</c> = DNA, <c>%</c> = protein) unless the first line of the file says which.</param>
    /// <exception cref="ClustalWInputException">The file is refused.</exception>
    public static ClustalWInputFile Read(string text, int profileNumber = 0, int alignmentLongest = 0, bool explicitDna = false)
    {
        ArgumentNullException.ThrowIfNull(text);
        string format = CheckInfile(text, explicitDna, out bool? dnaFromFormat, out int count, out string stderr);
        bool gdeDna = dnaFromFormat ?? explicitDna;
        if (count == 0)
            throw new ClustalWInputException(ClustalWInputProblem.NoSequencesInFile, "", stderr + "\n\nERROR: No sequences in file. No alignment!\n\n\n", format, stderr);

        List<ClustalWSequence> sequences;
        try
        {
            sequences = format switch
            {
                "Pearson" => ReadPearson(text, count),
                "PIR" => ReadEach(text, count, ReadPirSequence),
                "MSF" => ReadEach(text, count, ReadMsfSequence),
                "RSF" => ReadEach(text, count, ReadRsfSequence),
                "EMBL" => ReadEach(text, count, ReadEmblSequence),
                "CLUSTAL" => ReadClustalAll(text, count),
                _ => ReadEach(text, count, (t, n) => ReadGdeSequence(t, n, gdeDna)),
            };
        }
        catch (ClustalWInputException e) when (e.Format.Length == 0)
        {
            throw new ClustalWInputException(e.Problem, e.Offending, stderr + e.StderrText, format, stderr);
        }
        catch (BadPearsonException)
        {
            throw new ClustalWInputException(ClustalWInputProblem.BadFormat, "", stderr + "\n\nERROR: Sequences are badly formatted!\n\n\n", format, stderr);
        }

        foreach (var s in sequences)
        {
            if (s.Residues.Length == 0)
                throw new ClustalWInputException(ClustalWInputProblem.EmptySequence, s.Name, stderr + $"\n\nERROR: Empty sequences found: {s.Name}\n\n\n", format, stderr);
        }

        for (int i = 0; i < sequences.Count; i++)
        {
            for (int j = i + 1; j < sequences.Count; j++)
            {
                if (sequences[i].Name == sequences[j].Name)
                    throw new ClustalWInputException(ClustalWInputProblem.NamesNotDifferent, sequences[i].Name, stderr + $"\n\nERROR: Multiple sequences found with same name (found {sequences[i].Name} at least twice)!\n\n", format, stderr);
            }
        }

        ClustalWProfileStructure? structure = null;
        string? problem = null;
        if (profileNumber > 0)
        {
            int length = 2 * Math.Max(alignmentLongest, sequences.Max(s => s.Residues.Length));
            switch (format)
            {
                case "RSF":
                    structure = ReadRsfStructure(text, length);
                    break;
                case "EMBL":
                    structure = ReadEmblStructure(text, length);
                    break;
                case "CLUSTAL":
                {
                    var f = ClustalWProfileFileReader.ParseClustal(text);
                    structure = f.Structure;
                    problem = f.StructureProblem;
                    break;
                }

                case "GDE":
                    structure = ClustalWProfileFileReader.ParseGde(text, text.TrimStart('\n', '\r', ' ').StartsWith('#')).Structure;
                    break;
            }
        }

        return new ClustalWInputFile(format, sequences, dnaFromFormat, structure, problem, stderr);
    }

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // lines and characters
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    /// <summary><c>InFileStream::findDelimiter</c> + <c>getline(buffer, MAXLINE + 1)</c>: a failed read leaves the buffer empty (or the first 5000 characters of a longer line) and fails for ever.</summary>
    private sealed class Lines
    {
        private readonly string _text;
        private readonly char _delim;
        private int _pos;
        private bool _failed;

        public Lines(string text)
        {
            _text = text;
            int type = 0;
            foreach (char c in text)
            {
                if (c == '\r')
                    type |= 1;
                else if (c == '\n')
                    type |= 2;
                else if (type != 0)
                    break;
            }

            _delim = type == 1 ? '\r' : '\n';
        }

        public char Delimiter => _delim;

        public bool Next(out string line)
        {
            line = "";
            if (_failed || _pos >= _text.Length)
            {
                _failed = true;
                return false;
            }

            int end = _text.IndexOf(_delim, _pos);
            string raw = end < 0 ? _text[_pos..] : _text[_pos..end];
            if (raw.Length > MaxLine)
            {
                line = raw[..MaxLine];
                _failed = true;
                return false;
            }

            line = raw;
            _pos = end < 0 ? _text.Length : end + 1;
            return true;
        }
    }

    private static bool IsSpace(char c) => c is ' ' or '\t' or '\n' or '\v' or '\f' or '\r';

    private static bool IsGraph(char c) => c is > ' ' and < (char)127;

    // Utility::blankLine
    private static bool BlankLine(string line)
    {
        foreach (char c in line)
        {
            if (c == '\n')
                break;
            if (!(char.IsAsciiDigit(c) || IsSpace(c) || c is '*' or ':' or '.'))
                return false;
        }

        return true;
    }

    // Utility::blankLineNumericLabel
    private static bool BlankLineNumericLabel(string line)
    {
        int dots = 0;
        bool numeric = false;
        foreach (char c in line)
        {
            if (c == '\n')
                break;
            if (!(char.IsAsciiDigit(c) || IsSpace(c) || c is '*' or ':' or '.'))
                return false;
            if (c == '.')
                dots++;
            if (char.IsAsciiDigit(c))
                numeric = true;
        }

        return !(numeric && dots > 10);
    }

    private static bool LineType(string line, string code) => line.StartsWith(code, StringComparison.Ordinal);

    private static string RTrim(string s)
    {
        int p = s.Length;
        while (p > 0 && IsSpace(s[p - 1]))
            p--;
        return s[..p];
    }

    private static string BlankToUnderscore(string s)
    {
        var sb = new StringBuilder(s.Length);
        foreach (char c in s)
            sb.Append(c is ' ' or ';' or ',' or '(' or ')' or ':' ? '_' : c);
        return sb.ToString();
    }

    // FileParser::fillCharTab: the letters of the program's alphabet (either case) and '-', returned upper case; anything else is dropped
    private static char Chartab(char c)
    {
        if (c >= 128)
            return '\0';
        char u = char.ToUpperInvariant(c);
        return ClustalWUserMatrix.ResidueCodes.Contains(u, StringComparison.Ordinal) ? u : '\0';
    }

    private static string Slice(string s, int from, int max) => from >= s.Length ? "" : s.Substring(from, Math.Min(max, s.Length - from));

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // checkInfile
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    private static string CheckInfile(string text, bool explicitDna, out bool? dnaFromFormat, out int count, out string stderr)
    {
        dnaFromFormat = null;
        count = 0;
        stderr = "";
        var file = new Lines(text);
        string line = "";
        while (file.Next(out line))
        {
            if (!BlankLine(line))
                break;
        }

        int lengthLine = line.Length - 1;
        int i = lengthLine;
        for (; i >= 0; i--)
        {
            if (IsGraph(line[i]))
                break;
        }

        string trimmed = line[..(i + 1)];
        var upper = new StringBuilder(trimmed);
        for (int k = 0; k <= 6 && k <= lengthLine && k < upper.Length; k++)
            upper[k] = char.ToUpperInvariant(upper[k]);
        line = upper.ToString();

        string format;
        if (LineType(line, "ID"))
        {
            format = "EMBL";
        }
        else if (LineType(line, "CLUSTAL"))
        {
            format = "CLUSTAL";
        }
        else if (LineType(line, "PILEUP"))
        {
            format = "MSF";
        }
        else if (LineType(line, "!!AA_MULTIPLE_ALIGNMENT"))
        {
            format = "MSF";
            dnaFromFormat = false;
        }
        else if (LineType(line, "!!NA_MULTIPLE_ALIGNMENT"))
        {
            format = "MSF";
            dnaFromFormat = true;
        }
        else if (line.Contains("MSF", StringComparison.Ordinal) && line.Length >= 2 && line[^1] == '.' && line[^2] == '.')
        {
            format = "MSF";
        }
        else if (LineType(line, "!!RICH_SEQUENCE"))
        {
            format = "RSF";
        }
        else if (LineType(line, "#NEXUS"))
        {
            return "";
        }
        else if (line.Length > 0 && line[0] == '>')
        {
            format = lengthLine >= 3 && line.Length > 3 && line[3] == ';' ? "PIR" : "Pearson";
        }
        else if (line.Length > 0 && line[0] is '"' or '%' or '#')
        {
            format = "GDE";
            if (line[0] == '#')
                dnaFromFormat = true;
            else if (line[0] == '%')
                dnaFromFormat = false;
        }
        else
        {
            return "";
        }

        switch (format)
        {
            case "EMBL":
                count = CountEmbl(text);
                break;
            case "CLUSTAL":
                count = CountClustal(text);
                break;
            case "MSF":
                count = CountMsf(text);
                break;
            case "RSF":
                count = CountRsf(text);
                break;
            case "PIR":
                count = CountPir(text, out stderr);
                break;
            case "Pearson":
                count = CountPearson(text);
                break;
            default:
                count = CountGde(text, dnaFromFormat ?? explicitDna);
                break;
        }

        return format;
    }

    // ClustalFileParser::clustalBlankline
    private static bool ClustalBlankLine(string line)
    {
        if (line.Length > 0 && line[0] == '!')
            return true;
        foreach (char c in line)
        {
            if (c == '\n')
                break;
            if (!(char.IsAsciiDigit(c) || IsSpace(c) || c is '*' or ':' or '.'))
                return false;
        }

        return true;
    }

    // ClustalFileParser::countSeqs
    private static int CountClustal(string text)
    {
        var f = new Lines(text);
        string line;
        while (f.Next(out line))
        {
            if (!BlankLine(line))
                break;
        }

        while (f.Next(out line))
        {
            if (!ClustalBlankLine(line))
                break;
        }

        int n = 1;
        while (f.Next(out line))
        {
            if (ClustalBlankLine(line))
                return n;
            n++;
        }

        return 0;
    }

    // sscanf(line, "%s%s", ...): the first two white-space separated words
    private static List<string> TwoWords(string line)
    {
        var words = new List<string>();
        int i = 0;
        while (words.Count < 2)
        {
            while (i < line.Length && IsSpace(line[i]))
                i++;
            if (i >= line.Length)
                break;
            int start = i;
            while (i < line.Length && !IsSpace(line[i]))
                i++;
            words.Add(line[start..i]);
        }

        return words;
    }

    private static List<ClustalWSequence> ReadClustalAll(string text, int count)
    {
        var list = new List<ClustalWSequence>();
        char carry = '\0';
        for (int i = 1; i <= count; i++)
            list.Add(ReadClustalSequence(text, i, ref carry));
        return list;
    }

    // ClustalFileParser::getSeq: the name and the residue buffers (sname, tseq) keep their value when a line has fewer words (a sequence number beyond the lines of a block repeats the last line read).
    // The buffer sname lives on the stack: each call fills its characters 1..150 with '0' and leaves character 0 as the previous call left it (carry); a line without any word therefore names the sequence
    // "<that character>000...0" (150 characters).
    private static ClustalWSequence ReadClustalSequence(string text, int seqNum, ref char carry)
    {
        var f = new Lines(text);
        var b = new LineBuffer();
        string sname = carry == '\0' ? "" : carry + new string('0', MaxNames - 1), tseq = "", name = "";
        var residues = new StringBuilder();
        b.Next(f);   // the title line
        while (b.Next(f))
        {
            if (ClustalBlankLine(b.Text))
                continue;
            for (int i = 1; i < seqNum; i++)
                b.Next(f);
            var words = TwoWords(b.Text);
            if (words.Count >= 1)
            {
                sname = words[0];
                carry = sname[0];
            }

            if (words.Count >= 2)
                tseq = words[1];
            name = BlankToUnderscore(RTrim(sname.Length > MaxNames ? sname[..MaxNames] : sname));
            foreach (char ch in tseq)
            {
                char t = Chartab(ch);
                if (t != '\0')
                    residues.Append(t);
            }

            while (true)
            {
                if (!b.Next(f))
                    return new ClustalWSequence(name, residues.ToString());
                if (ClustalBlankLine(b.Text))
                    break;
            }
        }

        return new ClustalWSequence(name, residues.ToString());
    }

    // GDEFileParser::countSeqs: the header lines of the type the program holds ('#' DNA, '%' protein)
    private static int CountGde(string text, bool dna)
    {
        var f = new Lines(text);
        int n = 0;
        while (f.Next(out string line))
        {
            if (line.Length > 0 && line[0] == (dna ? '#' : '%'))
                n++;
        }

        return n;
    }

    // GDEFileParser::getSeq
    private static ClustalWSequence ReadGdeSequence(string text, int seqNum, bool dna)
    {
        var f = new Lines(text);
        var b = new LineBuffer();
        char header = dna ? '#' : '%';
        int current = 0;
        while (current != seqNum)
        {
            while (b[0] != header)
            {
                if (!b.Next(f))
                    return new ClustalWSequence("", "");
            }

            current++;
            if (current == seqNum)
                break;
            b.Next(f);
        }

        var sname = new char[MaxNames + 2];
        int k = 1;
        for (; k <= MaxNames; k++)
        {
            char ch = b[k];
            if (ch is '(' or '\n' or '\r')
                break;
            sname[k - 1] = ch;
        }

        k--;
        sname[k] = '\0';
        for (k--; k > 0; k--)
        {
            if (IsSpace(sname[k]))
                sname[k] = '\0';
            else
                break;
        }

        int end = Array.IndexOf(sname, '\0');
        string name = BlankToUnderscore(new string(sname, 0, end < 0 ? sname.Length : end));
        var residues = new StringBuilder();
        while (b.Next(f))
        {
            if (b[0] is '%' or '#' or '"')
                break;
            foreach (char c in b.Text)
            {
                if (c == '\n')
                    break;
                char t = Chartab(c);
                if (t != '\0')
                    residues.Append(t);
            }
        }

        return new ClustalWSequence(name, residues.ToString());
    }

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // Pearson
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>A Pearson entry with a '&gt;' inside its sequence.</summary>
    public sealed class BadPearsonException : Exception;

    private static int CountPearson(string text)
    {
        int n = 0;
        foreach (string line in StdGetline(text))
        {
            if (line.Length > 0 && line[0] == '>')
                n++;
        }

        return n;
    }

    // std::getline(stream, string, delim) with the delimiter of the file: the lines of the text; a last empty piece is not a line
    private static List<string> StdGetline(string text)
    {
        char delim = new Lines(text).Delimiter;
        var lines = text.Split(delim).ToList();
        if (lines.Count > 0 && lines[^1].Length == 0)
            lines.RemoveAt(lines.Count - 1);
        return lines;
    }

    // PearsonFileParser::getSeqRange
    private static List<ClustalWSequence> ReadPearson(string text, int count)
    {
        var lines = StdGetline(text);
        var result = new List<ClustalWSequence>();
        int at = 0;
        string line = "";
        do
        {
            line = at < lines.Count ? lines[at++] : "";
        }
        while (!line.StartsWith('>') && at <= lines.Count);

        for (int s = 0; s < count; s++)
        {
            string name = Slice(line, 1, MaxNames);
            while (name.StartsWith(' '))
                name = Slice(name, 1, MaxNames);
            int sp = name.IndexOf(' ', StringComparison.Ordinal);
            if (sp >= 0)
                name = name[..sp];
            name = BlankToUnderscore(RTrim(name));

            var residues = new StringBuilder();
            string next = "";
            while (at < lines.Count)
            {
                string l = lines[at++];
                int idx = 0;
                for (; idx < l.Length; idx++)
                {
                    char c = l[idx];
                    if (c == '>' && idx != 0)
                        throw new BadPearsonException();
                    if (c is '\n' or '\r' or '\0' or '>')
                        break;
                    char t = Chartab(c);
                    if (t != '\0')
                        residues.Append(t);
                }

                if (idx < l.Length && l[idx] == '>')
                {
                    next = l;
                    break;
                }
            }

            if (residues.Length == 0)
                throw new ClustalWInputException(ClustalWInputProblem.EmptySequence, name, $"\n\nERROR: Empty sequences found: {name}\n\n\n");
            result.Add(new ClustalWSequence(name, residues.ToString()));
            line = next;
        }

        return result;
    }

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // PIR / NBRF
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    private const string PirMissingEnd = "\n\nERROR: PIR format sequence end marker '*'\nmissing for one or more sequences.\n\n\n";

    private static int CountPir(string text, out string stderr)
    {
        stderr = "";
        var f = new Lines(text);
        string line = "";
        while (f.Next(out line))
        {
            if (!BlankLine(line))
                break;
        }

        bool seqOk = false;
        while (f.Next(out line))
        {
            if (line.Length > 0 && line[0] == '>')
                break;
            if (line.Contains('*', StringComparison.Ordinal))
            {
                seqOk = true;
                break;
            }
        }

        if (!seqOk)
        {
            stderr = PirMissingEnd;
            return 0;
        }

        int n = 1;
        while (f.Next(out line))
        {
            if (line.Length > 0 && line[0] == '>')
            {
                seqOk = false;
                while (f.Next(out line))
                {
                    if (line.Length > 0 && line[0] == '>')
                    {
                        stderr = PirMissingEnd;
                        return 0;
                    }

                    if (line.Contains('*', StringComparison.Ordinal))
                        seqOk = true;
                    if (seqOk)
                    {
                        n++;
                        break;
                    }
                }
            }
        }

        return n;
    }

    private static List<ClustalWSequence> ReadEach(string text, int count, Func<string, int, ClustalWSequence> read)
    {
        var list = new List<ClustalWSequence>();
        for (int i = 1; i <= count; i++)
            list.Add(read(text, i));
        return list;
    }

    // PIRFileParser::getSeq
    private static ClustalWSequence ReadPirSequence(string text, int seqNum)
    {
        var f = new Lines(text);
        string line = "";
        int current = 0;
        while (current != seqNum)
        {
            while (line.Length == 0 || line[0] != '>')
            {
                if (!f.Next(out line))
                    return new ClustalWSequence("", "");
            }

            current++;
            if (current == seqNum)
                break;
            f.Next(out line);
        }

        int i = 4;
        for (; i <= line.Length; i++)
        {
            if (i < line.Length && line[i] != ' ')
                break;
        }

        string name = BlankToUnderscore(RTrim(Slice(line, i, MaxNames)));
        f.Next(out string title);
        title = Slice(title, 0, MaxTitles);
        var residues = new StringBuilder();
        while (f.Next(out line))
        {
            char c = '\0';
            foreach (char ch in line)
            {
                c = ch;
                if (c is '\n' or '*')
                    break;
                char t = Chartab(c);
                if (t != '\0')
                    residues.Append(t);
                c = '\0';
            }

            if (c == '*')
                break;
        }

        return new ClustalWSequence(name, residues.ToString(), title);
    }

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // MSF
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    private static int CountMsf(string text)
    {
        var f = new Lines(text);
        string line = "";
        while (f.Next(out line))
        {
            if (LineType(line, "//"))
                break;
        }

        while (f.Next(out line))
        {
            if (!BlankLine(line))
                break;
        }

        int n = 1;
        while (f.Next(out line))
        {
            if (BlankLineNumericLabel(line))
                return n;
            n++;
        }

        return 0;
    }

    /// <summary>The line buffer of a parser (<c>char _line[MAXLINE + 1]</c>): <c>getline</c> overwrites the front and the terminating NUL, what lies behind it stays (a parser that indexes past the end of the line reads it).</summary>
    private sealed class LineBuffer
    {
        private readonly char[] _b = new char[MaxLine + 2];

        public string Text
        {
            get
            {
                int n = Array.IndexOf(_b, '\0');
                return new string(_b, 0, n < 0 ? _b.Length : n);
            }
        }

        public char this[int i] => i >= 0 && i < _b.Length ? _b[i] : '\0';

        // std::istream::getline(_line, MAXLINE + 1): the line and a NUL; on failure only the NUL
        public bool Next(Lines f)
        {
            bool ok = f.Next(out string line);
            line.CopyTo(0, _b, 0, line.Length);
            _b[line.Length] = '\0';
            return ok;
        }
    }

    // MSFFileParser::getSeq
    private static ClustalWSequence ReadMsfSequence(string text, int seqNum)
    {
        var f = new Lines(text);
        var b = new LineBuffer();
        while (true)
        {
            if (!b.Next(f))
                return new ClustalWSequence("", "");
            if (LineType(b.Text, "//"))
                break;
        }

        string name = "";
        var residues = new StringBuilder();
        while (b.Next(f))
        {
            if (BlankLine(b.Text))
                continue;
            for (int i = 1; i < seqNum; i++)
                b.Next(f);
            int length = b.Text.Length;
            int j = 0;
            for (; j <= length; j++)
            {
                if (b[j] != ' ')
                    break;
            }

            int k = j;
            for (; k <= length; k++)
            {
                if (b[k] == ' ')
                    break;
            }

            var sname = new StringBuilder();
            for (int q = 0; q < Math.Min(MaxNames, k - j) && b[j + q] != '\0'; q++)
                sname.Append(b[j + q]);
            name = BlankToUnderscore(RTrim(sname.ToString()));
            for (int i = k; i <= MaxLine; i++)
            {
                char c = b[i];
                if (c is '.' or '~')
                    c = '-';
                if (c == '*')
                    c = 'X';
                if (c is '\n' or '\0')
                    break;
                char t = Chartab(c);
                if (t != '\0')
                    residues.Append(t);
            }

            while (true)
            {
                if (!b.Next(f))
                    return new ClustalWSequence(name, residues.ToString());
                if (BlankLine(b.Text))
                    break;
            }
        }

        return new ClustalWSequence(name, residues.ToString());
    }

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // RSF
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    // RSFFileParser::keyword: the first white-space delimited word of the line equals the code
    private static bool Keyword(string line, string code)
    {
        int i = 0;
        while (i < line.Length && !IsSpace(line[i]))
            i++;
        return line[..i] == code;
    }

    private static bool EndsWithDots(string line) => line.Length >= 2 && line[^1] == '.' && line[^2] == '.';

    private static int CountRsf(string text)
    {
        var f = new Lines(text);
        string line = "";
        while (f.Next(out line))
        {
            if (EndsWithDots(line))
                break;
        }

        int n = 0;
        while (f.Next(out line))
        {
            if (line.Length > 0 && line[0] == '{')
                n++;
        }

        return n;
    }

    // the name of "name  xyz" / "ID   xyz" lines: the text from column 5 (skipping blanks), cut at the first blank
    private static string EntryName(string line)
    {
        int i = 5;
        for (; i <= line.Length; i++)
        {
            if (i < line.Length && line[i] != ' ')
                break;
        }

        string s = Slice(line, i, MaxNames);
        int sp = s.IndexOf(' ', StringComparison.Ordinal);
        if (sp >= 0)
            s = s[..sp];
        return BlankToUnderscore(RTrim(s));
    }

    // RSFFileParser::getSeq
    private static ClustalWSequence ReadRsfSequence(string text, int seqNum)
    {
        var f = new Lines(text);
        string line = "";
        int current = 0;
        while (current != seqNum)
        {
            while (line.Length == 0 || line[0] != '{')
            {
                if (!f.Next(out line))
                    return new ClustalWSequence("", "");
            }

            current++;
            if (current == seqNum)
                break;
            f.Next(out line);
        }

        while (!Keyword(line, "name"))
        {
            if (!f.Next(out line))
                return new ClustalWSequence("", "");
        }

        string name = EntryName(line);
        while (!Keyword(line, "sequence"))
        {
            if (!f.Next(out line))
                return new ClustalWSequence("", "");
        }

        var residues = new StringBuilder();
        while (f.Next(out line))
        {
            char c = '\0';
            foreach (char ch in line)
            {
                c = ch;
                if (c == '}')
                    break;
                if (c == '.')
                    residues.Append('-');
                char t = Chartab(c);
                if (t != '\0')
                    residues.Append(t);
                c = '\0';
            }

            if (c == '}')
                break;
        }

        return new ClustalWSequence(name, residues.ToString());
    }

    // RSFFileParser::getSecStructure (non-interactive: the answer is always yes)
    private static ClustalWProfileStructure? ReadRsfStructure(string text, int length)
    {
        var f = new Lines(text);
        string line = "";
        var mask = Enumerable.Repeat('.', length).ToArray();
        bool found = false;
        string structName = "";
        while (f.Next(out line))
        {
            if (EndsWithDots(line))
                break;
        }

        while (true)
        {
            while (f.Next(out line))
            {
                if (line.Length > 0 && line[0] == '{')
                    break;
            }

            while (!Keyword(line, "name"))
            {
                if (!f.Next(out line))
                    return found ? new ClustalWProfileStructure(structName, new string(mask), null) : null;
            }

            string name = EntryName(line);
            while (f.Next(out line))
            {
                if (Keyword(line, "feature"))
                {
                    found = true;
                    mask = Enumerable.Repeat('.', length).ToArray();
                    do
                    {
                        if (Keyword(line, "feature"))
                            RsfFeature(Slice(line, 7, MaxLine), mask, length);
                        f.Next(out line);
                    }
                    while (!Keyword(line, "sequence"));
                    structName = name;
                }
                else if (Keyword(line, "sequence"))
                {
                    break;
                }

                if (found)
                    break;
            }
        }
    }

    // sscanf(line, "%d%d%d%s%s%s"): three integers and three words
    private static readonly Regex RsfFeatureLine = new(@"^\s*([+-]?\d+)\s*([+-]?\d+)\s*([+-]?\d+)\s+(\S+)\s+(\S+)\s+(\S+)", RegexOptions.CultureInvariant);

    private static void RsfFeature(string line, char[] mask, int length)
    {
        var m = RsfFeatureLine.Match(line);
        if (!m.Success)
            return;
        int startPos = ParseInt(m.Groups[1].Value), endPos = ParseInt(m.Groups[2].Value);
        ApplyFeature(m.Groups[6].Value, startPos, endPos, mask, length);
    }

    private static int ParseInt(string s) => (int)Math.Clamp(long.Parse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture), int.MinValue, int.MaxValue);

    private static void ApplyFeature(string feature, int startPos, int endPos, char[] mask, int length)
    {
        char c, s;
        if (feature == "HELIX")
        {
            c = 'A';
            s = '$';
        }
        else if (feature == "STRAND")
        {
            c = 'B';
            s = '%';
        }
        else
        {
            return;
        }

        if (startPos >= length || endPos >= length)
            return;
        mask[startPos - 1] = s;
        for (int i = startPos; i < endPos - 1; i++)
            mask[i] = c;
        mask[endPos - 1] = s;
    }

    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------
    // EMBL / Swiss-Prot
    // ------------------------------------------------------------------------------------------------------------------------------------------------------------------

    private static int CountEmbl(string text)
    {
        var f = new Lines(text);
        int n = 0;
        while (f.Next(out string line))
        {
            if (LineType(line, "ID"))
                n++;
        }

        return n;
    }

    // EMBLFileParser::getSeq
    private static ClustalWSequence ReadEmblSequence(string text, int seqNum)
    {
        var f = new Lines(text);
        string line = "";
        int current = 0;
        while (current != seqNum)
        {
            while (!LineType(line, "ID"))
            {
                if (!f.Next(out line))
                    return new ClustalWSequence("", "");
            }

            current++;
            if (current == seqNum)
                break;
            f.Next(out line);
        }

        string name = EntryName(line);
        while (!LineType(line, "SQ"))
        {
            if (!f.Next(out line))
                return new ClustalWSequence(name, "");
        }

        var residues = new StringBuilder();
        bool got = false;
        while (f.Next(out line))
        {
            if (got && BlankLine(line))
                break;
            if (line.Length > 2 && EndsWithDots(line))
                continue;
            char c = '\0';
            foreach (char ch in line)
            {
                c = ch;
                if (c == '/')
                    break;
                char t = Chartab(c);
                if (t != '\0')
                {
                    got = true;
                    residues.Append(t);
                }

                c = '\0';
            }

            if (c == '/')
                break;
        }

        return new ClustalWSequence(name, residues.ToString());
    }

    // EMBLFileParser::getSecStructure (non-interactive)
    private static ClustalWProfileStructure? ReadEmblStructure(string text, int length)
    {
        var f = new Lines(text);
        string line = "";
        char[] secondary = [], gap = [];
        int kind = 0;   // 0 none, 1 SECST, 2 GMASK
        string structName = "";
        while (true)
        {
            while (!LineType(line, "ID"))
            {
                if (!f.Next(out line))
                    return Build();
            }

            string name = EntryName(line);
            while (f.Next(out line))
            {
                if (LineType(line, "FT"))
                {
                    var words = Regex.Match(Slice(line, 2, MaxLine), @"^\s*(\S+)");
                    string feature = words.Success ? words.Groups[1].Value : "";
                    if (feature is "HELIX" or "STRAND")
                    {
                        kind = 1;
                        secondary = Enumerable.Repeat('.', length).ToArray();
                        do
                        {
                            SwissFeature(Slice(line, 2, MaxLine), secondary, length);
                            f.Next(out line);
                        }
                        while (LineType(line, "FT"));
                        structName = name;
                    }
                }
                else if (LineType(line, "GM"))
                {
                    kind = 2;
                    gap = Enumerable.Repeat('1', length).ToArray();
                    do
                    {
                        SwissMask(Slice(line, 2, MaxLine), gap, length);
                        f.Next(out line);
                    }
                    while (LineType(line, "GM"));
                    structName = name;
                }

                if (LineType(line, "SQ"))
                    break;
                if (kind != 0)
                    break;
            }
        }

        ClustalWProfileStructure? Build()
        {
            if (kind == 0)
                return null;
            return kind == 1 ? new ClustalWProfileStructure(structName, new string(secondary), null) : new ClustalWProfileStructure(structName, null, new string(gap));
        }
    }

    private static void SwissFeature(string line, char[] mask, int length)
    {
        var m = Regex.Match(line, @"^\s*(\S+)\s+([+-]?\d+)\s*([+-]?\d+)", RegexOptions.CultureInvariant);
        if (!m.Success)
            return;
        ApplyFeature(m.Groups[1].Value, ParseInt(m.Groups[2].Value), ParseInt(m.Groups[3].Value), mask, length);
    }

    private static void SwissMask(string line, char[] mask, int length)
    {
        var m = Regex.Match(line, @"^\s*([+-]?\d+)\s*([+-]?\d+)\s*([+-]?\d+)", RegexOptions.CultureInvariant);
        if (!m.Success)
            return;
        int value = ParseInt(m.Groups[1].Value), startPos = ParseInt(m.Groups[2].Value), endPos = ParseInt(m.Groups[3].Value);
        if (value < 1 || value > 9)
            return;
        if (startPos >= length || endPos >= length)
            return;
        for (int i = startPos - 1; i < endPos; i++)
            mask[i] = (char)(value + '0');
    }
}
