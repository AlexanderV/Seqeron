using System.Text;

namespace Seqeron.Genomics.Alignment;

// The library readers of ssearch36 other than FASTA (nmgetlib.c lgetlib / pgetlib / egetlib / igetlib / vgetlib / gcg_getlib / qgetlib and their ranlib twins; B09 WP114n): GenBank (type 1), PIR/NBRF
// (2), EMBL/Swiss-Prot (3), Intelligenetics (4), VMS PIR (5), GCG (6), FASTQ (7). The readers work on the program's own line buffer (<c>lline</c>, MAX_STR bytes; a line is what fgets(size) returns and the
// bytes behind its terminating NUL stay as an earlier line left them) because a few readers look behind the end of a short line. A reader returns the entries as the program reads them: the residue
// characters of the sequence lines (the program maps every character through its alphabet table; the characters of the alphabet are kept here, the blanks, digits and punctuation it skips are dropped, a
// CR / LF ends the line, a NUL ends the sequence) and the position of the entry (the program's lpos), from which the ranlib twin of the reader makes the title that the program shows.

/// <summary>A file as the program's stdio reads it.</summary>
internal sealed class CFile
{
    private readonly byte[] _data;

    public CFile(string text)
    {
        _data = Encoding.Latin1.GetBytes(text);
    }

    public int Position { get; set; }

    /// <summary>fgets(buf, size, f): copies at most size - 1 bytes up to and including a LF and terminates them with a NUL (bytes behind it are not touched). False at end of file.</summary>
    public bool FGets(byte[] buf, int size)
    {
        if (Position >= _data.Length)
            return false;
        int n = 0;
        while (n < size - 1 && Position < _data.Length)
        {
            byte b = _data[Position++];
            buf[n++] = b;
            if (b == (byte)'\n')
                break;
        }

        buf[n] = 0;
        return true;
    }

    public int Read(byte[] buf, int offset, int count)
    {
        int n = Math.Min(count, _data.Length - Position);
        Array.Copy(_data, Position, buf, offset, n);
        Position += n;
        return n;
    }
}

/// <summary>Helpers for the C string idioms of the readers.</summary>
internal static class CStr
{
    public static string Get(byte[] buf, int offset = 0)
    {
        int end = offset;
        while (end < buf.Length && buf[end] != 0)
            end++;
        return offset >= buf.Length ? string.Empty : Encoding.Latin1.GetString(buf, offset, end - offset);
    }

    public static bool StartsWith(byte[] buf, string prefix)
    {
        for (int i = 0; i < prefix.Length; i++)
        {
            if (buf[i] != prefix[i])
                return false;
        }

        return true;
    }

    public static string Cut(string s, int max) => s.Length > max ? s[..max] : s;

    /// <summary>strncpy(dest, src, n); dest[n-1] = 0 (SAFE_STRNCPY).</summary>
    public static string Copy(string src, int n) => Cut(src, n - 1);

    /// <summary>SAFE_STRNCAT(dest, cat, n): strncat(dest, cat, n - strlen(dest) - 1).</summary>
    public static string Cat(string dest, string cat, int n)
    {
        int room = n - dest.Length - 1;
        if (room <= 0)
            return dest;
        return dest + (cat.Length > room ? cat[..room] : cat);
    }

    public static string CutAt(string s, params char[] chars)
    {
        int i = s.IndexOfAny(chars);
        return i >= 0 ? s[..i] : s;
    }

    public static string Tail(string s, int from) => from >= s.Length ? string.Empty : s[from..];
}

/// <summary>One entry of a library file: the residues the program reads and the position the title is read from.</summary>
internal sealed record Ssearch36FormatEntry(string Residues, int Position, string ScanTitle);

internal sealed class Ssearch36FormatReader
{
    public const int MaxStr = 512;

    private readonly CFile _f;
    private readonly byte[] _lline = new byte[MaxStr];
    private readonly StringBuilder _res = new();
    private int _lpos;
    private string _scanTitle = string.Empty;
    private int _nLibstr = MaxStr;
    private bool _dna;

    private Ssearch36FormatReader(string text, int position)
    {
        _f = new CFile(text) { Position = position };
    }

    /// <summary>The program stops making progress (an fgets loop that never meets its line at the end of the file): the real program does not end.</summary>
    internal sealed class DoesNotEndException(string message) : NotSupportedException(message);

    private bool Next() => _f.FGets(_lline, MaxStr);

    private bool LineStarts(string p) => CStr.StartsWith(_lline, p);

    private bool IsResidue(int c) => (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c == '*' && !_dna);

    // appends the residues of the buffer from offset on (the unrolled loops of the readers): a residue is kept, a skipped character is dropped, a LF / CR ends the line, a NUL ends the line and the sequence
    // The loop of the readers over the character table of the library: a letter is a residue; LF / CR end the line (EL); NUL is the end of the sequence (ES) for a protein table and only the end of the line (EL)
    // for the nucleotide table, whose '*', ';' and '>' are ES; a reader that tests ES (endsOnEs) stops the sequence there, the others go on with the next line.
    private bool Scan(byte[] buf, int offset, bool endsOnEs = true)
    {
        for (int i = offset; i < buf.Length; i++)
        {
            byte b = buf[i];
            if (b == 0)
                return !_dna && endsOnEs;
            if (b == '\n' || b == '\r')
                return false;
            if (_dna && (b == '*' || b == ';' || b == '>'))
                return endsOnEs;
            if (IsResidue(b))
                _res.Append((char)b);
        }

        return false;
    }

    /// <summary>Reads the whole library as the program does (the first line is read when the library is opened).</summary>
    public static List<Ssearch36FormatEntry> Read(string text, int type, int nLibstr = MaxStr, bool dna = false)
    {
        var r = new Ssearch36FormatReader(text, 0) { _nLibstr = nLibstr, _dna = dna };
        r._lpos = 0;
        if (!r.Next())
            throw new NotSupportedException("The library file is empty: the program cannot open it (it stops).");
        var entries = new List<Ssearch36FormatEntry>();
        while (true)
        {
            int pos = r.ReadEntry(type, out bool got);
            if (!got)
                break;
            entries.Add(new Ssearch36FormatEntry(r._res.ToString(), pos, r._scanTitle));
            r._res.Clear();
        }

        return entries;
    }

    /// <summary>The ranlib twin of the reader: the title of the entry at the position.</summary>
    public static string Title(string text, int type, int position)
    {
        var r = new Ssearch36FormatReader(text, position);
        return type switch
        {
            1 => r.LRanlib(),
            2 => r.PRanlib(),
            3 => r.ERanlib(),
            4 => IRanlib(),
            5 => r.VRanlib(),
            6 => r.GcgRanlib(),
            7 => r.QRanlib(),
            _ => throw new NotSupportedException($"Library type {type} is not a text format of the program that is ported."),
        };
    }

    private int ReadEntry(int type, out bool got)
    {
        int pos = 0;
        got = type switch
        {
            1 => GenBank(out pos),
            2 => Pir(out pos),
            3 => Embl(out pos),
            4 => Ig(out pos),
            5 => VmsPir(out pos),
            6 => Gcg(out pos),
            7 => Fastq(out pos),
            _ => throw new NotSupportedException($"Library type {type} is not a text format of the program that is ported."),
        };
        return pos;
    }

    private bool FindLine(Func<bool> matches)
    {
        while (!matches())
        {
            _lpos = _f.Position;
            if (!Next())
                return false;
        }

        return true;
    }

    // ---- GenBank -------------------------------------------------------------------------------------------------------------------------------------------------------

    private bool GenBank(out int pos)
    {
        pos = 0;
        if (!FindLine(() => LineStarts("LOCUS")))
            return false;
        pos = _lpos;
        if (_nLibstr <= 21)
        {
            // the scan of a library (libstr of MAX_UID = 20 bytes) keeps 12 characters of the LOCUS line and does not read the annotation
            _scanTitle = CStr.Cut(CStr.Get(_lline, 12), 12);
        }
        else
        {
            _scanTitle = LGetAnn();
            Next();
        }

        while (!LineStarts("ORIGIN"))
        {
            if (!Next())
                return false;
        }

        _lline[0] = 0;
        while (Next())
        {
            if (_lline[0] == '/')
            {
                _lpos = _f.Position;
                Next();
                return true;
            }

            Scan(_lline, 10, endsOnEs: false);
        }

        return true;
    }

    private string DescLine()
    {
        var buf = new byte[120];
        if (!_f.FGets(buf, 120))
            throw new DoesNotEndException("A GenBank entry lacks a DEFINITION / ACCESSION / VERSION line: the program reads to the end of the file and loops for ever.");
        return CStr.Get(buf);
    }

    // lget_ann: the FASTA-style title the program builds from the header lines of a GenBank entry; the LOCUS line is in the buffer
    private string LGetAnn()
    {
        const int nLibstr = MaxStr;
        string locus = CStr.Copy(CStr.Get(_lline, 12), 120);
        int sp = locus.IndexOf(' ', StringComparison.Ordinal);
        if (sp >= 0)
            locus = locus[..(sp + 1)];

        string desc = DescLine();
        while (!desc.StartsWith("DEFINITION", StringComparison.Ordinal))
            desc = DescLine();
        string descText = CStr.CutAt(CStr.Tail(desc, 12), '\n');
        string descFrom11 = desc.Length > 12 ? CStr.Tail(desc, 11)[..1] + descText : CStr.Tail(desc, 11);

        string acc = DescLine();
        while (!acc.StartsWith("ACCESSION", StringComparison.Ordinal))
        {
            acc = DescLine();
            if (acc.StartsWith("ORIGIN", StringComparison.Ordinal))
                break;
        }

        string accText = CStr.CutAt(CStr.CutAt(CStr.Tail(acc, 12), '\n'), ' ');

        string ver = DescLine();
        while (!ver.StartsWith("VERSION", StringComparison.Ordinal))
        {
            ver = DescLine();
            if (ver.StartsWith("ORIGIN", StringComparison.Ordinal))
                break;
        }

        string verText = CStr.CutAt(CStr.Tail(ver, 12), '\n');
        string? gid = null;
        int colon = verText.IndexOf(':', StringComparison.Ordinal);
        if (colon >= 0)
        {
            int gsp = verText.IndexOf(' ', colon + 1);
            if (gsp >= 0)
                verText = verText[..gsp];
            gid = verText[(colon + 1)..];
        }

        verText = CStr.CutAt(verText, ' ');

        string s = string.Empty;
        if (gid is not null)
        {
            s = CStr.Copy("gi|", nLibstr);
            s = CStr.Cat(s, gid, nLibstr);
            s = CStr.Cat(s, "|gb|", nLibstr);
        }

        if (ver[0] == 'V')
        {
            s = CStr.Cat(s, verText, nLibstr);
            s = CStr.Cat(s, "|", nLibstr);
        }
        else if (acc[0] == 'A')
        {
            s = CStr.Cat(s, accText, nLibstr);
            s = CStr.Cat(s, " ", nLibstr);
        }

        s = CStr.Cat(s, locus, nLibstr);
        s = CStr.Cat(s, descFrom11, nLibstr);
        return CStr.Cut(s, nLibstr - 1);
    }

    private string LRanlib()
    {
        // FSEEK, fgets (the LOCUS line), lget_ann
        Next();
        return LGetAnn();
    }

    // ---- PIR (NBRF, unix) ----------------------------------------------------------------------------------------------------------------------------------------

    private bool Pir(out int pos)
    {
        pos = 0;
        if (!FindLine(() => LineStarts("ENTRY")))
            return false;
        pos = _lpos;
        _scanTitle = CStr.Copy(CStr.Get(_lline, 16), 8);
        while (!(_lline[2] == 'Q' && _lline[0] == 'S' && LineStarts("SEQUENCE")))
        {
            if (!Next())
                return false;
        }

        Next();   // the extra line
        _lline[0] = 0;
        while (Next())
        {
            if (_lline[0] == '/')
            {
                _lpos = _f.Position;
                Next();
                return true;
            }

            if (Scan(_lline, 8))
                return true;
        }

        return true;
    }

    private string PRanlib()
    {
        Next();
        string str = CStr.Copy(CStr.Get(_lline, 16), 8);
        Next();
        while (!LineStarts("TITLE"))
        {
            if (!Next())
                throw new DoesNotEndException("A PIR entry lacks its TITLE line: the program reads to the end of the file and loops for ever.");
        }

        str = CStr.Cat(str, CStr.Get(_lline, 16), MaxStr);
        return CStr.CutAt(str, '\n');
    }

    // ---- EMBL ----------------------------------------------------------------------------------------------------------------------------------------------------------

    private bool Embl(out int pos)
    {
        pos = 0;
        if (!FindLine(() => _lline[0] == 'I' && _lline[1] == 'D'))
            return false;
        pos = _lpos;
        string eid = FirstToken(CStr.Get(_lline, 5));
        _scanTitle = eid.Length > 12 ? eid[..12] : eid.PadRight(12);
        while (!(_lline[0] == 'S' && _lline[1] == 'Q'))
        {
            if (!Next())
                return false;
        }

        while (Next())
        {
            if (_lline[0] == '/')
            {
                _lpos = _f.Position;
                Next();
                return true;
            }

            _lline[70] = 0;
            if (Scan(_lline, 5))
                return true;
        }

        return true;
    }

    private string ERanlib()
    {
        Next();
        string id = FirstToken(CStr.Get(_lline, 5));
        string str = (id.Length > 12 ? id[..12] : id.PadRight(12)) + " ";
        Next();
        while (!(_lline[0] == 'D' && _lline[1] == 'E'))
        {
            if (!Next())
                throw new DoesNotEndException("An EMBL entry lacks its DE line: the program reads to the end of the file and loops for ever.");
        }

        str = CStr.Cat(str, CStr.Get(_lline, 5), MaxStr);
        return CStr.CutAt(str, '\r', '\n');
    }

    private static string FirstToken(string s)
    {
        int i = 0;
        while (i < s.Length && char.IsWhiteSpace(s[i]))
            i++;
        int j = i;
        while (j < s.Length && !char.IsWhiteSpace(s[j]))
            j++;
        return s[i..j];
    }

    // ---- Intelligenetics ----------------------------------------------------------------------------------------------------------------------------------------

    // igetlib: after the comment lines of the first entry the program reads lines into the sequence buffer until a '>' line; at the end of the file it returns an empty sequence again and again (it never
    // returns -1 unless the buffer still holds a comment line): measured, the real program does not end on any IG library that holds a sequence line.
    private bool Ig(out int pos)
    {
        pos = 0;
        while (_lline[0] == ';')
        {
            _lpos = _f.Position;
            if (!Next())
                return false;
        }

        throw new DoesNotEndException("The Intelligenetics reader (library type 4) never returns the end of the library: the program does not end on any such file.");
    }

    private static string IRanlib() => throw new NotSupportedException("The Intelligenetics reader (library type 4) is not reached: the program does not end on such a library.");

    // ---- VMS PIR / NBRF ------------------------------------------------------------------------------------------------------------------------------------------

    private bool VmsPir(out int pos)
    {
        pos = 0;
        while (_lline[0] != '>' && _lline[0] != ';')
        {
            _lpos = _f.Position;
            if (!Next())
                return false;
        }

        pos = _lpos;
        string vid = CStr.Copy(CStr.Get(_lline, 4), 13);
        vid = CStr.CutAt(vid, ' ', '\n');
        Next();   // the title line
        _scanTitle = CStr.Cut(vid + " " + CStr.CutAt(CStr.Cat(string.Empty, CStr.Get(_lline), MaxStr), '\n'), MaxStr - 1);
        _lline[0] = 0;
        var buf = new byte[MaxStr];
        while (_f.FGets(buf, MaxStr))
        {
            if (buf[0] == '>')
            {
                Array.Copy(buf, _lline, MaxStr);
                return true;
            }

            if (buf[0] == ';')
                continue;
            if (Scan(buf, 0))
                return true;
            _lpos = _f.Position;
        }

        return true;
    }

    private string VRanlib()
    {
        Next();
        if (_lline[0] == '>' && (_lline[3] == ';' || _lline[3] == '>'))
        {
            string str = CStr.Copy(CStr.Get(_lline, 4), MaxStr - 1);
            if (_lline[3] == '>')
                str = CStr.CutAt(str, ' ');
            str = CStr.CutAt(str, ':');
            str = CStr.CutAt(str, '\r', '\n');
            Next();
            string line = CStr.Get(_lline);
            int k = 0;
            while (k < line.Length && k < str.Length && line[k] == str[k])
                k++;
            if (k >= str.Length && k < line.Length && line[k] == '\0')
                k++;
            string llp = k < 5 ? line : line[k..];
            llp = llp.Replace('\r', ' ');
            llp = CStr.CutAt(llp, '\n');
            str = CStr.Cat(str, " ", MaxStr);
            return CStr.Cat(str, llp, MaxStr);
        }

        return string.Empty;
    }

    // ---- GCG -----------------------------------------------------------------------------------------------------------------------------------------------------------

    private static readonly int[] GcgBton = [2, 4, 1, 3];

    private bool Gcg(out int pos)
    {
        pos = 0;
        while (_lline[0] != '>' && _lline[0] != ';')
        {
            _lpos = _f.Position;
            if (!Next())
                return false;
        }

        pos = _lpos;
        string[] tok = CStr.Get(_lline, 4).Split([' ', '\t', '\n', '\r'], StringSplitOptions.RemoveEmptyEntries);
        if (tok.Length < 5 || !long.TryParse(tok[4], out long gcgLen))
            throw new NotSupportedException("A GCG header line without the five fields name, date, type, check and length: the program reads uninitialised memory (refused).");
        bool binary = tok[2][0] == '2';
        Next();   // the description line
        _scanTitle = CStr.Cut(tok[0] + " " + CStr.CutAt(CStr.Get(_lline), '\n'), MaxStr - 1);
        long rBlock = gcgLen;
        long blocks = binary ? (rBlock + 3) / 4 : rBlock;
        var data = new byte[blocks];
        int got = _f.Read(data, 0, (int)blocks);
        if (got < blocks)
            throw new NotSupportedException("A GCG sequence shorter than its header says: the program reads the next entry as residues (refused).");
        if (!binary)
        {
            foreach (byte b in data)
            {
                if (!IsResidue(b))
                    throw new NotSupportedException("A GCG sequence with a character outside the alphabet: the program stores its table code in the sequence (refused).");
                _res.Append((char)b);
            }
        }
        else
        {
            var codes = new int[blocks * 4];
            for (long i = blocks - 1, o = blocks * 4; i >= 0; i--)
            {
                int st = data[i];
                codes[--o] = GcgBton[st & 3];
                st >>= 2;
                codes[--o] = GcgBton[st & 3];
                st >>= 2;
                codes[--o] = GcgBton[st & 3];
                st >>= 2;
                codes[--o] = GcgBton[st & 3];
            }

            for (long i = 0; i < gcgLen; i++)
                _res.Append("ACGT"[codes[i] - 1]);
        }

        Next();
        return true;
    }

    private string GcgRanlib()
    {
        Next();
        if (_lline[0] == '>' && (_lline[3] == ';' || _lline[3] == '>'))
        {
            string str = CStr.Copy(CStr.Get(_lline, 4), MaxStr - 1);
            int sp = str.IndexOf(' ', StringComparison.Ordinal);
            if (sp >= 0)
                str = str[..sp];
            else
                str = CStr.CutAt(str, '\r', '\n');
            Next();
            string line = CStr.Get(_lline);
            int k = 0;
            while (k < line.Length && k < str.Length && line[k] == str[k])
                k++;
            string llp = k < 5 ? line : line[k..];
            llp = CStr.CutAt(llp, '\r', '\n');
            str = CStr.Cat(str, " ", MaxStr);
            return CStr.Cat(str, llp, MaxStr);
        }

        return string.Empty;
    }

    // ---- FASTQ ---------------------------------------------------------------------------------------------------------------------------------------------------------

    private bool Fastq(out int pos)
    {
        pos = 0;
        while (_lline[0] != '@')
        {
            _lpos = _f.Position;
            if (!Next())
                return false;
        }

        pos = _lpos;
        _scanTitle = CStr.CutAt(CStr.Copy(CStr.Get(_lline, 1), MaxStr), '\r', '\n');
        _lline[0] = 0;
        var buf = new byte[MaxStr];
        while (_f.FGets(buf, MaxStr))
        {
            if (buf[0] == '+')
            {
                Array.Copy(buf, _lline, MaxStr);
                return true;
            }

            if (Scan(buf, 0))
                return true;
            _lpos = _f.Position;
        }

        return true;
    }

    private string QRanlib()
    {
        Next();
        if (_lline[0] != '@')
            return string.Empty;
        return CStr.CutAt(CStr.Copy(CStr.Get(_lline, 1), MaxStr), '\r', '\n');
    }
}
