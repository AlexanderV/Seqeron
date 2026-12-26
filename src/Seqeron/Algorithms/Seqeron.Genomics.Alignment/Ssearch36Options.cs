using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// The command line of ssearch36 (getopt of doinit.c initenv and f_getopt of initfa.c, B09 WP114g). Options that the port does not take are refused with the reason, never ignored.

/// <summary>The settings of one run, as the options set them.</summary>
internal sealed class Ssearch36Options
{
    public string ProgramName = "ssearch36";
    public string QueryFile = string.Empty;
    public string LibraryFile = string.Empty;

    public int Quiet = 1;                  // stdout is a pipe: quiet = !isatty(1)
    public int NShow = 20, MShow = 50, AShow = -1;
    public bool MShowSet, AShowSet;
    public int MShowMin;
    public int LLen = 60, LLCntx = 30;
    public bool LLCntxSet, LLenSet, ShowAll, LongInfo, LongInfoSet;
    public int NmLen = 6;
    public double ECut = 10.0, ECutR = 1.0, ELow;
    private double _pstECut = 10.0;   // ppst->e_cut: the value -E gave the program's parameter block (-b =n changes only the report's m_msg->e_cut)
    public bool ECutSet, DoRep = true;
    public bool ZBits = true;
    public int TotIdent, BlastIdent, PamXIdSim;
    public int ShowCode;

    /// <summary>tot_show_code: the show codes of every -m option or-ed together (the program builds the alignment code from it, while the list prints the code of the last -m).</summary>
    public int TotShowCode;
    public int TotMarkX;   // tot_markx: every -m ORed
    public int MarkX;
    public bool MarkXSet;
    public bool StdOutput = true;
    public bool NoHist = true;
    public bool Revcomp, ForwardOnly, ExtSq, RnaQuery, DnaQuery, ProteinQuery, UnknownType = true;

    /// <summary>-U was given at some point: <c>nt[T]</c> is 'U' for the rest of the run, also when a later <c>-n</c> makes the query DNA again.</summary>
    public bool RnaLetters;
    public long Sq0Off = 1, Sq1Off = 1;
    public int MaxN;                       // -N
    public int ZFlag = 1;
    public int? ZFlag2;
    public int Shuffles = 500;
    public int Window;                     // -v
    public long? ZdbSize;
    public int N1Low, N1High = 500000000;
    public int GapOpen = 10, GapExtend = 2; // positive
    public bool GapOpenSet, GapExtendSet;
    public int? Match, Mismatch;
    public string? MatrixSpec;
    /// <summary>True when -r was given after the last -s (the program then names the matrix "DNA").</summary>
    public bool RAfterS;
    public string? OutFile;
    public int PamXx = -1, PamXm = -1;
    public bool PamXSet;
    public string? Annot;
    public List<string> MarkXList = [];

    /// <summary>What the option parser prints to stderr (before the run).</summary>
    public System.Text.StringBuilder Warnings { get; } = new();
    public string RawM = string.Empty;
    public string? FormatLibs;

    /// <summary>markx_list: the head is the entry the plain -m options change, -m F entries are appended (pre_parse_markx).</summary>
    public MarkxStr? MarkxList;

    private const string WithArg = "CeFlmNoORTvVwZbdcEfgjKkMPrstWXz";
    private const string Flags = "DHiILqQ3aAJnpSU";

    /// <summary>Parses <paramref name="request"/>.</summary>
    public static Ssearch36Options Parse(Ssearch36Request request)
    {
        var o = new Ssearch36Options();
        var argv = request.Argv;
        if (argv.Count == 0)
            throw new NotSupportedException("An empty command line.");
        o.ProgramName = argv[0];
        var positional = new List<string>();
        int i = 1;
        while (i < argv.Count)
        {
            string a = argv[i++];
            if (a == "--")
            {
                while (i < argv.Count)
                    positional.Add(argv[i++]);
                break;
            }

            if (a.Length < 2 || a[0] != '-')
            {
                positional.Add(a);
                continue;
            }

            for (int k = 1; k < a.Length; k++)
            {
                char c = a[k];
                if (Flags.Contains(c, StringComparison.Ordinal))
                {
                    o.Flag(c);
                    continue;
                }

                if (!WithArg.Contains(c, StringComparison.Ordinal))
                    throw new NotSupportedException($"Option -{c} is not part of the port (the program prints an error and goes on; refused).");
                string arg;
                if (k + 1 < a.Length)
                {
                    arg = a[(k + 1)..];
                }
                else if (i < argv.Count)
                {
                    arg = argv[i++];
                }
                else
                {
                    throw new NotSupportedException($"Option -{c} needs an argument (the program prints an error; refused).");
                }

                o.WithValue(c, arg);
                break;
            }
        }

        if (positional.Count < 2)
            throw new NotSupportedException("The program prompts for the missing query / library names (interactive; refused).");
        o.QueryFile = positional[0];
        o.LibraryFile = positional[1];
        if (positional.Count > 2 && !int.TryParse(positional[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out _))
            throw new NotSupportedException("A third argument that is not a number.");
        if (!o.MarkXSet || (o.MarkX & (Ssearch36Display.MxAType | Ssearch36Display.MxAnnotCoord | Ssearch36Display.MxAnnotMid)) == 0)
            o.MarkX = Ssearch36Markx.Set(o.MarkX, 0, '\0');
        return o;
    }

    private void Flag(char c)
    {
        switch (c)
        {
            case 'q':
                Quiet = 1;
                break;
            case 'Q':
                Quiet = 2;
                break;
            case 'H':
                NoHist = false;
                break;
            case 'i':
                Revcomp = true;
                break;
            case 'L':
                LongInfo = true;
                LongInfoSet = true;
                break;
            case 'a':
                ShowAll = true;
                break;
            case '3':
                ForwardOnly = true;
                break;
            case 'S':
                ExtSq = true;
                break;
            case 'n':
                RnaQuery = false;
                DnaQuery = true;
                ProteinQuery = false;
                UnknownType = false;
                break;
            case 'p':
                RnaQuery = false;
                ProteinQuery = true;
                DnaQuery = false;
                UnknownType = false;
                break;
            case 'U':
                RnaLetters = true;
                RnaQuery = true;
                DnaQuery = false;
                ProteinQuery = false;
                UnknownType = false;
                break;
            case 'D':
            case 'I':
            case 'A':
            case 'J':
                throw new NotSupportedException($"Option -{c} (debugging, interactive or an algorithm switch) is not part of the port (refused).");
        }
    }

    private static int ScanInt(string s)
    {
        // sscanf("%d"): optional blanks, sign, digits; no number leaves the value
        int i = 0;
        while (i < s.Length && char.IsWhiteSpace(s[i]))
            i++;
        int start = i;
        if (i < s.Length && (s[i] == '-' || s[i] == '+'))
            i++;
        int digits = i;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
            i++;
        if (i == digits)
            return 0;
        return int.Parse(s[start..i], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
    }

    private static double ScanDouble(string s)
    {
        int i = 0;
        while (i < s.Length && char.IsWhiteSpace(s[i]))
            i++;
        int start = i;
        if (i < s.Length && (s[i] == '-' || s[i] == '+'))
            i++;
        while (i < s.Length && (char.IsAsciiDigit(s[i]) || s[i] == '.'))
            i++;
        if (i < s.Length && (s[i] == 'e' || s[i] == 'E'))
        {
            int j = i + 1;
            if (j < s.Length && (s[j] == '-' || s[j] == '+'))
                j++;
            int digitsStart = j;
            while (j < s.Length && char.IsAsciiDigit(s[j]))
                j++;
            if (j > digitsStart)
                i = j;
        }

        return double.TryParse(s[start..i], NumberStyles.Float, CultureInfo.InvariantCulture, out double v) ? v : 0.0;
    }

    private void WithValue(char c, string arg)
    {
        switch (c)
        {
            case 'T':
                if (ScanInt(arg) != 1)
                    throw new NotSupportedException("Only one thread (-T 1) is ported: the order of the threaded scan is not reproducible (refused).");
                break;
            case 'C':
                NmLen = Math.Min(ScanInt(arg), 19);
                break;
            case 'F':
                ELow = ScanDouble(arg);
                ECutSet = true;
                break;
            case 'm':
                RawM = arg;
                Ssearch36Markx.PreParse(this, arg);
                MarkXSet = true;
                break;
            case 'N':
                MaxN = ScanInt(arg);
                break;
            case 'o':
            {
                var parts = arg.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                if (parts.Length > 0)
                    Sq0Off = ScanInt(parts[0]);
                if (parts.Length > 1)
                    Sq1Off = ScanInt(parts[1]);
                break;
            }

            case 'O':
                OutFile = arg;
                break;
            case 'v':
                Window = ScanInt(arg);
                break;
            case 'w':
                LLen = Math.Clamp(ScanInt(arg), 10, 200);
                if (!LLCntxSet)
                    LLCntx = LLen / 2;
                LLenSet = true;
                break;
            case 'W':
                LLCntx = ScanInt(arg);
                LLCntxSet = true;
                break;
            case 'Z':
                ZdbSize = ScanInt(arg);
                break;
            case 'b':
                Bshow(arg);
                break;
            case 'd':
                AShow = ScanInt(arg);
                if (MShow > 0 && AShow > MShow)
                    MShow = AShow;
                AShowSet = true;
                break;
            case 'E':
                ParseE(arg);
                break;
            case 'f':
                GapOpen = Math.Abs(ScanInt(arg));
                GapOpenSet = true;
                break;
            case 'g':
                GapExtend = Math.Abs(ScanInt(arg));
                GapExtendSet = true;
                break;
            case 'k':
                Shuffles = ScanInt(arg);
                break;
            case 'M':
            {
                int dash = arg.IndexOf('-', 1 <= arg.Length ? Math.Min(1, arg.Length) : 0);
                int lo, hi;
                if (arg.StartsWith('-'))
                {
                    lo = 0;
                    hi = -ScanInt(arg);
                }
                else
                {
                    lo = ScanInt(arg);
                    hi = dash >= 0 ? ScanInt(arg[(dash + 1)..]) : 0;
                }

                if (hi == 0)
                    hi = 500000000;
                if (lo > hi)
                    throw new NotSupportedException("-M low above high: the program prints an error and resets the range (refused).");
                N1Low = lo;
                N1High = hi;
                break;
            }

            case 'r':
            {
                int slash = arg.IndexOf('/', StringComparison.Ordinal);
                Match = ScanInt(arg);
                Mismatch = slash >= 0 ? ScanInt(arg[(slash + 1)..]) : 0;
                RAfterS = true;
                break;
            }

            case 's':
                MatrixSpec = arg;
                RAfterS = false;
                break;
            case 'X':
                ParseExt(arg);
                break;
            case 'z':
            {
                int sep = arg.IndexOfAny([' ', ',']);
                if (sep >= 0)
                {
                    ZFlag = ScanInt(arg);
                    int z2 = ScanInt(arg[(sep + 1)..]);
                    ZFlag2 = z2 < 1 || z2 > 6 ? 2 : z2;
                }
                else
                {
                    ZFlag = ScanInt(arg);
                    ZFlag2 = ZFlag % 10;
                }

                break;
            }

            default:
                throw new NotSupportedException($"Option -{c} is not part of the port (refused).");
        }
    }

    private void Bshow(string arg)
    {
        if (arg.Length > 0 && arg[0] == '$')
        {
            MShow = -1;
            ECut = 10000000.0;
            return;
        }

        if (arg.Length > 0 && arg[0] == '=')
        {
            ECut = 10000000.0;
            ECutSet = true;
            MShowMin = 1;
            MShow = ScanInt(arg[1..]);
        }
        else if (arg.Length > 0 && arg[0] == '>')
        {
            MShowMin = 2;
            MShow = ScanInt(arg[1..]);
        }
        else
        {
            MShow = ScanInt(arg);
            MShowMin = 0;
        }

        MShowSet = true;
    }

    private void ParseE(string arg)
    {
        double cut, rep;
        if (arg.Contains(' ', StringComparison.Ordinal))
        {
            int sp = arg.IndexOf(' ', StringComparison.Ordinal);
            cut = ScanDouble(arg);
            rep = ScanDouble(arg[(sp + 1)..]);
            if (rep <= 0.0)
            {
                DoRep = false;
                ECutR = 1e-100;
                rep = -2.0;
            }
            else
            {
                DoRep = true;
            }
        }
        else
        {
            cut = ScanDouble(arg);
            rep = 10.0;
            DoRep = true;
        }

        if (!ECutSet && cut > 0.0)
            _pstECut = ECut = cut;
        ECutSet = true;
        if (rep > 0.0)
            ECutR = rep >= 1.0 ? _pstECut / rep : rep;
    }

    private void ParseExt(string arg)
    {
        if (arg.Length == 0)
            return;
        char c = arg[0];
        string the = arg[1..];
        switch (c)
        {
            case 'B':
                BlastIdent = 1;
                break;
            case 'b':
                ZBits = false;
                break;
            case 'I':
                TotIdent = 1;
                break;
            case 'N':
            case 'X':
                PamXIdSim = 0;
                if (the.Length > 0 && (the[0] == 'S' || the[0] == '+'))
                    PamXIdSim = 1;
                else if (the.Length > 0 && (the[0] == 'D' || the[0] == '-'))
                    PamXIdSim = -1;
                break;
            case 'g':
                throw new NotSupportedException("-Xg (keep gi| numbers) is not part of the port (refused).");
            case 'x':
            {
                int sep = the.IndexOfAny([' ', ',']);
                PamXx = ScanInt(the);
                PamXm = sep >= 0 ? ScanInt(the[(sep + 1)..]) : PamXx;
                PamXSet = true;
                break;
            }

            case 'M':
            case 'a':
            case '1':
            case 'o':
            case 'y':
                throw new NotSupportedException($"-X{c} is not part of the port (refused).");
            default:
                break;
        }
    }
}

/// <summary>struct markx_str: the output format of one -m option (the values copied into the run's settings) and the file it goes to.</summary>
internal sealed class MarkxStr
{
    public int MarkX;
    public bool NoHist;
    public int AShow;
    public int ShowCode;
    public bool LongInfo;
    public int LLen, LLCntx;
    public bool LLCntxSet;
    public bool StdOutput;
    public string? OutFile;
    public MarkxStr? Next;

    /// <summary>m_msp_to_markx.</summary>
    public void CopyFrom(Ssearch36Options o)
    {
        MarkX = o.MarkX;
        NoHist = o.NoHist;
        AShow = o.AShow;
        ShowCode = o.ShowCode;
        LongInfo = o.LongInfo;
        LLen = o.LLen;
        LLCntx = o.LLCntx;
        LLCntxSet = o.LLCntxSet;
        StdOutput = o.StdOutput;
    }

    /// <summary>markx_to_m_msp.</summary>
    public void CopyTo(Ssearch36Options o)
    {
        o.MarkX = MarkX;
        o.NoHist = NoHist;
        o.AShow = AShow;
        o.ShowCode = ShowCode;
        o.LongInfo = LongInfo;
        o.LLen = LLen;
        o.LLCntx = LLCntx;
        o.LLCntxSet = LLCntxSet;
        o.StdOutput = StdOutput;
    }
}

/// <summary>The output formats of -m (pre_parse_markx, parse_markx, set_markx of doinit.c).</summary>
internal static class Ssearch36Markx
{
    /// <summary>set_markx.</summary>
    public static int Set(int markx, int val, char c)
    {
        if (val < 3)
        {
            if (c == 'M')
            {
                markx |= Ssearch36Display.MxAnnotMid;
                markx &= ~Ssearch36Display.MxAnnotCoord;
            }
            else if (c == 'B')
            {
                markx |= Ssearch36Display.MxAnnotCoord;
                markx |= Ssearch36Display.MxAnnotMid;
            }
            else
            {
                markx |= Ssearch36Display.MxAnnotCoord;
            }

            if (c == 'H')
                markx |= Ssearch36Display.MxHtml;
            return markx | (Ssearch36Display.MxAType & val);
        }

        if (val == 3)
            return markx | (Ssearch36Display.MxAType + Ssearch36Display.MxASep);
        if (val == 4)
            return markx | (Ssearch36Display.MxAType + Ssearch36Display.MxAMap);
        if (val == 5)
            return markx | Ssearch36Display.MxAMap;
        if (val == 6 || c == 'H')
        {
            markx |= Ssearch36Display.MxHtml;
            if (c == 'M')
            {
                markx |= Ssearch36Display.MxAnnotMid;
                markx &= ~Ssearch36Display.MxAnnotCoord;
            }
            else if (c == 'B')
            {
                markx |= Ssearch36Display.MxAnnotCoord;
                markx |= Ssearch36Display.MxAnnotMid;
            }
            else
            {
                markx |= Ssearch36Display.MxAnnotCoord;
            }

            return markx;
        }

        if (val == 8)
            return markx | (Ssearch36Display.MxM9Summ + Ssearch36Display.MxM8Out);
        if (val == 9)
            return markx | Ssearch36Display.MxM9Summ;
        if (val == 10)
            return markx | Ssearch36Display.MxM10Form;
        if (val == 11)
            return markx | Ssearch36Display.MxM11Out;
        return markx;
    }

    /// <summary>pre_parse_markx (doinit.c): the comma separated formats of one -m option; <c>-m F&lt;format&gt; &lt;file&gt;</c> adds an output file with its own format, a plain -m changes the head of markx_list and the settings of the run.</summary>
    public static void PreParse(Ssearch36Options o, string arg)
    {
        bool isFile = arg.StartsWith('F');
        MarkxStr tmp;
        if (!isFile && o.MarkxList is not null)
        {
            tmp = o.MarkxList;
        }
        else
        {
            // "initialize markx to m_msg defaults": a new entry starts from these values (a plain -m overwrites them with the run's settings straight away)
            tmp = new MarkxStr
            {
                NoHist = true,
                AShow = o.AShowSet ? o.AShow : -1,
                ShowCode = 0,
                LongInfo = o.LongInfoSet,
                StdOutput = true,
            };
            if (o.LLenSet)
            {
                tmp.LLen = o.LLen;
                tmp.LLCntx = o.LLCntx;
                tmp.LLCntxSet = o.LLCntxSet;
            }
            else
            {
                tmp.LLen = 60;
                if (o.LLCntxSet)
                {
                    tmp.LLCntx = o.LLCntx;
                    tmp.LLCntxSet = true;
                }
                else
                {
                    tmp.LLCntx = 30;
                    tmp.LLCntxSet = false;
                }
            }
        }

        string list = arg;
        if (isFile)
        {
            int sp = arg.IndexOf(' ', 1);
            if (sp < 0)
                sp = arg.IndexOf('=', 1);
            if (sp < 0)
            {
                // the early return of pre_parse_markx: nothing of the option is kept
                o.Warnings.Append("*** Warning [doinit.c:803] -m F missing file name: ").Append(arg).Append('\n');
                return;
            }

            tmp.OutFile = arg[(sp + 1)..];
            list = arg[1..sp];
        }
        else
        {
            tmp.CopyFrom(o);
        }

        int at = 0;
        while (true)
        {
            int comma = list.IndexOf(',', at);
            if (comma < 0)
                break;
            Parse(tmp, list[at..comma]);
            at = comma + 1;
        }

        if (at < list.Length)
            Parse(tmp, list[at..]);

        if (o.MarkxList is not null)
        {
            if (isFile)
            {
                var last = o.MarkxList;
                for (var cur = o.MarkxList.Next; cur is not null; cur = cur.Next)
                    last = cur;
                last.Next = tmp;
            }
            else if (!ReferenceEquals(tmp, o.MarkxList))
            {
                tmp.Next = o.MarkxList;
                o.MarkxList = tmp;
            }
        }
        else
        {
            o.MarkxList = tmp;
        }

        o.TotMarkX |= tmp.MarkX;
        o.TotShowCode |= tmp.ShowCode;
        if (!isFile)
            tmp.CopyTo(o);
    }

    // sscanf("%d%c%c%s"): the number, two characters and the rest
    private static (int Val, char C1, char C2, string Tail) Scan(string s)
    {
        int i = 0;
        while (i < s.Length && char.IsWhiteSpace(s[i]))
            i++;
        int start = i;
        if (i < s.Length && (s[i] == '-' || s[i] == '+'))
            i++;
        int d = i;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
            i++;
        if (i == d)
            return (0, '\0', '\0', string.Empty);
        int val = int.Parse(s[start..i], System.Globalization.CultureInfo.InvariantCulture);
        char c1 = i < s.Length ? s[i++] : '\0';
        char c2 = i < s.Length ? s[i++] : '\0';
        string rest = i < s.Length ? s[i..].Split(' ', '\t', '\n')[0] : string.Empty;
        return (val, c1, c2, rest);
    }

    private static void Parse(MarkxStr o, string arg)
    {
        int itmp;
        char ctmp = '\0', ctmp2 = '\0';
        string stmp = string.Empty;
        if (arg.Length > 0 && arg[0] == 'B')
        {
            o.MarkX = Ssearch36Display.MxMBlast;
            o.LLCntx = 0;
            o.LLCntxSet = true;
            o.LongInfo = true;
            o.AShow = -1;
            if (arg.Length > 1 && arg[1] == 'B')
            {
                o.MarkX += Ssearch36Display.MxMBlast2;
                o.NoHist = true;
                o.LLen = 65;
                o.StdOutput = false;
                return;
            }

            if (arg.Length > 1 && arg[1] == '8')
                (itmp, ctmp, ctmp2, _) = Scan(arg);
            else
                return;
        }
        else if (arg.Length > 0 && arg[0] == 'A')
        {
            o.MarkX += Ssearch36Display.MxResAlignScore;
            o.LLCntx = 0;
            o.LLCntxSet = true;
            return;
        }
        else
        {
            (itmp, ctmp, ctmp2, stmp) = Scan(arg);
            if (arg.Length >= 20)
                stmp = string.Empty;   // sizeof(stmp) = 20: a longer option is scanned without the %s tail
        }

        if (itmp == 9)
        {
            if (ctmp == 'c')
                o.ShowCode = Ssearch36Display.ShowCodeAlign;
            else if (ctmp == 'd')
                o.ShowCode = Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeExt;
            else if (ctmp == 'C')
                o.ShowCode = Ssearch36Display.ShowCodeCigar;
            else if (ctmp == 'D')
                o.ShowCode = Ssearch36Display.ShowCodeCigar + Ssearch36Display.ShowCodeExt;
            else if (ctmp == 'B')
                o.ShowCode = Ssearch36Display.ShowCodeBtop;
            else if (ctmp == 'i')
                o.ShowCode = Ssearch36Display.ShowCodeId;
            else if (ctmp == 'I')
                o.ShowCode = Ssearch36Display.ShowCodeIdd;
        }

        if (itmp > 6 && itmp != 11 && itmp != 10 && itmp != 9 && itmp != 8)
            itmp = 0;
        o.MarkX = Set(o.MarkX, itmp, ctmp);
        if (itmp == 11)
            o.StdOutput = false;
        if (itmp == 8)
        {
            o.StdOutput = false;
            o.AShow = 0;
            if (ctmp == 'C')
                o.MarkX += Ssearch36Display.MxM8Comment;
            if (ctmp2 == 'c')
                o.ShowCode = Ssearch36Display.ShowCodeAlign;
            else if (ctmp2 == 'd')
                o.ShowCode = Ssearch36Display.ShowCodeAlign + Ssearch36Display.ShowCodeExt;
            else if (ctmp2 == 'C')
                o.ShowCode = Ssearch36Display.ShowCodeCigar;
            else if (ctmp2 == 'D')
                o.ShowCode = Ssearch36Display.ShowCodeCigar + Ssearch36Display.ShowCodeExt;
            else if (ctmp2 == 'B')
                o.ShowCode = Ssearch36Display.ShowCodeBtop;
            if (stmp.Contains('L'))
            {
                o.MarkX |= Ssearch36Display.MxM8BtabLen;
                o.ShowCode |= 64;
            }
            else if (stmp.Contains('l'))
            {
                o.MarkX |= Ssearch36Display.MxM8BtabLen;
            }

            if (stmp.Contains('s'))
                o.MarkX |= Ssearch36Display.MxM8BtabSim;
            if (stmp.Contains('r'))
                o.MarkX |= Ssearch36Display.MxM8BtabRaw;
            if (stmp.Contains('d'))
                o.ShowCode |= 64;
        }
    }
}
