#pragma warning disable S3626, S3871, S1643, S2325, IDE0052, IDE0051, IDE0059, S127, S3358, S1066, S4487, S1144, CA1823, CS0414, CA1870, S1125, S3776, S107, S138, S1541, S1854
using Seqeron.Genomics.Infrastructure;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    #region MAFFT 7.505: the script mafft as a program (arguments -> variables -> pipeline -> output)

    /// <summary>
    /// One run of <c>core/mafft.tmpl</c>. The variables have the names and the values of the script (strings where the script echoes them or passes them on as text); the control flow is the script's, in the script's order, so that the
    /// first error message and the exit status are the script's.
    /// </summary>
    internal sealed partial class MafftScriptRun
    {
        private const string Version = "v7.505 (2022/Apr/10)";

        private readonly List<string> _argv;
        private readonly IReadOnlyDictionary<string, string> _files;
        private readonly string? _stdin;
        private readonly StringBuilder _stderr = new();
        private readonly StringBuilder _stdout = new();
        private readonly Dictionary<string, string> _outFiles = new(StringComparer.Ordinal);
        private int _pos;

        /// <summary>Signals <c>exit n</c> of the script.</summary>
        private sealed class ExitException(int code) : Exception
        {
            public int Code { get; } = code;
        }

        private readonly MafftInstallation _installation;

        internal MafftScriptRun(IReadOnlyList<string> argv, IReadOnlyDictionary<string, string> files, string? stdin, MafftInstallation? installation = null)
        {
            _installation = installation ?? MafftInstallation.Debian;
            _argv = argv.Select(MafftProgramIo.ToBytes).ToList();
            var f = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var kv in files)
                f[kv.Key] = MafftProgramIo.ToBytes(kv.Value);
            _files = f;
            _stdin = stdin == null ? null : MafftProgramIo.ToBytes(stdin);
        }

        // ---------------------------------------------------------------- the shell

        private int Remaining => _argv.Count - _pos;
        private string Cur => _pos < _argv.Count ? _argv[_pos] : "";
        private void Shift()
        {
            if (_pos < _argv.Count)
                _pos++;
        }

        private void Err(string s) => _stderr.Append(s);

        /// <summary>A file name in a message of GNU coreutils (<c>quotef</c>, the style "shell-escape"): in quotes when it is empty or a shell would read it otherwise.</summary>
        private static string CoreutilsName(string name)
        {
            bool quote = name.Length == 0 || name[0] is '#' or '~' || name is "{" or "}" || name.AsSpan().IndexOfAny(" !\"$&'()*:;<=>?[\\^`|") >= 0;
            if (!quote)
                return name;
            if (name.Contains('\'', StringComparison.Ordinal) && name.AsSpan().IndexOfAny("\"$\\`") < 0)
                return "\"" + name + "\"";
            return "'" + name.Replace("'", "'\\''", StringComparison.Ordinal) + "'";
        }

        private void Exit(int code) => throw new ExitException(code);

        /// <summary><c>expr STRING : "[0-9]"</c> (the pattern is anchored at the start of the string).</summary>
        private static bool StartsWithDigit(string s) => s.Length > 0 && s[0] >= '0' && s[0] <= '9';

        /// <summary><c>expr STRING : "[0-9\-]"</c>.</summary>
        private static bool StartsWithDigitOrDash(string s) => s.Length > 0 && (char.IsAsciiDigit(s[0]) || s[0] == '-' || s[0] == '\\');

        /// <summary>
        /// <c>expr "$1" - 0</c>: the integer, or null with the message <c>expr: non-integer argument</c> on standard error. The variable of the script is then empty: a test with it prints a message with the line of the script and is false
        /// (<see cref="Gt"/>, <see cref="Lt"/>, <see cref="Eq"/>), and a command line gets no word for it (<see cref="MafftUnsetVariables"/>). Numbers beyond 64 bits are kept at the bound.
        /// </summary>
        private long? ExprInt(string s)
        {
            int i = 0;
            if (s.Length > 0 && s[0] == '-')
                i = 1;
            if (s.Length > i && s.Skip(i).All(char.IsAsciiDigit))
                return long.TryParse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long v) ? v : i == 1 ? long.MinValue : long.MaxValue;
            Err("expr: non-integer argument\n");
            return null;
        }

        /// <summary><c>v=`expr "$1" - 0`</c> followed by <c>if ! expr "$1" : "[0-9]"</c>: the message and <c>exit</c> (status 0) when the argument does not start with a digit.</summary>
        private long? ExprThenDigitCheck(string arg, string message)
        {
            long? v = ExprInt(arg);
            if (!StartsWithDigit(arg))
            {
                Err(message);
                Exit(0);
            }
            return v;
        }

        // ---------------------------------------------------------------- tests of bash with a variable that may be empty

        private void BashTestMessage(int line, string text) => Err(MafftProgram.ProgramPath + ": line " + line.ToString(CultureInfo.InvariantCulture) + ": [: " + text + "\n");

        private bool Compare(long? v, int line, string op, Func<long, bool> test)
        {
            if (v is { } n)
                return test(n);
            BashTestMessage(line, op + ": unary operator expected");
            return false;
        }

        /// <summary><c>[ $v -gt k ]</c> of line <paramref name="line"/> of the script.</summary>
        private bool Gt(long? v, long k, int line) => Compare(v, line, "-gt", n => n > k);

        /// <summary><c>[ $v -lt k ]</c>.</summary>
        private bool Lt(long? v, long k, int line) => Compare(v, line, "-lt", n => n < k);

        /// <summary><c>[ $v -eq k ]</c>.</summary>
        private bool Eq(long? v, long k, int line) => Compare(v, line, "-eq", n => n == k);

        /// <summary>A test with <c>-a</c> / <c>-o</c> that has the empty variable <paramref name="v"/> as a term: <c>too many arguments</c>, false.</summary>
        private bool Missing(long? v, int line)
        {
            if (v != null)
                return false;
            BashTestMessage(line, "too many arguments");
            return true;
        }

        /// <summary>awk <c>0.0 + "str"</c>: the numeric prefix of the string.</summary>
        private static double Num(string s) => MafftGlobals.CAtof(s);

        /// <summary>
        /// <c>awk "BEGIN{print 0.0 + \"$similarityoffset\" + $word}"</c>: the word is part of the text of the awk program, where "inf" is the name of an empty variable, numbers and names that follow each other are joined ("0x1.8" is 0, the
        /// variable x1 and .8: "00.8"), and a constant that does not fit stops awk with an empty output (the variable of the script is then empty, so the word vanishes from the command lines).
        /// </summary>
        private string AwkOffset(string word)
        {
            var signs = AwkSigns.Match(word);
            double sign = signs.Value.Count(x => x == '-') % 2 == 1 ? -1.0 : 1.0;
            string? first = null, tail = "";
            int at = signs.Length;
            while (at < word.Length && AwkToken.Match(word, at) is { Success: true } token)
            {
                string number = token.Groups["number"].Value;
                if (number.Length > 0 && AwkRangeError(number) is { } range)
                {
                    Err("awk: line 1: " + number + " : decimal " + range + "\n");
                    return "";
                }
                if (first == null)
                    first = number.Length > 0 ? number : "0";
                else if (number.Length > 0)
                    tail += MafftScript.AwkPrint(MafftGlobals.CAtof(number));
                at += token.Length;
            }
            if (first == null && word.Trim().Length == 0)
            {
                Err("awk: line 1: syntax error at or near }\n");
                return "";
            }
            // other characters are left to the plain number at the start of the word
            double value = first == null ? Num(word) : sign * MafftGlobals.CAtof(first);
            return MafftScript.AwkPrint(0.0 + Num(_similarityoffset) + value) + tail;
        }

        private static readonly Regex AwkSigns = new(@"\G[ \t]*(?:[+-][ \t]*)*", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));
        private static readonly Regex AwkToken = new(@"\G[ \t]*(?:(?<number>(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)|[A-Za-z_][A-Za-z_0-9]*)", RegexOptions.CultureInvariant, TimeSpan.FromSeconds(1));

        /// <summary>mawk reads a constant with <c>strtod</c> and stops on <c>ERANGE</c>: "overflow" for a number that is too large or denormal, "underflow" for one that becomes zero.</summary>
        private static string? AwkRangeError(string number)
        {
            double v = MafftGlobals.CAtof(number);
            if (double.IsInfinity(v) || double.IsSubnormal(v))
                return "overflow";
            // zero written with a digit that is not zero in front of the exponent
            return v == 0.0 && number.TakeWhile(x => x is not ('e' or 'E')).Any(x => x is >= '1' and <= '9') ? "underflow" : null;
        }

        // ---------------------------------------------------------------- the variables of the script

        private string _outputfile = "";
        private long? _namelength = -1;
        private bool _anysymbol;
        private string _parallelizationstrategy = "BAATARI2";
        private string _kappa = " ";
        private string _sbstmodel = " -b 62 ";
        private string _fmodel = " ";
        private string _nmodel = " ";
        private string _gexp = "0";
        private string _gop = "1.53";
        private string _gopdist = "1.53";
        private string _aof = "0.000";
        private long? _cycle = 2;
        /// <summary>The number of tree builds as it stands when the script decides about <c>-T</c> (<c>--retree 0</c>), before the number of sequences resets it.</summary>
        private long? _retreeUser = 2;
        private long? _iterate = 0;
        private bool _fft = true;
        private string _distance = "ktuples";
        private bool _forcefft;
        private string _memopt = " ";
        private string _weightopt = " ";
        private string _GGOP = "-6.00", _LGOP = "-6.00", _LEXP = "-0.000", _GEXP = "-0.000";
        private string _lgop = "-2.00", _lexp = "-0.100", _laof = "0.100";
        private string _pggop = "-2.00", _pgexp = "-0.10", _pgaof = "0.10";
        private string _rgop = "-1.530", _rgep = "-0.000";
        private string _seqtype = "  ";
        private string _weighti = "2.7", _weightr = "0.0", _weightm = "1.0";
        private bool _rnaalifold, _dafs, _mccaskill, _contrafold;
        private string _progressfile = "/dev/stderr";
        private string _anchorfile = "/dev/null";
        private string _anchoropt = "";
        private long? _maxanchorseparation = 1000;
        private bool _sw;
        private string _algopt = "  ", _algoptit = "  ";
        private bool _pairspecified;
        private string _scorecalcopt = " ";
        private bool _coreout;
        private string _corethr = "0.5", _corewin = "100", _coreext = " ";
        private string _outputformat = "pir";
        private string _f2clext = "-N";
        private string _outorder = "input";
        private string _seed = "x", _seedtable = "x";
        private bool _auto;
        private long? _groupsize = -1, _partsize = 50;
        private string _partdist = "ktuples";
        private string _partorderopt = " -x ";
        private bool _treeout, _nodeout, _distout;
        private string _treeinopt = "  ";
        private bool _treein;
        private string _seedfiles = "/dev/null";
        private string _seedtablefile = "/dev/null";
        private string _pdblist = "/dev/null", _ownlist = "/dev/null";
        private string _scorematrix = "/dev/null";
        private string _treeinfile = "/dev/null";
        private string _codonposfile = "/dev/null", _codonscorefile = "/dev/null";
        private string _rnascoremtx = " ";
        private string _laraparams = "/dev/null";
        private string _treealg = " -X 0.1 ";
        private string _sueff = "1.0";
        private string _maxambiguous = "1.0";
        private bool _dofilter;
        private string _scoreoutarg = " ";
        private long? _numthreads = 0, _numthreadsit = -1, _numthreadstb = -1;
        private long? _randomseed = 0;
        private string _addfile = "/dev/null";
        private string _addarg0 = " ", _addarg = " ", _addsinglearg = " ", _add2ndhalfarg = " ";
        private string _mapoutfile = "/dev/null";
        private int _fragment;
        private string _legacygapopt = " ";
        private string _mergetable = "/dev/null";
        private string _outnum = " ";
        private long? _lastE = 5000, _lastM = 3;
        private string _lastSubopt = " ", _lastOnce = " ";
        private int _adjustdirection;
        private int _tuplesize = 6;
        private string _termgapopt = " -O ";
        private string _similarityoffset = "0.0";
        private string _unalignlevel = "0.0";
        private bool _unalignspecified;
        private string _spfactor = "100.0";
        private bool _shiftpenaltyspecified, _opdistspecified, _allowshift;
        private bool _newdash;
        private string _dashserver = MafftDashClient.DefaultUrl;
        private bool _originalseqonly;
        private bool _exclude_ho;
        private string _fixthreshold = "0.0";
        private string _bunkatsuopt = " ";
        /// <summary><c>$npickup</c>: the text of the argument of <c>--sparsepickup</c> as it is.</summary>
        private string _npickup = "0";
        private string _minimumweight = "0.00001";
        private string _usenaivepairscore = " ";
        private bool _oldgenafparam;
        private bool _sprigorous;
        private string _treeext = "none";
        private string _focusarg = " ";
        private string _lhlimit = " ";
        private string _oneiterationopt = "";
        private bool _mpi;
        private bool _debug;
        private int _er;
        private int _nadd;
        private string _infilename = "";

        /// <summary>The options whose binaries are not ported yet (the first one is named in the refusal).</summary>
        private readonly List<string> _portNeeded = new();

        private void NeedPort(string what)
        {
            if (!_portNeeded.Contains(what))
                _portNeeded.Add(what);
        }

        // ---------------------------------------------------------------- the run

        internal MafftProgramResult Execute()
        {
            int rc;
            try
            {
                rc = Script();
            }
            catch (ExitException e)
            {
                rc = e.Code;
            }
            var files = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var kv in _outFiles)
                files[kv.Key] = MafftProgramIo.FromBytes(kv.Value);
            return new MafftProgramResult(rc, MafftProgramIo.FromBytes(_stdout.ToString()), MafftProgramIo.FromBytes(_stderr.ToString()), files);
        }

        /// <summary>Progress text (<c>1&gt;&gt;"$progressfile"</c>): standard error, nothing with <c>--quiet</c>, a file with <c>--progress</c>.</summary>
        private void Prog(string s)
        {
            if (_progressfile == "/dev/stderr")
                _stderr.Append(s);
            else if (_progressfile == "/dev/null")
                return;
            else
                _outFiles[_progressfile] = (_outFiles.TryGetValue(_progressfile, out var cur) ? cur : "") + s;
        }

        private int Script()
        {
            if (Remaining == 0)
                throw new NotSupportedException("mafft without arguments starts an interactive wizard that reads the terminal.");
            if (Cur == "--man")
                throw new NotSupportedException("--man shows the manual page of the installation (man mafft.1).");
            if (Cur == "--version")
            {
                Err(Version + "\n");
                return 0;
            }
            if (Cur is "--help" or "--info")
            {
                Shift();
                _er = 1;
            }
            ParseOptions();
            // the temporary directory (mktemp) is not modelled
            string infile = "";
            string addfileText = "";
            if (Remaining == 1)
            {
                string input = Cur;
                if (Readable(input) || input == "-")
                {
                    if (!Readable(_addfile))
                    {
                        Err(MafftProgram.ProgramPath + ": Cannot open " + _addfile + ".\n\n");
                        return 1;
                    }
                    string src = input == "-" ? (_stdin ?? "") : ReadFile(input);
                    infile = MafftProgramIo.CarriageReturnsToNewlines(src) + "\n";
                    addfileText = MafftProgramIo.DropEmptyLines(MafftProgramIo.CarriageReturnsToNewlines(ReadFile(_addfile)));
                    if (_dofilter)
                        addfileText = FilterAmbiguous(addfileText);
                    infile += addfileText;
                    _infilename = input;
                    // mafft.tmpl 1121 - 1130: `cat "$file" | tr | grep > $TMPFILE/...` for each of these files; the shell prints the message of cat for a file that does not exist (the options that check the file earlier stop there)
                    foreach (var f in new[] { _scorematrix, _mergetable, _treeinfile, _codonposfile, _codonscorefile, _seedtablefile, _laraparams, _pdblist, _ownlist, _anchorfile })
                    {
                        if (!Readable(f))
                            Err("cat: " + CoreutilsName(f) + ": No such file or directory\n");
                    }
                    var seedList = _seedfiles.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                    for (int s = 1; s < seedList.Length; s++)
                    {
                        if (!Readable(seedList[s]))
                        {
                            Err(MafftProgram.ProgramPath + ": Cannot open " + seedList[s] + ".\n\n");
                            return 1;
                        }
                    }
                }
                else
                {
                    Err(MafftProgram.ProgramPath + ": Cannot open " + input + ".\n\n");
                    _er = 1;
                }
            }
            else
            {
                _er = 1;
            }
            return Rest(infile, addfileText);
        }

        /// <summary>
        /// <c>filter -m maxambiguous</c> (<c>filter.c</c>) on the <c>--add</c> file: the sequences whose share of letters outside the usual alphabet is above the limit are removed, runs of the unknown letter are shortened to one, the rest is written
        /// on one line (gaps removed). The program writes "maxunusual = " even for an empty file.
        /// </summary>
        private string FilterAmbiguous(string text)
        {
            double maxunusual = MafftGlobals.CAtof(_maxambiguous);
            Prog("maxunusual = " + MafftGlobals.F(maxunusual, 0, 6) + "\n");
            var records = MafftProgramIo.Records(text);
            var seqs = new List<string>();
            foreach (var r in records)
            {
                string raw = r.Raw;
                if (raw.IndexOfAny(new[] { '=', '<', '>' }) >= 0)
                {
                    Prog("\nCharacters '= < >' can be used only in the title lines in the --anysymbol or --text mode.\n\n");
                    Exit(1);
                }
                seqs.Add(string.Concat(raw.Where(ch => ch is not ('\n' or ' ' or '\r'))));
            }
            bool protein = _seqtype == "-P" || (_seqtype != "-D" && !MafftEngine.GuessNucleotide(seqs, new MafftOptions()));
            string usual = protein ? "ARNDCQEGHILKMFPSTWYVarndcqeghilkmfpstwyv-" : "ATGCUatgcu-";
            char unknown = protein ? 'X' : 'n';
            var sb = new StringBuilder();
            int kept = 0;
            for (int i = 0; i < records.Count; i++)
            {
                string t = seqs[i].Replace("-", "", StringComparison.Ordinal);
                int count = 0;
                foreach (char ch in t)
                    if (usual.IndexOf(ch) < 0)
                        count++;
                double frac = t.Length == 0 ? double.NaN : (double)count / t.Length;
                if (!(frac <= maxunusual))
                    continue;
                var o = new StringBuilder();
                bool status = false;
                foreach (char ch in t)
                {
                    if (SequenceCase.ToUpperAscii(ch) != SequenceCase.ToUpperAscii(unknown))
                    {
                        o.Append(ch);
                        status = false;
                    }
                    else if (!status)
                    {
                        o.Append(unknown);
                        status = true;
                    }
                }
                sb.Append('>').Append(records[i].Name).Append('\n').Append(o).Append('\n');
                kept++;
            }
            if (kept < records.Count)
                Prog("\n\nRemoved " + (records.Count - kept).ToString(CultureInfo.InvariantCulture) + " sequence(s) where the frequency of ambiguous " + (protein ? "amino acids" : "bases") + " > " + MafftGlobals.F(maxunusual, 5, 3) + "\n\n\n");
            return sb.ToString();
        }

        private bool Readable(string name) => name == "/dev/null" || _files.ContainsKey(name);

        private string ReadFile(string name) => name == "/dev/null" || !_files.ContainsKey(name) ? "" : _files[name];

        // ---------------------------------------------------------------- the option loop (mafft.tmpl 238 - 1036)

        private void ParseOptions()
        {
            while (Remaining > 1)
            {
                string o = Cur;
                switch (o)
                {
                    case "--auto": _auto = true; break;
                    case "--anysymbol":
                    case "--preservecase": _anysymbol = true; break;
                    case "--clustalout": _outputformat = "clustal"; break;
                    case "--phylipout": _outputformat = "phylip"; break;
                    case "--reorder": _outorder = "aligned"; _partorderopt = " "; break;
                    case "--inputorder": _outorder = "input"; _partorderopt = " -x "; break;
                    case "--unweight": _weightopt = " -u "; break;
                    case "--termgappenalty": _termgapopt = " "; break;
                    case "--alga": _algopt = " "; _algoptit = " "; break;
                    case "--algq":
                        Err("\n--algq is no longer supported!\n\n");
                        Exit(1);
                        break;
                    case "--namelength":
                        Shift();
                        _namelength = ExprThenDigitCheck(Cur, "Specify the length of name in clustal format output!\n");
                        break;
                    case "--groupsize":
                        Shift();
                        _groupsize = ExprThenDigitCheck(Cur, "Specify groupsize!\n");
                        break;
                    case "--partsize":
                        Shift();
                        _partsize = ExprThenDigitCheck(Cur, "Specify partsize!\n");
                        break;
                    case "--parttree": _distance = "parttree"; _partdist = "ktuples"; break;
                    case "--dpparttree": _distance = "parttree"; _partdist = "localalign"; break;
                    case "--fastaparttree": _distance = "parttree"; _partdist = "fasta"; break;
                    case "--treeout": _treeout = true; break;
                    case "--nodeout": _nodeout = true; _treeout = true; break;
                    case "--distout": _distout = true; break;
                    case "--fastswpair": _distance = "fasta"; _pairspecified = true; _sw = true; break;
                    case "--fastapair": _distance = "fasta"; _pairspecified = true; _sw = false; break;
                    case "--averagelinkage": _treealg = " -X 1.0 "; _sueff = "1.0"; break;
                    case "--minimumlinkage": _treealg = " -X 0.0 "; _sueff = "0.0"; break;
                    case "--mixedlinkage": Shift(); _sueff = Cur; _treealg = " -X " + Cur; break;
                    case "--maxambiguous": Shift(); _maxambiguous = Cur; _dofilter = true; break;
                    case "--codonpos":
                        Shift();
                        _codonposfile = Cur;
                        if (!_files.ContainsKey(_codonposfile))
                        {
                            Err("Cannot open " + _codonposfile + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--codonscore":
                        Shift();
                        _codonscorefile = Cur;
                        if (!_files.ContainsKey(_codonscorefile))
                        {
                            Err("Cannot open " + _codonscorefile + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--noscore": _scorecalcopt = " -Z "; break;
                    case "--6mermultipair": _distance = "ktuplesmulti"; _tuplesize = 6; _pairspecified = true; break;
                    case "--10mermultipair": _distance = "ktuplesmulti"; _tuplesize = 10; _pairspecified = true; break;
                    case "--6merpair": _distance = "ktuples"; _tuplesize = 6; _pairspecified = true; break;
                    case "--10merpair": _distance = "ktuples"; _tuplesize = 10; _pairspecified = true; break;
                    case "--blastpair": _distance = "blast"; _pairspecified = true; break;
                    case "--lastmultipair": _distance = "lastmulti"; _pairspecified = true; break;
                    case "--globalpair": _distance = "global"; _pairspecified = true; break;
                    case "--shortlongpair":
                    case "--longshortpair":
                        _distance = "local"; _usenaivepairscore = "-Z"; _laof = "0.0"; _lexp = "0.0"; _pgaof = "0.0"; _pgexp = "0.0"; _pairspecified = true;
                        break;
                    case "--localpair": _distance = "local"; _pairspecified = true; break;
                    case "--lastpair": _distance = "last"; _pairspecified = true; break;
                    case "--multipair": _distance = "multi"; _pairspecified = true; break;
                    case "--hybridpair": _distance = "hybrid"; _pairspecified = true; break;
                    case "--scarnapair": _distance = "scarna"; _pairspecified = true; break;
                    case "--dafspair": _distance = "dafs"; _pairspecified = true; break;
                    case "--larapair": _distance = "lara"; _pairspecified = true; break;
                    case "--slarapair": _distance = "slara"; _pairspecified = true; break;
                    case "--foldalignpair":
                    case "--foldalignlocalpair": _distance = "foldalignlocal"; _pairspecified = true; break;
                    case "--foldalignglobalpair": _distance = "foldalignglobal"; _pairspecified = true; break;
                    case "--globalgenafpair":
                        _distance = "globalgenaf"; _pairspecified = true;
                        Err("\n--globalgenaf is no longer supported!\n\n");
                        Exit(1);
                        break;
                    case "--localgenafpair":
                    case "--genafpair": _distance = "localgenaf"; _pairspecified = true; break;
                    case "--oldgenafpair": _distance = "localgenaf"; _pairspecified = true; _oldgenafparam = true; break;
                    case "--memsave": _memopt = " -M -B "; break;
                    case "--nomemsave": _memopt = " -N "; break;
                    case "--nuc": _seqtype = "-D"; break;
                    case "--amino": _seqtype = "-P"; break;
                    case "--fft": _fft = true; _forcefft = true; break;
                    case "--nofft": _fft = false; break;
                    case "--quiet": _progressfile = "/dev/null"; break;
                    case "--debug": _debug = true; break;
                    case "--coreext": _coreext = " -c "; break;
                    case "--core": _coreout = true; break;
                    case "--adjustdirection": _adjustdirection = 1; break;
                    case "--adjustdirectionaccurately": _adjustdirection = 2; break;
                    case "--oneiteration": _oneiterationopt = " -r "; break;
                    case "--progress":
                        Shift();
                        _progressfile = Cur;
                        if (!(Cur.StartsWith('/') || (Cur.Length >= 2 && char.IsAsciiLetter(Cur[0]) && Cur[1] == ':')))
                        {
                            Err("Specify a progress file name with the absolute path!\n");
                            Exit(0);
                        }
                        break;
                    case "--out": Shift(); _outputfile = Cur; break;
                    case "--skipanchorsremoterthan":
                        Shift();
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify maximum gap length between anchors.\n");
                            Exit(0);
                        }
                        _maxanchorseparation = ExprInt(Cur);
                        break;
                    case "--anchors":
                        Shift();
                        _anchorfile = Cur;
                        _anchoropt = " -l ";
                        if (!_files.ContainsKey(_anchorfile))
                        {
                            Err("Cannot open " + _anchorfile + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--thread":
                        Shift();
                        if (!StartsWithDigitOrDash(Cur))
                        {
                            Err("Specify the number of threads.  Or, use --thread -1\n");
                            Exit(0);
                        }
                        _numthreads = ExprInt(Cur);
                        break;
                    case "--threadtb":
                        Shift();
                        if (!StartsWithDigitOrDash(Cur))
                        {
                            Err("Check the argument after --threadtb, the number of threads for the progressive step.\n");
                            Exit(0);
                        }
                        _numthreadstb = ExprInt(Cur);
                        break;
                    case "--threadit":
                        Shift();
                        if (!StartsWithDigitOrDash(Cur))
                        {
                            Err("Check the argument after --threadit, the number of threads for the iterative step.\n");
                            Exit(0);
                        }
                        _numthreadsit = ExprInt(Cur);
                        break;
                    case "--last_subopt": _lastSubopt = "-S"; break;
                    case "--last_once": _lastOnce = "-U"; break;
                    case "--last_m": Shift(); _lastM = ExprInt(Cur); break;
                    case "--last_e": Shift(); _lastE = ExprInt(Cur); break;
                    case "--randomseed": Shift(); _randomseed = ExprInt(Cur); break;
                    case "--bestfirst": _parallelizationstrategy = "BESTFIRST"; break;
                    case "--adhoc0": _parallelizationstrategy = "BAATARI0"; break;
                    case "--adhoc1": _parallelizationstrategy = "BAATARI1"; break;
                    case "--adhoc2":
                    case "--simplehillclimbing": _parallelizationstrategy = "BAATARI2"; break;
                    case "--scoreout": _scoreoutarg = "-S -B"; break;
                    case "--outnum": _outnum = "-n"; break;
                    case "--leavegappyregion":
                    case "--legacygappenalty": _legacygapopt = "-L"; break;
                    case "--merge":
                        Shift();
                        _mergetable = Cur;
                        if (!_files.ContainsKey(_mergetable))
                        {
                            Err("Cannot open " + _mergetable + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--addprofile": Shift(); _addarg0 = "-I"; _addfile = Cur; break;
                    case "--add": Shift(); _addarg0 = "-K -I"; _addfile = Cur; break;
                    case "--addfragments": Shift(); _addarg0 = "-K -I"; _addfile = Cur; _fragment = 1; break;
                    case "--addfull": Shift(); _addarg0 = "-K -I"; _addfile = Cur; _fragment = -1; break;
                    case "--addlong": Shift(); _addarg0 = "-K -I"; _addfile = Cur; _fragment = -2; break;
                    case "--addtotop": Shift(); _addarg0 = "-K -I"; _addfile = Cur; _fragment = -3; break;
                    case "--smoothing": _add2ndhalfarg += " -p "; break;
                    case "--keeplength": _add2ndhalfarg += " -Y "; break;
                    case "--compactmapout": _add2ndhalfarg += " -z -Y "; break;
                    case "--compactmapoutfile": Shift(); _add2ndhalfarg += " -z -Y "; _mapoutfile = Cur; break;
                    case "--mapout": _add2ndhalfarg += " -Z -Y "; break;
                    case "--mapoutfile": Shift(); _add2ndhalfarg += " -Z -Y "; _mapoutfile = Cur; break;
                    case "--maxiterate":
                        Shift();
                        _iterate = ExprThenDigitCheck(Cur, "Specify the number of iterations!\n");
                        break;
                    case "--retree":
                        Shift();
                        _cycle = ExprThenDigitCheck(Cur, "Specify the number of tree rebuilding!\n");
                        break;
                    case "--aamatrix":
                        Shift();
                        _f2clext = "-N";
                        _sbstmodel = " -b -1 ";
                        _scorematrix = Cur;
                        if (!_files.ContainsKey(_scorematrix))
                        {
                            Err("Cannot open " + _scorematrix + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--textmatrix":
                        Shift();
                        _f2clext = "-E"; _seqtype = "-P"; _fft = false; _sbstmodel = " -b -2 -a ";
                        _scorematrix = Cur;
                        if (!_files.ContainsKey(_scorematrix))
                        {
                            Err("Cannot open " + _scorematrix + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--text":
                        _f2clext = "-E"; _seqtype = "-P"; _fft = false; _sbstmodel = " -b -2 -a ";
                        break;
                    case "--treein":
                        Shift();
                        _treeinopt = " -U "; _treein = true; _treeinfile = Cur;
                        if (!_files.ContainsKey(_treeinfile))
                        {
                            Err("Cannot open " + _treeinfile + "\n\n");
                            Exit(0);
                        }
                        break;
                    case "--pileup": _treeext = "pileup"; break;
                    case "--randomchain": _treeext = "randomchain"; break;
                    case "--topin":
                        Shift();
                        Err("The --topin option has been disabled.\nThere was a bug in version < 6.530.\nThis bug has not yet been fixed.\n");
                        Exit(1);
                        break;
                    case "--mpi": _mpi = true; break;
                    case "--large":
                    case "--memsavetree": _treeext = "memsavetree"; break;
                    case "--memsavetreex": _treeext = "memsavetreex"; break;
                    case "--stepadd": _treeext = "stepadd"; break;
                    case "--youngestlinkage": _treeext = "youngestlinkage"; break;
                    case "--kappa":
                        Shift();
                        _kappa = " -k " + Cur + " ";
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify kappa value!\n");
                            Exit(0);
                        }
                        break;
                    case "--fmodel": _fmodel = " -a "; break;
                    case "--nwildcard": _nmodel = " -: "; break;
                    case "--nzero": _nmodel = "  "; break;
                    case "--jtt":
                    case "--kimura": Shift(); _f2clext = "-N"; _sbstmodel = " -j " + Cur; break;
                    case "--tm": Shift(); _f2clext = "-N"; _sbstmodel = " -m " + Cur; break;
                    case "--bl":
                        Shift();
                        _f2clext = "-N";
                        _sbstmodel = " -b " + Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("blosum " + Cur + "?\n");
                            Exit(0);
                        }
                        break;
                    case "--weighti":
                        Shift();
                        _weighti = Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify weighti value!\n");
                            Exit(0);
                        }
                        break;
                    case "--weightr":
                        Shift();
                        _weightr = Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify weightr value!\n");
                            Exit(0);
                        }
                        break;
                    case "--weightm":
                        Shift();
                        _weightm = Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify weightm value!\n");
                            Exit(0);
                        }
                        break;
                    case "--rnaalifold": _rnaalifold = true; break;
                    case "--mccaskill": _mccaskill = true; _contrafold = false; _dafs = false; break;
                    case "--contrafold": _mccaskill = false; _contrafold = true; _dafs = false; break;
                    case "--dafs": _mccaskill = false; _contrafold = false; _dafs = true; break;
                    case "--ribosum": _rnascoremtx = " -s "; break;
                    case "--op":
                        Shift();
                        _gop = Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify op!\n");
                            Exit(0);
                        }
                        break;
                    case "--opdist":
                        Shift();
                        _gopdist = Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify opdist!\n");
                            Exit(0);
                        }
                        _opdistspecified = true;
                        break;
                    case "--allowshift": _allowshift = true; break;
                    case "--shiftpenalty":
                        Shift();
                        _spfactor = Cur;
                        if (!StartsWithDigit(Cur))
                        {
                            Err("Specify sf!\n");
                            Exit(0);
                        }
                        _shiftpenaltyspecified = true;
                        break;
                    case "--exp":
                        Shift();
                        _gexp = MafftScript.AwkPrint(-1.0 * Num(Cur));
                        if (!StartsWithDigitOrDash(_gexp))
                        {
                            Err("\nSpecify a number for exp, like --exp 0.1\n'" + Cur + "' cannot be interpreted as a number..\n\n");
                            Exit(0);
                        }
                        break;
                    case "--ep":
                        Shift();
                        _aof = MafftScript.AwkPrint(-1.0 * Num(Cur));
                        if (!StartsWithDigitOrDash(_aof))
                        {
                            Err("\nSpecify a number for ep, like --ep 0.1\n'" + Cur + "' cannot be interpreted as a number..\n\n");
                            Exit(0);
                        }
                        break;
                    case "--rop": Shift(); _rgop = Cur; break;
                    case "--rep": Shift(); _rgep = Cur; break;
                    case "--lop": Shift(); _lgop = Cur; break;
                    case "--LOP": Shift(); _LGOP = Cur; break;
                    case "--lep": Shift(); _laof = Cur; break;
                    case "--lexp": Shift(); _lexp = Cur; break;
                    case "--LEXP": Shift(); _LEXP = Cur; break;
                    case "--GEXP": Shift(); _GEXP = Cur; break;
                    case "--GOP": Shift(); _GGOP = Cur; break;
                    case "--gop": Shift(); _pggop = Cur; break;
                    case "--gep": Shift(); _pgaof = Cur; break;
                    case "--gexp": Shift(); _pgexp = Cur; break;
                    case "--laraparams": Shift(); _laraparams = Cur; break;
                    case "--corethr": Shift(); _corethr = Cur; break;
                    case "--corewin": Shift(); _corewin = Cur; break;
                    case "--strdir": Shift(); break;
                    case "--pdbidlist":
                        Err("--pdbidlist is temporarily unavailable, 2018/Dec.\n\n");
                        Exit(0);
                        break;
                    case "--pdbfilelist":
                        Err("--pdbfilelist is temporarily unavailable, 2018/Dec.\n\n");
                        Exit(0);
                        break;
                    case "--dash":
                        _newdash = true;
                        if (_distance != "local" && _distance != "localgenaf")
                            _distance = "global";
                        if (_iterate == null)
                            BashTestMessage(990, ": integer expression expected"); // if [ "$iterate" -eq 0 ]
                        else if (_iterate == 0)
                            _iterate = 3;
                        break;
                    case "--dashserver": Shift(); _dashserver = Cur; break;
                    case "--originalseqonly": _originalseqonly = true; break;
                    case "--excludehomologs": _exclude_ho = true; break;
                    case "--seedtable": Shift(); _seedtable = "y"; _seedtablefile = Cur; break;
                    case "--seed": Shift(); _seed = "m"; _seedfiles += " " + Cur; break;
                    case "--minimumweight": Shift(); _minimumweight = Cur; break;
                    case "--similaritylevel": Shift(); _similarityoffset = Cur; break;
                    case "--unalignlevel": Shift(); _unalignlevel = Cur; _unalignspecified = true; break;
                    case "--skipiterate": Shift(); _fixthreshold = Cur; break;
                    case "--bunkatsunashi": _bunkatsuopt = " -B "; break;
                    case "--sp": _sprigorous = true; break;
                    case "--focus": _focusarg = " -= "; break;
                    case "--lhlimit": Shift(); _lhlimit = " -q " + Cur + " "; break;
                    case "--sparsepickup": Shift(); _npickup = Cur; break;
                    default:
                        Err("Unknown option:  " + o + "\n");
                        _er = 1;
                        break;
                }
                Shift();
            }
        }
    }

    #endregion
}
