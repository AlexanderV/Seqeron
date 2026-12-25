// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2681, S1121, S1541, S138, S1450, S907, S108, S3376, S3871, S1994, S2325, S3923, S1694
using System.Globalization;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

public sealed partial class EmbossPcre
{
    // The compiler: written from the documented syntax of PCRE 7.9 and checked against the library (libepcre.so.7 of the installed EMBOSS 6.6.0) on the messages and offsets of every refusal.
    // pcre_compile reads the pattern twice: the first pass finds the syntax errors of the whole expression (they win over everything the second pass would find), the second pass the errors that need
    // the names and the numbers of all the groups (references, recursion, conditions, duplicate names), the fixed length of a look-behind, a left recursion; the second pass stops at its first error.
    // `Pass2` keeps the checks of the second pass in the order the library makes them.
    private sealed class Syntax(string pattern)
    {
        // escape codes of pcre_internal.h (a special escape is the negative of its code)
        private const int EscA = 1, EscG = 2, EscK = 3, EscB = 4, Escb = 5, EscD = 6, Escd = 7, EscS = 8, Escs = 9, EscW = 10, Escw = 11, EscC = 14, EscP = 15, Escp = 16, EscR = 17, EscH = 18, Esch = 19,
            EscV = 20, Escv = 21, EscX = 22, EscZ = 23, Escz = 24, EscE = 25, EscQ = 26, Escg = 27, Esck = 28, EscRef = 29;

        [Flags]
        private enum Opt { None = 0, Caseless = 1, Multiline = 2, DotAll = 4, Extended = 8, Ungreedy = 16, Extra = 32, DupNames = 64 }

        private readonly string _p = pattern;
        private int _pos;
        private Opt _o = Opt.None;
        private int _groups;                                                        // cd->bracount
        private int _maxBackref;
        private int _newline;
        private bool _bsrAnyCrlf;
        private int _nameCount;
        private readonly List<GroupNode?> _groupNodes = [null];
        private readonly Dictionary<string, int> _names = new(StringComparer.Ordinal);       // the names defined so far (pass 2) -> group number
        private readonly Dictionary<string, int> _allNames = new(StringComparer.Ordinal);    // every name of the pattern (the lookup of a forward reference)
        private readonly List<Func<(string Message, int Pos)?>> _pass2 = [];
        private readonly List<Func<(string Message, int Pos)?>> _late = [];
        private readonly List<OpenBranch> _open = [];

        // the first and the last required literal character of a match (first_byte / req_byte of pcre_compile: they decide where pcre_dfa_exec starts and whether it searches at all)
        private const int Unset = -2, None = -1, ReqCaseless = 0x100, ReqVary = 0x200;
        private Fr _fr = new();
        private int _reqVary;
        private bool _hadAccept;

        private sealed class Fr
        {
            public int First = Unset, Req = Unset, ZeroFirst = Unset, ZeroReq = Unset;
            public bool GroupSetFirst;
        }

        private static int CaseOptOf(CharNode c) => c.Caseless ? ReqCaseless : 0;

        private int CaseOpt => (_o & Opt.Caseless) != 0 ? ReqCaseless : 0;

        private bool _hasCrLf;

        private void Literal(char c)
        {
            if (c is '\r' or '\n')
                _hasCrLf = true;
            var f = _fr;
            if (f.First == Unset)
            {
                f.ZeroFirst = None;
                f.ZeroReq = f.Req;
                f.First = c | CaseOpt;
            }
            else
            {
                f.ZeroFirst = f.First;
                f.ZeroReq = f.Req;
                f.Req = c | CaseOpt | _reqVary;
            }
        }

        // an item that matches something that is not one fixed character (a dot, a class, \d, ...): no first character if none yet; a zero repeat keeps the values
        private void Varying()
        {
            var f = _fr;
            if (f.First == Unset)
                f.First = None;
            f.ZeroFirst = f.First;
            f.ZeroReq = f.Req;
        }

        private sealed class OpenBranch(int number, List<Node> items)
        {
            public int Number { get; } = number;                                 // the capturing number of the group, 0 for the whole pattern, -1 for any other group
            public List<Node> Items { get; } = items;
        }

        private bool More => _pos < _p.Length;

        private static EmbossPcreException Err(string message, int pos) => new(message, pos);

        private void Later(string message, int pos)
        {
            _pass2.Add(() => (message, pos));
        }

        // ------------------------------------------------------------------------------------------------------------ the whole pattern

        public EmbossPcre Compile()
        {
            int skip = 0;
            int nl = 0;
            while (skip + 1 < _p.Length && _p[skip] == '(' && _p[skip + 1] == '*')
            {
                string rest = _p[(skip + 2)..];
                if (rest.StartsWith("UTF8)", StringComparison.Ordinal))
                    throw Err("this version of PCRE is not compiled with PCRE_UTF8 support", 0);
                if (rest.StartsWith("CR)", StringComparison.Ordinal)) { skip += 5; nl = 1; }
                else if (rest.StartsWith("LF)", StringComparison.Ordinal)) { skip += 5; nl = 5; }
                else if (rest.StartsWith("CRLF)", StringComparison.Ordinal)) { skip += 7; nl = 2; }
                else if (rest.StartsWith("ANY)", StringComparison.Ordinal)) { skip += 6; nl = 3; }
                else if (rest.StartsWith("ANYCRLF)", StringComparison.Ordinal)) { skip += 10; nl = 4; }
                else if (rest.StartsWith("BSR_ANYCRLF)", StringComparison.Ordinal)) { skip += 14; _bsrAnyCrlf = true; }
                else if (rest.StartsWith("BSR_UNICODE)", StringComparison.Ordinal)) { skip += 14; _bsrAnyCrlf = false; }
                else break;
            }

            _newline = nl;
            _pos = skip;
            var branches = ParseBranches(false, false, 0);
            int topFirst = _subFirst, topReq = _hadAccept ? -1 : _subReq;
            Node root = branches.Count == 1 ? BranchNode(branches[0]) : new AltNode([.. branches.Select(BranchNode)]);
            // the second pass: its first error
            foreach (var check in _pass2)
            {
                var e = check();
                if (e is { } err)
                    throw Err(err.Message, err.Pos);
            }

            if (_pos < _p.Length)
                throw Err("unmatched parentheses", _pos);
            foreach (var check in _late)
            {
                var e = check();
                if (e is { } err)
                    throw Err(err.Message, err.Pos);
            }

            if (_maxBackref > _groups)
                throw Err("reference to non-existent subpattern", _pos);
            var re = new EmbossPcre(root, _groupNodes, _newline);
            re.Analyse(topFirst, topReq, _hasCrLf);
            return re;
        }

        private static Node BranchNode(List<Node> items) => items.Count == 1 ? items[0] : new SeqNode(items);

        // the alternatives of a group; stops at ')' or the end of the pattern; Pos is there afterwards
        private List<List<Node>> ParseBranches(bool lookbehind, bool reset, int number)
        {
            var result = new List<List<Node>>();
            int orig = _groups, max = _groups;
            int first = Unset, req = Unset;
            bool firstBranch = true;
            while (true)
            {
                if (reset)
                    _groups = orig;
                var items = new List<Node>();
                _open.Add(new OpenBranch(number, items));
                var fr = ParseBranch(items);
                _open.RemoveAt(_open.Count - 1);
                if (firstBranch)
                {
                    first = fr.First;
                    req = fr.Req;
                    firstBranch = false;
                }
                else
                {
                    int bFirst = fr.First, bReq = fr.Req;
                    if (first >= 0 && first != bFirst)
                    {
                        if (req < 0)
                            req = first;
                        first = None;
                    }

                    if (first < 0 && bFirst >= 0 && bReq < 0)
                        bReq = bFirst;
                    if ((req & ~ReqVary) != (bReq & ~ReqVary))
                        req = None;
                    else
                        req |= bReq;
                }

                max = Math.Max(max, _groups);
                if (lookbehind)
                {
                    int at = _pos;
                    var snapshot = items;
                    _pass2.Add(() =>
                    {
                        int len = Fixed(snapshot);
                        return len >= 0 ? null : (len == -2 ? "\\C not allowed in lookbehind assertion" : "lookbehind assertion is not fixed length", at);
                    });
                }

                result.Add(items);
                if (More && _p[_pos] == '|')
                {
                    _pos++;
                    continue;
                }

                break;
            }

            _groups = max;
            _subFirst = first;
            _subReq = req;
            return result;
        }

        // ------------------------------------------------------------------------------------------------------------ a branch

        private bool IsSpace(char c) => c is ' ' or '\t' or '\n' or '\u000b' or '\u000c' or '\r';

        private static bool IsWordChar(char c) => c < 128 && (char.IsAsciiLetterOrDigit(c) || c == '_');

        private static bool IsLetter(char c) => c < 128 && char.IsAsciiLetter(c);

        private Node Ch(char c) => new CharNode(c, (_o & Opt.Caseless) != 0);

        private int _subFirst, _subReq;

        private Fr ParseBranch(List<Node> items)
        {
            var saved = _fr;
            var fr = _fr = new Fr();
            try
            {
                ParseBranchCore(items);
            }
            finally
            {
                _fr = saved;
            }

            return fr;
        }

        private void ParseBranchCore(List<Node> items)
        {
            Node? previous = null;                                                  // the item a quantifier applies to (null: nothing to repeat)
            bool inQ = false;
            while (More)
            {
                char c = _p[_pos];
                if (inQ)
                {
                    if (c == '\\' && _pos + 1 < _p.Length && _p[_pos + 1] == 'E')
                    {
                        inQ = false;
                        _pos += 2;
                        continue;
                    }

                    items.Add(previous = Ch(c));
                    Literal(c);
                    _pos++;
                    continue;
                }

                if ((_o & Opt.Extended) != 0)
                {
                    if (IsSpace(c))
                    {
                        _pos++;
                        continue;
                    }

                    if (c == '#')
                    {
                        _pos++;
                        while (More)
                        {
                            int nlen = NewlineAt(_pos);
                            if (nlen > 0)
                            {
                                _pos += nlen;
                                break;
                            }

                            _pos++;
                        }

                        continue;
                    }
                }

                switch (c)
                {
                    case '|':
                    case ')':
                        return;
                    case '^':
                        if ((_o & Opt.Multiline) != 0 && _fr.First == Unset)
                            _fr.First = None;
                        items.Add(new AssertNode('^', (_o & Opt.Multiline) != 0));
                        previous = null;
                        _pos++;
                        break;
                    case '$':
                        items.Add(new AssertNode('$', (_o & Opt.Multiline) != 0));
                        previous = null;
                        _pos++;
                        break;
                    case '.':
                        items.Add(previous = new AnyNode((_o & Opt.DotAll) != 0));
                        Varying();
                        _pos++;
                        break;
                    case '[':
                        if (_pos + 1 < _p.Length && _p[_pos + 1] is ':' or '.' or '=' && CheckPosixSyntax(_pos, out _))
                            throw Err(_p[_pos + 1] == ':' ? "POSIX named classes are supported only within a class" : "POSIX collating elements are not supported", _pos);
                        _pos++;
                        items.Add(previous = ParseClass());
                        break;
                    case '*':
                    case '+':
                    case '?':
                        Quantify(items, ref previous, c == '+' ? 1 : 0, c == '?' ? 1 : -1);
                        break;
                    case '{':
                        if (IsCountedRepeat(_pos + 1))
                        {
                            _pos++;
                            var (min, max) = ReadRepeat();
                            _pos--;                                                // at the closing brace
                            Quantify(items, ref previous, min, max);
                        }
                        else
                        {
                            items.Add(previous = Ch('{'));
                            Literal('{');
                            _pos++;
                        }

                        break;
                    case '(':
                        previous = ParseParen(items, previous);
                        break;
                    case '\\':
                        previous = ParseBackslash(items, previous, ref inQ);
                        break;
                    default:
                        items.Add(previous = Ch(c));
                        Literal(c);
                        _pos++;
                        break;
                }
            }
        }

        private int NewlineAt(int i)
        {
            if (i >= _p.Length)
                return 0;
            char c = _p[i];
            switch (_newline)
            {
                case 1:
                    return c == '\r' ? 1 : 0;
                case 2:
                    return c == '\r' && i + 1 < _p.Length && _p[i + 1] == '\n' ? 2 : 0;
                case 3:
                    if (c == '\r' && i + 1 < _p.Length && _p[i + 1] == '\n')
                        return 2;
                    return c is '\n' or '\u000b' or '\u000c' or '\r' or '\u0085' ? 1 : 0;
                case 4:
                    if (c == '\r' && i + 1 < _p.Length && _p[i + 1] == '\n')
                        return 2;
                    return c is '\n' or '\r' ? 1 : 0;
                default:
                    return c == '\n' ? 1 : 0;
            }
        }

        // ------------------------------------------------------------------------------------------------------------ quantifiers

        private bool IsCountedRepeat(int p)
        {
            int q = p;
            if (q >= _p.Length || !char.IsAsciiDigit(_p[q]))
                return false;
            while (q < _p.Length && char.IsAsciiDigit(_p[q]))
                q++;
            if (q < _p.Length && _p[q] == '}')
                return true;
            if (q >= _p.Length || _p[q] != ',')
                return false;
            q++;
            while (q < _p.Length && char.IsAsciiDigit(_p[q]))
                q++;
            return q < _p.Length && _p[q] == '}';
        }

        // Pos at the first digit; afterwards Pos is behind the closing brace
        private (int Min, int Max) ReadRepeat()
        {
            int min = ReadNumber();
            int max = min;
            if (_p[_pos] == ',')
            {
                _pos++;
                max = _p[_pos] == '}' ? -1 : ReadNumber();
            }

            _pos++;
            if (min > 65535 || max > 65535)
                throw Err("number too big in {} quantifier", _pos - 1);
            if (max >= 0 && max < min)
                throw Err("numbers out of order in {} quantifier", _pos - 1);
            return (min, max);
        }

        private int ReadNumber()
        {
            long v = 0;
            while (_pos < _p.Length && char.IsAsciiDigit(_p[_pos]))
            {
                v = Math.Min(v * 10 + (_p[_pos] - '0'), 1_000_000);
                _pos++;
            }

            return (int)v;
        }

        // Pos at the last character of the quantifier
        private void Quantify(List<Node> items, ref Node? previous, int min, int max)
        {
            if (previous is null || items.Count == 0 || !ReferenceEquals(items[^1], previous))
                throw Err("nothing to repeat", _pos);
            var f = _fr;
            if (min == 0)
            {
                f.First = f.ZeroFirst;
                f.Req = f.ZeroReq;
            }

            int reqvary = min == max ? 0 : ReqVary;
            if (previous is CharNode single && min > 1)
                f.Req = single.C | CaseOptOf(single) | _reqVary;
            if (previous is GroupNode or AtomicNode or CondNode && min > 1 && f.GroupSetFirst && f.Req < 0)
                f.Req = f.First;
            _reqVary |= reqvary;
            int mode = (_o & Opt.Ungreedy) != 0 ? 1 : 0;
            if (_pos + 1 < _p.Length && _p[_pos + 1] == '+')
            {
                mode = 2;
                _pos++;
            }
            else if (_pos + 1 < _p.Length && _p[_pos + 1] == '?')
            {
                mode = mode == 1 ? 0 : 1;
                _pos++;
            }

            if (mode == 2 && previous is not (CharNode or SetNode or AnyNode))
            {
                // the possessive quantifier wraps the item into an atomic group after the calls inside it were recorded: a forward call inside it is not found again
                var wrapped = previous;
                _pass2.Add(() =>
                {
                    _late.Add(() => ContainsForward(wrapped) ? ("internal error: previously-checked referenced subpattern not found", _p.Length) : null);
                    return null;
                });
            }

            if (previous is CondNode defineGroup)
            {
                int at = _pos;
                _pass2.Add(() => defineGroup.Kind == 2 ? ("repeating a DEFINE group is not allowed", at) : null);
            }

            items[^1] = new RepeatNode(previous, min, max < 0 ? int.MaxValue : max, mode);
            previous = null;
            _pos++;
        }

        // ------------------------------------------------------------------------------------------------------------ escapes outside a class

        private Node? ParseBackslash(List<Node> items, Node? previous, ref bool inQ)
        {
            int at = _pos;
            int c = CheckEscape(ref at, false);                                       // at: the last character of the escape
            _pos = at + 1;
            if (c < 0)
            {
                int code = -c;
                if (code == EscQ)
                {
                    if (_pos + 1 < _p.Length && _p[_pos] == '\\' && _p[_pos + 1] == 'E')
                        _pos += 2;
                    else
                        inQ = true;
                    return previous;
                }

                if (code == EscE)
                    return previous;
                if (_fr.First == Unset && code > Escb && code < EscZ)
                    _fr.First = None;
                _fr.ZeroFirst = _fr.First;
                _fr.ZeroReq = _fr.Req;
                if (code == Escg)
                    return ParseGSubroutine(items);
                if (code == Esck && _pos < _p.Length && _p[_pos] is '<' or '\'' or '{')
                {
                    char open = _p[_pos];
                    char term = open == '<' ? '>' : open == '\'' ? '\'' : '}';
                    return NamedRefOrRecurse(items, term, false);
                }

                if (code >= EscRef)
                {
                    int recno = code - EscRef;
                    return AddBackref(items, recno);
                }

                if (code is EscX or EscP or Escp)
                    throw Err("support for \\P, \\p, and \\X has not been compiled", _pos - 1);
                Node node;
                switch (code)
                {
                    case EscA: node = new AssertNode('A', false); break;
                    case EscG: node = new AssertNode('G', false); break;
                    case EscK: node = new KeepNode(); break;
                    case EscB: node = new AssertNode('B', false); break;
                    case Escb: node = new AssertNode('b', false); break;
                    case EscZ: node = new AssertNode('Z', false); break;
                    case Escz: node = new AssertNode('z', false); break;
                    case EscC: node = new AnyNode(true, true); break;
                    case EscR: node = new NewlineSeqNode(_bsrAnyCrlf); break;
                    case Esck: node = new BogusNode(); break;
                    default: node = new SetNode(SpecialSet(code)) { NotFixed = code is Esch or EscH or Escv or EscV }; break;
                }

                items.Add(node);
                bool repeatable = code > Escb && code < EscZ;
                return repeatable ? node : null;
            }

            items.Add(Ch((char)c));
            Literal((char)c);
            return items[^1];
        }

        private Node AddBackref(List<Node> items, int recno)
        {
            if (_fr.First == Unset)
                _fr.First = None;
            if (recno > _maxBackref)
                _maxBackref = recno;
            var n = new BackrefNode(recno, (_o & Opt.Caseless) != 0);
            items.Add(n);
            return n;
        }

        private static bool[] SpecialSet(int code)
        {
            var set = new bool[256];
            for (int i = 0; i < 256; i++)
            {
                bool digit = i is >= '0' and <= '9';
                bool word = IsWordChar((char)i);
                bool space = i is ' ' or '\t' or '\n' or 0x0b or 0x0c or '\r';
                bool h = i is 9 or 0x20 or 0xa0;
                bool v = i is >= 0x0a and <= 0x0d || i == 0x85;
                set[i] = code switch
                {
                    Escd => digit,
                    EscD => !digit,
                    Escw => word,
                    EscW => !word,
                    Escs => space,
                    EscS => !space,
                    Esch => h,
                    EscH => !h,
                    Escv => v,
                    EscV => !v,
                    _ => false,
                };
            }

            return set;
        }

        // check_escape: the escape that starts at the backslash at <ptr>; afterwards ptr is at its last character; returns a character (>= 0) or the negative of an escape code
        private int CheckEscape(ref int ptr, bool isClass)
        {
            ptr++;
            if (ptr >= _p.Length)
                throw Err("\\ at end of pattern", _p.Length);
            char c = _p[ptr];
            if (c < '0' || c > 'z')
                return c;
            int v = EscapeTable(c);
            if (v != 0)
                return v;
            switch (c)
            {
                case 'l':
                case 'L':
                case 'N':
                case 'u':
                case 'U':
                    throw Err("PCRE does not support \\L, \\l, \\N, \\U, or \\u", ptr);
                case 'g':
                    {
                        if (At(ptr + 1) is '<' or '\'')
                            return -Escg;
                        bool braced = false;
                        if (At(ptr + 1) == '{')
                        {
                            int p = ptr + 2;
                            while (p < _p.Length && _p[p] != '}' && (_p[p] == '-' || char.IsAsciiDigit(_p[p])))
                                p++;
                            if (p < _p.Length && _p[p] != '}')
                                return -Esck;
                            braced = true;
                            ptr++;
                        }

                        bool negated = false;
                        if (At(ptr + 1) == '-')
                        {
                            negated = true;
                            ptr++;
                        }

                        long n = 0;
                        while (char.IsAsciiDigit(At(ptr + 1)))
                        {
                            n = n * 10 + (_p[++ptr] - '0');
                            if (n > int.MaxValue)
                                throw Err("number is too big", ptr);
                        }

                        if (braced && At(++ptr) != '}')
                            throw Err("\\g is not followed by a braced, angle-bracketed, or quoted name/number or by a plain number", ptr);
                        if (n == 0)
                            throw Err("a numbered reference must not be zero", ptr);
                        if (negated)
                        {
                            if (n > _groups)
                                throw Err("reference to non-existent subpattern", ptr);
                            n = _groups - (n - 1);
                        }

                        return -(EscRef + (int)n);
                    }

                case >= '1' and <= '9':
                    {
                        int old = ptr;
                        if (!isClass)
                        {
                            long n = c - '0';
                            while (char.IsAsciiDigit(At(ptr + 1)))
                            {
                                n = n * 10 + (_p[++ptr] - '0');
                                if (n > int.MaxValue)
                                    throw Err("number is too big", ptr);
                            }

                            if (n < 10 || n <= _groups)
                                return -(EscRef + (int)n);
                            ptr = old;
                        }

                        if (_p[ptr] >= '8')
                        {
                            ptr--;
                            return 0;
                        }

                        return Octal(ref ptr, _p[ptr] - '0');
                    }

                case '0':
                    return Octal(ref ptr, 0);
                case 'x':
                    {
                        if (At(ptr + 1) == '{')
                        {
                            int pt = ptr + 2;
                            int count = 0;
                            long val = 0;
                            while (pt < _p.Length && Uri.IsHexDigit(_p[pt]))
                            {
                                char cc = _p[pt++];
                                if (val == 0 && cc == '0')
                                    continue;
                                count++;
                                val = (val << 4) + Convert.ToInt32(cc.ToString(), 16);
                                if (val > int.MaxValue)
                                    val = int.MaxValue;
                            }

                            if (At(pt) == '}')
                            {
                                if (count > 2)
                                    throw Err("character value in \\x{...} sequence is too large", pt);
                                ptr = pt;
                                return (int)val;
                            }
                        }

                        int x = 0, i = 0;
                        while (i++ < 2 && Uri.IsHexDigit(At(ptr + 1)))
                            x = x * 16 + Convert.ToInt32(_p[++ptr].ToString(), 16);
                        return x;
                    }

                case 'c':
                    {
                        ptr++;
                        if (ptr >= _p.Length)
                            throw Err("\\c at end of pattern", _p.Length);
                        int x = _p[ptr];
                        if (x is >= 'a' and <= 'z')
                            x -= 32;
                        return x ^ 0x40;
                    }

                default:
                    if ((_o & Opt.Extra) != 0)
                        throw Err("unrecognized character follows \\", ptr);
                    return c;
            }
        }

        private char At(int i) => i < _p.Length ? _p[i] : '\0';

        private int Octal(ref int ptr, int first)
        {
            int c = first;
            int i = 0;
            while (i++ < 2 && At(ptr + 1) >= '0' && At(ptr + 1) <= '7')
                c = c * 8 + (_p[++ptr] - '0');
            if (c > 255)
                throw Err("octal value is greater than \\377 (not in UTF-8 mode)", ptr);
            return c;
        }

        private static int EscapeTable(char c) => c switch
        {
            'A' => -EscA, 'B' => -EscB, 'C' => -EscC, 'D' => -EscD, 'E' => -EscE, 'G' => -EscG, 'H' => -EscH, 'K' => -EscK, 'P' => -EscP, 'Q' => -EscQ, 'R' => -EscR, 'S' => -EscS, 'V' => -EscV, 'W' => -EscW,
            'X' => -EscX, 'Z' => -EscZ, 'a' => 7, 'b' => -Escb, 'd' => -Escd, 'e' => 27, 'f' => 12, 'h' => -Esch, 'k' => -Esck, 'n' => 10, 'p' => -Escp, 'r' => 13, 's' => -Escs, 't' => 9, 'v' => -Escv,
            'w' => -Escw, 'z' => -Escz, ':' or ';' or '<' or '=' or '>' or '?' or '@' or '[' or '\\' or ']' or '^' or '_' or '`' => c,
            _ => 0,
        };

        // \g<name> \g'name' \g<n> \g'n' \g<+n> \g<-n>: subroutine calls (_pos is after the g)
        private Node? ParseGSubroutine(List<Node> items)
        {
            int ptr = _pos;                                                          // at '<' or '\''
            char terminator = _p[ptr] == '<' ? '>' : '\'';
            if (At(ptr + 1) != '+' && At(ptr + 1) != '-')
            {
                bool isNumber = true;
                int p = ptr + 1;
                for (; p < _p.Length && _p[p] != terminator; p++)
                {
                    if (!char.IsAsciiDigit(_p[p]))
                        isNumber = false;
                    if (!IsWordChar(_p[p]))
                        break;
                }

                if (p >= _p.Length || _p[p] != terminator)
                    throw Err("\\g is not followed by a braced, angle-bracketed, or quoted name/number or by a plain number", p);
                if (isNumber)
                {
                    _pos = ptr + 1;
                    return NumericRecursion(items, terminator);
                }

                return NamedRefOrRecurse(items, terminator, true);
            }

            int q = ptr + 2;
            while (q < _p.Length && char.IsAsciiDigit(_p[q]))
                q++;
            if (At(q) != terminator)
                throw Err("\\g is not followed by a braced, angle-bracketed, or quoted name/number or by a plain number", q);
            _pos = ptr + 1;
            return NumericRecursion(items, terminator);
        }

        // ------------------------------------------------------------------------------------------------------------ groups

        // _pos at '('; returns the item a quantifier applies to
        private Node? ParseParen(List<Node> items, Node? previous)
        {
            int open = _pos;
            _pos++;
            if (At(_pos) == '*' && IsLetter(At(_pos + 1)))
                return ParseVerb(items);
            Opt outer = _o;
            int kind = 0;                                                            // 0 capture, 1 non-capture, 2 atomic, 3 look-ahead, 4 negative look-ahead, 5 look-behind, 6 negative look-behind, 7 condition
            int number = -1;
            bool reset = false;
            string? name = null;
            CondInfo? cond = null;
            Opt newOptions = _o;
            if (At(_pos) == '?')
            {
                _pos++;
                char t = At(_pos);
                switch (t)
                {
                    case '#':
                        {
                            _pos++;
                            while (More && _p[_pos] != ')')
                                _pos++;
                            if (!More)
                                throw Err("missing ) after comment", _p.Length);
                            _pos++;
                            return previous;                                          // a comment does not change what a quantifier repeats... (the item before it stays the last)
                        }

                    case '|':
                        reset = true;
                        kind = 1;
                        _pos++;
                        break;
                    case ':':
                        kind = 1;
                        _pos++;
                        break;
                    case '(':
                        kind = 7;
                        cond = ParseConditionStart();
                        break;
                    case '=':
                        kind = 3;
                        _pos++;
                        break;
                    case '!':
                        _pos++;
                        if (At(_pos) == ')')
                        {
                            _pos++;
                            items.Add(new FailNode());
                            return null;
                        }

                        kind = 4;
                        break;
                    case '<':
                        if (At(_pos + 1) == '=')
                        {
                            kind = 5;
                            _pos += 2;
                        }
                        else if (At(_pos + 1) == '!')
                        {
                            kind = 6;
                            _pos += 2;
                        }
                        else if (IsWordChar(At(_pos + 1)))
                        {
                            name = ReadGroupName('>');
                            kind = 0;
                        }
                        else
                        {
                            throw Err("unrecognized character after (?<", _pos + 1);
                        }

                        break;
                    case '>':
                        kind = 2;
                        _pos++;
                        break;
                    case 'C':
                        {
                            int n = 0;
                            _pos++;
                            while (char.IsAsciiDigit(At(_pos)))
                            {
                                n = Math.Min(n * 10 + (_p[_pos] - '0'), 100000);
                                _pos++;
                            }

                            if (At(_pos) != ')')
                                throw Err("closing ) for (?C expected", _pos);
                            if (n > 255)
                                throw Err("number after (?C is > 255", _pos);
                            _pos++;
                            items.Add(new CalloutNode());
                            return null;
                        }

                    case 'P':
                        _pos++;
                        if (At(_pos) is '=' or '>')
                        {
                            bool rec = _p[_pos] == '>';
                            return NamedRefOrRecurse(items, ')', rec);
                        }

                        if (At(_pos) != '<')
                            throw Err("unrecognized character after (?P", _pos);
                        name = ReadGroupName('>');
                        kind = 0;
                        break;
                    case '\'':
                        name = ReadGroupName('\'');
                        kind = 0;
                        break;
                    case '&':
                        return NamedRefOrRecurse(items, ')', true);
                    case 'R':
                        {
                            _pos++;
                            if (At(_pos) == '-' && !char.IsAsciiDigit(At(_pos + 1)))
                            {
                                ParseOptionLetters(ref newOptions, out bool onlyR);
                                if (onlyR)
                                {
                                    _o = newOptions;
                                    return null;
                                }

                                kind = 1;
                                break;
                            }

                            return NumericRecursion(items, ')');
                        }
                    case '-':
                    case '+':
                    case >= '0' and <= '9':
                        {
                            var r = NumericRecursionOrOptions(items);
                            if (r.Handled)
                                return r.Item;
                            ParseOptionLetters(ref newOptions, out bool settingOnly);
                            if (settingOnly)
                            {
                                _o = newOptions;
                                return null;
                            }

                            kind = 1;
                            break;
                        }

                    default:
                        ParseOptionLetters(ref newOptions, out bool only);
                        if (only)
                        {
                            _o = newOptions;
                            return null;
                        }

                        kind = 1;
                        break;
                }
            }
            else
            {
                kind = 0;
            }

            if (kind == 0)
            {
                number = ++_groups;
                if (name is not null)
                    DefineName(name, number);
            }

            var node = ParseGroupBody(items, kind, number, reset, cond, newOptions, outer, open);
            return node;
        }

        // the option letters of (?imsxUXJ-imsx) or (?imsx:...); Pos at the first letter; leaves Pos past ')' for settings, past ':' for a group
        private void ParseOptionLetters(ref Opt newOptions, out bool settingOnly)
        {
            bool unset = false;
            Opt set = Opt.None, unsetBits = Opt.None;
            while (true)
            {
                if (!More)
                    throw Err("unrecognized character after (? or (?-", _p.Length);
                char c = _p[_pos];
                if (c is ')' or ':')
                    break;
                _pos++;
                Opt bit;
                switch (c)
                {
                    case '-':
                        unset = true;
                        continue;
                    case 'J': bit = Opt.DupNames; break;
                    case 'i': bit = Opt.Caseless; break;
                    case 'm': bit = Opt.Multiline; break;
                    case 's': bit = Opt.DotAll; break;
                    case 'x': bit = Opt.Extended; break;
                    case 'U': bit = Opt.Ungreedy; break;
                    case 'X': bit = Opt.Extra; break;
                    default:
                        throw Err("unrecognized character after (? or (?-", _pos - 1);
                }

                if (unset)
                    unsetBits |= bit;
                else
                    set |= bit;
            }

            newOptions = (_o | set) & ~unsetBits;
            if (_p[_pos] == ')')
            {
                _pos++;
                settingOnly = true;
            }
            else
            {
                _pos++;
                settingOnly = false;
            }
        }

        // (?<name> (?P<name> (?'name': Pos at the '<' or the quote; reads the name, leaves Pos after the terminator (pass 1 checks)
        private string ReadGroupName(char terminator)
        {
            int start = ++_pos;
            while (More && IsWordChar(_p[_pos]))
                _pos++;
            int len = _pos - start;
            if (At(_pos) != terminator || !More)
                throw Err("syntax error in subpattern name (missing terminator)", _pos);
            if (_nameCount >= 10000)
                throw Err("too many named subpatterns (maximum 10000)", _pos);
            if (len > 32)
                throw Err("subpattern name is too long (maximum 32 characters)", _pos);
            string name = _p[start.._pos];
            int at = _pos;
            _pos++;
            _nameCount++;
            _pendingNameEnd = at;
            return name;
        }

        private int _pendingNameEnd;

        private void DefineName(string name, int number)
        {
            int at = _pendingNameEnd;
            _allNames.TryAdd(name, number);
            bool dupNames = (_o & Opt.DupNames) != 0;
            _pass2.Add(() =>
            {
                if (_names.ContainsKey(name))
                {
                    if (!dupNames)
                        return ("two named subpatterns have the same name", at);
                }
                else
                {
                    _names[name] = number;
                }

                return null;
            });
        }

        private Node? ParseVerb(List<Node> items)
        {
            _pos++;                                                                  // past '*'
            int start = _pos;
            while (More && IsLetter(_p[_pos]))
                _pos++;
            if (At(_pos) == ':')
                throw Err("(*VERB) with an argument is not supported", _pos);
            if (At(_pos) != ')' || !More)
                throw Err("(*VERB) not recognized", _pos);
            string name = _p[start.._pos];
            if (name is not ("ACCEPT" or "COMMIT" or "F" or "FAIL" or "PRUNE" or "SKIP" or "THEN"))
                throw Err("(*VERB) not recognized", _pos);
            _pos++;
            if (name == "ACCEPT")
                _hadAccept = true;
            items.Add(name is "F" or "FAIL" ? new FailNode() : new VerbNode(name));
            return null;
        }

        // the body of a group: the branches, the closing parenthesis, the node
        private Node? ParseGroupBody(List<Node> items, int kind, int number, bool reset, CondInfo? cond, Opt newOptions, Opt outer, int open)
        {
            bool lookbehind = kind is 5 or 6;
            int tempReqVary = _reqVary;
            _o = newOptions;
            GroupNode? gnode = null;
            if (kind == 0)
            {
                gnode = new GroupNode(new SeqNode([]), number);
                while (_groupNodes.Count <= number)
                    _groupNodes.Add(null);
                _groupNodes[number] = gnode;
            }

            List<List<Node>> branches;
            if (kind == 7 && cond!.IsAssertion)
            {
                // the assertion that is the condition is the first item of the first branch (the inner group starts at Pos)
                branches = ParseBranches(false, false, -1);
            }
            else
            {
                branches = ParseBranches(lookbehind, reset, number > 0 ? number : -1);
            }

            int subFirst = _subFirst, subReq = _subReq;
            _o = outer;
            if (!More || _p[_pos] != ')')
                throw Err("missing )", _p.Length);
            int close = _pos;
            bool define = kind == 7 && !cond!.IsAssertion && cond.Name == "DEFINE";
            if (!define)
            {
                if (kind == 7 && branches.Count == 1)
                    subFirst = subReq = None;
                var f = _fr;
                f.ZeroReq = f.Req;
                f.ZeroFirst = f.First;
                f.GroupSetFirst = false;
                if (kind is 0 or 1 or 2 or 7)
                {
                    if (f.First == Unset)
                    {
                        if (subFirst >= 0)
                        {
                            f.First = subFirst;
                            f.GroupSetFirst = true;
                        }
                        else
                        {
                            f.First = None;
                        }

                        f.ZeroFirst = None;
                    }
                    else if (subFirst >= 0 && subReq < 0)
                    {
                        subReq = subFirst | tempReqVary;
                    }

                    if (subReq >= 0)
                        f.Req = subReq;
                }
                else if (kind == 3 && subReq >= 0)
                {
                    f.Req = subReq;
                }
            }

            _pos++;
            Node inner = branches.Count == 1 ? BranchNode(branches[0]) : new AltNode([.. branches.Select(BranchNode)]);
            switch (kind)
            {
                case 0:
                    gnode!.Inner = inner;
                    items.Add(gnode);
                    return gnode;
                case 1:
                    {
                        var g = new GroupNode(inner, -1);
                        items.Add(g);
                        return g;
                    }

                case 2:
                    {
                        var a = new AtomicNode(inner);
                        items.Add(a);
                        return a;
                    }

                case 3:
                case 4:
                    items.Add(new LookNode(inner, kind == 4));
                    return null;
                case 5:
                case 6:
                    {
                        var lb = new List<(Node, int)>();
                        foreach (var b in branches)
                            lb.Add((BranchNode(b), SafeFixed(b)));
                        items.Add(new BehindNode(lb, kind == 6));
                        return null;
                    }

                default:
                    return BuildCondition(items, cond!, branches, close);
            }
        }

        private int SafeFixed(List<Node> items)
        {
            int l = Fixed(items);
            return l < 0 ? 0 : l;
        }

        // ------------------------------------------------------------------------------------------------------------ conditions

        private sealed class CondInfo
        {
            public bool IsAssertion;
            public int Kind;                                                         // 0 group, 1 recursion, 2 DEFINE
            public int Number;
            public string? Name;
        }

        // Pos at the second '(' of (?(; returns the info; leaves Pos where the branches start
        private CondInfo ParseConditionStart()
        {
            var info = new CondInfo();
            if (At(_pos + 1) == '?' && At(_pos + 2) is '=' or '!' or '<')
            {
                info.IsAssertion = true;                                            // the assertion group is parsed as the first item of the first branch
                return info;
            }

            int refsign = -1;
            int terminator;
            bool rref = false;
            if (At(_pos + 1) == 'R' && At(_pos + 2) == '&')
            {
                terminator = -1;
                _pos += 2;
                rref = true;
            }
            else if (At(_pos + 1) == '<')
            {
                terminator = '>';
                _pos++;
            }
            else if (At(_pos + 1) == '\'')
            {
                terminator = '\'';
                _pos++;
            }
            else
            {
                terminator = 0;
                if (At(_pos + 1) is '-' or '+')
                    refsign = _p[++_pos];
            }

            if (!IsWordChar(At(_pos + 1)))
            {
                _pos++;
                throw Err("assertion expected after (?(", _pos);
            }

            int recno = 0;
            int nameStart = ++_pos;
            while (More && IsWordChar(_p[_pos]))
            {
                if (recno >= 0)
                    recno = char.IsAsciiDigit(_p[_pos]) ? Math.Min(recno * 10 + (_p[_pos] - '0'), 1_000_000_000) : -1;
                _pos++;
            }

            string name = _p[nameStart.._pos];
            if ((terminator > 0 && At(_pos++) != terminator) || At(_pos++) != ')')
            {
                _pos--;
                throw Err("malformed number or name after (?(", _pos);
            }

            int ptrAtParen = _pos;                                                   // behind the ')' that closes the condition: the error offsets of pass 2 are here
            int groupsAtStart = _groups;
            info.Name = name;
            _pass2.Add(() =>
            {
                if (refsign > 0)
                {
                    if (recno <= 0)
                        return ("a numbered reference must not be zero", ptrAtParen);
                    int r = refsign == '-' ? groupsAtStart - recno + 1 : recno + groupsAtStart;
                    if (r <= 0 || r > _groups)
                        return ("reference to non-existent subpattern", ptrAtParen);
                    info.Kind = 0;
                    info.Number = r;
                    return null;
                }

                if (!rref && _names.TryGetValue(name, out int num))
                {
                    info.Kind = 0;
                    info.Number = num;
                    return null;
                }

                if (!rref && _allNames.TryGetValue(name, out int num2))
                {
                    info.Kind = 0;
                    info.Number = num2;
                    return null;
                }

                if (rref)
                {
                    if (_names.ContainsKey(name) || _allNames.ContainsKey(name))
                    {
                        info.Kind = 1;
                        info.Number = _allNames[name];
                        return null;
                    }

                    return ("reference to non-existent subpattern", ptrAtParen);
                }

                if (terminator != 0)
                    return ("reference to non-existent subpattern", ptrAtParen);
                if (name.Length > 0 && name[0] == 'R')
                {
                    int rr = 0;
                    for (int i = 1; i < name.Length; i++)
                    {
                        if (!char.IsAsciiDigit(name[i]))
                            return ("reference to non-existent subpattern", ptrAtParen);
                        rr = rr * 10 + (name[i] - '0');
                    }

                    info.Kind = 1;
                    info.Number = rr == 0 ? -1 : rr;
                    return null;
                }

                if (name == "DEFINE")
                {
                    info.Kind = 2;
                    return null;
                }

                if (recno > 0 && recno <= _groups)
                {
                    info.Kind = 0;
                    info.Number = recno;
                    return null;
                }

                return (recno == 0 ? "invalid condition (?(0)" : "reference to non-existent subpattern", ptrAtParen);
            });
            return info;
        }

        private Node BuildCondition(List<Node> items, CondInfo cond, List<List<Node>> branches, int close)
        {
            Node? assertion = null;
            Node yes, no = null!;
            if (cond.IsAssertion)
            {
                // branches[0] = [assertion, yes...]; branches[1] = [no...]
                var first = branches[0];
                assertion = first.Count > 0 ? first[0] : new SeqNode([]);
                var rest = first.Skip(1).ToList();
                yes = BranchNode(rest);
                if (branches.Count > 2)
                    Later("conditional group contains more than two branches", close);
                no = branches.Count > 1 ? BranchNode(branches[1]) : null!;
            }
            else
            {
                yes = BranchNode(branches[0]);
                if (cond.Kind == 2 || cond.Name == "DEFINE")
                {
                    _pass2.Add(() => cond.Kind == 2 && branches.Count > 1 ? ("DEFINE group contains more than one branch", close) : null);
                }
                else if (branches.Count > 2)
                {
                    Later("conditional group contains more than two branches", close);
                }

                no = branches.Count > 1 ? BranchNode(branches[1]) : null!;
            }

            var node = new CondNode(() => cond.IsAssertion ? 3 : cond.Kind, () => cond.Number, assertion, yes, no);
            items.Add(node);
            return node;
        }

        // ------------------------------------------------------------------------------------------------------------ references and recursion

        // Pos at the '=' / '>' / '&' / the character before the terminator reading position; reads a name up to the terminator
        private Node? NamedRefOrRecurse(List<Node> items, char terminator, bool recurse)
        {
            int start = ++_pos;
            while (More && IsWordChar(_p[_pos]))
                _pos++;
            int len = _pos - start;
            if (len == 0)
                throw Err("subpattern name expected", _pos);
            if (At(_pos) != terminator || !More)
                throw Err("syntax error in subpattern name (missing terminator)", _pos);
            if (len > 32)
                throw Err("subpattern name is too long (maximum 32 characters)", _pos);
            string name = _p[start.._pos];
            int at = _pos;
            _pos++;
            int resolved = 0;
            bool xmodeAtRef = (_o & Opt.Extended) != 0;
            _pass2.Add(() =>
            {
                if (_names.TryGetValue(name, out int n))
                {
                    resolved = n;
                    return null;
                }

                n = FindParens(name, xmodeAtRef);
                if (n > 0)
                {
                    resolved = n;
                    return null;
                }

                return ("reference to non-existent subpattern", at);
            });
            if (recurse)
                return AddRecursion(items, () => resolved, at, () => resolved);
            if (_fr.First == Unset)
                _fr.First = None;
            var br = new NamedBackrefNode(() => resolved, (_o & Opt.Caseless) != 0);
            items.Add(br);
            _namedBackrefs.Add(br);
            return br;
        }

        private readonly List<NamedBackrefNode> _namedBackrefs = [];

        // (?R) (?1) (?+1) (?-1) \g<1>: Pos at the first character after (? (R: after the R)
        private Node? NumericRecursion(List<Node> items, char terminator, bool isR = false)
        {
            _ = isR;
            int refsign = _pos < _p.Length ? _p[_pos] : 0;
            if (refsign == '+')
            {
                _pos++;
                if (!char.IsAsciiDigit(At(_pos)))
                    throw Err("digit expected after (?+", _pos);
            }
            else if (refsign == '-')
            {
                _pos++;
            }

            int recno = 0;
            while (char.IsAsciiDigit(At(_pos)))
                recno = Math.Min(recno * 10 + (_p[_pos++] - '0'), 1_000_000_000);
            if (At(_pos) != terminator || !More)
                throw Err("(?R or (?[+-]digits must be followed by )", _pos);
            int at = _pos;
            _pos++;
            if (refsign == '-')
            {
                if (recno == 0)
                    throw Err("a numbered reference must not be zero", at);
                recno = _groups - recno + 1;
                if (recno <= 0)
                    throw Err("reference to non-existent subpattern", at);
            }
            else if (refsign == '+')
            {
                if (recno == 0)
                    throw Err("a numbered reference must not be zero", at);
                recno += _groups;
            }

            int number = recno;
            return AddRecursion(items, () => number, at, () => number);
        }

        // (?-1) with a '-' that is not followed by a digit is an option setting; returns Handled false then
        private (bool Handled, Node? Item) NumericRecursionOrOptions(List<Node> items)
        {
            char c = _p[_pos];
            if (c == '-' && !char.IsAsciiDigit(At(_pos + 1)))
                return (false, null);
            if (c == '+')
                return (true, NumericRecursion(items, ')'));
            return (true, NumericRecursion(items, ')'));
        }

        private Node AddRecursion(List<Node> items, Func<int> number, int at, Func<int> numberAgain)
        {
            _ = numberAgain;
            if (_fr.First == Unset)
                _fr.First = None;
            var open = _open.Select(o => (o.Number, Items: o.Items.Take(o.Items.Count).ToList())).ToList();
            var node = new RecurseNode(number);
            int groupsAtCall = _groups;
            bool xmode = (_o & Opt.Extended) != 0;
            // pass 2: the group must exist; a call of a group that is still open and could match the empty string loops for ever
            _pass2.Add(() =>
            {
                int n = number();
                if (n > groupsAtCall)
                {
                    // a forward reference: the text of the pattern is scanned for the group, the call is patched at the end
                    if (FindParens(n, xmode) < 0)
                        return ("reference to non-existent subpattern", at);
                    node.Forward = true;
                    _late.Add(() => n > _groups ? ("internal error: previously-checked referenced subpattern not found", _p.Length) : null);
                    return null;
                }

                if (OpenAndEmpty(open, n))
                    return ("recursive call could loop indefinitely", at);
                return null;
            });
            items.Add(node);
            // the call is wrapped in an atomic group by the compiler: a quantifier repeats it
            return node;
        }

        private static bool ContainsForward(Node n) => n switch
        {
            RecurseNode r => r.Forward,
            GroupNode g => ContainsForward(g.Inner),
            AtomicNode a => ContainsForward(a.Inner),
            SeqNode s => s.Items.Any(ContainsForward),
            AltNode alt => alt.Alts.Any(ContainsForward),
            RepeatNode rp => ContainsForward(rp.Inner),
            LookNode l => ContainsForward(l.Inner),
            BehindNode b => b.Branches.Any(x => ContainsForward(x.Branch)),
            CondNode c => (c.Assertion is not null && ContainsForward(c.Assertion)) || ContainsForward(c.Yes) || (c.No is not null && ContainsForward(c.No)),
            _ => false,
        };

        // find_parens_sub / find_parens: the lexical scan of the pattern for the numbered capturing group (-1: none; its quirks are kept: a class of one character ends the scan of its group)
        private string? _fpName;

        private int FindParens(string name, bool xmode)
        {
            _fpName = name;
            try
            {
                return FindParens(name.Length, xmode);
            }
            finally
            {
                _fpName = null;
            }
        }

        private int FindParens(int lorn, bool xmode)
        {
            int ptr = 0, count = 0, rc;
            while (true)
            {
                rc = FindParensSub(ref ptr, lorn, xmode, ref count);
                bool end = At(ptr) == '\0' || ptr >= _p.Length;
                ptr++;
                if (rc > 0 || end)
                    break;
            }

            return rc;
        }

        private int FindParensSub(ref int ptrptr, int lorn, bool xmode, ref int count)
        {
            int ptr = ptrptr;
            int startCount = count, hwmCount = startCount;
            bool dup = false;
            bool End(int i) => i >= _p.Length;
            if (At(ptr) == '(' && !End(ptr))
            {
                if (At(ptr + 1) == '?' && At(ptr + 2) == '|')
                {
                    ptr += 3;
                    dup = true;
                }
                else if (At(ptr + 1) != '?' && At(ptr + 1) != '*')
                {
                    count++;
                    if (_fpName is null && count == lorn)
                        return count;
                    ptr++;
                }
                else if (At(ptr + 2) == '(')
                {
                    ptr += 2;
                    if (At(ptr + 1) != '?')
                    {
                        while (!End(ptr) && _p[ptr] != ')')
                            ptr++;
                        if (!End(ptr))
                            ptr++;
                    }
                }
                else
                {
                    ptr += 2;
                    if (At(ptr) == 'P')
                        ptr++;
                    if ((At(ptr) == '<' && At(ptr + 1) != '!' && At(ptr + 1) != '=') || At(ptr) == '\'')
                    {
                        count++;
                        if (_fpName is null && count == lorn)
                            return count;
                        char term = _p[ptr++];
                        if (term == '<')
                            term = '>';
                        int thisName = ptr;
                        while (!End(ptr) && _p[ptr] != term)
                            ptr++;
                        if (_fpName is not null && lorn == ptr - thisName && string.CompareOrdinal(_fpName, 0, _p, thisName, lorn) == 0)
                            return count;
                    }
                }
            }

            for (; !End(ptr); ptr++)
            {
                if (_p[ptr] == '\\')
                {
                    if (End(++ptr))
                        goto Fail;
                    if (_p[ptr] == 'Q')
                    {
                        while (true)
                        {
                            while (!End(++ptr) && _p[ptr] != '\\')
                            {
                            }

                            if (End(ptr))
                                goto Fail;
                            if (At(++ptr) == 'E')
                                break;
                        }
                    }

                    continue;
                }

                if (_p[ptr] == '[')
                {
                    while (true)
                    {
                        char c = At(++ptr);
                        if (c == '\\')
                        {
                            if (At(ptr + 1) == 'E')
                                ptr++;
                            else if (At(ptr + 1) == 'Q' && At(ptr + 2) == '\\' && At(ptr + 3) == 'E')
                                ptr += 3;
                            else
                                break;
                        }
                        else if (c == '^' && !_fpNeg)
                        {
                            _fpNeg = true;
                        }
                        else
                        {
                            break;
                        }
                    }

                    _fpNeg = false;
                    if (At(ptr + 1) == ']')
                        ptr++;
                    while (At(++ptr) != ']')
                    {
                        if (End(ptr))
                            return -1;
                        if (_p[ptr] == '\\')
                        {
                            if (End(++ptr))
                                goto Fail;
                            if (_p[ptr] == 'Q')
                            {
                                while (true)
                                {
                                    while (!End(++ptr) && _p[ptr] != '\\')
                                    {
                                    }

                                    if (End(ptr))
                                        goto Fail;
                                    if (At(++ptr) == 'E')
                                        break;
                                }
                            }
                        }
                    }

                    continue;
                }

                if (xmode && _p[ptr] == '#')
                {
                    while (!End(++ptr) && _p[ptr] != '\n')
                    {
                    }

                    if (End(ptr))
                        goto Fail;
                    continue;
                }

                if (_p[ptr] == '(')
                {
                    int rc = FindParensSub(ref ptr, lorn, xmode, ref count);
                    if (rc > 0)
                        return rc;
                    if (End(ptr))
                        goto Fail;
                }
                else if (_p[ptr] == ')')
                {
                    if (dup && count < hwmCount)
                        count = hwmCount;
                    ptrptr = ptr;
                    return -1;
                }
                else if (_p[ptr] == '|' && dup)
                {
                    if (count > hwmCount)
                        hwmCount = count;
                    count = startCount;
                }
            }

        Fail:
            ptrptr = ptr;
            return -1;
        }

        private bool _fpNeg;

        // the open branches from the innermost to the one of group <n> (0 = the whole pattern) all could match the empty string
        private bool OpenAndEmpty(List<(int Number, List<Node> Items)> open, int n)
        {
            int idx = -1;
            for (int i = open.Count - 1; i >= 0; i--)
                if (open[i].Number == n)
                {
                    idx = i;
                    break;
                }

            if (idx < 0)
                return false;
            for (int i = open.Count - 1; i >= idx; i--)
                if (ForcesNonEmpty(open[i].Items))
                    return false;
            return true;
        }

        private static bool ForcesNonEmpty(List<Node> items)
        {
            foreach (var it in items)
                if (ItemNonEmpty(it))
                    return true;
            return false;
        }

        private static bool ItemNonEmpty(Node n)
        {
            switch (n)
            {
                case SetNode { NotFixed: true }:
                    return false;
                case CharNode or SetNode or AnyNode:
                    return true;
                case RepeatNode r:
                    return r.Min > 0 && r.Max > 0 && (ItemNonEmpty(r.Inner) || (r.Inner is NewlineSeqNode && r.Min >= 2));
                case GroupNode g:
                    return BranchesNonEmpty(g.Inner);
                case AtomicNode a:
                    return BranchesNonEmpty(a.Inner);
                case CondNode c:
                    return c.No is not null && BranchesNonEmpty(c.Yes) && BranchesNonEmpty(c.No);
                default:
                    return false;
            }
        }

        private static bool BranchesNonEmpty(Node n) => n is AltNode alt ? alt.Alts.All(BranchesNonEmpty) : n is SeqNode s ? ForcesNonEmpty(s.Items) : ItemNonEmpty(n);

        // ------------------------------------------------------------------------------------------------------------ fixed length of a look-behind branch (find_fixedlength)

        // the length, -1: not fixed, -2: \C
        private static int Fixed(List<Node> items)
        {
            int len = 0;
            foreach (var it in items)
            {
                int d = FixedOf(it);
                if (d < 0)
                    return d;
                len += d;
            }

            return len;
        }

        private static int FixedOf(Node n)
        {
            switch (n)
            {
                case SetNode { NotFixed: true }:
                    return -1;
                case CharNode or SetNode:
                    return 1;
                case AnyNode a:
                    return a.AnyByte ? -2 : 1;
                case AssertNode or CalloutNode or LookNode or BehindNode:
                    return 0;
                case SeqNode s:
                    return Fixed(s.Items);
                case AltNode alt:
                    return FixedAlt(alt.Alts);
                case GroupNode g:
                    return FixedBranches(g.Inner);
                case AtomicNode at:
                    return FixedBranches(at.Inner);
                case CondNode c:
                    {
                        var alts = new List<Node> { c.Yes };
                        if (c.No is not null)
                            alts.Add(c.No);
                        int d = FixedAlt(alts);
                        return d;
                    }

                case RepeatNode r:
                    return FixedRepeat(r);
                default:
                    return -1;
            }
        }

        private static int FixedBranches(Node inner) => inner is AltNode alt ? FixedAlt(alt.Alts) : FixedAlt([inner]);

        private static int FixedAlt(List<Node> alts)
        {
            int length = -1;
            foreach (var a in alts)
            {
                int d = a is SeqNode s ? Fixed(s.Items) : FixedOf(a);
                if (d < 0)
                    return d;
                if (length < 0)
                    length = d;
                else if (length != d)
                    return -1;
            }

            return length;
        }

        private static int FixedRepeat(RepeatNode r)
        {
            var inner = r.Inner;
            if (r.Max == 0)
                return 0;
            if (inner is CharNode or SetNode or AnyNode { AnyByte: false })
            {
                if (r.Min == r.Max)
                    return r.Min;
                return -1;
            }

            if (inner is AnyNode { AnyByte: true })
                return -2;
            if (inner is GroupNode or AtomicNode or CondNode)
            {
                int d = FixedOf(inner);
                if (d < 0)
                    return d;
                if (r.Min == r.Max)
                    return r.Min * d;
                if (r.Max == int.MaxValue && r.Min >= 1)
                    return r.Min * d;
                return -1;
            }

            return -1;
        }

        // ------------------------------------------------------------------------------------------------------------ classes

        private static readonly string[] PosixNames = ["alpha", "lower", "upper", "alnum", "ascii", "blank", "cntrl", "digit", "graph", "print", "punct", "space", "word", "xdigit"];

        private static bool PosixMember(string name, int c) => name switch
        {
            "alpha" => char.IsAsciiLetter((char)c),
            "lower" => c is >= 'a' and <= 'z',
            "upper" => c is >= 'A' and <= 'Z',
            "alnum" => char.IsAsciiLetterOrDigit((char)c),
            "ascii" => c < 128,
            "blank" => c is ' ' or '\t',
            "cntrl" => c < 32 || c == 127,
            "digit" => c is >= '0' and <= '9',
            "graph" => c is > 32 and < 127,
            "print" => c is >= 32 and < 127,
            "punct" => c is > 32 and < 127 && !char.IsAsciiLetterOrDigit((char)c),
            "space" => c is ' ' or '\t' or '\n' or '\u000b' or '\u000c' or '\r',
            "word" => IsWordChar((char)c),
            "xdigit" => Uri.IsHexDigit((char)c),
            _ => false,
        };

        // Pos is after '['
        private Node ParseClass()
        {
            var set = new bool[256];
            _ccount = 0;
            _clast = -1;
            bool caseless = (_o & Opt.Caseless) != 0;
            bool negate = false;
            bool inQuote = false;
            // a leading ^ and \E \Q\E before and after it
            while (true)
            {
                if (At(_pos) == '\\')
                {
                    if (At(_pos + 1) == 'E')
                    {
                        _pos += 2;
                        continue;
                    }

                    if (At(_pos + 1) == 'Q' && At(_pos + 2) == '\\' && At(_pos + 3) == 'E')
                    {
                        _pos += 4;
                        continue;
                    }

                    break;
                }

                if (!negate && At(_pos) == '^' && More)
                {
                    negate = true;
                    _pos++;
                    continue;
                }

                break;
            }

            if (!More)
                throw Err("missing terminating ] for character class", _p.Length);
            // process characters until ] ; an initial ] is a data character
            bool first = true;
            while (true)
            {
                if (!More)
                    throw Err("missing terminating ] for character class", _p.Length);
                char c = _p[_pos];
                if (c == ']' && !first && !inQuote)
                {
                    _pos++;
                    break;
                }

                first = false;
                int ch;
                if (inQuote)
                {
                    if (c == '\\' && At(_pos + 1) == 'E')
                    {
                        inQuote = false;
                        _pos += 2;
                        continue;
                    }

                    ch = c;
                }
                else if (c == '[' && At(_pos + 1) is ':' or '.' or '=' && CheckPosixSyntax(_pos, out int term))
                {
                    if (_p[_pos + 1] != ':')
                        throw Err("POSIX collating elements are not supported", _pos);
                    int ns = _pos + 2;
                    bool neg = false;
                    if (_p[ns] == '^')
                    {
                        neg = true;
                        ns++;
                    }

                    string name = _p[ns..term];
                    int idx = Array.IndexOf(PosixNames, name);
                    if (idx < 0)
                        throw Err("unknown POSIX class name", ns);
                    if (caseless && idx <= 2)
                        name = "alpha";
                    _ccount += 2;
                    for (int i = 0; i < 256; i++)
                        if (PosixMember(name, i) != neg)
                            set[i] = true;
                    _pos = term + 2;
                    continue;
                }
                else if (c == '\\')
                {
                    int at = _pos;
                    int e = CheckEscape(ref at, true);
                    _pos = at + 1;
                    if (e < 0)
                    {
                        int code = -e;
                        if (code == Escb)
                        {
                            e = 8;
                        }
                        else if (code == EscX)
                        {
                            e = 'X';
                        }
                        else if (code == EscR)
                        {
                            e = 'R';
                        }
                        else if (code == EscQ)
                        {
                            if (At(_pos) == '\\' && At(_pos + 1) == 'E')
                                _pos += 2;
                            else
                                inQuote = true;
                            continue;
                        }
                        else if (code == EscE)
                        {
                            continue;
                        }
                        else if (code is Escd or EscD or Escw or EscW or Escs or EscS or Esch or EscH or Escv or EscV)
                        {
                            _ccount += 2;
                            var sub = SpecialSet(code);
                            if (code == Escs)
                                sub[0x0b] = false;                               // Perl 5.004 onwards omits VT from \s in a class
                            else if (code == EscS)
                                sub[0x0b] = true;
                            for (int i = 0; i < 256; i++)
                                if (sub[i])
                                    set[i] = true;
                            // a hyphen after a class escape is a literal hyphen: the loop below reads it as an ordinary character
                            continue;
                        }
                        else
                        {
                            if ((_o & Opt.Extra) != 0)
                                throw Err("invalid escape sequence in character class", _pos - 1);
                            e = _p[_pos - 1];                                    // the final character of the escape (a letter that is no escape of a class: PCRE reads it as itself)
                        }
                    }

                    ch = e;
                    // a range after a single-character escape
                    if (TryRange(set, ch, caseless))
                        continue;
                    Add(set, ch, caseless);
                    continue;
                }
                else
                {
                    ch = c;
                }

                _pos++;
                if (inQuote)
                {
                    // inside \Q..\E a hyphen still forms a range with an escaped neighbour
                }

                if (!inQuote && TryRange(set, ch, caseless))
                    continue;
                Add(set, ch, caseless);
            }

            if (negate ? !(set[10] && set[13]) : (set[10] || set[13]))
                _hasCrLf = true;
            if (_ccount == 1 && !negate)
            {
                Literal((char)_clast);
                return Ch((char)_clast);
            }

            Varying();
            if (negate)
                for (int i = 0; i < 256; i++)
                    set[i] = !set[i];
            return new SetNode(set);
        }

        // the character <ch> was read (Pos is after it): when '-' follows and a range end after that, the range is added and true returned
        private bool TryRange(bool[] set, int ch, bool caseless)
        {
            // \E sequences between the character and the hyphen are skipped
            int p = _pos;
            while (At(p) == '\\' && At(p + 1) == 'E')
                p += 2;
            if (At(p) != '-' || p >= _p.Length)
                return false;
            int q = p + 1;
            while (At(q) == '\\' && At(q + 1) == 'E')
                q += 2;
            bool quoted = false;
            while (At(q) == '\\' && At(q + 1) == 'Q')
            {
                q += 2;
                if (At(q) == '\\' && At(q + 1) == 'E')
                {
                    q += 2;
                    continue;
                }

                quoted = true;
                break;
            }

            if (q >= _p.Length || (!quoted && _p[q] == ']'))
                return false;
            int d = _p[q];
            int end = q + 1;
            if (!quoted && d == '\\')
            {
                int at = q;
                int e = CheckEscape(ref at, true);
                end = at + 1;
                if (e < 0)
                {
                    if (-e == Escb)
                        e = 8;
                    else if (-e == EscX)
                        e = 'X';
                    else if (-e == EscR)
                        e = 'R';
                    else
                        return false;                                            // the hyphen is a literal; the escape is read again
                }

                d = e;
            }

            if (d < ch)
                throw Err("range out of order in character class", end - 1);
            if (d == ch)
            {
                _pos = end;
                Add(set, ch, caseless);
                if (quoted)
                    ForceQuote();
                return true;
            }

            for (int i = ch; i <= d; i++)
                Add(set, i, caseless);
            _pos = end;
            if (quoted)
                ForceQuote();
            return true;
        }

        private static void ForceQuote()
        {
            // a range whose end is quoted leaves the class in quote mode in PCRE only through the following \E, which the reader skips on its own
        }

        private int _ccount, _clast;

        private void Add(bool[] set, int ch, bool caseless)
        {
            _ccount++;
            _clast = ch;
            ch &= 0xFF;
            set[ch] = true;
            if (caseless)
            {
                if (ch is >= 'a' and <= 'z')
                    set[ch - 32] = true;
                else if (ch is >= 'A' and <= 'Z')
                    set[ch + 32] = true;
            }
        }

        // check_posix_syntax: the text from the '[' at <from> is [:name:] / [.x.] / [=x=] (a terminator followed by ']' before any ']')
        private bool CheckPosixSyntax(int from, out int end)
        {
            end = -1;
            char terminator = _p[from + 1];
            for (int q = from + 2; q < _p.Length; q++)
            {
                if (_p[q] == '\\' && q + 1 < _p.Length && _p[q + 1] is ']' or '\\')
                {
                    q++;
                    continue;
                }

                if (_p[q] == ']')
                    return false;
                if (_p[q] == terminator && q + 1 < _p.Length && _p[q + 1] == ']')
                {
                    end = q;
                    return true;
                }
            }

            return false;
        }
    }
}
