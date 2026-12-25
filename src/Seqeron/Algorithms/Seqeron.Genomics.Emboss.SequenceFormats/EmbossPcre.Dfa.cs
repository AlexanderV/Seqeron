// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2681, S1121, S1541, S138, S3376, S3871, S1994, S2325, S3923, S1694
namespace Seqeron.Genomics.Emboss.SequenceFormats;

public sealed partial class EmbossPcre
{
    /// <summary>
    /// The result of <c>pcre_dfa_exec</c> with the ovector of AJAX: <see cref="Code"/> is the return value (the number of matches, 0 when they do not fit the ovector, -1 no match, or the negative error code of the items
    /// the DFA algorithm does not know); <see cref="Pairs"/> are all the matches of the first start that matches, longest first (start, end).
    /// </summary>
    /// <param name="Code">The return value of <c>pcre_dfa_exec</c>.</param>
    /// <param name="Pairs">The matches (start, end), longest first.</param>
    public sealed record DfaResult(int Code, List<(int Start, int End)> Pairs)
    {
        /// <summary>The number of matches (0 for an error code).</summary>
        public int Count => Code > 0 ? Code : 0;
    }

    internal const int DfaNoMatch = -1;
    internal const int DfaUnsupportedItem = -16;
    internal const int DfaUnsupportedCondition = -17;
    internal const int DfaRecurse = -20;

    private sealed class DfaAbort(int code) : Exception
    {
        public int Code { get; } = code;
    }

    // the results of the analysis of the compiled expression that pcre_dfa_exec uses to skip start positions (first_byte, req_byte, the anchoring and the start of line flags)
    private int _firstByte = -1;
    private int _reqByte = -1;
    private bool _anchored;
    private bool _startLine;
    private bool _hasCrLf;

    private const int ReqCaselessFlag = 0x100, ReqVaryFlag = 0x200;

    internal void Analyse(int first, int req, bool hasCrLf)
    {
        _hasCrLf = hasCrLf;
        _anchored = IsAnchored(_root);
        if (!_anchored)
        {
            if (first < 0)
                first = FirstAsserted(_root, false);
            if (first >= 0)
            {
                int ch = first & 255;
                _firstByte = (first & ReqCaselessFlag) != 0 && !char.IsAsciiLetter((char)ch) ? ch : first;
            }
            else if (IsStartLine(_root))
            {
                _startLine = true;
            }
        }

        if (req >= 0 && (!_anchored || (req & ReqVaryFlag) != 0))
        {
            int ch = req & 255;
            _reqByte = (req & ReqCaselessFlag) != 0 && !char.IsAsciiLetter((char)ch) ? req & ~ReqCaselessFlag : req;
        }
    }

    private static List<List<Node>> BranchesOf(Node n) => n switch
    {
        AltNode alt => [.. alt.Alts.Select(a => a is SeqNode s ? s.Items : [a])],
        SeqNode s => [s.Items],
        _ => [[n]],
    };

    // first_significant_code: the first item that is not a callout (and, when assertions are skipped, not a negative or backward assertion or a word boundary)
    private static Node? FirstSignificant(List<Node> items, bool skipAssert)
    {
        foreach (var it in items)
        {
            switch (it)
            {
                case CalloutNode:
                    continue;
                case LookNode { Negative: true } or BehindNode when skipAssert:
                    continue;
                case AssertNode { Kind: 'b' or 'B' } when skipAssert:
                    continue;
                default:
                    return it;
            }
        }

        return null;
    }

    private static List<List<Node>> CondBranches(CondNode c)
    {
        var first = new List<Node>();
        if (c.Assertion is not null)
            first.Add(c.Assertion);
        first.AddRange(c.Yes is SeqNode ys ? ys.Items : [c.Yes]);
        var r = new List<List<Node>> { first };
        if (c.No is not null)
            r.Add(c.No is SeqNode ns ? ns.Items : [c.No]);
        return r;
    }

    private static bool IsAnchored(Node bracket)
    {
        foreach (var branch in BranchesOf(bracket))
        {
            var op = FirstSignificant(branch, false);
            switch (op)
            {
                case GroupNode g:
                    if (!IsAnchored(g.Inner))
                        return false;
                    break;
                case AtomicNode a:
                    if (!IsAnchored(a.Inner))
                        return false;
                    break;
                case LookNode { Negative: false } l:
                    if (!IsAnchored(l.Inner))
                        return false;
                    break;
                case CondNode c:
                    foreach (var cb in CondBranches(c))
                        if (!IsAnchoredBranch(cb))
                            return false;
                    break;
                case RepeatNode r:
                    if (!AnchoredRepeat(r))
                        return false;
                    break;
                case AssertNode { Kind: 'A' or 'G' }:
                    break;
                case AssertNode { Kind: '^', Multiline: false }:
                    break;
                default:
                    return false;
            }
        }

        return true;
    }

    private static bool IsAnchoredBranch(List<Node> branch)
    {
        var op = FirstSignificant(branch, false);
        return op switch
        {
            GroupNode g => IsAnchored(g.Inner),
            AtomicNode a => IsAnchored(a.Inner),
            LookNode { Negative: false } l => IsAnchored(l.Inner),
            CondNode c => CondBranches(c).All(IsAnchoredBranch),
            RepeatNode r => AnchoredRepeat(r),
            AssertNode { Kind: 'A' or 'G' } => true,
            AssertNode { Kind: '^', Multiline: false } => true,
            _ => false,
        };
    }

    private static bool AnchoredRepeat(RepeatNode r)
    {
        if (r.Min == 0 && r.Max == int.MaxValue && r.Inner is AnyNode { All: true, AnyByte: false })
            return true;
        if (r.Min >= 1 && r.Max > 0 && r.Inner is GroupNode or AtomicNode or CondNode)
            return r.Inner is GroupNode g ? IsAnchored(g.Inner) : r.Inner is AtomicNode a && IsAnchored(a.Inner);
        return false;
    }

    private static bool IsStartLine(Node bracket)
    {
        foreach (var branch in BranchesOf(bracket))
        {
            var op = FirstSignificant(branch, false);
            if (op is CondNode c)
            {
                if (c.Assertion is null || !(c.Assertion is LookNode { Negative: false } or BehindNode || c.Assertion is LookNode))
                    return false;
                if (c.Assertion is LookNode cl ? !IsStartLine(cl.Inner) : true)
                    return false;
                var yes = c.Yes is SeqNode ys ? ys.Items : [c.Yes];
                op = FirstSignificant(yes, false);
            }

            switch (op)
            {
                case GroupNode g:
                    if (!IsStartLine(g.Inner))
                        return false;
                    break;
                case AtomicNode a:
                    if (!IsStartLine(a.Inner))
                        return false;
                    break;
                case LookNode { Negative: false } l:
                    if (!IsStartLine(l.Inner))
                        return false;
                    break;
                case RepeatNode { Min: 0, Max: int.MaxValue, Inner: AnyNode { All: false, AnyByte: false } }:
                    break;
                case AssertNode { Kind: '^' }:
                    break;
                default:
                    return false;
            }
        }

        return true;
    }

    // find_firstassertedchar
    private static int FirstAsserted(Node bracket, bool inAssert)
    {
        int c = -1;
        foreach (var branch in BranchesOf(bracket))
        {
            var op = FirstSignificant(branch, true);
            int d;
            switch (op)
            {
                case GroupNode { Index: > 0 }:
                    // the scan reads the two bytes of the group number as an item: no first character
                    return -1;
                case GroupNode g:
                    d = FirstAsserted(g.Inner, false);
                    if (d < 0)
                        return -1;
                    break;
                case AtomicNode a:
                    d = FirstAsserted(a.Inner, false);
                    if (d < 0)
                        return -1;
                    break;
                case LookNode { Negative: false } l:
                    d = FirstAsserted(l.Inner, true);
                    if (d < 0)
                        return -1;
                    break;
                case CondNode cn:
                    {
                        // the code of a condition group: its branches are the assertion followed by the yes branch, and the no branch
                        int e = -1;
                        foreach (var cb in CondBranches(cn))
                        {
                            int x = FirstAssertedBranch(cb, false);
                            if (x < 0)
                                return -1;
                            if (e < 0)
                                e = x;
                            else if (e != x)
                                return -1;
                        }

                        d = e;
                        break;
                    }

                case CharNode ch:
                    d = FirstAssertedChar(ch, inAssert);
                    if (d < 0)
                        return -1;
                    break;
                case RepeatNode { Min: >= 1, Inner: CharNode rc } rn when rn.Max > 0:
                    d = FirstAssertedChar(rc, inAssert);
                    if (d < 0)
                        return -1;
                    break;
                default:
                    return -1;
            }

            if (c < 0)
            {
                c = d;
            }
            else if (c != (d & 255) && c != d)
            {
                return -1;
            }
        }

        return c;
    }

    private static int FirstAssertedBranch(List<Node> branch, bool inAssert)
    {
        var holder = new AltNode([new SeqNode(branch)]);
        return FirstAsserted(holder, inAssert);
    }

    private static int FirstAssertedChar(CharNode ch, bool inAssert) => !inAssert ? -1 : ch.C | (ch.Caseless ? ReqCaselessFlag : 0);

    /// <summary>The matches of the DFA algorithm (every end position that a thread reaches) from the first start position that has a match; the whole call stops with an error code when a thread reaches an item the algorithm does not know.</summary>
    public DfaResult ExecDfa(string s)
    {
        var ev = new DfaEval(this, s);
        int n = s.Length;
        int cur = 0;
        int reqPtr = -1;
        try
        {
            while (true)
            {
                if (_firstByte >= 0)
                {
                    bool caseless = (_firstByte & ReqCaselessFlag) != 0;
                    int fb = caseless ? Lower((char)(_firstByte & 255)) : _firstByte & 255;
                    while (cur < n && (caseless ? Lower(s[cur]) : s[cur]) != fb)
                        cur++;
                }
                else if (_startLine && cur > 0)
                {
                    while (cur < n && !WasNewline(s, cur))
                        cur++;
                    if (cur > 0 && s[cur - 1] == '\r' && cur < n && s[cur] == '\n' && _newline is 3 or 4)
                        cur++;
                }

                if (_reqByte >= 0 && n - cur < 1000)
                {
                    int p = cur + (_firstByte >= 0 ? 1 : 0);
                    if (p > reqPtr)
                    {
                        bool caseless = (_reqByte & ReqCaselessFlag) != 0;
                        int rb = _reqByte & 255;
                        int rb2 = char.IsAsciiLetter((char)rb) ? rb ^ 0x20 : rb;
                        while (p < n)
                        {
                            int pp = s[p++];
                            if (pp == rb || (caseless && pp == rb2))
                            {
                                p--;
                                break;
                            }
                        }

                        if (p >= n)
                            break;
                        reqPtr = p;
                    }
                }

                var input = new bool[n + 1];
                input[cur] = true;
                var ends = ev.Eval(_root, input);
                var list = new List<(int Start, int End)>();
                for (int e = n; e >= cur; e--)
                    if (ends[e])
                        list.Add((cur, e));
                if (list.Count > 0)
                    return new DfaResult(list.Count > 14 ? 0 : list.Count, list);
                if (_anchored)
                    break;
                cur++;
                if (cur > n)
                    break;
                if (cur > 0 && s[cur - 1] == '\r' && cur < n && s[cur] == '\n' && !_hasCrLf && (_newline is 2 or 3 or 4))
                    cur++;
            }
        }
        catch (DfaAbort a)
        {
            return new DfaResult(a.Code, []);
        }

        return new DfaResult(DfaNoMatch, []);
    }

    private sealed class DfaEval(EmbossPcre re, string s)
    {
        private readonly int _n = s.Length;
        private int _recursion;
        private int _depth;
        private int _gpos;                                                           // \G: where the current (sub) run started

        private bool[] Empty() => new bool[_n + 1];

        private static bool Any(bool[] a)
        {
            foreach (var b in a)
                if (b)
                    return true;
            return false;
        }

        private static void Or(bool[] into, bool[] from)
        {
            for (int i = 0; i < into.Length; i++)
                into[i] |= from[i];
        }

        private static bool Subset(bool[] a, bool[] of)
        {
            for (int i = 0; i < a.Length; i++)
                if (a[i] && !of[i])
                    return false;
            return true;
        }

        private bool[] Step(bool[] input, Func<int, int> advance)
        {
            var o = Empty();
            for (int i = 0; i < _n; i++)
                if (input[i])
                {
                    int w = advance(i);
                    if (w > 0)
                        o[i + w] = true;
                }

            return o;
        }

        public bool[] Eval(Node node, bool[] input)
        {
            if (!Any(input))
                return Empty();
            switch (node)
            {
                case CharNode c:
                    return Step(input, i => c.Same(s[i]) ? 1 : 0);
                case SetNode set:
                    return Step(input, i => s[i] < 256 && set.Set[s[i]] ? 1 : 0);
                case AnyNode a:
                    if (a.AnyByte)
                        throw new DfaAbort(DfaUnsupportedItem);
                    return Step(input, i => a.All || re.NewlineLength(s, i) == 0 ? 1 : 0);
                case SeqNode seq:
                    {
                        var cur = input;
                        foreach (var it in seq.Items)
                        {
                            cur = Eval(it, cur);
                            if (!Any(cur))
                                break;
                        }

                        return cur;
                    }

                case AltNode alt:
                    {
                        var o = Empty();
                        foreach (var a in alt.Alts)
                            Or(o, Eval(a, input));
                        return o;
                    }

                case GroupNode g:
                    return Eval(g.Inner, input);
                case AtomicNode at:
                    return PerPosition(input, i => LongestOnly(Eval(at.Inner, Single(i))));
                case LookNode look:
                    return PerPosition(input, i =>
                    {
                        bool holds = Holds(look.Inner, i);
                        return holds != look.Negative ? Single(i) : Empty();
                    });
                case BehindNode behind:
                    return PerPosition(input, i =>
                    {
                        bool holds = false;
                        foreach (var (branch, length) in behind.Branches)
                        {
                            if (i < length)
                                continue;
                            int savedG = _gpos;
                            _gpos = i - length;
                            try
                            {
                                if (Any(Eval(branch, Single(i - length))))
                                {
                                    holds = true;
                                    break;
                                }
                            }
                            catch (DfaAbort)
                            {
                                // an error inside an assertion is a failure of the assertion
                            }
                            finally
                            {
                                _gpos = savedG;
                            }
                        }

                        return holds != behind.Negative ? Single(i) : Empty();
                    });
                case RepeatNode r:
                    return Repeat(r, input);
                case AssertNode asr:
                    {
                        var o = Empty();
                        for (int i = 0; i <= _n; i++)
                            if (input[i] && asr.Holds(re, s, i, _gpos))
                                o[i] = true;
                        return o;
                    }

                case NewlineSeqNode nl:
                    return Step(input, i =>
                    {
                        char c = s[i];
                        if (c == '\r' && i + 1 < _n && s[i + 1] == '\n')
                            return 2;
                        return c is '\n' or '\r' || (!nl.AnyCrlf && c is '\u000b' or '\u000c' or '\u0085') ? 1 : 0;
                    });
                case CondNode cond:
                    return Condition(cond, input);
                case RecurseNode rec:
                    // the compiler wraps every call into an atomic group: only the longest end goes on
                    return PerPosition(input, i => LongestOnly(Recurse(rec.Number(), i)));
                case CalloutNode:
                    return input;
                case FailNode:
                case BogusNode:
                    // a bare \k is compiled as an opcode that the DFA algorithm lets die without an error
                    return Empty();
                default:
                    // backreferences, \K, \C, verbs, a bare \k: the DFA algorithm does not know these items
                    throw new DfaAbort(DfaUnsupportedItem);
            }
        }

        private bool[] Single(int i)
        {
            var o = Empty();
            o[i] = true;
            return o;
        }

        private bool[] PerPosition(bool[] input, Func<int, bool[]> f)
        {
            var o = Empty();
            for (int i = 0; i <= _n; i++)
                if (input[i])
                    Or(o, f(i));
            return o;
        }

        private bool[] LongestOnly(bool[] ends)
        {
            for (int i = _n; i >= 0; i--)
                if (ends[i])
                    return Single(i);
            return Empty();
        }

        private bool Holds(Node inner, int i)
        {
            int saved = _gpos;
            _gpos = i;
            try
            {
                return Any(Eval(inner, Single(i)));
            }
            catch (DfaAbort)
            {
                return false;
            }
            finally
            {
                _gpos = saved;
            }
        }

        private bool[] Repeat(RepeatNode r, bool[] input)
        {
            if (r.Mode == 2)
                return PerPosition(input, i => LongestOnly(Repeat(new RepeatNode(r.Inner, r.Min, r.Max, 0), Single(i))));
            var result = Empty();
            var cur = input;
            var seen = Empty();
            for (int k = 0; ; k++)
            {
                if (k >= r.Min)
                {
                    if (k > r.Min && Subset(cur, seen))
                        break;
                    Or(result, cur);
                    Or(seen, cur);
                }

                if (k >= r.Max)
                    break;
                cur = Eval(r.Inner, cur);
                if (!Any(cur))
                    break;
                if (k > 100000)
                    break;
            }

            return result;
        }

        private bool[] Condition(CondNode c, bool[] input)
        {
            bool[] Branch(Node? n, bool[] inp) => n is null ? inp : Eval(n, inp);
            switch (c.Kind)
            {
                case 3:
                    return PerPosition(input, i => Branch(Holds(c.Assertion!, i) ? c.Yes : c.No, Single(i)));
                case 2:
                    return Branch(c.No, input);
                case 1:
                    if (c.Number() == -1)
                        return _recursion > 0 ? Branch(c.Yes, input) : Branch(c.No, input);
                    throw new DfaAbort(DfaUnsupportedCondition);
                default:
                    throw new DfaAbort(DfaUnsupportedCondition);
            }
        }

        private bool[] Recurse(int number, int i)
        {
            Node body = number == 0 ? re._root : (number < re._groups.Count ? re._groups[number]!.Inner : throw new DfaAbort(DfaUnsupportedItem));
            if (++_depth > 150)
                throw new DfaAbort(DfaRecurse);
            _recursion++;
            int savedG = _gpos;
            _gpos = i;
            try
            {
                var ends = Eval(body, Single(i));
                int count = 0;
                foreach (var b in ends)
                    if (b)
                        count++;
                if (count > 500)
                    throw new DfaAbort(DfaRecurse);
                return ends;
            }
            finally
            {
                _recursion--;
                _depth--;
                _gpos = savedG;
            }
        }
    }
}
