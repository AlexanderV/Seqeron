// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2681, S1121, S3376, S3871, S1994, S2325, S3923, S1694
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>The regular expression text of the library of EMBOSS 6.6.0 (<c>ajRegComp</c> = <c>pcre_compile</c> of the bundled PCRE 7.9, no options) is not accepted by PCRE.</summary>
public sealed class EmbossPcreException(string message, int position) : Exception(message)
{
    /// <summary>The offset in the expression where PCRE found the error (<c>errptr</c> / <c>erroffset</c>).</summary>
    public int Position { get; } = position;
}

/// <summary>
/// The regular expression engine behind <c>ajRegComp</c> / <c>ajRegExecC</c> / <c>ajRegExecallC</c> of EMBOSS 6.6.0: PCRE 7.9 (bundled <c>libepcre</c>), compiled with no options, 8-bit characters, no UTF-8 and no Unicode property support, the
/// newline of the build (LF). The compiler (<c>EmbossPcre.Syntax.cs</c>) accepts and refuses exactly the expressions of <c>pcre_compile</c> with its messages and offsets: literals, classes (ranges, POSIX classes, escapes), all escapes, groups
/// (capturing, non-capturing, atomic, branch reset, named, option settings), look-ahead and look-behind assertions (fixed length), conditions, recursion and subroutine calls, callouts, the backtracking verbs, the greedy / lazy / possessive quantifiers, the
/// <c>(*CR)</c> ... <c>(*BSR_UNICODE)</c> settings at the start. Two matchers run over the same tree: the Perl-compatible backtracking matcher (<see cref="Exec"/>: the constructs of PROSITE expressions and the ordinary ones; recursion and verbs are
/// not ported there) and the DFA matcher <c>pcre_dfa_exec</c> (<see cref="ExecDfa"/>, <c>EmbossPcre.Dfa.cs</c>: every match from the leftmost start, the items the DFA algorithm does not know end the search with its error).
/// </summary>
public sealed partial class EmbossPcre
{
    private abstract class Node
    {
        public abstract bool M(Matcher m, int i, Func<int, bool> k);
    }

    private sealed class Matcher(string s, EmbossPcre re)
    {
        public readonly string S = s;
        public readonly EmbossPcre Re = re;
        public readonly int[] Caps = new int[2 * 1000];
        public int StartOfMatch;
        public long Steps;
    }

    private sealed class CharNode(char c, bool caseless) : Node
    {
        public char C { get; } = c;
        public bool Caseless { get; } = caseless;
        public override bool M(Matcher m, int i, Func<int, bool> k) => i < m.S.Length && Same(m.S[i]) && k(i + 1);
        public bool Same(char x) => x == C || (Caseless && Lower(x) == Lower(C));
    }

    private sealed class SetNode(bool[] set) : Node
    {
        public bool NotFixed { get; init; }                                          // \h \v \H \V: a look-behind containing them has no fixed length
        public bool[] Set { get; } = set;
        public override bool M(Matcher m, int i, Func<int, bool> k) => i < m.S.Length && m.S[i] < 256 && Set[m.S[i]] && k(i + 1);
    }

    /// <summary><c>.</c> (not matching a newline unless <paramref name="all"/>), and with <paramref name="anyByte"/> <c>\C</c>.</summary>
    private sealed class AnyNode(bool all, bool anyByte = false) : Node
    {
        public bool All { get; } = all;
        public bool AnyByte { get; } = anyByte;
        public override bool M(Matcher m, int i, Func<int, bool> k) => i < m.S.Length && (All || AnyByte || m.Re.NewlineLength(m.S, i) == 0) && k(i + 1);
    }

    private sealed class SeqNode(List<Node> items) : Node
    {
        public List<Node> Items { get; } = items;
        public override bool M(Matcher m, int i, Func<int, bool> k) => Step(m, 0, i, k);
        private bool Step(Matcher m, int idx, int i, Func<int, bool> k) => idx == Items.Count ? k(i) : Items[idx].M(m, i, j => Step(m, idx + 1, j, k));
    }

    private sealed class AltNode(List<Node> alts) : Node
    {
        public List<Node> Alts { get; } = alts;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            foreach (var a in Alts)
                if (a.M(m, i, k))
                    return true;
            return false;
        }
    }

    /// <summary>A group: capturing (Index &gt; 0, the number) or not (Index &lt; 0); <see cref="Reset"/> is a group of <c>(?|</c>.</summary>
    private sealed class GroupNode(Node inner, int index) : Node
    {
        public Node Inner { get; set; } = inner;
        public int Index { get; } = index;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            if (Index < 0)
                return Inner.M(m, i, k);
            int os = m.Caps[2 * Index], oe = m.Caps[2 * Index + 1];
            bool ok = Inner.M(m, i, j =>
            {
                int ps = m.Caps[2 * Index], pe = m.Caps[2 * Index + 1];
                m.Caps[2 * Index] = i;
                m.Caps[2 * Index + 1] = j;
                if (k(j))
                    return true;
                m.Caps[2 * Index] = ps;
                m.Caps[2 * Index + 1] = pe;
                return false;
            });
            if (!ok)
            {
                m.Caps[2 * Index] = os;
                m.Caps[2 * Index + 1] = oe;
            }

            return ok;
        }
    }

    private sealed class AtomicNode(Node inner) : Node
    {
        public Node Inner { get; } = inner;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            int end = -1;
            if (!Inner.M(m, i, j => { end = j; return true; }))
                return false;
            return k(end);
        }
    }

    /// <summary>A look-ahead assertion.</summary>
    private sealed class LookNode(Node inner, bool negative) : Node
    {
        public Node Inner { get; } = inner;
        public bool Negative { get; } = negative;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            bool found = Inner.M(m, i, _ => true);
            return found != Negative && k(i);
        }
    }

    /// <summary>A look-behind assertion: every alternative has a fixed length.</summary>
    private sealed class BehindNode(List<(Node Branch, int Length)> branches, bool negative) : Node
    {
        public List<(Node Branch, int Length)> Branches { get; } = branches;
        public bool Negative { get; } = negative;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            bool found = false;
            foreach (var (branch, len) in Branches)
                if (i - len >= 0 && branch.M(m, i - len, j => j == i))
                {
                    found = true;
                    break;
                }

            return found != Negative && k(i);
        }
    }

    private sealed class RepeatNode(Node inner, int min, int max, int mode) : Node
    {
        public Node Inner { get; } = inner;
        public int Min { get; } = min;
        public int Max { get; } = max;
        public int Mode { get; } = mode;                                            // 0 greedy, 1 lazy, 2 possessive

        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            if (Mode == 2)
                return new AtomicNode(new RepeatNode(Inner, Min, Max, 0)).M(m, i, k);
            return Mode == 0 ? Greedy(m, i, 0, k) : Lazy(m, i, 0, k);
        }

        private bool Greedy(Matcher m, int i, int count, Func<int, bool> k)
        {
            if (++m.Steps > 50_000_000)
                throw new InvalidOperationException("The backtracking matcher exceeded the match limit of PCRE.");
            if (count < Max && Inner.M(m, i, j => (j != i || count < Min) && Greedy(m, j, count + 1, k)))
                return true;
            return count >= Min && k(i);
        }

        private bool Lazy(Matcher m, int i, int count, Func<int, bool> k)
        {
            if (++m.Steps > 50_000_000)
                throw new InvalidOperationException("The backtracking matcher exceeded the match limit of PCRE.");
            if (count >= Min && k(i))
                return true;
            return count < Max && Inner.M(m, i, j => (j != i || count < Min) && Lazy(m, j, count + 1, k));
        }
    }

    /// <summary><c>^ $ \A \z \Z \G \b \B</c> (<see cref="Multiline"/>: the <c>m</c> option of <c>^</c> and <c>$</c>).</summary>
    private sealed class AssertNode(char kind, bool multiline) : Node
    {
        public char Kind { get; } = kind;
        public bool Multiline { get; } = multiline;
        public override bool M(Matcher m, int i, Func<int, bool> k) => Holds(m.Re, m.S, i, 0) && k(i);

        public bool Holds(EmbossPcre re, string s, int i, int gpos)
        {
            switch (Kind)
            {
                case '^':
                    return i == 0 || (Multiline && i != s.Length && re.WasNewline(s, i));
                case 'A':
                    return i == 0;
                case '$':
                    {
                        if (i == s.Length)
                            return true;
                        int nl = re.NewlineLength(s, i);
                        return nl > 0 && (Multiline || i + nl == s.Length);
                    }

                case 'Z':
                    {
                        if (i == s.Length)
                            return true;
                        int nl = re.NewlineLength(s, i);
                        return nl > 0 && i + nl == s.Length;
                    }

                case 'z':
                    return i == s.Length;
                case 'G':
                    return i == gpos;
                case 'b':
                case 'B':
                    {
                        bool a = i > 0 && IsWord(s[i - 1]), b = i < s.Length && IsWord(s[i]);
                        return (a != b) == (Kind == 'b');
                    }

                default:
                    return true;
            }
        }
    }

    private sealed class KeepNode : Node
    {
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            int old = m.StartOfMatch;
            m.StartOfMatch = i;
            if (k(i))
                return true;
            m.StartOfMatch = old;
            return false;
        }
    }

    private sealed class BackrefNode(int n, bool caseless) : Node
    {
        public int Number { get; } = n;
        public bool Caseless { get; } = caseless;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            int s = m.Caps[2 * Number], e = m.Caps[2 * Number + 1];
            if (e < 0 || s < 0)
                return false;                                                     // an unset group makes the reference fail
            int len = e - s;
            if (i + len > m.S.Length || string.Compare(m.S, s, m.S, i, len, Caseless ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal) != 0)
                return false;
            return k(i + len);
        }
    }

    /// <summary>A back reference by a name or a number that the end of the pattern resolves.</summary>
    private sealed class NamedBackrefNode(Func<int> number, bool caseless) : Node
    {
        public Func<int> Number { get; } = number;
        public bool Caseless { get; } = caseless;
        public override bool M(Matcher m, int i, Func<int, bool> k) => new BackrefNode(Number(), Caseless).M(m, i, k);
    }

    /// <summary><c>\R</c>.</summary>
    private sealed class NewlineSeqNode(bool anyCrlf) : Node
    {
        public bool AnyCrlf { get; } = anyCrlf;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            var s = m.S;
            if (i >= s.Length)
                return false;
            if (s[i] == '\r' && i + 1 < s.Length && s[i + 1] == '\n' && k(i + 2))
                return true;
            char c = s[i];
            return (c is '\n' or '\r' || (!AnyCrlf && c is '\u000b' or '\u000c' or '\u0085')) && k(i + 1);
        }
    }

    /// <summary>A condition group <c>(?(cond)yes|no)</c>.</summary>
    private sealed class CondNode(Func<int> kind, Func<int> number, Node? assertion, Node yes, Node? no) : Node
    {
        public int Kind => kind();                                                   // 0 group set, 1 recursion (R), 2 DEFINE, 3 assertion
        public Func<int> Number { get; } = number;                                   // the group (kind 0), the recursion number (kind 1; -1 any)
        public Node? Assertion { get; } = assertion;
        public Node Yes { get; } = yes;
        public Node? No { get; } = no;
        public override bool M(Matcher m, int i, Func<int, bool> k)
        {
            switch (Kind)
            {
                case 0:
                    {
                        int n = Number();
                        return (m.Caps[2 * n + 1] >= 0 ? Yes.M(m, i, k) : (No?.M(m, i, k) ?? k(i)));
                    }

                case 2:
                    return No?.M(m, i, k) ?? k(i);
                case 3:
                    return Assertion!.M(m, i, j => true) ? Yes.M(m, i, k) : (No?.M(m, i, k) ?? k(i));
                default:
                    throw new NotSupportedException("A recursion condition of PCRE is not ported to the backtracking matcher.");
            }
        }
    }

    /// <summary>A recursion or subroutine call <c>(?R)</c> <c>(?1)</c>: only the DFA matcher runs it.</summary>
    private sealed class RecurseNode(Func<int> number) : Node
    {
        public Func<int> Number { get; } = number;
        public bool Forward { get; set; }
        public override bool M(Matcher m, int i, Func<int, bool> k) => throw new NotSupportedException("A recursion or subroutine call of PCRE is not ported to the backtracking matcher.");
    }

    /// <summary><c>(?C)</c> callouts (no callout function is set: no effect).</summary>
    private sealed class CalloutNode : Node
    {
        public override bool M(Matcher m, int i, Func<int, bool> k) => k(i);
    }

    /// <summary><c>(?!)</c>, <c>(*FAIL)</c>, <c>(*F)</c>.</summary>
    private sealed class FailNode : Node
    {
        public override bool M(Matcher m, int i, Func<int, bool> k) => false;
    }

    /// <summary>A backtracking verb other than FAIL: <c>(*ACCEPT) (*COMMIT) (*PRUNE) (*SKIP) (*THEN)</c>.</summary>
    private sealed class VerbNode(string name) : Node
    {
        public string Name { get; } = name;
        public override bool M(Matcher m, int i, Func<int, bool> k) => throw new NotSupportedException("The backtracking verb (*" + Name + ") of PCRE is not ported to the backtracking matcher.");
    }

    /// <summary>A bare <c>\k</c> (PCRE 7.9 compiles the escape number itself as an opcode: the DFA matcher has no such item).</summary>
    private sealed class BogusNode : Node
    {
        public override bool M(Matcher m, int i, Func<int, bool> k) => throw new NotSupportedException("A bare '\\k' of PCRE 7 is not ported.");
    }

    private static char Lower(char c) => c is >= 'A' and <= 'Z' ? (char)(c + 32) : c;

    private static bool IsWord(char c) => c < 128 && (char.IsAsciiLetterOrDigit(c) || c == '_');

    // the compiled expression
    private readonly Node _root;
    private readonly List<GroupNode?> _groups;                                       // the capturing groups by number (index 0 unused)
    private readonly int _newline;                                                  // 0 LF (build default), 1 CR, 2 CRLF, 3 ANY, 4 ANYCRLF, 5 LF explicit

    private EmbossPcre(Node root, List<GroupNode?> groups, int newline)
    {
        _root = root;
        _groups = groups;
        _newline = newline;
    }

    /// <summary>The length of the newline at <paramref name="i"/> (0: none) as the compiled newline convention reads it (<c>IS_NEWLINE</c>).</summary>
    internal int NewlineLength(string s, int i)
    {
        if (i >= s.Length)
            return 0;
        char c = s[i];
        switch (_newline)
        {
            case 1:
                return c == '\r' ? 1 : 0;
            case 2:
                return c == '\r' && i + 1 < s.Length && s[i + 1] == '\n' ? 2 : 0;
            case 3:
                if (c == '\r' && i + 1 < s.Length && s[i + 1] == '\n')
                    return 2;
                return c is '\n' or '\u000b' or '\u000c' or '\r' or '\u0085' ? 1 : 0;
            case 4:
                if (c == '\r' && i + 1 < s.Length && s[i + 1] == '\n')
                    return 2;
                return c is '\n' or '\r' ? 1 : 0;
            default:
                return c == '\n' ? 1 : 0;
        }
    }

    /// <summary>Whether a newline ends at <paramref name="i"/> (<c>WAS_NEWLINE</c>).</summary>
    internal bool WasNewline(string s, int i)
    {
        if (i <= 0)
            return false;
        char c = s[i - 1];
        switch (_newline)
        {
            case 1:
                return c == '\r';
            case 2:
                return i >= 2 && s[i - 2] == '\r' && c == '\n';
            case 3:
                return c is '\n' or '\u000b' or '\u000c' or '\r' or '\u0085';
            case 4:
                return c is '\n' or '\r';
            default:
                return c == '\n';
        }
    }

    /// <summary>The result of a search: the offset of the match in the subject and its length (<c>ajRegOffset</c>, <c>ajRegLenI(0)</c>).</summary>
    /// <param name="Offset">The offset of the match (<c>ajRegOffset</c>).</param>
    /// <param name="Length">The length of the match (<c>ajRegLenI(0)</c>).</param>
    public readonly record struct Match(int Offset, int Length);

    /// <summary><c>pcre_exec</c> of the subject <paramref name="s"/> from its first character: the first match found in the order of Perl (a start position tried after another), or null.</summary>
    public Match? Exec(string s)
    {
        var m = new Matcher(s, this);
        for (int start = 0; start <= s.Length; start++)
        {
            Array.Fill(m.Caps, -1);
            m.StartOfMatch = start;
            int end = -1;
            if (_root.M(m, start, j => { end = j; return true; }))
                return new Match(m.StartOfMatch, end - m.StartOfMatch);
        }

        return null;
    }

    /// <summary><c>pcre_dfa_exec</c> as the PROSITE programs use it: the matches of the first start (longest first), or null when there is no match or the DFA matcher stops with an error.</summary>
    public List<Match>? ExecAll(string s)
    {
        var r = ExecDfa(s);
        return r.Pairs.Count > 0 ? [.. r.Pairs.Select(p => new Match(p.Start, p.End - p.Start))] : null;
    }

    /// <summary><c>pcre_compile</c> with no options.</summary>
    /// <exception cref="EmbossPcreException">The expression is refused (the message and the offset of PCRE).</exception>
    public static EmbossPcre Compile(string pattern) => new Syntax(pattern).Compile();
}
