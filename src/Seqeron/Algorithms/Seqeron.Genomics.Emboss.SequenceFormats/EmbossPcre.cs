// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2681, S1121, S3376, S3871, S1994, S2325, S3923, S1694
namespace Seqeron.Genomics.Emboss.SequenceFormats;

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
/// <c>(*CR)</c> ... <c>(*BSR_UNICODE)</c> settings at the start. It builds a parse tree and from it the compiled code of PCRE (<c>EmbossPcre.Code.cs</c>: the opcodes and the layout of <c>pcre_compile</c>), over which the two matchers of the library run:
/// the backtracking matcher <c>pcre_exec</c> (<see cref="Exec"/>, <c>EmbossPcre.Exec.cs</c>: the first match in the order of Perl) and the DFA matcher <c>pcre_dfa_exec</c> (<see cref="ExecDfa"/>, <c>EmbossPcre.Dfa.cs</c>: every match from the leftmost
/// start, the items the DFA algorithm does not know end the search with its error).
/// </summary>
public sealed partial class EmbossPcre
{
    // ---------------------------------------------------------------------------------------------------------------- the parse tree

    private abstract class Node
    {
        public int Pos;                                                              // the offset of the item in the pattern (for the errors of the code generator)
    }

    /// <summary>A change of the <c>i m s</c> options at run time (<c>OP_OPT</c>).</summary>
    private sealed class OptNode(int ims, bool branchStart) : Node
    {
        public int Ims { get; } = ims;
        public bool BranchStart { get; } = branchStart;                              // written before the OP_REVERSE of a look-behind branch
    }

    private sealed class CharNode(char c, bool caseless) : Node
    {
        public char C { get; } = c;
        public bool Caseless { get; } = caseless;
    }

    private sealed class SetNode(bool[] set) : Node
    {
        public bool NotFixed { get; init; }                                          // \h \v \H \V: a look-behind containing them has no fixed length
        public int TypeOp { get; init; }                                             // \d \D \s \S \w \W \h \H \v \V: their opcode
        public int NotChar { get; init; } = -1;                                      // a negated class of one character: OP_NOT
        public bool NClass { get; init; }                                            // OP_NCLASS: the characters above 255 are members
        public bool[] Set { get; } = set;
    }

    /// <summary><c>.</c> (not matching a newline unless <paramref name="all"/>), and with <paramref name="anyByte"/> <c>\C</c>.</summary>
    private sealed class AnyNode(bool all, bool anyByte = false) : Node
    {
        public bool All { get; } = all;
        public bool AnyByte { get; } = anyByte;
    }

    private sealed class SeqNode(List<Node> items) : Node
    {
        public List<Node> Items { get; } = items;
    }

    private sealed class AltNode(List<Node> alts) : Node
    {
        public List<Node> Alts { get; } = alts;
    }

    /// <summary>A group: capturing (Index &gt; 0, the number) or not (Index &lt; 0).</summary>
    private sealed class GroupNode(Node inner, int index) : Node
    {
        public int TrailingOpt { get; set; } = -1;                                   // the options put back behind the group (OP_OPT), -1: none
        public Node Inner { get; set; } = inner;
        public int Index { get; } = index;
    }

    private sealed class AtomicNode(Node inner) : Node
    {
        public int TrailingOpt { get; init; } = -1;
        public Node Inner { get; } = inner;
    }

    /// <summary>A look-ahead assertion.</summary>
    private sealed class LookNode(Node inner, bool negative) : Node
    {
        public int TrailingOpt { get; init; } = -1;
        public Node Inner { get; } = inner;
        public bool Negative { get; } = negative;
    }

    /// <summary>A look-behind assertion: every alternative has a fixed length.</summary>
    private sealed class BehindNode(List<Node> branches, bool negative) : Node
    {
        public int TrailingOpt { get; init; } = -1;

        /// <summary>Per branch: where the compiler finds that its length is not fixed (the number of checks of the second pass before it, the offset).</summary>
        public List<(int Check, int Position)> Checks { get; init; } = [];
        public List<Node> Branches { get; } = branches;
        public bool Negative { get; } = negative;
    }

    private sealed class RepeatNode(Node inner, int min, int max, int mode) : Node
    {
        public Node Inner { get; } = inner;
        public int Min { get; } = min;
        public int Max { get; } = max;
        public int Mode { get; } = mode;                                            // 0 greedy, 1 lazy, 2 possessive
        public bool AutoPossessive { get; init; }                                    // pcre_compile made the quantifier possessive
    }

    /// <summary><c>^ $ \A \z \Z \G \b \B</c>.</summary>
    private sealed class AssertNode(char kind) : Node
    {
        public char Kind { get; } = kind;
    }

    /// <summary><c>\K</c>.</summary>
    private sealed class KeepNode : Node;

    private sealed class BackrefNode(int n) : Node
    {
        public int Number { get; } = n;
    }

    /// <summary>A back reference by a name or a number that the end of the pattern resolves.</summary>
    private sealed class NamedBackrefNode(Func<int> number) : Node
    {
        public Func<int> Number { get; } = number;
    }

    /// <summary><c>\R</c>.</summary>
    private sealed class NewlineSeqNode : Node;

    /// <summary>A condition group <c>(?(cond)yes|no)</c>.</summary>
    private sealed class CondNode(Func<int> kind, Func<int> number, Node yes, Node? no) : Node
    {
        public int TrailingOpt { get; init; } = -1;
        public List<List<Node>> Branches { get; init; } = [];                        // as compiled (the assertion of the condition is the first item of the first branch)
        public int Kind => kind();                                                   // 0 group set, 1 recursion (R), 2 DEFINE, 3 assertion
        public Func<int> Number { get; } = number;                                   // the group (kind 0), the recursion number (kind 1; -1 any)
        public Node Yes { get; } = yes;                                              // the alternatives behind the condition (for the length of a look-behind)
        public Node? No { get; } = no;
    }

    /// <summary>A recursion or subroutine call <c>(?R)</c> <c>(?1)</c>.</summary>
    private sealed class RecurseNode(Func<int> number) : Node
    {
        public Func<int> Number { get; } = number;
        public int At { get; init; }                                                 // the offset of the errors of the call
        public int Check { get; init; }                                              // the number of checks of the second pass before the call
        public required Func<int, bool> Exists { get; init; }                        // find_parens: the pattern has this group
    }

    /// <summary><c>(?C)</c> callouts (no callout function is set: no effect).</summary>
    private sealed class CalloutNode(int number) : Node
    {
        public int Number { get; } = number;
    }

    /// <summary><c>(?!)</c>, <c>(*FAIL)</c>, <c>(*F)</c>.</summary>
    private sealed class FailNode : Node;

    /// <summary>A backtracking verb other than FAIL: <c>(*ACCEPT) (*COMMIT) (*PRUNE) (*SKIP) (*THEN)</c>.</summary>
    private sealed class VerbNode(string name) : Node
    {
        public string Name { get; } = name;
    }

    /// <summary>A bare <c>\k</c> (PCRE 7.9 compiles the escape number itself as an opcode: the matchers have no such item).</summary>
    private sealed class BogusNode : Node;

    // the compiled expression
    private readonly int _newline;                                                  // 0 LF (build default), 1 CR, 2 CRLF, 3 ANY, 4 ANYCRLF, 5 LF explicit
    private readonly char[] _code;                                                  // the compiled code of pcre_compile (one element per byte)
    private readonly int _externalIms;                                              // the i m s options of the whole expression
    private readonly bool _bsrAnyCrlf;
    private readonly int _topBracket, _topBackref;                                  // the highest group number and the highest back reference

    private EmbossPcre(int newline, char[] code, int externalIms, bool bsrAnyCrlf, int topBracket, int topBackref)
    {
        _newline = newline;
        _code = code;
        _externalIms = externalIms;
        _bsrAnyCrlf = bsrAnyCrlf;
        _topBracket = topBracket;
        _topBackref = topBackref;
    }

    /// <summary>The result of a search: the offset of the match in the subject and its length (<c>ajRegOffset</c>, <c>ajRegLenI(0)</c>).</summary>
    /// <param name="Offset">The offset of the match (<c>ajRegOffset</c>).</param>
    /// <param name="Length">The length of the match (<c>ajRegLenI(0)</c>).</param>
    public readonly record struct Match(int Offset, int Length);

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
