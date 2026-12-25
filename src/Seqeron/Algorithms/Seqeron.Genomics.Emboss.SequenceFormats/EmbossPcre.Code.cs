// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
//
// The compiled form and the code generator of this class are a port of PCRE 7.9 (pcre_compile.c, pcre_internal.h, pcre_tables.c) as bundled with EMBOSS 6.6.0 (ajax/pcre),
// distributed under the PCRE licence, which this file keeps:
//
//   Written by Philip Hazel. Copyright (c) 1997-2009 University of Cambridge
//
//   Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
//     * Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
//     * Neither the name of the University of Cambridge nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
//   PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
//   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
//   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2681, S1121, S1541, S138, S3376, S3871, S1994, S2325, S3923, S1694, S907, S131, S1479
namespace Seqeron.Genomics.Emboss.SequenceFormats;

public sealed partial class EmbossPcre
{
    // ---------------------------------------------------------------------------------------------------------------- the compiled form

    /// <summary>The opcodes of <c>pcre_internal.h</c> (PCRE 7.9).</summary>
    private static class Op
    {
        public const int End = 0, Sod = 1, Som = 2, SetSom = 3, NotWordBoundary = 4, WordBoundary = 5, NotDigit = 6, Digit = 7, NotWhitespace = 8, Whitespace = 9, NotWordchar = 10, Wordchar = 11, Any = 12, AllAny = 13,
            AnyByte = 14, NotProp = 15, Prop = 16, AnyNl = 17, NotHSpace = 18, HSpace = 19, NotVSpace = 20, VSpace = 21, ExtUni = 22, EodN = 23, Eod = 24, Opt = 25, Circ = 26, Doll = 27, Char = 28, CharNc = 29, Not = 30,
            Star = 31, MinStar = 32, Plus = 33, MinPlus = 34, Query = 35, MinQuery = 36, Upto = 37, MinUpto = 38, Exact = 39, PosStar = 40, PosPlus = 41, PosQuery = 42, PosUpto = 43,
            NotStar = 44, NotMinStar = 45, NotPlus = 46, NotMinPlus = 47, NotQuery = 48, NotMinQuery = 49, NotUpto = 50, NotMinUpto = 51, NotExact = 52, NotPosStar = 53, NotPosPlus = 54, NotPosQuery = 55, NotPosUpto = 56,
            TypeStar = 57, TypeMinStar = 58, TypePlus = 59, TypeMinPlus = 60, TypeQuery = 61, TypeMinQuery = 62, TypeUpto = 63, TypeMinUpto = 64, TypeExact = 65, TypePosStar = 66, TypePosPlus = 67, TypePosQuery = 68,
            TypePosUpto = 69, CrStar = 70, CrMinStar = 71, CrPlus = 72, CrMinPlus = 73, CrQuery = 74, CrMinQuery = 75, CrRange = 76, CrMinRange = 77, Class = 78, NClass = 79, XClass = 80, Ref = 81, Recurse = 82, Callout = 83,
            Alt = 84, Ket = 85, KetRMax = 86, KetRMin = 87, Assert = 88, AssertNot = 89, AssertBack = 90, AssertBackNot = 91, Reverse = 92, Once = 93, Bra = 94, CBra = 95, Cond = 96, SBra = 97, SCBra = 98, SCond = 99,
            CRef = 100, RRef = 101, Def = 102, BraZero = 103, BraMinZero = 104, Prune = 105, Skip = 106, Then = 107, Commit = 108, Fail = 109, Accept = 110, SkipZero = 111;
    }

    private const int Link = 4;                                                     // LINK_SIZE of the build
    private const int RRefAny = 0xffff, MaxPatternSize = 1 << 30, CompileWorkSize = 4096, EscapeK = 28;

    // _pcre_OP_lengths (OP_LENGTHS)
    private static readonly byte[] OpLengths =
    [
        1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 3, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 2, 2, 2,
        2, 2, 2, 2, 2, 2, 4, 4, 4, 2, 2, 2, 4, 2, 2, 2, 2, 2, 2, 4, 4, 4, 2, 2, 2, 4, 2, 2, 2, 2, 2, 2, 4, 4, 4, 2, 2, 2, 4,
        1, 1, 1, 1, 1, 1, 5, 5, 33, 33, 0, 3, 1 + Link, 2 + 2 * Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 1 + Link, 3 + Link, 1 + Link, 1 + Link, 3 + Link, 1 + Link,
        3, 3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    ];

    // the compiled block is read as the library reads its bytes; a read behind its end (possible after a bare \k) is the end of the pattern
    private static int Byte(char[] code, int i) => (uint)i < (uint)code.Length ? code[i] : 0;

    private static int Get(char[] code, int i) => (Byte(code, i) << 24) | (Byte(code, i + 1) << 16) | (Byte(code, i + 2) << 8) | Byte(code, i + 3);

    private static int Get2(char[] code, int i) => (Byte(code, i) << 8) | Byte(code, i + 1);

    private static int LengthOf(int op) => op < OpLengths.Length ? OpLengths[op] : 1;

    private sealed class CodeError(string message, int position, int check) : Exception(message)
    {
        public int Position { get; } = position;

        /// <summary>The number of the checks of the second pass the parser had registered when the compiler met this error (the order of the errors).</summary>
        public int Check { get; } = check;
    }

    // ---------------------------------------------------------------------------------------------------------------- the code generator (compile_regex / compile_branch, second pass)

    private sealed class CodeGen(int patternLength)
    {
        private char[] _c = new char[256];
        private int _len;
        private readonly List<int> _hwm = [];                                       // the forward references: the positions of the links of the OP_RECURSE items
        private readonly List<int> _chain = [];                                     // branch_chain: the current branch start of every open bracket

        private void Room(long n)
        {
            if (n > MaxPatternSize)
                throw new CodeError("regular expression is too large", patternLength, -1);
            if (n > _c.Length)
                Array.Resize(ref _c, (int)Math.Min(Math.Max((long)_c.Length * 2, n + 64), MaxPatternSize + 64L));
        }

        private void Emit(int b)
        {
            Room(_len + 1L);
            _c[_len++] = (char)b;
        }

        private void Emit2(int v)
        {
            Emit((v >> 8) & 255);
            Emit(v & 255);
        }

        private void Emit4(int v)
        {
            Emit((v >> 24) & 255);
            Emit((v >> 16) & 255);
            Emit((v >> 8) & 255);
            Emit(v & 255);
        }

        private int B(int i) => (uint)i < (uint)_len ? _c[i] : 0;

        private int Get(int i) => (B(i) << 24) | (B(i + 1) << 16) | (B(i + 2) << 8) | B(i + 3);

        private int Get2(int i) => (B(i) << 8) | B(i + 1);

        private void Put(int i, int v)
        {
            _c[i] = (char)((v >> 24) & 255);
            _c[i + 1] = (char)((v >> 16) & 255);
            _c[i + 2] = (char)((v >> 8) & 255);
            _c[i + 3] = (char)(v & 255);
        }

        /// <summary>The bytes the first pass of pcre_compile2 has counted and the second does not compile (the items repeated zero times, the number of a DEFINE condition), once per copy of the group they stand in.</summary>
        public long Slack { get; private set; }

        /// <summary>The finished code (after <see cref="Finish"/>).</summary>
        public char[] Code { get; private set; } = [];

        // the whole pattern: a non-capturing bracket, its alternatives, the end
        public void Run(List<List<Node>> branches)
        {
            Bracket(Op.Bra, branches, 0, null, null, -1, false);
            Emit(Op.End);
        }

        // Fill in any forward references that are required (and hand over the code)
        public void Finish()
        {
            for (int h = _hwm.Count - 1; h >= 0; h--)
            {
                int offset = _hwm[h];
                int recno = Get(offset);
                int group = FindBracket(recno);
                if (group < 0)
                    throw new CodeError("internal error: previously-checked referenced subpattern not found", patternLength, -1);
                Put(offset, group);
            }

            Array.Resize(ref _c, _len);
            Code = _c;
        }

        // compile_regex: the bracket <opcode> with its alternatives; <header> writes what stands between the link and the first branch (the group number, the condition)
        private void Bracket(int opcode, List<List<Node>> branches, int number, CondNode? condition, BehindNode? behind, int trailingOpt, bool numbered)
        {
            int start = _len;
            Emit(opcode);
            Emit4(0);
            if (numbered)
                Emit2(number);
            if (condition is not null)
            {
                switch (condition.Kind)
                {
                    case 0:
                        Emit(Op.CRef);
                        Emit2(condition.Number());
                        break;
                    case 1:
                        Emit(Op.RRef);
                        Emit2(condition.Number() < 0 ? RRefAny : condition.Number());
                        break;
                    case 2:
                        Emit(Op.Def);
                        Slack += 2;                                               // the first pass keeps room for the number of a group
                        break;
                }
            }

            _chain.Add(start);
            int last = start;
            for (int b = 0; b < branches.Count; b++)
            {
                var items = branches[b];
                int first = 0;
                if (items.Count > 0 && items[0] is OptNode { BranchStart: true } o)
                {
                    Item(o);
                    first = 1;
                }

                int reverse = -1;
                if (behind is not null)
                {
                    Emit(Op.Reverse);
                    reverse = _len;
                    Emit4(0);
                }

                for (int k = first; k < items.Count; k++)
                    Item(items[k]);

                if (behind is not null)
                {
                    int fixedLength = FindFixedLength(last);
                    if (fixedLength < 0)
                    {
                        var (check, position) = behind.Checks[b];
                        throw new CodeError(fixedLength == -2 ? "\\C not allowed in lookbehind assertion" : "lookbehind assertion is not fixed length", position, check);
                    }

                    Put(reverse, fixedLength);
                }

                if (b + 1 < branches.Count)
                {
                    int alt = _len;
                    Emit(Op.Alt);
                    Emit4(alt - last);
                    _chain[^1] = alt;
                    last = alt;
                }
            }

            // reverse the chain of the alternatives: the links now point forwards, the ket back to the start of the bracket
            int branchLength = _len - last;
            do
            {
                int previousLength = Get(last + 1);
                Put(last + 1, branchLength);
                branchLength = previousLength;
                last -= branchLength;
            }
            while (branchLength > 0);

            int ket = _len;
            Emit(Op.Ket);
            Emit4(ket - start);
            if (trailingOpt >= 0)
            {
                Emit(Op.Opt);
                Emit(trailingOpt);
            }

            _chain.RemoveAt(_chain.Count - 1);
        }

        // one item of a branch; returns where it starts (the "previous" item of a quantifier)
        private int Item(Node node)
        {
            int start = _len;
            switch (node)
            {
                case CharNode c:
                    Emit(c.Caseless ? Op.CharNc : Op.Char);
                    Emit(c.C);
                    break;
                case SetNode s when s.NotChar >= 0:
                    Emit(Op.Not);
                    Emit(s.NotChar);
                    break;
                case SetNode s when s.TypeOp > 0:
                    Emit(s.TypeOp);
                    break;
                case SetNode s:
                    Emit(s.NClass ? Op.NClass : Op.Class);
                    for (int i = 0; i < 32; i++)
                    {
                        int bits = 0;
                        for (int k = 0; k < 8; k++)
                            if (s.Set[8 * i + k])
                                bits |= 1 << k;
                        Emit(bits);
                    }

                    break;
                case AnyNode a:
                    Emit(a.AnyByte ? Op.AnyByte : a.All ? Op.AllAny : Op.Any);
                    break;
                case NewlineSeqNode:
                    Emit(Op.AnyNl);
                    break;
                case AssertNode a:
                    Emit(a.Kind switch { '^' => Op.Circ, '$' => Op.Doll, 'A' => Op.Sod, 'G' => Op.Som, 'b' => Op.WordBoundary, 'B' => Op.NotWordBoundary, 'Z' => Op.EodN, _ => Op.Eod });
                    break;
                case KeepNode:
                    Emit(Op.SetSom);
                    break;
                case BackrefNode r:
                    Emit(Op.Ref);
                    Emit2(r.Number);
                    break;
                case NamedBackrefNode r:
                    Emit(Op.Ref);
                    Emit2(r.Number());
                    break;
                case RecurseNode r:
                    Recursion(r);
                    break;
                case CalloutNode c:
                    Emit(Op.Callout);
                    Emit(c.Number);
                    Emit4(0);                                                       // the pattern offsets of the callout (no callout function reads them)
                    Emit4(0);
                    break;
                case FailNode:
                    Emit(Op.Fail);
                    break;
                case VerbNode v:
                    Emit(v.Name switch { "ACCEPT" => Op.Accept, "COMMIT" => Op.Commit, "PRUNE" => Op.Prune, "SKIP" => Op.Skip, _ => Op.Then });
                    break;
                case BogusNode:
                    Emit(EscapeK);                                                  // PCRE 7.9 compiles the escape number of a bare \k as if it were an opcode
                    break;
                case OptNode o:
                    Emit(Op.Opt);
                    Emit(o.Ims);
                    break;
                case GroupNode { Index: > 0 } g:
                    Bracket(Op.CBra, BranchesOf(g.Inner), g.Index, null, null, g.TrailingOpt, true);
                    break;
                case GroupNode g:
                    Bracket(Op.Bra, BranchesOf(g.Inner), 0, null, null, g.TrailingOpt, false);
                    break;
                case AtomicNode a:
                    Bracket(Op.Once, BranchesOf(a.Inner), 0, null, null, a.TrailingOpt, false);
                    break;
                case LookNode l:
                    Bracket(l.Negative ? Op.AssertNot : Op.Assert, BranchesOf(l.Inner), 0, null, null, l.TrailingOpt, false);
                    break;
                case BehindNode b:
                    Bracket(b.Negative ? Op.AssertBackNot : Op.AssertBack, [.. b.Branches.Select(ItemsOf)], 0, null, b, b.TrailingOpt, false);
                    break;
                case CondNode c:
                    Bracket(Op.Cond, c.Branches, 0, c, null, c.TrailingOpt, false);
                    break;
                case RepeatNode r:
                    Repeat(r);
                    break;
                case SeqNode s:
                    foreach (var it in s.Items)
                        Item(it);
                    break;
            }

            return start;
        }

        // (?R) (?1) ...: the call is wrapped in "once" brackets
        private void Recursion(RecurseNode node)
        {
            int recno = node.Number();
            int called = 0;
            if (recno != 0)
                called = FindBracket(recno);
            if (called < 0)
            {
                if (!node.Exists(recno))
                    throw new CodeError("reference to non-existent subpattern", node.At, node.Check);
                _hwm.Add(_len + 2 + Link);                                          // forward: the group number stands in the link until the end
                CheckWorkspace(node.At + 1);
                called = recno;
            }
            else if (Get(called + 1) == 0 && CouldBeEmpty(called, _len))
            {
                throw new CodeError("recursive call could loop indefinitely", node.At, node.Check);
            }

            Emit(Op.Once);
            Emit4(2 + 2 * Link);
            Emit(Op.Recurse);
            Emit4(called);
            Emit(Op.Ket);
            Emit4(2 + 2 * Link);
        }

        // the list of the forward references has the room of the compile workspace; the library looks at it before the next item, which begins behind <position> - 1
        private void CheckWorkspace(int position)
        {
            if (_hwm.Count * Link > CompileWorkSize)
                throw new CodeError("internal error: overran compiling workspace", position, int.MaxValue - 1);
        }

        // the copy of a group for a repeat, with the forward references inside it
        private void Replicate(int previous, int len, ref int saveHwm, int shift)
        {
            int thisHwm = _hwm.Count;
            Room((long)_len + len);
            Array.Copy(_c, previous, _c, _len, len);
            for (int h = saveHwm; h < thisHwm; h++)
                _hwm.Add(_hwm[h] + shift);
            saveHwm = thisHwm;
            _len += len;
        }

        // the REPEAT code of compile_branch: <min> / <max> of the item just compiled
        private void Repeat(RepeatNode r)
        {
            int saveHwm = _hwm.Count;
            long slack = Slack;
            int previous = Item(r.Inner);
            int repeatMin = r.Min, repeatMax = r.Max == int.MaxValue ? -1 : r.Max;
            bool possessive = r.Mode == 2 || r.AutoPossessive;
            int repeatType = possessive ? 0 : r.Mode == 1 ? 1 : 0;
            int tempcode = previous;
            int opType = 0;
            int previousOp = B(previous);
            int c;

            if (previousOp is Op.Char or Op.CharNc)
            {
                c = B(_len - 1);
            }
            else if (previousOp == Op.Not)
            {
                opType = Op.NotStar - Op.Star;
                c = B(previous + 1);
            }
            else if (previousOp < Op.EodN)
            {
                opType = Op.TypeStar - Op.Star;
                c = previousOp;
            }
            else if (previousOp is Op.Class or Op.NClass or Op.XClass or Op.Ref)
            {
                if (repeatMax == 0)
                {
                    Slack += _len - previous;
                    _len = previous;
                    return;
                }

                if (repeatMin == 0 && repeatMax == -1)
                    Emit(Op.CrStar + repeatType);
                else if (repeatMin == 1 && repeatMax == -1)
                    Emit(Op.CrPlus + repeatType);
                else if (repeatMin == 0 && repeatMax == 1)
                    Emit(Op.CrQuery + repeatType);
                else
                {
                    Emit(Op.CrRange + repeatType);
                    Emit2(repeatMin);
                    Emit2(repeatMax == -1 ? 0 : repeatMax);
                }

                if (possessive)
                    Possessify(tempcode);
                return;
            }
            else if (previousOp is Op.Bra or Op.CBra or Op.Once or Op.Cond)
            {
                bool follows = RepeatBracket(r, previous, repeatMin, repeatMax, repeatType, saveHwm, Slack - slack);
                CheckWorkspace(r.Pos + 1);
                if (!follows)
                    return;
                if (possessive)
                    Possessify(tempcode);
                return;
            }
            else if (previousOp == Op.Fail)
            {
                return;
            }
            else
            {
                throw new CodeError("internal error: unexpected repeat", r.Pos, int.MaxValue - 1);
            }

            // a repeated single character, negated character or character type
            int oldcode = _len;
            _len = previous;
            if (repeatMax == 0)
            {
                Slack += oldcode - previous;
                return;
            }

            repeatType += opType;
            if (repeatMin == 0)
            {
                if (repeatMax == -1)
                    Emit(Op.Star + repeatType);
                else if (repeatMax == 1)
                    Emit(Op.Query + repeatType);
                else
                {
                    Emit(Op.Upto + repeatType);
                    Emit2(repeatMax);
                }
            }
            else if (repeatMin == 1)
            {
                if (repeatMax == -1)
                {
                    Emit(Op.Plus + repeatType);
                }
                else
                {
                    _len = oldcode;                                                 // leave the previous item in place
                    if (repeatMax == 1)
                        return;
                    Emit(Op.Upto + repeatType);
                    Emit2(repeatMax - 1);
                }
            }
            else
            {
                Emit(Op.Exact + opType);
                Emit2(repeatMin);
                if (repeatMax < 0)
                {
                    Emit(c);
                    Emit(Op.Star + repeatType);
                }
                else if (repeatMax != repeatMin)
                {
                    Emit(c);
                    repeatMax -= repeatMin;
                    if (repeatMax == 1)
                        Emit(Op.Query + repeatType);
                    else
                    {
                        Emit(Op.Upto + repeatType);
                        Emit2(repeatMax);
                    }
                }
            }

            Emit(c);
            if (possessive)
                Possessify(tempcode);
        }

        // a repeated group: false when nothing may follow (a zero maximum)
        private bool RepeatBracket(RepeatNode r, int previous, int repeatMin, int repeatMax, int repeatType, int saveHwm, long groupSlack)
        {
            int ketoffset = 0;
            int len = _len - previous;
            int bralink = -1;
            if (repeatMax == -1)
            {
                int ket = previous;
                do
                    ket += Get(ket + 1);
                while (B(ket) != Op.Ket);
                ketoffset = _len - ket;
            }

            if (repeatMin == 0)
            {
                if (repeatMax <= 1)
                {
                    AdjustRecurse(previous, 1, saveHwm);
                    Room(_len + 1L);
                    Array.Copy(_c, previous, _c, previous + 1, len);
                    _len++;
                    if (repeatMax == 0)
                    {
                        _c[previous] = (char)Op.SkipZero;
                        return false;
                    }

                    _c[previous++] = (char)(Op.BraZero + repeatType);
                }
                else
                {
                    AdjustRecurse(previous, 2 + Link, saveHwm);
                    Room(_len + 2L + Link);
                    Array.Copy(_c, previous, _c, previous + 2 + Link, len);
                    _len += 2 + Link;
                    _c[previous++] = (char)(Op.BraZero + repeatType);
                    _c[previous++] = (char)Op.Bra;
                    int offset = bralink < 0 ? 0 : previous - bralink;
                    bralink = previous;
                    Put(previous, offset);
                    previous += Link;
                }

                repeatMax--;
            }
            else
            {
                if (repeatMin > 1)
                {
                    if ((double)(repeatMin - 1) * len > int.MaxValue - 20)
                        throw new CodeError("regular expression is too large", r.Pos, -1);
                    Room((long)_len + (repeatMin - 1L) * len);
                    for (int i = 1; i < repeatMin; i++)
                    {
                        Replicate(previous, len, ref saveHwm, len);
                        Slack += groupSlack;
                    }
                }

                if (repeatMax > 0)
                    repeatMax -= repeatMin;
            }

            if (repeatMax >= 0)
            {
                if ((double)repeatMax * (len + 1.0 + 2 + 2 * Link) > int.MaxValue - 20)
                    throw new CodeError("regular expression is too large", r.Pos, -1);
                Room(_len + (long)repeatMax * (len + 1L));
                for (int i = repeatMax - 1; i >= 0; i--)
                {
                    Emit(Op.BraZero + repeatType);
                    if (i != 0)
                    {
                        Emit(Op.Bra);
                        int offset = bralink < 0 ? 0 : _len - bralink;
                        bralink = _len;
                        Emit4(offset);
                    }

                    Replicate(previous, len, ref saveHwm, len + (i != 0 ? 2 + Link : 1));
                    Slack += groupSlack;
                }

                while (bralink >= 0)
                {
                    int offset = _len - bralink + 1;
                    int bra = _len - offset;
                    int oldLink = Get(bra + 1);
                    bralink = oldLink == 0 ? -1 : bralink - oldLink;
                    Emit(Op.Ket);
                    Emit4(offset);
                    Put(bra + 1, offset);
                }
            }
            else
            {
                int ketcode = _len - ketoffset;
                int bracode = ketcode - Get(ketcode + 1);
                _c[ketcode] = (char)(Op.KetRMax + repeatType);
                if (B(bracode) != Op.Once)
                {
                    int scode = bracode;
                    do
                    {
                        if (CouldBeEmptyBranch(scode, ketcode))
                        {
                            _c[bracode] += (char)(Op.SBra - Op.Bra);
                            break;
                        }

                        scode += Get(scode + 1);
                    }
                    while (B(scode) == Op.Alt);
                }
            }

            return true;
        }

        // the possessive quantifier: a special opcode, or the whole repeated item inside "once" brackets (the recursion offsets inside it are not adjusted, as in the library)
        private void Possessify(int tempcode)
        {
            if (B(tempcode) is Op.Exact or Op.TypeExact or Op.NotExact)
                tempcode += LengthOf(B(tempcode));
            int len = _len - tempcode;
            if (len <= 0)
                return;
            int special = B(tempcode) switch
            {
                Op.Star => Op.PosStar, Op.Plus => Op.PosPlus, Op.Query => Op.PosQuery, Op.Upto => Op.PosUpto,
                Op.TypeStar => Op.TypePosStar, Op.TypePlus => Op.TypePosPlus, Op.TypeQuery => Op.TypePosQuery, Op.TypeUpto => Op.TypePosUpto,
                Op.NotStar => Op.NotPosStar, Op.NotPlus => Op.NotPosPlus, Op.NotQuery => Op.NotPosQuery, Op.NotUpto => Op.NotPosUpto,
                _ => 0,
            };
            if (special != 0)
            {
                _c[tempcode] = (char)special;
                return;
            }

            Room(_len + 1L + Link);
            Array.Copy(_c, tempcode, _c, tempcode + 1 + Link, len);
            _len += 1 + Link;
            len += 1 + Link;
            _c[tempcode] = (char)Op.Once;
            Emit(Op.Ket);
            Emit4(len);
            Put(tempcode + 1, len);
        }

        // find_recurse + adjust_recurse: the group that starts at <group> is about to move by <adjust>
        private void AdjustRecurse(int group, int adjust, int saveHwm)
        {
            int p = group;
            while (true)
            {
                int op = B(p);
                if (op == Op.End)
                    return;
                if (op != Op.Recurse)
                {
                    p += Math.Max(1, op == Op.XClass ? Get(p + 1) : LengthOf(op));
                    continue;
                }

                int h = saveHwm;
                for (; h < _hwm.Count; h++)
                    if (_hwm[h] == p + 1)
                    {
                        _hwm[h] += adjust;
                        break;
                    }

                if (h >= _hwm.Count)
                {
                    int offset = Get(p + 1);
                    if (offset >= group)
                        Put(p + 1, offset + adjust);
                }

                p += 1 + Link;
            }
        }

        // find_bracket: the capturing bracket (not one that may match empty, OP_SCBRA) with this number, or -1
        private int FindBracket(int number)
        {
            int p = 0;
            while (true)
            {
                int op = B(p);
                if (op == Op.End)
                    return -1;
                if (op == Op.CBra)
                {
                    if (Get2(p + 1 + Link) == number)
                        return p;
                    p += LengthOf(op);
                }
                else
                {
                    p += Math.Max(1, op == Op.XClass ? Get(p + 1) : LengthOf(op));
                }
            }
        }

        // first_significant_code (without options)
        private int Significant(int code, bool skipAssert)
        {
            while (true)
            {
                switch (B(code))
                {
                    case Op.Opt:
                        code += 2;
                        break;
                    case Op.AssertNot:
                    case Op.AssertBack:
                    case Op.AssertBackNot:
                        if (!skipAssert)
                            return code;
                        do
                            code += Get(code + 1);
                        while (B(code) == Op.Alt);
                        code += LengthOf(B(code));
                        break;
                    case Op.WordBoundary:
                    case Op.NotWordBoundary:
                        if (!skipAssert)
                            return code;
                        code += LengthOf(B(code));
                        break;
                    case Op.Callout:
                    case Op.CRef:
                    case Op.RRef:
                    case Op.Def:
                        code += LengthOf(B(code));
                        break;
                    default:
                        return code;
                }
            }
        }

        // could_be_empty: the current branches of the open brackets down to the called one can all match the empty string
        private bool CouldBeEmpty(int code, int endcode)
        {
            for (int i = _chain.Count - 1; i >= 0 && _chain[i] >= code; i--)
                if (!CouldBeEmptyBranch(_chain[i], endcode))
                    return false;
            return true;
        }

        private bool CouldBeEmptyBranch(int code, int endcode)
        {
            System.Runtime.CompilerServices.RuntimeHelpers.EnsureSufficientExecutionStack();
            int c;
            for (code = Significant(code + LengthOf(B(code)), true); code < endcode; code = Significant(code + LengthOf(c), true))
            {
                c = B(code);
                if (c == Op.Assert)
                {
                    do
                        code += Get(code + 1);
                    while (B(code) == Op.Alt);
                    c = B(code);
                    continue;
                }

                if (c is Op.BraZero or Op.BraMinZero or Op.SkipZero)
                {
                    code += LengthOf(c);
                    do
                        code += Get(code + 1);
                    while (B(code) == Op.Alt);
                    c = B(code);
                    continue;
                }

                if (c is Op.Bra or Op.CBra or Op.Once or Op.Cond)
                {
                    if (Get(code + 1) == 0)
                        return true;                                                // an unclosed bracket
                    if (c == Op.Cond && B(code + Get(code + 1)) != Op.Alt)
                    {
                        code += Get(code + 1);
                    }
                    else
                    {
                        bool empty = false;
                        do
                        {
                            if (!empty && CouldBeEmptyBranch(code, endcode))
                                empty = true;
                            code += Math.Max(1, Get(code + 1));
                        }
                        while (B(code) == Op.Alt);
                        if (!empty)
                            return false;
                    }

                    c = B(code);
                    continue;
                }

                switch (c)
                {
                    case Op.Class:
                    case Op.NClass:
                        switch (B(code + 33))
                        {
                            case Op.CrStar:
                            case Op.CrMinStar:
                            case Op.CrQuery:
                            case Op.CrMinQuery:
                                break;
                            case Op.CrRange:
                            case Op.CrMinRange:
                                if (Get2(code + 34) > 0)
                                    return false;
                                break;
                            default:
                                return false;
                        }

                        break;
                    case Op.Prop:
                    case Op.NotProp:
                    case Op.ExtUni:
                    case Op.NotDigit:
                    case Op.Digit:
                    case Op.NotWhitespace:
                    case Op.Whitespace:
                    case Op.NotWordchar:
                    case Op.Wordchar:
                    case Op.Any:
                    case Op.AllAny:
                    case Op.AnyByte:
                    case Op.Char:
                    case Op.CharNc:
                    case Op.Not:
                    case Op.Plus:
                    case Op.MinPlus:
                    case Op.PosPlus:
                    case Op.Exact:
                    case Op.NotPlus:
                    case Op.NotMinPlus:
                    case Op.NotPosPlus:
                    case Op.NotExact:
                    case Op.TypePlus:
                    case Op.TypeMinPlus:
                    case Op.TypePosPlus:
                    case Op.TypeExact:
                        return false;
                    case Op.Ket:
                    case Op.KetRMax:
                    case Op.KetRMin:
                    case Op.Alt:
                        return true;
                }
            }

            return true;
        }

        // find_fixedlength: the length of the branches of the group at <code>; -1 not fixed, -2 \C
        private int FindFixedLength(int code)
        {
            System.Runtime.CompilerServices.RuntimeHelpers.EnsureSufficientExecutionStack();
            int length = -1;
            int branchLength = 0;
            int cc = code + 1 + Link;
            while (true)
            {
                int d;
                int op = B(cc);
                switch (op)
                {
                    case Op.CBra:
                    case Op.Bra:
                    case Op.Once:
                    case Op.Cond:
                        d = FindFixedLength(cc + (op == Op.CBra ? 2 : 0));
                        if (d < 0)
                            return d;
                        branchLength += d;
                        do
                            cc += Get(cc + 1);
                        while (B(cc) == Op.Alt);
                        cc += 1 + Link;
                        break;
                    case Op.Alt:
                    case Op.Ket:
                    case Op.KetRMax:
                    case Op.KetRMin:
                    case Op.End:
                        if (length < 0)
                            length = branchLength;
                        else if (length != branchLength)
                            return -1;
                        if (B(cc) != Op.Alt)
                            return length;
                        cc += 1 + Link;
                        branchLength = 0;
                        break;
                    case Op.Assert:
                    case Op.AssertNot:
                    case Op.AssertBack:
                    case Op.AssertBackNot:
                        do
                            cc += Get(cc + 1);
                        while (B(cc) == Op.Alt);
                        cc += LengthOf(B(cc));
                        break;
                    case Op.Reverse:
                    case Op.CRef:
                    case Op.RRef:
                    case Op.Def:
                    case Op.Opt:
                    case Op.Callout:
                    case Op.Sod:
                    case Op.Som:
                    case Op.Eod:
                    case Op.EodN:
                    case Op.Circ:
                    case Op.Doll:
                    case Op.NotWordBoundary:
                    case Op.WordBoundary:
                        cc += LengthOf(op);
                        break;
                    case Op.Char:
                    case Op.CharNc:
                    case Op.Not:
                        branchLength++;
                        cc += 2;
                        break;
                    case Op.Exact:
                        branchLength += Get2(cc + 1);
                        cc += 4;
                        break;
                    case Op.TypeExact:
                        branchLength += Get2(cc + 1);
                        if (B(cc + 3) is Op.Prop or Op.NotProp)
                            cc += 2;
                        cc += 4;
                        break;
                    case Op.Prop:
                    case Op.NotProp:
                    case Op.NotDigit:
                    case Op.Digit:
                    case Op.NotWhitespace:
                    case Op.Whitespace:
                    case Op.NotWordchar:
                    case Op.Wordchar:
                    case Op.Any:
                    case Op.AllAny:
                        if (op is Op.Prop or Op.NotProp)
                            cc += 2;
                        branchLength++;
                        cc++;
                        break;
                    case Op.AnyByte:
                        return -2;
                    case Op.Class:
                    case Op.NClass:
                        cc += 33;
                        switch (B(cc))
                        {
                            case Op.CrStar:
                            case Op.CrMinStar:
                            case Op.CrQuery:
                            case Op.CrMinQuery:
                                return -1;
                            case Op.CrRange:
                            case Op.CrMinRange:
                                if (Get2(cc + 1) != Get2(cc + 3))
                                    return -1;
                                branchLength += Get2(cc + 1);
                                cc += 5;
                                break;
                            default:
                                branchLength++;
                                break;
                        }

                        break;
                    default:
                        return -1;
                }
            }
        }
    }

    private static List<List<Node>> BranchesOf(Node n) => n is AltNode alt ? [.. alt.Alts.Select(ItemsOf)] : [ItemsOf(n)];

    private static List<Node> ItemsOf(Node n) => n is SeqNode s ? s.Items : [n];

    // ---------------------------------------------------------------------------------------------------------------- what pcre_compile2 finds out about the compiled code

    private const int ImsCaseless = 1, ImsMultiline = 2;

    private const int ReqCaselessFlag = 0x100, ReqVaryFlag = 0x200;

    // the flags of the compiled block that pcre_dfa_exec uses to skip start positions
    private int _firstByte = -1;
    private int _reqByte = -1;
    private bool _anchored;
    private bool _startLine;
    private bool _hasCrLf;

    private void Analyse(int first, int req, bool hasCrLf, uint backrefMap)
    {
        _hasCrLf = hasCrLf;
        int options = _externalIms;
        _anchored = IsAnchored(0, ref options, 0, backrefMap);
        if (!_anchored)
        {
            if (first < 0)
                first = FirstAsserted(0, ref options, false);
            if (first >= 0)
            {
                int ch = first & 255;
                _firstByte = (first & ReqCaselessFlag) != 0 && !char.IsAsciiLetter((char)ch) ? ch : first;
            }
            else if (IsStartLine(0, 0, backrefMap))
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

    // first_significant_code on the finished code
    private int FirstSignificant(int code, ref int options, int optionBit, bool skipAssert)
    {
        while (true)
        {
            switch (Byte(_code, code))
            {
                case Op.Opt:
                    if (optionBit > 0 && (Byte(_code, code + 1) & optionBit) != (options & optionBit))
                        options = Byte(_code, code + 1);
                    code += 2;
                    break;
                case Op.AssertNot:
                case Op.AssertBack:
                case Op.AssertBackNot:
                    if (!skipAssert)
                        return code;
                    do
                        code += Get(_code, code + 1);
                    while (Byte(_code, code) == Op.Alt);
                    code += LengthOf(Byte(_code, code));
                    break;
                case Op.WordBoundary:
                case Op.NotWordBoundary:
                    if (!skipAssert)
                        return code;
                    code += LengthOf(Byte(_code, code));
                    break;
                case Op.Callout:
                case Op.CRef:
                case Op.RRef:
                case Op.Def:
                    code += LengthOf(Byte(_code, code));
                    break;
                default:
                    return code;
            }
        }
    }

    private bool IsAnchored(int code, ref int options, uint bracketMap, uint backrefMap)
    {
        System.Runtime.CompilerServices.RuntimeHelpers.EnsureSufficientExecutionStack();
        do
        {
            int scode = FirstSignificant(code + LengthOf(Byte(_code, code)), ref options, ImsMultiline, false);
            int op = Byte(_code, scode);
            if (op == Op.Bra)
            {
                if (!IsAnchored(scode, ref options, bracketMap, backrefMap))
                    return false;
            }
            else if (op == Op.CBra)
            {
                int n = Get2(_code, scode + 1 + Link);
                uint newMap = bracketMap | (n < 32 ? 1u << n : 1u);
                if (!IsAnchored(scode, ref options, newMap, backrefMap))
                    return false;
            }
            else if (op is Op.Assert or Op.Once or Op.Cond)
            {
                if (!IsAnchored(scode, ref options, bracketMap, backrefMap))
                    return false;
            }
            else if (op is Op.TypeStar or Op.TypeMinStar or Op.TypePosStar)
            {
                if (Byte(_code, scode + 1) != Op.AllAny || (bracketMap & backrefMap) != 0)
                    return false;
            }
            else if (op != Op.Sod && op != Op.Som && ((options & ImsMultiline) != 0 || op != Op.Circ))
            {
                return false;
            }

            code += Math.Max(1, Get(_code, code + 1));
        }
        while (Byte(_code, code) == Op.Alt);
        return true;
    }

    private bool IsStartLine(int code, uint bracketMap, uint backrefMap)
    {
        System.Runtime.CompilerServices.RuntimeHelpers.EnsureSufficientExecutionStack();
        int options = 0;
        do
        {
            int scode = FirstSignificant(code + LengthOf(Byte(_code, code)), ref options, 0, false);
            int op = Byte(_code, scode);
            if (op == Op.Cond)
            {
                scode += 1 + Link;
                if (Byte(_code, scode) == Op.Callout)
                    scode += LengthOf(Op.Callout);
                if (Byte(_code, scode) is Op.CRef or Op.RRef or Op.Def)
                    return false;
                if (!IsStartLine(scode, bracketMap, backrefMap))
                    return false;
                do
                    scode += Math.Max(1, Get(_code, scode + 1));
                while (Byte(_code, scode) == Op.Alt);
                scode += 1 + Link;
                scode = FirstSignificant(scode, ref options, 0, false);
                op = Byte(_code, scode);
            }

            if (op == Op.Bra)
            {
                if (!IsStartLine(scode, bracketMap, backrefMap))
                    return false;
            }
            else if (op == Op.CBra)
            {
                int n = Get2(_code, scode + 1 + Link);
                uint newMap = bracketMap | (n < 32 ? 1u << n : 1u);
                if (!IsStartLine(scode, newMap, backrefMap))
                    return false;
            }
            else if (op is Op.Assert or Op.Once)
            {
                if (!IsStartLine(scode, bracketMap, backrefMap))
                    return false;
            }
            else if (op is Op.TypeStar or Op.TypeMinStar or Op.TypePosStar)
            {
                if (Byte(_code, scode + 1) != Op.Any || (bracketMap & backrefMap) != 0)
                    return false;
            }
            else if (op != Op.Circ)
            {
                return false;
            }

            code += Math.Max(1, Get(_code, code + 1));
        }
        while (Byte(_code, code) == Op.Alt);
        return true;
    }

    private int FirstAsserted(int code, ref int options, bool inAssert)
    {
        System.Runtime.CompilerServices.RuntimeHelpers.EnsureSufficientExecutionStack();
        int c = -1;
        do
        {
            int d;
            int scode = FirstSignificant(code + 1 + Link, ref options, ImsCaseless, true);
            int op = Byte(_code, scode);
            switch (op)
            {
                default:
                    return -1;
                case Op.Bra:
                case Op.CBra:
                case Op.Assert:
                case Op.Once:
                case Op.Cond:
                    if ((d = FirstAsserted(scode, ref options, op == Op.Assert)) < 0)
                        return -1;
                    if (c < 0)
                        c = d;
                    else if (c != d)
                        return -1;
                    break;
                case Op.Exact:
                case Op.Char:
                case Op.CharNc:
                case Op.Plus:
                case Op.MinPlus:
                case Op.PosPlus:
                    if (op == Op.Exact)
                        scode += 2;
                    if (!inAssert)
                        return -1;
                    if (c < 0)
                    {
                        c = Byte(_code, scode + 1);
                        if ((options & ImsCaseless) != 0)
                            c |= ReqCaselessFlag;
                    }
                    else if (c != Byte(_code, scode + 1))
                    {
                        return -1;
                    }

                    break;
            }

            code += Math.Max(1, Get(_code, code + 1));
        }
        while (Byte(_code, code) == Op.Alt);
        return c;
    }
}
