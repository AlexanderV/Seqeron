// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
//
// The DFA matcher of this class is a port of PCRE 7.9 (pcre_dfa_exec.c, pcre_internal.h, pcre_tables.c) as bundled with EMBOSS 6.6.0 (ajax/pcre),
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
    /// <summary>
    /// The result of <c>pcre_dfa_exec</c> with the ovector of AJAX: <see cref="Code"/> is the return value (the number of matches, 0 when they do not fit the ovector, -1 no match, or a negative error code: -16 an item the
    /// DFA algorithm does not know, -17 a condition it does not know, -19 its workspace is too small, -20 a recursion found more matches than fit); <see cref="Pairs"/> are the contents of the ovector, longest first.
    /// A repeated atomic group can put the same pair into it more than once, as the library does.
    /// </summary>
    /// <param name="Code">The return value of <c>pcre_dfa_exec</c>.</param>
    /// <param name="Pairs">The matches (start, end) of the ovector, longest first.</param>
    public sealed record DfaResult(int Code, List<(int Start, int End)> Pairs)
    {
        /// <summary>The number of matches (0 for an error code).</summary>
        public int Count => Code > 0 ? Code : 0;
    }

    internal const int DfaNoMatch = -1;
    internal const int DfaUnsupportedItem = -16;
    internal const int DfaUnsupportedCondition = -17;
    internal const int DfaWorkspaceSize = -19;
    internal const int DfaRecurse = -20;

    // ajRegExecall: AJREG_OVECSIZE ints of the result vector and the workspace of dfa_regex
    private const int OvectorSize = 30, WorkspaceInts = 10000;

    /// <summary><c>pcre_dfa_exec</c> of the subject from its first character, as <c>ajRegExecall</c> calls it (no options, an ovector of 30 integers, a workspace of 10 000 integers).</summary>
    /// <param name="s">The subject.</param>
    /// <returns>The return value and the ovector.</returns>
    /// <exception cref="InvalidOperationException">The recursion of the expression does not end on this subject: the library overflows its stack and is killed.</exception>
    public DfaResult ExecDfa(string s) => new DfaRun(this, s).Exec();

    private sealed class DfaRun : Run
    {
        private struct State
        {
            public int Offset, Count, Ims, Data;
        }

        // the two state lists of one call of internal_dfa_exec and the counters of their ADD_ACTIVE / ADD_NEW macros
        private sealed class Lists(int size)
        {
            public State[] Active = new State[size], New = new State[size];
            public readonly int Size = size;
            public int ActiveCount, NewCount, NextActive, NextNew;

            public bool AddActive(int offset, int count, int ims)
            {
                if (ActiveCount++ >= Size)
                    return false;
                ref var st = ref Active[NextActive++];
                st.Offset = offset;
                st.Count = count;
                st.Ims = ims;
                return true;
            }

            public bool AddNew(int offset, int count, int ims)
            {
                if (NewCount++ >= Size)
                    return false;
                ref var st = ref New[NextNew++];
                st.Offset = offset;
                st.Count = count;
                st.Ims = ims;
                return true;
            }

            public bool AddNewData(int offset, int count, int ims, int data)
            {
                if (NewCount++ >= Size)
                    return false;
                ref var st = ref New[NextNew++];
                st.Offset = offset;
                st.Count = count;
                st.Ims = ims;
                st.Data = data;
                return true;
            }

            // a state that has just been added is taken back (the possessive quantifiers)
            public void Retract()
            {
                ActiveCount--;
                NextActive--;
            }
        }

        private readonly Stack<Lists> _small = new();                                // the state lists of the sub-calls (reused)
        private Lists? _top;                                                         // the state lists of the call of pcre_dfa_exec (reused at every start)

        public DfaRun(EmbossPcre re, string s) : base(re, s)
        {
        }

        // coptable: where the character (or the type) of a repeat stands
        private static int CharAt(int op) => op switch
        {
            Op.Char or Op.CharNc or Op.Not => 1,
            Op.Upto or Op.MinUpto or Op.Exact or Op.PosUpto or Op.NotUpto or Op.NotMinUpto or Op.NotExact or Op.NotPosUpto or Op.TypeUpto or Op.TypeMinUpto or Op.TypeExact or Op.TypePosUpto => 3,
            >= Op.Star and <= Op.TypePosUpto => 1,
            _ => 0,
        };

        private const int PropExtra = 300, AnyNlExtra = 340, HSpaceExtra = 360, VSpaceExtra = 380;

        public DfaResult Exec()
        {
            var ovector = new int[OvectorSize];
            int current = 0;
            int reqPtr = -1;
            while (true)
            {
                if (!FindStart(ref current, ref reqPtr))
                    break;

                int rc = Match(0, current, 0, ovector, OvectorSize, WorkspaceInts, _re._externalIms, 0, 0);
                if (rc != DfaNoMatch || _re._anchored)
                    return Result(rc, ovector);
                current++;
                if (current > _end)
                    break;
                current = PastCrLf(current);
            }

            return new DfaResult(DfaNoMatch, []);
        }

        private static DfaResult Result(int rc, int[] ovector)
        {
            int n = rc > 0 ? rc : rc == 0 ? OvectorSize / 2 : 0;
            var pairs = new List<(int Start, int End)>(n);
            for (int i = 0; i < n; i++)
                pairs.Add((ovector[2 * i], ovector[2 * i + 1]));
            return new DfaResult(rc, pairs);
        }

        // internal_dfa_exec
        private int Match(int thisStart, int currentSubject, int startOffset, int[] offsets, int offsetCount, int workspace, int ims, int rlevel, int recursing)
        {
            // the library keeps 8 KB of its stack per level of recursion and is killed when the stack is full
            if (!System.Runtime.CompilerServices.RuntimeHelpers.TryEnsureSufficientExecutionStack())
                throw new InvalidOperationException("The recursion of the regular expression is too deep on this sequence: the program of EMBOSS overflows its stack here and is killed.");
            int size = workspace - 2;
            size = (size - (size % 8)) / 8;
            var w = rlevel == 0 ? _top ??= new Lists(size) : _small.Count > 0 ? _small.Pop() : new Lists(size);
            int rc = Threads(w, thisStart, currentSubject, startOffset, offsets, offsetCount & -2, ims, rlevel + 1, recursing);
            if (rlevel > 0)
                _small.Push(w);
            return rc;
        }

        private int Threads(Lists w, int thisStart, int currentSubject, int startOffset, int[] offsets, int offsetCount, int ims, int rlevel, int recursing)
        {
            int matchCount = DfaNoMatch;
            w.NewCount = 0;
            w.NextNew = 0;
            w.ActiveCount = 0;
            int op0 = Byte(thisStart);
            int firstOp = thisStart + 1 + EmbossPcre.Link + (op0 is Op.CBra or Op.SCBra ? 2 : 0);
            int endCode;
            if (Byte(firstOp) == Op.Reverse)
            {
                // a look-behind: the longest branch moves back, the shorter ones wait for their start
                int maxBack = 0;
                endCode = thisStart;
                do
                {
                    int back = Link(endCode + 2 + EmbossPcre.Link);
                    if (back > maxBack)
                        maxBack = back;
                    endCode += Math.Max(1, Link(endCode + 1));
                }
                while (Byte(endCode) == Op.Alt);
                int goneBack = (long)currentSubject - maxBack < 0 ? currentSubject : maxBack;
                currentSubject -= goneBack;
                endCode = thisStart;
                do
                {
                    int back = Link(endCode + 2 + EmbossPcre.Link);
                    if (back <= goneBack)
                    {
                        int state = endCode + 2 + 2 * EmbossPcre.Link;
                        if (!w.AddNewData(-state, 0, ims, goneBack - back))
                            return DfaWorkspaceSize;
                    }

                    endCode += Math.Max(1, Link(endCode + 1));
                }
                while (Byte(endCode) == Op.Alt);
            }
            else
            {
                endCode = thisStart;
                int length = 1 + EmbossPcre.Link + (op0 is Op.CBra or Op.SCBra ? 2 : 0);
                do
                {
                    if (!w.AddNew(endCode + length, 0, ims))
                        return DfaWorkspaceSize;
                    endCode += Math.Max(1, Link(endCode + 1));
                    length = 1 + EmbossPcre.Link;
                }
                while (Byte(endCode) == Op.Alt);
            }

            int ptr = currentSubject;
            while (true)
            {
                (w.Active, w.New) = (w.New, w.Active);
                w.ActiveCount = w.NewCount;
                w.NewCount = 0;
                w.NextActive = w.ActiveCount;
                w.NextNew = 0;
                int clen, c;
                if (ptr < _end)
                {
                    clen = 1;
                    c = _s[ptr];
                }
                else
                {
                    clen = 0;
                    c = -1;
                }

                for (int i = 0; i < w.ActiveCount; i++)
                {
                    var active = w.Active;
                    int stateOffset = active[i].Offset;
                    int stateCount = active[i].Count;
                    ims = active[i].Ims;
                    if (stateOffset < 0)
                    {
                        if (active[i].Data > 0)
                        {
                            if (!w.AddNewData(stateOffset, stateCount, ims, active[i].Data - 1))
                                return DfaWorkspaceSize;
                            continue;
                        }

                        active[i].Offset = stateOffset = -stateOffset;
                    }

                    bool duplicate = false;
                    for (int j = 0; j < i; j++)
                        if (active[j].Offset == stateOffset && active[j].Count == stateCount)
                        {
                            duplicate = true;
                            break;
                        }

                    if (duplicate)
                        continue;
                    int code = stateOffset;
                    int codeValue = Byte(code);
                    int dlen = 0, d = -1;
                    int at = CharAt(codeValue);
                    if (at > 0)
                    {
                        dlen = 1;
                        d = Byte(code + at);
                        if (codeValue >= Op.TypeStar)
                        {
                            switch (d)
                            {
                                case Op.AnyByte:
                                    return DfaUnsupportedItem;
                                case Op.NotProp:
                                case Op.Prop:
                                    codeValue += PropExtra;
                                    break;
                                case Op.AnyNl:
                                    codeValue += AnyNlExtra;
                                    break;
                                case Op.NotHSpace:
                                case Op.HSpace:
                                    codeValue += HSpaceExtra;
                                    break;
                                case Op.NotVSpace:
                                case Op.VSpace:
                                    codeValue += VSpaceExtra;
                                    break;
                            }
                        }
                    }

                    bool ok = true;                                                  // false: the workspace is full
                    int count;
                    switch (codeValue)
                    {
                        case Op.Ket:
                        case Op.KetRMin:
                        case Op.KetRMax:
                            if (code != endCode)
                            {
                                ok = w.AddActive(stateOffset + 1 + EmbossPcre.Link, 0, ims);
                                if (ok && codeValue != Op.Ket)
                                    ok = w.AddActive(stateOffset - Link(code + 1), 0, ims);
                            }
                            else
                            {
                                if (matchCount < 0)
                                    matchCount = offsetCount >= 2 ? 1 : 0;
                                else if (matchCount > 0 && ++matchCount * 2 >= offsetCount)
                                    matchCount = 0;
                                int move = (matchCount == 0 ? offsetCount : matchCount * 2) - 2;
                                if (move > 0)
                                    Array.Copy(offsets, 0, offsets, 2, move);
                                if (offsetCount >= 2)
                                {
                                    offsets[0] = currentSubject;
                                    offsets[1] = ptr;
                                }
                            }

                            break;

                        case Op.Alt:
                            do
                                code += Math.Max(1, Link(code + 1));
                            while (Byte(code) == Op.Alt);
                            ok = w.AddActive(code, 0, ims);
                            break;

                        case Op.Bra:
                        case Op.SBra:
                            do
                            {
                                ok = w.AddActive(code + 1 + EmbossPcre.Link, 0, ims);
                                code += Math.Max(1, Link(code + 1));
                            }
                            while (ok && Byte(code) == Op.Alt);
                            break;

                        case Op.CBra:
                        case Op.SCBra:
                            ok = w.AddActive(code + 3 + EmbossPcre.Link, 0, ims);
                            code += Math.Max(1, Link(code + 1));
                            while (ok && Byte(code) == Op.Alt)
                            {
                                ok = w.AddActive(code + 1 + EmbossPcre.Link, 0, ims);
                                code += Math.Max(1, Link(code + 1));
                            }

                            break;

                        case Op.BraZero:
                        case Op.BraMinZero:
                            ok = w.AddActive(stateOffset + 1, 0, ims);
                            code += 1 + Link(code + 2);
                            while (Byte(code) == Op.Alt)
                                code += Math.Max(1, Link(code + 1));
                            ok = ok && w.AddActive(code + 1 + EmbossPcre.Link, 0, ims);
                            break;

                        case Op.SkipZero:
                            code += 1 + Link(code + 2);
                            while (Byte(code) == Op.Alt)
                                code += Math.Max(1, Link(code + 1));
                            ok = w.AddActive(code + 1 + EmbossPcre.Link, 0, ims);
                            break;

                        case Op.Circ:
                            if (ptr == 0 || ((ims & ImsMultiline) != 0 && ptr != _end && WasNewline(ptr)))
                                ok = w.AddActive(stateOffset + 1, 0, ims);
                            break;

                        case Op.Eod:
                            if (ptr >= _end)
                                ok = w.AddActive(stateOffset + 1, 0, ims);
                            break;

                        case Op.Opt:
                            ims = Byte(code + 1);
                            ok = w.AddActive(stateOffset + 2, 0, ims);
                            break;

                        case Op.Sod:
                            if (ptr == 0)
                                ok = w.AddActive(stateOffset + 1, 0, ims);
                            break;

                        case Op.Som:
                            if (ptr == startOffset)
                                ok = w.AddActive(stateOffset + 1, 0, ims);
                            break;

                        case Op.Any:
                            if (clen > 0 && !IsNewline(ptr))
                                ok = w.AddNew(stateOffset + 1, 0, ims);
                            break;

                        case Op.AllAny:
                            if (clen > 0)
                                ok = w.AddNew(stateOffset + 1, 0, ims);
                            break;

                        case Op.EodN:
                            if (clen == 0 || (IsNewline(ptr) && ptr == _end - _nllen))
                                ok = w.AddActive(stateOffset + 1, 0, ims);
                            break;

                        case Op.Doll:
                            if (clen == 0 || (IsNewline(ptr) && ((ims & ImsMultiline) != 0 || ptr == _end - _nllen)))
                                ok = w.AddActive(stateOffset + 1, 0, ims);
                            break;

                        case Op.Digit:
                        case Op.Whitespace:
                        case Op.Wordchar:
                            if (clen > 0 && c < 256 && TypeMatches(codeValue, c))
                                ok = w.AddNew(stateOffset + 1, 0, ims);
                            break;

                        case Op.NotDigit:
                        case Op.NotWhitespace:
                        case Op.NotWordchar:
                            if (clen > 0 && (c >= 256 || TypeMatches(codeValue, c)))
                                ok = w.AddNew(stateOffset + 1, 0, ims);
                            break;

                        case Op.WordBoundary:
                        case Op.NotWordBoundary:
                            {
                                bool left = ptr > 0 && _s[ptr - 1] < 256 && IsCtypeWord(_s[ptr - 1]);
                                bool right = clen > 0 && c < 256 && IsCtypeWord(c);
                                if ((left == right) == (codeValue == Op.NotWordBoundary))
                                    ok = w.AddActive(stateOffset + 1, 0, ims);
                                break;
                            }

                        case Op.TypePlus:
                        case Op.TypeMinPlus:
                        case Op.TypePosPlus:
                            count = stateCount;
                            if (count > 0)
                                ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0 && TypeRepeats(d, c, ptr))
                            {
                                if (count > 0 && codeValue == Op.TypePosPlus)
                                    w.Retract();
                                ok = w.AddNew(stateOffset, count + 1, ims);
                            }

                            break;

                        case Op.TypeQuery:
                        case Op.TypeMinQuery:
                        case Op.TypePosQuery:
                            ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0 && TypeRepeats(d, c, ptr))
                            {
                                if (codeValue == Op.TypePosQuery)
                                    w.Retract();
                                ok = w.AddNew(stateOffset + 2, 0, ims);
                            }

                            break;

                        case Op.TypeStar:
                        case Op.TypeMinStar:
                        case Op.TypePosStar:
                            ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0 && TypeRepeats(d, c, ptr))
                            {
                                if (codeValue == Op.TypePosStar)
                                    w.Retract();
                                ok = w.AddNew(stateOffset, 0, ims);
                            }

                            break;

                        case Op.TypeExact:
                            count = stateCount;
                            if (clen > 0 && TypeRepeats(d, c, ptr))
                                ok = ++count >= Count(code + 1) ? w.AddNew(stateOffset + 4, 0, ims) : w.AddNew(stateOffset, count, ims);
                            break;

                        case Op.TypeUpto:
                        case Op.TypeMinUpto:
                        case Op.TypePosUpto:
                            ok = w.AddActive(stateOffset + 4, 0, ims);
                            count = stateCount;
                            if (ok && clen > 0 && TypeRepeats(d, c, ptr))
                            {
                                if (codeValue == Op.TypePosUpto)
                                    w.Retract();
                                ok = ++count >= Count(code + 1) ? w.AddNew(stateOffset + 4, 0, ims) : w.AddNew(stateOffset, count, ims);
                            }

                            break;

                        // \R \v \V \h \H as repeated types: the state after a CR LF waits one character
                        case AnyNlExtra + Op.TypePlus:
                        case AnyNlExtra + Op.TypeMinPlus:
                        case AnyNlExtra + Op.TypePosPlus:
                            count = stateCount;
                            if (count > 0)
                                ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0)
                            {
                                int skip = NewlineSequence(c, ptr);
                                if (skip >= 0)
                                {
                                    if (count > 0 && codeValue == AnyNlExtra + Op.TypePosPlus)
                                        w.Retract();
                                    ok = w.AddNewData(-stateOffset, count + 1, ims, skip);
                                }
                            }

                            break;

                        case VSpaceExtra + Op.TypePlus:
                        case VSpaceExtra + Op.TypeMinPlus:
                        case VSpaceExtra + Op.TypePosPlus:
                        case HSpaceExtra + Op.TypePlus:
                        case HSpaceExtra + Op.TypeMinPlus:
                        case HSpaceExtra + Op.TypePosPlus:
                            count = stateCount;
                            if (count > 0)
                                ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0 && SpaceRepeats(d, c))
                            {
                                if (count > 0 && codeValue is VSpaceExtra + Op.TypePosPlus or HSpaceExtra + Op.TypePosPlus)
                                    w.Retract();
                                ok = w.AddNewData(-stateOffset, count + 1, ims, 0);
                            }

                            break;

                        case AnyNlExtra + Op.TypeQuery:
                        case AnyNlExtra + Op.TypeMinQuery:
                        case AnyNlExtra + Op.TypePosQuery:
                        case AnyNlExtra + Op.TypeStar:
                        case AnyNlExtra + Op.TypeMinStar:
                        case AnyNlExtra + Op.TypePosStar:
                            count = codeValue >= AnyNlExtra + Op.TypeQuery && codeValue <= AnyNlExtra + Op.TypeMinQuery || codeValue == AnyNlExtra + Op.TypePosQuery ? 2 : 0;
                            ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0)
                            {
                                int skip = NewlineSequence(c, ptr);
                                if (skip >= 0)
                                {
                                    if (codeValue is AnyNlExtra + Op.TypePosStar or AnyNlExtra + Op.TypePosQuery)
                                        w.Retract();
                                    ok = w.AddNewData(-(stateOffset + count), 0, ims, skip);
                                }
                            }

                            break;

                        case VSpaceExtra + Op.TypeQuery:
                        case VSpaceExtra + Op.TypeMinQuery:
                        case VSpaceExtra + Op.TypePosQuery:
                        case VSpaceExtra + Op.TypeStar:
                        case VSpaceExtra + Op.TypeMinStar:
                        case VSpaceExtra + Op.TypePosStar:
                        case HSpaceExtra + Op.TypeQuery:
                        case HSpaceExtra + Op.TypeMinQuery:
                        case HSpaceExtra + Op.TypePosQuery:
                        case HSpaceExtra + Op.TypeStar:
                        case HSpaceExtra + Op.TypeMinStar:
                        case HSpaceExtra + Op.TypePosStar:
                            count = codeValue is VSpaceExtra + Op.TypeQuery or VSpaceExtra + Op.TypeMinQuery or VSpaceExtra + Op.TypePosQuery
                                or HSpaceExtra + Op.TypeQuery or HSpaceExtra + Op.TypeMinQuery or HSpaceExtra + Op.TypePosQuery ? 2 : 0;
                            ok = w.AddActive(stateOffset + 2, 0, ims);
                            if (ok && clen > 0 && SpaceRepeats(d, c))
                            {
                                if (codeValue is VSpaceExtra + Op.TypePosStar or VSpaceExtra + Op.TypePosQuery or HSpaceExtra + Op.TypePosStar or HSpaceExtra + Op.TypePosQuery)
                                    w.Retract();
                                ok = w.AddNewData(-(stateOffset + count), 0, ims, 0);
                            }

                            break;

                        case AnyNlExtra + Op.TypeExact:
                        case AnyNlExtra + Op.TypeUpto:
                        case AnyNlExtra + Op.TypeMinUpto:
                        case AnyNlExtra + Op.TypePosUpto:
                            if (codeValue != AnyNlExtra + Op.TypeExact)
                                ok = w.AddActive(stateOffset + 4, 0, ims);
                            count = stateCount;
                            if (ok && clen > 0)
                            {
                                int skip = NewlineSequence(c, ptr);
                                if (skip >= 0)
                                {
                                    if (codeValue == AnyNlExtra + Op.TypePosUpto)
                                        w.Retract();
                                    ok = ++count >= Count(code + 1) ? w.AddNewData(-(stateOffset + 4), 0, ims, skip) : w.AddNewData(-stateOffset, count, ims, skip);
                                }
                            }

                            break;

                        case VSpaceExtra + Op.TypeExact:
                        case VSpaceExtra + Op.TypeUpto:
                        case VSpaceExtra + Op.TypeMinUpto:
                        case VSpaceExtra + Op.TypePosUpto:
                        case HSpaceExtra + Op.TypeExact:
                        case HSpaceExtra + Op.TypeUpto:
                        case HSpaceExtra + Op.TypeMinUpto:
                        case HSpaceExtra + Op.TypePosUpto:
                            if (codeValue is not (VSpaceExtra + Op.TypeExact or HSpaceExtra + Op.TypeExact))
                                ok = w.AddActive(stateOffset + 4, 0, ims);
                            count = stateCount;
                            if (ok && clen > 0 && SpaceRepeats(d, c))
                            {
                                if (codeValue is VSpaceExtra + Op.TypePosUpto or HSpaceExtra + Op.TypePosUpto)
                                    w.Retract();
                                ok = ++count >= Count(code + 1) ? w.AddNewData(-(stateOffset + 4), 0, ims, 0) : w.AddNewData(-stateOffset, count, ims, 0);
                            }

                            break;

                        case Op.Char:
                            if (clen > 0 && c == d)
                                ok = w.AddNew(stateOffset + dlen + 1, 0, ims);
                            break;

                        case Op.CharNc:
                            if (clen > 0 && Lcc(c) == Lcc(d))
                                ok = w.AddNew(stateOffset + 2, 0, ims);
                            break;

                        case Op.AnyNl:
                            if (clen > 0)
                            {
                                int skip = NewlineSequence(c, ptr);
                                if (skip == 0)
                                    ok = w.AddNew(stateOffset + 1, 0, ims);
                                else if (skip > 0)
                                    ok = w.AddNewData(-(stateOffset + 1), 0, ims, 1);
                            }

                            break;

                        case Op.NotVSpace:
                        case Op.VSpace:
                            if (clen > 0 && IsVSpace(c) == (codeValue == Op.VSpace))
                                ok = w.AddNew(stateOffset + 1, 0, ims);
                            break;

                        case Op.NotHSpace:
                        case Op.HSpace:
                            if (clen > 0 && IsHSpace(c) == (codeValue == Op.HSpace))
                                ok = w.AddNew(stateOffset + 1, 0, ims);
                            break;

                        case Op.Not:
                            if (clen > 0)
                            {
                                int otherd = (ims & ImsCaseless) != 0 ? Fcc(d) : d;
                                if (c != d && c != otherd)
                                    ok = w.AddNew(stateOffset + dlen + 1, 0, ims);
                            }

                            break;

                        case Op.Plus:
                        case Op.MinPlus:
                        case Op.PosPlus:
                        case Op.NotPlus:
                        case Op.NotMinPlus:
                        case Op.NotPosPlus:
                            count = stateCount;
                            if (count > 0)
                                ok = w.AddActive(stateOffset + dlen + 1, 0, ims);
                            if (ok && clen > 0 && CharRepeats(codeValue, c, d, ims))
                            {
                                if (count > 0 && codeValue is Op.PosPlus or Op.NotPosPlus)
                                    w.Retract();
                                ok = w.AddNew(stateOffset, count + 1, ims);
                            }

                            break;

                        case Op.Query:
                        case Op.MinQuery:
                        case Op.PosQuery:
                        case Op.NotQuery:
                        case Op.NotMinQuery:
                        case Op.NotPosQuery:
                            ok = w.AddActive(stateOffset + dlen + 1, 0, ims);
                            if (ok && clen > 0 && CharRepeats(codeValue, c, d, ims))
                            {
                                if (codeValue is Op.PosQuery or Op.NotPosQuery)
                                    w.Retract();
                                ok = w.AddNew(stateOffset + dlen + 1, 0, ims);
                            }

                            break;

                        case Op.Star:
                        case Op.MinStar:
                        case Op.PosStar:
                        case Op.NotStar:
                        case Op.NotMinStar:
                        case Op.NotPosStar:
                            ok = w.AddActive(stateOffset + dlen + 1, 0, ims);
                            if (ok && clen > 0 && CharRepeats(codeValue, c, d, ims))
                            {
                                if (codeValue is Op.PosStar or Op.NotPosStar)
                                    w.Retract();
                                ok = w.AddNew(stateOffset, 0, ims);
                            }

                            break;

                        case Op.Exact:
                        case Op.NotExact:
                            count = stateCount;
                            if (clen > 0 && CharRepeats(codeValue, c, d, ims))
                                ok = ++count >= Count(code + 1) ? w.AddNew(stateOffset + dlen + 3, 0, ims) : w.AddNew(stateOffset, count, ims);
                            break;

                        case Op.Upto:
                        case Op.MinUpto:
                        case Op.PosUpto:
                        case Op.NotUpto:
                        case Op.NotMinUpto:
                        case Op.NotPosUpto:
                            ok = w.AddActive(stateOffset + dlen + 3, 0, ims);
                            count = stateCount;
                            if (ok && clen > 0 && CharRepeats(codeValue, c, d, ims))
                            {
                                if (codeValue is Op.PosUpto or Op.NotPosUpto)
                                    w.Retract();
                                ok = ++count >= Count(code + 1) ? w.AddNew(stateOffset + dlen + 3, 0, ims) : w.AddNew(stateOffset, count, ims);
                            }

                            break;

                        case Op.Class:
                        case Op.NClass:
                            {
                                bool inClass = false;
                                if (clen > 0)
                                    inClass = InMap(code + 1, c, codeValue == Op.NClass);
                                int next = code + 33;
                                switch (Byte(next))
                                {
                                    case Op.CrStar:
                                    case Op.CrMinStar:
                                        ok = w.AddActive(next + 1, 0, ims);
                                        if (ok && inClass)
                                            ok = w.AddNew(stateOffset, 0, ims);
                                        break;
                                    case Op.CrPlus:
                                    case Op.CrMinPlus:
                                        count = stateCount;
                                        if (count > 0)
                                            ok = w.AddActive(next + 1, 0, ims);
                                        if (ok && inClass)
                                            ok = w.AddNew(stateOffset, count + 1, ims);
                                        break;
                                    case Op.CrQuery:
                                    case Op.CrMinQuery:
                                        ok = w.AddActive(next + 1, 0, ims);
                                        if (ok && inClass)
                                            ok = w.AddNew(next + 1, 0, ims);
                                        break;
                                    case Op.CrRange:
                                    case Op.CrMinRange:
                                        count = stateCount;
                                        if (count >= Count(next + 1))
                                            ok = w.AddActive(next + 5, 0, ims);
                                        if (ok && inClass)
                                        {
                                            int max = Count(next + 3);
                                            ok = ++count >= max && max != 0 ? w.AddNew(next + 5, 0, ims) : w.AddNew(stateOffset, count, ims);
                                        }

                                        break;
                                    default:
                                        if (inClass)
                                            ok = w.AddNew(next, 0, ims);
                                        break;
                                }

                                break;
                            }

                        case Op.Fail:
                            break;

                        case Op.Assert:
                        case Op.AssertNot:
                        case Op.AssertBack:
                        case Op.AssertBackNot:
                            {
                                int endAssert = code + Link(code + 1);
                                while (Byte(endAssert) == Op.Alt)
                                    endAssert += Math.Max(1, Link(endAssert + 1));
                                int rc = Match(code, ptr, ptr, new int[2], 2, 1000, ims, rlevel, recursing);
                                if ((rc >= 0) == (codeValue is Op.Assert or Op.AssertBack))
                                    ok = w.AddActive(endAssert + EmbossPcre.Link + 1, 0, ims);
                                break;
                            }

                        case Op.Cond:
                        case Op.SCond:
                            {
                                int codeLink = Link(code + 1);
                                if (Byte(code + EmbossPcre.Link + 1) == Op.Callout)
                                    code += LengthOf(Op.Callout);
                                int condition = Byte(code + EmbossPcre.Link + 1);
                                if (condition == Op.CRef)
                                    return DfaUnsupportedCondition;
                                if (condition == Op.Def)
                                {
                                    ok = w.AddActive(stateOffset + codeLink + EmbossPcre.Link + 1, 0, ims);
                                }
                                else if (condition == Op.RRef)
                                {
                                    if (Count(code + EmbossPcre.Link + 2) != RRefAny)
                                        return DfaUnsupportedCondition;
                                    ok = recursing > 0 ? w.AddActive(stateOffset + EmbossPcre.Link + 4, 0, ims) : w.AddActive(stateOffset + codeLink + EmbossPcre.Link + 1, 0, ims);
                                }
                                else
                                {
                                    int assertion = code + EmbossPcre.Link + 1;
                                    int endAssert = assertion + Link(assertion + 1);
                                    while (Byte(endAssert) == Op.Alt)
                                        endAssert += Math.Max(1, Link(endAssert + 1));
                                    int rc = Match(assertion, ptr, ptr, new int[1000], 1000, 1000, ims, rlevel, recursing);
                                    ok = (rc >= 0) == (condition is Op.Assert or Op.AssertBack)
                                        ? w.AddActive(endAssert + EmbossPcre.Link + 1, 0, ims)
                                        : w.AddActive(stateOffset + codeLink + EmbossPcre.Link + 1, 0, ims);
                                }

                                break;
                            }

                        case Op.Recurse:
                            {
                                var found = new int[1000];
                                int rc = Match(Link(code + 1), ptr, ptr, found, 1000, 1000, ims, rlevel, recursing + 1);
                                if (rc == 0)
                                    return DfaRecurse;
                                if (rc > 0)
                                {
                                    for (int k = rc * 2 - 2; k >= 0 && ok; k -= 2)
                                    {
                                        int chars = found[k + 1] - found[k] - ContinuationBytes(found[k], found[k + 1]);
                                        ok = chars > 0
                                            ? w.AddNewData(-(stateOffset + EmbossPcre.Link + 1), 0, ims, chars - 1)
                                            : w.AddActive(stateOffset + EmbossPcre.Link + 1, 0, ims);
                                    }
                                }
                                else if (rc != DfaNoMatch)
                                {
                                    return rc;
                                }

                                break;
                            }

                        case Op.Once:
                            {
                                var found = new int[2];
                                int rc = Match(code, ptr, ptr, found, 2, 1000, ims, rlevel, recursing);
                                if (rc >= 0)
                                {
                                    int endGroup = code;
                                    int chars = found[1] - found[0];
                                    do
                                        endGroup += Math.Max(1, Link(endGroup + 1));
                                    while (Byte(endGroup) == Op.Alt);
                                    int nextState = endGroup + EmbossPcre.Link + 1;
                                    int repeatState = Byte(endGroup) is Op.KetRMax or Op.KetRMin ? endGroup - Link(endGroup + 1) : -1;
                                    if (chars == 0)
                                    {
                                        ok = w.AddActive(nextState, 0, ims);
                                    }
                                    else if (i + 1 >= w.ActiveCount && w.NewCount == 0)
                                    {
                                        // the only thread: the subject is skipped here and now, and the list goes on with no current character
                                        ptr += chars;
                                        clen = 0;
                                        ok = w.AddNew(nextState, 0, ims);
                                        if (ok && repeatState >= 0)
                                        {
                                            w.NextActive = 0;
                                            w.ActiveCount = 0;
                                            i = -1;
                                            ok = w.AddActive(repeatState, 0, ims);
                                        }
                                    }
                                    else
                                    {
                                        chars -= ContinuationBytes(found[0], found[1]);
                                        ok = w.AddNewData(-nextState, 0, ims, chars - 1);
                                        if (ok && repeatState >= 0)
                                            ok = w.AddNewData(-repeatState, 0, ims, chars - 1);
                                    }
                                }
                                else if (rc != DfaNoMatch)
                                {
                                    return rc;
                                }

                                break;
                            }

                        case Op.Callout:
                            ok = w.AddActive(stateOffset + LengthOf(Op.Callout), 0, ims);
                            break;

                        default:
                            return DfaUnsupportedItem;
                    }

                    if (!ok)
                        return DfaWorkspaceSize;
                }

                if (w.NewCount <= 0)
                    break;
                ptr += clen;
            }

            return matchCount;
        }

        // a quirk of pcre_dfa_exec: a match of a sub-call is skipped as if it were UTF-8 also without PCRE_UTF8, so the bytes 0x80 ... 0xBF in it are not counted
        private int ContinuationBytes(int from, int to)
        {
            int n = 0;
            for (int p = from; p < to; p++)
                if (_s[p] is >= (char)0x80 and <= (char)0xbf)
                    n++;
            return n;
        }

        // a repeated type (the condition of OP_TYPEPLUS and its kind)
        private bool TypeRepeats(int type, int c, int ptr) =>
            c >= 256
                ? type is not (Op.Digit or Op.Whitespace or Op.Wordchar)
                : (type != Op.Any || !IsNewline(ptr)) && TypeMatches(type, c);

        // a repeated character or negated character: caseless from the options at run time
        private static bool CharRepeats(int op, int c, int d, int ims)
        {
            bool same = c == d || ((ims & ImsCaseless) != 0 && c == Fcc(d));
            return same == (op < Op.NotStar);
        }

        private static bool SpaceRepeats(int type, int c) => type switch
        {
            Op.VSpace => IsVSpace(c),
            Op.NotVSpace => !IsVSpace(c),
            Op.HSpace => IsHSpace(c),
            _ => !IsHSpace(c),
        };

        // \R at <ptr>: -1 no newline sequence, else the number of further characters (1 for CR LF)
        private int NewlineSequence(int c, int ptr) => c switch
        {
            0x0b or 0x0c or 0x85 => _bsrAnyCrlf ? -1 : 0,
            0x0a => 0,
            0x0d => ptr + 1 < _end && _s[ptr + 1] == 0x0a ? 1 : 0,
            _ => -1,
        };
    }
}
