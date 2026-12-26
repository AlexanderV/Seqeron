// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
//
// The backtracking matcher and what both matchers share are a port of PCRE 7.9 (pcre_exec.c, pcre_internal.h, pcre_newline.c) as bundled with EMBOSS 6.6.0 (ajax/pcre),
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

using Seqeron.Genomics.Analysis;

public sealed partial class EmbossPcre
{
    // ---------------------------------------------------------------------------------------------------------------- what pcre_exec and pcre_dfa_exec share

    // REQ_BYTE_MAX: the required byte is looked for only when the rest of the subject is shorter
    private const int ReqByteMax = 1000;

    /// <summary>One search: the subject, the newline convention, the character tables and the start optimizations of the two matchers.</summary>
    private abstract class Run
    {
        protected const int LinkSize = EmbossPcre.Link;
        protected readonly EmbossPcre _re;
        protected readonly char[] _code;
        protected readonly string _s;
        protected readonly int _end;
        protected readonly bool _anyNewline, _anyType, _bsrAnyCrlf;
        protected readonly int _nl0, _nl1;
        protected int _nllen;
        private readonly int _first, _req, _req2;
        private readonly bool _firstCaseless, _reqCaseless;

        protected Run(EmbossPcre re, string s)
        {
            _re = re;
            _code = re._code;
            _s = s;
            _end = s.Length;
            _bsrAnyCrlf = re._bsrAnyCrlf;
            switch (re._newline)
            {
                case 1:
                    (_nl0, _nllen) = ('\r', 1);
                    break;
                case 2:
                    (_nl0, _nl1, _nllen) = ('\r', '\n', 2);
                    break;
                case 3:
                    _anyType = _anyNewline = true;
                    break;
                case 4:
                    _anyType = true;
                    break;
                default:
                    (_nl0, _nllen) = ('\n', 1);
                    break;
            }

            _firstCaseless = re._firstByte >= 0 && (re._firstByte & ReqCaselessFlag) != 0;
            _first = re._firstByte >= 0 ? re._firstByte & 255 : -1;
            if (_firstCaseless)
                _first = Lcc(_first);
            _reqCaseless = re._reqByte >= 0 && (re._reqByte & ReqCaselessFlag) != 0;
            _req = re._reqByte >= 0 ? re._reqByte & 255 : -1;
            _req2 = _req >= 0 ? Fcc(_req) : -1;
        }

        // IS_NEWLINE (and _pcre_is_newline, which leaves the length of the newline it found)
        protected bool IsNewline(int p)
        {
            if (_anyType)
            {
                if (p >= _end)
                    return false;
                char c = _s[p];
                if (c == '\r')
                {
                    _nllen = p < _end - 1 && _s[p + 1] == '\n' ? 2 : 1;
                    return true;
                }

                if (c == '\n' || (_anyNewline && c is '\u000b' or '\u000c' or '\u0085'))
                {
                    _nllen = 1;
                    return true;
                }

                return false;
            }

            return p <= _end - _nllen && _s[p] == _nl0 && (_nllen == 1 || _s[p + 1] == _nl1);
        }

        // WAS_NEWLINE (and _pcre_was_newline)
        protected bool WasNewline(int p)
        {
            if (_anyType)
            {
                if (p <= 0)
                    return false;
                char c = _s[p - 1];
                if (c == '\n')
                {
                    _nllen = p - 1 > 0 && _s[p - 2] == '\r' ? 2 : 1;
                    return true;
                }

                if (c == '\r' || (_anyNewline && c is '\u000b' or '\u000c' or '\u0085'))
                {
                    _nllen = 1;
                    return true;
                }

                return false;
            }

            return p >= _nllen && _s[p - _nllen] == _nl0 && (_nllen == 1 || _s[p - _nllen + 1] == _nl1);
        }

        // the character tables of the build (the C locale)
        protected static int Lcc(int c) => c is >= 'A' and <= 'Z' ? c + 32 : c;

        protected static int Fcc(int c) => c is >= 'A' and <= 'Z' ? c + 32 : c is >= 'a' and <= 'z' ? c - 32 : c;

        protected static bool IsDigit(int c) => c is >= '0' and <= '9';

        protected static bool IsCtypeSpace(int c) => c is 9 or 10 or 12 or 13 or 32;

        protected static bool IsCtypeWord(int c) => c < 128 && (char.IsAsciiLetterOrDigit((char)c) || c == '_');

        // ((ctypes[c] & toptable1[type]) ^ toptable2[type]) != 0 for the types (\d \D \s \S \w \W, any)
        protected static bool TypeMatches(int type, int c) => type switch
        {
            Op.NotDigit => !IsDigit(c),
            Op.Digit => IsDigit(c),
            Op.NotWhitespace => !IsCtypeSpace(c),
            Op.Whitespace => IsCtypeSpace(c),
            Op.NotWordchar => !IsCtypeWord(c),
            Op.Wordchar => IsCtypeWord(c),
            Op.Any or Op.AllAny => true,
            _ => false,
        };

        protected static bool IsHSpace(int c) => c is 0x09 or 0x20 or 0xa0;

        protected static bool IsVSpace(int c) => c is 0x0a or 0x0b or 0x0c or 0x0d or 0x85;

        protected int Byte(int i) => (uint)i < (uint)_code.Length ? _code[i] : 0;

        protected int Link(int i) => (Byte(i) << 24) | (Byte(i + 1) << 16) | (Byte(i + 2) << 8) | Byte(i + 3);

        protected int Count(int i) => (Byte(i) << 8) | Byte(i + 1);

        // the 32 bytes of the bit map of a class at <map> (a character above 255 does not exist in the library: it belongs to the negated classes)
        protected bool InMap(int map, int c, bool negated) => c > 255 ? negated : (Byte(map + c / 8) & (1 << (c & 7))) != 0;

        /// <summary>The start optimizations before a match is tried at <paramref name="current"/> (the first byte or the start of a line, then the required byte): false when the rest of the subject cannot match.</summary>
        protected bool FindStart(ref int current, ref int requiredAt)
        {
            if (_first >= 0)
            {
                if (_firstCaseless)
                    while (current < _end && Lcc(_s[current]) != _first)
                        current++;
                else
                    while (current < _end && _s[current] != _first)
                        current++;
            }
            else if (_re._startLine && current > 0)
            {
                while (current < _end && !WasNewline(current))
                    current++;
                if (_s[current - 1] == '\r' && _anyType && current < _end && _s[current] == '\n')
                    current++;
            }

            if (_req >= 0 && _end - current < ReqByteMax)
            {
                int p = current + (_first >= 0 ? 1 : 0);
                if (p > requiredAt)
                {
                    while (p < _end)
                    {
                        int pp = _s[p++];
                        if (pp == _req || (_reqCaseless && pp == _req2))
                        {
                            p--;
                            break;
                        }
                    }

                    if (p >= _end)
                        return false;
                    requiredAt = p;
                }
            }

            return true;
        }

        // the next start never splits a CRLF of a CRLF convention when the expression has no explicit CR or LF
        protected int PastCrLf(int current) =>
            current > 0 && current < _end && _s[current - 1] == '\r' && _s[current] == '\n' && !_re._hasCrLf && (_anyType || _nllen == 2) ? current + 1 : current;
    }

    // ---------------------------------------------------------------------------------------------------------------- pcre_exec

    /// <summary>
    /// <c>pcre_exec</c> of the subject <paramref name="s"/> from its first character, as <c>ajRegExecC</c> calls it (no options, no study data, an ovector of 30 integers): the first match found in the order of Perl, or null when there is none
    /// (also when the library gives up at its match limit of 10 000 000 calls).
    /// </summary>
    /// <param name="s">The subject.</param>
    /// <returns>The offset and the length of the match.</returns>
    /// <exception cref="InvalidOperationException">The library does not come back with a defined result on this subject: its recursion overflows the stack, its search does not end, or the compiled code of a bare <c>\k</c> is not an instruction.</exception>
    public Match? Exec(string s) => new ExecRun(this, s).Exec();

    /// <summary><see cref="Exec(string)"/> with the first captured string (<c>ajRegSubI(prog, 1)</c>): empty when the first group captured nothing or there is no match.</summary>
    public Match? Exec(string s, out string group)
    {
        var run = new ExecRun(this, s);
        var match = run.Exec();
        group = match is null ? "" : run.Captured(1);
        return match;
    }

    private sealed class ExecRun : Run
    {
        // the results of match(): 1, 0, the verbs and the errors
        private const int Matched = 1, Failed = 0, Commit = -999, Prune = -998, Skip = -997, Then = -996, ErrorUnknownOpcode = -5, ErrorMatchLimit = -8, ErrorRecursionLimit = -21;

        private const int MatchLimit = 10000000, ConditionAssertion = 1, EmptyCheckedGroup = 2;         // match_condassert, match_cbegroup

        // rep_min and rep_max of the codes of *, *?, +, +?, ?, ??
        private static readonly int[] RepeatMin = [0, 0, 1, 1, 0, 0], RepeatMax = [int.MaxValue, int.MaxValue, int.MaxValue, int.MaxValue, 1, 1];

        // eptrblock: where the current iteration of a group that may match the empty string started
        private sealed record Iteration(int Start, Iteration? Previous);

        // recursion_info
        private sealed record Recursion(int Group, int AfterCall, int[] Captures, int SaveStart, Recursion? Previous);

        private readonly int[] _ovector;                                             // the captures, and behind them the starts of the open groups
        private readonly int _offsetMax;                                             // captures with a number from here on are not kept
        private Recursion? _recursion;
        private int _endMatch, _endOffsetTop, _startMatch, _calls, _ticks;

        public ExecRun(EmbossPcre re, string s) : base(re, s)
        {
            int count = OvectorSize;
            if (re._topBackref > 0 && re._topBackref >= count / 3)
                count = re._topBackref * 3 + 3;
            _ovector = new int[count];
            _offsetMax = 2 * count / 3;
        }

        // the text a group captured in the match that was found
        public string Captured(int number)
        {
            int offset = 2 * number;
            return offset < _endOffsetTop && offset < _offsetMax && _ovector[offset] >= 0 ? _s[_ovector[offset].._ovector[offset + 1]] : "";
        }

        public Match? Exec()
        {
            int current = 0, requiredAt = -1;
            int reset = 2 + _re._topBracket * 2;
            if (reset > OvectorSize)
                reset = _ovector.Length;
            for (int i = _ovector.Length - 1; i >= _ovector.Length - reset / 2 + 1; i--)
                _ovector[i] = -1;
            HashSet<(int, int)>? returns = null;
            while (true)
            {
                AlignmentCancellation.ThrowIfRequested();
                Array.Fill(_ovector, -1, 0, reset);
                if (!FindStart(ref current, ref requiredAt))
                    return null;
                _startMatch = current;
                _calls = 0;
                int rc = MatchFrom(current, 0, current, 2, _re._externalIms, null, 0, 0);
                int next;
                switch (rc)
                {
                    case Matched:
                        return new Match(_startMatch, _endMatch - _startMatch);
                    case Failed or Prune or Then:
                        next = current + 1;
                        break;
                    case Skip:
                        next = _startMatch;
                        break;
                    default:                                                         // (*COMMIT) and the errors: ajRegExecC finds nothing
                        return null;
                }

                // (*SKIP) can send the search back: a search that comes to the same state again never ends
                if (next <= current && !(returns ??= []).Add((next, requiredAt)))
                    throw new InvalidOperationException("The search of pcre_exec with (*SKIP) does not end on this subject: the program of EMBOSS loops here.");
                current = next;
                if (_re._anchored || current > _end)
                    return null;
                current = PastCrLf(current);
            }
        }

        private static InvalidOperationException Killed(string why) => new(why + ": the program of EMBOSS is killed here and has no defined result.");

        // match()
        private int MatchFrom(int eptr, int ecode, int mstart, int offsetTop, int ims, Iteration? iterations, int flags, int depth)
        {
            if (!System.Runtime.CompilerServices.RuntimeHelpers.TryEnsureSufficientExecutionStack())
                throw Killed("The recursion of the regular expression is too deep on this sequence");
            int rrc;
        tailRecurse:
            if (_calls++ >= MatchLimit)
                return ErrorMatchLimit;
            if (depth >= MatchLimit)
                return ErrorRecursionLimit;
            if ((++_ticks & 0xffff) == 0)
                AlignmentCancellation.ThrowIfRequested();
            int originalIms = ims;
            if ((flags & EmptyCheckedGroup) != 0)
                iterations = new Iteration(eptr, iterations);
            while (true)
            {
                int op = Byte(ecode);
                switch (op)
                {
                    case Op.Fail:
                        return Failed;
                    case Op.Prune:
                    case Op.Commit:
                    case Op.Skip:
                    case Op.Then:
                        rrc = MatchFrom(eptr, ecode + LengthOf(op), mstart, offsetTop, ims, iterations, flags, depth + 1);
                        if (rrc != Failed)
                            return rrc;
                        if (op == Op.Skip)
                            _startMatch = eptr;                                      // the start to go on from
                        return op == Op.Prune ? Prune : op == Op.Commit ? Commit : op == Op.Skip ? Skip : Then;

                    case Op.CBra:
                    case Op.SCBra:
                        {
                            int number = Count(ecode + 1 + LinkSize);
                            int offset = number << 1;
                            if (offset >= _offsetMax)
                                goto case Op.Bra;                                    // no room for the capture: an ordinary bracket
                            int save1 = _ovector[offset], save2 = _ovector[offset + 1], save3 = _ovector[_ovector.Length - number];
                            _ovector[_ovector.Length - number] = eptr;
                            flags = op == Op.SCBra ? EmptyCheckedGroup : 0;
                            do
                            {
                                rrc = MatchFrom(eptr, ecode + LengthOf(Byte(ecode)), mstart, offsetTop, ims, iterations, flags, depth + 1);
                                if (rrc != Failed && rrc != Then)
                                    return rrc;
                                ecode += Link(ecode + 1);
                            }
                            while (Byte(ecode) == Op.Alt);
                            _ovector[offset] = save1;
                            _ovector[offset + 1] = save2;
                            _ovector[_ovector.Length - number] = save3;
                            return Failed;
                        }

                    case Op.Bra:
                    case Op.SBra:
                        flags = op >= Op.SBra ? EmptyCheckedGroup : 0;
                        while (true)
                        {
                            if (Byte(ecode + Link(ecode + 1)) != Op.Alt)              // the last alternative
                            {
                                if (flags == 0)
                                {
                                    ecode += LengthOf(Byte(ecode));
                                    goto tailRecurse;
                                }

                                return MatchFrom(eptr, ecode + LengthOf(Byte(ecode)), mstart, offsetTop, ims, iterations, flags, depth + 1);
                            }

                            rrc = MatchFrom(eptr, ecode + LengthOf(Byte(ecode)), mstart, offsetTop, ims, iterations, flags, depth + 1);
                            if (rrc != Failed && rrc != Then)
                                return rrc;
                            ecode += Link(ecode + 1);
                        }

                    case Op.Cond:
                    case Op.SCond:
                        {
                            int codeLink = Link(ecode + 1);
                            if (Byte(ecode + LinkSize + 1) == Op.Callout)
                                ecode += LengthOf(Op.Callout);
                            int kind = Byte(ecode + LinkSize + 1);
                            bool condition = false;
                            if (kind == Op.RRef)
                            {
                                int number = Count(ecode + LinkSize + 2);
                                condition = _recursion is not null && (number == RRefAny || number == _recursion.Group);
                                ecode += condition ? 3 : Link(ecode + 1);
                            }
                            else if (kind == Op.CRef)
                            {
                                int offset = Count(ecode + LinkSize + 2) << 1;
                                condition = offset < offsetTop && _ovector[offset] >= 0;
                                ecode += condition ? 3 : Link(ecode + 1);
                            }
                            else if (kind == Op.Def)
                            {
                                ecode += Link(ecode + 1);
                            }
                            else
                            {
                                rrc = MatchFrom(eptr, ecode + 1 + LinkSize, mstart, offsetTop, ims, null, ConditionAssertion, depth + 1);
                                if (rrc == Matched)
                                {
                                    condition = true;
                                    ecode += 1 + LinkSize + Link(ecode + LinkSize + 2);
                                    while (Byte(ecode) == Op.Alt)
                                        ecode += Link(ecode + 1);
                                }
                                else if (rrc != Failed && rrc != Then)
                                {
                                    return rrc;
                                }
                                else
                                {
                                    ecode += codeLink;
                                }
                            }

                            if (condition || Byte(ecode) == Op.Alt)
                            {
                                ecode += 1 + LinkSize;
                                if (op == Op.SCond)
                                    return MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, EmptyCheckedGroup, depth + 1);
                                flags = 0;
                                goto tailRecurse;
                            }

                            ecode += 1 + LinkSize;
                            break;
                        }

                    case Op.Accept:
                    case Op.End:
                        if (_recursion is { Group: 0 } whole)                        // the end of a (?R) recursion
                        {
                            _recursion = whole.Previous;
                            whole.Captures.CopyTo(_ovector, 0);
                            mstart = whole.SaveStart;
                            ims = originalIms;
                            ecode = whole.AfterCall;
                            break;
                        }

                        _endMatch = eptr;
                        _endOffsetTop = offsetTop;
                        _startMatch = mstart;
                        return Matched;

                    case Op.Opt:
                        ims = Byte(ecode + 1);
                        ecode += 2;
                        break;

                    case Op.Assert:
                    case Op.AssertBack:
                        do
                        {
                            rrc = MatchFrom(eptr, ecode + 1 + LinkSize, mstart, offsetTop, ims, null, 0, depth + 1);
                            if (rrc == Matched)
                                break;
                            if (rrc != Failed && rrc != Then)
                                return rrc;
                            ecode += Link(ecode + 1);
                        }
                        while (Byte(ecode) == Op.Alt);
                        if (Byte(ecode) == Op.Ket)
                            return Failed;
                        if ((flags & ConditionAssertion) != 0)
                            return Matched;
                        do
                            ecode += Link(ecode + 1);
                        while (Byte(ecode) == Op.Alt);
                        ecode += 1 + LinkSize;
                        offsetTop = _endOffsetTop;
                        break;

                    case Op.AssertNot:
                    case Op.AssertBackNot:
                        do
                        {
                            rrc = MatchFrom(eptr, ecode + 1 + LinkSize, mstart, offsetTop, ims, null, 0, depth + 1);
                            if (rrc == Matched)
                                return Failed;
                            if (rrc != Failed && rrc != Then)
                                return rrc;
                            ecode += Link(ecode + 1);
                        }
                        while (Byte(ecode) == Op.Alt);
                        if ((flags & ConditionAssertion) != 0)
                            return Matched;
                        ecode += 1 + LinkSize;
                        break;

                    case Op.Reverse:
                        eptr -= Link(ecode + 1);
                        if (eptr < 0)
                            return Failed;
                        ecode += 1 + LinkSize;
                        break;

                    case Op.Callout:                                                 // no callout function is set
                        ecode += LengthOf(Op.Callout);
                        break;

                    case Op.Recurse:
                        {
                            int called = Link(ecode + 1);
                            ecode += 1 + LinkSize;
                            var frame = new Recursion(called == 0 ? 0 : Count(called + 1 + LinkSize), ecode, (int[])_ovector.Clone(), mstart, _recursion);
                            _recursion = frame;
                            mstart = eptr;
                            flags = Byte(called) >= Op.SBra ? EmptyCheckedGroup : 0;
                            do
                            {
                                rrc = MatchFrom(eptr, called + LengthOf(Byte(called)), mstart, offsetTop, ims, iterations, flags, depth + 1);
                                if (rrc == Matched)
                                {
                                    _recursion = frame.Previous;
                                    return Matched;
                                }

                                if (rrc != Failed && rrc != Then)
                                    return rrc;
                                _recursion = frame;
                                frame.Captures.CopyTo(_ovector, 0);
                                called += Link(called + 1);
                            }
                            while (Byte(called) == Op.Alt);
                            _recursion = frame.Previous;
                            return Failed;
                        }

                    case Op.Once:
                        {
                            int previous = ecode, savedEptr = eptr;
                            do
                            {
                                rrc = MatchFrom(eptr, ecode + 1 + LinkSize, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                if (rrc == Matched)
                                    break;
                                if (rrc != Failed && rrc != Then)
                                    return rrc;
                                ecode += Link(ecode + 1);
                            }
                            while (Byte(ecode) == Op.Alt);
                            if (Byte(ecode) != Op.Once && Byte(ecode) != Op.Alt)
                                return Failed;
                            do
                                ecode += Link(ecode + 1);
                            while (Byte(ecode) == Op.Alt);
                            offsetTop = _endOffsetTop;
                            eptr = _endMatch;
                            if (Byte(ecode) == Op.Ket || eptr == savedEptr)
                            {
                                ecode += 1 + LinkSize;
                                break;
                            }

                            // as the library: the byte read as the new options is the last byte of the link of the ket (ecode[4])
                            if (Byte(ecode + 1 + LinkSize) == Op.Opt)
                                ims = (ims & ~7) | Byte(ecode + 4);
                            if (Byte(ecode) == Op.KetRMin)
                            {
                                rrc = MatchFrom(eptr, ecode + 1 + LinkSize, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                if (rrc != Failed)
                                    return rrc;
                                ecode = previous;
                                flags = 0;
                                goto tailRecurse;
                            }

                            rrc = MatchFrom(eptr, previous, mstart, offsetTop, ims, iterations, EmptyCheckedGroup, depth + 1);
                            if (rrc != Failed)
                                return rrc;
                            ecode += 1 + LinkSize;
                            flags = 0;
                            goto tailRecurse;
                        }

                    case Op.Alt:
                        do
                            ecode += Link(ecode + 1);
                        while (Byte(ecode) == Op.Alt);
                        break;

                    case Op.BraZero:
                        {
                            int next = ecode + 1;
                            rrc = MatchFrom(eptr, next, mstart, offsetTop, ims, iterations, 0, depth + 1);
                            if (rrc != Failed)
                                return rrc;
                            do
                                next += Link(next + 1);
                            while (Byte(next) == Op.Alt);
                            ecode = next + 1 + LinkSize;
                            break;
                        }

                    case Op.BraMinZero:
                        {
                            int next = ecode + 1;
                            do
                                next += Link(next + 1);
                            while (Byte(next) == Op.Alt);
                            rrc = MatchFrom(eptr, next + 1 + LinkSize, mstart, offsetTop, ims, iterations, 0, depth + 1);
                            if (rrc != Failed)
                                return rrc;
                            ecode++;
                            break;
                        }

                    case Op.SkipZero:
                        {
                            int next = ecode + 1;
                            do
                                next += Link(next + 1);
                            while (Byte(next) == Op.Alt);
                            ecode = next + 1 + LinkSize;
                            break;
                        }

                    case Op.Ket:
                    case Op.KetRMin:
                    case Op.KetRMax:
                        {
                            int previous = ecode - Link(ecode + 1);
                            int open = Byte(previous);
                            int savedEptr = -1;
                            if (open >= Op.SBra)
                            {
                                if (iterations is null)
                                    throw Killed("The library reads an iteration that was not recorded");
                                savedEptr = iterations.Start;
                                iterations = iterations.Previous;
                            }

                            if (open is Op.Assert or Op.AssertNot or Op.AssertBack or Op.AssertBackNot or Op.Once)
                            {
                                _endMatch = eptr;
                                _endOffsetTop = offsetTop;
                                return Matched;
                            }

                            if (open is Op.CBra or Op.SCBra)
                            {
                                int number = Count(previous + 1 + LinkSize);
                                int offset = number << 1;
                                if (offset < _offsetMax)
                                {
                                    _ovector[offset] = _ovector[_ovector.Length - number];
                                    _ovector[offset + 1] = eptr;
                                    if (offsetTop <= offset)
                                        offsetTop = offset + 2;
                                }

                                if (_recursion is { } call && call.Group == number)
                                {
                                    _recursion = call.Previous;
                                    mstart = call.SaveStart;
                                    call.Captures.CopyTo(_ovector, 0);
                                    ecode = call.AfterCall;
                                    ims = originalIms;
                                    break;
                                }
                            }

                            ims = originalIms;
                            if (Byte(ecode) == Op.Ket || eptr == savedEptr)
                            {
                                ecode += 1 + LinkSize;
                                break;
                            }

                            flags = open >= Op.SBra ? EmptyCheckedGroup : 0;
                            if (Byte(ecode) == Op.KetRMin)
                            {
                                rrc = MatchFrom(eptr, ecode + 1 + LinkSize, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                if (rrc != Failed)
                                    return rrc;
                                if (flags != 0)
                                    return MatchFrom(eptr, previous, mstart, offsetTop, ims, iterations, flags, depth + 1);
                                ecode = previous;
                                goto tailRecurse;
                            }

                            rrc = MatchFrom(eptr, previous, mstart, offsetTop, ims, iterations, flags, depth + 1);
                            if (rrc != Failed)
                                return rrc;
                            ecode += 1 + LinkSize;
                            flags = 0;
                            goto tailRecurse;
                        }

                    case Op.Circ:
                        if ((ims & ImsMultiline) != 0)
                        {
                            if (eptr != 0 && (eptr == _end || !WasNewline(eptr)))
                                return Failed;
                            ecode++;
                            break;
                        }

                        goto case Op.Sod;

                    case Op.Sod:
                    case Op.Som:
                        if (eptr != 0)
                            return Failed;
                        ecode++;
                        break;

                    case Op.SetSom:
                        mstart = eptr;
                        ecode++;
                        break;

                    case Op.Doll:
                        if ((ims & ImsMultiline) != 0)
                        {
                            if (eptr < _end && !IsNewline(eptr))
                                return Failed;
                            ecode++;
                            break;
                        }

                        goto case Op.EodN;

                    case Op.Eod:
                        if (eptr < _end)
                            return Failed;
                        ecode++;
                        break;

                    case Op.EodN:
                        if (eptr != _end && (!IsNewline(eptr) || eptr != _end - _nllen))
                            return Failed;
                        ecode++;
                        break;

                    case Op.NotWordBoundary:
                    case Op.WordBoundary:
                        {
                            bool before = eptr != 0 && IsCtypeWord(_s[eptr - 1]);
                            bool after = eptr < _end && IsCtypeWord(_s[eptr]);
                            if ((before == after) == (op == Op.WordBoundary))
                                return Failed;
                            ecode++;
                            break;
                        }

                    case Op.Any:
                        if (IsNewline(eptr))
                            return Failed;
                        goto case Op.AllAny;

                    case Op.AllAny:
                    case Op.AnyByte:
                        if (eptr++ >= _end)
                            return Failed;
                        ecode++;
                        break;

                    case Op.NotDigit:
                    case Op.Digit:
                    case Op.NotWhitespace:
                    case Op.Whitespace:
                    case Op.NotWordchar:
                    case Op.Wordchar:
                    case Op.AnyNl:
                    case Op.NotHSpace:
                    case Op.HSpace:
                    case Op.NotVSpace:
                    case Op.VSpace:
                        if (eptr >= _end || !One(op, ref eptr))
                            return Failed;
                        ecode++;
                        break;

                    case Op.Ref:
                        {
                            int offset = Count(ecode + 1) << 1;
                            ecode += 3;
                            int length = offset >= offsetTop || _ovector[offset] < 0 ? _end - eptr + 1 : _ovector[offset + 1] - _ovector[offset];
                            if (!Quantifier(ref ecode, out int min, out int max, out bool minimize))
                            {
                                if (!SameAsGroup(offset, eptr, length, ims))
                                    return Failed;
                                eptr += length;
                                break;
                            }

                            if (length == 0)
                                break;
                            for (int i = 0; i < min; i++)
                            {
                                if (!SameAsGroup(offset, eptr, length, ims))
                                    return Failed;
                                eptr += length;
                            }

                            if (min == max)
                                break;
                            if (minimize)
                            {
                                for (int i = min; ; i++)
                                {
                                    rrc = MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                    if (rrc != Failed)
                                        return rrc;
                                    if (i >= max || !SameAsGroup(offset, eptr, length, ims))
                                        return Failed;
                                    eptr += length;
                                }
                            }

                            int first = eptr;
                            for (int i = min; i < max && SameAsGroup(offset, eptr, length, ims); i++)
                                eptr += length;
                            while (eptr >= first)
                            {
                                rrc = MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                if (rrc != Failed)
                                    return rrc;
                                eptr -= length;
                            }

                            return Failed;
                        }

                    case Op.Class:
                    case Op.NClass:
                        {
                            int map = ecode + 1;
                            bool negated = op == Op.NClass;
                            ecode += 33;
                            Quantifier(ref ecode, out int min, out int max, out bool minimize);
                            for (int i = 0; i < min; i++)
                                if (eptr >= _end || !InMap(map, _s[eptr++], negated))
                                    return Failed;
                            if (min == max)
                                break;
                            if (minimize)
                            {
                                for (int i = min; ; i++)
                                {
                                    rrc = MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                    if (rrc != Failed)
                                        return rrc;
                                    if (i >= max || eptr >= _end || !InMap(map, _s[eptr++], negated))
                                        return Failed;
                                }
                            }

                            int first = eptr;
                            for (int i = min; i < max && eptr < _end && InMap(map, _s[eptr], negated); i++)
                                eptr++;
                            while (eptr >= first)
                            {
                                rrc = MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                if (rrc != Failed)
                                    return rrc;
                                eptr--;
                            }

                            return Failed;
                        }

                    case Op.Char:
                        if (_end - eptr < 1 || Byte(ecode + 1) != _s[eptr++])
                            return Failed;
                        ecode += 2;
                        break;

                    case Op.CharNc:
                        if (_end - eptr < 1 || Lcc(Byte(ecode + 1)) != Lcc(_s[eptr++]))
                            return Failed;
                        ecode += 2;
                        break;

                    case Op.Not:
                        {
                            if (eptr >= _end)
                                return Failed;
                            int c = _s[eptr++];
                            int not = Byte(ecode + 1);
                            if ((ims & ImsCaseless) != 0 ? Lcc(not) == Lcc(c) : not == c)
                                return Failed;
                            ecode += 2;
                            break;
                        }

                    case >= Op.Star and <= Op.PosUpto:                               // a repeated character
                    case >= Op.NotStar and <= Op.NotPosUpto:                         // a repeated negated character
                    case >= Op.TypeStar and <= Op.TypePosUpto:                       // a repeated type
                        {
                            bool negated = op is >= Op.NotStar and <= Op.NotPosUpto, type = op >= Op.TypeStar;
                            int code = type ? op - Op.TypeStar + Op.Star : negated ? op - Op.NotStar + Op.Star : op;   // the three families have their codes in the same order
                            Repeat(ref ecode, code, out int min, out int max, out bool minimize, out bool possessive);
                            int item = Byte(ecode++);
                            if (min > _end - eptr)
                                return Failed;
                            bool caseless = !type && (ims & ImsCaseless) != 0;
                            if (caseless)
                                item = Lcc(item);
                            if (type)
                            {
                                if (min > 0 && !Minimum(item, min, ref eptr))
                                    return Failed;
                            }
                            else
                            {
                                for (int i = 0; i < min; i++)
                                    if (!Is(item, caseless, negated, _s[eptr++]))
                                        return Failed;
                            }

                            if (min == max)
                                break;
                            if (minimize)
                            {
                                for (int i = min; ; i++)
                                {
                                    rrc = MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                    if (rrc != Failed)
                                        return rrc;
                                    if (i >= max || eptr >= _end)
                                        return Failed;
                                    if (!type)
                                    {
                                        if (!Is(item, caseless, negated, _s[eptr++]))
                                            return Failed;
                                    }
                                    else if ((item == Op.Any && IsNewline(eptr)) || !One(item, ref eptr))
                                    {
                                        return Failed;
                                    }
                                }
                            }

                            int first = eptr;
                            if (type)
                                Maximum(item, min, max, ref eptr);
                            else
                                for (int i = min; i < max && eptr < _end && Is(item, caseless, negated, _s[eptr]); i++)
                                    eptr++;
                            if (possessive)
                                break;
                            while (eptr >= first)
                            {
                                rrc = MatchFrom(eptr, ecode, mstart, offsetTop, ims, iterations, 0, depth + 1);
                                if (rrc != Failed)
                                    return rrc;
                                eptr--;
                            }

                            return Failed;
                        }

                    default:                                                         // only the code of a bare \k has another byte here
                        return ErrorUnknownOpcode;
                }
            }
        }

        // the quantifier behind a class or a back reference (OP_CR*)
        private bool Quantifier(ref int ecode, out int min, out int max, out bool minimize)
        {
            int op = Byte(ecode);
            if (op is >= Op.CrStar and <= Op.CrMinQuery)
            {
                min = RepeatMin[op - Op.CrStar];
                max = RepeatMax[op - Op.CrStar];
                minimize = ((op - Op.CrStar) & 1) != 0;
                ecode++;
                return true;
            }

            if (op is Op.CrRange or Op.CrMinRange)
            {
                minimize = op == Op.CrMinRange;
                min = Count(ecode + 1);
                max = Count(ecode + 3);
                if (max == 0)
                    max = int.MaxValue;
                ecode += 5;
                return true;
            }

            min = max = 1;
            minimize = false;
            return false;
        }

        // the bounds of a repeat opcode, given as the code of the character family (Op.Star ... Op.PosUpto)
        private void Repeat(ref int ecode, int code, out int min, out int max, out bool minimize, out bool possessive)
        {
            minimize = code is Op.MinUpto;
            possessive = code is >= Op.PosStar and <= Op.PosUpto;
            switch (code)
            {
                case Op.Exact:
                    min = max = Count(ecode + 1);
                    ecode += 3;
                    break;
                case Op.Upto:
                case Op.MinUpto:
                case Op.PosUpto:
                    min = 0;
                    max = Count(ecode + 1);
                    ecode += 3;
                    break;
                case Op.PosStar:
                case Op.PosPlus:
                case Op.PosQuery:
                    min = code == Op.PosPlus ? 1 : 0;
                    max = code == Op.PosQuery ? 1 : int.MaxValue;
                    ecode++;
                    break;
                default:
                    min = RepeatMin[code - Op.Star];
                    max = RepeatMax[code - Op.Star];
                    minimize = ((code - Op.Star) & 1) != 0;
                    ecode++;
                    break;
            }
        }

        // one character against a repeated character or a repeated negated character (<item> is in lower case when caseless)
        private static bool Is(int item, bool caseless, bool negated, int c) => ((caseless ? Lcc(c) : c) == item) != negated;

        // one character (two for CR LF of \R) of the type <type>
        private bool One(int type, ref int eptr)
        {
            int c = _s[eptr++];
            switch (type)
            {
                case Op.Any or Op.AllAny or Op.AnyByte:
                    return true;
                case Op.AnyNl:
                    if (c == '\r')
                    {
                        if (eptr < _end && _s[eptr] == '\n')
                            eptr++;
                        return true;
                    }

                    return c == '\n' || (!_bsrAnyCrlf && c is 0x0b or 0x0c or 0x85);
                case Op.NotHSpace:
                    return !IsHSpace(c);
                case Op.HSpace:
                    return IsHSpace(c);
                case Op.NotVSpace:
                    return !IsVSpace(c);
                case Op.VSpace:
                    return IsVSpace(c);
                default:
                    return c < 256 ? TypeMatches(type, c) : type is Op.NotDigit or Op.NotWhitespace or Op.NotWordchar;
            }
        }

        // the first <min> characters of a repeated type
        private bool Minimum(int type, int min, ref int eptr)
        {
            if (type is Op.AllAny or Op.AnyByte)
            {
                eptr += min;
                return true;
            }

            for (int i = 0; i < min; i++)
                if (eptr >= _end || (type == Op.Any && IsNewline(eptr)) || !One(type, ref eptr))
                    return false;
            return true;
        }

        // as many more characters of a repeated type as there are, up to <max> (\R keeps a CR LF together here)
        private void Maximum(int type, int min, int max, ref int eptr)
        {
            for (int i = min; i < max && eptr < _end; i++)
            {
                if (type == Op.Any && IsNewline(eptr))
                    return;
                int next = eptr;
                if (!One(type, ref next))
                    return;
                eptr = next;
            }
        }

        // match_ref
        private bool SameAsGroup(int offset, int eptr, int length, int ims)
        {
            if (length > _end - eptr)
                return false;
            if (length <= 0)
                return true;
            int p = _ovector[offset];
            for (int i = 0; i < length; i++)
                if ((ims & ImsCaseless) != 0 ? Lcc(_s[p + i]) != Lcc(_s[eptr + i]) : _s[p + i] != _s[eptr + i])
                    return false;
            return true;
        }
    }
}
