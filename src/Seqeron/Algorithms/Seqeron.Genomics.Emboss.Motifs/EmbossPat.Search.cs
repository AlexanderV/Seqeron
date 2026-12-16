// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (the pattern search of the library nucleus/embpat.c, used by application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2325, S1643, S4136, S3241
namespace Seqeron.Genomics.Emboss.Motifs;

/// <summary>
/// The searches of <c>embPatFuzzSearch</c> that need mismatches: the Baeza-Yates-Perleberg search (type 2: <c>embPatBYPInit</c>, <c>embPatBYPSearch</c>) and the recursive brute force search (type 7: <c>embPatBruteForce</c>, <c>patOUBrute</c>) (B09 WP112, F443).
/// </summary>
public static partial class EmbossPat
{
    // a byte of a C string: the NUL at the end and the zero bytes of the block behind it
    private static char Cs(string s, long i) => i >= 0 && i < s.Length ? s[(int)i] : '\0';

    // the first loop of embPatBYPSearch reads one character of the text for every character of the pattern, also past the end of a text that is shorter: the NUL and the zeros that follow it are the rest of the
    // buffer of the string (ajStr buffers of a substring are rounded up to 32 bytes); a read beyond the buffer is an invalid read of the reference program (it has no defined result)
    private static char CsInBlock(string s, long i)
    {
        if (i <= s.Length || i < (s.Length + 1 + 31) / 32 * 32)
            return Cs(s, i);
        throw new InvalidOperationException("embPatBYPSearch reads the text beyond the end of its buffer (a pattern longer than the sequence with many mismatches allowed): the reference program has no defined result.");
    }

    // embPatBYPInit + the reset of embPatFuzzSearch + embPatBYPSearch
    private static uint BypSearch(string pattern, string text, AjList<EmbossRestrictMatch> l, bool amino, bool carboxyl, uint mm, uint begin, bool reset = true)
    {
        uint plen = (uint)pattern.Length;
        // embPatBYPInit: offset[256] (an offset and the next node), the nodes of repeated characters from 128 on
        var offset = new int[256];
        var next = new int[256];
        var buf = new int[256];
        for (int i = 0; i < 256; ++i)
        {
            offset[i] = -1;
            next[i] = -1;
            buf[i] = (int)plen;
        }

        int j = 128;
        for (int i = 0; i < plen; ++i)
        {
            buf[i] = 256;
            int c = (int)Index(pattern[i]);
            if (offset[c] == -1)
            {
                offset[c] = (int)plen - i - 1;
            }
            else
            {
                int op = next[c];
                next[c] = j++;
                offset[next[c]] = (int)plen - i - 1;
                next[next[c]] = op;
            }
        }

        buf[(int)plen - 1] = (int)plen;
        if (reset)
        {
            // embPatFuzzSearch case 2 (embPatVariablePattern searches with the buffer as embPatBYPInit left it)
            for (int i = 0; i < 256; ++i)
                buf[i] = (int)plen;
            for (int i = 0; i < plen; ++i)
                buf[i] = 256;
        }

        uint slen = (uint)text.Length;
        string pat = EmbossStrOps.Upper(pattern);
        int count = unchecked((int)mm);
        uint ii;
        for (ii = 0; ii < plen; ++ii)
        {
            if (Cs(pat, ii) != CsInBlock(text, ii))
                if (--count < 0)
                    break;
        }

        uint result;
        if (count >= 0 && (!carboxyl || ii == slen))
        {
            PushHitPattern(l, 0, plen, begin, unchecked(mm - (uint)count));
            result = 1;
        }
        else
        {
            result = 0;
        }

        for (uint i = 0; i < slen; ++i)
        {
            PollCancel(i);
            int c = (int)Index(text[(int)i]);
            int t = offset[c];
            if (t >= 0)
            {
                buf[(int)((i + (uint)t) & 0xff)]--;
                for (int n = next[c]; n != -1; n = next[n])
                    buf[(int)((i + (uint)offset[n]) & 0xff)]--;
            }

            if (buf[(int)(i & 0xff)] <= (int)mm)
            {
                if (amino && unchecked(i - plen + 1) != 0)
                    return result;
                if (!carboxyl || i + 1 == slen)
                {
                    ++result;
                    PushHitPattern(l, unchecked(i - plen + 1), plen, begin, unchecked((uint)buf[(int)(i & 0xff)]));
                }
            }

            buf[(int)(i & 0xff)] = (int)plen;
        }

        return result;
    }

    // patBruteClass, patBruteCompl
    private static bool BruteClass(string p, int at, char c)
    {
        for (int s = at + 1; Cs(p, s) != ']'; s++)
            if (Cs(p, s) == c)
                return true;
        return false;
    }

    private static bool BruteCompl(string p, int at, char c)
    {
        for (int s = at + 1; Cs(p, s) != '}'; s++)
            if (Cs(p, s) == c)
                return false;
        return true;
    }

    // sscanf(p, "%u,%u") / sscanf(p, "%u") of patBruteIsRange
    private static bool ScanRange(string p, int at, out uint x, out uint y)
    {
        x = y = 0;
        ScanUnsigned(p, ref at, out bool ok1, out uint a);
        if (!ok1)
            return true;
        x = a;
        y = a;
        if (Cs(p, at) == ',')
        {
            int q = at + 1;
            ScanUnsigned(p, ref q, out bool ok2, out uint b);
            if (ok2)
                y = b;
        }

        return true;
    }

    private static void ScanUnsigned(string p, ref int at, out bool ok, out uint value)
    {
        int q = at;
        while (Cs(p, q) is ' ' or '\t' or '\n' or '\r' or '\f' or '\v')
            q++;
        if (Cs(p, q) is '+' or '-')
            q++;
        int d = q;
        while (Cs(p, q) is >= '0' and <= '9')
            q++;
        ok = q > d;
        if (!ok)
        {
            value = 0;
            return;
        }

        string digits = p.Substring(d, q - d);
        bool neg = Cs(p, d - 1) == '-';
        value = ScanInt(digits, out uint v) ? v : 0;
        if (neg)
            value = unchecked(0u - value);
        at = q;
    }

    private static bool BruteIsRange(string t, int at, out uint x, out uint y)
    {
        x = y = 0;
        char c = Cs(t, at);
        if ((c >= 'A' && c <= 'Z') || c == '?')
        {
            if (Cs(t, at + 1) == '(')
                return ScanRange(t, at + 2, out x, out y);
            return false;
        }

        int u = at;
        if (c == '[')
        {
            while (Cs(t, u) != ']')
                ++u;
            if (Cs(t, u + 1) == '(')
                return ScanRange(t, u + 2, out x, out y);
            return false;
        }

        while (Cs(t, u) != '}')
            ++u;
        if (Cs(t, u + 1) == '(')
            return ScanRange(t, u + 2, out x, out y);
        return false;
    }

    private static bool BruteCharMatch(string t, int at, char c)
    {
        if (c == '\0')
            return false;
        char p = Cs(t, at);
        if (p == '?')
            return true;
        if (p >= 'A' && p <= 'Z')
            return p == c;
        if (p == '[')
            return BruteClass(t, at, c);
        return BruteCompl(t, at, c);
    }

    private static int BruteNextPatChar(string t, int ppos)
    {
        if (Cs(t, ppos) == '{')
            while (Cs(t, ppos) != '}')
                ++ppos;
        if (Cs(t, ppos) == '[')
            while (Cs(t, ppos) != ']')
                ++ppos;
        ++ppos;
        if (Cs(t, ppos) == '(')
        {
            while (Cs(t, ppos) != ')')
                ++ppos;
            ++ppos;
        }

        return ppos;
    }

    // patOUBrute
    private static bool OuBrute(string seq, string pat, uint spos, int ppos, uint mm, uint omm, AjList<EmbossRestrictMatch> l, bool carboxyl, uint begin, ref uint count, uint st)
    {
        while (Cs(pat, ppos) != '\0')
        {
            int t = ppos;
            if (Cs(seq, spos) == '\0')
                return false;
            if (!BruteIsRange(pat, t, out uint x, out uint y))
            {
                if (!BruteCharMatch(pat, t, Cs(seq, spos)))
                {
                    if (mm == 0)
                        return false;
                    --mm;
                }

                ppos = BruteNextPatChar(pat, ppos);
                ++spos;
                continue;
            }

            for (uint i = 0; i < x; ++i)
            {
                if (!BruteCharMatch(pat, t, Cs(seq, spos++)))
                {
                    if (mm == 0)
                        return false;
                    --mm;
                }

                if (Cs(seq, spos - 1) == '\0')
                    return false;
            }

            ppos = BruteNextPatChar(pat, ppos);
            uint n = unchecked(y - x);
            for (uint i = 0; i < n; ++i)
            {
                OuBrute(seq, pat, spos, ppos, mm, omm, l, carboxyl, begin, ref count, st);
                if (!BruteCharMatch(pat, t, Cs(seq, spos)))
                    return false;
                ++spos;
            }
        }

        if (!carboxyl || Cs(seq, spos) == '\0')
        {
            count += 1;
            PushHitPattern(l, st, unchecked(spos - st), begin, unchecked(omm - mm));
        }

        return true;
    }

    // embPatBruteForce
    private static uint BruteForce(string seq, string pat, bool amino, bool carboxyl, AjList<EmbossRestrictMatch> l, uint begin, uint mm)
    {
        uint sum = 0, count = 0;
        if (amino)
        {
            OuBrute(seq, pat, 0, 0, mm, mm, l, carboxyl, begin, ref count, 0);
            return count;
        }

        uint len = (uint)seq.Length;
        for (uint i = 0; i < len; ++i)
        {
            PollCancel(i);
            OuBrute(seq, pat, i, 0, mm, mm, l, carboxyl, begin, ref count, i);
            sum += count;
            count = 0;
        }

        return sum;
    }
}
