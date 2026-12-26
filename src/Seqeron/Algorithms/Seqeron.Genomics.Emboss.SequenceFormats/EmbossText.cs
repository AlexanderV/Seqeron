// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>EMBOSS AJAX string conventions shared by the program ports of this assembly.</summary>
public static class EmbossText
{
    /// <summary>
    /// <c>ajStrAssignSubS(first, last)</c> / <c>ajStrAppendSubS</c>: inclusive positions; both ends are clipped into [0, length - 1] (<c>ajMathPosI</c>), the end not below the start, so a window that lies
    /// wholly past the end yields the last character and a reversed window (<c>last</c> &lt; <c>first</c>) one character at <c>first</c>.
    /// </summary>
    public static string Substring(string s, int first, int last)
    {
        if (s.Length == 0)
            return string.Empty;
        first = Math.Clamp(first, 0, s.Length - 1);
        last = Math.Clamp(last, first, s.Length - 1);
        return s.Substring(first, last - first + 1);
    }

    /// <summary>
    /// <c>ajStrAssignSubS</c> with <c>ajMathPosI</c>: inclusive 0-based positions, a negative position counts from the end (<c>length + position</c>), both are then clipped into [0, length - 1] and the end is not below the start
    /// (diffseq cuts its sequence at coordinates that may lie before the start: <c>-1</c>).
    /// </summary>
    public static string SubstringFromEnd(string s, long first, long last)
    {
        long len = s.Length;
        if (len == 0)
            return string.Empty;
        long b = first < 0 ? len + first : first;
        if (b >= len)
            b = len - 1;
        if (b < 0)
            b = 0;
        long e = last < 0 ? len + last : last;
        if (e >= len)
            e = len - 1;
        if (e < b)
            e = b;
        return s.Substring((int)b, (int)(e - b + 1));
    }

    /// <summary><c>ajStrFmtWrap</c>: a text broken at white space so that its lines are not longer than <paramref name="width"/> (a line that has no white space is broken at the width).</summary>
    public static string FmtWrap(string text, int width)
    {
        var s = new System.Text.StringBuilder(text);
        if (width > s.Length)
            return text;
        int i = 0, imax = s.Length - width;
        while (i < imax)
        {
            int j = i + width + 1;
            if (j > s.Length)
                j = s.Length;
            int k = j;
            int cq = i;
            while (i < j)
            {
                char c = cq < s.Length ? s[cq] : '\0';
                if (c == ' ' || (c >= '\t' && c <= '\r'))
                {
                    k = i;
                    if (c == '\n')
                        break;
                }

                cq++;
                i++;
            }

            if ((cq < s.Length ? s[cq] : '\0') != '\n')
            {
                if (k == j)
                {
                    s.Insert(k, '\n');
                    imax++;
                }
                else
                {
                    s[k] = '\n';
                }
            }

            i = k + 1;
        }

        return s.ToString();
    }

    /// <summary>
    /// <c>ajArrCommaList</c>: n = ajStrParseCountC(s, ",\n") counts the tokens from the first character that is no delimiter (ajStrTokenAssignC skips the leading delimiters), but the tokens are parsed from the start (ajStrTokenNewC):
    /// a leading delimiter gives an empty first token and the last token(s) beyond n are lost; each token is trimmed of white space.
    /// </summary>
    public static List<string> ArrCommaList(string s)
    {
        int n = 0;
        int pos = 0;
        while (pos < s.Length && s[pos] is ',' or '\n')
            pos++;
        while (pos < s.Length)
        {
            n++;
            while (pos < s.Length && s[pos] is not (',' or '\n'))
                pos++;
            while (pos < s.Length && s[pos] is ',' or '\n')
                pos++;
        }

        var tokens = new List<string>();
        pos = 0;
        while (pos < s.Length && tokens.Count < n)
        {
            int end = s.IndexOfAny([',', '\n'], pos);
            if (end < 0)
                end = s.Length;
            tokens.Add(s[pos..end].Trim(' ', '\t', '\n', '\v', '\f', '\r'));
            pos = end;
            while (pos < s.Length && s[pos] is ',' or '\n')
                pos++;
        }

        return tokens;
    }
}
