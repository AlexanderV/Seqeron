// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>One element of an EMBOSS range specification: 1-based inclusive positions and the text that follows the pair of numbers (a colour for <c>showalign -highlight</c>).</summary>
public readonly record struct EmbossRangeElement(int Start, int End, string Text);

/// <summary>
/// The EMBOSS 6.6.0 range specification of the ACD type <c>range</c> (<c>ajrange.c</c>: <c>ajRangeNewStringLimits</c>, <c>ajRangeNewFilenameLimits</c>): pairs of positions separated by any non-digit
/// characters ("24-45, 56-78", "1:45 67=99;765..888", "3+4" = three to six), each pair optionally followed by a text ("24-45 blue 56-78 orange"), or <c>@filename</c>: one range per line (a line
/// that starts with <c>#</c> is a comment). The parser keeps the program's <c>strtok</c> behaviour: the text of a pair is the non-digit run after the second number, so "3-5,7-9" gives the text "," for
/// the first pair and none for the second.
/// </summary>
public static class EmbossRangeSpec
{
    private const string NonDigit = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ \t\n\r!@#$%^&*()_-=|\\~`{[}]:;\"'<,>.?/+";
    private const string NonDigitPlus = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ \t\n\r!@#$%^&*()_-=|\\~`{[}]:;\"'<,>.?/";
    private const string Digit = "0123456789";

    /// <summary>
    /// Parses a range specification; an empty text gives no ranges. Throws <see cref="ArgumentException"/> where the program refuses the value ("Odd integer(s) in range specification",
    /// "Bad range value", "From range greater than To range", a position below <paramref name="min"/>, a missing file).
    /// </summary>
    public static IReadOnlyList<EmbossRangeElement> Parse(string? spec, int min = 1, long max = int.MaxValue, Func<string, string?>? readFile = null)
    {
        string s = Trim(spec ?? string.Empty);
        if (s.Length > 0 && s[0] == '@')
            return ParseFile(s[1..], min, max, readFile);

        var result = new List<EmbossRangeElement>();
        var count = Tokens(s, NonDigit).Count;
        if (count == 0)
            return result;
        if (count % 2 != 0)
            throw new ArgumentException($"Odd integer(s) in range specification [{count}]", nameof(spec));

        int e = count >> 1;
        var tokens = Tokens(s, NonDigitPlus);
        int next = 0;
        var starts = new long[e];
        var ends = new long[e];
        for (int i = 0; i < e; i++)
        {
            string p = Take(tokens, ref next, spec);
            long f, t;
            if (TryUnsignedPlusUnsigned(p, out f, out long second))
            {
                t = second != 0 ? f + second - 1 : f;
            }
            else
            {
                if (!TryLeadingUnsigned(p, out f))
                    throw new ArgumentException($"Bad range value [{p}]", nameof(spec));
                p = Take(tokens, ref next, spec);
                if (p.StartsWith('+') && TryLeadingUnsigned(p[1..], out long plus))
                    t = plus != 0 ? f + plus - 1 : f;
                else if (!TryLeadingUnsigned(p, out t))
                    throw new ArgumentException($"Bad range value [{p}]", nameof(spec));
            }

            // ajRangeNewStringLimits compares the minimum and the maximum for the first pair only; the later pairs are only checked for from > to
            Check(f, t, i == 0 ? min : long.MinValue, i == 0 ? max : long.MaxValue);
            starts[i] = f;
            ends[i] = t;
        }

        // the texts: the non-digit runs of the string (ignoring what lies between the two numbers of a pair)
        var runs = Tokens(s, Digit);
        int r = s.Length > 0 && !char.IsAsciiDigit(s[0]) ? 1 : 0;   // a leading non-digit run is read first (doneone)
        var text = new string[e];
        for (int i = 0; i < e; i++)
        {
            // runs[r] lies between the two numbers of the pair (ignored), runs[r + 1] follows them: the text
            text[i] = r + 1 < runs.Count ? Trim(runs[r + 1]) : string.Empty;
            r += 2;
        }

        for (int i = 0; i < e; i++)
            result.Add(new EmbossRangeElement(unchecked((int)starts[i]), unchecked((int)ends[i]), text[i]));
        return result;
    }

    // ajRangeNewFilenameLimits: a file that cannot be opened gives no ranges and no warning (an ArgumentException without a message), a line is two numbers (the delimiters of the numbers: '-' and white space) and the text after them;
    // all the lines are read (and a line of one number refused) before the numbers are converted
    private static IReadOnlyList<EmbossRangeElement> ParseFile(string name, int min, long max, Func<string, string?>? readFile)
    {
        string[] fileLines;                                   // the name is what follows the '@' (white space before it is part of the name)
        if (readFile is not null)
        {
            // the files of a run (the work directory of the program), one range per line
            string? text = readFile(name);
            if (text is null)
                throw new ArgumentException(string.Empty);
            fileLines = text.Split('\n');
        }
        else
        {
            if (!File.Exists(name))
                throw new ArgumentException(string.Empty);
            fileLines = File.ReadAllLines(name);
        }

        const string white = "- \t\n\r";
        var ones = new List<string>();
        var twos = new List<string>();
        var texts = new List<string>();
        foreach (var raw in fileLines)
        {
            string line = Trim(raw.TrimEnd('\r'));
            if (line.StartsWith('#') || line.Length == 0)
                continue;
            int i = 0;
            string one = ParseToken(line, white, ref i);
            string two = i < line.Length ? ParseToken(line, white, ref i) : string.Empty;
            if (two.Length == 0)
                throw new ArgumentException($"Odd integer(s) in range specification:\n{line}\n");
            ones.Add(one);
            twos.Add(two);
            texts.Add(i < line.Length ? Trim(line[i..]) : string.Empty);
        }

        var result = new List<EmbossRangeElement>();
        for (int k = 0; k < ones.Count; k++)
        {
            if (!StrToUint(ones[k], out uint a))
                throw new ArgumentException($"Bad range value [{ones[k]}]");
            if (!StrToUint(twos[k], out uint b))
                throw new ArgumentException($"Bad range value [{twos[k]}]");
            Check(a, b, min, max);
            result.Add(new EmbossRangeElement(unchecked((int)a), unchecked((int)b), texts[k]));
        }

        return result;
    }

    // ajStrTokenNextParse: the characters up to the next delimiter (empty when the position is at a delimiter), then the delimiters that follow are skipped
    private static string ParseToken(string line, string delimiters, ref int i)
    {
        int start = i;
        while (i < line.Length && !delimiters.Contains(line[i]))
            i++;
        string token = line[start..i];
        while (i < line.Length && delimiters.Contains(line[i]))
            i++;
        return token;
    }

    // ajStrToUint: strtoul(s, &end, 10) that consumed the whole text without ERANGE, the value cut to 32 bits
    private static bool StrToUint(string s, out uint value)
    {
        value = 0;
        if (s.Length == 0)
            return false;
        int i = 0;
        while (i < s.Length && s[i] is ' ' or '\t' or '\n' or '\v' or '\f' or '\r')
            i++;
        bool negative = false;
        if (i < s.Length && s[i] is '+' or '-')
            negative = s[i++] == '-';
        int digits = i;
        UInt128 v = 0;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
        {
            v = v * 10 + (uint)(s[i++] - '0');
            if (v > ulong.MaxValue)
                return false;
        }

        if (i == digits || i < s.Length)
            return false;
        ulong l = negative ? unchecked(0UL - (ulong)v) : (ulong)v;
        value = unchecked((uint)l);
        return true;
    }

    private static void Check(long f, long t, long min, long max)
    {
        if (f > t)
            throw new ArgumentException($"From range [{f}] greater than To range [{t}]");
        if (f < min)
            throw new ArgumentException($"From range [{f}] less than minimum [{min}]");
        if (t > max)
            throw new ArgumentException($"To range [{t}] greater than maximum [{max}]");
    }

    private static string Take(List<string> tokens, ref int next, string? spec)
    {
        if (next >= tokens.Count)
            throw new ArgumentException($"Bad range value [] in '{spec}'", nameof(spec));
        return tokens[next++];
    }

    // strtok(string, delimiters): the maximal runs of characters that are not delimiters
    private static List<string> Tokens(string s, string delimiters)
    {
        var tokens = new List<string>();
        int i = 0;
        while (i < s.Length)
        {
            while (i < s.Length && delimiters.Contains(s[i]))
                i++;
            if (i >= s.Length)
                break;
            int start = i;
            while (i < s.Length && !delimiters.Contains(s[i]))
                i++;
            tokens.Add(s[start..i]);
        }

        return tokens;
    }

    // sscanf(p, "%u+%u"): both numbers read
    private static bool TryUnsignedPlusUnsigned(string p, out long first, out long second)
    {
        second = 0;
        int i = 0;
        if (!ReadUnsigned(p, ref i, out first) || i >= p.Length || p[i] != '+')
            return false;
        i++;
        return ReadUnsigned(p, ref i, out second);
    }

    // sscanf(p, "%u"): the leading unsigned number (a leading '+' or '-' sign is accepted by %u; none occurs in the tokens)
    private static bool TryLeadingUnsigned(string p, out long value)
    {
        int i = 0;
        return ReadUnsigned(p, ref i, out value);
    }

    private static bool ReadUnsigned(string p, ref int i, out long value)
    {
        value = 0;
        int start = i;
        while (i < p.Length && char.IsAsciiDigit(p[i]))
        {
            value = value * 10 + (p[i] - '0');
            if (value > uint.MaxValue)
                value &= uint.MaxValue;
            i++;
        }

        return i > start;
    }

    private static string Trim(string s) => s.Trim(' ', '\t', '\n', '\r', '\f', '\v');
}
