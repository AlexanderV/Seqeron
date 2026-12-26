// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

/// <summary>The command-line programs of the repeat and dot-plot family (<c>palindrome.c</c>, <c>einverted.c</c>, <c>dottup.c</c>, <c>dotpath.c</c>, <c>polydot.c</c> of EMBOSS 6.6.0; B09 WP110c).</summary>
internal static partial class EmbossRepeatCommandPrograms
{
    private static string Int(long v) => v.ToString(CultureInfo.InvariantCulture);

    // an ACD outfile: "stdout" is the standard output; any other name is a file of that name (it was created, empty, when the ACD opened it)
    private static EmbossRunResult OutfileResult(EmbossFeatureReadContext ctx, string outfile, string text) =>
        outfile == "stdout"
            ? new EmbossRunResult(text, EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string>())
            : new EmbossRunResult("", EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string> { [outfile] = text });

    // the program stops after its output file was opened: the file stays (empty)
    private static EmbossRunResult WithOpenedFile(EmbossRunResult r, string outfile) =>
        outfile.Length == 0 || outfile == "stdout" ? r : r with { Files = new Dictionary<string, string>(r.Files) { [outfile] = r.Files.GetValueOrDefault(outfile, "") } };

    private sealed class Palindrome1(int forwardStart, int forwardEnd, int revStart, int revEnd)
    {
        public int ForwardStart = forwardStart, ForwardEnd = forwardEnd, RevStart = revStart, RevEnd = revEnd;
    }

    // palindrome_AInB: A is a subset of B in both halves of the stem
    private static bool AInB(Palindrome1 a, Palindrome1 b) =>
        a.ForwardStart >= b.ForwardStart && a.ForwardEnd <= b.ForwardEnd && a.RevStart <= b.RevStart && a.RevEnd >= b.RevEnd;

    private static bool Over(int astart, int aend, int bstart, int bend) =>
        (astart >= bstart && astart <= bend) || (bstart >= astart && bstart <= aend);

    // palindrome_AOverB: A overlaps B on both halves of the stem
    private static bool AOverB(Palindrome1 a, Palindrome1 b) =>
        Over(a.ForwardStart, a.ForwardEnd, b.ForwardStart, b.ForwardEnd) && Over(a.RevEnd, a.RevStart, b.RevEnd, b.RevStart);

    // ajStrGetCharPos: a position outside the string reads as NUL
    private static char CharAt(string s, int i) => i >= 0 && i < s.Length ? s[i] : '\0';

    /// <summary>
    /// <c>palindrome</c> (<c>emboss/palindrome.c</c>): for every sequence the inverted repeats (stems of at least <c>-minpallen</c> pairs, a gap of at most <c>-gaplimit</c> between the arms, <c>-nummismatches</c> mismatches inside the stem
    /// whose trailing ones are trimmed), found from every start position and every end position of the window, kept when they are not a subset (<c>-overlap</c>) of a stem found before, or, without <c>-overlap</c>, merged into a stem they overlap on
    /// both arms; the stems are listed with the arms and the pairing bars unless longer than <c>-maxpallen</c>.
    /// </summary>
    internal static EmbossRunResult Palindrome(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("palindrome");
        var all = EmbossProgramBase.Open("palindrome", a, files, ctx, "nucleotide");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var first = all.Peek();
        int minLen, maxLen, maxGap, maxMismatches;
        bool overlap;
        string outfile = "";
        try
        {
            int len0 = first.Seq.Length;
            minLen = a.IntClamped("minpallen", 10, 1, len0 / 2, ctx);
            maxLen = a.IntClamped("maxpallen", 100, minLen, len0 / 2, ctx);
            maxGap = a.IntClamped("gaplimit", 100, 0, len0, ctx);
            maxMismatches = a.IntClamped("nummismatches", 0, 0, int.MaxValue, ctx);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName(first.Name, a.Raw("sequence") ?? "") + ".pal", files);
            overlap = a.Bool("overlap", true);
        }
        catch (EmbossAcdDieException e)
        {
            return WithOpenedFile(EmbossProgramBase.Died(ctx, e), outfile);
        }

        var o = new StringBuilder();
        a.OutputWritten(outfile, o.ToString);
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var sequence))
        {
            int beginPos = all.GetSeqBegin(sequence), endPos = all.GetSeqEnd(sequence);
            o.Append("Palindromes of:  ").Append(sequence.Name).Append(" \n");
            o.Append("Sequence length is: ").Append(Int(sequence.Seq.Length)).Append(" \n");
            o.Append("Start at position: ").Append(Int(beginPos)).Append("\nEnd at position: ").Append(Int(endPos)).Append('\n');
            o.Append("Minimum length of Palindromes is: ").Append(Int(minLen)).Append(" \n");
            o.Append("Maximum length of Palindromes is: ").Append(Int(maxLen)).Append(" \n");
            o.Append("Maximum gap between elements is: ").Append(Int(maxGap)).Append(" \n");
            o.Append("Number of mismatches allowed in Palindrome: ").Append(Int(maxMismatches)).Append('\n');
            o.Append("\n\n\n");
            o.Append("Palindromes:\n");

            string seqstr = sequence.SeqText.ToLowerInvariant();          // ajStrFmtLower: the comparisons are case independent
            int begin = beginPos - 1, end = endPos - 1;
            var list = new List<Palindrome1>();
            for (int current = begin; current < end; current++)
            {
                int iend = current + 2 * maxLen + maxGap;
                if (iend > end)
                    iend = end;
                int istart = current + minLen;
                for (int rev = iend; rev > istart; rev--)
                {
                    int count = 0, mismatches = 0, mismatchAtEnd = 0;
                    bool alln = true;
                    int ic = current, ir = rev;
                    if (CharAt(seqstr, ic) == EmbossNuc.Comp(CharAt(seqstr, ir)))
                    {
                        while (mismatches <= maxMismatches && ic < ir)
                        {
                            if (CharAt(seqstr, ic++) == EmbossNuc.Comp(CharAt(seqstr, ir--)))
                            {
                                mismatchAtEnd = 0;
                                if (CharAt(seqstr, ic - 1) != 'n')
                                    alln = false;
                            }
                            else
                            {
                                mismatches++;
                                mismatchAtEnd++;
                            }

                            count++;
                        }
                    }

                    count -= mismatchAtEnd;
                    int gap = rev - current - count - count + 1;
                    if (count >= minLen && gap <= maxGap && !alln)
                    {
                        var ppal = new Palindrome1(current, current + count, rev, rev - count);
                        if (list.Count == 0)
                        {
                            list.Add(ppal);
                            continue;
                        }

                        bool found = false;
                        foreach (var pnext in list)
                        {
                            if (overlap && AInB(ppal, pnext))
                            {
                                found = true;
                                break;
                            }

                            if (!overlap && AOverB(ppal, pnext))
                            {
                                if (ppal.ForwardEnd - ppal.ForwardStart > pnext.ForwardEnd - pnext.ForwardStart)
                                {
                                    pnext.ForwardStart = ppal.ForwardStart;
                                    pnext.ForwardEnd = ppal.ForwardEnd;
                                    pnext.RevStart = ppal.RevStart;
                                    pnext.RevEnd = ppal.RevEnd;
                                }

                                found = true;
                                break;
                            }
                        }

                        if (!found)
                            list.Add(ppal);
                    }
                }
            }

            foreach (var pal in list)
                PrintPalindrome(o, seqstr, pal, maxLen);
            o.Append("\n\n\n");
        }

        if (ctx.Fatal)
            return WithOpenedFile(EmbossRunResults.From(new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]) { Died = true }), outfile);
        return OutfileResult(ctx, outfile, o.ToString());
    }

    // palindrome_Print
    private static void PrintPalindrome(StringBuilder o, string seq, Palindrome1 pal, int maxLen)
    {
        if (pal.ForwardEnd - pal.ForwardStart > maxLen)
            return;
        o.Append(Int(pal.ForwardStart + 1).PadRight(8)).Append(' ');
        for (int i = pal.ForwardStart; i < pal.ForwardEnd; i++)
            o.Append(CharAt(seq, i));
        o.Append(' ').Append(Int(pal.ForwardEnd).PadLeft(8)).Append("\n         ");
        for (int i = pal.ForwardStart, j = pal.RevStart; i < pal.ForwardEnd; i++)
            o.Append(CharAt(seq, i) == EmbossNuc.Comp(CharAt(seq, j--)) ? '|' : ' ');
        o.Append('\n').Append(Int(pal.RevStart + 1).PadRight(8)).Append(' ');
        for (int i = pal.RevStart; i > pal.RevEnd; i--)
            o.Append(CharAt(seq, i));
        o.Append(' ').Append(Int(pal.RevEnd + 2).PadLeft(8)).Append("\n\n");
    }
}
