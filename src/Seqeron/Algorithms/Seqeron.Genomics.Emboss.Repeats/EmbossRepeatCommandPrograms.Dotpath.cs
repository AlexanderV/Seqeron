// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S1481
using System.Globalization;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

internal static partial class EmbossRepeatCommandPrograms
{
    private const int DotpathRed = 1;

    /// <summary>
    /// <c>dotpath</c> (<c>emboss/dotpath.c</c>): the exact word matches of two sequences (<c>-wordsize</c>) reduced to the minimal set of non-overlapping ones (<c>embWordMatchMin</c>: the longest match first, the parts of the others that lie in its
    /// dead zone cut away) and drawn as the lines of a dot plot, the whole set in red first with <c>-overlaps</c>; the box with the ticks and the labels unless <c>-noboxit</c>.
    /// </summary>
    internal static EmbossRunResult Dotpath(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("dotpath");
        var allA = EmbossProgramBase.Open("dotpath", a, files, ctx, "any", "asequence", true);
        if (allA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var seq1 = allA.Next()!;
        bool aProtein = EmbossSeqType.IsProt(seq1.Type, seq1.SeqText);
        var allB = EmbossProgramBase.Open("dotpath", a, files, ctx, aProtein ? "stopprotein" : "nucleotide", "bsequence", true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seq2 = allB.Next()!;
        int wordlen;
        bool overlaps, boxit;
        EmbossGraphDraw? graph;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            wordlen = a.IntClamped("wordsize", 4, 2, int.MaxValue, ctx);
            overlaps = a.Bool("overlaps", false);
            boxit = a.Bool("boxit", true);
            graph = EmbossGraphArgs.OpenDraw(a, ctx, "dotpath", "graph", "", $"Dotpath: {EmbossSequencePrograms.UsaOf(seq1)} vs {EmbossSequencePrograms.UsaOf(seq2)}", seq2.Name, seq1.Name, files);
            if (graph is null)
                return EmbossProgramBase.Died(ctx, "graph");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        uint len1 = (uint)seq1.Seq.Length, len2 = (uint)seq2.Seq.Length;
        float flen1 = len1, flen2 = len2;
        EmbossSeqRange.Trim(seq1);
        EmbossSeqRange.Trim(seq2);

        List<EmbossWordMatch>? matchlist = null;
        string text1 = seq1.SeqText, text2 = seq2.SeqText;
        var matcher = text1.Length >= wordlen ? new EmbossRepeatPrograms.PairWordMatcher(text1, wordlen, EmbossSeqType.IsNuc(seq1.Type, text1)) : null;
        if (matcher is { HasTable: true })
        {
            if (text2.Length < wordlen)
            {
                ctx.Warn($"ERROR: Sequence {EmbossSequencePrograms.UsaOf(seq2)} length {text2.Length.ToString(CultureInfo.InvariantCulture)} less than word length {wordlen.ToString(CultureInfo.InvariantCulture)}");
                matchlist = [];
            }
            else
            {
                matchlist = EmbossWordMatchMin.BuildMatchTable(matcher, text2);
            }
        }

        float max = flen1;
        if (flen2 > max)
            max = flen2;
        float xmargin = max * 0.15f;
        float ymargin = xmargin;
        graph.OpenWin(0.0f - ymargin, max * 1.35f + ymargin, 0.0f - xmargin, max + xmargin, ctx, date);
        graph.SetCharscale(0.5f);

        void PlotMatches()
        {
            foreach (var m in matchlist!)
            {
                double x1 = m.Start1 + 1, y1 = m.Start2 + 1;
                graph.Line(x1, y1, x1 + m.Length, y1 + m.Length);
            }
        }

        // the overlapping matches in red
        if (overlaps && matchlist is { Count: > 0 })
        {
            int oldcolour = graph.SetFgcolour(DotpathRed);
            PlotMatches();
            graph.SetFgcolour(oldcolour);
        }

        // embWordMatchMin of a list that was not built (the first sequence has no word table) is a fault of the reference program
        if (matchlist is null)
            throw new InvalidOperationException("dotpath reduces a list of matches that was not built (the first sequence has no word table): the reference program dies with a segmentation fault.");
        EmbossWordMatchMin.MinimalMatchSet(matchlist, wordlen);
        if (matchlist.Count > 0)
            PlotMatches();

        if (boxit)
        {
            graph.Rect(0.0, 0.0, flen1, flen2);
            int i = DotTickIndex(DotTicksX, flen1);
            float tickgap = DotTicksX[i];
            float ticklen = xmargin * 0.1f;
            float onefifth = xmargin * 0.2f;
            graph.TextAtmid(flen1 * 0.5f, 0.0f - (onefifth * 3.0f), graph.Yaxis ?? "");
            if (len1 == 0)
                throw new InvalidOperationException("dotpath got a first sequence of length 0: the program's reader rejects zero-length sequences ('has zero length, ignored'), so this input cannot reach the dot plot.");
            if (len2 / len1 > 10)
            {
                graph.Line(0.0f, 0.0f, 0.0f, 0.0f - ticklen);
                graph.TextAtmid(0.0f, 0.0f - onefifth, DotLabel(seq1.Offset));
                graph.Line(flen1, 0.0f, flen1, 0.0f - ticklen);
                graph.TextAtmid(flen1, 0.0f - onefifth, DotLabel(unchecked(len1 + (uint)seq1.Offset)));
            }
            else
            {
                for (float k = 0.0f; k < len1; k += tickgap)
                {
                    graph.Line(k, 0.0f, k, 0.0f - ticklen);
                    graph.TextAtmid(k, 0.0f - onefifth, DotLabel(unchecked((int)k + (uint)seq1.Offset)));
                }
            }

            i = DotTickIndex(DotTicksY, len2);
            tickgap = DotTicksY[i];
            ticklen = ymargin * 0.1f;
            onefifth = ymargin * 0.2f;
            graph.TextAtlineJustify(0.0f - (onefifth * 4.0f), flen2 * 0.5f, 0.0f - (onefifth * 4.0f), flen2, graph.Xaxis ?? "");
            if (len2 == 0)
                throw new InvalidOperationException("dotpath got a second sequence of length 0: the program's reader rejects zero-length sequences ('has zero length, ignored'), so this input cannot reach the dot plot.");
            if (len1 / len2 > 10)
            {
                graph.Line(0.0f, 0.0f, 0.0f - ticklen, 0.0f);
                graph.TextAtend(0.0f - onefifth, 0.0f, DotLabel(seq2.Offset));
                graph.Line(0.0f, flen2, 0.0f - ticklen, flen2);
                graph.TextAtend(0.0f - onefifth, flen2, DotLabel(unchecked(len2 + (uint)seq2.Offset)));
            }
            else
            {
                for (float k = 0.0f; k < len2; k += tickgap)
                {
                    graph.Line(0.0f, k, 0.0f - ticklen, k);
                    graph.TextAtend(0.0f - onefifth, k, DotLabel(unchecked((int)k + (uint)seq2.Offset)));
                }
            }
        }

        graph.Close();
        return GraphResult(ctx, graph.Stdout, new Dictionary<string, string>(), graph.Files);
    }
}
