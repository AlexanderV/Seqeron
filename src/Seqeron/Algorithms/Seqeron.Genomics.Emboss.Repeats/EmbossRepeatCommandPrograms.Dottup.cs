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
    // the tick gaps the dot-plot programs choose from (the arrays acceptableticksx[] and acceptableticks[] of dottup.c and dotpath.c)
    private static readonly uint[] DotTicksX = [1, 10, 50, 100, 500, 1000, 1500, 10000, 500000, 1000000, 5000000];
    private static readonly uint[] DotTicksY = [1, 10, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 15000, 500000, 1000000, 5000000];
    private const int DotNumberOfTicks = 10;

    // the standard output and the files of a program that draws one graph: what the graph printed and wrote after the messages of the run
    private static EmbossRunResult GraphResult(EmbossFeatureReadContext ctx, string stdout, IReadOnlyDictionary<string, string> files, IReadOnlyDictionary<string, string>? more = null)
    {
        var all = new Dictionary<string, string>(files);
        if (more is not null)
            foreach (var (k, v) in more)
                all[k] = v;
        return new EmbossRunResult(stdout, EmbossRunResult.Join(ctx.Messages), 0, all);
    }

    // the first index of the table whose entry times the number of ticks is not below the length (the loops `while(acceptableticks[i]*numbofticks < len) i++` of the programs: the comparison of an unsigned
    // product with an unsigned length, or with a float)
    private static int DotTickIndex(uint[] table, uint length) => DotTickIndex(table, i => unchecked(table[i] * (uint)DotNumberOfTicks) < length);

    private static int DotTickIndex(uint[] table, float length) => DotTickIndex(table, i => (float)unchecked(table[i] * (uint)DotNumberOfTicks) < length);

    private static int DotTickIndex(uint[] table, Func<int, bool> below)
    {
        int i = 0;
        while (below(i))
        {
            i++;
            if (i >= table.Length)
                throw new InvalidOperationException("The loop that chooses the tick gap of the dot plot runs past the end of its table (a sequence of more than 50 million residues): the reference program would read behind the array (from its source; beyond what an oracle can run), so there is no defined result to equal.");
        }

        return i;
    }

    private static string DotLabel(long value) => ((uint)value).ToString(CultureInfo.InvariantCulture);

    /// <summary>
    /// <c>dottup</c> (<c>emboss/dottup.c</c>): the exact word matches of two sequences (<c>-wordsize</c>) drawn as the diagonal lines of a dot plot (<c>-graph</c>), in a box with ticks unless <c>-noboxit</c>; <c>-stretch</c> draws them on the
    /// non-proportional axes of the XY graph (<c>-xygraph</c>) instead.
    /// </summary>
    internal static EmbossRunResult Dottup(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("dottup");
        var allA = EmbossProgramBase.Open("dottup", a, files, ctx, "any", "asequence", true);
        if (allA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var seq2 = allA.Next()!;
        bool aProtein = EmbossSeqType.IsProt(seq2.Type, seq2.SeqText);
        var allB = EmbossProgramBase.Open("dottup", a, files, ctx, aProtein ? "stopprotein" : "nucleotide", "bsequence", true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seq1 = allB.Next()!;
        int wordlen;
        bool stretch, boxit;
        EmbossGraphDraw? graph;
        EmbossGraphXy? xygraph;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            wordlen = a.IntClamped("wordsize", 10, 2, int.MaxValue, ctx);
            stretch = a.Bool("stretch", false);
            string usas = $"{EmbossSequencePrograms.UsaOf(seq2)} vs {EmbossSequencePrograms.UsaOf(seq1)}";
            graph = EmbossGraphArgs.OpenDraw(a, ctx, "dottup", "graph", "", "Dottup: " + usas, seq2.Name, seq1.Name, files);
            if (graph is null)
                return EmbossProgramBase.Died(ctx, "graph");
            xygraph = EmbossGraphArgs.Open(a, ctx, "dottup", "xygraph", "", 1, EmbossOutPath.DefaultBaseName(seq2.Name, a.Raw("asequence") ?? ""), files, "Dottup (stretched): " + usas, seq1.Name);
            if (xygraph is null)
                return EmbossProgramBase.Died(ctx, "xygraph");
            boxit = a.Bool("boxit", true);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        int begin1 = EmbossSeqRange.GetBegin(seq1), begin2 = EmbossSeqRange.GetBegin(seq2);
        int end1 = EmbossSeqRange.GetEnd(seq1), end2 = EmbossSeqRange.GetEnd(seq2);
        uint len1 = unchecked((uint)(end1 - begin1 + 1)), len2 = unchecked((uint)(end2 - begin2 + 1));
        float flen1 = len1, flen2 = len2;
        float fbegin1 = begin1, fbegin2 = begin2, fend1 = end1, fend2 = end2;
        double offset1 = fbegin1, offset2 = fbegin2;
        EmbossSeqRange.Trim(seq1);
        EmbossSeqRange.Trim(seq2);

        List<EmbossWordMatch>? matchlist = null;
        string text1 = seq1.SeqText, text2 = seq2.SeqText;
        // embWordGetTable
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

        if (stretch)
        {
            // dottup_stretchplot
            var gdata = new EmbossGraphData { Type = "2D Plot Float", X = [begin1], Y = [begin2], MinX = begin1, MaxX = end1, MinY = begin2, MaxY = end2 };
            gdata.SetTruescale(begin1, end1, begin2, end2);
            xygraph.Xaxis = seq1.Name;
            xygraph.Yaxis = seq2.Name;
            if (matchlist is not null)
                foreach (var m in matchlist)
                {
                    float x1 = m.Start1 + begin1, y1 = m.Start2 + begin2;
                    float x2 = x1 + (float)m.Length - 1, y2 = y1 + (float)m.Length - 1;
                    xygraph.AddLine(x1, y1, x2, y2, 0);
                }

            xygraph.Replace(gdata);
            xygraph.Display(ctx);
            string stdoutStretch = xygraph.Close();
            return GraphResult(ctx, stdoutStretch, new Dictionary<string, string>(), xygraph.Files);
        }

        float max = flen1;
        if (flen2 > max)
            max = flen2;
        float xmargin = max * 0.15f;
        float ymargin = xmargin;
        graph.OpenWin(fbegin1 - ymargin, fend1 + ymargin, fbegin2 - xmargin, fend2 + xmargin, ctx, date);
        graph.SetCharscale(0.5f);
        if (matchlist is not null)
            foreach (var m in matchlist)
            {
                double x1 = offset1 + m.Start1, y1 = offset2 + m.Start2;
                double x2 = x1 + (double)m.Length - 1.0, y2 = y1 + (double)m.Length - 1.0;
                graph.Line(x1, y1, x2, y2);
            }

        if (boxit)
        {
            graph.Rect(fbegin1, fbegin2, fend1, fend2);
            int i = DotTickIndex(DotTicksX, len1);
            float tickgap = DotTicksX[i];
            float ticklen = xmargin * 0.1f;
            float onefifth = xmargin * 0.2f;
            graph.TextAtmid(fbegin1 + flen1 * 0.5f, fbegin1 - (onefifth * 3.0f), graph.Yaxis ?? "");
            if (len1 == 0)
                throw new InvalidOperationException("dottup got a first sequence of length 0: the program's reader rejects zero-length sequences ('has zero length, ignored'), so this input cannot reach the dot plot.");
            if (len2 / len1 > 10)
            {
                graph.Line(fbegin1, fbegin2, fbegin1, fbegin2 - ticklen);
                graph.TextAtmid(fbegin1, fbegin2 - onefifth, DotLabel(seq1.Offset));
                graph.Line(fend1, fbegin2, fend1, fbegin2 - ticklen);
                graph.TextAtmid(fend1, fbegin2 - onefifth, end1.ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                for (float k = fbegin1; k < fend1; k += tickgap)
                {
                    graph.Line(k, fbegin2, k, fbegin2 - ticklen);
                    graph.TextAtmid(k, fbegin2 - onefifth, ((int)k).ToString(CultureInfo.InvariantCulture));
                }
            }

            i = DotTickIndex(DotTicksY, len2);
            tickgap = DotTicksY[i];
            ticklen = ymargin * 0.1f;
            onefifth = ymargin * 0.2f;
            // the second x of the label line is fbegin2 - ... in the program (not fbegin1)
            graph.TextAtlineJustify(fbegin1 - (onefifth * 4.0f), fbegin2 + flen2 * 0.5f, fbegin2 - (onefifth * 4.0f), fbegin2 + flen2, graph.Xaxis ?? "");
            if (len2 == 0)
                throw new InvalidOperationException("dottup got a second sequence of length 0: the program's reader rejects zero-length sequences ('has zero length, ignored'), so this input cannot reach the dot plot.");
            if (len1 / len2 > 10)
            {
                graph.Line(fbegin1, fbegin2, fbegin1 - ticklen, fbegin2);
                graph.TextAtend(fbegin1 - onefifth, fbegin2, DotLabel(seq2.Offset));
                graph.Line(fbegin1, fend2, fbegin1 - ticklen, fend2);
                graph.TextAtend(fbegin2 - onefifth, fend2, end2.ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                for (float k = fbegin2; k < fend2; k += tickgap)
                {
                    graph.Line(fbegin1, k, fbegin1 - ticklen, k);
                    graph.TextAtend(fbegin1 - onefifth, k, ((int)k).ToString(CultureInfo.InvariantCulture));
                }
            }
        }

        graph.Close();
        return GraphResult(ctx, graph.Stdout, new Dictionary<string, string>(), graph.Files);
    }
}
