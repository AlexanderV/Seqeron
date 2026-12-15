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
    private static readonly uint[] PolydotTicks = [1, 10, 50, 100, 200, 500, 1000, 1500, 10000, 50000, 100000, 500000, 1000000, 5000000];

    /// <summary>
    /// <c>polydot</c> (<c>emboss/polydot.c</c>): the dot plots of every sequence of a set against every sequence (itself included) in one picture, each plot of the exact word matches of <c>-wordsize</c> residues in a box, <c>-gap</c> residues
    /// apart, with the table of the lines and points of every sequence; <c>-dumpfeat</c> writes the matches of every pair as the feature tables of the two sequences (<c>-outfeat</c>).
    /// </summary>
    internal static EmbossRunResult Polydot(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("polydot");
        ctx.InputType ??= "any";
        EmbossSeqset? set;
        try
        {
            set = EmbossSeqset.Read("polydot", a.Raw("sequences") ?? "", files, a.Sequence("sequences"), ctx, "any");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        if (set is null)
            return EmbossProgramBase.Died(ctx, "sequences");
        int wordlen, gap;
        bool boxit, dumpfeat;
        EmbossFeatout? seq1out = null;
        EmbossGraphDraw? graph;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        string usa = a.Raw("sequences") ?? "";
        try
        {
            wordlen = a.IntClamped("wordsize", 6, 2, int.MaxValue, ctx);
            gap = a.IntClamped("gap", 10, 0, int.MaxValue, ctx);
            boxit = a.Bool("boxit", true);
            dumpfeat = a.Bool("dumpfeat", false);
            // outfeat: standard with -dumpfeat; without it nullok + nulldefault: no output unless the value is given (an empty value makes the default name)
            string baseName = EmbossOutPath.DefaultBaseName("", usa);
            if (dumpfeat || a.Raw("outfeat") is not null)
            {
                seq1out = EmbossFeatout.Open(a, ctx, "outfeat", "polydot", baseName, files, date, emptyMeansDefault: !dumpfeat);
                if (seq1out is null)
                    return EmbossProgramBase.Died(ctx, "outfeat");
            }

            graph = EmbossGraphArgs.OpenDraw(a, ctx, "polydot", "graph", "Poly dotplot", null, null, null, files);
            if (graph is null)
            {
                // the feature output was opened before: its file stays (empty)
                var died = EmbossProgramBase.Died(ctx, "graph");
                return seq1out is null || seq1out.File == "stdout" ? died : died with { Files = new Dictionary<string, string> { [seq1out.File] = "" } };
            }
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var seqs = set.Seqs;
        int size = seqs.Count;
        var lines = new int[size];
        var pts = new int[size];
        var tables = new List<EmbossFeature>?[size];
        float total = 0;
        foreach (var s in seqs)
            total += (uint)s.SeqText.Length;
        total += unchecked((uint)gap * (uint)(size - 1));
        float xmargin = total * 0.15f, ymargin = total * 0.15f;
        float ticklen = xmargin * 0.1f;
        float onefifth = xmargin * 0.2f;
        int setLength = set.Length;
        int t = 0;
        while (unchecked(PolydotTicks[t] * (uint)DotNumberOfTicks) < (uint)setLength)
        {
            t++;
            if (t >= PolydotTicks.Length)
                throw new InvalidOperationException("The loop that chooses the tick gap of polydot runs past the end of its table (a sequence of more than 50 million residues): the reference program would read behind the array (from its source; beyond what an oracle can run), so there is no defined result to equal.");
        }

        int tickgap = (int)PolydotTicks[t];
        graph.AppendTitle(usa);
        graph.OpenWin(0.0f - xmargin, (total + xmargin) * 1.35f, 0.0f - ymargin, total + ymargin, ctx, date);
        graph.SetCharscale(0.3f);

        float xstart = 0.0f, ystart = 0.0f;
        // embWordMatchListConvToFeat: each table is ajFeattableNewSeq of its own sequence, i.e. ajSeqIsProt of that sequence.
        bool[] nucs = new bool[size];
        for (int i = 0; i < size; i++)
            nucs[i] = !EmbossSeqType.IsProt(seqs[i].Type, seqs[i].SeqText);
        for (int i = 0; i < size; i++)
        {
            var seq1 = seqs[i];
            string text1 = seq1.SeqText;
            float flen1 = (uint)text1.Length;
            var matcher = text1.Length >= wordlen ? new EmbossRepeatPrograms.PairWordMatcher(text1, wordlen, EmbossSeqType.IsNuc(seq1.Type, text1)) : null;
            if (matcher is { HasTable: true })
            {
                for (int j = 0; j < size; j++)
                {
                    var seq2 = seqs[j];
                    string text2 = seq2.SeqText;
                    float flen2 = (uint)text2.Length;
                    if (boxit)
                        graph.Rect(xstart, ystart, xstart + flen1, ystart + flen2);
                    List<EmbossWordMatch> matchlist;
                    if (text2.Length < wordlen)
                    {
                        ctx.Warn($"ERROR: Sequence {EmbossSequencePrograms.UsaOf(seq2)} length {text2.Length.ToString(CultureInfo.InvariantCulture)} less than word length {wordlen.ToString(CultureInfo.InvariantCulture)}");
                        matchlist = [];
                    }
                    else
                    {
                        matchlist = EmbossWordMatchMin.BuildMatchTable(matcher, text2);
                    }

                    foreach (var m in matchlist)
                    {
                        lines[i]++;
                        pts[i] += m.Length;
                        double x1 = m.Start1 + xstart;
                        double y1 = (double)m.Start2 + ystart;
                        graph.Line(x1, y1, x1 + m.Length, y1 + m.Length);
                    }

                    if (i < j && dumpfeat)
                    {
                        // embWordMatchListConvToFeat
                        string type1 = nucs[i] ? "SO:0000110" : "polypeptide_region";
                        string type2 = nucs[j] ? "SO:0000110" : "polypeptide_region";
                        char strand1 = nucs[i] ? '+' : '\0';
                        char strand2 = nucs[j] ? '+' : '\0';
                        var list1 = tables[i] ??= [];
                        var list2 = tables[j] ??= [];
                        foreach (var m in matchlist)
                        {
                            list1.Add(new EmbossFeature(type1, "wordmatch", m.Start1 + 1, m.Start1 + m.Length, 1.0, strand1, 0, [new("note", seq2.Name)]));
                            list2.Add(new EmbossFeature(type2, "wordmatch", m.Start2 + 1, m.Start2 + m.Length, 1.0, strand2, 0, [new("note", seq1.Name)]));
                        }
                    }

                    if (j == 0)
                    {
                        for (float k = 0.0f; k < (uint)text1.Length; k += tickgap)
                        {
                            graph.Line(xstart + k, ystart, xstart + k, ystart - ticklen);
                            graph.TextAtmid(xstart + k, ystart - onefifth, ((int)k).ToString(CultureInfo.InvariantCulture));
                        }

                        graph.TextAtmid(xstart + (flen1 / 2.0f), ystart - (3 * onefifth), seq1.Name);
                    }

                    if (i == 0)
                    {
                        for (float k = 0.0f; k < (uint)text2.Length; k += tickgap)
                        {
                            graph.Line(xstart, ystart + k, xstart - ticklen, ystart + k);
                            graph.TextAtend(xstart - onefifth, ystart + k, ((int)k).ToString(CultureInfo.InvariantCulture));
                        }

                        graph.TextAtlineJustify(xstart - (3 * onefifth), ystart + (flen2 / 2.0f), xstart - (3 * onefifth), ystart + flen2, seq2.Name);
                    }

                    ystart += flen2 + (float)gap;
                }
            }

            xstart += flen1 + (float)gap;
            ystart = 0.0f;
        }

        graph.TextAtstart(total + onefifth, total - onefifth, "No. Length  Lines  Points Sequence");
        for (int i = 0; i < size; i++)
        {
            string row = $"{(i + 1).ToString(CultureInfo.InvariantCulture),3} {seqs[i].SeqText.Length.ToString(CultureInfo.InvariantCulture),6} {lines[i].ToString(CultureInfo.InvariantCulture),5} {pts[i].ToString(CultureInfo.InvariantCulture),6} {seqs[i].Name}";
            graph.TextAtstart(total + onefifth, total - (onefifth * (uint)(i + 2)), row);
        }

        var outFiles = new Dictionary<string, string>();
        if (dumpfeat && seq1out is not null)
        {
            for (int i = 0; i < size; i++)
            {
                if (tables[i] is null)
                    continue;                                       // ajFeattableWrite of no table writes nothing
                string residues = seqs[i].SeqText;
                bool nuc = nucs[i];
                var seq = new EmbossReportSequence(seqs[i].Name, seqs[i].Name, "", "", residues, 1, residues.Length, 0, false, nuc);
                seq1out.Write(new EmbossReport(seq, tables[i]!, !nuc, nuc ? "N" : "P", TableLength: residues.Length, WriteWhenEmpty: true));
            }
        }

        graph.Close();
        seq1out?.Close();
        string stdout = graph.Stdout;
        if (seq1out is not null)
        {
            if (seq1out.File == "stdout")
                stdout = seq1out.Text + stdout;                      // the features were written before the graph was closed
            else
                outFiles[seq1out.File] = seq1out.Text;
        }

        return GraphResult(ctx, stdout, outFiles, graph.Files);
    }
}
