// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

using Seqeron.Genomics.Analysis;

public static partial class EmbossPairwisePrograms
{
    /// <summary>
    /// <c>infoalign</c> of EMBOSS 6.6.0 (<c>emboss/infoalign.c</c>; B09 WP109, F411): one line per sequence of the alignment (the members of the set are padded with gaps to the longest), with the columns the options select:
    /// the USA, the name, the sequence length, the alignment length (the gaps at the ends do not count), the number of gaps and of gap positions inside, the identical, similar and different positions against the reference
    /// (<c>-refseq</c>: the name or the number of a sequence, 0 = the consensus of <c>embConsCalc</c>), the percentage of change, the weight and the description. <c>-html</c> writes a table.
    /// </summary>
    internal static EmbossRunResult Infoalign(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("infoalign");
        ctx.InputType ??= "gapany";
        EmbossSeqset? set;
        IEmbossScoring matrix;
        string refseq, outfile;
        float plurality, identity;
        bool html, only, heading, usa, name, seqlength, alignlength, gaps, gapcount, idcount, simcount, diffcount, change, weight, description;
        try
        {
            set = EmbossSeqset.Read("infoalign", a.Raw("sequence") ?? "", files, a.Sequence("sequence"), ctx, "gapany", aligned: true);
            if (set is null)
                return EmbossProgramBase.Died(ctx, "sequence");
            bool protein = !set.IsNuc;
            string matrixName = a.Raw("matrix") ?? (protein ? "EBLOSUM62" : "EDNAFULL");
            if (matrixName.Length == 0)
            {
                ctx.Error("Matrix is required");
                throw a.Die("matrix");
            }

            var read = ReadMatrix(matrixName, files, ctx, real: false, out var fatal);
            if (fatal is not null)
                return fatal;
            if (read is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("matrix");
            }

            matrix = read;
            refseq = a.String("refseq", "0");
            plurality = a.FloatClamped("plurality", 50.0f, 0.0f, 100.0f, ctx);
            identity = a.FloatClamped("identity", 0.0f, 0.0f, 100.0f, ctx);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName("", a.Raw("sequence") ?? "") + ".infoalign", files);
            html = a.Bool("html", false);
            only = a.Bool("only", false);
            heading = a.Bool("heading", !only);
            usa = a.Bool("usa", !only);
            name = a.Bool("name", !only);
            seqlength = a.Bool("seqlength", !only);
            alignlength = a.Bool("alignlength", !only);
            gaps = a.Bool("gaps", !only);
            gapcount = a.Bool("gapcount", !only);
            idcount = a.Bool("idcount", !only);
            simcount = a.Bool("simcount", !only);
            diffcount = a.Bool("diffcount", !only);
            change = a.Bool("change", !only);
            weight = a.Bool("weight", !only);
            description = a.Bool("description", !only);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var seqs = set.Seqs;
        int nseqs = seqs.Count;

        // the output file was opened by the ACD item: it stays (empty) when the program stops
        var opened = outfile == "stdout" ? new Dictionary<string, string>() : new Dictionary<string, string> { [outfile] = "" };

        // infoalign_Getrefseq: a sequence name, else a number (0 = the consensus)
        int nrefseq = -2;
        for (int i = 0; i < nseqs && nrefseq == -2; i++)
        {
            if (string.Equals(seqs[i].Name, refseq, StringComparison.Ordinal))
                nrefseq = i;
        }

        if (nrefseq == -2)
        {
            if (!AcdCommandLine.TryToInt(refseq, out int number))
                return EmbossProgramBase.Fatal(ctx, $"\n   EMBOSS An error in infoalign.c at line 570:\nReference sequence is not a sequence ID or a number: {refseq}") with { Files = opened };
            if (number < 0 || number > nseqs)
                return EmbossProgramBase.Fatal(ctx, $"\n   EMBOSS An error in infoalign.c at line 574:\nReference sequence number < 0 or > number of input sequences: {number}") with { Files = opened };
            nrefseq = number - 1;
        }

        // the consensus: the plurality as a part of the total weight, the identity as a number of sequences
        float totweight = 0f;
        foreach (var s in seqs)
            totweight += s.Weight;
        float fplural = totweight * plurality / 100;
        int ident = nseqs * (int)identity / 100;
        // embConsCalc runs whatever the reference is (a matrix that is read past its rows poisons the run even when a sequence of the set is the reference: B09 WP112b)
        var rows = seqs.Select(s => s.SeqText).ToList();
        string consensus = EmbossConsensus.EmbossConsensusScored(rows, SetResidueType(a.Sequence("sequence"), set), fplural, ident, 0.0f, seqs.Select(s => s.Weight).ToList(),
            gaps: false, keepCase: true, writeAsNucleotide: false, matrix, "sequence", set.IsNuc);
        string reference = nrefseq == -1 ? consensus : seqs[nrefseq].SeqText;

        var o = new StringBuilder();
        if (html)
            o.Append("<table border cellpadding=4 bgcolor=\"#FFFFF0\">\n");
        if (heading)
        {
            o.Append(html ? "<tr>" : "# ");
            if (usa)
                o.Append(html ? "<th>USA</th>" : "USA".PadRight(16));
            if (name)
                o.Append(html ? "<th>Name</th>" : "Name".PadRight(12));
            if (seqlength)
                o.Append(html ? "<th>Sequence Length</th>" : "SeqLen\t");
            if (alignlength)
                o.Append(html ? "<th>Aligned Length</th>" : "AlignLen\t");
            if (gaps)
                o.Append(html ? "<th>Gaps</th>" : "Gaps\t");
            if (gapcount)
                o.Append(html ? "<th>Gap Length</th>" : "GapLen\t");
            if (idcount)
                o.Append(html ? "<th>Identity</th>" : "Ident\t");
            if (simcount)
                o.Append(html ? "<th>Similarity</th>" : "Similar\t");
            if (diffcount)
                o.Append(html ? "<th>Difference</th>" : "Differ\t");
            if (change)
                o.Append(html ? "<th>% Change</th>" : "% Change\t");
            if (weight)
                o.Append(html ? "<th>Weight</th>" : "Weight\t");
            if (description)
                o.Append(html ? "<th>Description</th>" : "Description");
            o.Append(html ? "</tr>\n" : "\n");
        }

        for (int i = 0; i < nseqs; i++)
        {
            var seq = seqs[i];
            string usaText = seq.Usa.Length > 0 ? seq.Usa : EmbossFeatureReports.MakeUsa(seq);
            if (usaText.Length == 0)
                usaText = "-";
            string nameText = seq.Name.Length > 0 ? seq.Name : "-";
            var st = InfoCompare(reference, seq.SeqText, matrix);
            if (html)
                o.Append("<tr>");
            if (usa)
                InfoStr(o, usaText, html, description || weight || change || diffcount || simcount || idcount || gapcount || gaps || seqlength || alignlength || name, 18);
            if (name)
                InfoStr(o, nameText, html, description || weight || change || diffcount || simcount || idcount || gapcount || gaps || seqlength || alignlength, 14);
            if (seqlength)
                InfoInt(o, st.SeqLength, html, description || weight || change || diffcount || simcount || idcount || gapcount || gaps || alignlength);
            if (alignlength)
                InfoInt(o, st.AlignLength, html, description || weight || change || diffcount || simcount || idcount || gapcount || gaps);
            if (gaps)
                InfoInt(o, st.Gaps, html, description || weight || change || diffcount || simcount || idcount || gapcount);
            if (gapcount)
                InfoInt(o, st.GapCount, html, description || weight || change || diffcount || simcount || idcount);
            if (idcount)
                InfoInt(o, st.IdCount, html, description || weight || change || diffcount || simcount);
            if (simcount)
                InfoInt(o, st.SimCount, html, description || weight || change || diffcount);
            if (diffcount)
                InfoInt(o, st.DifCount, html, description || weight || change);
            if (change)
                InfoFloat(o, st.Change, html, description || weight);
            if (weight)
                InfoFloat(o, seq.Weight, html, description);
            if (description)
                InfoStr(o, seq.Desc, html, false, 0);
            o.Append(html ? "</tr>\n" : "\n");
        }

        if (html)
            o.Append("</table>\n");
        string text = o.ToString();
        if (outfile == "stdout")
            return new EmbossRunResult(text, EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string>());
        return new EmbossRunResult("", EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string> { [outfile] = text });
    }

    private readonly record struct InfoCounts(int SeqLength, int AlignLength, int Gaps, int GapCount, int IdCount, int SimCount, int DifCount, float Change);

    // the type of the members of a set that embConsCalc scores: the members are typed on their own when they are read (a protein-like member of a nucleic set keeps its X), unless -snucleotide / -sprotein give the type of all of them
    internal static ConsensusResidueType SetResidueType(EmbossSequenceQualifiers q, EmbossSeqset set) =>
        q.Protein ? ConsensusResidueType.Protein : q.Nucleotide ? ConsensusResidueType.Nucleotide : ConsensusResidueType.Auto;

    // infoalign_Compare: the ends of the sequence that are gaps are ignored; inside, a run of gaps is one gap and every gap character a gap position; a residue is identical to the reference residue (any case),
    // else similar when the matrix scores it above 0, else different (also a residue behind the end of the reference). A sequence of gaps only has no residue to stop the scan: the reference reads past the buffer.
    private static InfoCounts InfoCompare(string r, string s, IEmbossScoring matrix)
    {
        int begin = 0;
        while (begin < s.Length && s[begin] == '-')
            begin++;
        int end = s.Length - 1;
        while (end >= 0 && s[end] == '-')
            end--;
        if (begin >= s.Length || end < 0)
            throw new InvalidOperationException("infoalign: a sequence of gaps only: the reference program reads before and behind the buffer of the sequence (infoalign_Compare).");
        int gaps = 0, gapcount = 0, idcount = 0, simcount = 0, difcount = 0;
        bool inGap = false;
        for (int i = begin; i <= end; i++)
        {
            if (s[i] == '-')
            {
                if (!inGap)
                {
                    inGap = true;
                    gaps++;
                }

                gapcount++;
            }
            else
            {
                inGap = false;
                if (i >= r.Length)
                    difcount++;
                else if (char.ToUpperInvariant(r[i]) == char.ToUpperInvariant(s[i]))
                    idcount++;
                else if (matrix.Score(matrix.CodeK(r[i]), matrix.CodeK(s[i])) > 0)
                    simcount++;
                else
                    difcount++;
            }
        }

        int alignlength = end - begin + 1;
        float change = (float)(alignlength - idcount) * 100.0f / alignlength;
        return new InfoCounts(idcount + simcount + difcount, alignlength, gaps, gapcount, idcount, simcount, difcount, change);
    }

    private static void InfoFloat(StringBuilder o, float num, bool html, bool after)
    {
        if (html)
            o.Append("<td>");
        o.Append(CFormat.Fixed(num, 6));
        if (html)
            o.Append("</td>\n");
        else if (after)
            o.Append('\t');
    }

    private static void InfoInt(StringBuilder o, int num, bool html, bool after)
    {
        if (html)
            o.Append("<td>");
        o.Append(num.ToString(CultureInfo.InvariantCulture));
        if (html)
            o.Append("</td>\n");
        else if (after)
            o.Append('\t');
    }

    private static void InfoStr(StringBuilder o, string str, bool html, bool after, int minlength)
    {
        if (html)
            o.Append("<td>");
        if (html || !after || minlength == 0)
            o.Append(str);
        else
            o.Append(str.PadRight(minlength));
        if (html)
            o.Append("</td>\n");
        else if (after && str.Length >= minlength)
            o.Append('\t');
    }
}
