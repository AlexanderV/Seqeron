// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127
using System.Text;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

public static partial class EmbossPairwisePrograms
{
    /// <summary>
    /// <c>aligncopy</c> of EMBOSS 6.6.0 (<c>emboss/aligncopy.c</c>; B09 WP109, F409): reads an alignment (a sequence set) and writes it in the format of <c>-outfile</c> (<c>ajAlignDefine</c>: every member with its range, its offsets and its direction,
    /// the length of the alignment is the length of the longest member). <c>-name</c> and <c>-comment</c> make the header (<c>Alignment: NAME</c>, a blank line, the comment); <c>-append</c> appends instead of setting it.
    /// A set whose members differ in length is refused: the reference reads the characters behind the end of the shorter rows (<c>alignConsStats</c>).
    /// </summary>
    internal static EmbossRunResult Aligncopy(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => AlignCopyProgram("aligncopy", a, files, pairs: false);

    /// <summary>
    /// <c>aligncopypair</c> of EMBOSS 6.6.0 (<c>emboss/aligncopypair.c</c>; B09 WP109, F409): the same for every pair of the set (<c>ajAlignDefineSS</c>: the range of each sequence is cut out of the row,
    /// the length of the alignment is the shorter of the two sequences before the cut).
    /// </summary>
    internal static EmbossRunResult Aligncopypair(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files) => AlignCopyProgram("aligncopypair", a, files, pairs: true);

    private static EmbossRunResult AlignCopyProgram(string program, EmbossAcdArgs a, IReadOnlyDictionary<string, string> files, bool pairs)
    {
        var ctx = EmbossProgramBase.Context(program);
        ctx.InputType ??= "gapany";
        EmbossSeqset? set;
        string name, comment;
        bool append;
        EmbossAlignArgs.Opened? align;
        try
        {
            set = EmbossSeqset.Read(program, a.Raw("sequences") ?? "", files, a.Sequence("sequences"), ctx, "gapany", aligned: true);
            if (set is null)
                return EmbossProgramBase.Died(ctx, "sequences");
            name = a.String("name", "");
            comment = a.String("comment", "");
            append = a.Bool("append", false);
            string baseName = EmbossOutPath.DefaultBaseName("", a.Raw("sequences") ?? "");
            var admission = new EmbossAlignArgs.AlignAdmission
            {
                Debug = true,
                MinSequences = pairs ? 2 : set.Seqs.Count,
                MaxSequences = pairs ? 2 : set.Seqs.Count,
                Header = AlignCopyHeader(name, comment),
                UnsetStrings = true,
                TemporaryUsa = true,
            };
            align = EmbossAlignArgs.Open(a, ctx, "outfile", program, "simple", baseName, EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files, null, null, null, admission);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        _ = append;                                                                // the header of a new alignment is empty: appending to it is setting it (ajAlignSetHeaderApp)
        var seqs = set.Seqs;
        if (pairs)
        {
            // alignWriteSeqformat reads data->LenAli of the first alignment: with fewer than two sequences there is none and the reference dereferences NULL (SIGSEGV)
            if (seqs.Count < 2 && align.Format is not (EmbossAlignFormat.Unknown or EmbossAlignFormat.Multiple or EmbossAlignFormat.Pair or EmbossAlignFormat.Simple or EmbossAlignFormat.Srs or EmbossAlignFormat.SrsPair
                or EmbossAlignFormat.Markx0 or EmbossAlignFormat.Markx1 or EmbossAlignFormat.Markx2 or EmbossAlignFormat.Markx3 or EmbossAlignFormat.Markx10 or EmbossAlignFormat.Match or EmbossAlignFormat.Score
                or EmbossAlignFormat.Sam or EmbossAlignFormat.TCoffee or EmbossAlignFormat.Debug))
                throw new InvalidOperationException($"aligncopypair: a sequence-style output format ({EmbossAlignmentWriter.FormatName(align.Format)}) of fewer than two sequences: the reference reads the length of the first alignment through a NULL pointer (alignWriteSeqformat, SIGSEGV).");
            var alignments = new List<EmbossMultiAlignment>();
            for (int i = 0; i < seqs.Count - 1; i++)
                for (int j = i + 1; j < seqs.Count; j++)
                    alignments.Add(DefineSS(seqs[i], seqs[j]));
            if (alignments.Count == 0)
                align.Writer.WriteNone();
            else
                align.Writer.Write(alignments);
        }
        else if (seqs.Count > 0)
        {
            int len = seqs.Max(s => s.Seq.Length);
            if (seqs.Any(s => s.Seq.Length != len))
                throw new InvalidOperationException($"{program}: the sequences of the set differ in length; the reference reads the characters behind the end of the shorter ones (alignConsStats), which is undefined (B09 WP109).");
            align.Writer.Write(new EmbossMultiAlignment([.. seqs.Select(m => Member(m, CopySeq(m)))], len));
        }

        align.Writer.Close();
        var stdout = new StringBuilder();
        var outFiles = new Dictionary<string, string>();
        if (align.File == "stdout")
            stdout.Append(align.Writer.Take());
        else
            outFiles[align.File] = align.Writer.Take();
        return new EmbossRunResult(stdout.ToString(), EmbossRunResult.Join(ctx.Messages), 0, outFiles);
    }

    // "Alignment: NAME\n\n" + the comment (aligncopy.c)
    private static string AlignCopyHeader(string name, string comment) => (name.Length > 0 ? $"Alignment: {name}\n\n" : "") + comment;

    private static EmbossSeq CopySeq(EmbossSeq s) => s.Copy();

    // alignDataSetSequence: the range, the offsets and the direction of the sequence as the set holds it; the USA is that of the copy the alignment keeps (ajSeqGetUsaS)
    private static EmbossAlignedSequence Member(EmbossSeq s, EmbossSeq? copy = null) =>
        new(s.Name, s.SeqText, s.Offset, s.Offend, s.Reversed, s.Acc, s.Desc, (copy ?? s).Usa.Length > 0 ? (copy ?? s).Usa : EmbossFeatureReports.MakeUsa(copy ?? s), s.Weight, EmbossSeqRange.GetBegin(s), EmbossSeqRange.GetEnd(s), s.Type, s.Sv);

    // ajAlignDefineSS: the data of the untrimmed sequences, the rows of the copies cut to their range (ajSeqTrim); the statistics read the memory of the cut rows up to the length of the alignment
    private static EmbossMultiAlignment DefineSS(EmbossSeq first, EmbossSeq second)
    {
        int lenAli = Math.Min(first.Seq.Length, second.Seq.Length);
        var rows = new List<EmbossAlignedSequence>();
        foreach (var s in new[] { first, second })
        {
            var copy = CopySeq(s);
            var data = Member(s, copy);
            int len = s.Seq.Length + s.Offset + s.Offend - EmbossAlignmentWriter.CountGaps(s.SeqText);
            copy.Seq.Clear().Append(EmbossAlignmentWriter.StandardizeGaps(s.SeqText));
            var buffer = (copy.SeqText + "\0").ToCharArray();
            EmbossSeqRange.Trim(copy, buffer);
            data = data with { Usa = copy.Usa.Length > 0 ? copy.Usa : EmbossFeatureReports.MakeUsa(copy), Len = len };
            string trimmed = copy.SeqText;
            string raw = (trimmed + new string(buffer, trimmed.Length, buffer.Length - trimmed.Length)).PadRight(lenAli, '\0')[..lenAli];
            rows.Add(data with { Row = trimmed, Raw = raw });
        }

        return new EmbossMultiAlignment(rows, lenAli);
    }
}
