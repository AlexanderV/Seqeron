// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S1481
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms;

public static partial class EmbossPairwisePrograms
{
    /// <summary>
    /// <c>merger</c> (<c>emboss/merger.c</c>) from its command line (B09 WP110d, R15-9d, F432): the ACD items in the order of <c>merger.acd</c> (<c>-asequence</c>, <c>-bsequence</c>, <c>-datafile</c>, <c>-gapopen</c>, <c>-gapextend</c>, the alignment output <c>-outfile</c> with every
    /// <c>-a*</c> qualifier, default format <c>simple</c>, global; the merged sequence <c>-outseq</c>), then the program: the two sequences are lower-cased and merged (<see cref="Merger"/>), the alignment is reported (<c>embAlignReportGlobal</c>) and written, the merged sequence is
    /// written, the alignment is closed (its tail holds the warnings and the table of conflicts).
    /// </summary>
    /// <exception cref="InvalidOperationException">The reference program reads beyond a row of the alignment it built (the rows of unequal length: the result is not defined).</exception>
    internal static EmbossRunResult MergerCommand(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("merger");
        ctx.InputType ??= "any";
        var allA = EmbossProgramBase.Open("merger", a, files, ctx, "any", "asequence", single: true);
        if (allA is null)
            return EmbossProgramBase.Died(ctx, "asequence");
        var seqA = allA.Next()!;
        bool protein = EmbossSeqType.IsProt(seqA.Type, seqA.SeqText);
        var allB = EmbossProgramBase.Open("merger", a, files, ctx, protein ? "stopprotein" : "nucleotide", "bsequence", single: true);
        if (allB is null)
            return EmbossProgramBase.Died(ctx, "bsequence");
        var seqB = allB.Next()!;
        IEmbossScoring matrix;
        SubstitutionMatrix writerMatrix;
        IEmbossScoring? writerScoring;
        float gapopen, gapextend;
        EmbossAlignArgs.Opened? align;
        EmbossOutseqOptions outOptions;
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        try
        {
            string matrixName = a.Raw("datafile") ?? (protein ? "EBLOSUM62" : "EDNAFULL");
            var read = ReadMatrix(matrixName, files, ctx, real: true, out var fatal);
            if (fatal is not null)
                return fatal;
            if (read is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("datafile");
            }

            matrix = read;
            (writerMatrix, writerScoring) = WriterMatrix(read);
            gapopen = a.FloatClamped("gapopen", 50.0f, 0.0f, 100.0f, ctx);
            gapextend = a.FloatClamped("gapextend", 5.0f, 0.0f, 10.0f, ctx);
            align = EmbossAlignArgs.Open(a, ctx, "outfile", "merger", "simple", EmbossOutPath.DefaultBaseName(seqA.Name, a.Raw("asequence") ?? ""), date, files, writerMatrix, gapopen, gapextend, scoring: writerScoring);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
            outOptions = a.Seqout("outseq", seqA.Name, a.Raw("asequence") ?? "") with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        var stream = new EmbossSeqoutStream("merger", ctx, outOptions, null);
        if (stream.OpenFailed)
            return EmbossRunResults.From(stream.DiedOutput());
        gapopen = RoundFloat(gapopen, 8);
        gapextend = RoundFloat(gapextend, 8);

        // ajSeqFmtLower, then the merge: the sequences as read (merger does not trim them)
        string textA = seqA.SeqText.ToLowerInvariant(), textB = seqB.SeqText.ToLowerInvariant();
        var merged = MergerCore(textA, textB, seqA.Name, seqB.Name, matrix, gapopen, gapextend, CancellationToken.None);
        var (rowA, rowB) = MergerReportRows(textA, textB, merged.AlignedA, merged.AlignedB, merged.StartA, merged.StartB);
        if (rowA.Length != rowB.Length)
            throw new InvalidOperationException("merger: the two rows of the reported alignment have different lengths (a NUL byte read in front of the second sequence ends the row): the reference program then reads beyond a row and its result is not defined.");
        var options = align.Options with { Global = a.BoolAssoc("outfile", "aglobal") ?? true };
        var writer = new EmbossAlignmentWriter(align.Format, options);
        writer.SetTailApp(merged.Tail);
        // ajSeqNewRangeC(row, offset, offend, reversed): a reversed sequence takes the two offsets the other way round
        EmbossAlignedSequence Row(EmbossSeq s, string row) => new(s.Name, row, s.Reversed ? s.Offend : s.Offset, s.Reversed ? s.Offset : s.Offend, s.Reversed, s.Acc, s.Desc, UsaOf(s));
        writer.Write([new EmbossPairAlignment(Row(seqA, rowA), Row(seqB, rowB), merged.Score)]);
        string alignment = writer.Take();

        // the merged sequence goes out under the name of the first sequence
        EmbossProgramBase.AssignSeq(seqA, merged.MergedSequence);
        stream.Write(seqA);
        var seqResult = EmbossRunResults.From(stream.Close());
        writer.Close();
        string tail = writer.Take();

        var outFiles = new Dictionary<string, string>(seqResult.Files);
        string stdout = seqResult.Stdout;
        if (EmbossSharedOutputs.SameTarget(align.File, stream.MainPath))
        {
            // two streams on one file (or one stream, the standard output): the alignment, then the sequence; the sequence output is closed first, then the alignment (with its tail)
            var shared = new EmbossSharedOutputs();
            int first = shared.Open(align.File), second = shared.Open(stream.MainPath);
            shared.Write(first, alignment);
            shared.Write(second, EmbossProgramBase.FileKey(stream.MainPath) is { } key ? seqResult.Files.GetValueOrDefault(key, "") : seqResult.Stdout);
            if (second != first)
                shared.Close(second);
            shared.Write(first, tail);
            return shared.Apply(seqResult with { Stdout = "" });
        }

        if (align.File is "stdout" or "/dev/stdout")
            stdout += alignment + tail;
        else
            outFiles[align.File] = alignment + tail;
        return new EmbossRunResult(stdout, seqResult.Stderr, seqResult.ExitCode, outFiles);
    }

    // embAlignReportGlobal: the full rows of the two sequences (the unaligned heads, the walk, the unaligned tails; spaces for what the other sequence lacks), cut at the first NUL byte
    // (ajSeqNewRangeC reads a C string) and with the gap characters made '-' (ajSeqGapStandard). The head of the shorter-leading sequence is copied with an index that starts one
    // below the sequence (b[i - nc] after ++nc: the byte before the string, a NUL). That read needs start1 > start2 > 0 (or the mirror image), which embAlignWalkNWMatrix never returns: a step that leaves
    // the matrix by a gap stops at index 0 and only a diagonal step reaches -1, so at least one start is 0 (proof from the C source and 31 694 reports of the installed program: scripts/alignment/probe_merger_starts.py,
    // EmbossMerger_WalkStarts_Tests; B09 WP110e, F435). The emulation is kept as the defensive form of the same code; the refusal below can not be reached either.
    private static (string RowA, string RowB) MergerReportRows(string a, string b, string m, string n, int start1, int start2)
    {
        static int Gaps(string s) => s.Count(c => c is '-' or '~' or '.' or '?' or ' ');
        var fa = new StringBuilder();
        var fb = new StringBuilder();
        static char At(string s, int i) => i >= 0 && i < s.Length ? s[i] : '\0';
        if (start1 > start2)
        {
            for (int i = 0; i < start1; ++i)
                fa.Append(a[i]);
            int nc = start1 - start2, k;
            for (k = 0; k < nc; ++k)
                fb.Append(' ');
            for (++nc; k < start1; ++k)
                fb.Append(At(b, k - nc));
        }
        else if (start2 > start1)
        {
            for (int i = 0; i < start2; ++i)
                fb.Append(b[i]);
            int nc = start2 - start1, k;
            for (k = 0; k < nc; ++k)
                fa.Append(' ');
            for (++nc; k < start2; ++k)
                fa.Append(At(a, k - nc));
        }

        int apos = start1 + m.Length - Gaps(m);
        int bpos = start2 + n.Length - Gaps(n);
        fa.Append(m);
        fb.Append(n);
        int alen = a.Length - apos, blen = b.Length - bpos;
        if (alen > blen)
        {
            fa.Append(a, apos, alen);
            for (int i = 0; i < blen; ++i)
                fb.Append(b[bpos + i]);
            fb.Append(' ', alen - blen);
        }
        else if (blen > alen)
        {
            fb.Append(b, bpos, blen);
            for (int i = 0; i < alen; ++i)
                fa.Append(a[apos + i]);
            fa.Append(' ', blen - alen);
        }
        else
        {
            fa.Append(a, apos, alen);
            fb.Append(b, bpos, blen);
        }

        static string Standard(StringBuilder sb)
        {
            string s = sb.ToString();
            int nul = s.IndexOf('\0');
            if (nul >= 0)
                s = s[..nul];
            return s.Replace('~', '-').Replace('.', '-').Replace('?', '-').Replace(' ', '-');
        }

        return (Standard(fa), Standard(fb));
    }
}
