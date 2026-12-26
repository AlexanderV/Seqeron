// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S1481
using System.Text;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

internal static partial class EmbossRepeatCommandPrograms
{
    /// <summary>
    /// <c>seqmatchall</c> (<c>emboss/seqmatchall.c</c>) from its command line (B09 WP110d, R15-9d, F431): the ACD items in the order of <c>seqmatchall.acd</c> (the sequence set, <c>-wordsize</c>, the alignment output <c>-outfile</c> with every <c>-a*</c> qualifier,
    /// default format <c>match</c>); one alignment is written per pair of sequences with word matches (<c>ajAlignWrite</c> + <c>ajAlignReset</c>), the alignment object points to the whole sequences (<c>ajAlignSetExternal</c>, <c>ajAlignSetSubRange</c>).
    /// The matches are those of <see cref="EmbossRepeatPrograms.SeqMatchAll(IReadOnlyList{string}, EmbossSequenceQualifiers?, int, CancellationToken)"/>.
    /// </summary>
        internal static EmbossRunResult SeqMatchAll(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("seqmatchall");
        ctx.InputType ??= "any";
        string usa = a.Raw("sequence") ?? "";
        var set = EmbossSeqset.Read("seqmatchall", usa, files, a.Sequence("sequence"), ctx, "any");
        if (set is null)
            return EmbossProgramBase.Died(ctx, "sequence");
        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        int wordsize;
        EmbossAlignArgs.Opened? align;
        try
        {
            wordsize = a.IntClamped("wordsize", 4, 2, int.MaxValue, ctx);
            align = EmbossAlignArgs.Open(a, ctx, "outfile", "seqmatchall", "match", EmbossOutPath.DefaultBaseName("", set.Usa), date, files, null, null, null);
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        // the members as the program holds them: -sreverse applied, every member typed by its own residues (a nucleotide member's X is N), whole sequences (-sbegin / -send are not used)
        var members = set.Seqs;
        string[] texts = [.. members.Select(m => m.SeqText)];
        bool[] nucleotide = [.. members.Select(m => EmbossSeqType.IsNuc(m.Type, m.SeqText))];
        var matches = EmbossRepeatPrograms.SeqMatchAllMembers(texts, nucleotide, wordsize, CancellationToken.None);
        var options = align.Options with { IntegerScores = true, SeqExternal = true, UnsetStrings = true, TemporaryUsa = true };
        var writer = new EmbossAlignmentWriter(align.Format, options);
        EmbossAlignedSequence Member(int i, int position, int length) => new(members[i].Name, texts[i].Substring(position, length), position, texts[i].Length - position - length, members[i].Reversed,
            members[i].Acc, members[i].Desc, EmbossSequencePrograms.UsaOf(members[i]), Type: nucleotide[i] ? "N" : "P", SubOffset: position, Full: texts[i]);
        var output = new StringBuilder();
        foreach (var pair in matches.GroupBy(m => (m.Sequence1, m.Sequence2)))
        {
            // one ajAlignWrite per pair of sequences (the matches longest first, then by position in the first and in the second sequence: wordOrderMatchTable)
            writer.Write([.. pair.OrderByDescending(m => m.Length).ThenBy(m => m.Position1).ThenBy(m => m.Position2).Select(
                m => new EmbossPairAlignment(Member(m.Sequence1, m.Position1, m.Length), Member(m.Sequence2, m.Position2, m.Length), m.Length))]);
            output.Append(writer.Take());
        }

        writer.Close();
        output.Append(writer.Take());
        var outFiles = new Dictionary<string, string>();
        var stdout = new StringBuilder();
        if (align.File == "stdout")
            stdout.Append(output);
        else
            outFiles[align.File] = output.ToString();
        return new EmbossRunResult(stdout.ToString(), EmbossRunResult.Join(ctx.Messages), 0, outFiles);
    }
}
