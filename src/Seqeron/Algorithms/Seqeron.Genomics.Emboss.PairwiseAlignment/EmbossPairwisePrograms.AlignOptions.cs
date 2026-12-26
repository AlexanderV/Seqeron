// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

public static partial class EmbossPairwisePrograms
{
    /// <summary>
    /// What an alignment program tells <c>ajalign.c</c> about its alignment (B09 WP110b, R15-9a, F418): the matrix and the gap penalties it prints (<c>ajAlignSetMatrixFloat</c> / <c>ajAlignSetMatrixInt</c>, <c>ajAlignSetGapR</c> / <c>ajAlignSetGapI</c>), whether the scores are
    /// integers, whether it stored the statistics itself (<c>ajAlignSetStats</c>: <c>stretcher</c>, <c>matcher</c>), the default of <c>-aglobal</c> and the limits of the number of sequences (<c>minseqs</c> / <c>maxseqs</c> of the ACD item, 2 / 2). The caller adds what the command line
    /// decides (<see cref="EmbossAlignOptions.CommandLine"/>, <see cref="EmbossAlignOptions.RunDate"/>, <see cref="EmbossAlignOptions.ReportFile"/>, <see cref="EmbossAlignOptions.FormatString"/>, <see cref="EmbossAlignOptions.Width"/>, the <c>-a*show</c> flags and <c>-aglobal</c>).
    /// </summary>
    /// <param name="program">The program: <c>needle</c>, <c>water</c>, <c>stretcher</c>, <c>matcher</c>, <c>supermatcher</c>, <c>needleall</c>, <c>wordfinder</c>.</param>
    /// <param name="matrix">The matrix the program used (null: it set none).</param>
    /// <param name="gapOpen">The gap-open penalty it printed (null: none).</param>
    /// <param name="gapExtend">The gap-extension penalty it printed (null: none).</param>
    public static EmbossAlignOptions AlignOptions(string program, SubstitutionMatrix? matrix, double? gapOpen, double? gapExtend)
    {
        ArgumentNullException.ThrowIfNull(program);
        bool integer = program is "stretcher" or "matcher";                  // ajAlignSetGapI / ajAlignSetScoreI / ajAlignSetMatrixInt, and the statistics of the program
        return new EmbossAlignOptions
        {
            Program = program,
            Matrix = matrix,
            MatrixName = matrix is null ? "" : MatrixFileName(matrix),
            GapPenalty = gapOpen,
            ExtendPenalty = gapExtend,
            IntegerScores = integer,
            IntegerMatrix = integer,
            StatisticsSetByProgram = integer,
            Global = program is "needle" or "needleall" or "stretcher",
            MinSequences = 2,
            MaxSequences = 2,
            RefSeq = program == "supermatcher" ? 1 : 0,                     // ajAlignSetRefSeqIndx(align, 1): the target set is the reference sequence of SAM
        };
    }
}
