// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Text;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Alignment.Tools;
using static Seqeron.Mcp.Alignment.Tools.AlignmentTools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

public partial class EmbossPairwiseAlignmentTools
{
    [McpServerTool(Name = "merger", Title = "Pairwise — EMBOSS merger (merge two overlapping sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 merger: merges two overlapping nucleotide sequences into one. A global alignment with free end gaps (the program's embAlignPathCalc / embAlignWalkNWMatrix: single-precision path matrices, a gap of length k costs gapOpen + (k - 1) * gapExtend, EDNAFULL scores or the named matrix) is walked column by column: identical bases are copied, an N takes the other sequence's base, and a mismatch or gap takes the base of the sequence with the better quality around the position (2 points per A/C/G/T/U, 1 per other IUPAC code, 0 per N and off the end, windows of 5, 10, 20 on both sides, equal = sequence A) and is listed in conflicts (positions 1-based, '.' = gap). The unaligned head / tail of the sequence that sticks out is appended; mergedSequence is lower case except the bases chosen at conflicts and next to an N (upper case), as the program writes it. Verified against merger 6.6.0 on 450 random overlapping read pairs (point errors, indels, N / IUPAC codes, lower case, six gap-penalty settings): merged sequence, conflict lines and score equal on all. The program's own quirks are reproduced: the tail lines it appends to the alignment output (the warnings about unaligned ends are appended to the last conflict line) and the tail that is written twice into the merged sequence when both sequences have unaligned residues at the end (alignFormat / alignQualifiers return the program's text, verified on 620 runs including -aformat debug). Input sequences are read as EMBOSS reads them (A4-3, one shared reader): only letters and '*' are kept; gap characters (- . ~ ?), '#', '+', '_', digits, blanks and every other character are dropped first, and positions, lengths and scores count the cleaned sequence (e.g. needle of AC-GTTAGC.TT* and ACGTTAGCTT: score 58, length 11, as the program).")]
    public static MergerResultDto Merger(
        [Description("First sequence (merger -asequence).")] string sequenceA,
        [Description("Second sequence (merger -bsequence).")] string sequenceB,
        [Description("Gap opening penalty (-gapopen, 0..100, default 50): a gap of length 1.")] double gapOpen = 50,
        [Description("Gap extension penalty (-gapextend, 0..10, default 5).")] double gapExtend = 5,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(MergerQualifiersDescription)] string? sequenceQualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("The alignment format of the program's output (-aformat: every format of EMBOSS, for example simple (the program's default), pair, markx0 .. markx10, sam, tcoffee, fasta, srspair, debug): with it (or with alignQualifiers) the tool runs the program itself and returns in 'alignment' the text the installed program writes to -outfile (the alignment of the overlap and the 'Conflicts' / 'WARNING' lines the program appends); the sequences are named a and b.")] string? alignFormat = null,
        [Description("Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal -awidth 60 -aname x ...; returns 'alignment' like alignFormat. With the program's own sequence qualifiers the inputs are those of sequenceQualifiers (-sbegin1 ..., -sbegin2 ...).")] string? alignQualifiers = null)
    {
        RequireSequence(sequenceA, nameof(sequenceA));
        RequireSequence(sequenceB, nameof(sequenceB));
        string? programText = null;
        if (alignFormat is not null || alignQualifiers is not null)
        {
            var files = new Dictionary<string, string> { ["a.fasta"] = $">a\n{sequenceA}\n", ["b.fasta"] = $">b\n{sequenceB}\n" };
            var args = new List<string> { "-asequence", "a.fasta", "-bsequence", "b.fasta", "-gapopen", gapOpen.ToString("R", System.Globalization.CultureInfo.InvariantCulture), "-gapextend", gapExtend.ToString("R", System.Globalization.CultureInfo.InvariantCulture) };
            if (!string.IsNullOrWhiteSpace(matrix))
            {
                if (matrix.Contains('\n'))
                    files["matrix.dat"] = matrix;
                args.AddRange(["-datafile", matrix.Contains('\n') ? "matrix.dat" : matrix.Trim()]);
            }

            if (!string.IsNullOrWhiteSpace(sequenceQualifiers))
                args.AddRange(sequenceQualifiers.Split(' ', StringSplitOptions.RemoveEmptyEntries));
            if (!string.IsNullOrEmpty(alignFormat))
                args.AddRange(["-aformat", alignFormat]);
            if (!string.IsNullOrWhiteSpace(alignQualifiers))
                args.AddRange(alignQualifiers.Split(' ', StringSplitOptions.RemoveEmptyEntries));
            args.AddRange(["-outfile", "stdout", "-outseq", "merged.fasta"]);
            programText = RunEmbossMultiProgram("merger", args, files, nameof(alignFormat), "stdout").Text;
        }

        var q = sequenceQualifiers is null ? null : EmbossSequenceQualifiers.ParseInputs("merger", sequenceQualifiers);
        var r = q is null
            ? EmbossPairwisePrograms.Merger(sequenceA, sequenceB, ResolveMatrix(matrix), gapOpen, gapExtend, cancellationToken)
            : EmbossPairwisePrograms.MergerProgram(
                new EmbossSequence("a", sequenceA, "", q[0]),
                new EmbossSequence("b", sequenceB, "", q[1]),
                ResolveMatrix(matrix), gapOpen, gapExtend, cancellationToken);
        return new MergerResultDto(
            r.MergedSequence, r.Score, r.StartA, r.StartB, r.AlignedA, r.AlignedB,
            r.Conflicts.Select(c => new MergerConflictDto(c.PositionA, c.BaseA.ToString(), c.PositionB, c.BaseB.ToString(), c.Using.ToString())).ToArray(),
            r.Warnings.ToArray(), programText);
    }
}
