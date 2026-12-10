// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossMotifs, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Mcp.EmbossMotifs.Tools;

// B09 WP109 (F413): the consambig PROGRAM (the tool consambig is the library function on bare sequences).
public partial class EmbossMotifsTools
{
    [McpServerTool(Name = "consambig_program", Title = "Motifs — EMBOSS consambig program (ambiguity consensus of an alignment file)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 consambig as the PROGRAM runs it: reads an alignment in any input format of seqret (so -sbegin / -send, -snucleotide / -sprotein, names and the sequence output format are those of the program) and writes the ambiguity-code consensus (per column the residue codes OR-ed: nucleotides R = A|G ... N = any, amino acids B = D|N, Z = E|Q, J = I|L, X = all; a column of gaps only gives a gap) as one sequence named name (default the name of the input) in outputFormat. Fewer than two sequences end with the program's 'Insufficient sequences (N) to create a matrix'. The tool consambig is the same computation on bare sequences. VERIFICATION: standard output, error stream, exit status and written files equal to the installed consambig 6.6.0 on 298 of 300 recorded runs (2 end in a signal of the program: refused), every input format of seqret, ranges, output formats. B09 WP109, F413.")]
    public static EmbossProgramToolResult ConsambigProgram(
        [Description("The text of the alignment (any input format of seqret), or sequences as text; at least two sequences.")] string sequences,
        [Description("The name of the consensus sequence (-name).")] string? name = null,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        [Description("The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret.")] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequences;
        args.AddRange(["-sequence", sequences.TrimStart().StartsWith("asis::", StringComparison.OrdinalIgnoreCase) ? sequences.Trim() : "sequence.dat"]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (!string.IsNullOrEmpty(name))
            args.AddRange(["-name", name]);
        args.AddRange(["-outseq", "stdout"]);
        if (!string.IsNullOrWhiteSpace(outputFormat) && !string.Equals(outputFormat, "fasta", StringComparison.OrdinalIgnoreCase))
            args.AddRange(["-osformat", outputFormat]);
        return RunEmbossMultiProgram("consambig", args, all, nameof(sequences), "stdout");
    }
}
