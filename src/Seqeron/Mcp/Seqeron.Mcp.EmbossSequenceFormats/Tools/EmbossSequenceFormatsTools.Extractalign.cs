// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossSequenceFormats, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.EmbossSequenceFormats.Tools;

// B09 WP109 (F410): extractalign.
public partial class EmbossSequenceFormatsTools
{
    [McpServerTool(Name = "extractalign", Title = "Genome — EMBOSS extractalign (extract regions from a multiple alignment)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 extractalign: the same regions (default the whole range of the set, narrowed by -sbegin / -send) are cut out of every sequence of an aligned set and the pieces are joined, so the columns stay aligned; regions are as for extractseq ('4-57,78-94', '1:45 67=99'). Returns the aligned set in outputFormat (gaps are kept in the output formats that have them). VERIFICATION: standard output, error stream, exit status and written files equal to the installed extractalign 6.6.0 on 289 of 300 recorded runs (11 end in a signal of the program: refused), every input format of seqret, ranges, output formats. B09 WP109, F410.")]
    public static EmbossProgramToolResult Extractalign(
        [Description("The text of the alignment (any input format of seqret), or sequences as text; shorter sequences are padded with gaps.")] string sequences,
        [Description("The regions (-regions): '4-57,78-94', '1:45 67=99'; default the range of the set.")] string? regions = null,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        [Description("The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret.")] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE.")] string? sequenceValue = null)
    {
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequences;
        args.AddRange(["-sequence", SequenceSpec(sequenceValue, sequences, "sequence.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (!string.IsNullOrEmpty(regions))
            args.AddRange(["-regions", regions]);
        return RunEmbossSequenceProgram("extractalign", args, all, outputFormat, nameof(sequences));
    }
}
