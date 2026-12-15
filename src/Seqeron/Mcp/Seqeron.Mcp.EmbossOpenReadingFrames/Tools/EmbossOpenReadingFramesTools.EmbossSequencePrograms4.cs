// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossOpenReadingFrames, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Globalization;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossOpenReadingFrames.Tools;

public partial class EmbossOpenReadingFramesTools
{
    [McpServerTool(Name = "sixpack", Title = "Genome — EMBOSS sixpack (a DNA sequence with its six frame translations and ORFs)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 sixpack: the report out.txt shows the nucleotide sequence in blocks of width bases with the translations of the three forward frames above it and (reverse, default) the complement and the three reverse frames below it (the sequence numbered or with tick numbers; ranges in upper case, highlight ranges coloured with html), then the number of open reading frames of every frame; the ORFs of at least orfminsize residues (the first and the last one even if shorter or not closed by a stop: firstorf, lastorf; mstart: only ORFs that start with M) are the protein sequences name_ORFn of the file orfs.txt (sequence format outputFormat). Equals the installed program on 400 runs (every input format of seqret, ranges and range files, all display options, the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F441.")]
    public static EmbossProgramToolResult Sixpack(
        [Description("The text of the nucleotide sequence file (any input format of seqret), or a sequence as letters.")] string sequence,
        [Description("The genetic code (-table): 0 Standard, 1 Standard with alternative initiation codons, 2 Vertebrate Mitochondrial, 3 Yeast Mitochondrial, 4 Mold/Protozoan/Coelenterate Mitochondrial, 5 Invertebrate Mitochondrial, 6 Ciliate Macronuclear, 9 Echinoderm Mitochondrial, 10 Euplotid Nuclear, 11 Bacterial, 12 Alternative Yeast Nuclear, 13 Ascidian Mitochondrial, 14 Flatworm Mitochondrial, 15 Blepharisma Macronuclear, 16 Chlorophycean Mitochondrial, 21 Trematode Mitochondrial, 22 Scenedesmus obliquus, 23 Thraustochytrium Mitochondrial.")] string? table = null,
        [Description("Count the beginning of the sequence as a possible ORF even if it is shorter than orfminsize (-firstorf, default true).")] bool firstorf = true,
        [Description("Count the end of the sequence as a possible ORF even if it is not closed by a stop or is shorter than orfminsize (-lastorf, default true).")] bool lastorf = true,
        [Description("Report only the ORFs that start with an M (-mstart, default false).")] bool mstart = false,
        [Description("Display the translations of the three reverse frames and the complement (-reverse, default true).")] bool reverse = true,
        [Description("The minimum length of an ORF in residues (-orfminsize, default 1).")] int? orfminsize = null,
        [Description("Regions to put in upper case (-uppercase), for example 4-57,78-94 or @file (one range per line; the file is one of files).")] string? uppercase = null,
        [Description("Regions to colour with html (-highlight), for example 4-57 red 78-94 green, or @file.")] string? highlight = null,
        [Description("Number the sequence at the beginning and the end of each line (-number, default true; false: numbers of the ticks).")] bool number = true,
        [Description("The number of nucleotides on a line (-width, default 60).")] int? width = null,
        [Description("The page length (-length, default 0: unlimited).")] int? length = null,
        [Description("The margin for the numbers (-margin, default 10).")] int? margin = null,
        [Description("Show the sequence name (-name, default true).")] bool name = true,
        [Description("Show the description (-description, default true).")] bool description = true,
        [Description("The number of the first base (-offset, default 1).")] int? offset = null,
        [Description("Write HTML (-html, default false).")] bool html = false,
        [Description("The sequence output format of the ORFs (-osformat, default fasta).")] string? outputFormat = null,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file of ranges).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequence));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequence;
        args.AddRange(["-sequence", SequenceSpec(null, sequence, "sequence.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (!string.IsNullOrEmpty(table))
            args.AddRange(["-table", table]);
        if (!firstorf)
            args.Add("-nofirstorf");
        if (!lastorf)
            args.Add("-nolastorf");
        if (mstart)
            args.Add("-mstart");
        if (!reverse)
            args.Add("-noreverse");
        if (orfminsize.HasValue)
            args.AddRange(["-orfminsize", orfminsize.Value.ToString(CultureInfo.InvariantCulture)]);
        if (!string.IsNullOrEmpty(uppercase))
            args.AddRange(["-uppercase", uppercase]);
        if (!string.IsNullOrEmpty(highlight))
            args.AddRange(["-highlight", highlight]);
        if (!number)
            args.Add("-nonumber");
        if (width.HasValue)
            args.AddRange(["-width", width.Value.ToString(CultureInfo.InvariantCulture)]);
        if (length.HasValue)
            args.AddRange(["-length", length.Value.ToString(CultureInfo.InvariantCulture)]);
        if (margin.HasValue)
            args.AddRange(["-margin", margin.Value.ToString(CultureInfo.InvariantCulture)]);
        if (!name)
            args.Add("-noname");
        if (!description)
            args.Add("-nodescription");
        if (offset.HasValue)
            args.AddRange(["-offset", offset.Value.ToString(CultureInfo.InvariantCulture)]);
        if (html)
            args.Add("-html");
        if (!string.IsNullOrEmpty(outputFormat))
            args.AddRange(["-osformat", outputFormat]);
        args.AddRange(["-outfile", "out.txt", "-outseq", "orfs.txt"]);
        return RunEmbossMultiProgram("sixpack", args, all, nameof(sequence), "out.txt");
    }
}
