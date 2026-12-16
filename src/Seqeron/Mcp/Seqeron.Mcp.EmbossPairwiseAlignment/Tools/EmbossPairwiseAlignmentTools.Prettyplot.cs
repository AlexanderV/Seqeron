// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

// B09 WP111 (F440): the program prettyplot of EMBOSS 6.6.0.
public partial class EmbossPairwiseAlignmentTools
{
    private static void AddFlag(List<string> args, string name, bool? value)
    {
        if (value.HasValue)
            args.Add(value.Value ? "-" + name : "-no" + name);
    }

    [McpServerTool(Name = "prettyplot", Title = "Alignment — EMBOSS prettyplot (a multiple alignment drawn with boxes, colours and a consensus)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 prettyplot: draws a multiple alignment with the consensus, the boxes round the residues that match it and the colours of the residues (the data of the drawing: -graph data writes one file per page, prettyplot1.dat, prettyplot2.dat ...: Text1 / Text2 / Text3 the names, the residues and the numbers, Line the boxes, Shaded Rectangle the filled boxes, each with its colour number 0 BLACK, 1 RED, 2 YELLOW, 3 GREEN, 4 AQUAMARINE, 5 PINK, 6 WHEAT, 7 GREY, 8 BROWN, 9 BLUE, 10 BLUEVIOLET, 11 CYAN, 12 TURQUOISE, 13 MAGENTA, 14 SALMON, 15 WHITE). The residues of a column are scored against each other with the matrix (matrix: EBLOSUM62 for protein, EDNAFULL for nucleic sets) times the weight of the sequence; the consensus of a column is the residue with the largest matching weight when it reaches ratio times the weight of the set (-plurality), the four collision checks of alternative apply when collision is false; identity requires that many identical residues in the column. Colouring: colourByConsensus (identical to the consensus, similar, other: the colours identityColour, similarColour, otherColour), colourByResidue (the chemical class of the residue) or shade (four of BPLW: black, brown, wheat, white by the score pair); boxes draws the boxes, boxColour fills the box background with boxUse. The result text is the first page (prettyplot1.dat), the other pages and the messages are in files / messages. The null graph device (none) draws nothing; Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with \"Can't open display\" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. Dividing by blocksPerline 0 (residuesPerLine 0) stops the original and is refused. VERIFICATION: standard output, error stream, exit status and written files equal to the installed prettyplot 6.6.0 on 800 recorded runs (every option, matrices, ranges, formats, bad values).")]
    public static EmbossProgramToolResult Prettyplot(
        [Description("The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF), or sequences as text; shorter sequences are padded with gaps.")] string sequences,
        [Description("The scoring matrix (-matrixfile): an EMBOSS matrix name (EBLOSUM62 default for protein, EDNAFULL default for nucleic acids, EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500, EDNAMAT, EDNASIMPLE, ENUC.4.4, Epprofile, ENUC.4.2) or the name of a matrix file given in files.")] string? matrix = null,
        [Description("Residues on each line (-residuesperline, default 50).")] int? residuesPerLine = null,
        [Description("Blocks of residues on each line (-blocksperline, 1 to residuesPerLine, default 1).")] int? blocksPerLine = null,
        [Description("Colour the residues by their consensus value (-ccolours, default true).")] bool? colourByConsensus = null,
        [Description("Colour of the residues identical to the consensus (-cidentity, default RED; BLACK RED YELLOW GREEN AQUAMARINE PINK WHEAT GREY BROWN BLUE BLUEVIOLET CYAN TURQUOISE MAGENTA SALMON WHITE).")] string? identityColour = null,
        [Description("Colour of the residues similar to the consensus (-csimilarity, default GREEN).")] string? similarColour = null,
        [Description("Colour of the other residues (-cother, default BLACK).")] string? otherColour = null,
        [Description("Colour the residues by their chemical class (-docolour, default false).")] bool? colourByResidue = null,
        [Description("Shading (-shade): exactly four of B P L W (black, wheat, brown, white; BPLW is the usual shading) or empty; any other value is refused.")] string? shade = null,
        [Description("The three thresholds identical, similar, related (-pair, default 1.5,1.0,0.5); the program checks the count and the minimum 0 only.")] string? pair = null,
        [Description("Only residues identical in this many sequences of the column count for the consensus (-identity, default 0).")] int? identity = null,
        [Description("Draw the boxes (-doboxes, default true).")] bool? boxes = null,
        [Description("Colour the background of the boxes (-boxcol, default false).")] bool? boxColour = null,
        [Description("Colour of the background of the boxes (-boxuse, default GREY).")] string? boxUse = null,
        [Description("Write the names of the sequences (-name, default true).")] bool? names = null,
        [Description("The margin of the names in characters (-maxnamelen, default 10).")] int? maxNameLength = null,
        [Description("Write the number of the last residue of each row (-number, default true).")] bool? numbers = null,
        [Description("Write the options used on the plot (-listoptions, default true).")] bool? listOptions = null,
        [Description("The plurality ratio of the consensus (-ratio, 0 to 1, default 0.5).")] float? ratio = null,
        [Description("Write the consensus (-consensus, default false).")] bool? consensus = null,
        [Description("Allow collisions in the consensus (-collision, default true).")] bool? collision = null,
        [Description("The collision check used when collisions are not allowed (-alternative): 0 normal, 1, 2 or 3.")] string? alternative = null,
        [Description("Portrait page (-portrait, default false).")] bool? portrait = null,
        [Description("The graph device (-graph): data (default; the files of the pages), none or a plplot device (ps, cps, hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek, tekt, xterm, x11; the Hershey font files plxtnd5.fnt and plstnd5.fnt must be among files).")] string? graph = null,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        [Description("Graph qualifiers as typed on the command line: -gtitle T -gsubtitle T -gdesc T -goutfile NAME -gdirectory DIR.")] string? graphQualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a matrix file, a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequences.dat"] = sequences;
        args.AddRange(["-sequences", SequenceSpec(null, sequences, "sequences.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        var inv = System.Globalization.CultureInfo.InvariantCulture;
        if (!string.IsNullOrEmpty(matrix))
            args.AddRange(["-matrixfile", matrix]);
        if (residuesPerLine.HasValue)
            args.AddRange(["-residuesperline", residuesPerLine.Value.ToString(inv)]);
        if (blocksPerLine.HasValue)
            args.AddRange(["-blocksperline", blocksPerLine.Value.ToString(inv)]);
        AddFlag(args, "ccolours", colourByConsensus);
        if (identityColour is not null)
            args.AddRange(["-cidentity", identityColour]);
        if (similarColour is not null)
            args.AddRange(["-csimilarity", similarColour]);
        if (otherColour is not null)
            args.AddRange(["-cother", otherColour]);
        AddFlag(args, "docolour", colourByResidue);
        if (shade is not null)
            args.AddRange(["-shade", shade]);
        if (pair is not null)
            args.AddRange(["-pair", pair]);
        if (identity.HasValue)
            args.AddRange(["-identity", identity.Value.ToString(inv)]);
        AddFlag(args, "doboxes", boxes);
        AddFlag(args, "boxcol", boxColour);
        if (boxUse is not null)
            args.AddRange(["-boxuse", boxUse]);
        AddFlag(args, "name", names);
        if (maxNameLength.HasValue)
            args.AddRange(["-maxnamelen", maxNameLength.Value.ToString(inv)]);
        AddFlag(args, "number", numbers);
        AddFlag(args, "listoptions", listOptions);
        if (ratio.HasValue)
            args.AddRange(["-ratio", Inv(ratio.Value)]);
        AddFlag(args, "consensus", consensus);
        AddFlag(args, "collision", collision);
        if (alternative is not null)
            args.AddRange(["-alternative", alternative]);
        AddFlag(args, "portrait", portrait);
        args.AddRange(["-graph", string.IsNullOrEmpty(graph) ? "data" : graph]);
        AddQualifierTokens(args, graphQualifiers);
        return RunEmbossMultiProgram("prettyplot", args, all, nameof(sequences), "prettyplot1.dat");
    }
}
