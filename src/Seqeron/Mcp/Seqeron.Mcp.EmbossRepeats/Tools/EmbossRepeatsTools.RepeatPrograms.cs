// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossRepeats, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.EmbossRepeats.Tools;

// B09 WP110c (F425 - F429): the EMBOSS programs palindrome, einverted, dottup, dotpath and polydot as they run from the command line (the graph programs write their picture as the data file of -graph data).
public partial class EmbossRepeatsTools
{
    private const string SequenceFormatDescription = "The input format (-sformat); default: the program finds the format.";
    private const string SequenceQualifiersDescription = "Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.";
    private const string PairQualifiersDescription = "Sequence input qualifiers with the number of the sequence (-sbegin1 -send1 -sreverse1 -slower1 ... for the first sequence, -sbegin2 ... for the second).";
    private const string GraphQualifiersDescription = "Graph qualifiers as typed on the command line: -gtitle T -gsubtitle T -gxtitle T -gytitle T -gdesc T -gdirectory DIR (the picture is written as the data file of -graph data; -goutfile NAME names it NAME1.dat).";
    private const string GraphDeviceDescription = "The graph device (-graph; -xygraph of dottup with stretch): data (default), none or a plplot device (ps, cps, hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek, tekt, xterm, x11; the Hershey font files plxtnd5.fnt and plstnd5.fnt must be among files).";
    private const string FilesDescription = "More files by name (file name -> text) that the program may read (a file named by a USA, @file).";

    [McpServerTool(Name = "palindrome", Title = "Repeats — EMBOSS palindrome (inverted repeats with a gap)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 palindrome: looks for inverted repeats (stems of at least minPalindromeLength pairs, a gap of at most gapLimit between the arms, mismatches allowed inside the stem) in every nucleotide sequence of the input, from every start position and every end position of the window, keeping the stems that are not a subset of one found before (overlap) or merging the stems that overlap on both arms (noOverlap); the stems are listed with the arms and the pairing bars unless longer than maxPalindromeLength. Returns the text of the report file out.txt (and any other file the program wrote). The ported program is refused (ArgumentException) with the message the program prints when it dies. VERIFICATION: standard output, error stream, exit status and files equal to the installed palindrome 6.6.0 on 360 recorded runs of every option (every input format of seqret, ranges, ambiguity codes, all four numeric options with clamped and refused values, overlap and nooverlap). The GenomicAnalyzer.FindPalindromes / RepeatFinder.FindInvertedRepeats parity is stated in B09 F425. B09 WP110c, F425.")]
    public static EmbossProgramToolResult Palindrome(
        [Description("The nucleotide sequence(s) as text (any input format of seqret, e.g. FASTA).")] string sequences,
        [Description("Minimum length of the palindrome stem (-minpallen, default 10; clamped to 1 .. half the sequence).")] int? minPalindromeLength = null,
        [Description("Maximum length of the palindrome stem (-maxpallen, default 100; clamped to minPalindromeLength .. half the sequence).")] int? maxPalindromeLength = null,
        [Description("Maximum gap between the arms (-gaplimit, default 100; clamped to 0 .. the sequence length).")] int? gapLimit = null,
        [Description("Number of mismatches allowed in the stem (-nummismatches, default 0).")] int? mismatches = null,
        [Description("Report the stems that overlap (-overlap, default true); false merges the stems that overlap on both arms (-nooverlap).")] bool overlap = true,
        [Description(SequenceFormatDescription)] string? sequenceFormat = null,
        [Description(SequenceQualifiersDescription)] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequences), sequences, "sequence.dat", sequenceFormat);
        AddQualifierTokens(args, qualifiers);
        AddInt(args, "-minpallen", minPalindromeLength);
        AddInt(args, "-maxpallen", maxPalindromeLength);
        AddInt(args, "-gaplimit", gapLimit);
        AddInt(args, "-nummismatches", mismatches);
        args.Add(overlap ? "-overlap" : "-nooverlap");
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossRepeatProgram("palindrome", args, all, nameof(sequences), "out.txt");
    }

    [McpServerTool(Name = "einverted", Title = "Repeats — EMBOSS einverted (inverted repeats by a dynamic-programming score)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 einverted: finds inverted repeats (the two arms of a hairpin, with a gap between them) in a nucleotide sequence by the score of a dynamic-programming matrix along the diagonal of the sequence and its reverse complement (match, mismatch, gap penalty gap, threshold): the hairpins of at least score threshold are listed with the two arms aligned; the sequence of the repeats is the second output (files out.seq). Returns the text of the report file out.txt and the other files the program wrote. The ported program is refused (ArgumentException) with the message the program prints when it dies, and on the inputs on which the installed program ends in a signal (a maxRepeat below 2, a threshold so large that its loop runs past the matrix, a matrix of more than 2^27 cells). VERIFICATION: standard output, error stream, exit status and files equal to the installed einverted 6.6.0 on 335 of 360 recorded runs (the other 25 end in a signal of the program or exceed the matrix limit: refused), every option. B09 WP110c, F426.")]
    public static EmbossProgramToolResult Einverted(
        [Description("The nucleotide sequence(s) as text (any input format of seqret, e.g. FASTA).")] string sequences,
        [Description("Gap penalty (-gap, default 12).")] int? gap = null,
        [Description("Minimum score threshold (-threshold, default 50).")] int? threshold = null,
        [Description("Match score (-match, default 3).")] int? match = null,
        [Description("Mismatch score (-mismatch, default -4).")] int? mismatch = null,
        [Description("Maximum separation between the start of the repeat and the end of the inverted repeat (-maxrepeat, default 2000).")] int? maxRepeat = null,
        [Description("The sequence output format (-osformat) of the repeats: fasta (default), embl, genbank, gcg, ... every format of seqret.")] string? outputFormat = null,
        [Description(SequenceFormatDescription)] string? sequenceFormat = null,
        [Description(SequenceQualifiersDescription)] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequences), sequences, "sequence.dat", sequenceFormat);
        AddQualifierTokens(args, qualifiers);
        AddInt(args, "-gap", gap);
        AddInt(args, "-threshold", threshold);
        AddInt(args, "-match", match);
        AddInt(args, "-mismatch", mismatch);
        AddInt(args, "-maxrepeat", maxRepeat);
        args.AddRange(["-outfile", "out.txt", "-outseq", "out.seq"]);
        if (!string.IsNullOrWhiteSpace(outputFormat) && !string.Equals(outputFormat, "fasta", StringComparison.OrdinalIgnoreCase))
            args.AddRange(["-osformat", outputFormat]);
        return RunEmbossRepeatProgram("einverted", args, all, nameof(sequences), "out.txt");
    }

    [McpServerTool(Name = "dottup", Title = "Repeats — EMBOSS dottup (word-match dot plot of two sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 dottup: the exact word matches of two sequences (wordSize residues or more) drawn as the diagonal lines of a dot plot, in a box with ticks and the names of the sequences (boxit); stretch draws them on the non-proportional axes of the XY graph instead. The picture is the data file of -graph data (the first line gives the title, the window, then one line per drawing call: Line, Rectangle, Text1 / Text2 / Text3 / Textline with their coordinates, colour and size); the text of the tool result is that file dottup1.dat. The graph parameter names the device (data by default; -xygraph with stretch). Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with \"Can't open display\" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. The ported program is refused (ArgumentException) with the message the program prints when it dies. VERIFICATION: standard output, error stream, exit status and the data file equal to the installed dottup 6.6.0 on 340 recorded runs (195 with exit status 0, 145 refused by the program itself) of every option: word sizes, -stretch, -boxit, sequence ranges and reversal, the graph qualifiers, nucleotide and protein inputs of every format of seqret, sequences up to 10 times longer than the other (B09 F427). B09 WP110c, F427.")]
    public static EmbossProgramToolResult Dottup(
        [Description("The first sequence (-asequence, the vertical axis) as text (any input format of seqret).")] string sequenceA,
        [Description("The second sequence (-bsequence, the horizontal axis) as text; of the type of the first one.")] string sequenceB,
        [Description("Word size (-wordsize, default 10, at least 2).")] int? wordSize = null,
        [Description("Use non-proportional axes (-stretch, default false): the XY graph is drawn instead of the dot plot.")] bool stretch = false,
        [Description("Draw a box around the dot plot (-boxit, default true).")] bool boxit = true,
        [Description("The input format of the first sequence (-sformat1); default: the program finds the format.")] string? formatA = null,
        [Description("The input format of the second sequence (-sformat2).")] string? formatB = null,
        [Description(PairQualifiersDescription)] string? qualifiers = null,
        [Description(GraphQualifiersDescription)] string? graphQualifiers = null,
        [Description(GraphDeviceDescription)] string? graph = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequenceA), sequenceA, "asequence.dat", null);
        SetInput(args, all, nameof(sequenceB), sequenceB, "bsequence.dat", null);
        if (!string.IsNullOrWhiteSpace(formatA))
            args.AddRange(["-sformat1", formatA]);
        if (!string.IsNullOrWhiteSpace(formatB))
            args.AddRange(["-sformat2", formatB]);
        AddQualifierTokens(args, qualifiers);
        AddInt(args, "-wordsize", wordSize);
        if (stretch)
            args.Add("-stretch");
        args.Add(boxit ? "-boxit" : "-noboxit");
        args.AddRange([stretch ? "-xygraph" : "-graph", string.IsNullOrWhiteSpace(graph) ? "data" : graph]);
        AddQualifierTokens(args, graphQualifiers);
        return RunEmbossRepeatProgram("dottup", args, all, nameof(sequenceA), GraphDataFile);
    }

    [McpServerTool(Name = "dotpath", Title = "Repeats — EMBOSS dotpath (non-overlapping word-match dot plot of two sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 dotpath: the exact word matches of two sequences (wordSize residues or more) reduced to the minimal set of non-overlapping matches (the longest match first, the parts of the others that lie in its dead zone cut away) and drawn as the lines of a dot plot, with the whole set in red first when overlaps is true; a box with ticks and the names of the sequences unless boxit is false. The picture is the data file of -graph data; the text of the tool result is that file dotpath1.dat. The graph parameter names the device (data by default). Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with \"Can't open display\" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. The ported program is refused (ArgumentException) with the message the program prints when it dies, and on the 20 recorded inputs on which the installed program ends in a segmentation fault (a first sequence shorter than the word size: the program reduces a list it never built). VERIFICATION: standard output, error stream, exit status and the data file equal to the installed dotpath 6.6.0 on 340 recorded runs (198 with exit status 0, 122 refused by the program itself, 20 refused for the signal) of every option (B09 F428). B09 WP110c, F428.")]
    public static EmbossProgramToolResult Dotpath(
        [Description("The first sequence (-asequence, the horizontal axis) as text (any input format of seqret).")] string sequenceA,
        [Description("The second sequence (-bsequence, the vertical axis) as text; of the type of the first one.")] string sequenceB,
        [Description("Word size (-wordsize, default 4, at least 2).")] int? wordSize = null,
        [Description("Display the overlapping matches (-overlaps, default false) in red as well as the minimal set.")] bool overlaps = false,
        [Description("Draw a box around the dot plot (-boxit, default true).")] bool boxit = true,
        [Description("The input format of the first sequence (-sformat1); default: the program finds the format.")] string? formatA = null,
        [Description("The input format of the second sequence (-sformat2).")] string? formatB = null,
        [Description(PairQualifiersDescription)] string? qualifiers = null,
        [Description(GraphQualifiersDescription)] string? graphQualifiers = null,
        [Description(GraphDeviceDescription)] string? graph = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequenceA), sequenceA, "asequence.dat", null);
        SetInput(args, all, nameof(sequenceB), sequenceB, "bsequence.dat", null);
        if (!string.IsNullOrWhiteSpace(formatA))
            args.AddRange(["-sformat1", formatA]);
        if (!string.IsNullOrWhiteSpace(formatB))
            args.AddRange(["-sformat2", formatB]);
        AddQualifierTokens(args, qualifiers);
        AddInt(args, "-wordsize", wordSize);
        if (overlaps)
            args.Add("-overlaps");
        args.Add(boxit ? "-boxit" : "-noboxit");
        args.AddRange(["-graph", string.IsNullOrWhiteSpace(graph) ? "data" : graph]);
        AddQualifierTokens(args, graphQualifiers);
        return RunEmbossRepeatProgram("dotpath", args, all, nameof(sequenceA), GraphDataFile);
    }

    [McpServerTool(Name = "polydot", Title = "Repeats — EMBOSS polydot (all-against-all dot plots of a sequence set)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 polydot: the dot plots of every sequence of a set against every sequence (itself included) in one picture, each plot of the exact word matches of wordSize residues or more in a box (boxit), gap residues apart, with the names of the sequences and the table of the number of lines and points of every sequence; dumpFeatures also writes the matches of every pair as the feature tables of the two sequences (the file features.gff, or in the featureFormat). The picture is the data file of -graph data; the text of the tool result is that file polydot1.dat. The graph parameter names the device (data by default). Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with \"Can't open display\" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. The ported program is refused (ArgumentException) with the message the program prints when it dies. VERIFICATION: standard output, error stream, exit status and files equal to the installed polydot 6.6.0 on 340 recorded runs (200 with exit status 0, 140 refused by the program itself) of every option: sets of 1 - 6 nucleotide or protein sequences, word sizes, gap, -boxit, -dumpfeat with every feature output format and file name form, graph qualifiers (B09 F429). B09 WP110c, F429.")]
    public static EmbossProgramToolResult Polydot(
        [Description("The sequences of the set as text (any input format of seqret, e.g. FASTA); at least one.")] string sequences,
        [Description("Word size (-wordsize, default 6, at least 2).")] int? wordSize = null,
        [Description("Gap in residues between the dot plots (-gap, default 10).")] int? gap = null,
        [Description("Draw a box around each dot plot (-boxit, default true).")] bool boxit = true,
        [Description("Dump all the matches as feature files (-dumpfeat, default false) into features.gff (or the format of featureFormat).")] bool dumpFeatures = false,
        [Description("The feature output format (-offormat) of dumpFeatures: gff (default), gff3, embl, genbank, swiss, pir, ...")] string? featureFormat = null,
        [Description(SequenceFormatDescription)] string? sequenceFormat = null,
        [Description(SequenceQualifiersDescription)] string? qualifiers = null,
        [Description(GraphQualifiersDescription)] string? graphQualifiers = null,
        [Description(GraphDeviceDescription)] string? graph = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequences), sequences, "sequences.dat", sequenceFormat);
        AddQualifierTokens(args, qualifiers);
        AddInt(args, "-wordsize", wordSize);
        AddInt(args, "-gap", gap);
        args.Add(boxit ? "-boxit" : "-noboxit");
        if (dumpFeatures)
        {
            args.AddRange(["-dumpfeat", "-outfeat", "features.out"]);
            if (!string.IsNullOrWhiteSpace(featureFormat))
                args.AddRange(["-offormat", featureFormat]);
        }

        args.AddRange(["-graph", string.IsNullOrWhiteSpace(graph) ? "data" : graph]);
        AddQualifierTokens(args, graphQualifiers);
        return RunEmbossRepeatProgram("polydot", args, all, nameof(sequences), GraphDataFile);
    }
}
