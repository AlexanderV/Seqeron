// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Globalization;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

// B09 WP109 (F409 - F414): the EMBOSS programs that read and write alignments: aligncopy, aligncopypair, infoalign, cons, tranalign.
public partial class EmbossPairwiseAlignmentTools
{
    private const string AlignmentTextDescription = "The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF, Phylip, Stockholm), or sequences as text; the sequences of a set are padded with gaps to the longest one.";
    private const string SetFormatDescription = "The input format (-sformat); default: the program finds the format.";
    private const string SetQualifiersDescription = "Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.";
    private const string FilesDescription = "More files by name (file name -> text) that the program may read (a matrix file, a file named by a USA, @file).";
    private const string OutputFormatDescription = "The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret.";

    private static void SetInput(List<string> args, Dictionary<string, string> all, string parameter, string text, string file, string? format, string? qualifiers)
    {
        if (string.IsNullOrWhiteSpace(text))
            throw new ArgumentException("The sequences cannot be empty", parameter);
        all[file] = text;
        args.AddRange(["-" + Path.GetFileNameWithoutExtension(file), text.TrimStart().StartsWith("asis::", StringComparison.OrdinalIgnoreCase) ? text.Trim() : file]);
        if (!string.IsNullOrWhiteSpace(format))
            args.AddRange(["-sformat", format]);
        AddQualifierTokens(args, qualifiers);
    }

    private static void AddInt(List<string> args, string option, int? value)
    {
        if (value.HasValue)
            args.AddRange([option, value.Value.ToString(CultureInfo.InvariantCulture)]);
    }

    private static void AddDouble(List<string> args, string option, double? value)
    {
        if (value.HasValue)
            args.AddRange([option, value.Value.ToString("R", CultureInfo.InvariantCulture)]);
    }

    private static EmbossProgramToolResult RunEmbossAlignOutput(string program, List<string> args, Dictionary<string, string> all, string parameter, string? alignFormat, int? alignWidth, string? alignQualifiers)
    {
        if (!string.IsNullOrEmpty(alignFormat))
            args.AddRange(["-aformat", alignFormat]);
        AddInt(args, "-awidth", alignWidth);
        AddQualifierTokens(args, alignQualifiers);
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram(program, args, all, parameter, "out.txt");
    }

    private static EmbossProgramToolResult RunEmbossSeqoutPairwiseProgram(string program, List<string> args, Dictionary<string, string> all, string parameter, string outputFormat)
    {
        args.AddRange(["-outseq", "stdout"]);
        if (!string.IsNullOrWhiteSpace(outputFormat) && !string.Equals(outputFormat, "fasta", StringComparison.OrdinalIgnoreCase))
            args.AddRange(["-osformat", outputFormat]);
        return RunEmbossMultiProgram(program, args, all, parameter, "stdout");
    }

    [McpServerTool(Name = "aligncopy", Title = "Alignment — EMBOSS aligncopy (read an alignment and write it in another alignment format)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 aligncopy: reads a set of aligned sequences (any input format of seqret) and writes it as one alignment in the alignment format alignFormat (every -aformat of EMBOSS, default simple; the program copies the sequences with their ranges: -sbegin / -send cut the residues out of every row and the alignment keeps the names, the optional name and comment are put in the header of the alignment). The sequence set is padded with gaps to the longest sequence. Returns the text of the output file out.txt (and any other file the program wrote). The ported program is refused (ArgumentException) with the message the program prints when it dies; the inputs on which the installed program ends in a signal after reading them (a set that its reader cannot read) are refused too. VERIFICATION: standard output, error stream, exit status and written files equal to the installed aligncopy 6.6.0 on 298 of 300 recorded runs (the other 2 end in a signal of the program: refused), every input format of seqret, ranges, all alignment formats. B09 WP109, F409.")]
    public static EmbossProgramToolResult Aligncopy(
        [Description(AlignmentTextDescription)] string sequences,
        [Description("The name of the alignment (-name), put in the header.")] string? name = null,
        [Description("A comment (-comment), put in the header.")] string? comment = null,
        [Description("The alignment format (-aformat, default simple): simple, pair, fasta, msf, clustal, mega, nexus, phylip, selex, treecon, markx0 ... markx10, match, multiple, score, srs, tcoffee, unknown, sam, ...")] string? alignFormat = null,
        [Description("The residues per line of the alignment (-awidth).")] int? alignWidth = null,
        [Description("Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal -aname NAME -aextension EXT -adirectory DIR.")] string? alignQualifiers = null,
        [Description(SetFormatDescription)] string? sequenceFormat = null,
        [Description(SetQualifiersDescription)] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
        => AlignCopyTool("aligncopy", sequences, name, comment, alignFormat, alignWidth, alignQualifiers, sequenceFormat, qualifiers, cancellationToken, files);

    [McpServerTool(Name = "aligncopypair", Title = "Alignment — EMBOSS aligncopypair (read an alignment of two sequences and write it as a pairwise alignment)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 aligncopypair: like aligncopy for an alignment of exactly two sequences, written as a PAIRWISE alignment in the format alignFormat (default simple; the range of each sequence is cut out of its row, the length of the alignment is that of the shorter of the two sequences before the cut). A set of other than two sequences is refused with the message of the program. Returns the text of out.txt. VERIFICATION: standard output, error stream, exit status and written files equal to the installed aligncopypair 6.6.0 on 290 of 300 recorded runs (the other 10 end in a signal of the program: refused), every input format of seqret, ranges, all alignment formats. B09 WP109, F409.")]
    public static EmbossProgramToolResult Aligncopypair(
        [Description(AlignmentTextDescription)] string sequences,
        [Description("The name of the alignment (-name), put in the header.")] string? name = null,
        [Description("A comment (-comment), put in the header.")] string? comment = null,
        [Description("The alignment format (-aformat, default simple): simple, pair, fasta, msf, clustal, mega, nexus, phylip, selex, treecon, markx0 ... markx10, match, multiple, score, srs, tcoffee, unknown, sam, ...")] string? alignFormat = null,
        [Description("The residues per line of the alignment (-awidth).")] int? alignWidth = null,
        [Description("Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal -aname NAME -aextension EXT -adirectory DIR.")] string? alignQualifiers = null,
        [Description(SetFormatDescription)] string? sequenceFormat = null,
        [Description(SetQualifiersDescription)] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
        => AlignCopyTool("aligncopypair", sequences, name, comment, alignFormat, alignWidth, alignQualifiers, sequenceFormat, qualifiers, cancellationToken, files);

    private static EmbossProgramToolResult AlignCopyTool(string program, string sequences, string? name, string? comment, string? alignFormat, int? alignWidth, string? alignQualifiers, string? sequenceFormat, string? qualifiers, CancellationToken cancellationToken, IReadOnlyDictionary<string, string>? files)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequences), sequences, "sequences.dat", sequenceFormat, qualifiers);
        if (!string.IsNullOrEmpty(name))
            args.AddRange(["-name", name]);
        if (!string.IsNullOrEmpty(comment))
            args.AddRange(["-comment", comment]);
        return RunEmbossAlignOutput(program, args, all, nameof(sequences), alignFormat, alignWidth, alignQualifiers);
    }

    [McpServerTool(Name = "infoalign", Title = "Alignment — EMBOSS infoalign (information on each sequence of a multiple alignment)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 infoalign: one line for each sequence of an alignment with its USA, name, sequence length, alignment length, number of gap positions and of gaps, the number of residues identical to, similar to and different from the reference sequence (refseq: 0 = the consensus of the alignment built with plurality / identity and the matrix, or the number or the name of a sequence), the percentage of change and the weight of the sequence, and the description; only = true prints only the columns that are named, html writes an HTML table. A heading line is printed unless heading is false. Returns the text of out.txt. VERIFICATION: standard output, error stream, exit status and written files equal to the installed infoalign 6.6.0 on 298 of 300 recorded runs (2 end in a signal of the program: refused), every input format of seqret, all column switches, matrices. B09 WP109, F411.")]
    public static EmbossProgramToolResult Infoalign(
        [Description(AlignmentTextDescription)] string sequences,
        [Description("The reference sequence (-refseq): 0 (the consensus, default), the number of a sequence in the set or its name.")] string? refSeq = null,
        [Description("The scoring matrix (-matrix): an EMBOSS matrix name (EBLOSUM62 default for protein, EDNAFULL for nucleic acids) or the name of a matrix file given in files.")] string? matrix = null,
        [Description("Write an HTML table (-html).")] bool? html = null,
        [Description("The plurality of the consensus (-plurality; default half of the total weight).")] double? plurality = null,
        [Description("The identity needed for a consensus residue (-identity).")] double? identity = null,
        [Description("Only the columns that are switched on explicitly (-only).")] bool? only = null,
        [Description("The heading line (-heading).")] bool? heading = null,
        [Description("The USA of the sequence (-usa).")] bool? usa = null,
        [Description("The name of the sequence (-name).")] bool? name = null,
        [Description("The length of the sequence (-seqlength).")] bool? seqLength = null,
        [Description("The length of the alignment (-alignlength).")] bool? alignLength = null,
        [Description("The number of gap positions (-gaps).")] bool? gaps = null,
        [Description("The number of gaps (-gapcount).")] bool? gapCount = null,
        [Description("The number of identical residues (-idcount).")] bool? idCount = null,
        [Description("The number of similar residues (-simcount).")] bool? simCount = null,
        [Description("The number of different residues (-diffcount).")] bool? diffCount = null,
        [Description("The percentage of change (-change).")] bool? change = null,
        [Description("The weight of the sequence (-weight).")] bool? weight = null,
        [Description("The description of the sequence (-description).")] bool? description = null,
        [Description(SetFormatDescription)] string? sequenceFormat = null,
        [Description(SetQualifiersDescription)] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequences), sequences, "sequence.dat", sequenceFormat, qualifiers);
        if (!string.IsNullOrEmpty(refSeq))
            args.AddRange(["-refseq", refSeq]);
        if (!string.IsNullOrEmpty(matrix))
            args.AddRange(["-matrix", matrix]);
        AddDouble(args, "-plurality", plurality);
        AddDouble(args, "-identity", identity);
        foreach (var (option, value) in new (string, bool?)[] { ("html", html), ("only", only), ("heading", heading), ("usa", usa), ("name", name), ("seqlength", seqLength), ("alignlength", alignLength), ("gaps", gaps), ("gapcount", gapCount), ("idcount", idCount), ("simcount", simCount), ("diffcount", diffCount), ("change", change), ("weight", weight), ("description", description) })
        {
            if (value.HasValue)
                args.Add(value.Value ? "-" + option : "-no" + option);
        }

        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram("infoalign", args, all, nameof(sequences), "out.txt");
    }

    [McpServerTool(Name = "cons", Title = "Alignment — EMBOSS cons (consensus sequence of a multiple alignment)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 cons (installed as em_cons): the consensus sequence of a multiple alignment: for every column the residue whose score (matrix datafile: EBLOSUM62 for protein, EDNAFULL for nucleic acids, weighted by the sequence weights) is at least plurality (default half the total weight); a column below it gets N / X (the consensus is written in lower case where the column holds less than setcase of the weight, upper case otherwise; identity requires that many identical residues for an upper-case letter). The result is the sequence with the name name (default 'consensus') in the output format outputFormat. Returns the text of the sequence output. VERIFICATION: standard output, error stream, exit status and written files equal to the installed program on 295 of 300 recorded runs (5 end in a signal of the program: refused), every input format of seqret, matrices, plurality, identity and setcase values. B09 WP109, F412.")]
    public static EmbossProgramToolResult Cons(
        [Description(AlignmentTextDescription)] string sequences,
        [Description("The scoring matrix (-datafile): an EMBOSS matrix name (EBLOSUM62 default for protein, EDNAFULL for nucleic acids) or the name of a matrix file given in files.")] string? matrix = null,
        [Description("The plurality, the score a residue needs for the consensus (-plurality; default half of the total weight).")] double? plurality = null,
        [Description("The number of identical residues needed for an upper-case letter (-identity, default 0).")] int? identity = null,
        [Description("The weight below which the consensus is in lower case (-setcase; default half of the total weight).")] double? setcase = null,
        [Description("The name of the consensus sequence (-name).")] string? name = null,
        [Description(SetFormatDescription)] string? sequenceFormat = null,
        [Description(SetQualifiersDescription)] string? qualifiers = null,
        [Description(OutputFormatDescription)] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        SetInput(args, all, nameof(sequences), sequences, "sequence.dat", sequenceFormat, qualifiers);
        if (!string.IsNullOrEmpty(matrix))
            args.AddRange(["-datafile", matrix]);
        AddDouble(args, "-plurality", plurality);
        AddInt(args, "-identity", identity);
        AddDouble(args, "-setcase", setcase);
        if (!string.IsNullOrEmpty(name))
            args.AddRange(["-name", name]);
        return RunEmbossSeqoutPairwiseProgram("cons", args, all, nameof(sequences), outputFormat);
    }

    [McpServerTool(Name = "tranalign", Title = "Alignment — EMBOSS tranalign (back-translate an aligned protein set onto its nucleotide sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 tranalign: the nucleotide sequences (nucleotides, any number of sequences) are translated in the frames that contain the guide protein of the aligned protein set (proteins; the n-th protein is the guide of the n-th nucleotide sequence; a protein that is not found in a frame of its nucleotide sequence, a leading M excepted, is an error) and the gaps of the protein alignment are put into the nucleotide sequences codon by codon (genetic code table: 0 standard, 1 ... 33 as in transeq). The result is the aligned nucleotide set in outputFormat. More nucleotide sequences than guide proteins end in a segmentation fault of the program (refused). Returns the text of the sequence output. VERIFICATION: standard output, error stream, exit status and written files equal to the installed tranalign 6.6.0 on the recorded runs (see B09 WP109, F414), every input format of seqret, all genetic codes. B09 WP109, F414.")]
    public static EmbossProgramToolResult Tranalign(
        [Description("The nucleotide sequences (-asequence; any input format of seqret), or as letters.")] string nucleotides,
        [Description("The aligned protein sequences (-bsequence; any input format of seqret), the guide proteins of the nucleotide sequences.")] string proteins,
        [Description("The genetic code (-table): 0 (standard), 1 (standard, alternative initiation), 2 ... 33 as in transeq.")] string? table = null,
        [Description("The input format of the nucleotide sequences (-sformat1); default: the program finds the format.")] string? nucleotideFormat = null,
        [Description("The input format of the proteins (-sformat2); default: the program finds the format.")] string? proteinFormat = null,
        [Description("Sequence input qualifiers of the nucleotide sequences as typed on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1, -sid1 name ...")] string? nucleotideQualifiers = null,
        [Description("Sequence input qualifiers of the proteins as typed on the command line: -sbegin2 -send2 -sreverse2, -slower2 -supper2, -sid2 name ...")] string? proteinQualifiers = null,
        [Description(OutputFormatDescription)] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description(FilesDescription)] IReadOnlyDictionary<string, string>? files = null)
    {
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        if (string.IsNullOrWhiteSpace(nucleotides))
            throw new ArgumentException("The sequences cannot be empty", nameof(nucleotides));
        all["asequence.dat"] = nucleotides;
        args.AddRange(["-asequence", nucleotides.TrimStart().StartsWith("asis::", StringComparison.OrdinalIgnoreCase) ? nucleotides.Trim() : "asequence.dat"]);
        if (!string.IsNullOrWhiteSpace(nucleotideFormat))
            args.AddRange(["-sformat1", nucleotideFormat]);
        AddQualifierTokens(args, nucleotideQualifiers);
        if (string.IsNullOrWhiteSpace(proteins))
            throw new ArgumentException("The sequences cannot be empty", nameof(proteins));
        all["bsequence.dat"] = proteins;
        args.AddRange(["-bsequence", proteins.TrimStart().StartsWith("asis::", StringComparison.OrdinalIgnoreCase) ? proteins.Trim() : "bsequence.dat"]);
        if (!string.IsNullOrWhiteSpace(proteinFormat))
            args.AddRange(["-sformat2", proteinFormat]);
        AddQualifierTokens(args, proteinQualifiers);
        if (!string.IsNullOrEmpty(table))
            args.AddRange(["-table", table]);
        return RunEmbossSeqoutPairwiseProgram("tranalign", args, all, nameof(nucleotides), outputFormat);
    }
}
