// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossSequenceFormats, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.EmbossSequenceFormats.Tools;

// B09 WP112j (F456): the programs that write sets of sequences with the feature output of the sequence output: seqretsetall, sizeseq, splitsource
public partial class EmbossSequenceFormatsTools
{
    [McpServerTool(Name = "seqretsetall", Title = "Genome — EMBOSS seqretsetall (read and write many sets of sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 seqretsetall: every set of the input (a file of several alignments: phylip, nexus ... or one set of all the sequences of the file; seqsetall) is written as a set to the sequence output (ajSeqoutWriteSet): a format that holds a set (msf, clustal, phylip, nexus ...) writes the members of every set together; with -feature the features of the members are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files. Equals the installed program on 320 runs (every input format of seqret, ranges, the output formats incl. the set formats, the feature output; byte for byte). B09 WP112j, F456.")]
    public static EmbossProgramToolResult Seqretsetall(
        [Description("The text of the sequence file (any input format of seqret), or a sequence as letters.")] string sequence,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes, -ufo1 / -fformat1 / -fopenfile1 (the feature input).")] string? qualifiers = null,
        [Description("The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret.")] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE.")] string? sequenceValue = null,
        [Description("Use the features of the sequences (-feature): they are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO).")] bool feature = false,
        [Description("The format of the feature file (-offormat; default gff): gff3 gff2 gff embl genbank swiss pir tagseq bed dasgff debug ...; an unknown name is written as gff3 with the library's messages.")] string? featureFormat = null,
        [Description("The name of the feature file (-ofname; default: the name of the sequence output and the feature format as typed).")] string? featureFile = null,
        [Description("The directory of the feature file (-ofdirectory).")] string? featureDirectory = null,
        [Description("The UFO of the feature output (-oufo): [format::]file.")] string? featureUfo = null)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequence));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequence;
        args.Add("-sequence");
        args.Add(SequenceSpec(sequenceValue, sequence, "sequence.dat"));
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (feature)
            args.Add("-feature");
        AddFeatureOutputTokens(args, featureFormat, featureFile, featureDirectory, featureUfo);
        return RunEmbossSequenceProgram("seqretsetall", args, all, outputFormat, nameof(sequence));
    }

    [McpServerTool(Name = "sizeseq", Title = "Genome — EMBOSS sizeseq (sort sequences by size)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 sizeseq: the sequences of the set are sorted by their length without gaps (the Shell sort of the library, ajSeqsetSortLen: sequences of equal length may change places as they do in the program) and written, the shortest first or, with descending, the longest first; with -feature the features of the sequences are written with them. Equals the installed program on 320 runs (every input format of seqret, ranges, the output formats, the feature output; byte for byte). B09 WP112j, F456.")]
    public static EmbossProgramToolResult Sizeseq(
        [Description("The text of the sequence file (any input format of seqret), or a sequence as letters.")] string sequences,
        [Description("Return the longest sequence first (-descending; by default the shortest is first).")] bool descending = false,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes, -ufo1 / -fformat1 / -fopenfile1 (the feature input).")] string? qualifiers = null,
        [Description("The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret.")] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The USA of the sequence input (-sequences) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE.")] string? sequencesValue = null,
        [Description("Use the features of the sequences (-feature): they are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO).")] bool feature = false,
        [Description("The format of the feature file (-offormat; default gff): gff3 gff2 gff embl genbank swiss pir tagseq bed dasgff debug ...; an unknown name is written as gff3 with the library's messages.")] string? featureFormat = null,
        [Description("The name of the feature file (-ofname; default: the name of the sequence output and the feature format as typed).")] string? featureFile = null,
        [Description("The directory of the feature file (-ofdirectory).")] string? featureDirectory = null,
        [Description("The UFO of the feature output (-oufo): [format::]file.")] string? featureUfo = null)
    {
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequences.dat"] = sequences;
        args.Add("-sequences");
        args.Add(SequenceSpec(sequencesValue, sequences, "sequences.dat"));
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (descending)
            args.Add("-descending");
        if (feature)
            args.Add("-feature");
        AddFeatureOutputTokens(args, featureFormat, featureFile, featureDirectory, featureUfo);
        return RunEmbossSequenceProgram("sizeseq", args, all, outputFormat, nameof(sequences));
    }

    [McpServerTool(Name = "splitsource", Title = "Genome — EMBOSS splitsource (split sequences into their source sequences)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 splitsource: every feature of the key source of every sequence gives a sequence of its own (the residues of the feature, named name_count_begin-end where count numbers the source features of the whole input and the positions are those of the original sequence; the description starts with the tags organism, strain and clone of the feature, as organism=\"...\" ). A sequence with no feature table (fasta ...) is refused as the program dies by a segmentation fault there; a source feature that starts before the sequence (-sbegin) makes the program run for ever and is refused; a source feature that ends behind the sequence copies the bytes of the heap behind it (undefined: zeros, stale bytes, or an invalid read) and is refused. With -feature the features that overlap a piece are moved to its start and cut to its length and written to the feature output. Equals the installed program on 320 runs (entries with source features in every format that has features, ranges, the output formats, the feature output; byte for byte). B09 WP112j, F456.")]
    public static EmbossProgramToolResult Splitsource(
        [Description("The text of the sequence file (an entry of a format that has features: embl, genbank, gff, ...), or a sequence as letters.")] string sequence,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes, -ufo1 / -fformat1 / -fopenfile1 (the feature input).")] string? qualifiers = null,
        [Description("The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret.")] string outputFormat = "fasta",
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null,
        [Description("The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE.")] string? sequenceValue = null,
        [Description("Retain the feature information (-feature): the features of the pieces are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO).")] bool feature = false,
        [Description("The format of the feature file (-offormat; default gff): gff3 gff2 gff embl genbank swiss pir tagseq bed dasgff debug ...; an unknown name is written as gff3 with the library's messages.")] string? featureFormat = null,
        [Description("The name of the feature file (-ofname; default: the name of the sequence output and the feature format as typed).")] string? featureFile = null,
        [Description("The directory of the feature file (-ofdirectory).")] string? featureDirectory = null,
        [Description("The UFO of the feature output (-oufo): [format::]file.")] string? featureUfo = null)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequence));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequence;
        args.Add("-sequence");
        args.Add(SequenceSpec(sequenceValue, sequence, "sequence.dat"));
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (feature)
            args.Add("-feature");
        AddFeatureOutputTokens(args, featureFormat, featureFile, featureDirectory, featureUfo);
        return RunEmbossSequenceProgram("splitsource", args, all, outputFormat, nameof(sequence));
    }
}
