// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossMotifs, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Globalization;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossMotifs.Tools;

public partial class EmbossMotifsTools
{
    [McpServerTool(Name = "vectorstrip", Title = "Nucleic — EMBOSS vectorstrip (cloning vector sequences removed from the ends)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 vectorstrip: the cloning vectors removed from the ends of nucleotide sequences. Every sequence is searched for the 5' and the 3' sequence of every vector (the lines 'name five three' of the vectors text, or the one vector of alinker and blinker) with the pattern library (the notations of fuzznuc: IUPAC codes, [..], {..}, ?, (n,m), < and >); the mismatches allowed are mismatch percent of the length of the vector sequence, with bestHits the smallest number that gives a hit. The report out.txt lists the matches and the parts of the sequence that are kept, those are the sequences name_from_N_to_M of the file vs.out (sequence format outputFormat; allSequences: the sequences without a match too). Equals the installed program on 420 runs (vectors files with comments, lines that end in .., blanks and tabs, patterns of every type of the library, the options and the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F443.")]
    public static EmbossProgramToolResult Vectorstrip(
        [Description("The text of the sequence file (any input format of seqret), or a sequence as letters.")] string sequence,
        [Description("The text of the vectors file: one vector per line, name and the 5' and the 3' sequence separated by blanks or tabs (lines that start with # or end in .. are comments). Without it the vector is alinker and blinker.")] string? vectors = null,
        [Description("The 5' sequence of the vector when there is no vectors text (-alinker).")] string? alinker = null,
        [Description("The 3' sequence of the vector when there is no vectors text (-blinker).")] string? blinker = null,
        [Description("The maximum percent of mismatches (-mismatch, default 10).")] int? mismatch = null,
        [Description("Show only the best hits, the ones with the fewest mismatches (-besthits, default true).")] bool bestHits = true,
        [Description("Write the sequences without a match to the output too (-allsequences).")] bool allSequences = false,
        [Description("The sequence output format (-osformat, default fasta).")] string? outputFormat = null,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA).")] IReadOnlyDictionary<string, string>? files = null)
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
        if (!string.IsNullOrEmpty(vectors))
        {
            all["vectors.txt"] = vectors;
            args.AddRange(["-vectorsfile", "vectors.txt"]);
        }
        else
        {
            args.Add("-noreadfile");
            if (!string.IsNullOrEmpty(alinker))
                args.AddRange(["-alinker", alinker]);
            if (!string.IsNullOrEmpty(blinker))
                args.AddRange(["-blinker", blinker]);
        }

        if (mismatch.HasValue)
            args.AddRange(["-mismatch", mismatch.Value.ToString(CultureInfo.InvariantCulture)]);
        if (!bestHits)
            args.Add("-nobesthits");
        if (allSequences)
            args.Add("-allsequences");
        if (!string.IsNullOrWhiteSpace(outputFormat))
            args.AddRange(["-osformat", outputFormat]);
        args.AddRange(["-outfile", "out.txt", "-outseq", "vs.out"]);
        return RunEmbossMultiProgram("vectorstrip", args, all, nameof(sequence), "out.txt");
    }

    [McpServerTool(Name = "tfscan", Title = "Nucleic — EMBOSS tfscan (transcription factor binding sites)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 tfscan: the binding sites of transcription factors in nucleotide sequences. The data file transfac (the text of the parameter transfac: one factor per line, 'name pattern accession factor description') holds the patterns (the notations of fuzznuc: IUPAC codes, [..], {..}, ?, (n,m), < and >; mismatch mismatches allowed); the hits of at least minLength residues are the features of the report out.txt (default format seqtable: start, end, accession, factor, sequence; every report format of EMBOSS, the report qualifiers of reportQualifiers). Equals the installed program on 420 runs (data files with comments, blanks, tabs and damaged lines, patterns of every type of the library, ranges, the report options and the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F444.")]
    public static EmbossProgramToolResult Tfscan(
        [Description("The text of the nucleotide sequence file (any input format of seqret), or a sequence as letters.")] string sequence,
        [Description("The text of the data file of the transcription factors: a line 'name pattern accession factor description' for every factor (lines that start with # or ! are comments).")] string transfac,
        [Description("The report format (-rformat, default seqtable): simple, embl, genbank, gff, gff3, pir, swiss, dasgff, debug, listfile, dbmotif, diffseq, draw, restrict, excel, feattable, motif, nametable, regions, seqtable, srs, summary, table, tagseq.")] string? reportFormat = null,
        [Description("Report qualifiers as typed on the command line: -raccshow -rdesshow -rusashow -norscoreshow -norstrandshow -rmaxall N -rmaxseq N (-rformat is the parameter reportFormat).")] string? reportQualifiers = null,
        [Description("The number of mismatches allowed in a site (-mismatch, default 0).")] int? mismatch = null,
        [Description("Report the sites of at least this length (-minlength, default 1).")] int? minLength = null,
        [Description("The input format (-sformat1); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequence))
            throw new ArgumentException("The sequence cannot be empty", nameof(sequence));
        if (string.IsNullOrWhiteSpace(transfac))
            throw new ArgumentException("The data file of the transcription factors cannot be empty", nameof(transfac));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequence.dat"] = sequence;
        all["transfac.dat"] = transfac;
        args.AddRange(["-sequence", SequenceSpec(null, sequence, "sequence.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat1", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        args.AddRange(["-menu", "C", "-custom", "transfac.dat"]);
        if (mismatch.HasValue)
            args.AddRange(["-mismatch", mismatch.Value.ToString(CultureInfo.InvariantCulture)]);
        if (minLength.HasValue)
            args.AddRange(["-minlength", minLength.Value.ToString(CultureInfo.InvariantCulture)]);
        if (!string.IsNullOrEmpty(reportFormat))
            args.AddRange(["-rformat", reportFormat]);
        AddQualifierTokens(args, reportQualifiers);
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram("tfscan", args, all, nameof(sequence), "out.txt");
    }
}
