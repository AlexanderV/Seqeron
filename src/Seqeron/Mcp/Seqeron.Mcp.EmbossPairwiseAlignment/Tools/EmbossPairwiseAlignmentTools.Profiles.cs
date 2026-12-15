// SPDX-License-Identifier: GPL-2.0-or-later
// This file is part of Seqeron.Mcp.EmbossPairwiseAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Analysis.Tools;
using static Seqeron.Mcp.Analysis.Tools.AnalysisTools;

namespace Seqeron.Mcp.EmbossPairwiseAlignment.Tools;

// B09 WP111 (F439): the profile programs of EMBOSS 6.6.0 prophecy, profit and prophet.
public partial class EmbossPairwiseAlignmentTools
{
    private static string Inv(float v) => v.ToString("R", System.Globalization.CultureInfo.InvariantCulture);

    [McpServerTool(Name = "prophecy", Title = "Alignment — EMBOSS prophecy (profile of a multiple alignment)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 prophecy: builds the profile (position-specific scoring matrix) of a multiple alignment for profit and prophet. type F (Frequency, the simple profile: the consensus and the threshold of the consensus), G (Gribskov: the scores of every column are the weighted sum of the matrix rows of the residues of the column; the matrix is datafile, default Epprofile) or H (Henikoff: the weights follow the residue diversity of the column; the matrix is datafile, default EBLOSUM62). name is the name of the profile, threshold the percent of the best score that profit and prophet report, open and extension the gap penalties stored in the profile (rounded to 8 decimals as the program does). The result text is the profile file (out.txt, default name of the program is the base name of the alignment file with the extension .prophecy). A matrix that cannot be read, a single sequence for the simple profile and the other errors of the program are reported as an error with the text of the program. VERIFICATION: standard output, error stream, exit status and written files equal to the installed prophecy 6.6.0 on 320 recorded runs (every input format of seqret, the three profile types, matrices, thresholds, gap penalties, hexadecimal and overflowing numbers, the messages of the library). B09 WP111, F439.")]
    public static EmbossProgramToolResult Prophecy(
        [Description("The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF), or sequences as text; the simple (F) profile needs at least two sequences.")] string sequences,
        [Description("The profile type (-type): F (Frequency, default), G (Gribskov) or H (Henikoff).")] string? profileType = null,
        [Description("The scoring matrix (-datafile): an EMBOSS data file name (Epprofile for type G, EBLOSUM62 otherwise; EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500 ...) or the name of a matrix file given in files.")] string? matrix = null,
        [Description("The name of the profile (-name, default mymatrix).")] string? name = null,
        [Description("The threshold of the profile in percent (-threshold, 1 to 100, default 75).")] int? threshold = null,
        [Description("The gap opening penalty stored in the profile (-open, default 3.0).")] float? gapOpen = null,
        [Description("The gap extension penalty stored in the profile (-extension, default 0.3).")] float? gapExtend = null,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a matrix file, a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequences.dat"] = sequences;
        args.AddRange(["-sequence", SequenceSpec(null, sequences, "sequences.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (!string.IsNullOrEmpty(profileType))
            args.AddRange(["-type", profileType]);
        if (!string.IsNullOrEmpty(matrix))
            args.AddRange(["-datafile", matrix]);
        if (!string.IsNullOrEmpty(name))
            args.AddRange(["-name", name]);
        if (threshold.HasValue)
            args.AddRange(["-threshold", threshold.Value.ToString(System.Globalization.CultureInfo.InvariantCulture)]);
        if (gapOpen.HasValue)
            args.AddRange(["-open", Inv(gapOpen.Value)]);
        if (gapExtend.HasValue)
            args.AddRange(["-extension", Inv(gapExtend.Value)]);
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram("prophecy", args, all, nameof(sequences), "out.txt");
    }

    [McpServerTool(Name = "profit", Title = "Alignment — EMBOSS profit (scan sequences with a simple profile or Gribskov / Henikoff matrix)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 profit: scans every sequence with a profile made by prophecy (a Frequency profile with its consensus and threshold, or a Gribskov or Henikoff position-specific matrix) and reports the best scoring window of every sequence: the score of the window as a percent of the best possible score (Max_score of the profile) and its position. The profile is infile (the text of the profile file as prophecy writes it, or a name given in files). The result text is the report (out.txt; the messages of the scan go to the error stream of the program and are returned in messages). A profile that the program cannot read (unknown type line, missing matrix, a header line out of order, too few matrix columns) is reported as an error with the text of the program; the runs where the program itself reads outside its arrays (a residue that is not a letter in the window of a simple profile, a sequence shorter than the profile with a zero best score) are refused. VERIFICATION: standard output, error stream, exit status and written files equal to the installed profit 6.6.0 on 320 recorded runs (profiles of the three types made by the installed prophecy and damaged in part of the runs, every input format of seqret, the messages of the library). B09 WP111, F439.")]
    public static EmbossProgramToolResult Profit(
        [Description("The text of the profile file (-infile) as prophecy writes it (the first line that is not empty and does not start with # or ! is the type: Simple, Gribskov or Henikoff).")] string profile,
        [Description("The text of the sequences to scan (-sequence: any input format of seqret), or a sequence as letters.")] string sequences,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(profile))
            throw new ArgumentException("The profile cannot be empty", nameof(profile));
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["profile.dat"] = profile;
        args.AddRange(["-infile", "profile.dat"]);
        all["sequences.dat"] = sequences;
        args.AddRange(["-sequence", SequenceSpec(null, sequences, "sequences.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram("profit", args, all, nameof(sequences), "out.txt");
    }

    [McpServerTool(Name = "prophet", Title = "Alignment — EMBOSS prophet (align sequences to a Gribskov or Henikoff profile)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 prophet: aligns every sequence to a Gribskov or Henikoff profile (made by prophecy) with the dynamic programming of the profile (gap opening and extension penalties gapOpen / gapExtend, default 1.0 each, 0 to 100) and writes the alignments of the consensus of the profile and the sequence in the alignment format alignFormat (every -aformat of EMBOSS, default simple). The profile is infile (the text of the profile file as prophecy writes it). The result text is the alignment (out.txt). The Frequency (Simple) profile is not accepted by the program. A profile that the program cannot read is reported as an error with the text of the program; the runs where the program reads outside its arrays (an empty profile, a consensus shorter than the profile length, a profile with no length) are refused. VERIFICATION: standard output, error stream, exit status and written files equal to the installed prophet 6.6.0 on 320 recorded runs (profiles of the types G and H made by the installed prophecy and damaged in part of the runs, every alignment format, every input format of seqret, the messages of the library). B09 WP111, F439.")]
    public static EmbossProgramToolResult Prophet(
        [Description("The text of the profile file (-infile) as prophecy writes it (type Gribskov or Henikoff).")] string profile,
        [Description("The text of the sequences to align (-sequence: any input format of seqret), or a sequence as letters.")] string sequences,
        [Description("The gap opening penalty (-gapopen, 0 to 100, default 1.0).")] float? gapOpen = null,
        [Description("The gap extension penalty (-gapextend, 0 to 100, default 1.0).")] float? gapExtend = null,
        [Description("The alignment format (-aformat, default simple): simple, pair, fasta, msf, clustal, mega, nexus, phylip, selex, treecon, markx0 ... markx10, match, multiple, score, srs, tcoffee, unknown, sam, ...")] string? alignFormat = null,
        [Description("The residues per line of the alignment (-awidth).")] int? alignWidth = null,
        [Description("Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal.")] string? alignQualifiers = null,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(profile))
            throw new ArgumentException("The profile cannot be empty", nameof(profile));
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["profile.dat"] = profile;
        args.AddRange(["-infile", "profile.dat"]);
        all["sequences.dat"] = sequences;
        args.AddRange(["-sequence", SequenceSpec(null, sequences, "sequences.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddQualifierTokens(args, qualifiers);
        if (gapOpen.HasValue)
            args.AddRange(["-gapopen", Inv(gapOpen.Value)]);
        if (gapExtend.HasValue)
            args.AddRange(["-gapextend", Inv(gapExtend.Value)]);
        if (!string.IsNullOrEmpty(alignFormat))
            args.AddRange(["-aformat", alignFormat]);
        if (alignWidth.HasValue)
            args.AddRange(["-awidth", alignWidth.Value.ToString(System.Globalization.CultureInfo.InvariantCulture)]);
        AddQualifierTokens(args, alignQualifiers);
        args.AddRange(["-outfile", "out.txt"]);
        return RunEmbossMultiProgram("prophet", args, all, nameof(sequences), "out.txt");
    }
}
