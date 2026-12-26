// SPDX-License-Identifier: GPL-3.0-or-later
// This file is part of Seqeron.Mcp.MultipleAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using System.Globalization;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Emboss.ProgressiveAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;
using Seqeron.Mcp.EmbossSequenceFormats.Tools;

namespace Seqeron.Mcp.MultipleAlignment.Tools;

public partial class MultipleAlignmentTools
{
    [McpServerTool(Name = "emma", Title = "Multiple alignment — EMBOSS emma (ClustalW 2.1 progressive alignment through EMBOSS)", ReadOnly = true)]
    [Description("EMBOSS 6.6.0 emma: the progressive multiple alignment of ClustalW 2.1 run through the EMBOSS interface. The sequences are written to a temporary FASTA file named by the process id (08d plus A), clustalw is run on it with the options of emma (guide tree in the file ...C, alignment as GCG MSF in ...B), the MSF alignment is read back and written in the format of the output (outputFormat, default the program's own: the extension aln of -outseq), the dendrogram is copied to dendoutfile (out.dnd), and the temporary files are removed (the alignment file stays when it cannot be read back). The standard output holds the whole transcript of ClustalW (Sequence format is Pearson, Sequence 1: name length, Start of Pairwise alignments, Aligning..., Sequences (i:j) Aligned. Score: n, Guide tree file created: [...], Start of Multiple Alignment, Aligning..., Group n: Sequences: n Score:n, Alignment Score n, CLUSTAL-Alignment file created [...]) followed by the alignment when the output is the standard output. Options: onlyDendrogram (-onlydend: only the guide tree), dendrogram = the text of a dendrogram to reuse (-dendreuse -dendfile; names as in the sequences), slowAlign (-slowalign, default true: full dynamic programming for the pairwise alignments; false = fast approximation with ktup, gapw, topdiags, window, noPercent), pairwise matrices pwMatrix (blosum, pam, gonnet, id, own with pairwiseDataFile text) and pwDnaMatrix (iub, clustalw, own), the multiple alignment matrices matrix (blosum, pam, gonnet, id, own with matrixFile text) and dnaMatrix (iub, clustalw, own), gap penalties pwGapOpen / pwGapExtend (pairwise) and gapOpen / gapExtend, endGaps, gapDist, noRGap, hgapRes, noHGap, maxDiv; values outside the minimum and maximum of the program are changed with the program's warning (in messages); the defaults ktup 1 / 2, gapw 3 / 5, topdiags 5 / 4, window 5 / 4 depend on the first sequence being protein or nucleotide. Fewer than two sequences end with the message of the program (error). Returns the alignment, the dendrogram, the standard output, the messages and the other files. VERIFICATION: standard output, error stream, exit status and every written file equal to the installed emma 6.6.0 (with clustalw 2.1) on 330 recorded runs (each run twice; 140 protein, 114 nucleotide, 152 fast pairwise, 41 only-dendrogram, 28 dendrogram reuse, every sequence format of seqret, the messages of the missing program and of fewer than two sequences); 2 of the runs end in invalid memory access of the program and are refused. B09 WP110, F417.")]
    public static EmmaResultDto Emma(
        [Description("The sequences as text (any input format of seqret, e.g. FASTA); at least two sequences, or asis::TEXT.")] string sequences,
        [Description("The input format (-sformat); default: the program finds the format.")] string? sequenceFormat = null,
        [Description("Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes.")] string? qualifiers = null,
        [Description("Output format of the alignment (-osformat: fasta, msf, clustal, aln, phylip, ...); default: the format of the program (the extension aln).")] string? outputFormat = null,
        [Description("More output qualifiers as typed on the command line (-osextension, -osname, -osdirectory, -ossingle ...).")] string? outputQualifiers = null,
        [Description("Only the guide tree: the alignment is not made for output (-onlydend).")] bool? onlyDendrogram = null,
        [Description("The text of a dendrogram (guide tree file, names as in the sequences) to reuse instead of the one ClustalW computes (-dendreuse -dendfile).")] string? dendrogram = null,
        [Description("Full dynamic-programming pairwise alignment (-slowalign, default true); false = the fast approximation (ktup, gapw, topdiags, window).")] bool? slowAlign = null,
        [Description("Pairwise protein matrix (-pwmatrix): blosum (default), pam, gonnet, id, own (then pairwiseDataFile).")] string? pwMatrix = null,
        [Description("Pairwise nucleotide matrix (-pwdnamatrix): iub (default), clustalw, own (then pairwiseDataFile).")] string? pwDnaMatrix = null,
        [Description("The text of the matrix file for pwMatrix / pwDnaMatrix = own (-pairwisedatafile).")] string? pairwiseDataFile = null,
        [Description("Protein matrix of the multiple alignment (-matrix): blosum (default), pam, gonnet, id, own (then matrixFile).")] string? matrix = null,
        [Description("Nucleotide matrix of the multiple alignment (-dnamatrix): iub (default), clustalw, own (then matrixFile).")] string? dnaMatrix = null,
        [Description("The text of the matrix file for matrix / dnaMatrix = own (-mamatrixfile).")] string? matrixFile = null,
        [Description("Gap opening penalty of the pairwise alignments (-pwgapopen, default 10.0, minimum 0).")] double? pwGapOpen = null,
        [Description("Gap extension penalty of the pairwise alignments (-pwgapextend, default 0.1, minimum 0).")] double? pwGapExtend = null,
        [Description("Word size of the fast pairwise alignment (-ktup, 0 to 4; default 1 protein, 2 nucleotide).")] int? ktup = null,
        [Description("Gap penalty of the fast pairwise alignment (-gapw; default 3 protein, 5 nucleotide).")] int? gapw = null,
        [Description("Number of the best diagonals of the fast pairwise alignment (-topdiags; default 5 protein, 4 nucleotide).")] int? topDiags = null,
        [Description("Window size of the fast pairwise alignment (-window; default 5 protein, 4 nucleotide).")] int? window = null,
        [Description("Scores of the fast pairwise alignment as absolute values instead of percentages (-nopercent).")] bool? noPercent = null,
        [Description("Gap opening penalty of the multiple alignment (-gapopen, default 10.0, minimum 0).")] double? gapOpen = null,
        [Description("Gap extension penalty of the multiple alignment (-gapextend, default 5.0, minimum 0).")] double? gapExtend = null,
        [Description("Apply the gap penalties to end gaps (-endgaps, default true).")] bool? endGaps = null,
        [Description("Gap separation distance (-gapdist, default 8).")] int? gapDist = null,
        [Description("No residue-specific gap penalties (-norgap).")] bool? noRGap = null,
        [Description("Residues that get hydrophilic gap penalties (-hgapres, default GPSNDQEKR).")] string? hgapRes = null,
        [Description("No hydrophilic gap penalties (-nohgap).")] bool? noHGap = null,
        [Description("Percent identity of the sequences below which the sequences are delayed (-maxdiv, 0 to 100, default 30).")] int? maxDiv = null,
        CancellationToken cancellationToken = default,
        [Description("More files by name (file name -> text) that the program may read (a matrix file named by a USA, @file).")] IReadOnlyDictionary<string, string>? files = null)
    {
        if (string.IsNullOrWhiteSpace(sequences))
            throw new ArgumentException("The sequences cannot be empty", nameof(sequences));
        cancellationToken.ThrowIfCancellationRequested();
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string>();
        all["sequences.dat"] = sequences;
        args.AddRange(["-sequence", EmbossSequenceFormatsTools.SequenceSpec(null, sequences, "sequences.dat")]);
        if (!string.IsNullOrWhiteSpace(sequenceFormat))
            args.AddRange(["-sformat", sequenceFormat]);
        AddEmmaTokens(args, qualifiers);
        args.AddRange(["-outseq", "out.aln", "-dendoutfile", "out.dnd"]);
        if (!string.IsNullOrWhiteSpace(outputFormat))
            args.AddRange(["-osformat", outputFormat]);
        AddEmmaTokens(args, outputQualifiers);
        AddEmmaBool(args, "onlydend", onlyDendrogram);
        if (dendrogram is not null)
        {
            all["dendrogram.dnd"] = dendrogram;
            args.AddRange(["-dendreuse", "-dendfile", "dendrogram.dnd"]);
        }
        AddEmmaBool(args, "slowalign", slowAlign);
        AddEmmaText(args, "pwmatrix", pwMatrix);
        AddEmmaText(args, "pwdnamatrix", pwDnaMatrix);
        if (pairwiseDataFile is not null)
        {
            all["pairwise.mat"] = pairwiseDataFile;
            args.AddRange(["-pairwisedatafile", "pairwise.mat"]);
        }
        AddEmmaText(args, "matrix", matrix);
        AddEmmaText(args, "dnamatrix", dnaMatrix);
        if (matrixFile is not null)
        {
            all["matrix.mat"] = matrixFile;
            args.AddRange(["-mamatrixfile", "matrix.mat"]);
        }
        AddEmmaNumber(args, "pwgapopen", pwGapOpen);
        AddEmmaNumber(args, "pwgapextend", pwGapExtend);
        AddEmmaNumber(args, "ktup", ktup);
        AddEmmaNumber(args, "gapw", gapw);
        AddEmmaNumber(args, "topdiags", topDiags);
        AddEmmaNumber(args, "window", window);
        AddEmmaBool(args, "nopercent", noPercent);
        AddEmmaNumber(args, "gapopen", gapOpen);
        AddEmmaNumber(args, "gapextend", gapExtend);
        AddEmmaBool(args, "endgaps", endGaps);
        AddEmmaNumber(args, "gapdist", gapDist);
        AddEmmaBool(args, "norgap", noRGap);
        AddEmmaText(args, "hgapres", hgapRes);
        AddEmmaBool(args, "nohgap", noHGap);
        AddEmmaNumber(args, "maxdiv", maxDiv);

        try
        {
            var r = EmbossProgressiveAlignmentProgramRunner.Run("emma", args, all, new EmbossRunEnvironment());
            var messages = r.Stderr.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            if (r.ExitCode != 0)
                throw new ArgumentException(string.Join("; ", messages.Select(m => m.Trim()).Where(m => m.Length > 0)), nameof(sequences));
            r.Files.TryGetValue("out.aln", out string? alignment);
            r.Files.TryGetValue("out.dnd", out string? tree);
            var others = r.Files.Where(f => f.Key != "out.aln" && f.Key != "out.dnd").ToDictionary(f => f.Key, f => f.Value);
            return new EmmaResultDto(alignment ?? "", tree ?? "", r.Stdout, messages, others);
        }
        catch (Exception e) when (e is NotSupportedException or InvalidOperationException)
        {
            throw new ArgumentException(e.Message, nameof(sequences));
        }
    }

    private static void AddEmmaTokens(List<string> args, string? qualifiers)
    {
        if (!string.IsNullOrWhiteSpace(qualifiers))
            args.AddRange(qualifiers.Split([' ', '\t', '\r', '\n'], StringSplitOptions.RemoveEmptyEntries));
    }

    private static void AddEmmaBool(List<string> args, string name, bool? value)
    {
        if (value.HasValue)
            args.Add(value.Value ? "-" + name : "-no" + name);
    }

    private static void AddEmmaText(List<string> args, string name, string? value)
    {
        if (!string.IsNullOrEmpty(value))
            args.AddRange(["-" + name, value]);
    }

    private static void AddEmmaNumber(List<string> args, string name, double? value)
    {
        if (value.HasValue)
            args.AddRange(["-" + name, value.Value.ToString("R", CultureInfo.InvariantCulture)]);
    }

    private static void AddEmmaNumber(List<string> args, string name, int? value)
    {
        if (value.HasValue)
            args.AddRange(["-" + name, value.Value.ToString(CultureInfo.InvariantCulture)]);
    }
}
