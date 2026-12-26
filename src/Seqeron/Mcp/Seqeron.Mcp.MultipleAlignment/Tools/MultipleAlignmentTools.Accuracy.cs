// SPDX-License-Identifier: GPL-3.0-or-later
// This file is part of Seqeron.Mcp.MultipleAlignment, licensed under the terms stated in LICENSE (this directory).
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.TCoffee;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.MultipleAlignment.Tools;

// B09 WP116 (R15-16): the alignment comparison programs of T-Coffee 13.41 (aln_compare) and of ProbCons 1.12 (compare, project, makegnuplot).
public partial class MultipleAlignmentTools
{
    [McpServerTool(Name = "tcoffee_aln_compare", Title = "T-Coffee 13.41 aln_compare — compare alignments (SP, column, TC; categories)", ReadOnly = true)]
    [Description("t_coffee -other_pg aln_compare of T-Coffee 13.41 as a function of its command line and the text of the files it names: compares a test alignment (-al2) with a reference (-al1; FASTA, Clustal, MSF, PIR or PHYLIP) by residue pairs (-compare_mode sp, default), columns (column) or whole columns (tc); categories of pairs from structure strings (-st, -io_cat, -sim_cat, -sep), similarity (-sim_aln, -sim_matrix), the output format (-io_format h/H/t/s/p, -f), the reference re-printed with the reproduced pairs in upper case (-output_aln, -output_aln_threshold, -output_aln_modif, -output_aln_format clustalw / aln / fasta / msf / pir / phylip, -output_aln_file), -print_pair, comparison with a T-Coffee library (-lib) and of the sequences only (-pep, -count). Returns the program's exit status, standard output, standard error and written files, plus the parsed numbers (total, per sequence, per pair) of an alignment comparison. Where the program crashes or reads uninitialized memory the exit status is 1 with a message. VERIFICATION: exit status, standard output, -print_pair lines and written files equal the installed t_coffee 13.41 on 800 committed command lines (CPU time and temporary file names aside; scripts/alignment/generate_msa_accuracy_oracle.py).")]
    public static TCoffeeAlnCompareDto TCoffeeAlnCompare(
        [Description("The arguments after 'aln_compare', one per element, e.g. [\"-al1\", \"ref.aln\", \"-al2\", \"test.aln\", \"-compare_mode\", \"column\"].")] string[] arguments,
        [Description("The text of the files the arguments name: file name -> text.")] Dictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
    {
        if (arguments == null)
            throw new ArgumentException("arguments must not be null.", nameof(arguments));
        var r = TCoffeeAligner.TCoffeeAlnCompare(arguments, files, cancellationToken);
        return new TCoffeeAlnCompareDto(r.ExitCode, r.Stdout, r.Stderr, new Dictionary<string, string>(r.Files), r.Scores);
    }

    [McpServerTool(Name = "probcons_compare", Title = "ProbCons 1.12 compare — score an alignment against a reference (pc-compare)", ReadOnly = true)]
    [Description("ProbCons 1.12's compare program (probcons-extra pc-compare): TEST REFERENCE [BALIBASE_ANNOT_FILE] [-col] [-core] [-caps] [-annot FILE]. Prints 'name TP TP+FN TP+FP fD fM': the residue pairs (or, with -col, the columns) of the test alignment found in the reference; fD = TP / reference (sum-of-pairs score), fM = TP / test (modeler score). Sequences are matched by their full FASTA header (MSF also read); -core counts only reference pairs of core residues ('h'; upper case with -caps; the BPOS ranges of a BAliBASE annotation file given as a further argument); -annot writes the percentage of correct pairs of every test column. Where the program reads outside its arrays the exit status is 1. VERIFICATION: equal to the installed pc-compare on the committed command lines (500 runs of the three probcons-extra programs; scripts/alignment/generate_msa_accuracy_oracle.py).")]
    public static ProbConsCommandResultDto ProbConsCompare(
        [Description("The command-line arguments, one per element, e.g. [\"test.fa\", \"ref.fa\", \"-col\"].")] string[] arguments,
        [Description("The text of the files the arguments name: file name -> text.")] Dictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
    {
        if (arguments == null)
            throw new ArgumentException("arguments must not be null.", nameof(arguments));
        return Command(ProbConsProgram.RunCompare(arguments, files, cancellationToken));
    }

    [McpServerTool(Name = "probcons_project", Title = "ProbCons 1.12 project — pairwise alignments of a multiple alignment (pc-project)", ReadOnly = true)]
    [Description("ProbCons 1.12's project program (probcons-extra pc-project): ALIGNMENT [-nocompressgaps]. Returns every pair of the multiple alignment as a FASTA file 'name1-name2.fasta' (60 residues per line), without the columns in which both sequences have a gap (kept with -nocompressgaps). A name that would not be a file name gives no file, as in the program. VERIFICATION: equal to the installed pc-project on the committed command lines (scripts/alignment/generate_msa_accuracy_oracle.py).")]
    public static ProbConsCommandResultDto ProbConsProject(
        [Description("The command-line arguments, one per element, e.g. [\"aln.fa\"].")] string[] arguments,
        [Description("The text of the files the arguments name: file name -> text.")] Dictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
    {
        if (arguments == null)
            throw new ArgumentException("arguments must not be null.", nameof(arguments));
        return Command(ProbConsProgram.RunProject(arguments, files, cancellationToken));
    }

    [McpServerTool(Name = "probcons_makegnuplot", Title = "ProbCons 1.12 makegnuplot — gnuplot script of column reliability scores (pc-makegnuplot)", ReadOnly = true)]
    [Description("ProbCons 1.12's makegnuplot program (probcons-extra pc-makegnuplot): ANNOTSCORES [REFSCORES]. Writes the gnuplot script 'temporary_gnuplot_script' that plots the column reliability scores of probcons -annot (or pc-compare -annot), with the reference scores as boxes when a second file is given. The program then runs gnuplot to draw reliability.ps; no external program is run here. VERIFICATION: script equal to the installed pc-makegnuplot on the committed command lines (scripts/alignment/generate_msa_accuracy_oracle.py).")]
    public static ProbConsCommandResultDto ProbConsMakeGnuPlot(
        [Description("The command-line arguments: the score file and optionally the reference score file.")] string[] arguments,
        [Description("The text of the files the arguments name: file name -> text.")] Dictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        if (arguments == null)
            throw new ArgumentException("arguments must not be null.", nameof(arguments));
        return Command(ProbConsProgram.RunMakeGnuPlot(arguments, files));
    }

    private static ProbConsCommandResultDto Command(ProbConsProgramResult r) => new(r.ExitCode, r.Stdout, r.Stderr, new Dictionary<string, string>(r.Files));
}
