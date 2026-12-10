// SPDX-License-Identifier: GPL-3.0-or-later
// This file is part of Seqeron.Mcp.MultipleAlignment, licensed under the terms stated in LICENSE (this directory).
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.PartialOrderAlignment;
using Seqeron.Genomics.Kalign;
using Seqeron.Genomics.TCoffee;
using Seqeron.Genomics.ClustalW;
using System.ComponentModel;
using System.Text;
using ModelContextProtocol.Server;
using Seqeron.Mcp.Alignment.Tools;
using static Seqeron.Mcp.Alignment.Tools.AlignmentTools;

namespace Seqeron.Mcp.MultipleAlignment.Tools;

public partial class MultipleAlignmentTools
{
    [McpServerTool(Name = "clustalw_command", Title = "ClustalW 2.1 — command line (alignment, profiles, guide trees, output formats, structure masks)", ReadOnly = true)]
    [Description("ClustalW 2.1 as a function of its command line and the text of the files it names (ClustalWProgram.Run): the arguments are those of the program (-INFILE=x.fa -TYPE=DNA|PROTEIN -ALIGN -OUTPUT=CLUSTAL|GCG|GDE|PHYLIP|PIR|NEXUS|FASTA -OUTORDER=INPUT|ALIGNED -CASE -SEQNOS -SEQNO_RANGE -RANGE=m,n -OUTFILE=name, -NEWTREE=name / -USETREE=name, -CONVERT (the input as it is in the chosen format), -PROFILE1=a -PROFILE2=b -PROFILE | -SEQUENCES with -NEWTREE1/2 / -USETREE1/2, -NOSECSTR1/2 -SECSTROUT=STRUCTURE|MASK|BOTH|NONE -HELIXGAP -STRANDGAP -LOOPGAP -TERMINALGAP -HELIXENDIN -HELIXENDOUT -STRANDENDIN -STRANDENDOUT, and every alignment parameter: -GAPOPEN -GAPEXT -MAXDIV -NOWEIGHTS -NEGATIVE -QUICKTREE -KTUPLE -WINDOW -TOPDIAGS -PAIRGAP -SCORE -PWMATRIX -PWGAPOPEN -PWGAPEXT -MATRIX -DNAMATRIX -PWDNAMATRIX -TRANSWEIGHT -NOPGAP -NOHGAP -NOVGAP -HGAPRESIDUES -GAPDIST -CLUSTERING=NJ|UPGMA -ITERATION=TREE|ALIGNMENT|NONE -NUMITER); option names are case-insensitive, values of enumerations are matched like the program does. `files` gives the text of every file the line names (input sequences / profiles in FASTA, CLUSTAL or GDE format; guide-tree files; matrix files); the result holds the files the program writes (alignment file in the chosen format with the default name <input base>.aln / .msf / .gde / .phy / .pir / .nxs / .fasta or -OUTFILE, guide-tree files <base>.dnd or the -NEWTREE name). Guide tree files: the neighbour-joining tree written by printPhylipTree (and the UPGMA tree), the user tree read with Tree::readTree (rooted or unrooted, with or without distances; the program's refusals - not starting with '(', wrong number of leaves, unknown name, unrooted without distances, trees that send the program into undefined behaviour - are tool errors). Row order: -OUTORDER=ALIGNED (the program's default) lists the rows in the order they entered the progressive alignment. Secondary-structure masks: !SS_ / !GM_ lines of CLUSTAL profile files and \"SS_ / \"GM_ entries of GDE files are read as the program does and change the gap penalties of -PROFILE / -SEQUENCES. Tree commands: -TREE (neighbour-joining tree of the input alignment; -OUTPUTTREE=nj|phylip|dist|nexus, -KIMURA, -TOSSGAPS, -CLUSTERING=NJ|UPGMA), -BOOTSTRAP[=n] (-SEED=n, -BOOTLABELS=NODE|BRANCH, -OUTPUTTREE) and -PIM (percent-identity matrix file), -STATS=file (log of the run, with the time of the run); stdout is what the program prints for every command (the banner, the sequence list, the progress text of -ALIGN / -PROFILE / -SEQUENCES - pairwise scores, groups, alignment score, the \"file created\" lines - tree statistics, bootstrap seed), messages is its error stream (warnings of the command line and of the run, for example \"WARNING: residue J in matrix m.mat not recognised\" and \"Series matrix not found for sequence percent identity = 97\"); a command the program refuses (exit status other than 0: \"ERROR: wrong format in matrix m.mat\", \"Bad format in file series.mat\", a missing file, unknown option) is a tool error with the text of the program. Comparison-matrix files (-MATRIX / -PWMATRIX / -DNAMATRIX / -PWDNAMATRIX, single matrices and CLUSTAL_SERIES files with their member files) are read as the program reads them; a series file without any MATRIX line is refused (the program reads an uninitialised variable there and has no defined result). Input formats (detected as the program does, with its messages and refusals): FASTA/Pearson, CLUSTAL, GDE, PIR/NBRF, MSF, RSF, EMBL/SwissProt, PHYLIP, NEXUS. VERIFICATION: guide trees and row order on 3 300 sets, the seven alignment file formats byte for byte on 2 611 sets (301 of them -CONVERT), structure masks on 1 200 profile pairs, the tree commands (-TREE, -BOOTSTRAP, -OUTPUTTREE, -KIMURA, -TOSSGAPS, -PIM, -STATS, -SEED, -BOOTLABELS) on 2 700 sets (stdout, stderr, exit code and files byte for byte), each input-format reader on 300 sets (2 700), the alignment commands as a process (stdout, stderr, exit status and files byte for byte) on 2 700 sets and damaged comparison-matrix files on 900 sets (300 each of unknown residues, malformed single matrices, series files), all against the installed clustalw 2.1 (Debian 2.1+lgpl-7). Not verified against the program: the UPGMA tree of -TREE -CLUSTERING=UPGMA and the alignments with -ALIGN -CLUSTERING=UPGMA (the program crashes in this build; hand-off package A2-14f-clustalw-upgma-tree records both).")]
    public static ClustalWCommandResultDto ClustalWCommand(
        [Description("The command-line arguments of clustalw, one per element (for example [\"-INFILE=x.fa\", \"-TYPE=DNA\", \"-ALIGN\", \"-OUTPUT=GCG\"]); a first argument without '-' or '/' is the input file.")] string[] arguments,
        [Description("The text of the files the arguments name: file name -> content (input sequences or profiles, -USETREE files, matrix files).")] Dictionary<string, string>? files = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        if (arguments == null || arguments.Length == 0)
            throw new ArgumentException("arguments must contain at least one command-line argument.", nameof(arguments));
        var result = global::Seqeron.Genomics.ClustalW.ClustalWProgram.Run(arguments, files ?? new Dictionary<string, string>());
        return new ClustalWCommandResultDto(new Dictionary<string, string>(result.Files), [.. result.Messages], result.Stdout);
    }
}
