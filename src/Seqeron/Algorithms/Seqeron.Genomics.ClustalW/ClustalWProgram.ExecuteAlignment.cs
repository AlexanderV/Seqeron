// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.ClustalW;

using Seqeron.Genomics.Alignment;

public static partial class ClustalWProgram
{
    // The alignment commands as a process (B09 WP110, R15-9b / R15-6b): Clustal::align, doAlignUseOldTree, doGuideTreeOnly, profileAlign and sequencesAlignToProfile with everything they print,
    // the output files they open first (empty until the alignment is written) and the messages of the refusals. Returns the exit status; `exited` = the program left through exit() (no final line end).
    private static int ExecuteAlignment(ClustalWCommand cmd, ClustalWStagedParse staged, ClustalWProcess p, ClustalWInputFile? input, IReadOnlyDictionary<string, string> files, DateTime time, StringBuilder stats, out bool exited)
    {
        exited = false;
        return cmd.Verb switch
        {
            ClustalWVerb.Profile or ClustalWVerb.Sequences => ExecuteProfileCommand(cmd, staged, p, files, time, stats, out exited),
            _ => ExecuteSingleInputCommand(cmd, staged, p, input ?? throw new NotSupportedException($"{cmd.Verb} needs an input file."), files, time, stats),
        };
    }

    // ---- Clustal::align, doAlignUseOldTree, doGuideTreeOnly ----
    private static int ExecuteSingleInputCommand(ClustalWCommand cmd, ClustalWStagedParse staged, ClustalWProcess p, ClustalWInputFile input, IReadOnlyDictionary<string, string> files, DateTime time, StringBuilder stats)
    {
        string inFile = staged.InFile!;
        bool dna = IsDna(input, staged.Type);
        var seqs = input.Sequences.ToList();
        int n = seqs.Count;
        string baseName = BaseName(inFile);
        // -ALIGN -USETREE=x does not read the tree: the program computes one and writes it to x (phylipName is the name of the last of -NEWTREE / -USETREE)
        string? givenTree = cmd.NewTreeFile ?? (cmd.Verb == ClustalWVerb.Align ? cmd.Run.UseTreeName : null);
        var run = cmd.Run with { Process = p, TreeFileName = givenTree ?? baseName + "dnd", TreeFileExplicit = givenTree != null };
        if (cmd.Verb == ClustalWVerb.Align)
            run = run with { UseTree = null };

        if (cmd.Verb == ClustalWVerb.GuideTree)
        {
            // Clustal::doGuideTreeOnly: no alignment file is opened
            if (n < 2)
            {
                p.Error("Less than 2 sequences in memory. Phylogenetic tree cannot be built.\n");
                return 0;
            }

            if (!p.Quiet)
                p.Out.Append("Start of Pairwise alignments\nAligning...\n");
            RunAligner(cmd, seqs, dna, run);
            return 0;
        }

        // the alignment file(s) are opened (truncated) before anything is computed
        string outName = OpenAlignmentOutput(cmd, p, baseName);
        if (cmd.Verb == ClustalWVerb.AlignUsingTree && n >= 2 && !files.ContainsKey(cmd.Run.UseTreeName ?? ""))
        {
            p.Error($"Cannot open tree file [{cmd.Run.UseTreeName}]\n");
            return 0;
        }

        bool pairwise = cmd.Verb == ClustalWVerb.Align || n < 2;
        if (pairwise && !p.Quiet)
            p.Out.Append("Start of Pairwise alignments\nAligning...\n");
        if (cmd.StatsFile != null && cmd.Verb == ClustalWVerb.Align)
            stats.Append(StatsInput(inFile, dna, seqs, time));

        if (n < 2)
        {
            if (pairwise && (dna ? cmd.Dna.PairwiseMode : cmd.Protein.PairwiseMode) == ClustalWPairwiseMode.Quick)
                p.Out.Append("\n\n");   // FastPairwiseAlign::pairwiseAlign
            // TreeInterface::getWeightsAndStepsFromDistMatUPGMA (-ALIGN -CLUSTERING=UPGMA) builds nothing for one sequence and says nothing (only the NJ path, getWeightsAndStepsUseOldGuideTreeNJ, and the
            // tree-file path print this text): the run ends with the empty alignment file (B09 WP110e, F437)
            if (!(cmd.Verb == ClustalWVerb.Align && cmd.Tree.Upgma))
                p.Info("Only 1 sequence, cannot do multiple alignment\n");
            return 0;
        }

        ClustalWRunResult result;
        try
        {
            result = RunAligner(cmd, seqs, dna, run);
        }
        catch (ClustalWTreeFileException e)
        {
            p.Refusal = e;
            PrintTreeProblem(p, e, TreeNameOf(cmd, e), files);
            return 0;
        }
        catch (ClustalWAbortedException e)
        {
            p.Refusal = e;
            return 0;   // MSA::multiSeqAlign returned -1: Clustal::align leaves without output
        }

        if (result.Alignment == null)
            return 0;
        if (cmd.StatsFile != null && cmd.Verb == ClustalWVerb.Align)
            stats.Append(StatsAligned(result.Alignment.Rows));
        WriteAlignmentFile(cmd, p, WithTitles(result.Alignment, seqs), result.Alignment.Rows.Max(r => r.Length), outName);
        return 0;
    }

    private static ClustalWRunResult RunAligner(ClustalWCommand cmd, List<ClustalWSequence> seqs, bool dna, ClustalWRunOptions run)
        => dna ? ClustalWAligner.WithClustalWLenientLetters(() => ClustalWAligner.RunClustalW(seqs, cmd.Dna, run)) : ClustalWAligner.RunClustalW(seqs, cmd.Protein, run);

    // ---- AlignmentOutput::openAlignmentOutput: the output file is created empty; "Output file name is the same as input file." goes to the output stream ----
    private static string OpenAlignmentOutput(ClustalWCommand cmd, ClustalWProcess p, string baseName)
    {
        string name = cmd.OutFile ?? baseName + ClustalWAlignmentWriter.DefaultExtension(cmd.Run.Output.Format);
        if (cmd.OutFile == null && name == p.SeqName)
            p.Out.Append("Output file name is the same as input file.\n");
        p.Files[name] = "";
        p.Written[name] = "";
        return name;
    }

    // which file Tree::readTree refused: the tree of the run or of one of the profiles
    private static string TreeNameOf(ClustalWCommand cmd, ClustalWTreeFileException e)
        => e.Profile switch
        {
            1 => cmd.Run.UseTree1Name ?? "",
            2 => cmd.Run.UseTree2Name ?? "",
            _ => cmd.Run.UseTreeName ?? "",
        };

    // the messages of Tree::readTree (Utility::error)
    private static void PrintTreeProblem(ClustalWProcess p, ClustalWTreeFileException e, string treeName, IReadOnlyDictionary<string, string> files)
    {
        switch (e.Problem)
        {
            case ClustalWTreeFileProblem.WrongFormat:
                if (!files.ContainsKey(treeName))
                    p.Error($"Cannot open output file [{treeName}]\n");   // the program's own text for a file it cannot read, then it carries on with an empty stream
                p.Error($"Wrong format in tree file {treeName}\n");
                break;
            case ClustalWTreeFileProblem.NotCompatible:
                p.Error("tree");   // the message is read back from a stringstream with >>: the first word
                break;
            case ClustalWTreeFileProblem.NameNotFound:
                p.Error($"tree not compatible with alignment:\n {e.Detail} not found\n");
                break;
            case ClustalWTreeFileProblem.UnrootedWithoutDistances:
                p.Error("input tree is unrooted and has no distances.\nCannot align sequences");
                break;
            default:
                throw e;   // the program's behaviour is undefined on this tree
        }
    }

    // ---- Clustal::profileAlign / sequencesAlignToProfile ----
    private static int ExecuteProfileCommand(ClustalWCommand cmd, ClustalWStagedParse staged, ClustalWProcess p, IReadOnlyDictionary<string, string> files, DateTime time, StringBuilder stats, out bool exited)
    {
        exited = false;
        string p1Name = cmd.Profile1 ?? throw new NotSupportedException("-PROFILE1 is missing.");
        string p2Name = cmd.Profile2 ?? throw new NotSupportedException("-PROFILE2 is missing.");

        int readCode = ReadProfiles(p, files, staged.Type, p1Name, p2Name, out var first, out var second);
        if (readCode != 0)
        {
            exited = true;
            return readCode;
        }

        bool dna = second!.Dna;

        // setOptionalParam runs before the profiles are read: -GAPOPEN, -GAPEXT, -PWGAPOPEN, -PWGAPEXT, -KTUPLE, -WINDOW, -PAIRGAP and -TOPDIAGS reach the parameters of the sequence type in force then
        // (-TYPE; protein without it), and the program sets the defaults of the type it found afterwards
        var dnaOptions = cmd.Dna;
        var proteinOptions = cmd.Protein;
        bool optionTimeDna = staged.Type == ClustalWSequenceType.Dna;
        if (dna && !optionTimeDna)
        {
            var d = new ClustalWOptions();
            dnaOptions = dnaOptions with { GapOpen = d.GapOpen, GapExtend = d.GapExtend, PairwiseGapOpen = d.PairwiseGapOpen, PairwiseGapExtend = d.PairwiseGapExtend, Quick = d.Quick };
        }
        else if (!dna && optionTimeDna)
        {
            var d = new ClustalWProteinOptions();
            proteinOptions = proteinOptions with { GapOpen = d.GapOpen, GapExtend = d.GapExtend, Pairwise = proteinOptions.Pairwise with { GapOpen = d.Pairwise.GapOpen, GapExtend = d.Pairwise.GapExtend, Quick = d.Pairwise.Quick } };
        }

        var run = cmd.Run with { ProfileStructure1 = first!.File.Structure, ProfileStructure2 = second.File.Structure };
        var p1 = first.Sequences;
        var p2 = second.Sequences;
        bool profile = cmd.Verb == ClustalWVerb.Profile;
        string outBase = BaseName(profile ? p1Name : p2Name);
        p.SeqName = p2Name;
        string outName = OpenAlignmentOutput(cmd, p, outBase);
        run = run with
        {
            Process = p,
            TreeFileName = cmd.NewTreeFile ?? BaseName(p2Name) + "dnd",
            Tree1FileName = BaseName(p1Name) + "dnd",
            Tree2FileName = BaseName(p2Name) + "dnd",
            TreeFileExplicit = false,
            GuideTreeOnly = run.GuideTreeOnly || (!profile && cmd.NewTreeFile != null),   // sequencesAlignToProfile returns after the tree when getNewTreeFile()
        };

        // Clustal::sequencesAlignToProfile: a user tree is read by the tree reader later; the pairwise stage is skipped for it
        if (!profile && run.UseTree == null && !p.Quiet)
            p.Out.Append("Start of Pairwise alignments\nAligning...\n");

        ClustalWRunResult result;
        try
        {
            if (profile)
                result = dna ? ClustalWAligner.WithClustalWLenientLetters(() => ClustalWAligner.RunClustalWProfile(p1, p2, dnaOptions, run)) : ClustalWAligner.RunClustalWProfile(p1, p2, proteinOptions, run);
            else
                result = dna ? ClustalWAligner.WithClustalWLenientLetters(() => ClustalWAligner.RunClustalWSequences(p1, p2, dnaOptions, run)) : ClustalWAligner.RunClustalWSequences(p1, p2, proteinOptions, run);
        }
        catch (ClustalWTreeFileException e)
        {
            p.Refusal = e;
            PrintTreeProblem(p, e, TreeNameOf(cmd, e), files);
            return 0;
        }
        catch (ClustalWAbortedException e)
        {
            p.Refusal = e;
            return 0;
        }

        if (result.Alignment == null)
            return 0;
        WriteAlignmentFile(cmd, p, WithTitles(result.Alignment, p1, p2), result.Alignment.Rows.Max(r => r.Length), outName);
        return 0;
    }

    private sealed record ReadProfileResult(ClustalWInputFile File, List<ClustalWSequence> Sequences, bool Dna);

    // Clustal::profile1Input / profile2Input with FileReader::profileInput: what they print and the program's exit(2) on a refused file
    /// <summary>Clustal::profile1Input, profile2Input: FileReader::profileInput of both files; 0 or the exit status of the program when a file cannot be read.</summary>
    private static int ReadProfiles(ClustalWProcess p, IReadOnlyDictionary<string, string> files, ClustalWSequenceType? type, string? p1Name, string? p2Name, out ReadProfileResult? first, out ReadProfileResult? second)
    {
        first = second = null;
        bool flag = type == ClustalWSequenceType.Dna;
        if (p1Name == null)
            return 0;
        first = ReadProfile(p, files, p1Name, 1, type, flag, null, out bool failed1);
        if (failed1)
            return 2;
        if (p2Name == null)
            return 0;
        second = ReadProfile(p, files, p2Name, 2, type, first.Dna, first, out bool failed2);
        return failed2 ? 2 : 0;
    }

    private static ReadProfileResult ReadProfile(ClustalWProcess p, IReadOnlyDictionary<string, string> files, string name, int number, ClustalWSequenceType? type, bool flag, ReadProfileResult? previous, out bool failed)
    {
        failed = false;
        if (number == 2)
            p.Out.Append("before profileInput\n");
        ClustalWInputFile? file = null;
        string? error = null;
        if (!files.TryGetValue(name, out var text))
        {
            error = "ERROR: Unhandled error code (-300) returned from profileInput.\n";
        }
        else
        {
            try
            {
                file = ClustalWInputReader.Read(text, number, 0, flag);
                if (previous != null)
                {
                    var known = new HashSet<string>(previous.Sequences.Select(s => s.Name), StringComparer.Ordinal);
                    if (file.Sequences.Any(s => known.Contains(s.Name)))
                        error = "ERROR: Not all sequence names are different\n";
                }
            }
            catch (ClustalWInputException e)
            {
                p.Refusal = e;
                if (e.Format.Length > 0 && !p.Quiet)
                    p.Out.Append("Sequence format is ").Append(e.Format).Append('\n');
                p.Err.Append(e.ParserStderr);
                error = e.Problem switch
                {
                    ClustalWInputProblem.NoSequencesInFile => "ERROR: There are no sequences in profile2 file.\n",
                    ClustalWInputProblem.NamesNotDifferent => "ERROR: Not all sequence names are different\n",
                    ClustalWInputProblem.CannotOpenFile => "ERROR: Unhandled error code (-300) returned from profileInput.\n",
                    ClustalWInputProblem.EmptySequence => "ERROR: Unhandled error code (-800) returned from profileInput.\n",
                    ClustalWInputProblem.BadFormat => "ERROR: Unhandled error code (-1000) returned from profileInput.\n",
                    _ => "ERROR: Unhandled error code (-500) returned from profileInput.\n",
                };
            }
        }

        if (error != null || file == null)
        {
            if (number == 2)
                p.Out.Append("after profileInput\n");
            p.Err.Append(error);
            failed = true;
            return new ReadProfileResult(new ClustalWInputFile("", [], null, null, null, ""), [], flag);
        }

        if (!p.Quiet)
            p.Out.Append("Sequence format is ").Append(file.Format).Append('\n');
        p.Err.Append(file.Stderr);
        bool dna = IsDna(file, type, flag);
        var seqs = file.Sequences.ToList();
        int before = previous?.Sequences.Count ?? 0;
        if (number == 1)
        {
            p.Out.Append("No. of seqs = ").Append(seqs.Count.ToString(CultureInfo.InvariantCulture)).Append('\n');
        }
        else
        {
            p.Out.Append("No. of seqs in profile=").Append(seqs.Count.ToString(CultureInfo.InvariantCulture)).Append('\n');
            p.Out.Append("Total no. of seqs     =").Append((before + seqs.Count).ToString(CultureInfo.InvariantCulture)).Append('\n');
        }

        p.Out.Append("Sequences assumed to be ").Append(dna ? "DNA" : "PROTEIN").Append('\n');
        if (!p.Quiet)
        {
            // Alignment::printSequencesAddedInfo: the sequences added by this file, numbered from the first one of the alignment
            var all = (previous?.Sequences ?? []).Concat(seqs).ToList();
            int maxNames = Math.Max(10, all.Max(s => s.Name.Length));
            string unit = dna ? "bp" : "aa";
            for (int i = before; i < all.Count; i++)
                p.Out.Append("Sequence ").Append((i + 1).ToString(CultureInfo.InvariantCulture)).Append(": ").Append(all[i].Name.PadRight(maxNames)).Append(all[i].Residues.Length.ToString(CultureInfo.InvariantCulture).PadLeft(6)).Append(' ').Append(unit).Append('\n');
        }

        if (number == 2)
            p.Out.Append("after profileInput\n");
        return new ReadProfileResult(file, seqs, dna);
    }
}
