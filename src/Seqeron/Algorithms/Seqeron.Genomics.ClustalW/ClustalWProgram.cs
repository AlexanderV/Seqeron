// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.ClustalW;

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAligner;

/// <summary>What a ClustalW command wrote: the output files by name, and what the program printed to the error stream while reading its command line.</summary>
/// <param name="Files">Output file name to its text (alignment file, guide-tree files, tree / distance / identity files, statistics file).</param>
/// <param name="Messages">Warnings of the command line and, for <c>-TREE</c> / <c>-BOOTSTRAP</c>, the lines the program printed to the error stream.</param>
/// <param name="Stdout">What the program printed to the output stream (filled by the commands <see cref="ClustalWProgram.Execute"/> emulates: <c>-TREE</c>, <c>-BOOTSTRAP</c>; empty for the alignment commands, whose progress text only <see cref="ClustalWProgram.Execute"/> returns).</param>
public sealed record ClustalWProgramResult(IReadOnlyDictionary<string, string> Files, IReadOnlyList<string> Messages, string Stdout = "");

/// <summary>
/// ClustalW 2.1 as a function: a command line (<see cref="ClustalWCommandLine"/>) plus the text of the files it names gives the text of the files the program writes. Covers the alignment commands
/// (<c>-ALIGN</c>, <c>-NEWTREE</c>, <c>-USETREE</c>, <c>-PROFILE1/2 -PROFILE</c>, <c>-SEQUENCES</c>, <c>-CONVERT</c>) with every alignment, guide-tree, row-order, output-format (<see cref="ClustalWAlignmentWriter"/>) and
/// secondary-structure option and the tree commands (<c>-TREE</c>, <c>-BOOTSTRAP</c>); input files in every format the program reads (<see cref="ClustalWInputReader"/>).
/// </summary>
public static partial class ClustalWProgram
{
    /// <summary>Runs a ClustalW command line.</summary>
    /// <param name="arguments">The arguments, as on the command line (<c>-INFILE=x.fa -TYPE=DNA -ALIGN -OUTPUT=GCG</c>).</param>
    /// <param name="files">The files named on the command line: name to text.</param>
    /// <exception cref="ClustalWInputException">The program refuses the input file (no sequences in it, an empty or doubled sequence, a bad format).</exception>
    /// <param name="timeOfRun">The local time the statistics file (<c>-STATS</c>) records for the run; null = now.</param>
    public static ClustalWProgramResult Run(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, DateTime? timeOfRun = null)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        ArgumentNullException.ThrowIfNull(files);
        var cmd = ClustalWCommandLine.Parse(arguments, files);
        var output = new Dictionary<string, string>(StringComparer.Ordinal);
        string stats = "";
        bool messageDna = cmd.Type == ClustalWSequenceType.Dna;   // the type in force when the program reads the options (after the input file)
        string Read(string name) => ReadInput(files, name);

        if (cmd.Verb is ClustalWVerb.Tree or ClustalWVerb.Bootstrap)
        {
            var run = Execute(arguments, files);
            if (run.ExitCode != 0)
                throw new ArgumentException(run.Stderr.Trim());
            return new ClustalWProgramResult(run.Files, [.. run.Stderr.Split('\n', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)], run.Stdout);
        }

        switch (cmd.Verb)
        {
            case ClustalWVerb.Align:
            case ClustalWVerb.AlignUsingTree:
            case ClustalWVerb.GuideTree:
            {
                string inFile = cmd.InFile ?? throw new ArgumentException("No input file(s) specified", nameof(arguments));
                var seqs = ReadFile(Read(inFile), cmd.Type, out bool dna, out _);
                messageDna = dna;
                var run = cmd.Verb == ClustalWVerb.Align ? cmd.Run with { UseTree = null } : cmd.Run;   // -ALIGN -USETREE=x computes a tree and writes it to x
                var result = dna ? ClustalWAligner.RunClustalW(seqs, cmd.Dna, run) : ClustalWAligner.RunClustalW(seqs, cmd.Protein, run);
                if (cmd.StatsFile != null && cmd.Verb == ClustalWVerb.Align)
                {
                    // Clustal::align logs the input and the aligned sequences
                    stats = StatsInput(inFile, dna, seqs, timeOfRun ?? DateTime.Now) + (result.Alignment == null ? "" : StatsAligned(result.Alignment.Rows));
                }

                string baseName = BaseName(inFile);
                if (result.GuideTree != null)
                    output[cmd.NewTreeFile ?? (cmd.Verb == ClustalWVerb.Align ? cmd.Run.UseTreeName : null) ?? baseName + "dnd"] = result.GuideTree;
                if (result.Alignment != null)
                    output[cmd.OutFile ?? baseName + ClustalWAlignmentWriter.DefaultExtension(cmd.Run.Output.Format)] = ClustalWAlignmentWriter.Write(WithTitles(result.Alignment, seqs), cmd.Run.Output, cmd.Run.Structure);
                break;
            }

            case ClustalWVerb.Profile:
            case ClustalWVerb.Sequences:
            {
                string p1Name = cmd.Profile1 ?? throw new ArgumentException("No input file(s) specified", nameof(arguments));
                string p2Name = cmd.Profile2 ?? throw new ArgumentException("Only 1 profile file (profile 2) specified.", nameof(arguments));
                // FileReader::readSeqs sets the one global DNA flag file by file: a type statement of the second file (MSF !!NA_ / !!AA_, GDE # / %, the second sequence without -TYPE) wins for the whole run
                var p1 = ReadFile(Read(p1Name), cmd.Type, out bool dna1, out var s1, 1);   // the flag starts as -TYPE says
                var p2 = ReadFile(Read(p2Name), cmd.Type, out bool dna, out var s2, 2, dna1);
                var run = cmd.Run with { ProfileStructure1 = s1, ProfileStructure2 = s2 };
                ClustalWRunResult result;
                if (cmd.Verb == ClustalWVerb.Profile)
                    result = dna ? ClustalWAligner.RunClustalWProfile(p1, p2, cmd.Dna, run) : ClustalWAligner.RunClustalWProfile(p1, p2, cmd.Protein, run);
                else
                    result = dna ? ClustalWAligner.RunClustalWSequences(p1, p2, cmd.Dna, run) : ClustalWAligner.RunClustalWSequences(p1, p2, cmd.Protein, run);
                if (result.GuideTree1 != null)
                    output[BaseName(p1Name) + "dnd"] = result.GuideTree1;
                if (result.GuideTree2 != null)
                    output[BaseName(p2Name) + "dnd"] = result.GuideTree2;
                if (result.GuideTree != null)
                    output[cmd.NewTreeFile ?? BaseName(p2Name) + "dnd"] = result.GuideTree;
                if (result.Alignment != null)
                {
                    string baseName = BaseName(cmd.Verb == ClustalWVerb.Profile ? p1Name : p2Name);
                    output[cmd.OutFile ?? baseName + ClustalWAlignmentWriter.DefaultExtension(cmd.Run.Output.Format)] = ClustalWAlignmentWriter.Write(WithTitles(result.Alignment, p1, p2), cmd.Run.Output, cmd.Run.Structure);
                }

                break;
            }

            case ClustalWVerb.Convert:
            {
                // Clustal::outputNow: the sequences as they are (no alignment: rows of different lengths, weights 100, input order) in the chosen format
                string inFile = cmd.InFile ?? throw new ArgumentException("No input file(s) specified", nameof(arguments));
                var seqs = ReadFile(Read(inFile), cmd.Type, out bool dna, out _);
                int n = seqs.Count;
                var alignment = new ClustalWAlignment(seqs.Select(s => s.Name).ToList(), seqs.Select(s => s.Residues.ToUpperInvariant()).ToList(), Enumerable.Range(0, n).ToList(), !dna, Enumerable.Repeat(100, n).ToList()) { Titles = seqs.Select(x => x.Title).ToList() };
                output[cmd.OutFile ?? BaseName(inFile) + ClustalWAlignmentWriter.DefaultExtension(cmd.Run.Output.Format)] = ClustalWAlignmentWriter.Write(alignment, cmd.Run.Output, cmd.Run.Structure);
                break;
            }

            default:
                throw new NotSupportedException($"ClustalW verb {cmd.Verb} is not implemented in this library (available: -ALIGN, -NEWTREE, -USETREE, -PROFILE / -SEQUENCES, -CONVERT, -TREE, -BOOTSTRAP).");
        }

        if (cmd.StatsFile != null)
            output[cmd.StatsFile] = StatsCommandLine((files.TryGetValue(cmd.StatsFile, out var old) ? old : "") + stats, arguments);
        return new ClustalWProgramResult(output, [.. cmd.MessagesFor(messageDna).Select(m => m.Trim('\n'))]);
    }

    // Alignment::getTitle: the title line of a NBRF / PIR entry travels with its sequence into the aligned file (PIR output)
    private static ClustalWAlignment WithTitles(ClustalWAlignment alignment, params IReadOnlyList<ClustalWSequence>[] inputs)
    {
        var byName = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var input in inputs)
        {
            foreach (var s in input)
                byName.TryAdd(s.Name, s.Title);
        }

        return alignment with { Titles = alignment.Names.Select(n => byName.TryGetValue(n, out var t) ? t : "").ToList() };
    }

    private static string ReadInput(IReadOnlyDictionary<string, string> files, string name)
    {
        if (!files.TryGetValue(name, out var text))
            throw new ArgumentException($"Cannot open sequence file [{name}]: its text is not among the files given.", nameof(files));
        return text;
    }

    // Utility::getPath: the name without its extension, keeping the dot ("x.fa" -> "x."; no extension: the whole name and a dot)
    internal static string BaseName(string name)
    {
        int dot = name.LastIndexOf('.');
        int slash = Math.Max(name.LastIndexOf('/'), name.LastIndexOf('\\'));
        return dot > slash && dot >= 0 ? name[..(dot + 1)] : name + ".";
    }

    // FileReader::readSeqs: the input file in whatever format it is (see ClustalWInputReader); the type is -TYPE, else the second sequence decides, else what the format says
    private static List<ClustalWSequence> ReadFile(string text, ClustalWSequenceType? type, out bool dna, out ClustalWProfileStructure? structure, int profileNumber = 0, bool? previousFlag = null)
    {
        var input = ClustalWInputReader.Read(text, profileNumber, 0, previousFlag ?? type == ClustalWSequenceType.Dna);
        structure = input.Structure;
        dna = IsDna(input, type, previousFlag);

        // gap characters in the sequences of an alignment run stay: the program keeps them as input gaps of the alignment (gapPos2)
        return [.. input.Sequences];
    }
}
