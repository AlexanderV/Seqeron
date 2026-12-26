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
/// <param name="Stdout">What the program printed to the output stream (every command: the banner, the sequence list, the progress text of the alignment, the tree statistics, the "file created" lines).</param>
public sealed record ClustalWProgramResult(IReadOnlyDictionary<string, string> Files, IReadOnlyList<string> Messages, string Stdout = "");

/// <summary>
/// ClustalW 2.1 as a function: a command line (<see cref="ClustalWCommandLine"/>) plus the text of the files it names gives the text of the files the program writes. Covers the alignment commands
/// (<c>-ALIGN</c>, <c>-NEWTREE</c>, <c>-USETREE</c>, <c>-PROFILE1/2 -PROFILE</c>, <c>-SEQUENCES</c>, <c>-CONVERT</c>) with every alignment, guide-tree, row-order, output-format (<see cref="ClustalWAlignmentWriter"/>) and
/// secondary-structure option and the tree commands (<c>-TREE</c>, <c>-BOOTSTRAP</c>); input files in every format the program reads (<see cref="ClustalWInputReader"/>).
/// </summary>
public static partial class ClustalWProgram
{
    /// <summary>
    /// Runs a ClustalW command line: <see cref="Execute"/> for every verb (one implementation of every command, the one verified byte for byte against the process: the files, the standard output and the error stream), the refusals of the program as exceptions
    /// (B09 WP110b, F421: the standard output of the alignment commands is returned like that of the tree commands).
    /// </summary>
    /// <param name="arguments">The arguments, as on the command line (<c>-INFILE=x.fa -TYPE=DNA -ALIGN -OUTPUT=GCG</c>).</param>
    /// <param name="files">The files named on the command line: name to text.</param>
    /// <exception cref="ClustalWInputException">The program refuses the input file (no sequences in it, an empty or doubled sequence, a bad format).</exception>
    /// <exception cref="ArgumentException">The command line or an input file that is not among <paramref name="files"/> is refused (exit status 1 / 255 of the program).</exception>
    /// <exception cref="ClustalWTreeFileException">A guide-tree file the program rejects.</exception>
    /// <param name="timeOfRun">The local time the statistics file (<c>-STATS</c>) records for the run; null = now.</param>
    public static ClustalWProgramResult Run(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, DateTime? timeOfRun = null)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        ArgumentNullException.ThrowIfNull(files);
        var run = Execute(arguments, files, timeOfRun);
        if (run.Refusal is { } refusal)
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(refusal).Throw();
        if (run.ExitCode != 0)
            throw new ArgumentException(run.Stderr.Trim());
        return new ClustalWProgramResult(run.Files, [.. run.Stderr.Split('\n', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)], run.Stdout);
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

    // Utility::getPath: the name without its extension, keeping the dot ("x.fa" -> "x."; no extension: the whole name and a dot)
    internal static string BaseName(string name)
    {
        int dot = name.LastIndexOf('.');
        int slash = Math.Max(name.LastIndexOf('/'), name.LastIndexOf('\\'));
        return dot > slash && dot >= 0 ? name[..(dot + 1)] : name + ".";
    }
}
