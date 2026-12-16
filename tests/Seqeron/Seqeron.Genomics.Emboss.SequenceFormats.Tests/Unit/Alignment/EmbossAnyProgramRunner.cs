// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.FeatureTools;
using Seqeron.Genomics.Emboss.Motifs;
using Seqeron.Genomics.Emboss.OpenReadingFrames;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.Repeats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>Runs a program of the EMBOSS port by name over the runners of every assembly (the programs of the port are spread over the assemblies by area).</summary>
internal static class EmbossAnyProgramRunner
{
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment)
    {
        if (EmbossFeatureToolsProgramRunner.ProgramNames.Contains(program))
            return EmbossFeatureToolsProgramRunner.Run(program, args, files, environment);
        if (EmbossMotifProgramRunner.ProgramNames.Contains(program))
            return EmbossMotifProgramRunner.Run(program, args, files, environment);
        if (EmbossOrfProgramRunner.ProgramNames.Contains(program))
            return EmbossOrfProgramRunner.Run(program, args, files, environment);
        if (EmbossPairwiseProgramRunner.ProgramNames.Contains(program))
            return EmbossPairwiseProgramRunner.Run(program, args, files, environment);
        if (EmbossRepeatProgramRunner.ProgramNames.Contains(program))
            return EmbossRepeatProgramRunner.Run(program, args, files, environment);
        return EmbossProgramRunner.Run(program, args, files, environment);
    }

    /// <summary>The programs of a family of the port: sequenceformats (the base assembly), featuretools (B09 WP112r), repeats, orf, motifs, pairwise (B09 WP112l, F458), regexp (preg and dreg, B09 WP113: their sets are named separately, the sets of the family motifs are older).</summary>
    public static IReadOnlyCollection<string> ProgramNames(string family) => family switch
    {
        "sequenceformats" => EmbossProgramRunner.ProgramNames,
        "featuretools" => EmbossFeatureToolsProgramRunner.ProgramNames,
        "repeats" => EmbossRepeatProgramRunner.ProgramNames,
        "orf" => EmbossOrfProgramRunner.ProgramNames,
        "motifs" => EmbossMotifProgramRunner.ProgramNames.Where(n => n is not ("preg" or "dreg")).ToArray(),
        "regexp" => ["dreg", "preg"],
        "pairwise" => EmbossPairwiseProgramRunner.ProgramNames,
        _ => throw new ArgumentOutOfRangeException(nameof(family), family, "unknown family of programs"),
    };
}
