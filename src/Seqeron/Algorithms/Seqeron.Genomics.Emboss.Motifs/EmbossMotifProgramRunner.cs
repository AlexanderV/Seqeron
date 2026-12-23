// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.Motifs;

/// <summary>The EMBOSS 6.6.0 programs of this assembly run from their command line (see <see cref="EmbossProgramRunner"/>).</summary>
public static class EmbossMotifProgramRunner
{
    private static readonly Dictionary<string, Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult>> Programs = new(StringComparer.Ordinal)
    {
        ["consambig"] = EmbossMotifPrograms.Consambig,
        ["fuzznuc"] = EmbossMotifPrograms.Fuzznuc,
        ["fuzzpro"] = EmbossMotifPrograms.Fuzzpro,
        ["fuzztran"] = EmbossMotifPrograms.Fuzztran,
        ["marscan"] = EmbossMotifPrograms.Marscan,
        ["patmatdb"] = EmbossMotifPrograms.Patmatdb,
        ["dreg"] = EmbossMotifPrograms.Dreg,
        ["patmatmotifs"] = EmbossMotifPrograms.Patmatmotifs,
        ["preg"] = EmbossMotifPrograms.Preg,
        ["prosextract"] = EmbossMotifPrograms.Prosextract,
        ["showseq"] = EmbossMotifPrograms.Showseq,
        ["vectorstrip"] = EmbossMotifPrograms.Vectorstrip,
        ["tfscan"] = EmbossMotifPrograms.Tfscan,
    };

    // acdSetPattern and acdSetRegexp: the library reads the pattern when the item is set (B09 WP112y)
    private static readonly Dictionary<string, EmbossAcdItemReader> Readers = new(StringComparer.Ordinal)
    {
        ["pattern"] = EmbossMotifPrograms.ReadPatternValue,
        ["regexp"] = EmbossMotifPrograms.ReadRegexpValue,
    };

    /// <summary>The programs of this assembly that can be run.</summary>
    public static IReadOnlyCollection<string> ProgramNames => Programs.Keys;

    /// <summary>Runs <paramref name="program"/> with the arguments of its command line; <paramref name="files"/> are the files the program may read, by name.</summary>
    /// <exception cref="ArgumentException">An unknown program, or a qualifier the library would refuse.</exception>
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files) => Run(program, args, files, new EmbossRunEnvironment());

    /// <summary>Runs <paramref name="program"/> with the clock of <paramref name="environment"/>.</summary>
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment) =>
        EmbossProgramRunner.Run(Programs, program, args, files, environment, Readers);
}
