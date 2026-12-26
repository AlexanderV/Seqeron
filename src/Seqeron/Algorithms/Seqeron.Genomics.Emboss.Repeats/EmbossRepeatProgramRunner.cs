// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

/// <summary>The EMBOSS 6.6.0 repeat and dot-plot programs of this assembly run from their command line (see <see cref="EmbossProgramRunner"/>): <c>palindrome</c>, <c>einverted</c>, <c>dottup</c>, <c>dotpath</c>, <c>polydot</c> (B09 WP110c), <c>wordmatch</c>, <c>seqmatchall</c> (B09 WP110d), <c>etandem</c>, <c>equicktandem</c> (B09 WP112r).</summary>
public static class EmbossRepeatProgramRunner
{
    private static readonly Dictionary<string, Func<EmbossAcdArgs, IReadOnlyDictionary<string, string>, EmbossRunResult>> Programs = new(StringComparer.Ordinal)
    {
        ["palindrome"] = EmbossRepeatCommandPrograms.Palindrome,
        ["einverted"] = EmbossRepeatCommandPrograms.Einverted,
        ["dottup"] = EmbossRepeatCommandPrograms.Dottup,
        ["dotpath"] = EmbossRepeatCommandPrograms.Dotpath,
        ["polydot"] = EmbossRepeatCommandPrograms.Polydot,
        ["wordmatch"] = EmbossRepeatCommandPrograms.Wordmatch,
        ["seqmatchall"] = EmbossRepeatCommandPrograms.SeqMatchAll,
        ["etandem"] = EmbossRepeatCommandPrograms.Etandem,
        ["equicktandem"] = EmbossRepeatCommandPrograms.Equicktandem,
    };

    /// <summary>The programs of this assembly that can be run.</summary>
    public static IReadOnlyCollection<string> ProgramNames => Programs.Keys;

    /// <summary>Runs <paramref name="program"/> with the arguments of its command line; <paramref name="files"/> are the files the program may read, by name.</summary>
    /// <exception cref="ArgumentException">An unknown program, or a qualifier the library would refuse.</exception>
    /// <exception cref="InvalidOperationException">The input is one on which the reference program dies by a fault.</exception>
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files) => Run(program, args, files, new EmbossRunEnvironment());

    /// <summary>Runs <paramref name="program"/> with the clock of <paramref name="environment"/>.</summary>
    public static EmbossRunResult Run(string program, IReadOnlyList<string> args, IReadOnlyDictionary<string, string> files, EmbossRunEnvironment environment) =>
        EmbossProgramRunner.Run(Programs, program, args, files, environment);
}
