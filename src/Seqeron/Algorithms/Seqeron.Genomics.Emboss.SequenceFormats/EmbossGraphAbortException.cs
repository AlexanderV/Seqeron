// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The plplot library stopped the program (<c>plexit</c>: a device that cannot open its file, a font file that is missing, ...): the messages of the library and the standard output and the files
/// the stream had written so far are here (<c>plexit</c> closes the streams, the process ends with status 1). The runner of the programs turns the exception into the result of the run.
/// </summary>
public sealed class EmbossGraphAbortException(string stdout, string stderr, IReadOnlyDictionary<string, string> files) : Exception("The plplot library stopped the program.")
{
    /// <summary>What the program had printed on the standard output.</summary>
    public string Stdout { get; } = stdout;

    /// <summary>What the program had printed on the error stream.</summary>
    public string Stderr { get; } = stderr;

    /// <summary>The files written so far, by name (binary files: one character a byte, Latin-1).</summary>
    public IReadOnlyDictionary<string, string> Files { get; } = files;
}
