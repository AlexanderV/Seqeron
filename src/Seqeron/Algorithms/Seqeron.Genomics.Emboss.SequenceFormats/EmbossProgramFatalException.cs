// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>An EMBOSS 6.6.0 library function stopped the program with <c>ajFatal</c> (B09 WP67, F306): the message is the text of the library, with the source file and the line of the call.</summary>
public sealed class EmbossProgramFatalException(string message) : Exception(message)
{
    /// <summary>The fatal error of reading the directory <paramref name="name"/> as a file: <c>fopen</c> opens a directory, and the first read of it fails (<c>ajfileio.c</c>).</summary>
    public static EmbossProgramFatalException UnreadableDirectory(string name) =>
        new($"\n   EMBOSS An error in ajfileio.c at line 289:\nError reading from file '{name}' ferror:1 21: Is a directory\n");
}

/// <summary>
/// A fatal error of the library while a program reads a further sequence of its input: the run ends at once and what the outputs hold by then stays. It is raised in a command-line run only (a call of the typed API of a program gets the
/// messages in its result).
/// </summary>
public sealed class EmbossStreamFatalException(string message, IReadOnlyList<string> messages) : Exception(message)
{
    /// <summary>The messages the program had printed before the error.</summary>
    public IReadOnlyList<string> Messages { get; } = messages;
}
