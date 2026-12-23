// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of the tests of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// Owner decision O-15: the text of the ACD files of the reference programs is third-party prose and is not stored. The oracle rows of a run with the INSTALLED ACD file hold the hash, the length, the number of lines and the class of
/// its error stream; the test reads the files from the installation of the reference programs (skipped, with the message, when the installation is not on the machine). Shared with the test project of
/// Seqeron.Genomics.Emboss.ProgressiveAlignment (B09 WP112x).
/// </summary>
internal static class EmbossInstalledAcd
{
    private const string Directory = "/usr/share/EMBOSS/acd";

    /// <summary>The installed ACD file of the program and the two files the library reads next to it, under <c>acd/</c>.</summary>
    public static void AddFiles(Dictionary<string, string> files, string program)
    {
        string path = Path.Combine(Directory, program + ".acd");
        if (!File.Exists(path))
            Assert.Ignore($"The installation of the reference programs ({Directory}) is not on this machine: the ACD files of the installed programs are third-party text that is not part of the repository (owner decision O-15), the rows of this set need them.");
        files["acd/" + program + ".acd"] = File.ReadAllText(path);
        files["acd/codes.english"] = File.ReadAllText(Path.Combine(Directory, "codes.english"));
        files["acd/knowntypes.standard"] = File.ReadAllText(Path.Combine(Directory, "knowntypes.standard"));
    }

    /// <summary>The empty string when the error stream equals the recorded one by length and SHA-256, else what differs.</summary>
    public static string StreamDifference(string stderr, JsonElement row)
    {
        byte[] bytes = System.Text.Encoding.UTF8.GetBytes(stderr);
        string sha = Convert.ToHexStringLower(System.Security.Cryptography.SHA256.HashData(bytes));
        if (bytes.Length == row.GetProperty("err_len").GetInt32() && sha == row.GetProperty("err_sha256").GetString())
            return "";
        string head = stderr.Length > 160 ? stderr[..160] : stderr;
        return $"the error stream has {bytes.Length} bytes and {stderr.Count(c => c == '\n')} lines (SHA-256 {sha[..12]}), the recorded one {row.GetProperty("err_len").GetInt32()} bytes, {row.GetProperty("err_lines").GetInt32()} lines, class {row.GetProperty("err_class").GetString()}; it begins '{head.Replace("\n", "|")}' (checked against the installed ACD file)";
    }
}
