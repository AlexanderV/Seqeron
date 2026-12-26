// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP112u (F477; R15-12n / R15-12o / R15-12t2): the ACD parser (<see cref="AcdFile"/>) against the installed ACD files of EMBOSS 6.6.0. The files are NOT part of the repository (third-party prose, owner decision O-15):
/// the test reads them from the installed EMBOSS data path and is skipped with a message when the path does not exist.
/// </summary>
[TestFixture]
public class EmbossAcdFile_Tests
{
    public const string InstalledAcd = "/usr/share/EMBOSS/acd/";

    public static IEnumerable<string> Programs() => EmbossAcdProfiles.ProgramNamesForTests;

    [TestCaseSource(nameof(Programs))]
    public void InstalledFile_ParsedStructure_EqualsTheGeneratedProfile(string program)
    {
        string path = InstalledAcd + program + ".acd";
        if (!File.Exists(path))
            Assert.Ignore($"The installed ACD file {path} is not available (EMBOSS 6.6.0 is not installed): the parser is tested against the synthetic ACD files and the stored oracle rows.");
        var file = AcdFile.Parse(program, File.ReadAllText(path, System.Text.Encoding.Latin1), InstalledAcd + program + ".acd");
        var made = AcdProfile.Parse(program, file.ProfileTable());
        var expected = EmbossAcdProfiles.Get(program);
        Assert.That(made.List.Select(i => $"{i.Name}/{i.PNum}/{i.IsParam}/{(i.Type == "list" ? "menu" : i.Type)}/{i.Master?.Name}/{i.General}"), Is.EqualTo(expected.List.Select(i => $"{i.Name}/{i.PNum}/{i.IsParam}/{(i.Type == "list" ? "menu" : i.Type)}/{i.Master?.Name}/{i.General}")));
        Assert.That(made.Order.Select(e => $"{e.Name}/{e.PNum}"), Is.EqualTo(expected.Order.Select(e => $"{e.Name}/{e.PNum}")));
        Assert.That(made.Lines.OrderBy(k => k.Key, StringComparer.Ordinal), Is.EqualTo(expected.Lines.OrderBy(k => k.Key, StringComparer.Ordinal)));
        Assert.That(made.Hidden.OrderBy(k => k, StringComparer.Ordinal), Is.EqualTo(expected.Hidden.OrderBy(k => k, StringComparer.Ordinal)));
        Assert.That(file.ParamCount, Is.EqualTo(expected.ParamCount));
    }
}
