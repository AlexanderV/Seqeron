// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;
using NUnit.Framework;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP113d (R15-13d): a database of the user that replaces the catalogue <c>edam</c> or <c>drcat</c>, where the port cannot compare with the installed program: files of the installation that the caller supplies and the refusals.
/// The runs that equal the installed program are in the sets <c>*.catalogue</c> (EmbossPrograms_Oracle_Tests).
/// </summary>
[TestFixture]
public class EmbossCatalogueDatabase_Tests
{
    private const string OwnOntology = "format-version: 1.2\n\n[Term]\nid: EDAM_data:0849\nname: zzword\n\n";

    private static Dictionary<string, string> Definition(string attributes) => new()
    {
        [".embossrc"] = "DBNAME edam [\n  type: \"obo\"\n  format: \"obo\"\n  fields: \"id acc nam\"\n  " + attributes + "\n]\n",
    };

    private static EmbossRunResult Find(Dictionary<string, string> files, IReadOnlyDictionary<string, string>? installation = null) =>
        EmbossProgramRunner.Run("drfinddata", ["-query", "zzword", "-nosubclasses", "-oformat", "list", "-outfile", "stdout"], files, new EmbossRunEnvironment { InstallationFiles = installation });

    [TestCase("my.obo")]
    [TestCase("my*.obo")]
    public void OntologyFileOfTheInstallation_IsReadFromTheCaller(string filename)
    {
        var files = Definition("method: \"direct\"\n  directory: \"$emboss_standard/data/OBO\"\n  filename: \"" + filename + "\"");
        var ofTheRun = Definition("method: \"direct\"\n  directory: \".\"\n  filename: \"" + filename + "\"");
        ofTheRun["my.obo"] = OwnOntology;

        var given = Find(files, new Dictionary<string, string> { ["data/OBO/my.obo"] = OwnOntology });

        Assert.That(given.Stdout, Is.Not.Empty.And.EqualTo(Find(ofTheRun).Stdout));
        Assert.That(given.Stderr, Is.Empty);
    }

    [TestCase("method: \"direct\"\n  directory: \"$emboss_standard/data/OBO\"\n  filename: \"so.obo\"", "data/OBO/so.obo")]
    [TestCase("method: \"emboss\"\n  dbalias: \"so\"\n  indexdirectory: \"$emboss_standard/index\"\n  directory: \".\"", "index/so.")]
    public void FileOfTheInstallationThatIsNotGiven_IsRefused(string attributes, string file)
    {
        var e = Assert.Throws<NotSupportedException>(() => Find(Definition(attributes)));

        Assert.That(e!.Message, Does.Contain(file).And.Contain(nameof(EmbossRunEnvironment.InstallationFiles)));
    }

    [TestCase("dbfetch")]
    [TestCase("srswww")]
    [TestCase("seqhound")]
    [TestCase("mrs")]
    [TestCase("mrs3")]
    [TestCase("mrs4")]
    [TestCase("url")]
    public void DatabaseOfAServerWithoutAReply_IsRefused(string method)
    {
        var e = Assert.Throws<NotSupportedException>(() => Find(Definition("method: \"" + method + "\"\n  url: \"http://example.org/db?q=%s\"")));

        Assert.That(e!.Message, Does.Contain("server").And.Contain("edam"));
    }

    [Test]
    public void DatabaseOfTheNcbiServerWithoutAReply_IsRefused()
    {
        var e = Assert.Throws<NotSupportedException>(() => Find(Definition("method: \"entrez\"")));

        Assert.That(e!.Message, Does.Contain("entrez"));
    }

    // B09 WP113e: the index is read; a configuration that names no primary namespace ends the installed program with SIGFPE (a record size of 0), as measured
    [Test]
    public void ObdaIndexWithoutAPrimaryNamespace_IsRefusedAsAFaultOfTheProgram()
    {
        var files = Definition("method: \"obda\"\n  indexdirectory: \"idx\"\n  directory: \".\"");
        files["idx/config.dat"] = "index\tflat/1\n";

        var e = Assert.Throws<InvalidOperationException>(() => Find(files));

        Assert.That(e!.Message, Does.Contain("OBDA").And.Contain("primary namespace"));
    }
}
