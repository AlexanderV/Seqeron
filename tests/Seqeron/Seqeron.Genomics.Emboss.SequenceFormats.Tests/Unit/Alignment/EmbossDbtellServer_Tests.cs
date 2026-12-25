// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;
using NUnit.Framework;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP113c (R15-13c): <c>dbtell -server</c> of a defined server and the location of the installation files the caller supplies. The expected texts are what the installed EMBOSS 6.6.0 writes for the same files (the work directory is
/// <c>&lt;WORK&gt;</c>); the runs of the set itself are in emboss_prog_dbtell.server_oracle.jsonl.gz (EmbossPrograms_Oracle_Tests).
/// </summary>
[TestFixture]
public class EmbossDbtellServer_Tests
{
    private static EmbossRunResult Run(Dictionary<string, string> files, IReadOnlyDictionary<string, string>? installation, params string[] args) =>
        EmbossProgramRunner.Run("dbtell", args, files, new EmbossRunEnvironment { InstallationFiles = installation });

    [Test]
    public void UserServer_ReadsTheCacheOfTheUserWithoutTheInstallation()
    {
        var files = new Dictionary<string, string>
        {
            [".embossrc"] = "SERVER mysrv [ type: N method: ensembl comment: \"our own server\" url: \"http://example.org/mysrv\" ]\nALIAS mine genesdb\n",
            [".embossdata/server.mysrv"] = "# server.mysrv 2024-05-01\nDBNAME genesdb [ format: fasta release: \"2.0\" ]\n",
        };

        var r = Run(files, null, "-database", "genesdb", "-server", "mysrv", "-full", "-outfile", "stdout");

        Assert.That(r.ExitCode, Is.Zero);
        Assert.That(r.Stderr, Is.Empty);
        Assert.That(r.Stdout, Is.EqualTo("# genesdb is defined in <WORK>/.embossdata/server.mysrv\n# access levels id: Yes query: Yes all: No\n\nDBNAME genesdb [\n   format:         \"fasta\"\n   method:         \"ensembl\"\n   type:           \"N\"\n   comment:        \"our own server\"\n   release:        \"2.0\"\n   url:            \"http://example.org/mysrv\"\n]\n\nALIAS mine genesdb\n"));
    }

    [Test]
    public void StandardServer_ReadsTheCacheOfTheInstallationThatTheCallerSupplies()
    {
        var installation = new Dictionary<string, string> { ["server.ensembl"] = "# server.ensembl 2024-05-01\nDBNAME cow_dna [ type: N method: ensembl ]\n" };

        var r = Run([], installation, "-database", "cow_dna", "-server", "ensembl", "-outfile", "stdout");

        Assert.That(r.Stderr, Is.Empty);
        Assert.That(r.Stdout, Does.StartWith("# cow_dna is defined in /usr/share/EMBOSS/server.ensembl\n# access levels id: Yes query: Yes all: No\n\nDBNAME cow_dna [\n   format:         \"ensembl\"\n   method:         \"ensembl\"\n   type:           \"N\"\n"));
        Assert.That(r.Stdout, Does.EndWith("   identifier:     \"id\"\n   url:            \"mysql://anonymous@ensembldb.ensembl.org:5306/\"\n]\n"));
    }

    [Test]
    public void StandardServer_WithoutTheInstallationFilesIsRefused()
    {
        var e = Assert.Throws<NotSupportedException>(() => Run([], null, "-database", "cow_dna", "-server", "ensembl", "-outfile", "stdout"));

        Assert.That(e!.Message, Does.Contain("/usr/share/EMBOSS/server.ensembl").And.Contain(nameof(EmbossRunEnvironment.InstallationFiles)));
    }

    [Test]
    public void StandardServer_WithAnInstallationWithoutItsCacheHasNoDatabases()
    {
        var r = Run([], new Dictionary<string, string>(), "-database", "nosuchdb", "-server", "ensembl", "-outfile", "stdout");

        Assert.That(r.Stderr, Is.EqualTo("Warning: Server 'ensembl' has no databases\n"));
        Assert.That(r.Stdout, Is.Empty);
    }

    [TestCase("DBNAME zz ]", "Error: unknown format '' for 'zz:abc' type '<null>'\n\n")]
    [TestCase("DBNAME zz [ method: direct format: fasta ]", "Error: Database zz format(s) 'fasta' do not support datatype '<null>'\n")]
    [TestCase("DBNAME zz [ type: N ]", "Error: unknown format '' for 'zz:abc' type 'Nucleotide'\n\n")]
    public void DatabaseWithoutType_IsNamedAsTheReferenceNamesIt(string definition, string message)
    {
        var files = new Dictionary<string, string> { [".embossrc"] = definition + "\n" };

        var r = EmbossProgramRunner.Run("seqret", ["zz:abc", "stdout"], files);

        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo(message + "Error: Unable to read sequence 'zz:abc'\nDied: seqret terminated: Bad value for '-sequence' with -auto defined\n"));
    }

    // what the program writes for an executable script ./mk in the work directory that prints the three definitions
    [Test]
    public void IncludeOfACommand_ReadsWhatTheCallerSaysItWrites()
    {
        var files = new Dictionary<string, string> { [".embossrc"] = "INCLUDE ./mk|\nINCLUDE ./mk|\n" };
        var environment = new EmbossRunEnvironment
        {
            CommandOutputs = new Dictionary<string, string> { ["./mk"] = "DBNAME pipedb [ type: N method: direct format: fasta comment: fromcmd ]\nDBNAME bad [ nosuch: 1 ]\nALIAS al pipedb\n" },
        };

        var r = EmbossProgramRunner.Run("dbtell", ["-database", "al", "-outfile", "stdout"], files, environment);

        const string Warnings = "Warning: ./mk|: bad attribute 'nosuch' for database 'bad'\nWarning: ./mk|: unexpected token '1' for database 'bad'\n";
        Assert.That(r.ExitCode, Is.Zero);
        Assert.That(r.Stderr, Is.EqualTo(Warnings + Warnings));
        Assert.That(r.Stdout, Is.EqualTo("# al is an alias for pipedb defined in mk|\n# access levels id: Yes query: Yes all: Yes\n\nDBNAME pipedb [\n   format:         \"fasta\"\n   method:         \"direct\"\n   type:           \"N\"\n   comment:        \"fromcmd\"\n]\n"));
    }

    [Test]
    public void IncludeOfACommandThatMayRun_IsRefusedWithoutItsOutput()
    {
        var files = new Dictionary<string, string> { [".embossrc"] = "INCLUDE mk|\n" };

        var e = Assert.Throws<NotSupportedException>(() => EmbossProgramRunner.Run("dbtell", ["-database", "al", "-outfile", "stdout"], files));

        Assert.That(e!.Message, Does.Contain("'mk'").And.Contain(nameof(EmbossRunEnvironment.CommandOutputs)));
    }

    // an input name that ends with '|' is read the same way (the program: seqret 'cat s.fa|' stdout)
    [Test]
    public void InputOfACommand_ReadsWhatTheCallerSaysItWrites()
    {
        var environment = new EmbossRunEnvironment { CommandOutputs = new Dictionary<string, string> { ["cat s.fa"] = ">a\nACGTACGT\n" } };

        var r = EmbossProgramRunner.Run("seqret", ["cat s.fa|", "stdout"], new Dictionary<string, string>(), environment);

        Assert.That(r.Stderr, Is.Empty);
        Assert.That(r.Stdout, Is.EqualTo(">a\nACGTACGT\n"));
    }

    // the site's configuration file is a file of the installation: the program reads it between emboss.standard and the user's file
    [Test]
    public void SiteConfigurationFile_IsReadFromTheInstallationFilesOfTheCaller()
    {
        var installation = new Dictionary<string, string>
        {
            ["emboss.default"] = "DBNAME sitedb [ type: N method: direct format: fasta comment: \"of the site\" ]\nDBNAME bad1 [ nosuch: 1 ]\nALIAS al sitedb\n",
        };

        var r = Run([], installation, "-database", "al", "-full", "-outfile", "stdout");

        Assert.That(r.ExitCode, Is.Zero);
        Assert.That(r.Stderr, Is.EqualTo("Warning: /usr/share/EMBOSS/emboss.default: bad attribute 'nosuch' for database 'bad1'\nWarning: /usr/share/EMBOSS/emboss.default: unexpected token '1' for database 'bad1'\n"));
        Assert.That(r.Stdout, Is.EqualTo("# al is an alias for sitedb defined in global\n# access levels id: Yes query: Yes all: Yes\n\nDBNAME sitedb [\n   format:         \"fasta\"\n   method:         \"direct\"\n   type:           \"N\"\n   comment:        \"of the site\"\n]\n\nALIAS al sitedb\n"));
    }
}
