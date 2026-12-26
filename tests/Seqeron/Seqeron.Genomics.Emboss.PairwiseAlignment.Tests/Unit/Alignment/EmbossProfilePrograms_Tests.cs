// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.PairwiseAlignment;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP111, F439, R15-11): the profile programs <c>prophecy</c>, <c>profit</c> and <c>prophet</c> of EMBOSS 6.6.0. The byte-for-byte equality with the installed programs on 320 runs each is
/// tested by <c>EmbossPrograms_Oracle_Tests</c> (SequenceFormats.Tests, emboss_prog_prophecy / profit / prophet oracle); these tests lock values that can be checked by hand.
/// Alignment ACD / ACE: column 1 holds A twice, column 2 C twice, column 3 D once and E once; the simple profile is the table of counts, its Maximum score is the sum of the highest counts 2 + 2 + 1 = 5 and
/// its consensus takes the first of the tied residues (D).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class EmbossProfilePrograms_Tests
{
    private static readonly EmbossRunEnvironment Env = new(new DateTime(2002, 11, 15, 3, 26, 53, DateTimeKind.Utc));
    private const string Alignment = ">a\nACD\n>b\nACE\n";

    private static EmbossRunResult Run(string program, IEnumerable<string> args, Dictionary<string, string> files) => EmbossPairwiseProgramRunner.Run(program, [.. args], files, Env);

    private static string Prophecy(string type)
    {
        var r = Run("prophecy", ["-sequence", "aln.fa", "-type", type, "-name", "tiny", "-outfile", "stdout"], new() { ["aln.fa"] = Alignment });
        Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
        return r.Stdout;
    }

    [Test]
    public void Prophecy_SimpleProfile_IsTheTableOfCounts()
    {
        string text = Prophecy("F");
        string[] lines = text.Split('\n');
        Assert.Multiple(() =>
        {
            Assert.That(lines[3], Is.EqualTo("Simple"));
            Assert.That(lines[4], Is.EqualTo("Name\t\ttiny"));
            Assert.That(lines[5], Is.EqualTo("Length\t\t3"));
            Assert.That(lines[6], Is.EqualTo("Maximum score\t5"));
            Assert.That(lines[7], Is.EqualTo("Thresh\t\t75"));
            Assert.That(lines[8], Is.EqualTo("Consensus\tACD"));
            Assert.That(lines[9], Is.EqualTo("2  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  "));
            Assert.That(lines[10], Is.EqualTo("0  0  2  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  "));
            Assert.That(lines[11], Is.EqualTo("0  0  0  1  1  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  0  "));
        });
    }

    [Test]
    public void Profit_SimpleProfile_FindsTheWindowWithTheMaximumScore()
    {
        var files = new Dictionary<string, string> { ["prof.dat"] = Prophecy("F"), ["q.fa"] = ">q\nWWACDWW\n" };
        var r = Run("profit", ["-infile", "prof.dat", "-sequence", "q.fa", "-outfile", "stdout"], files);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(r.Stdout, Is.EqualTo("# PROF scan using simple frequency matrix tiny\n# Scores >= threshold 75 (max score 5)\n#\nq 3 Percentage: 100\n"));
        });
    }

    [Test]
    public void Prophet_AlignsTheConsensusOfAGribskovProfileToTheSequence()
    {
        var files = new Dictionary<string, string> { ["prof.dat"] = Prophecy("G"), ["q.fa"] = ">q\nWWACDWW\n" };
        var r = Run("prophet", ["-infile", "prof.dat", "-sequence", "q.fa", "-outfile", "stdout", "-aformat", "fasta"], files);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(r.Stdout, Does.Contain(">tiny\nACD\n"));
            Assert.That(r.Stdout, Does.Contain(">q\nACD\n"));
        });
    }

    [Test]
    public void Prophet_SimpleProfile_IsRefusedByTheProgram()
    {
        var files = new Dictionary<string, string> { ["prof.dat"] = Prophecy("F"), ["q.fa"] = ">q\nWWACDWW\n" };
        var r = Run("prophet", ["-infile", "prof.dat", "-sequence", "q.fa", "-outfile", "stdout"], files);
        Assert.That(r.ExitCode, Is.Not.EqualTo(0));
    }

    [Test]
    public void Prophecy_SimpleProfileOfOneSequence_Dies()
    {
        var r = Run("prophecy", ["-sequence", "one.fa", "-type", "F", "-outfile", "stdout"], new() { ["one.fa"] = ">a\nACD\n" });
        Assert.That(r.ExitCode, Is.Not.EqualTo(0));
    }

    [Test]
    public void Prophecy_HexadecimalGapPenalty_IsReadAsStrtodReadsIt()
    {
        // acdSetFloat uses strtod: 0x10 is 16; the penalty is stored with two decimals in the profile
        var r = Run("prophecy", ["-sequence", "aln.fa", "-type", "G", "-name", "tiny", "-open", "0x10", "-outfile", "stdout"], new() { ["aln.fa"] = Alignment });
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(r.Stdout, Does.Contain("Gap_open\t16.00\n"));
        });
    }
}
