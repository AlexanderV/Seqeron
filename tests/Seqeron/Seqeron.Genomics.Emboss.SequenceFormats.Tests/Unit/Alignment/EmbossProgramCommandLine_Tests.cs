// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP112l (F458, R15-12l): the errors of the command line of an EMBOSS program that the ACD library reports before the program starts (<c>acdArgsScan</c>, <c>acdArgsParse</c>): the program dies with a message on the error
/// stream and the status 1 (the port used to throw <see cref="ArgumentException"/>). The texts are those of the installed EMBOSS 6.6.0 programs (the oracle sets <c>acdcmd_*</c> of EmbossPrograms_Oracle_Tests compare 1 000 runs of
/// 73 programs byte for byte).
/// </summary>
[TestFixture]
public class EmbossProgramCommandLine_Tests
{
    private static readonly IReadOnlyDictionary<string, string> Input = new Dictionary<string, string> { ["in.fa"] = ">a\nACGTACGTAC\n>b\nGGGTTTAAAC\n" };

    private static EmbossRunResult Run(params string[] args) => EmbossProgramRunner.Run("revseq", args, Input);

    [Test]
    public void UnknownQualifier_DiesWithStatusOne()
    {
        var r = Run("-sequence", "in.fa", "-outseq", "stdout", "-nothere");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Died: Unknown qualifier -nothere\n"));
        Assert.That(r.Stdout, Is.Empty);
        Assert.That(r.Files, Is.Empty);
    }

    [Test]
    public void AmbiguousAbbreviation_WarnsThenDies()
    {
        var r = Run("-sequence", "in.fa", "-outseq", "stdout", "-sbe", "2");
        Assert.That(r.ExitCode, Is.EqualTo(0), "a unique abbreviation of -sbegin is accepted");
        r = Run("-sequence", "in.fa", "-outseq", "stdout", "-s", "1");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Warning: ambiguous qualifier 's' ("));
        Assert.That(r.Stderr, Does.EndWith("Died: Unknown qualifier -s\n"));
    }

    [Test]
    public void MissingValue_Dies()
    {
        var r = Run("-sequence", "in.fa", "-outseq");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Died: Value required for '-outseq'\n"));
        r = Run("-sequence", "in.fa", "-sbegin", "-send", "3");
        Assert.That(r.Stderr, Is.EqualTo("Died: Value required for '-sbegin' before '-send'\n"));
    }

    [Test]
    public void NoPrefix_WithValueOrOnQualifierWithoutNullOk_Dies()
    {
        var r = Run("-sequence", "in.fa", "-outseq", "stdout", "-nosbegin", "3");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.Contain("Died: "));
    }

    [Test]
    public void TooManyParameters_IsAnErrorNotADeath()
    {
        var r = Run("in.fa", "stdout", "extra", "more");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Error: Argument 'extra' : Too many parameters"));
        Assert.That(r.Stderr, Does.Not.Contain("Died:"));
    }

    [Test]
    public void BadValue_NamesTheQualifier()
    {
        var r = Run("-sequence", "in.fa", "-outseq", "stdout", "-sbegin", "x");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Error: Invalid integer value 'x'\nDied: revseq terminated: Bad value for '-sbegin' with -auto defined\n"));
    }

    [Test]
    public void Version_PrintsTheVersionOnTheErrorStream_WhateverElseIsGiven()
    {
        var r = Run("-nothere", "-version");
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stderr, Is.EqualTo("EMBOSS:6.6.0.0\n"));
        Assert.That(r.Stdout, Is.Empty);
    }

    [Test]
    public void MessageFlags_SwitchTheLinesOff()
    {
        var r = Run("-sequence", "in.fa", "-outseq", "stdout", "-nothere", "-nodie");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.Empty, "-nodie drops the 'Died:' line");
    }

    [Test]
    public void Stdout_SendsTheFirstOutputToTheStandardOutput()
    {
        var r = Run("-sequence", "in.fa", "-stdout");
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stdout, Does.StartWith(">a"));
    }

    [Test]
    public void UnknownProgram_StillThrows()
    {
        Assert.Throws<ArgumentException>(() => EmbossProgramRunner.Run("noprogram", ["-x"], Input));
    }
}
