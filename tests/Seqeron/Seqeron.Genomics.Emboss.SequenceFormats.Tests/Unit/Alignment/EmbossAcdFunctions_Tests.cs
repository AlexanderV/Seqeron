// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP112r (R15-12t): the functions <c>@(...)</c> and the values <c>$(item)</c> / <c>$(item.attribute)</c> of the ACD expressions. The expected texts were measured on the installed EMBOSS 6.6.0 programs
/// (the sets <c>acdfun_*</c> of EmbossPrograms_Oracle_Tests compare the runs of 13 programs byte for byte).
/// </summary>
[TestFixture]
public class EmbossAcdFunctions_Tests
{
    private static readonly IReadOnlyDictionary<string, string> Input = new Dictionary<string, string> { ["s.fa"] = ">a\nACGTACGTAC\n>b\nGGGTTTAAAC\n" };

    private static string Eval(string text, out List<string> warnings)
    {
        var w = new List<string>();
        string result = EmbossAcdFunctions.Resolve(text, w.Add, _ => null);
        warnings = w;
        return result;
    }

    [TestCase("2+3", "5")]
    [TestCase(" 7 - 10 ", "-3")]
    [TestCase("6*7", "42")]
    [TestCase("7/2", "3")]
    [TestCase("7.0/2.0", "3.500000")]
    [TestCase("0.5+0.25", "0.750000")]
    [TestCase("1.0/0.0", "000inf")]
    [TestCase("0.0/0.0", "-000nan")]
    [TestCase("not Y", "N")]
    [TestCase("!no", "Y")]
    [TestCase("3==3", "Y")]
    [TestCase("3.0!=3", "N")]
    [TestCase("abc==ABC", "Y")]
    [TestCase("b>a", "Y")]
    [TestCase("1>2", "N")]
    [TestCase("Y|N", "Y")]
    [TestCase("Y&N", "N")]
    [TestCase("1==1?fasta:embl", "N")]                    // the function equal comes first: "1" against "1?fasta:embl"
    [TestCase("Y?fasta:embl", "fasta")]
    [TestCase("x=={a|b|x}", "N")]                          // the function or comes first: "x=={a" | "b|x}" are no booleans
    [TestCase("x == { a | b | x }", "Y")]
    [TestCase("x != { a | b }", "Y")]
    [TestCase("x=={ a | b", "N")]
    [TestCase("fasta=f:one,fa:two,else:three", "two")]     // no exact label: the last label that is a prefix of the value
    [TestCase("fasta=fasta:one,fa:two", "one")]
    [TestCase("zzz=a:one,else:three", "three")]
    [TestCase("else=else:q,e:r", "q")]
    [TestCase("file:/p/q/My.File.TXT", "file")]
    [TestCase("is:abc", "Y")]
    [TestCase("is:", "N")]
    public void Function_GivesTheTextOfTheReferenceProgram(string expression, string expected)
    {
        Assert.That(Eval(expression, out var warnings), Is.EqualTo(expected));
        Assert.That(warnings, Is.Empty);
    }

    [Test]
    public void Function_NoPattern_IsTheTextItselfWithAWarning()
    {
        Assert.That(Eval("not_a_func", out var warnings), Is.EqualTo("not_a_func"));
        Assert.That(warnings, Is.EqualTo(new[] { "Warning: ACD expression invalid @(not_a_func)" }));
    }

    [Test]
    public void Function_IntegerDivisionByZero_IsRefused()
    {
        Assert.That(() => Eval("3/0", out _), Throws.InstanceOf<InvalidOperationException>());
    }

    [Test]
    public void Variable_ValueOfAnItemThatIsDefined_IsItsValue()
    {
        // the integer qualifier -send, defined before the string -name of descseq
        var r = EmbossProgramRunner.Run("descseq", ["-sequence", "s.fa", "-sbegin", "3", "-send", "@($(sbegin)+4)", "-name", "$(sbegin)-$(send)", "-outseq", "stdout"], Input);
        Assert.That(r.Stdout, Is.EqualTo(">3-7\nGTACG\n"));
    }

    [Test]
    public void Variable_CalculatedAttributesOfTheSequence_AreThoseOfTheFirstSequence()
    {
        var r = EmbossProgramRunner.Run("descseq", ["-sequence", "s.fa", "-name", "$(sequence.length)/$(sequence.begin)/$(sequence.end)/$(sequence.name)/$(sequence.protein)$(sequence.nucleic)$(acdprotein)", "-outseq", "stdout"], Input);
        Assert.That(r.Stdout, Does.StartWith(">10/1/10/a/NYN\nACGTACGTAC\n"));
    }

    [Test]
    public void Variable_Today_IsTheDateOfTheRun()
    {
        var env = new EmbossRunEnvironment(Now: new DateTime(2031, 4, 9, 12, 0, 0, DateTimeKind.Utc));
        var r = EmbossProgramRunner.Run("descseq", ["-sequence", "s.fa", "-name", "$(today)", "-outseq", "stdout"], Input, env);
        Assert.That(r.Stdout, Does.StartWith(">09/04/31\n"));
    }

    [Test]
    public void Variable_ExpressionWithoutPattern_WarnsBeforeTheOutput()
    {
        var r = EmbossProgramRunner.Run("descseq", ["-sequence", "s.fa", "-desc", "x@(foo)y", "-outseq", "stdout"], Input);
        Assert.That(r.Stderr, Is.EqualTo("Warning: ACD expression invalid @(foo)\n"));
        Assert.That(r.Stdout, Does.StartWith(">a xfooy\n"));
    }
}
