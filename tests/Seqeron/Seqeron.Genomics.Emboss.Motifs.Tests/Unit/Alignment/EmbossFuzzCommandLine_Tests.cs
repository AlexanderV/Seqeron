// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.Motifs;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP112r2 (F468, F469): the command lines of fuzznuc / fuzzpro / fuzztran through the shared ACD runner. The expected texts are what the installed EMBOSS 6.6.0 programs print
/// (every case run with <c>-auto -stdout -rformat excel</c>); the whole sets (>= 200 rows per group) are in the oracle tests of Seqeron.Genomics.Emboss.SequenceFormats.Tests.
/// </summary>
[TestFixture]
public class EmbossFuzzCommandLine_Tests
{
    private static (int Rc, string Out, string Err) Run(string program, params string[] args)
    {
        var r = EmbossMotifProgramRunner.Run(program, [.. args, "-auto", "-stdout", "-rformat", "excel"], new Dictionary<string, string>());
        return (r.ExitCode, r.Stdout, r.Stderr);
    }

    private const string Head = "SeqName\tStart\tEnd\tScore\tStrand\tPattern\tMismatch\n";

    [Test]
    public void Fuzzpro_RangeElement_ListsEveryLengthOfAStart_TheDfaSearchOfEmbPatMatchFindAll()
    {
        var (rc, o, e) = Run("fuzzpro", "asis::MKVVAVLVVVQ", "-pattern", "V(1,3)");
        Assert.That(rc, Is.EqualTo(0));
        Assert.That(e, Is.EqualTo(""));
        Assert.That(o, Is.EqualTo(Head + "asis\t10\t10\t1\t+\tpattern:V(1,3)\t.\nasis\t9\t9\t1\t+\tpattern:V(1,3)\t.\nasis\t9\t10\t2\t+\tpattern:V(1,3)\t.\nasis\t8\t8\t1\t+\tpattern:V(1,3)\t.\n"
            + "asis\t8\t9\t2\t+\tpattern:V(1,3)\t.\nasis\t8\t10\t3\t+\tpattern:V(1,3)\t.\nasis\t6\t6\t1\t+\tpattern:V(1,3)\t.\nasis\t4\t4\t1\t+\tpattern:V(1,3)\t.\nasis\t3\t3\t1\t+\tpattern:V(1,3)\t.\nasis\t3\t4\t2\t+\tpattern:V(1,3)\t.\n"));
    }

    [Test]
    public void Fuzznuc_PeriodInTheMiddleOfThePattern_IsDroppedLikeTheInstalledProgram()
    {
        var (rc, o, _) = Run("fuzznuc", "asis::AAGAATTCAA", "-pattern", "GA.ATTC");
        Assert.That(rc, Is.EqualTo(0));
        Assert.That(o, Is.EqualTo(Head + "asis\t3\t8\t6\t+\tpattern:GA.ATTC\t.\n"));
    }

    [Test]
    public void Fuzznuc_MismatchesAsManyAsThePatternElements_IsTheFatalErrorOfEmbPatCompileII()
    {
        var (rc, o, e) = Run("fuzznuc", "asis::AAGAATTCAA", "-pattern", "R", "-pmismatch", "1");
        Assert.That(rc, Is.EqualTo(1));
        Assert.That(o, Is.EqualTo(""));
        Assert.That(e, Does.Contain("embPatCompileII: Mismatches (1) must be less than the real pattern length (1)"));
    }

    [Test]
    public void Fuzznuc_MissingBracket_IsAWarningAndTheReportIsEmpty()
    {
        var (rc, o, e) = Run("fuzznuc", "asis::AAGAATTCAA", "-pattern", "A[C");
        Assert.That(rc, Is.EqualTo(0));
        Assert.That(o, Is.EqualTo(""));
        Assert.That(e, Is.EqualTo("Warning: Illegal pattern. Missing ']'\nWarning: No hits in output report file 'stdout'\n"));
    }

    [Test]
    public void Fuzzpro_AminoAnchor_IsKept()
    {
        var (_, o, _) = Run("fuzzpro", "asis::MKVVAVLVVVQ", "-pattern", "<MKV");
        Assert.That(o, Is.EqualTo(Head + "asis\t1\t3\t3\t+\tpattern:<MKV\t.\n"));
    }

    [Test]
    public void Fuzznuc_Complement_ListsTheForwardHitsThenTheReverseStrand()
    {
        var (_, o, _) = Run("fuzznuc", "asis::AAGAATTCAAGAATTC", "-pattern", "GAATTC", "-complement");
        Assert.That(o, Is.EqualTo(Head + "asis\t3\t8\t6\t+\tpattern:GAATTC\t.\nasis\t11\t16\t6\t+\tpattern:GAATTC\t.\nasis\t3\t8\t6\t-\tpattern:GAATTC\t.\nasis\t11\t16\t6\t-\tpattern:GAATTC\t.\n"));
    }

    private static (int Rc, string Out, string Err) RunFiles(string program, Dictionary<string, string> files, params string[] args)
    {
        var r = EmbossMotifProgramRunner.Run(program, [.. args, "-auto", "-stdout", "-rformat", "excel"], files);
        return (r.ExitCode, r.Stdout, r.Stderr);
    }

    [Test]
    public void PatternList_RefusedPatternAtTheEnd_StepsTheIteratorBack_TheNeighbourIsSearchedAgain()
    {
        // ajPatlistSeqRemoveCurrent: ajListIterRemove then ajListIterGetBack: the pattern in front of the removed one is returned a second time
        var (rc, o, e) = RunFiles("fuzznuc", new() { ["n.fa"] = ">n\nGAATTC\n", ["p.txt"] = "GAATTC\nA[C\n" }, "n.fa", "-pattern", "@p.txt", "-pformat", "simple");
        Assert.That(rc, Is.EqualTo(0));
        Assert.That(e, Is.EqualTo("Warning: Illegal pattern. Missing ']'\n"));
        Assert.That(o, Is.EqualTo(Head + "n\t1\t6\t6\t+\tpattern1:GAATTC\t.\nn\t1\t6\t6\t+\tpattern1:GAATTC\t.\n"));
    }

    [Test]
    public void PatternList_RefusedPatternAtTheStart_IsRemovedWithoutAStepBack()
    {
        var (_, o, e) = RunFiles("fuzznuc", new() { ["n.fa"] = ">n\nGAATTC\n", ["p.txt"] = "A[C\nGAATTC\n" }, "n.fa", "-pattern", "@p.txt", "-pformat", "simple");
        Assert.That(e, Is.EqualTo("Warning: Illegal pattern. Missing ']'\n"));
        Assert.That(o, Is.EqualTo(Head + "n\t1\t6\t6\t+\tpattern2:GAATTC\t.\n"));
    }

    [Test]
    public void PatternList_RefusedFirstAndThird_SearchesTheSecondTwice()
    {
        var (_, o, e) = RunFiles("fuzzpro", new() { ["q.fa"] = ">q\nMKSLS\n", ["p.txt"] = "P3G\nS\nV3\n" }, "q.fa", "-pattern", "@p.txt", "-pformat", "simple");
        Assert.That(e, Is.EqualTo("Warning: Illegal character '3'\nWarning: Illegal character '3'\n"));
        Assert.That(o, Is.EqualTo(Head + "q\t3\t3\t1\t+\tpattern2:S\t.\nq\t5\t5\t1\t+\tpattern2:S\t.\nq\t3\t3\t1\t+\tpattern2:S\t.\nq\t5\t5\t1\t+\tpattern2:S\t.\n"));
    }

    [Test]
    public void Fuzzpro_ReportFormatOfNucleotidesOnly_StopsAfterTheFirstTableAndNamesTheErrorOnce()
    {
        // fuzzpro.c: writeok = ajReportWrite(...) is the condition of the loop: the second sequence is not searched and the error is printed once
        var r = EmbossMotifProgramRunner.Run("fuzzpro", ["q.fa", "-pattern", "S", "-rformat", "genbank", "-auto", "-stdout"], new Dictionary<string, string> { ["q.fa"] = ">q\nMKSLS\n>r\nSSS\n" });
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Stdout, Is.EqualTo(""));
        Assert.That(r.Stderr, Is.EqualTo("Error: Report format 'genbank' not supported for protein sequences\nWarning: No hits in output report file 'stdout'\n"));
    }
}
