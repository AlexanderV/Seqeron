// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.Motifs;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP112, F442-F444, R15-12): <c>showseq</c>, <c>vectorstrip</c> and <c>tfscan</c> of EMBOSS 6.6.0 with the pattern engine (embpat.c) they share.
/// The byte-for-byte equality with the installed programs (420 runs each) is tested by <c>EmbossPrograms_Oracle_Tests</c> (SequenceFormats.Tests, emboss_prog_*_oracle);
/// these tests lock values that can be checked by hand and never print a date.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class EmbossShowseqVectorstripTfscan_Tests
{
    private static readonly EmbossRunEnvironment Env = new(new DateTime(2002, 11, 15, 3, 26, 53, DateTimeKind.Utc));

    private static EmbossRunResult Run(string program, Dictionary<string, string> files, params string[] args) =>
        EmbossMotifProgramRunner.Run(program, args, files, Env);

    // positions: G1 G2 A3 T4 A5 A6 G7 T8 T9 T10 G11 A12 C13 T14 C15 A16 G17 G18 A19 T20 A21 A22 G23 C24 C25 C26
    private const string Promoter = ">p1 promoter\nGGATAAGTTTGACTCAGGATAAGCCC\n";
    private const string Factors = "GATA1 GATAAG ACC1 GATA binding factor 1\n# a comment\nAP1 TGACTCA ACC2 AP-1 like\n";

    private static string[] GffRows(EmbossRunResult r) =>
        [.. r.Files["out.gff"].Split('\n').Where(l => l.StartsWith("p1\t"))];

    [Test]
    public void Tfscan_FindsEverySiteOfEveryFactor_WithItsAccession()
    {
        var r = Run("tfscan", new() { ["in.fa"] = Promoter, ["tf.dat"] = Factors },
            "-sequence", "in.fa", "-menu", "C", "-custom", "tf.dat", "-rformat", "gff", "-outfile", "out.gff");
        string[] rows = GffRows(r);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(rows, Has.Length.EqualTo(3));
            // GATAAG at 2..7 and 18..23, TGACTCA at 10..16 (the hits are listed last found first)
            Assert.That(rows.Count(l => l.Split('\t')[3] == "2" && l.Split('\t')[4] == "7" && l.Contains("ACC1")), Is.EqualTo(1));
            Assert.That(rows.Count(l => l.Split('\t')[3] == "18" && l.Split('\t')[4] == "23" && l.Contains("ACC1")), Is.EqualTo(1));
            Assert.That(rows.Count(l => l.Split('\t')[3] == "10" && l.Split('\t')[4] == "16" && l.Contains("ACC2")), Is.EqualTo(1));
            Assert.That(r.Files["out.gff"], Does.Contain("##sequence-region p1 1 26"));
        });
    }

    [Test]
    public void Tfscan_MismatchAllowsSubstitutions_AndMinlengthDropsTheShortSites()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = ">q\nCCGATCAGCC\n", ["tf.dat"] = "F1 GATAAG A1 factor\n" };
        var exact = Run("tfscan", files, "-sequence", "in.fa", "-menu", "C", "-custom", "tf.dat", "-rformat", "gff", "-outfile", "out.gff");
        var one = Run("tfscan", files, "-sequence", "in.fa", "-menu", "C", "-custom", "tf.dat", "-mismatch", "1", "-rformat", "gff", "-outfile", "out.gff");
        var tooShort = Run("tfscan", files, "-sequence", "in.fa", "-menu", "C", "-custom", "tf.dat", "-mismatch", "1", "-minlength", "7", "-rformat", "gff", "-outfile", "out.gff");
        Assert.Multiple(() =>
        {
            // GATCAG differs from GATAAG at the fourth residue only: positions 3..8
            Assert.That(exact.Files["out.gff"].Split('\n').Count(l => l.StartsWith("q\t")), Is.EqualTo(0));
            Assert.That(one.Files["out.gff"].Split('\n').Where(l => l.StartsWith("q\t")).Select(l => l.Split('\t')[3] + ".." + l.Split('\t')[4]), Is.EqualTo(new[] { "3..8" }));
            Assert.That(tooShort.Files["out.gff"].Split('\n').Count(l => l.StartsWith("q\t")), Is.EqualTo(0));
        });
    }

    [Test]
    public void Tfscan_WithoutTheCustomDataFile_IsRefusedByTheOptionCheck()
    {
        var r = Run("tfscan", new() { ["in.fa"] = Promoter }, "-sequence", "in.fa", "-menu", "C", "-custom", "missing.dat", "-outfile", "out.txt");
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Not.EqualTo(0));
            Assert.That(r.Stderr, Does.Contain("Unable to open data file 'missing.dat' for input"));
        });
    }

    // s1: linker A (ACGTACGTTT) 1..10, insert CCCCAAAAGGGGTTTT 11..26, linker B (GATCGATCGG) 27..36
    private const string Clone = ">s1 demo clone\nACGTACGTTTCCCCAAAAGGGGTTTTGATCGATCGG\n";

    [Test]
    public void Vectorstrip_RemovesTheVectorAtBothEnds()
    {
        var r = Run("vectorstrip", new() { ["in.fa"] = Clone },
            "-sequence", "in.fa", "-noreadfile", "-alinker", "ACGTACGTTT", "-blinker", "GATCGATCGG", "-outfile", "out.txt", "-outseq", "vs.out");
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(r.Files["vs.out"], Does.Contain("CCCCAAAAGGGGTTTT"));
            Assert.That(r.Files["vs.out"], Does.Not.Contain("ACGTACGTTT"));
            Assert.That(r.Files["vs.out"], Does.Not.Contain("GATCGATCGG"));
        });
    }

    [Test]
    public void Vectorstrip_ASequenceWithoutTheVector_IsNotWrittenUnlessAllSequencesIsSet()
    {
        string seqs = Clone + ">s2 none\nCCCCCCCCCCCCCCCCCCCCCC\n";
        string[] common = ["-sequence", "in.fa", "-noreadfile", "-alinker", "ACGTACGTTT", "-blinker", "GATCGATCGG", "-outfile", "out.txt", "-outseq", "vs.out"];
        var only = Run("vectorstrip", new() { ["in.fa"] = seqs }, common);
        var all = Run("vectorstrip", new() { ["in.fa"] = seqs }, [.. common, "-allsequences"]);
        Assert.Multiple(() =>
        {
            Assert.That(only.Files["vs.out"], Does.Not.Contain(">s2"));
            Assert.That(all.Files["vs.out"], Does.Contain(">s2"));
            Assert.That(all.Files["vs.out"], Does.Contain("CCCCCCCCCCCCCCCCCCCCCC"));
        });
    }

    [Test]
    public void Vectorstrip_WithoutAnyUsableVector_Stops()
    {
        var r = Run("vectorstrip", new() { ["in.fa"] = Clone, ["v.txt"] = "bad ..\n" },
            "-sequence", "in.fa", "-vectorsfile", "v.txt", "-outfile", "out.txt", "-outseq", "vs.out");
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Not.EqualTo(0));
            Assert.That(r.Stdout + r.Stderr + string.Join("", r.Files.Values), Does.Contain("No suitable vectors found"));
        });
    }

    // GCG GAT CCA TGA AAG C: frame 1 codons GCG GAT CCA TGA AAG = A D P * K
    private const string Short = ">one\nGCGGATCCATGAAAGC\n";

    [Test]
    public void Showseq_TranslatesTheFrameUnderTheSequence()
    {
        var r = Run("showseq", new() { ["in.fa"] = Short },
            "-sequence", "in.fa", "-format", "0", "-things", "1,S", "-translate", "1-15", "-width", "30", "-outfile", "out.txt");
        string text = r.Files["out.txt"];
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            Assert.That(text, Does.Contain("GCGGATCCATGAAAGC"));
            Assert.That(text, Does.Contain("A  D  P  *  K"), text);
        });
    }

    [Test]
    public void Showseq_MarksTheRestrictionSitesOfOwnEnzymes()
    {
        var r = Run("showseq", new()
        {
            ["in.fa"] = Short,
            ["REBASE/embossre.enz"] = "BamHI\tGGATCC\t6\t2\t0\t1\t5\t0\t0\n",
            ["REBASE/embossre.equ"] = "BamHI BamHI\n",
        }, "-sequence", "in.fa", "-format", "7", "-width", "30", "-outfile", "out.txt");
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(0), r.Stderr);
            // GGATCC sits at 3..8 (G3 G4 A5 T6 C7 C8)
            Assert.That(r.Files["out.txt"], Does.Contain("BamHI"));
        });
    }

    [Test]
    public void Showseq_WithoutAnEquivalenceFile_UsesTheEquivalencesOfTheInstallation()
    {
        // embossre.equ of the installation says "AccEBI BamHI": the enzyme file of the run names the site by the equivalent, the display by the prototype
        string[] common = ["-sequence", "in.fa", "-format", "7", "-width", "30", "-outfile", "out.txt"];
        var files = new Dictionary<string, string> { ["in.fa"] = Short, ["REBASE/embossre.enz"] = "AccEBI\tGGATCC\t6\t2\t0\t1\t5\t0\t0\n" };
        var limited = Run("showseq", files, common);
        var all = Run("showseq", files, [.. common, "-nolimit"]);
        Assert.Multiple(() =>
        {
            Assert.That(limited.ExitCode, Is.EqualTo(0), limited.Stderr);
            Assert.That(limited.Files["out.txt"], Does.Contain("BamHI").And.Not.Contain("AccEBI"));
            Assert.That(all.Files["out.txt"], Does.Contain("AccEBI"));
        });
    }

    [Test]
    public void Showseq_MethylationWithTheDataFileOfTheInstallation_MasksTheSitesOfTheMethylase()
    {
        // Emethylsites.dat of the installation: dam GmATC. GGATCC contains GATC: the site is masked, the enzyme does not cut there
        var files = new Dictionary<string, string> { ["in.fa"] = Short, ["REBASE/embossre.enz"] = "BamHI\tGGATCC\t6\t2\t0\t1\t5\t0\t0\n" };
        string[] common = ["-sequence", "in.fa", "-format", "7", "-width", "30", "-outfile", "out.txt", "-nolimit"];
        var plain = Run("showseq", files, common);
        var methylated = Run("showseq", files, [.. common, "-methylation"]);
        Assert.Multiple(() =>
        {
            Assert.That(plain.Files["out.txt"], Does.Contain("BamHI"));
            Assert.That(methylated.ExitCode, Is.EqualTo(0), methylated.Stderr);
            Assert.That(methylated.Files["out.txt"], Does.Not.Contain("BamHI"));
        });
    }

    [TestCase("Efeatures.emboss")]
    [TestCase("Etags.pir")]
    [TestCase("Etags.swiss")]
    [TestCase("EnsemblAliases.dat")]
    public void Showseq_MethylationWithADataFileThatHoldsNoSite_EqualsTheRunWithAnEmptyMethylationFile(string mfile)
    {
        // B09 WP112b (F449, R15-12g): the lines of these files of the data directory are comments or pairs whose pattern has a letter that no nucleic sequence holds, so the methylation list is empty
        var files = new Dictionary<string, string> { ["in.fa"] = Short, ["empty.m"] = "", ["REBASE/embossre.enz"] = "BamHI\tGGATCC\t6\t2\t0\t1\t5\t0\t0\n" };
        string[] common = ["-sequence", "in.fa", "-format", "7", "-width", "30", "-outfile", "out.txt", "-nolimit", "-methylation"];
        var data = Run("showseq", files, [.. common, "-mfile", mfile]);
        var empty = Run("showseq", files, [.. common, "-mfile", "empty.m"]);
        Assert.Multiple(() =>
        {
            Assert.That(data.ExitCode, Is.EqualTo(0), data.Stderr);
            Assert.That(data.Files["out.txt"], Is.EqualTo(empty.Files["out.txt"]));
            Assert.That(data.Files["out.txt"], Does.Contain("BamHI"), "no site is masked");
        });
    }

    [TestCase("Epk.dat", '1')]
    [TestCase("Eenergy.dat", '5')]
    [TestCase("Edayhoff.freq", '3')]
    public void Showseq_MethylationWithADataFileOfAnIllegalPattern_StopsWithTheWarningOfTheCharacter(string mfile, char illegal)
    {
        // the pattern of the data line starts with a digit: patRestrictMethylMod warns "Illegal character" and dies (embpat.c line 1514), the same as for a methylation line "m 1"
        var files = new Dictionary<string, string> { ["in.fa"] = Short, ["REBASE/embossre.enz"] = "BamHI\tGGATCC\t6\t2\t0\t1\t5\t0\t0\n" };
        var r = Run("showseq", files, "-sequence", "in.fa", "-format", "7", "-outfile", "out.txt", "-methylation", "-mfile", mfile);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(1));
            Assert.That(r.Stderr, Does.StartWith($"Warning: Illegal character '{illegal}'\n"));
            Assert.That(r.Stderr, Does.Contain("patRestrictMethylMod: Illegal pattern"));
        });
    }

    [TestCase("Eembl.ior")]
    [TestCase("Efreqs.dat")]
    [TestCase("Etags.gff3")]
    [TestCase("Efeatures.gff2protein")]
    [TestCase("Efeatures.refseqp")]
    [TestCase("Emwfilter.dat")]
    public void Showseq_MethylationWithAFileWhoseWarningsQuoteItsLines_NamesTheOwnerDecision(string mfile)
    {
        // O-14: the program quotes lines of these files in its warnings; the text of the files is not held (third-party text)
        var files = new Dictionary<string, string> { ["in.fa"] = Short, ["REBASE/embossre.enz"] = "BamHI\tGGATCC\t6\t2\t0\t1\t5\t0\t0\n" };
        var e = Assert.Throws<NotSupportedException>(() => Run("showseq", files, "-sequence", "in.fa", "-format", "7", "-outfile", "out.txt", "-methylation", "-mfile", mfile));
        Assert.That(e!.Message, Does.Contain("O-14"));
    }
}
