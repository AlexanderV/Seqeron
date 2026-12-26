// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// <c>seqretsetall</c>, <c>sizeseq</c> and <c>splitsource</c> (B09 WP112j, F456), the <c>-feature</c> option of <c>nthseqset</c> (F456) and the output file of the older programs (<c>-outfile</c>, <c>-odirectory</c>; WP112k, F457).
/// The texts are the output of the installed EMBOSS 6.6.0 programs on the small inputs below (the date of the GFF header is masked: it is the clock of the run). The oracle sets <c>seqretsetall</c>, <c>sizeseq</c>,
/// <c>splitsource</c>, <c>nthseqset.features</c> and the sets <c>*.outfile</c> / <c>nthseqset.outseq</c> (EmbossPrograms_Oracle_Tests) compare their runs byte for byte.
/// </summary>
[TestFixture]
public class EmbossSetOutputPrograms_Tests
{
    private const string GenBank =
        "LOCUS       SEQA                      24 bp    DNA     linear   UNC 01-JAN-2000\n" +
        "DEFINITION  first.\n" +
        "FEATURES             Location/Qualifiers\n" +
        "     gene            3..10\n" +
        "                     /gene=\"g1\"\n" +
        "ORIGIN\n" +
        "        1 acgtacgtac gtacgtacgt acgt\n" +
        "//\n" +
        "LOCUS       SEQB                      12 bp    DNA     linear   UNC 01-JAN-2000\n" +
        "DEFINITION  second.\n" +
        "FEATURES             Location/Qualifiers\n" +
        "     misc_feature    4..9\n" +
        "                     /note=\"x\"\n" +
        "ORIGIN\n" +
        "        1 aaccggttaa cc\n" +
        "//\n";

    private const string Embl =
        "ID   TEST1; SV 1; linear; genomic DNA; STD; UNC; 40 BP.\nXX\nAC   TEST1;\nXX\nDE   test entry\nXX\nFH   Key             Location/Qualifiers\nFH\n" +
        "FT   source          1..40\nFT                   /organism=\"Homo sapiens\"\nFT                   /strain=\"K-12\"\nFT   CDS             7..30\nFT                   /gene=\"abc\"\n" +
        "FT   source          11..25\nFT                   /organism=\"Mus musculus\"\nFT                   /clone=\"pUC19\"\nXX\n" +
        "SQ   Sequence 40 BP; 11 A; 9 C; 9 G; 11 T; 0 other;\n     atggccattg taatgggccg ctgaaagggt gcccgatagc                               40\n//\n";

    private const string Fasta = ">a\nACGTACGT\n";

    private static EmbossRunResult Run(string program, Dictionary<string, string> files, params string[] args)
    {
        var clock = new EmbossRunEnvironment(new DateTime(2001, 7, 20, 9, 30, 34, DateTimeKind.Utc), null, null);
        return EmbossProgramRunner.Run(program, args, files, clock);
    }

    private static string Masked(string text) => Regex.Replace(text, "#!Date [0-9-]+", "#!Date X");

    // ------------------------------------------------------------------------------------------------------------------ sizeseq

    [Test]
    public void Sizeseq_SortsByTheLengthWithoutGaps_EqualLengthsKeepTheOrderOfTheShellSort()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = ">b equal\nACGT\n>a equal\nACGT\n>c\nAC-G-T\n>d\nACGTACGT\n>e\nA\n" };
        var r = Run("sizeseq", files, "-sequences", "in.fa", "-outseq", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo(">e\nA\n>b equal\nACGT\n>c\nAC-G-T\n>a equal\nACGT\n>d\nACGTACGT\n"));
    }

    [Test]
    public void Sizeseq_Descending_LongestFirst()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = ">b equal\nACGT\n>a equal\nACGT\n>c\nAC-G-T\n>d\nACGTACGT\n>e\nA\n" };
        var r = Run("sizeseq", files, "-sequences", "in.fa", "-descending", "-outseq", "stdout");
        Assert.That(r.Stdout, Is.EqualTo(">d\nACGTACGT\n>a equal\nACGT\n>c\nAC-G-T\n>b equal\nACGT\n>e\nA\n"));
    }

    // ------------------------------------------------------------------------------------------------------------------ seqretsetall, nthseqset -feature

    [Test]
    public void Seqretsetall_Feature_WritesTheFeaturesOfEverySequenceToTheFeatureFile()
    {
        var r = Run("seqretsetall", new() { ["in.gb"] = GenBank }, "-sequence", "in.gb", "-feature", "-outseq", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo(">SEQA first.\nacgtacgtacgtacgtacgtacgt\n>SEQB second.\naaccggttaacc\n"));
        Assert.That(Masked(r.Files["stdout.gff"]), Is.EqualTo(
            "##gff-version 3\n##sequence-region SEQA 1 24\n#!Date X\n#!Type DNA\n#!Source-version EMBOSS 6.6.0.0\nSEQA\tEMBL\tgene\t3\t10\t.\t+\t.\tID=SEQA.1;gene=g1\n" +
            "##gff-version 3\n##sequence-region SEQB 1 12\n#!Date X\n#!Type DNA\n#!Source-version EMBOSS 6.6.0.0\nSEQB\tEMBL\tsequence_feature\t4\t9\t.\t+\t.\tID=SEQB.1;note=x\n"));
    }

    [Test]
    public void Nthseqset_Feature_WritesTheFeatureFileNextToTheSequenceFile()
    {
        var r = Run("nthseqset", new() { ["in.gb"] = GenBank }, "-sequence", "in.gb", "-number", "1", "-feature", "-outseq", "o.fa");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "o.fa", "o.gff" }));
        Assert.That(r.Files["o.fa"], Is.EqualTo(">SEQA first.\nacgtacgtacgtacgtacgtacgt\n>SEQB second.\naaccggttaacc\n"));
        Assert.That(Masked(r.Files["o.gff"]), Does.Contain("SEQB\tEMBL\tsequence_feature\t4\t9\t.\t+\t.\tID=SEQB.1;note=x\n"));
    }

    // ------------------------------------------------------------------------------------------------------------------ splitsource

    [Test]
    public void Splitsource_ASequenceForEverySourceFeature_NamedAndDescribedByTheTagsOfTheFeature()
    {
        var r = Run("splitsource", new() { ["in.embl"] = Embl }, "-sequence", "in.embl", "-outseq", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo(
            ">TEST1_1_1-40 organism=\"Homo sapiens\" strain=\"K-12\" test entry\natggccattgtaatgggccgctgaaagggtgcccgatagc\n" +
            ">TEST1_2_11-25 organism=\"Mus musculus\" clone=\"pUC19\" test entry\ntaatgggccgctgaa\n"));
    }

    [Test]
    public void Splitsource_Feature_TheFeaturesOfAPieceAreMovedToItsStartAsUnsignedPositionsOfTheReferenceProgram()
    {
        var r = Run("splitsource", new() { ["in.embl"] = Embl }, "-sequence", "in.embl", "-feature", "-offormat", "gff3", "-outseq", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(Masked(r.Files["stdout.gff3"]), Is.EqualTo(
            "##gff-version 3\n##sequence-region TEST1_1_1-40 1 40\n#!Date X\n#!Type DNA\n#!Source-version EMBOSS 6.6.0.0\n" +
            "TEST1_1_1-40\tEMBL\tdatabank_entry\t1\t40\t.\t+\t.\tID=TEST1_1_1-40.1;organism=Homo sapiens;strain=K-12\n" +
            "TEST1_1_1-40\tEMBL\tCDS\t7\t30\t.\t+\t0\tID=TEST1_1_1-40.2;gene=abc\n" +
            "TEST1_1_1-40\tEMBL\tdatabank_entry\t11\t25\t.\t+\t.\tID=TEST1_1_1-40.3;organism=Mus musculus;clone=pUC19\n" +
            "##gff-version 3\n##sequence-region TEST1_2_11-25 1 4294967293\n#!Date X\n#!Type DNA\n#!Source-version EMBOSS 6.6.0.0\n" +
            "TEST1_2_11-25\tEMBL\tdatabank_entry\t-9\t30\t.\t+\t.\tID=TEST1_2_11-25.1;organism=Homo sapiens;strain=K-12\n" +
            "TEST1_2_11-25\tEMBL\tCDS\t-3\t20\t.\t+\t0\tID=TEST1_2_11-25.2;gene=abc\n" +
            "TEST1_2_11-25\tEMBL\tdatabank_entry\t1\t15\t.\t+\t.\tID=TEST1_2_11-25.3;organism=Mus musculus;clone=pUC19\n"));
    }

    [Test]
    public void Splitsource_SequenceOfAFormatWithoutFeatures_IsRefusedLikeTheNullTableThatKillsTheReferenceProgram() =>
        Assert.Throws<InvalidOperationException>(() => Run("splitsource", new() { ["in.fa"] = Fasta }, "-sequence", "in.fa", "-outseq", "stdout"));

    private static string EmblWithSource(int end) =>
        "ID   S; SV 1; linear; genomic DNA; STD; UNC; 6 BP.\nXX\nFH   Key             Location/Qualifiers\nFH\nFT   source          1.." + end + "\nXX\nSQ   Sequence 6 BP;\n     acgtac        6\n//\n";

    [Test]
    public void Splitsource_ASourceFeatureThatEndsBehindTheTerminatingNul_IsRefused()
    {
        // the installed program copies the bytes of the heap behind the sequence (zeros, stale bytes of an earlier sequence, or an invalid read: valgrind reports it for 1..40): undefined, refused
        Assert.Throws<InvalidOperationException>(() => Run("splitsource", new() { ["in.embl"] = EmblWithSource(8) }, "-sequence", "in.embl", "-outseq", "stdout"));
        Assert.Throws<InvalidOperationException>(() => Run("splitsource", new() { ["in.embl"] = EmblWithSource(40) }, "-sequence", "in.embl", "-outseq", "stdout"));
    }

    [Test]
    public void Splitsource_ASourceFeatureThatEndsOnTheTerminatingNul_CopiesTheNul()
    {
        var r = Run("splitsource", new() { ["in.embl"] = EmblWithSource(7) }, "-sequence", "in.embl", "-outseq", "stdout");
        Assert.That(r.Stdout, Is.EqualTo(">S_1_1-7\nacgtac\0\n"));
    }

    [Test]
    public void Splitsource_ASourceFeatureOfTheWholeSequence_IsWrittenAsItIs()
    {
        var r = Run("splitsource", new() { ["in.embl"] = EmblWithSource(6) }, "-sequence", "in.embl", "-outseq", "stdout");
        Assert.That(r.Stdout, Is.EqualTo(">S_1_1-6\nacgtac\n"));
    }

    // ------------------------------------------------------------------------------------------------------------------ the output file of the older programs

    [Test]
    public void Wordcount_OutfileInAMissingDirectory_DiesWithError2()
    {
        var r = Run("wordcount", new() { ["in.fa"] = Fasta }, "-sequence", "in.fa", "-wordsize", "2", "-outfile", "nosuch/o.txt");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo(
            "Warning: Failed to open output file 'nosuch/o.txt' error:2 'No such file or directory'\nError: Unable to open file 'nosuch/o.txt' for output\nDied: wordcount terminated: Bad value for '-outfile' with -auto defined\n"));
    }

    [Test]
    public void Wordcount_OutfileBelowAFile_DiesWithError20()
    {
        var r = Run("wordcount", new() { ["in.fa"] = Fasta }, "-sequence", "in.fa", "-wordsize", "2", "-outfile", "in.fa/o.txt");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Warning: Failed to open output file 'in.fa/o.txt' error:20 'Not a directory'\n"));
    }

    [Test]
    public void Wordcount_OutfileThatIsADirectory_DiesWithError21()
    {
        var r = Run("wordcount", new() { ["in.fa"] = Fasta, ["sub/k"] = "x" }, "-sequence", "in.fa", "-wordsize", "2", "-outfile", "sub");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Warning: Failed to open output file 'sub' error:21 'Is a directory'\n"));
    }

    [Test]
    public void Wordcount_Odirectory_PutsTheFileIntoTheDirectoryUnlessTheNameHasAPath()
    {
        var files = new Dictionary<string, string> { ["in.fa"] = Fasta, ["sub/k"] = "x" };
        var inDir = Run("wordcount", files, "-sequence", "in.fa", "-wordsize", "2", "-outfile", "o.txt", "-odirectory", "sub");
        Assert.That(inDir.Files.Keys, Is.EquivalentTo(new[] { "sub/o.txt" }));
        Assert.That(inDir.Files["sub/o.txt"], Is.EqualTo("CG\t2\nAC\t2\nGT\t2\nTA\t1\n"));
        var withPath = Run("wordcount", files, "-sequence", "in.fa", "-wordsize", "2", "-outfile", "./o.txt", "-odirectory", "sub");
        Assert.That(withPath.Files.Keys, Is.EquivalentTo(new[] { "o.txt" }));
    }

    [Test]
    public void Wordcount_OutfileStderr_WritesToTheErrorStream()
    {
        var r = Run("wordcount", new() { ["in.fa"] = Fasta }, "-sequence", "in.fa", "-wordsize", "2", "-outfile", "/dev/stderr");
        Assert.That(r.Stdout, Is.Empty);
        Assert.That(r.Files, Is.Empty);
        Assert.That(r.Stderr, Is.EqualTo("CG\t2\nAC\t2\nGT\t2\nTA\t1\n"));
    }

    [Test]
    public void Yank_OutfileThatExists_IsAppendedTo()
    {
        var r = Run("yank", new() { ["in.gb"] = GenBank, ["sub/o.txt"] = "earlier\n" }, "-sequence", "in.gb", "-outfile", "sub/o.txt");
        Assert.That(r.Files["sub/o.txt"], Is.EqualTo("earlier\ngenbank::in.gb:SEQA\n"));
    }

    [Test]
    public void Nthseqset_OsdirectoryThatDoesNotExist_DiesWithError2()
    {
        var r = Run("nthseqset", new() { ["in.gb"] = GenBank }, "-sequence", "in.gb", "-outseq", "o.fa", "-osdirectory", "nosuch");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Warning: Failed to open output file 'o.fa' in directory 'nosuch/' error:2 'No such file or directory'\n"));
    }

    [Test]
    public void Nthseqset_Osdirectory_PutsTheSequenceFileIntoTheDirectory()
    {
        var r = Run("nthseqset", new() { ["in.gb"] = GenBank, ["sub/k"] = "x" }, "-sequence", "in.gb", "-outseq", "o.fa", "-osdirectory", "sub");
        Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "sub/o.fa" }));
    }
}
