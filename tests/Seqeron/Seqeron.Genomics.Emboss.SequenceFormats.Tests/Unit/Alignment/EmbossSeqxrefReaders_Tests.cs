// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using NUnit.Framework;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// <c>seqxref</c> on the sequence readers (B09 WP112f, F454): only the readers of embl, swiss (uniprot) and genbank (refseq) fill the cross-reference list of a sequence, every other reader leaves it empty.
/// The texts below are the output of the installed EMBOSS 6.6.0 <c>seqxref</c> on the small entries of this file (our own entries); the sets <c>seqxref.genbank</c>, <c>seqxref.embl</c>, <c>seqxref.swiss</c>,
/// <c>seqxref.gff</c> and <c>seqxref.other</c> (EmbossPrograms_Oracle_Tests) compare 2 040 runs byte for byte.
/// </summary>
[TestFixture]
public class EmbossSeqxrefReaders_Tests
{
    private const string GenBank =
        "LOCUS       SEQA                      24 bp    DNA     linear   UNC 01-JAN-2000\n" +
        "DEFINITION  first.\n" +
        "FEATURES             Location/Qualifiers\n" +
        "     gene            3..10\n" +
        "                     /gene=\"g1\"\n" +
        "                     /db_xref=\"GeneID:100\"\n" +
        "     CDS             join(2..5,12..20)\n" +
        "                     /db_xref=\"taxon:9606\"\n" +
        "                     /db_xref=\"GeneID:100\"\n" +
        "     X /pseudo\n" +
        "                     /db_xref=\"Bad:1\"\n" +
        "ORIGIN\n" +
        "        1 acgtacgtac gtacgtacgt acgt\n" +
        "//\n";

    private const string Embl =
        "ID   SEQE; SV 1; linear; genomic DNA; STD; UNC; 12 BP.\n" +
        "AC   X00001;\n" +
        "OX   NCBI_TaxID=9606;\n" +
        "DR   UniProtKB/Swiss-Prot; P12345; ABC_HUMAN.\n" +
        "RX   PUBMED; 1234567.\n" +
        "FT   gene            1..5\n" +
        "FT                   /db_xref=\"GeneID:7\"\n" +
        "SQ   Sequence 12 BP; 3 A; 3 C; 3 G; 3 T; 0 other;\n" +
        "     acgtacgtac gt                                                       12\n" +
        "//\n";

    private const string Swiss =
        "ID   TEST_HUMAN    Reviewed;    10 AA.\n" +
        "AC   P12345;\n" +
        "DE   RecName: Full=Test (EC 1.1.1.1);\n" +
        "OX   NCBI_TaxID=9606;\n" +
        "DR   PDB; 1ABC; X-ray; 1.9 A; A=1-10.\n" +
        "SQ   SEQUENCE   10 AA;  1000 MW;  ABCD CRC64;\n" +
        "     MKVLAAGIVG\n" +
        "//\n";

    private static EmbossRunResult Run(string name, string text, params string[] args)
    {
        var files = new Dictionary<string, string> { [name] = text, ["sub/keep"] = "x" };
        return EmbossProgramRunner.Run("seqxref", ["-sequence", name, .. args], files, new EmbossRunEnvironment());
    }

    [Test]
    public void GenBank_DbXrefQualifiers_AreSortedAndUnique_AndTheGarbageLocationDropsItsFeature()
    {
        var r = Run("gb.dat", GenBank, "-outfile", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        // three cross-references are counted, two lines are written; "X /pseudo" has an empty location token, so its feature (and Bad:1) is not read
        Assert.That(r.Stdout, Is.EqualTo("#genbank::gb.dat:SEQA: 3\nGeneID:100\ntaxon:9606\n"));
    }

    [Test]
    public void Embl_FeatureDbXref_AndDrLines()
    {
        var r = Run("em.dat", Embl, "-outfile", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo("#embl::em.dat:SEQE: 2\nGeneID:7\nUniProtKB/Swiss-Prot:P12345\n"));
    }

    [Test]
    public void Swiss_DrLines_AndTheTaxonOfOx()
    {
        var r = Run("sw.dat", Swiss, "-outfile", "stdout");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo("#swiss::sw.dat:TEST_HUMAN: 2\nPDB:1ABC\ntaxon:9606\n"));
    }

    [Test]
    public void OtherReaders_HaveNoCrossReferences()
    {
        var fa = Run("fa.dat", ">x\nACGT\n", "-outfile", "stdout");
        Assert.That(fa.Stdout, Is.EqualTo("#fasta::fa.dat:x: 0\n"));
        var gff = Run("gff.dat", "##gff-version 3\nx\tsrc\tgene\t1\t3\t.\t+\t.\tID=g;Dbxref=GeneID:5\n", "-outfile", "stdout");
        Assert.That(gff.Stdout, Is.EqualTo("#gde::gff.dat:#gff-version_3: 0\n"));
    }

    [Test]
    public void Outfile_WithADirectory_IsAFileOfThatNameInTheDirectory()
    {
        var r = Run("gb.dat", GenBank, "-outfile", "out.txt", "-odirectory", "sub");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.Empty);
        Assert.That(r.Files["sub/out.txt"], Is.EqualTo("#genbank::gb.dat:SEQA: 3\nGeneID:100\ntaxon:9606\n"));
    }

    [Test]
    public void Outfile_StdoutWithADirectory_IsAFileNamedStdout()
    {
        var r = Run("gb.dat", GenBank, "-outfile", "stdout", "-odirectory", ".");
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.Empty);
        Assert.That(r.Files["stdout"], Is.EqualTo("#genbank::gb.dat:SEQA: 3\nGeneID:100\ntaxon:9606\n"));
    }

    [TestCase("nosuch/o.txt", null, "error:2 'No such file or directory'")]
    [TestCase("sub", null, "error:21 'Is a directory'")]
    [TestCase("o.txt", "nosuch", "error:2 'No such file or directory'")]
    public void Outfile_ThatCannotBeOpened_StopsWithTheMessagesOfTheLibrary(string outfile, string? directory, string reason)
    {
        var r = directory is null ? Run("gb.dat", GenBank, "-outfile", outfile) : Run("gb.dat", GenBank, "-outfile", outfile, "-odirectory", directory);
        string shown = directory is null ? outfile : directory + "/" + outfile;
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.Contain($"Warning: Failed to open output file '{shown}' {reason}"));
        Assert.That(r.Stderr, Does.Contain($"Error: Unable to open file '{shown}' for output"));
        Assert.That(r.Stderr, Does.Contain("Died: seqxref terminated: Bad value for '-outfile' with -auto defined"));
    }

    [Test]
    public void Swiss_SubNameFieldBeforeAnyAltName_IsRefused_BecauseTheReferenceWritesThroughANullPointer()
    {
        const string text = "ID   T_HUMAN    Reviewed;    4 AA.\nAC   P07893;\nDE   Contains:\nDE     RecName: Full=synthase;\nDE              CD_antigen=CD5;\nSQ   SEQUENCE   4 AA;  1000 MW;  ABCD CRC64;\n     FCYR\n//\n";
        Assert.Throws<InvalidOperationException>(() => Run("sw.dat", text, "-outfile", "stdout"));
    }
}
