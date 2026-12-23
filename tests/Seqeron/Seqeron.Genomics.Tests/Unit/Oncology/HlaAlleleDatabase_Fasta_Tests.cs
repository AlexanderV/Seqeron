// HLA-DB-001 — IPD-IMGT/HLA FASTA readers (hla_prot.fasta, hla_nuc.fasta, hla_gen.fasta)
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (M28-M31, S11)
// Source: IPD-IMGT/HLA release 3.66.0 FASTA files (https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/) — IMGT-8: header
//         `>HLA:<id> <name> <len> bp`, 60 columns; the protein file also labels its amino-acid length `bp` (CORNER-10);
//         the null allele protein is truncated (real A*01:01:01:02N = 200 aa, CORNER-4).
// Fixtures: SYNTHETIC hla_prot.fasta / hla_nuc.fasta / hla_gen.fasta under TestData/Hla/ (Appendix A: lengths 70, 19, 20, 28 /
//         213, 213, 63 / 685, 685, 93, 120; wrapping 213 = 60 + 60 + 60 + 33, 70 = 60 + 10).
// Research-grade, alpha, not for clinical or diagnostic use.

using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_Fasta_Tests
{
    private static List<HlaSequenceRecord> ParseFastaText(string text)
    {
        using var reader = new StringReader(text);
        return HlaAlleleDatabase.ParseFasta(reader).ToList();
    }

    #region ParseFasta(TextReader)

    // M28 - protein FASTA: 4 records, 60-column lines reassembled, sequence length equals the declared label.
    [Test]
    public void ParseFasta_ProteinFixture_RecordsAndWrapping()
    {
        List<HlaSequenceRecord> records = FixtureFasta(ProteinFastaFile);

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(4), "four protein records (Appendix A)");
            Assert.That(records[0].AlleleId, Is.EqualTo("HLA99001"), "id after `>HLA:` (IMGT-8)");
            Assert.That(records[0].Name, Is.EqualTo("A*90:01:01:01"), "name token (IMGT-8)");
            Assert.That(records[0].DeclaredLength, Is.EqualTo(70), "`70 bp` label (IMGT-8)");
            Assert.That(records[0].Sequence, Is.EqualTo(Peptide1), "70 aa = 60 + 10 joined (Appendix A)");
            foreach (HlaSequenceRecord r in records)
                Assert.That(r.Sequence, Has.Length.EqualTo(r.DeclaredLength), $"{r.AlleleId}: sequence length equals the label (IMGT-8, CORNER-10)");
        });
    }

    // M29 - the protein file labels amino-acid counts `bp`: the null allele's truncated protein is returned as given, not padded or rejected.
    [Test]
    public void ParseFasta_ProteinBpLabel_IsAnAminoAcidCount()
    {
        List<HlaSequenceRecord> records = FixtureFasta(ProteinFastaFile);

        HlaSequenceRecord full = records.Single(r => r.AlleleId == "HLA99001");
        HlaSequenceRecord truncated = records.Single(r => r.AlleleId == "HLA99002");

        Assert.Multiple(() =>
        {
            Assert.That(full.Sequence, Is.EqualTo(Peptide1), "`70 bp` on a protein record is 70 amino acids (CORNER-10)");
            Assert.That(truncated.DeclaredLength, Is.EqualTo(19), "null allele label `19 bp`");
            Assert.That(truncated.Sequence, Is.EqualTo(NullAllelePeptide), "the truncated 19-aa null-allele protein is kept as is (IMGT-8, CORNER-4)");
        });
    }

    // M30 - nuc and genomic files: counts and lengths, 60-column wrapping reassembled (213 = 60 + 60 + 60 + 33).
    [Test]
    public void ParseFasta_NucAndGenomicFixtures_CountsAndLengths()
    {
        List<HlaSequenceRecord> nuc = FixtureFasta(NucleotideFastaFile);
        List<HlaSequenceRecord> gen = FixtureFasta(GenomicFastaFile);

        Assert.Multiple(() =>
        {
            Assert.That(nuc.Select(r => r.Sequence.Length), Is.EqualTo(new[] { 213, 213, 63 }), "nuc lengths (Appendix A)");
            Assert.That(gen.Select(r => r.Sequence.Length), Is.EqualTo(new[] { 685, 685, 93, 120 }), "genomic lengths (Appendix A)");
            Assert.That(nuc.Select(r => r.DeclaredLength), Is.EqualTo(new[] { 213, 213, 63 }), "nuc labels equal the lengths (IMGT-8)");
            Assert.That(gen.Select(r => r.DeclaredLength), Is.EqualTo(new[] { 685, 685, 93, 120 }), "genomic labels equal the lengths (IMGT-8)");
            Assert.That(nuc[0].Sequence, Is.EqualTo(Cds1), "four wrapped lines of 60+60+60+33 reassembled (Appendix A)");
            Assert.That(nuc[2].Sequence, Is.EqualTo(MicaCds), "MICA CDS 60 + 3 reassembled");
            Assert.That(gen.Select(r => r.AlleleId), Is.EqualTo(new[] { "HLA99001", "HLA99002", "HLA99009", "HLA99012" }), "genomic ids in file order");
        });
    }

    // M31 - malformed FASTA: a sequence line before any header and a header with three tokens throw with the line number; an empty file is empty.
    [Test]
    public void ParseFasta_SequenceBeforeHeader_ThrowsWithLineNumber()
    {
        var ex = Assert.Throws<FormatException>(() => ParseFastaText("MKTAYI\n>HLA:HLA99001 A*90:01:01:01 6 bp\nMKTAYI\n"),
            "a residue line before the first `>` header is malformed (IMGT-8, ASSUMPTION A6)");

        AssertNamesLine(ex!, 1, "sequence before header");
    }

    [Test]
    public void ParseFasta_HeaderWithThreeTokens_ThrowsWithLineNumber()
    {
        var ex = Assert.Throws<FormatException>(() => ParseFastaText(">HLA:HLA99001 A*90:01:01:01 6 bp\nMKTAYI\n>HLA:HLA99002 A*90:01:01:02N 6\nMKTAYI\n"),
            "a header must have the four tokens `HLA:<id> <name> <len> bp` (IMGT-8, ASSUMPTION A6)");

        AssertNamesLine(ex!, 3, "three-token header");
    }

    [Test]
    public void ParseFasta_EmptyInput_YieldsNoRecords()
    {
        Assert.That(ParseFastaText(string.Empty), Is.Empty, "an empty file has zero records (IMGT-8)");
    }

    // S11 - lower-case residues are returned upper-case (ASSUMPTION A8).
    [Test]
    public void ParseFasta_LowerCaseInput_ReturnedUpperCase()
    {
        List<HlaSequenceRecord> records = ParseFastaText(">HLA:HLA99001 A*90:01:01:01 6 bp\nmktayi\n");

        Assert.That(records[0].Sequence, Is.EqualTo("MKTAYI"), "sequence is normalised to upper case (ASSUMPTION A8)");
    }

    #endregion
}
