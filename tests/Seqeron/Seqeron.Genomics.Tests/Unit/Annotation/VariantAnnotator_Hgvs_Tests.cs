using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.VariantAnnotator;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// HGVS c. / p. descriptions (hgvs-nomenclature.org: numbering c.-N / c.*N / c.N+M / c.N-M, 3' rule, dup, del,
/// extension and frameshift forms). Expected strings are derived by hand from those recommendations; every edit is
/// given on the transcript (sense) strand and applied to a '+' and to a '-' transcript, which must describe it
/// identically.
/// </summary>
[TestFixture]
public class VariantAnnotator_Hgvs_Tests
{
    // 1..10 flank; exon 1 = 11..30 (5' UTR 11..15, CDS from 16); intron 31..50; exon 2 = 51..80 (CDS to 68,
    // 3' UTR 69..80); 81..90 flank. CDS ATG GCT AAA GAC CTG | CAG CAG CAG TTT GGG TAA = MAKDLQQQFG*.
    private const string Sense =
        "TTTTTTTTTT" + "GACGT" + "ATGGCTAAAGACCTG" + "GTAAGTCCCCCCCCCCCCAG" + "CAGCAGCAGTTTGGGTAA" + "CCATTGCGTACG" +
        "GTGTGTGTGT";

    private static (string? Coding, string? Protein) Describe(
        char strand, int position, string reference, string alternate, int transcriptStart = 11, int transcriptEnd = 80)
    {
        int n = Sense.Length;
        (int, int) Map(int start, int end) => strand == '+' ? (start, end) : (n + 1 - end, n + 1 - start);
        var (s, e) = Map(transcriptStart, transcriptEnd);
        var (cdsLow, cdsHigh) = Map(16, 68);
        var transcript = new Transcript(
            "T", "G", "GENE", "chr1", s, e, strand,
            new List<(int, int)> { Map(transcriptStart, 30), Map(51, transcriptEnd) },
            new List<(int, int)> { Map(16, 30), Map(51, 68) },
            cdsLow, cdsHigh);

        Assert.That(Sense.Substring(position - 1, reference.Length), Is.EqualTo(reference), "test input");
        string genome = Sense;
        if (strand == '-')
        {
            genome = Complement(Sense);
            int low = n + 1 - (position + reference.Length - 1);
            if (reference.Length == alternate.Length)
            {
                (position, reference, alternate) = (low, Complement(reference), Complement(alternate));
            }
            else
            {
                // Re-anchor the indel on the base that precedes it on the forward strand.
                string deleted = Complement(reference[1..]);
                string inserted = Complement(alternate[1..]);
                int first = reference.Length > 1 ? low : n + 1 - position;
                string anchor = genome.Substring(first - 2, 1);
                (position, reference, alternate) = (first - 1, anchor + deleted, anchor + inserted);
            }
        }

        var type = reference.Length == alternate.Length
            ? VariantAnnotator.VariantType.SNV
            : reference.Length > alternate.Length ? VariantAnnotator.VariantType.Deletion : VariantAnnotator.VariantType.Insertion;
        var annotation = AnnotateVariant(
            new VariantAnnotator.Variant("chr1", position, reference, alternate, type), new[] { transcript }, genome).Single();
        return (annotation.CodonChange, annotation.AminoAcidChange);
    }

    private static string Complement(string sequence) =>
        new(sequence.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [TestCase(15, "T", "C", "c.-1T>C", null, TestName = "Hgvs_FivePrimeUtr")]
    [TestCase(70, "C", "T", "c.*2C>T", null, TestName = "Hgvs_ThreePrimeUtr")]
    [TestCase(31, "G", "A", "c.15+1G>A", null, TestName = "Hgvs_IntronDonorSide")]
    [TestCase(50, "G", "A", "c.16-1G>A", null, TestName = "Hgvs_IntronAcceptorSide")]
    [TestCase(16, "A", "G", "c.1A>G", "p.M1?", TestName = "Hgvs_StartLost")]
    [TestCase(22, "A", "T", "c.7A>T", "p.K3*", TestName = "Hgvs_Nonsense")]
    [TestCase(60, "T", "C", "c.25T>C", "p.F9L", TestName = "Hgvs_Missense")]
    [TestCase(59, "G", "A", "c.24G>A", "p.Q8=", TestName = "Hgvs_Synonymous")]
    // TAA -> CAA reads on into the 3' UTR (CCA TTG CGT ACG) without meeting a stop.
    [TestCase(66, "T", "C", "c.31T>C", "p.*11Qext*?", TestName = "Hgvs_StopLossExtension")]
    // Deleting the first A of AAA is described at the last one; ATG GCT AAG ACC TGC ... : K3 is kept, D4 -> T.
    [TestCase(21, "TA", "T", "c.9del", "p.D4Tfs*?", TestName = "Hgvs_FrameshiftDeletionShiftedThreePrime")]
    // A CAG added 5' of CAGCAGCAG duplicates the last unit; residues Q6..Q8.
    [TestCase(50, "G", "GCAG", "c.22_24dup", "p.Q8dup", TestName = "Hgvs_RepeatDuplicationShiftedThreePrime")]
    [TestCase(50, "GCAG", "G", "c.22_24del", "p.Q8del", TestName = "Hgvs_RepeatDeletionShiftedThreePrime")]
    public void Describes_SameOnBothStrands(int position, string reference, string alternate, string coding, string? protein)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Describe('+', position, reference, alternate), Is.EqualTo(((string?)coding, protein)), "'+' strand");
            Assert.That(Describe('-', position, reference, alternate), Is.EqualTo(((string?)coding, protein)), "'-' strand");
        });
    }

    // Extension takes priority: residues added in front of the stop codon (insertion or duplication of the last
    // residue) are an extension, numbered from the first added residue.
    [TestCase(65, "G", "GTGG", "c.29_31dup", "p.*11Wext*1", TestName = "Hgvs_InsertionBeforeStopIsExtension")]
    [TestCase(65, "G", "GGGG", "c.28_30dup", "p.*11Gext*1", TestName = "Hgvs_DuplicationBeforeStopIsExtension")]
    // A stop codon inside the inserted bases: insertion ending in *, although the length is not a multiple of 3.
    [TestCase(53, "G", "GAGCTAGC", "c.18_19insAGCTAGC", "p.Q6_Q7insS*", TestName = "Hgvs_InsertedStopIsInsertion")]
    // In-frame deletion starting before and including the stop: a frameshift (HGVS frameshift / delins notes).
    [TestCase(62, "TGGGTAA", "T", "c.28_33del", "p.G10Pfs*?", TestName = "Hgvs_DeletionOverStopIsFrameshift")]
    // Running over the last CDS base into the 3' UTR: TA + C (c.*2) reads Y and no further stop.
    [TestCase(67, "AAC", "A", "c.33_*1del", "p.*11Yext*?", TestName = "Hgvs_DeletionIntoThreePrimeUtr")]
    // Inserted inside the intron, 3'-shifted through the acceptor site into the CAG repeat: p. follows c.
    [TestCase(48, "C", "CAGC", "c.22_24dup", "p.Q8dup", TestName = "Hgvs_IntronicInsertionShiftedIntoExon")]
    public void Describes_ExtensionInsertionAndShiftedForms_SameOnBothStrands(
        int position, string reference, string alternate, string coding, string protein)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Describe('+', position, reference, alternate), Is.EqualTo(((string?)coding, (string?)protein)), "'+' strand");
            Assert.That(Describe('-', position, reference, alternate), Is.EqualTo(((string?)coding, (string?)protein)), "'-' strand");
        });
    }

    // No 3' UTR: after c.28_32del only one base follows F9, so no residue of the new frame can be read (short form).
    // No 5' UTR: c.2_3dup leaves ATG in place (ATG TGG CTA ...), so the start codon is not lost.
    [TestCase(62, "TGGGTA", "T", 11, 68, "c.28_32del", "p.G10fs", TestName = "Hgvs_FrameshiftWithoutResidue")]
    [TestCase(18, "G", "GTG", 16, 80, "c.2_3dup", "p.A2Wfs*?", TestName = "Hgvs_DuplicationInsideStartCodonKeepsStart")]
    public void Describes_TranscriptWithoutUtr_SameOnBothStrands(
        int position, string reference, string alternate, int start, int end, string coding, string protein)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Describe('+', position, reference, alternate, start, end),
                Is.EqualTo(((string?)coding, (string?)protein)), "'+' strand");
            Assert.That(Describe('-', position, reference, alternate, start, end),
                Is.EqualTo(((string?)coding, (string?)protein)), "'-' strand");
        });
    }

    // ATG CAA TAA GGG GAA TAA: a substitution downstream of the stop inside the CDS still has a residue number.
    [TestCase(10, "G", "A", "c.10G>A", "p.G4R")]
    [TestCase(12, "G", "A", "c.12G>A", "p.G4=")]
    [TestCase(12, "GG", "AT", "c.12_13delinsAT", "p.E5*")]
    [TestCase(11, "GGGA", "CCCC", "c.11_14delinsCCCC", "p.G4_E5delinsAP")]
    public void Substitution_AfterStopInsideCds_IsDescribedFromItsCodons(
        int position, string reference, string alternate, string coding, string protein)
    {
        const string cds = "ATGCAATAAGGGGAATAA";
        var transcript = new Transcript("T", "G", "GENE", "chr1", 1, cds.Length, '+',
            new List<(int, int)> { (1, cds.Length) }, new List<(int, int)> { (1, cds.Length) }, 1, cds.Length);

        var impact = PredictFunctionalImpact(
            new VariantAnnotator.Variant("chr1", position, reference, alternate, VariantAnnotator.VariantType.SNV),
            transcript, cds);

        Assert.That((impact.CodonChange, impact.AminoAcidChange), Is.EqualTo(((string?)coding, (string?)protein)));
    }
}
