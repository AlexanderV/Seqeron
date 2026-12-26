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
        char strand, int position, string reference, string alternate, string sense = Sense)
    {
        int n = sense.Length;
        (int, int) Map(int start, int end) => strand == '+' ? (start, end) : (n + 1 - end, n + 1 - start);
        var (s, e) = Map(11, 80);
        var (cdsLow, cdsHigh) = Map(16, 68);
        var transcript = new Transcript(
            "T", "G", "GENE", "chr1", s, e, strand,
            new List<(int, int)> { Map(11, 30), Map(51, 80) },
            new List<(int, int)> { Map(16, 30), Map(51, 68) },
            cdsLow, cdsHigh);

        Assert.That(sense.Substring(position - 1, reference.Length), Is.EqualTo(reference), "test input");
        string genome = sense;
        if (strand == '-')
        {
            genome = Complement(sense);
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

    // GCT (codon 2) -> TAA: the CDS has a stop before the changed codons. VEP takes the peptides of the changed codons, so
    // the residues keep their numbers; Perl source: TranscriptVariationAllele::peptide / hgvs_protein, release/115.
    [TestCase(60, "T", "C", "c.25T>C", "p.F9L", TestName = "Hgvs_MissenseAfterInFrameStop")]
    [TestCase(59, "G", "A", "c.24G>A", "p.Q8=", TestName = "Hgvs_SynonymousAfterInFrameStop")]
    [TestCase(50, "G", "GCAG", "c.22_24dup", "p.Q8dup", TestName = "Hgvs_DuplicationAfterInFrameStop")]
    public void Describes_ResiduesAfterAnInFrameStop(int position, string reference, string alternate, string coding, string protein)
    {
        string sense = Sense.Remove(18, 3).Insert(18, "TAA");
        Assert.Multiple(() =>
        {
            Assert.That(Describe('+', position, reference, alternate, sense), Is.EqualTo(((string?)coding, (string?)protein)), "'+' strand");
            Assert.That(Describe('-', position, reference, alternate, sense), Is.EqualTo(((string?)coding, (string?)protein)), "'-' strand");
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
