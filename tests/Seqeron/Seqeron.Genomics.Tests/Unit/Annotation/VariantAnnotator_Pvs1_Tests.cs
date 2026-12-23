using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.VariantAnnotator;
using Variant = Seqeron.Genomics.Annotation.VariantAnnotator.Variant;
using VariantType = Seqeron.Genomics.Annotation.VariantAnnotator.VariantType;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// ACMG PVS1 strength by the ClinGen SVI decision tree (Abou Tayoun et al. 2018, Hum. Mutat. 39:1517).
/// The implementation was cross-checked against AutoPVS1 (pvs1.py / splicing.py) on 6,000 random genes.
/// Genes here are built from CAA (Gln) codons, which hold no GT / AG, so no cryptic splice site arises unless
/// a test plants one.
/// </summary>
[TestFixture]
public class VariantAnnotator_Pvs1_Tests
{
    private const string Intron = "GTAAGTCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCTTTTTTTTTTTTTTTTCAG";
    private const string Flank = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC";

    private sealed record Gene(string Reference, Transcript Transcript, int[] ExonStarts);

    private static string Caa(int codons) => string.Concat(Enumerable.Repeat("CAA", codons));

    // Three coding exons of 90 nt: protein of 89 residues (1-30, 31-60, 61-89), stop codon 90.
    private static Gene ThreeExons() => Build("ATG" + Caa(29), Caa(30), Caa(29) + "TAA");

    private static Gene Build(params string[] exons)
    {
        var sequence = new StringBuilder(Flank);
        var coordinates = new List<(int Start, int End)>();
        for (int i = 0; i < exons.Length; i++)
        {
            if (i > 0)
                sequence.Append(Intron);
            int start = sequence.Length + 1;
            sequence.Append(exons[i]);
            coordinates.Add((start, sequence.Length));
        }

        sequence.Append(Flank);
        var transcript = new Transcript("T1", "G1", "GENE", "chr1", coordinates[0].Start, coordinates[^1].End, '+',
            coordinates, coordinates, coordinates[0].Start, coordinates[^1].End);
        return new Gene(sequence.ToString(), transcript, coordinates.Select(e => e.Start).ToArray());
    }

    private static Variant Snv(Gene gene, int position, char alternate) =>
        new("chr1", position, gene.Reference[position - 1].ToString(), alternate.ToString(), VariantType.SNV);

    // CAA -> TAA at the given codon (1-based residue number).
    private static Variant Nonsense(Gene gene, int codon)
    {
        int offset = (codon - 1) * 3;
        foreach (var (start, end) in gene.Transcript.Exons)
        {
            if (offset < end - start + 1)
                return Snv(gene, start + offset, 'T');
            offset -= end - start + 1;
        }

        throw new ArgumentOutOfRangeException(nameof(codon));
    }

    private static Pvs1Assessment Assess(Gene gene, Variant variant, Pvs1Evidence? evidence = null) =>
        AssessPvs1(variant, gene.Transcript, gene.Reference, evidence);

    // NMD boundary: the last junction is after nt 180, so a stop codon must end at or before nt 130.
    [TestCase(10, EvidenceStrength.VeryStrong, true)]
    [TestCase(43, EvidenceStrength.VeryStrong, true)]  // ends at nt 129
    [TestCase(44, EvidenceStrength.Strong, false)]     // ends at nt 132: removes 46/89
    [TestCase(81, EvidenceStrength.Strong, false)]     // removes 9/89 = 10.1 %
    [TestCase(82, EvidenceStrength.Moderate, false)]   // removes 8/89 = 9.0 %
    public void Nonsense_StrengthFollowsNmdAndRemovedFraction(int codon, EvidenceStrength expected, bool nmd)
    {
        var gene = ThreeExons();

        var result = Assess(gene, Nonsense(gene, codon));

        Assert.That(result.Strength, Is.EqualTo(expected));
        Assert.That(result.NmdPredicted, Is.EqualTo(nmd));
        if (!nmd)
            Assert.That(result.FractionOfProteinRemoved, Is.EqualTo((89 - codon + 1) / 89.0).Within(1e-12));
    }

    [Test]
    public void Nonsense_NotNmd_EvidenceDecidesTheRemainingNodes()
    {
        var gene = ThreeExons();
        var variant = Nonsense(gene, 85); // removes 5/89

        Assert.Multiple(() =>
        {
            Assert.That(Assess(gene, variant, new() { CriticalProteinRegions = [(88, 89)] }).Strength,
                Is.EqualTo(EvidenceStrength.Strong));
            Assert.That(Assess(gene, variant, new() { CriticalProteinRegions = [(1, 84)] }).Strength,
                Is.EqualTo(EvidenceStrength.Moderate));
            Assert.That(Assess(gene, variant, new() { LofVariantsFrequentInExon = true }).Strength, Is.Null);
            Assert.That(Assess(gene, variant, new() { ExonAbsentFromRelevantTranscripts = true }).Strength, Is.Null);
        });
    }

    [Test]
    public void Nonsense_Nmd_ExonAbsentFromRelevantTranscripts_DoesNotApply()
    {
        var gene = ThreeExons();

        var result = Assess(gene, Nonsense(gene, 10), new() { ExonAbsentFromRelevantTranscripts = true });

        Assert.That(result.Strength, Is.Null);
        Assert.That(result.NmdPredicted, Is.True);
    }

    [Test]
    public void SingleExonTranscript_IsNeverPredictedToUndergoNmd()
    {
        var gene = Build("ATG" + Caa(88) + "TAA");

        var result = Assess(gene, Nonsense(gene, 10));

        Assert.That(result.NmdPredicted, Is.False);
        Assert.That(result.Strength, Is.EqualTo(EvidenceStrength.Strong));
    }

    [Test]
    public void InitiationCodon_FollowsTheDecisionTree()
    {
        // Met at residue 1 and, in frame, at residue 41.
        var gene = Build("ATG" + Caa(29), Caa(10) + "ATG" + Caa(19), Caa(29) + "TAA");
        var variant = Snv(gene, gene.ExonStarts[0] + 1, 'C'); // ATG -> ACG

        Assert.Multiple(() =>
        {
            Assert.That(Assess(gene, variant).Strength, Is.EqualTo(EvidenceStrength.Supporting));
            Assert.That(Assess(gene, variant, new() { PathogenicProteinPositions = [40] }).Strength,
                Is.EqualTo(EvidenceStrength.Moderate));
            Assert.That(Assess(gene, variant, new() { PathogenicProteinPositions = [41, 60] }).Strength,
                Is.EqualTo(EvidenceStrength.Supporting));
            Assert.That(Assess(gene, variant, new() { AlternativeStartTranscript = true }).Strength, Is.Null);
        });
    }

    [Test]
    public void SpliceSite_InFrameExonSkipping_StrengthByRemovedFraction()
    {
        var large = ThreeExons();                                             // exon 2 = 30 of 89 residues
        var small = Build("ATG" + Caa(29), Caa(5), Caa(29) + "TAA");          // exon 2 = 5 of 64 residues

        var removesMany = Assess(large, Snv(large, large.ExonStarts[1] - 1, 'C')); // acceptor -1
        var removesFew = Assess(small, Snv(small, small.ExonStarts[1] - 2, 'C'));  // acceptor -2

        Assert.Multiple(() =>
        {
            Assert.That(removesMany.Strength, Is.EqualTo(EvidenceStrength.Strong));
            Assert.That(removesMany.Path, Does.Contain("exon skipping").And.Contain("reading frame preserved"));
            Assert.That(removesMany.FractionOfProteinRemoved, Is.EqualTo(30 / 89.0).Within(1e-12));
            Assert.That(removesFew.Strength, Is.EqualTo(EvidenceStrength.Moderate));
            Assert.That(removesFew.FractionOfProteinRemoved, Is.EqualTo(5 / 64.0).Within(1e-12));
        });
    }

    [Test]
    public void SpliceSite_FrameDisruptingSkipWithEarlyStop_IsVeryStrong()
    {
        // Exon 2 has 91 nt; without it exon 3 is read from its first base and starts with TAA.
        var gene = Build("ATG" + Caa(29), Caa(30) + "C", "TAA" + Caa(29), Caa(29) + "CTAA");

        var result = Assess(gene, Snv(gene, gene.ExonStarts[1] - 1, 'C'));

        Assert.That(result.Strength, Is.EqualTo(EvidenceStrength.VeryStrong));
        Assert.That(result.NmdPredicted, Is.True);
    }

    [Test]
    public void SpliceSite_CrypticSiteIsUsedInsteadOfSkipping()
    {
        // A strong donor (CAG|GTAAGT) 12 nt upstream of the native one: 4 residues are lost, in frame.
        var gene = Build("ATG" + Caa(29), Caa(26) + "CAG" + "GTAAGT" + Caa(2), Caa(29) + "TAA");
        int donorPlusOne = gene.Transcript.Exons[1].End + 1;

        var result = Assess(gene, Snv(gene, donorPlusOne, 'C'));

        Assert.Multiple(() =>
        {
            Assert.That(result.Path, Does.Contain("cryptic site").And.Contain("reading frame preserved"));
            Assert.That(result.FractionOfProteinRemoved, Is.EqualTo(4 / 90.0).Within(1e-12));
            Assert.That(result.Strength, Is.EqualTo(EvidenceStrength.Moderate));
        });
    }

    [Test]
    public void SpliceSite_FirstExonDonor_RetainsTheIntron()
    {
        var gene = ThreeExons();

        var result = Assess(gene, Snv(gene, gene.Transcript.Exons[0].End + 2, 'C'));

        // The retained intron reads GCA AGT CCC …: no cryptic site, the first exon cannot be skipped.
        Assert.That(result.Path, Does.Contain("intron retention"));
        Assert.That(result.Strength, Is.EqualTo(EvidenceStrength.Strong).Or.EqualTo(EvidenceStrength.VeryStrong));
    }

    [Test]
    public void MinusStrandGene_GivesTheSameAssessment()
    {
        var plus = ThreeExons();
        int n = plus.Reference.Length;
        var exons = plus.Transcript.Exons.Select(e => (Start: n - e.End + 1, End: n - e.Start + 1))
            .OrderBy(e => e.Start).ToList();
        var transcript = new Transcript("T1", "G1", "GENE", "chr1", exons[0].Start, exons[^1].End, '-',
            exons, exons, exons[0].Start, exons[^1].End);
        string reference = DnaSequence.GetReverseComplementString(plus.Reference);

        Variant Mirror(Variant v) => new(v.Chromosome, n - v.Position + 1,
            DnaSequence.GetReverseComplementString(v.Reference), DnaSequence.GetReverseComplementString(v.Alternate), v.Type);

        foreach (var variant in new[]
                 {
                     Nonsense(plus, 43), Nonsense(plus, 44), Nonsense(plus, 82),
                     Snv(plus, plus.ExonStarts[1] - 1, 'C'), Snv(plus, plus.ExonStarts[0] + 1, 'C')
                 })
        {
            Assert.That(AssessPvs1(Mirror(variant), transcript, reference), Is.EqualTo(Assess(plus, variant)));
        }
    }

    [Test]
    public void FrameshiftDeletionAndMissense()
    {
        var gene = ThreeExons();
        int position = gene.ExonStarts[0] + 30;
        var deletion = new Variant("chr1", position, gene.Reference.Substring(position - 1, 1), "-", VariantType.Deletion);

        // Reading CAA codons one base off never meets a stop before the end of the transcript: no NMD.
        var frameshift = Assess(gene, deletion);
        var missense = Assess(gene, Snv(gene, gene.ExonStarts[0] + 3, 'G')); // CAA -> GAA

        Assert.Multiple(() =>
        {
            Assert.That(frameshift.NmdPredicted, Is.False);
            Assert.That(frameshift.Strength, Is.EqualTo(EvidenceStrength.Strong));
            Assert.That(missense.Strength, Is.Null);
            Assert.That(missense.Path, Is.EqualTo("Not a null variant"));
        });
    }

    [Test]
    public void TranscriptAblation_IsVeryStrong()
    {
        var gene = ThreeExons();
        var variant = new Variant("chr1", 1, gene.Reference, "-", VariantType.Deletion);

        Assert.That(Assess(gene, variant).Strength, Is.EqualTo(EvidenceStrength.VeryStrong));
    }

    [Test]
    public void ReferenceNotCoveringTheExons_Throws()
    {
        var gene = ThreeExons();

        Assert.Throws<ArgumentException>(() =>
            AssessPvs1(Nonsense(gene, 10), gene.Transcript, gene.Reference[..200]));
    }

    // PredictPathogenicity applies PVS1 at the assessed strength.
    [TestCase(10, 8, "PVS1: ")]
    [TestCase(44, 4, "PVS1_Strong: ")]
    [TestCase(82, 2, "PVS1_Moderate: ")]
    public void PredictPathogenicity_UsesTheAssessedStrength(int codon, int points, string prefix)
    {
        var gene = ThreeExons();
        var variant = Nonsense(gene, codon);
        var annotation = AnnotateVariant(variant, [gene.Transcript], gene.Reference).Single();

        var prediction = PredictPathogenicity(annotation, lossOfFunctionIsKnownMechanism: true,
            pvs1: Assess(gene, variant));

        Assert.That(prediction.ClinicalSignificance, Is.EqualTo(points));
        Assert.That(prediction.EvidenceCriteria, Has.Count.EqualTo(1).And.Some.StartsWith(prefix));
    }

    [Test]
    public void PredictPathogenicity_NullVariantWithoutAssessment_Throws()
    {
        var gene = ThreeExons();
        var annotation = AnnotateVariant(Nonsense(gene, 10), [gene.Transcript], gene.Reference).Single();

        Assert.Throws<ArgumentException>(() =>
            PredictPathogenicity(annotation, lossOfFunctionIsKnownMechanism: true));
        Assert.That(PredictPathogenicity(annotation).ClinicalSignificance, Is.EqualTo(0));
    }
}
