// VARIANT-ANNOT-001 - reference-locked cases.
// Consequence expectations are the output of Ensembl VEP release/115 (--gff --fasta --shift_hgvs 0) on the
// minus-strand transcripts below; normalisation expectations are the output of bcftools norm 1.24.

using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.VariantAnnotator;
using Variant = Seqeron.Genomics.Annotation.VariantAnnotator.Variant;
using VariantType = Seqeron.Genomics.Annotation.VariantAnnotator.VariantType;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class VariantAnnotator_Reference_Tests
{
    private const string GeneA = "CCCACAGACATTAATGGCCGCTCCATGGCACACACGTCCAACAATAGCTCGAGGCCGGTGATCTAGCACCAT";
    private const string GeneB = "CTCTGGTATTCGATTAAGACCTCCTAGTGAACTTTAATTAGCTTGCAATTATCTCTCTCC";

    private const string GeneC =
        "GGAATAATGGAGTCCCATCCTGATATAGTAAACGCCTGTCGAAGTAATTAGCTACCACCCTGCAAGACGACCGTGTCGCAATGTAACACGC";

    private static Transcript Minus(List<(int, int)> exons, List<(int, int)> coding) =>
        new("T", "G", "G", "c", exons[0].Item1, exons[^1].Item2, '-', exons, coding, coding[0].Item1, coding[^1].Item2);

    private static Transcript TranscriptA() => Minus([(11, 20), (34, 42)], [(11, 20), (34, 41)]);

    private static Transcript TranscriptB() => Minus([(31, 34), (36, 50)], [(33, 34), (36, 48)]);

    private static Transcript TranscriptC() => Minus([(11, 19), (34, 35), (56, 81)], [(11, 19), (34, 35), (56, 81)]);

    private static FunctionalImpact Predict(string genome, Transcript transcript, int position, string reference, string alternate) =>
        PredictFunctionalImpact(
            new Variant("c", position, reference, alternate, ClassifyVariant(reference, alternate)), transcript, genome);

    // cds is VEP's cds_start: for an insertion the base after it (VEP prints CDS_position as "8-9" for 9).
    [TestCase(16, "G", "T", new[] { ConsequenceType.MissenseVariant }, 13, 5, "H/N")]
    [TestCase(12, "T", "A", new[] { ConsequenceType.StopLost }, 17, 6, "*/L")]
    [TestCase(12, "T", "TAGTAC", new[] { ConsequenceType.FrameshiftVariant, ConsequenceType.StopLost }, 17, 6, "*/CTX")]
    [TestCase(15, "T", "TTAG", new[] { ConsequenceType.ProteinAlteringVariant }, 14, 5, "H/PN")]
    [TestCase(33, "C", "CTAA", new[] { ConsequenceType.InframeInsertion, ConsequenceType.SpliceRegionVariant }, 9, 3, "V/VY")]
    public void PredictFunctionalImpact_MinusStrandCoding_MatchesVep(
        int position, string reference, string alternate, ConsequenceType[] terms, int cds, int protein, string aminoAcids)
    {
        var impact = Predict(GeneA, TranscriptA(), position, reference, alternate);

        Assert.Multiple(() =>
        {
            Assert.That(impact.Consequences, Is.EqualTo(terms));
            Assert.That(impact.CdsPosition, Is.EqualTo(cds));
            Assert.That(impact.ProteinPosition, Is.EqualTo(protein));
            Assert.That(impact.AminoAcids, Is.EqualTo(aminoAcids));
        });
    }

    [Test]
    public void PredictFunctionalImpact_MinusStrandSpliceTerms_MatchVep()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Predict(GeneB, TranscriptB(), 36, "A", "T").Consequences,
                Is.EqualTo(new[] { ConsequenceType.SpliceAcceptorVariant, ConsequenceType.StopLost }));
            Assert.That(Predict(GeneB, TranscriptB(), 31, "AC", "GG").Consequences,
                Is.EqualTo(new[] { ConsequenceType.SpliceDonor5thBaseVariant, ConsequenceType.ThreePrimeUtrVariant }));
            Assert.That(Predict(GeneB, TranscriptB(), 33, "T", "C").Consequences,
                Is.EqualTo(new[] { ConsequenceType.SpliceDonorRegionVariant, ConsequenceType.StopRetained }));
            Assert.That(Predict(GeneC, TranscriptC(), 55, "C", "T").Consequences,
                Is.EqualTo(new[] { ConsequenceType.SpliceDonorVariant }));
            Assert.That(Predict(GeneC, TranscriptC(), 45, "T", "TATG").Consequences,
                Is.EqualTo(new[] { ConsequenceType.SplicePolypyrimidineTractVariant, ConsequenceType.IntronVariant }));
        });
    }

    // Reference GGGCACACACAGGG.
    [TestCase(8, "CAC", "C", 3, "GCA", "G")]
    [TestCase(9, "ACA", "ACACA", 3, "G", "GCA")]
    [TestCase(1, "GG", "G", 1, "GG", "G")]
    [TestCase(3, "GC", "GA", 4, "C", "A")]
    [TestCase(8, "CA", "-", 3, "GCA", "G")]
    public void NormalizeVariant_WithReference_MatchesBcftoolsNorm(
        int position, string reference, string alternate, int normalizedPosition, string normalizedReference,
        string normalizedAlternate)
    {
        var variant = NormalizeVariant("c", position, reference, alternate, "GGGCACACACAGGG");

        Assert.That((variant.Position, variant.Reference, variant.Alternate),
            Is.EqualTo((normalizedPosition, normalizedReference, normalizedAlternate)));
    }

    [Test]
    public void NormalizeVariant_ReferenceMismatch_Throws() =>
        Assert.Throws<ArgumentException>(() => NormalizeVariant("c", 1, "T", "TA", "GGGCACACACAGGG"));

    [TestCase("-", "A", VariantType.Insertion)]
    [TestCase("AT", "-", VariantType.Deletion)]
    [TestCase("-", "-", VariantType.Complex)]
    public void ClassifyVariant_EmptyAlleleMarker(string reference, string alternate, VariantType expected) =>
        Assert.That(ClassifyVariant(reference, alternate), Is.EqualTo(expected));

    [TestCase("<DEL>")]
    [TestCase("*")]
    [TestCase(".")]
    [TestCase("G]17:198982]")]
    public void ParseVcfVariant_NonSequenceAlt_IsComplexAndDotIdIsNull(string alternate)
    {
        var variant = ParseVcfVariant("c", 5, ".", "G", alternate);

        Assert.That((variant.Type, variant.Id), Is.EqualTo((VariantType.Complex, (string?)null)));
    }

    [Test]
    public void ParseVcfVariant_MultiAllelic_Throws() =>
        Assert.Throws<ArgumentException>(() => ParseVcfVariant("c", 5, ".", "G", "A,T"));

    [Test]
    public void FormatAsVcfInfo_ReservedCharacters_ArePercentEncoded()
    {
        var annotation = new VariantAnnotation(new Variant("c", 1, "A", "G", VariantType.SNV), "", "", "",
            ConsequenceType.SynonymousVariant, ImpactLevel.Low, "c.12A>G", "p.L4=", 4, 12, null, null, null, null, null);

        Assert.That(FormatAsVcfInfo(annotation),
            Is.EqualTo("CONSEQUENCE=SynonymousVariant;IMPACT=Low;HGVSP=p.L4%3D;HGVSC=c.12A>G"));
    }

    [Test]
    public void PredictTfBindingChange_SiteOnReverseStrand_IsDetected()
    {
        // The GATA site lies on the reverse strand (TTATCT = AGATAA); oracle: Biopython 1.89, AT-rich background,
        // pseudocounts equal to the background (motifbreakR method="log").
        double[] background = [0.3, 0.2, 0.2, 0.3];
        var pwm = MotifFinder.CreatePwm(
            ["AGATAA", "TGATAA", "AGATAG", "AGATAA", "TGATAA", "AGATTA"], background, background);
        var variant = new Variant("c", 13, "A", "G", VariantType.SNV);

        var change = PredictTfBindingChange(
            variant, [("GATA1", pwm, 5.0)], "CCCCCCCCCCTTATCTCCCCCCCCCC", contextOffset: 12).Single();

        Assert.That(change.RefScore, Is.EqualTo(9.0219197852638).Within(1e-9));
        Assert.That(change.AltScore, Is.EqualTo(4.629602362485039).Within(1e-9));
    }
}
