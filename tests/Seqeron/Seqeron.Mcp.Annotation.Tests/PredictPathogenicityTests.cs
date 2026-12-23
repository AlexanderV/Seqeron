using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class PredictPathogenicityTests
{
    private static AnnotatorVariantDto Snv() => new("chr1", 1000, "A", "G", "SNV", null, null);

    private static VariantAnnotationDto Annotation(string consequence, string impact) => new(
        Snv(), "T1", "G1", "Gene1", consequence, impact,
        null, null, null, null, null, null, null, null, null);

    // ATG CAA CAA | CAA … : exons of 90 nt, CDS from 991, so position 1000 is the first base of codon 4.
    private static (TranscriptDto Transcript, string Reference) NonsenseGene()
    {
        string Caa(int n) => string.Concat(Enumerable.Repeat("CAA", n));
        string intron = "GTAAGT" + new string('C', 40) + new string('T', 16) + "CAG";
        string reference = "ATG" + Caa(29) + intron + Caa(30) + intron + Caa(29) + "TAA";
        var exons = new List<GenomicIntervalDto>();
        for (int i = 0, start = 991; i < 3; i++, start += 90 + intron.Length)
            exons.Add(new GenomicIntervalDto(start, start + 89));
        return (new TranscriptDto("T1", "G1", "Gene1", "chr1", exons[0].Start, exons[^1].End, '+',
            exons, exons, exons[0].Start, exons[^1].End), reference);
    }

    [Test]
    public void PredictPathogenicity_NullVariantWithoutTranscript_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictPathogenicity(
            Annotation("StopGained", "High"), lossOfFunctionIsKnownMechanism: true));
    }

    [Test]
    public void PredictPathogenicity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.PredictPathogenicity(Annotation("StopGained", "High"), 0.00001));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.PredictPathogenicity(null!));
    }

    [Test]
    public void PredictPathogenicity_HighImpactRare_IsPathogenicAndActionable()
    {
        // Mirrors VariantAnnotatorTests.PredictPathogenicity_HighImpact_LikelyPathogenic.
        // chr1:1000 is codon 4 of a three-exon gene: the stop is predicted to undergo NMD (PVS1 very strong).
        var (transcript, reference) = NonsenseGene();
        var result = AnnotationTools.PredictPathogenicity(
            new VariantAnnotationDto(new AnnotatorVariantDto("chr1", 1000, "C", "T", "SNV", null, null),
                "T1", "G1", "Gene1", "StopGained", "High", null, null, null, null, null, null, null, null, null),
            populationFrequency: 0, lossOfFunctionIsKnownMechanism: true,
            transcript: transcript, referenceSequence: reference, sequenceStart: 991);

        Assert.Multiple(() =>
        {
            Assert.That(result.Prediction.Classification, Is.EqualTo("Pathogenic").Or.EqualTo("LikelyPathogenic"));
            Assert.That(result.Prediction.IsActionable, Is.True);
            Assert.That(result.Prediction.EvidenceCriteria, Has.Some.Contains("PVS1"));
        });
    }

    [Test]
    public void PredictPathogenicity_CommonSynonymous_IsBenignNotActionable()
    {
        // Mirrors PredictPathogenicity_CommonVariant_Benign: synonymous + 10% AF.
        var result = AnnotationTools.PredictPathogenicity(Annotation("SynonymousVariant", "Low"), populationFrequency: 0.10);

        Assert.Multiple(() =>
        {
            Assert.That(result.Prediction.Classification, Is.EqualTo("Benign").Or.EqualTo("LikelyBenign"));
            Assert.That(result.Prediction.IsActionable, Is.False);
        });
    }

    [Test]
    public void PredictPathogenicity_FunctionalStudyAndClinVar_Delegate()
    {
        var damaging = AnnotationTools.PredictPathogenicity(Annotation("MissenseVariant", "Moderate"),
            functionalStudyResult: "Damaging");
        var normal = AnnotationTools.PredictPathogenicity(Annotation("MissenseVariant", "Moderate"),
            functionalStudyResult: "nodamagingeffect", functionalStudyStrength: "Moderate");
        var clinvarOff = AnnotationTools.PredictPathogenicity(Annotation("MissenseVariant", "Moderate"),
            inClinvar: true, clinvarSignificance: "Pathogenic");
        var clinvarOn = AnnotationTools.PredictPathogenicity(Annotation("MissenseVariant", "Moderate"),
            inClinvar: true, clinvarSignificance: "Pathogenic", useReputableSourceCriteria: true);

        Assert.Multiple(() =>
        {
            Assert.That(damaging.Prediction.ClinicalSignificance, Is.EqualTo(4));
            Assert.That(normal.Prediction.ClinicalSignificance, Is.EqualTo(-2));
            Assert.That(clinvarOff.Prediction.ClinicalSignificance, Is.EqualTo(0));
            Assert.That(clinvarOn.Prediction.ClinicalSignificance, Is.EqualTo(1));
        });
    }

    [Test]
    public void PredictPathogenicity_FreeTextOrUnknownFunctionalInput_Throws()
    {
        var annotation = Annotation("MissenseVariant", "Moderate");

        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictPathogenicity(annotation,
            functionalEvidence: new[] { "no LOF: normal function" }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictPathogenicity(annotation,
            functionalStudyResult: "LOF"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictPathogenicity(annotation,
            functionalStudyResult: "Damaging", functionalStudyStrength: "3"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictPathogenicity(annotation,
            functionalStudyStrength: "Strong"));
    }
}
