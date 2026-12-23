using Seqeron.Genomics.Annotation;
using NUnit.Framework;
using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// <c>AnnotateSVs</c> over transcripts with strand and CDS. Expected terms are the output of Ensembl VEP
/// release/115 for the symbolic alleles <c>&lt;DEL&gt; / &lt;DUP&gt; / &lt;INS&gt; / &lt;INV&gt;</c> (POS = Start − 1,
/// END = End) on the same models, without VEP's <c>start_retained_variant</c>, which it prints next to
/// <c>start_lost</c> for every structural variant.
/// </summary>
[TestFixture]
[Category("Annotation")]
public class StructuralVariantAnalyzer_AnnotateTranscript_Tests
{
    // Exons 200-230 and 300-400; CDS 211-360.
    private static VariantAnnotator.Transcript Model(char strand) =>
        new("T", "G", "N", "1", 200, 400, strand, [(200, 230), (300, 400)], [], 211, 360);

    private static SVAnnotation Annotate(char strand, SVType type, int start, int end) =>
        AnnotateSVs([new StructuralVariant("sv", "1", start, end, type, end - start + 1, 0, 0, null)], [Model(strand)])
            .Single();

    private static string Terms(SVAnnotation annotation) => string.Join(",", annotation.Consequences);

    [TestCase('+', SVType.Deletion, 100, 500, "TranscriptAblation")]
    [TestCase('+', SVType.Duplication, 100, 500, "TranscriptAmplification")]
    [TestCase('+', SVType.Duplication, 215, 225, "FeatureElongation,CodingSequenceVariant")]
    [TestCase('+', SVType.Insertion, 215, 225, "FeatureElongation,CodingSequenceVariant")]
    [TestCase('+', SVType.Inversion, 215, 225, "CodingSequenceVariant")]
    [TestCase('+', SVType.Inversion, 150, 450, "CodingTranscriptVariant")]
    [TestCase('+', SVType.Deletion, 250, 260, "IntronVariant")]
    [TestCase('+', SVType.Deletion, 215, 225, "FrameshiftVariant,FeatureTruncation")]
    [TestCase('+', SVType.Deletion, 305, 313, "FeatureTruncation,InframeDeletion")]
    [TestCase('+', SVType.Deletion, 355, 362, "FrameshiftVariant,StopLost,FeatureTruncation,ThreePrimeUtrVariant")]
    [TestCase('+', SVType.Deletion, 209, 212, "FrameshiftVariant,StartLost,FeatureTruncation,FivePrimeUtrVariant")]
    [TestCase('+', SVType.Deletion, 200, 208, "FeatureTruncation,FivePrimeUtrVariant")]
    [TestCase('+', SVType.Deletion, 370, 380, "FeatureTruncation,ThreePrimeUtrVariant")]
    [TestCase('+', SVType.Deletion, 900, 999, "DownstreamGeneVariant")]
    [TestCase('+', SVType.Deletion, 150, 160, "UpstreamGeneVariant")]
    [TestCase('-', SVType.Deletion, 355, 362, "FrameshiftVariant,StartLost,FeatureTruncation,FivePrimeUtrVariant")]
    [TestCase('-', SVType.Deletion, 209, 212, "FrameshiftVariant,StopLost,FeatureTruncation,ThreePrimeUtrVariant")]
    [TestCase('-', SVType.Deletion, 200, 208, "FeatureTruncation,ThreePrimeUtrVariant")]
    [TestCase('-', SVType.Deletion, 900, 999, "UpstreamGeneVariant")]
    [TestCase('-', SVType.Deletion, 150, 160, "DownstreamGeneVariant")]
    public void AnnotateSVs_Transcript_MatchesVep(char strand, SVType type, int start, int end, string terms)
    {
        Assert.That(Terms(Annotate(strand, type, start, end)), Is.EqualTo(terms));
    }

    // Exon numbers follow the transcript: on the minus strand the genomically first exon is exon 2.
    [TestCase('+', "G:exon1")]
    [TestCase('-', "G:exon2")]
    public void AnnotateSVs_ExonNumbersInTranscriptOrder(char strand, string expected)
    {
        var annotation = Annotate(strand, SVType.Deletion, 215, 225);

        Assert.Multiple(() =>
        {
            Assert.That(annotation.AffectedExons, Is.EqualTo(new[] { expected }));
            Assert.That(annotation.FunctionalImpact, Is.EqualTo("HIGH"));
        });
    }

    // Upstream of one transcript, outside the other: the gene is not listed as affected.
    [Test]
    public void AnnotateSVs_FlankingVariant_ListsNoGene()
    {
        var annotation = Annotate('+', SVType.Deletion, 150, 160);

        Assert.Multiple(() =>
        {
            Assert.That(annotation.AffectedGenes, Is.Empty);
            Assert.That(annotation.FunctionalImpact, Is.EqualTo("MODIFIER"));
        });
    }
}
