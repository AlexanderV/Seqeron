using Seqeron.Genomics.Annotation;
using NUnit.Framework;
using static Seqeron.Genomics.Annotation.VariantAnnotator;
using Variant = Seqeron.Genomics.Annotation.VariantAnnotator.Variant;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// Biotype-dependent and regulatory-feature terms. Transcript expectations are the output of Ensembl VEP
/// release/115 (<c>--gff</c>) on the same models; the regulatory / motif expectations are the output of the
/// ensembl-variation release/115 API (<c>RegulatoryFeatureVariation</c> / <c>MotifFeatureVariation</c>).
/// </summary>
[TestFixture]
[Category("Annotation")]
public class VariantAnnotator_Biotype_Regulatory_Tests
{
    private static readonly string Reference =
        string.Concat(new string('C', 100), "ATGGCTGCTGCTGCTGCTGCTGCTGCTGCTTAA", new string('C', 267));

    private static Transcript Coding(string? biotype) =>
        new("T", "G", "N", "1", 91, 260, '+', [(91, 160), (201, 260)], [], 101, 230) { Biotype = biotype };

    private static Transcript MiRna(char strand) =>
        new("T", "G", "N", "1", 101, 180, strand, [(101, 180)], [], null, null)
        {
            Biotype = "miRNA",
            MatureMirnaRegions = [(111, 132)]
        };

    private static string Terms(int position, string reference, string alternate, Transcript transcript) =>
        string.Join(",", PredictFunctionalImpact(
            new Variant("1", position, reference, alternate, ClassifyVariant(reference, alternate)),
            transcript, Reference).Consequences);

    [TestCase(104, "G", "C", "MissenseVariant,NmdTranscriptVariant")]
    [TestCase(180, "C", "G", "IntronVariant,NmdTranscriptVariant")]
    [TestCase(50, "C", "G", "UpstreamGeneVariant")]
    [TestCase(350, "C", "G", "DownstreamGeneVariant")]
    public void NonsenseMediatedDecayTranscript_AddsNmdTerm(int position, string reference, string alternate, string terms)
    {
        Assert.That(Terms(position, reference, alternate, Coding("nonsense_mediated_decay")), Is.EqualTo(terms));
    }

    // Tier 2: mature_miRNA_variant replaces the exon / intron terms of the transcript.
    [TestCase('+', 120, "MatureMirnaVariant")]
    [TestCase('-', 120, "MatureMirnaVariant")]
    [TestCase('+', 150, "NonCodingTranscriptExonVariant")]
    [TestCase('+', 50, "UpstreamGeneVariant")]
    public void MiRnaTranscript_MatureRegion(char strand, int position, string terms)
    {
        string reference = Reference.Substring(position - 1, 1);
        Assert.That(Terms(position, reference, reference == "A" ? "G" : "A", MiRna(strand)), Is.EqualTo(terms));
    }

    // A transcript covered entirely: coding_transcript_variant is restricted to the protein_coding biotype.
    [TestCase(null, "CodingTranscriptVariant")]
    [TestCase("protein_coding", "CodingTranscriptVariant")]
    [TestCase("nonsense_mediated_decay", "NmdTranscriptVariant")]
    public void StructuralInversionOfWholeTranscript_DependsOnBiotype(string? biotype, string terms)
    {
        var inversion = new StructuralVariantAnalyzer.StructuralVariant(
            "sv", "1", 50, 300, StructuralVariantAnalyzer.SVType.Inversion, 251, 0, 0, null);

        var annotation = StructuralVariantAnalyzer.AnnotateSVs([inversion], [Coding(biotype)]).Single();

        Assert.That(string.Join(",", annotation.Consequences), Is.EqualTo(terms));
    }

    private static string Regulatory(string type, int position, string reference, string alternate) =>
        string.Join(",", AnnotateRegulatoryElements(
                new Variant("1", position, reference, alternate, ClassifyVariant(reference, alternate)),
                [("1", 200, 209, type, null, null, Array.Empty<string>())])
            .SelectMany(a => a.Consequences));

    [TestCase("enhancer", 205, "A", "G", "RegulatoryRegionVariant")]
    [TestCase("TFBS", 205, "A", "G", "TfBindingSiteVariant")]
    [TestCase("enhancer", 199, "CAAAAAAAAAAA", "C", "RegulatoryRegionAblation,RegulatoryRegionVariant")]
    [TestCase("motif_feature", 199, "CAAAAAAAAAAA", "C", "TfbsAblation,TfBindingSiteVariant")]
    [TestCase("enhancer", 199, "CAAAAAAAAAA", "CAAAAAAAAAAAAAAAAAAAA",
        "RegulatoryRegionAmplification,RegulatoryRegionVariant")]
    [TestCase("MotifFeature", 199, "CAAAAAAAAAA", "CAAAAAAAAAAAAAAAAAAAA", "TfbsAmplification,TfBindingSiteVariant")]
    public void RegulatoryFeatures_GetVepTerms(
        string type, int position, string reference, string alternate, string terms)
    {
        Assert.That(Regulatory(type, position, reference, alternate), Is.EqualTo(terms));
    }
}
