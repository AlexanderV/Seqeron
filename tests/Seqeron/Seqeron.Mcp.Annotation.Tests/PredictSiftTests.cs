using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class PredictSiftTests
{
    // Case c0003 of VariantAnnotator_Sift_Tests: values of sift4g's sift_scores.cpp (compiled unmodified, B21 F74).
    private const string Query = "GHEEWPEFSCMRKCMW";

    private static readonly string[] Homologs =
    [
        "GXEEWXXXXXMRKCMW", "GHEEPPEFSCMRKCGW", "XXXXWPEFSCMXXXXX", "GHEEWPEFSCMRKCMX", "GREWWPEFSKMRKCMW",
        "GHEEWPEFSCMXXXXM", "XXXXXXEFSCMRKCMX", "GHEEWPEFSCMRKCMW", "GHEEWPEFSCMRKCMW"
    ];

    [Test]
    public void PredictSift_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.PredictSift(Query, Homologs, ["H2A"]));
        Assert.That(AnnotationTools.PredictSift(Query, Homologs, []).Predictions, Is.Empty);
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictSift("", Homologs, ["H2A"]));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.PredictSift(Query, null!, ["H2A"]));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.PredictSift(Query, Homologs, null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictSift(Query, ["GHEE"], ["H2A"]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictSift(Query, Homologs, ["A2S"]));
        Assert.Throws<FormatException>(() => AnnotationTools.PredictSift(Query, Homologs, ["2S"]));
    }

    [Test]
    public void PredictSift_Binding_ScoresMatchTheReferenceCode()
    {
        var result = AnnotationTools.PredictSift(Query, Homologs, ["H2A", "G1A", "H2K"], medianThreshold: 3.0);

        Assert.That(result.TotalSequences, Is.EqualTo(4));
        Assert.Multiple(() =>
        {
            var h2a = result.Predictions[0];
            Assert.That(h2a.Score, Is.EqualTo(0.1927111549).Within(1e-9));
            Assert.That(h2a.Prediction, Is.EqualTo("Tolerated"));
            Assert.That(h2a.SequencesAtPosition, Is.EqualTo(4));
            Assert.That(h2a.MedianSequenceInformation, Is.EqualTo(4.321928).Within(1e-5));
            Assert.That(h2a.TotalSequences, Is.EqualTo(4));

            // position 1 is conserved in all four sequences: one residue, every substitution scores 0
            Assert.That(result.Predictions[1].Score, Is.EqualTo(0.0));
            Assert.That(result.Predictions[1].Prediction, Is.EqualTo("Deleterious"));
            Assert.That(result.Predictions[2].Score, Is.EqualTo(0.6363939876).Within(1e-9));
        });
    }

    [Test]
    public void PredictSift_Binding_SwitchesFollowTheLibrary()
    {
        // homologs 100 % identical to the query over their aligned columns are removed by default (sift4g), kept above 100 %
        Assert.That(AnnotationTools.PredictSift(Query, Homologs, ["H2A"]).TotalSequences, Is.EqualTo(4));
        Assert.That(AnnotationTools.PredictSift(Query, Homologs, ["H2A"], maxSequenceIdentity: 101).TotalSequences, Is.EqualTo(10));
    }
}
