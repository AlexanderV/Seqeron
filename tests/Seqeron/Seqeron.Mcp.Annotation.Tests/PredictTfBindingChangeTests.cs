using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class PredictTfBindingChangeTests
{
    // AP-1 site TGACTCA at index 20..26; the SNV at contextOffset 20 (default) mutates its first base.
    private const string Context = "CCGGAAGCTTACGGATCCATTGACTCAGGCCTTAAGGCCAT";
    private static readonly string[] Sites = ["TGACTCA", "TGAGTCA", "TGACTCA", "TGAGTCA", "TGACTAA"];

    private static AnnotatorVariantDto SnvAt20() => new("chr1", 100, "T", "A", "SNV", null, null);

    private static List<TfMotifInputDto> Ap1() => new() { new TfMotifInputDto("AP-1", 5.0, Sites) };

    [Test]
    public void PredictTfBindingChange_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.PredictTfBindingChange(SnvAt20(), Ap1(), Context));

        Assert.Throws<ArgumentNullException>(
            () => AnnotationTools.PredictTfBindingChange(null!, Ap1(), Context));
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.PredictTfBindingChange(SnvAt20(), Ap1(), ""));
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.PredictTfBindingChange(SnvAt20(), new List<TfMotifInputDto>(), Context));

        // Non-SNV variant is rejected by the wrapper guard.
        var deletion = new AnnotatorVariantDto("chr1", 100, "TA", "T", "Deletion", null, null);
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.PredictTfBindingChange(deletion, Ap1(), Context));
    }

    [Test]
    public void PredictTfBindingChange_SitesAndCounts_GiveLogOddsScores()
    {
        // Oracle: Biopython 1.89 pssm, pseudocounts = background = 0.25, best window over both strands.
        var counts = new IReadOnlyList<double>[]
        {
            [0, 0, 5, 0, 0, 1, 5], [0, 0, 0, 3, 0, 4, 0], [0, 5, 0, 2, 0, 0, 0], [5, 0, 0, 0, 5, 0, 0]
        };

        foreach (var motif in new[] { new TfMotifInputDto("AP-1", 5.0, Sites), new TfMotifInputDto("AP-1", 5.0, Counts: counts) })
        {
            var change = AnnotationTools.PredictTfBindingChange(SnvAt20(), [motif], Context).Changes.Single();

            Assert.Multiple(() =>
            {
                Assert.That(change.TfName, Is.EqualTo("AP-1"));
                Assert.That(change.RefScore, Is.EqualTo(11.65475216823714).Within(1e-9));
                Assert.That(change.AltScore, Is.EqualTo(7.26243474545838).Within(1e-9));
                Assert.That(change.ScoreDifference, Is.EqualTo(4.39231742277876).Within(1e-9));
            });
        }
    }

    [Test]
    public void PredictTfBindingChange_MotifWithoutSitesOrCounts_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictTfBindingChange(
            SnvAt20(), [new TfMotifInputDto("AP-1", 5.0)], Context));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictTfBindingChange(
            SnvAt20(), [new TfMotifInputDto("AP-1", 5.0, Counts: [[1.0], [0.0]])], Context));
    }

    [Test]
    public void PredictTfBindingChange_SmallChange_IsFilteredOut()
    {
        // An identical alternate base leaves refScore == altScore, so nothing is reported.
        var silent = new AnnotatorVariantDto("chr1", 100, "T", "T", "SNV", null, null);
        var result = AnnotationTools.PredictTfBindingChange(silent, Ap1(), Context);
        Assert.That(result.Changes, Is.Empty);
    }
}
