using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// impute_knn / epigenetic_age_cohort. Expected values are R 4.3.3 outputs: Bioconductor impute 1.76.0 `impute.knn`
/// (built from the source tarball) and the unmodified StepwiseAnalysis.R (aldringsvitenskap/epigeneticclock) with
/// normalizeData = FALSE; the library tests lock the full 21,368-probe BMIQ cohort.
/// </summary>
[TestFixture]
public class ImputeKnnToolsTests
{
    // set.seed(5); x <- matrix(round(runif(12*4), 3), 12, 4); x[sample(48, 9)] <- NA; impute.knn(x, k = 3)$data
    private static readonly double?[][] Input =
    {
        new double?[] { 0.2, 0.318, 0.14, 0.595 }, new double?[] { 0.685, 0.559, 0.48, 0.598 },
        new double?[] { 0.917, null, 0.437, 0.398 }, new double?[] { 0.284, 0.202, null, null },
        new double?[] { 0.105, 0.388, 0.142, 0.816 }, new double?[] { null, 0.888, 0.955, null },
        new double?[] { 0.528, 0.555, 0.445, null }, new double?[] { null, null, 0.059, 0.533 },
        new double?[] { 0.957, 0.89, 0.275, 0.929 }, new double?[] { 0.11, 0.721, 0.031, null },
        new double?[] { 0.273, 0.211, 0.014, 0.76 }, new double?[] { 0.491, 0.226, 0.487, 0.069 },
    };

    [Test]
    public void ImputeKnn_MatchesImputeKnnOfR()
    {
        var result = AnnotationTools.ImputeKnn(Input, k: 3);
        Assert.Multiple(() =>
        {
            Assert.That(result.Data[2][1], Is.EqualTo(0.557).Within(1e-12));
            Assert.That(result.Data[3][2], Is.EqualTo(0.213666666666667).Within(1e-12));
            Assert.That(result.Data[3][3], Is.EqualTo(0.474666666666667).Within(1e-12));
            Assert.That(result.Data[5][0], Is.EqualTo(0.723333333333333).Within(1e-12));
            Assert.That(result.Data[5][3], Is.EqualTo(0.7635).Within(1e-12));
            Assert.That(result.Data[6][3], Is.EqualTo(0.355).Within(1e-12));
            Assert.That(result.Data[7][0], Is.EqualTo(0.194333333333333).Within(1e-12));
            Assert.That(result.Data[7][1], Is.EqualTo(0.416666666666667).Within(1e-12));
            Assert.That(result.Data[9][3], Is.EqualTo(0.648).Within(1e-12));
            Assert.That(result.Data[0][0], Is.EqualTo(0.2));
        });
    }

    [Test]
    public void ImputeKnn_RejectsRaggedAndEmptyMatrices()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.ImputeKnn(null!));
            Assert.Throws<ArgumentException>(() => AnnotationTools.ImputeKnn(Array.Empty<double?[]>()));
            Assert.Throws<ArgumentException>(() => AnnotationTools.ImputeKnn(new[] { new double?[] { 1, 2 }, new double?[] { 1 } }));
            Assert.Throws<ArgumentException>(() => AnnotationTools.ImputeKnn(new[] { new double?[] { double.PositiveInfinity } }));
        });
    }

    // StepwiseAnalysis.R, 2 samples, β_{i,s} = clip(0.06 + 0.86 g_i + 0.02 (s-1)(g_i-0.5) + 0.01 (s-1)
    //   + 0.08 (((7919 i + 104729 s) mod 1009)/1009 - 0.5), 0.005, 0.995); sample s misses every (90+3s)-th probe from s.
    [Test]
    public void EpigeneticAgeCohort_MatchesStepwiseAnalysisR_WithoutBmiq()
    {
        var probes = EpigeneticsAnalyzer.HorvathBmiqProbes.ToArray();
        var beta = new double?[probes.Length][];
        for (int i = 1; i <= probes.Length; i++)
        {
            double g = EpigeneticsAnalyzer.HorvathBmiqGoldStandard[probes[i - 1]];
            beta[i - 1] = new double?[2];
            for (int s = 1; s <= 2; s++)
            {
                double v = 0.06 + 0.86 * g + 0.02 * (s - 1) * (g - 0.5) + 0.01 * (s - 1)
                           + 0.08 * ((((7919L * i) + (104729L * s)) % 1009) / 1009.0 - 0.5);
                bool missing = i >= s && (i - s) % (90 + (3 * s)) == 0;
                beta[i - 1][s - 1] = missing ? null : Math.Min(Math.Max(v, 0.005), 0.995);
            }
        }

        var result = AnnotationTools.EpigeneticAgeCohort(probes, beta, normalizeBmiq: false);
        Assert.Multiple(() =>
        {
            Assert.That(result.KnnImputed, Is.True);
            Assert.That(result.Normalized, Is.False);
            Assert.That(result.MissingPerSample, Is.EqualTo(new[] { 230, 223 }));
            Assert.That(result.Ages[0]!.Value, Is.EqualTo(41.5433168259798).Within(1e-9));
            Assert.That(result.Ages[1]!.Value, Is.EqualTo(41.6744651958216).Within(1e-9));
        });
    }

    [Test]
    public void EpigeneticAgeCohort_RejectsShapeMismatch()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.EpigeneticAgeCohort(null!, new double?[1][]));
            Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAgeCohort(new[] { "cg1", "cg2" }, new[] { new double?[] { 0.1 } }));
            Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAgeCohort(
                new[] { "cg1", "cg2" }, new[] { new double?[] { 0.1, 0.2 }, new double?[] { 0.1 } }));
        });
    }
}
