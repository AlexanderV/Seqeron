// EPIGEN-CHROM-001 — PredictImprintedGenes (allelic-difference screen) and PredictImprintedGenesFromAlleleCounts (Fisher + BH)
// Oracle: scipy.stats.fisher_exact two-sided p-values and a BH adjustment (numpy) of six allele-count tables.
// Criteria: Akbari et al. 2022 eLife 11:e77898 (allelic DMR: p < 0.001, |methylation difference| > 0.20); Court et al. 2014 Genome Res 24:554 (> 0.3).

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_Imprinting_Tests
{
    // (id, start, end, matMeth, matUnmeth, patMeth, patUnmeth); scipy fisher_exact p / BH q / delta:
    // G1 6.699175284224095e-33 / 2.00975259e-32 / +0.8   G2 0.20070760013598074 / 0.240849120 / +0.1   G3 2.310326429897527e-08 / 4.62065286e-08 / -0.4
    // G4 0.14086687306501544 / 0.211300310 / +0.4         G5 2.208760693199503e-59 / 1.32525642e-58 / +1.0   G6 0.5712421394829712 / 0.571242139 / -0.05
    private static readonly (string, int, int, long, long, long, long)[] Genes =
    [
        ("G1", 0, 10, 90, 10, 10, 90), ("G2", 0, 10, 60, 40, 50, 50), ("G3", 0, 10, 30, 70, 70, 30),
        ("G4", 0, 10, 5, 5, 1, 9), ("G5", 0, 10, 100, 0, 0, 100), ("G6", 0, 10, 45, 55, 50, 50)
    ];

    [Test]
    public void FromAlleleCounts_ReportsScipyFisherPValuesAndBhQValues()
    {
        var all = EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(Genes, maxQValue: 1.0, minDifference: 0.0).ToDictionary(g => g.GeneId);
        double[] p = [6.699175284224095e-33, 0.20070760013598074, 2.310326429897527e-08, 0.14086687306501544, 2.208760693199503e-59, 0.5712421394829712];
        double[] q = [2.00975259e-32, 0.240849120, 4.62065286e-08, 0.211300310, 1.32525642e-58, 0.571242139];
        for (int i = 0; i < 6; i++)
        {
            var g = all[$"G{i + 1}"];
            Assert.That(g.PValue!.Value, Is.EqualTo(p[i]).Within(1e-9 * p[i]), g.GeneId);
            Assert.That(g.QValue!.Value, Is.EqualTo(q[i]).Within(1e-8 * q[i]), g.GeneId);
        }
    }

    [Test]
    public void FromAlleleCounts_DefaultCriteria_SelectAllelicDmrsWithOrigin()
    {
        var hits = EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(Genes).ToList();
        Assert.That(hits.Select(h => h.GeneId), Is.EqualTo(new[] { "G1", "G3", "G5" }));
        Assert.That(hits.Select(h => h.ParentalOrigin), Is.EqualTo(new[] { "Maternal", "Paternal", "Maternal" }));
        Assert.That(hits.Select(h => h.ImprintingScore), Is.EqualTo(new[] { 0.8, 0.4, 1.0 }).Within(1e-12));
        Assert.That(hits.All(h => h.HasDMR));
    }

    [Test]
    public void FromAlleleCounts_DifferenceCutoffIsStrict_AndUntestableGenesNeverReported()
    {
        // G3 has |delta| = 0.4 exactly (0.3 vs 0.7): strict '>' drops it at 0.4 and keeps it below.
        Assert.That(EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(Genes, 0.001, 0.4).Select(g => g.GeneId), Is.EqualTo(new[] { "G1", "G5" }));
        var untestable = new[] { ("U", 0, 1, 0L, 0L, 5L, 5L) };
        Assert.That(EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(untestable, 1.0, 0.0), Is.Empty);
    }

    [Test]
    public void FromAlleleCounts_RejectsInvalidInput()
    {
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(Genes, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(Genes, 0.5, 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts([("X", 0, 1, -1L, 1L, 1L, 1L)]));
    }

    [Test]
    public void FractionScreen_RejectsOutOfDomainInput()
    {
        var ok = new[] { ("A", 0, 10, 0.9, 0.1) };
        Assert.DoesNotThrow(() => EpigeneticsAnalyzer.PredictImprintedGenes(ok).ToList());
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.PredictImprintedGenes(null!));
#pragma warning disable CS0618 // retired legacy overload: its minDifference contract is still locked
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesLegacy(ok, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesLegacy(ok, 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenesLegacy(ok, double.NaN));
#pragma warning restore CS0618
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenes([("B", 0, 10, double.NaN, 0.1)]));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenes([("C", 0, 10, 1.2, 0.1)]));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.PredictImprintedGenes([("D", 0, 10, 0.5, -0.1)]));
    }

    // Equal allele methylation is never an imprint (it used to be labelled "Paternal" when minDifference was 0).
    [Test]
    public void FractionScreen_EqualAlleles_NeverReported()
    {
#pragma warning disable CS0618
        Assert.That(EpigeneticsAnalyzer.PredictImprintedGenesLegacy([("E", 0, 10, 0.5, 0.5)], 1e-9), Is.Empty);
#pragma warning restore CS0618
        Assert.That(EpigeneticsAnalyzer.PredictImprintedGenes([("E", 0, 10, 0.5, 0.5)]), Is.Empty);
    }
}
