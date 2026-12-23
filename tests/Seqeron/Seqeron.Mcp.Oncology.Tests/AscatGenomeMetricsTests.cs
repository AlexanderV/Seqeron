// MCP-ONCO-001 - MCP tool `ascat_genome_metrics` (delegates to OncologyAnalyzer.ComputeAscatGenomeMetrics(IEnumerable<AlleleSpecificSegment>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S015 / D015 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PLOIDY-001 - docs/Evidence/ONCO-PLOIDY-001-Evidence.md, tests/TestSpecs/ONCO-PLOIDY-001.md G1-G9 (FIN-B24 F30)
// Source: ASCAT `ascat.metrics` (VanLoo-lab/ascat master, R/ascat.metrics.R) - mode_minA / mode_majA are the
//   length-weighted modes of the minor and major allele copy numbers over the autosomes (values above 5 are
//   capped and pooled), WGD is read off the modes, GI = round(1 - baseline/sum(size), 4) and
//   LOH = round(sum(size[nMinor == 0])/sum(size), 4); https://github.com/VanLoo-lab/ascat
// Source: Van Loo P et al. (2010), PNAS 107(39):16910-16915 (ASCAT);
//   https://doi.org/10.1073/pnas.1009843107
// The expected numbers are the output of that R function run on the same segment tables
// (ONCO-PLOIDY-001 G1-G9), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AscatGenomeMetricsTests
{
    #region ascat_genome_metrics

    // S015 - schema: the segment list is required, coordinates must not be inverted, allele copy numbers are
    // non-negative, and a profile without an autosomal segment has no mode at all (ASCAT's R code errors on a
    // zero-length mode), so it is rejected.
    [Test]
    public void AscatGenomeMetrics_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AscatGenomeMetrics(DiploidGenome()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AscatGenomeMetrics(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AscatGenomeMetrics(
                [new AlleleSpecificSegmentItem("1", 100, 50, 2, 1)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.AscatGenomeMetrics(
                [new AlleleSpecificSegmentItem("1", 0, 50, 2, -1)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.AscatGenomeMetrics(
                [
                    new AlleleSpecificSegmentItem("X", 0, 1_000_000, 1, 1),
                    new AlleleSpecificSegmentItem("chrY", 0, 1_000_000, 1, 0),
                ]),
                "ONCO-PLOIDY-001: with no autosomal segment ASCAT's autosomal profile is empty and the mode " +
                "is undefined");
        });
    }

    // D015 - ONCO-PLOIDY-001 G1 (ASCAT ascat.metrics in R 4.3.3): a diploid genome of 50 + 40 Mb at 1:1 and
    // 30 Mb at 2:1 has modes 1 and 1, no whole-genome doubling, GI = 0.25 and LOH = 0.
    [Test]
    public void AscatGenomeMetrics_Binding_InvokesSuccessfully()
    {
        var metrics = OncologyTools.AscatGenomeMetrics(DiploidGenome());

        Assert.Multiple(() =>
        {
            Assert.That(metrics.ModeMinorAllele, Is.EqualTo(1), "ONCO-PLOIDY-001 G1: mode_minA (ASCAT R)");
            Assert.That(metrics.ModeMajorAllele, Is.EqualTo(1), "ONCO-PLOIDY-001 G1: mode_majA (ASCAT R)");
            Assert.That(metrics.WgdStatus, Is.EqualTo("NoWgd"), "ONCO-PLOIDY-001 G1: WGD (ASCAT R)");
            Assert.That(metrics.WgdLabel, Is.EqualTo("0"), "ONCO-PLOIDY-001 G1: WGD label (ASCAT R)");
            Assert.That(metrics.GenomicInstability, Is.EqualTo(0.25),
                "ONCO-PLOIDY-001 G1: GI = round(1 - baseline/sum(size), 4) (ASCAT R)");
            Assert.That(metrics.LossOfHeterozygosity, Is.EqualTo(0.0),
                "ONCO-PLOIDY-001 G1: LOH = round(sum(size[nMinor = 0])/sum(size), 4) (ASCAT R)");
        });
    }

    // D015 / ONCO-PLOIDY-001 G2, G3, G5: a doubled genome (modes 2:2) is "1", a mode of 3 on the major allele
    // is "1+", and a mode of 0 leaves the WGD status and GI unavailable - the undefined GI reaches the model
    // as JSON null (INV-7).
    [Test]
    public void AscatGenomeMetrics_Binding_WgdLabelsFollowTheAlleleModes()
    {
        var doubled = OncologyTools.AscatGenomeMetrics(
        [
            new AlleleSpecificSegmentItem("1", 1, 60_000_000, 2, 2),
            new AlleleSpecificSegmentItem("2", 1, 50_000_000, 2, 0),
            new AlleleSpecificSegmentItem("3", 1, 20_000_000, 1, 1),
            new AlleleSpecificSegmentItem("4", 1, 10_000_000, 3, 2),
        ]);
        var wgdPlus = OncologyTools.AscatGenomeMetrics(
        [
            new AlleleSpecificSegmentItem("1", 1, 70_000_000, 3, 1),
            new AlleleSpecificSegmentItem("2", 1, 30_000_000, 2, 2),
            new AlleleSpecificSegmentItem("3", 1, 20_000_000, 2, 2),
        ]);
        var modeZero = OncologyTools.AscatGenomeMetrics(
        [
            new AlleleSpecificSegmentItem("1", 1, 60_000_000, 0, 0),
            new AlleleSpecificSegmentItem("2", 1, 40_000_000, 1, 1),
        ]);

        Assert.Multiple(() =>
        {
            Assert.That((doubled.ModeMinorAllele, doubled.ModeMajorAllele, doubled.WgdLabel), Is.EqualTo((2, 2, "1")),
                "ONCO-PLOIDY-001 G2: modes 2:2 are one whole-genome doubling (ASCAT R)");
            Assert.That(doubled.GenomicInstability, Is.EqualTo(0.5714), "ONCO-PLOIDY-001 G2: GI (ASCAT R)");
            Assert.That(doubled.LossOfHeterozygosity, Is.EqualTo(0.3571), "ONCO-PLOIDY-001 G2: LOH (ASCAT R)");
            Assert.That((wgdPlus.ModeMinorAllele, wgdPlus.ModeMajorAllele, wgdPlus.WgdLabel), Is.EqualTo((1, 3, "1+")),
                "ONCO-PLOIDY-001 G3: a major-allele mode of 3 is more than one doubling (ASCAT R)");
            Assert.That(wgdPlus.GenomicInstability, Is.EqualTo(0.5833), "ONCO-PLOIDY-001 G3: GI (ASCAT R)");
            Assert.That(modeZero.WgdStatus, Is.EqualTo("NotAvailable"),
                "ONCO-PLOIDY-001 G5: a mode of 0 leaves the WGD status unavailable (ASCAT R)");
            Assert.That(modeZero.WgdLabel, Is.EqualTo("NA"), "ONCO-PLOIDY-001 G5: WGD label NA (ASCAT R)");
            Assert.That(modeZero.GenomicInstability, Is.Null,
                "ONCO-PLOIDY-001 G5: GI is undefined and reaches the model as JSON null (INV-7)");
            Assert.That(modeZero.LossOfHeterozygosity, Is.EqualTo(0.6), "ONCO-PLOIDY-001 G5: LOH (ASCAT R)");
        });
    }

    // D015 / ONCO-PLOIDY-001 G6, G7: ASCAT ignores the sex chromosomes (a 150 Mb X segment at 2:2 would
    // otherwise set the mode to 2) and caps allele copy numbers above 5, pooling 6 and 7 into 5.
    [Test]
    public void AscatGenomeMetrics_Binding_SexChromosomesExcludedAndHighCopyNumbersCapped()
    {
        var withX = OncologyTools.AscatGenomeMetrics(
        [
            new AlleleSpecificSegmentItem("1", 1, 30_000_000, 1, 1),
            new AlleleSpecificSegmentItem("2", 1, 20_000_000, 2, 2),
            new AlleleSpecificSegmentItem("X", 1, 150_000_000, 2, 2),
        ]);
        var capped = OncologyTools.AscatGenomeMetrics(
        [
            new AlleleSpecificSegmentItem("1", 1, 8_000_000, 6, 1),
            new AlleleSpecificSegmentItem("2", 1, 8_000_000, 7, 0),
            new AlleleSpecificSegmentItem("3", 1, 10_000_000, 2, 2),
            new AlleleSpecificSegmentItem("4", 1, 5_000_000, 1, 1),
        ]);

        Assert.Multiple(() =>
        {
            Assert.That((withX.ModeMinorAllele, withX.ModeMajorAllele), Is.EqualTo((1, 1)),
                "ONCO-PLOIDY-001 G6: sexchromosomes = X/Y are excluded from the mode (ASCAT R)");
            Assert.That(withX.GenomicInstability, Is.EqualTo(0.4), "ONCO-PLOIDY-001 G6: GI (ASCAT R)");
            Assert.That((capped.ModeMinorAllele, capped.ModeMajorAllele), Is.EqualTo((1, 5)),
                "ONCO-PLOIDY-001 G7: 6 and 7 are capped to 5 and pooled, so 16 Mb beats the 10 Mb at 2 (ASCAT R)");
            Assert.That(capped.WgdLabel, Is.EqualTo("1+"), "ONCO-PLOIDY-001 G7: WGD label (ASCAT R)");
            Assert.That(capped.GenomicInstability, Is.EqualTo(0.6774), "ONCO-PLOIDY-001 G7: GI (ASCAT R)");
            Assert.That(capped.LossOfHeterozygosity, Is.EqualTo(0.2581), "ONCO-PLOIDY-001 G7: LOH (ASCAT R)");
        });
    }

    // ONCO-PLOIDY-001 G1 dataset.
    private static AlleleSpecificSegmentItem[] DiploidGenome() =>
    [
        new("1", 1, 50_000_000, 1, 1),
        new("2", 1, 40_000_000, 1, 1),
        new("3", 1, 30_000_000, 2, 1),
    ];

    #endregion
}
