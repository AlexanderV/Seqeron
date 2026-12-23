// MCP-ONCO-001 - MCP tool `segment_allele_specific_aspcf_samples` (delegates to OncologyAnalyzer.SegmentAlleleSpecificAspcfSamples(IReadOnlyList<AspcfSampleInput>, int, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 102, "seed required (library default = wall clock)"; ASM-7)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S174 / D174 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (sections F65, F66), tests/TestSpecs/ONCO-ASCAT-001.md M-MALEX-9..11, C-MALEX-2, M-ASPCF-1
// Source: VanLoo-lab/ascat master, ASCAT/R/ascat.aspcf.R - the multi-sample runner is ASCAT's per-sample
//   ascat.aspcf sharing ONE random stream, which is drawn from only by the male X non-PAR re-genotyping; a cohort of
//   samples with no germline-homozygous re-genotyping therefore segments exactly as each sample would alone;
//   https://github.com/VanLoo-lab/ascat
// Source: Ross EM et al. (2021), Bioinformatics 37(13):1909-1911 (ASCAT 3); Nilsen G et al. (2012), BMC Genomics
//   13:591 (the ASPCF dynamic programme and its penalty); https://doi.org/10.1186/1471-2164-13-591
// The per-sample segmentation asserted below is the R-locked oracle of ONCO-ASCAT-001 M-ASPCF-1 (ascat.aspcf run in
// R 4.3 on these exact 80 loci), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SegmentAlleleSpecificAspcfSamplesTests
{
    #region segment_allele_specific_aspcf_samples

    // S174 - schema / ASM-7: the seed is REQUIRED (the library default is the wall clock), the sample list is
    // required, each sample needs one germline genotype per locus, and the ASPCF penalty must be positive.
    [Test]
    public void SegmentAlleleSpecificAspcfSamples_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SegmentAlleleSpecificAspcfSamples(Cohort(), seed: 1));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SegmentAlleleSpecificAspcfSamples(null!, seed: 1));
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAspcfSamples(
                [Sample(), null!], seed: 1), "ONCO-ASCAT-001 C-MALEX-2: a sample entry may not be null");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAspcfSamples(
                Cohort(), seed: 1, penalty: 0.0), "ONCO-ASCAT-001: the ASPCF penalty is positive (Nilsen 2012)");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAspcfSamples(
                [new AspcfSampleInputItem(AspcfTrackData.StepTrack(), [true, false])], seed: 1),
                "ONCO-ASCAT-001: one germline genotype per locus");
        });
    }

    // D174 - ONCO-ASCAT-001 M-ASPCF-1 (ascat.aspcf run in R 4.3): a cohort of two samples that both carry the step
    // track, all loci heterozygous and no sex model, draws nothing from the shared random stream, so each sample
    // segments into loci 1-40 and 41-80 with logR levels -0.023564999999999999 / 0.60321000000000002 and BAF
    // 0.5 / 0.75129407874999998.
    [Test]
    public void SegmentAlleleSpecificAspcfSamples_Binding_InvokesSuccessfully()
    {
        var segmentations = OncologyTools.SegmentAlleleSpecificAspcfSamples(Cohort(), seed: 1, penalty: 70.0);

        Assert.That(segmentations, Has.Count.EqualTo(2),
            "ONCO-ASCAT-001 F65: one segmentation per sample, in input order (ascat.aspcf)");
        Assert.Multiple(() =>
        {
            foreach (var (segmentation, index) in segmentations.Select((s, i) => (s, i)))
            {
                Assert.That(segmentation.Segments, Has.Count.EqualTo(2),
                    $"ONCO-ASCAT-001 M-ASPCF-1: sample {index + 1} has 2 segments (ascat.aspcf in R)");
                Assert.That(segmentation.Segments[0].MeanLogR, Is.EqualTo(-0.023564999999999999).Within(5e-16),
                    $"ONCO-ASCAT-001 M-ASPCF-1: sample {index + 1} logR level 1 (ascat.aspcf in R)");
                Assert.That(segmentation.Segments[1].MeanLogR, Is.EqualTo(0.60321000000000002).Within(5e-16),
                    $"ONCO-ASCAT-001 M-ASPCF-1: sample {index + 1} logR level 2 (ascat.aspcf in R)");
                Assert.That(segmentation.Segments[0].MeanBaf, Is.EqualTo(0.5).Within(5e-16),
                    $"ONCO-ASCAT-001 M-ASPCF-1: sample {index + 1} balanced BAF shrunk to 0.5 (ASCAT)");
                Assert.That(segmentation.Segments[1].MeanBaf, Is.EqualTo(0.75129407874999998).Within(5e-16),
                    $"ONCO-ASCAT-001 M-ASPCF-1: sample {index + 1} imbalanced BAF level (ascat.aspcf in R)");
                Assert.That((segmentation.Segments[0].LocusCount, segmentation.Segments[1].LocusCount),
                    Is.EqualTo((40, 40)),
                    $"ONCO-ASCAT-001 M-ASPCF-1: sample {index + 1} splits 40/40 (ascat.aspcf in R)");
            }
        });
    }

    // D174 / ONCO-ASCAT-001 F66: with no re-genotyping nothing is drawn from the stream, so the seed cannot change
    // the result - a different seed gives the identical segmentation (ASM-7: the tool is deterministic in its
    // arguments).
    [Test]
    public void SegmentAlleleSpecificAspcfSamples_Binding_SeedOnlyDrivesRegenotyping()
    {
        var first = OncologyTools.SegmentAlleleSpecificAspcfSamples(Cohort(), seed: 1);
        var again = OncologyTools.SegmentAlleleSpecificAspcfSamples(Cohort(), seed: 99);

        Assert.Multiple(() =>
        {
            Assert.That(again[0].SegmentedLogR, Is.EqualTo(first[0].SegmentedLogR),
                "ONCO-ASCAT-001 F66: an all-heterozygous cohort draws nothing from the stream (ascat.aspcf)");
            Assert.That(again[0].SegmentedBaf, Is.EqualTo(first[0].SegmentedBaf),
                "ONCO-ASCAT-001 F66: and its segmented BAF is unchanged too (ascat.aspcf)");
        });
    }

    // D174 / ONCO-ASCAT-001 C-MALEX-2: an empty cohort segments nothing.
    [Test]
    public void SegmentAlleleSpecificAspcfSamples_Binding_EmptyCohortIsEmpty()
    {
        Assert.That(OncologyTools.SegmentAlleleSpecificAspcfSamples(Array.Empty<AspcfSampleInputItem>(), seed: 1),
            Is.Empty,
            "ONCO-ASCAT-001 C-MALEX-2: no samples, no segmentations");
    }

    private static AspcfSampleInputItem Sample() =>
        new(AspcfTrackData.StepTrack(), [.. Enumerable.Repeat(true, 80)]);

    private static AspcfSampleInputItem[] Cohort() => [Sample(), Sample()];

    #endregion
}
