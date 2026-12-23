// MCP-ONCO-001 - MCP tool `segment_allele_specific_as_multipcf` (delegates to OncologyAnalyzer.SegmentAlleleSpecificAsMultiPcf(IReadOnlyList<IReadOnlyList<AlleleSpecificLocus>>, IReadOnlyList<bool>?, double, AsMultiPcfOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 104)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S172 / D172 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section "Multi-sample ascat.asmultipcf (F53)"), tests/TestSpecs/ONCO-ASCAT-001.md S-AMPCF-3, C-AMPCF-1
// Source: VanLoo-lab/ascat master, ASCAT/R/ascat.asmultipcf.R (ascat.asmultipcf, ASmultiPCFcompact, compactASMulti,
//   runFastASMultiPCF, expandMulti, mirrorBafMatrix, madWinsMatrixWithNA) - the cohort shares one breakpoint set, one
//   germline genotype vector applies to every sample, BAF is segmented at heterozygous probes only, and the segments
//   tile each sample's probes; https://github.com/VanLoo-lab/ascat
// Source: Nilsen G et al. (2012), BMC Genomics 13:591 - the PCF penalty gamma charges each additional segment, so a
//   large penalty makes one segment per chromosome optimal; https://doi.org/10.1186/1471-2164-13-591
// Source: ascat.asmultipcf.R run in R 4.3.3 fails on a single sample and on a single-probe chromosome
//   ("incorrect number of subscripts on matrix"), which is why both are rejected here (ONCO-ASCAT-001 C-AMPCF-1).
// The numeric multi-sample oracle (ascat.asmultipcf run in R on the deterministic cohorts of ONCO-ASCAT-001
// M-AMPCF-*) stays in the backing unit, which locks the joint breakpoints and levels; this fixture pins the MCP
// contract - the output shape, the penalty semantics and the rejections - and takes no expected value from this
// library's output.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SegmentAlleleSpecificAsMultipcfTests
{
    #region segment_allele_specific_as_multipcf

    // S172 / C-AMPCF-1 - schema: the cohort is required and needs at least two samples over the same probe set (R
    // fails on one sample), one germline genotype per probe, no single-probe chromosome, a positive finite penalty,
    // per-sample weights of length S or 2S, and finite logR with BAF in [0, 1].
    [Test]
    public void SegmentAlleleSpecificAsMultipcf_Schema_ValidatesCorrectly()
    {
        var cohort = Cohort();
        var heterozygous = GermlineHeterozygous();

        Assert.DoesNotThrow(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(cohort, heterozygous));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                [cohort[0]], heterozygous),
                "ONCO-ASCAT-001 C-AMPCF-1: ascat.asmultipcf fails on one sample - use segment_allele_specific_aspcf");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                cohort, [.. heterozygous.Take(10)]),
                "ONCO-ASCAT-001: one germline genotype per probe");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                [cohort[0], [.. cohort[1].Select(l => l with { Position = l.Position + 1 })]], heterozygous),
                "ONCO-ASCAT-001 C-AMPCF-1: every sample must carry the same probe set");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                [.. cohort.Select(s => (IReadOnlyList<AlleleSpecificLocusItem>)[.. s, new AlleleSpecificLocusItem("9", 1, 0.0, 0.5)])],
                [.. heterozygous, true]),
                "ONCO-ASCAT-001 C-AMPCF-1: a single-probe chromosome makes ascat.asmultipcf fail in R");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                cohort, heterozygous, penalty: 0.0),
                "ONCO-ASCAT-001: the PCF penalty is positive (Nilsen et al. 2012)");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                cohort, heterozygous, penalty: double.NaN));
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                cohort, heterozygous, 70.0, new AsMultipcfOptionsItem { SampleWeights = [1.0, 1.0, 1.0] }),
                "ONCO-ASCAT-001: wsample has length S or 2S");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                cohort, heterozygous, 70.0, new AsMultipcfOptionsItem { SampleWeights = [1.0, -1.0] }),
                "ONCO-ASCAT-001: a sample weight is non-negative");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                [cohort[0], [.. cohort[1].Select((l, i) => i == 0 ? l with { Baf = 1.5 } : l)]], heterozygous),
                "ONCO-ASCAT-001: a BAF is a fraction in [0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentAlleleSpecificAsMultipcf(
                [cohort[0], [.. cohort[1].Select((l, i) => i == 0 ? l with { LogR = double.PositiveInfinity } : l)]], heterozygous),
                "ONCO-ASCAT-001 F59: an infinite logR is rejected (NaN, R's NA, is accepted)");
        });
    }

    // D172 - ONCO-ASCAT-001 S-AMPCF-3 (ascat.asmultipcf output contract): every sample is segmented over the shared
    // probe set, its segments tile all 120 probes, the one germline genotype vector is returned with each sample, and
    // the segmented BAF exists exactly at the heterozygous probes.
    [Test]
    public void SegmentAlleleSpecificAsMultipcf_Binding_InvokesSuccessfully()
    {
        var heterozygous = GermlineHeterozygous();

        var segmentations = OncologyTools.SegmentAlleleSpecificAsMultipcf(Cohort(), heterozygous);

        Assert.That(segmentations, Has.Count.EqualTo(2),
            "ONCO-ASCAT-001 S-AMPCF-3: one segmentation per sample, in input order (ascat.asmultipcf)");
        Assert.Multiple(() =>
        {
            foreach (var (segmentation, index) in segmentations.Select((s, i) => (s, i)))
            {
                Assert.That(segmentation.Segments.Sum(s => s.LocusCount), Is.EqualTo(120),
                    $"ONCO-ASCAT-001 S-AMPCF-3: sample {index + 1} segments tile its probes (ascat.asmultipcf)");
                Assert.That(segmentation.GermlineHeterozygous, Is.EqualTo(heterozygous),
                    $"ONCO-ASCAT-001 S-AMPCF-3: sample {index + 1} carries the one shared germline vector");
                for (int probe = 0; probe < heterozygous.Length; probe++)
                {
                    Assert.That(double.IsNaN(segmentation.SegmentedBaf[probe]), Is.EqualTo(!heterozygous[probe]),
                        $"ONCO-ASCAT-001 S-AMPCF-3: sample {index + 1} probe {probe + 1} - BAF is segmented at " +
                        "heterozygous probes only (ascat.asmultipcf)");
                }
            }
        });
    }

    // D172 / ONCO-ASCAT-001 S-AMPCF-3: omitting the germline genotypes means every probe is heterozygous, so the
    // result is identical to passing an all-heterozygous vector.
    [Test]
    public void SegmentAlleleSpecificAsMultipcf_Binding_DefaultGenotypesAreAllHeterozygous()
    {
        var cohort = Cohort();

        var defaulted = OncologyTools.SegmentAlleleSpecificAsMultipcf(cohort);
        var allHeterozygous = OncologyTools.SegmentAlleleSpecificAsMultipcf(
            cohort, [.. Enumerable.Repeat(true, 120)]);

        Assert.Multiple(() =>
        {
            for (int sample = 0; sample < 2; sample++)
            {
                Assert.That(defaulted[sample].SegmentedLogR, Is.EqualTo(allHeterozygous[sample].SegmentedLogR),
                    $"ONCO-ASCAT-001 S-AMPCF-3: sample {sample + 1} logR (ascat.asmultipcf default genotypes)");
                Assert.That(defaulted[sample].SegmentedBaf, Is.EqualTo(allHeterozygous[sample].SegmentedBaf),
                    $"ONCO-ASCAT-001 S-AMPCF-3: sample {sample + 1} BAF (ascat.asmultipcf default genotypes)");
            }
        });
    }

    // D172 / Nilsen et al. (2012): the penalty charges every additional segment, so a very large gamma leaves one
    // joint segment per chromosome - two here - in every sample.
    [Test]
    public void SegmentAlleleSpecificAsMultipcf_Binding_LargePenaltyCollapsesEachChromosome()
    {
        var segmentations = OncologyTools.SegmentAlleleSpecificAsMultipcf(
            Cohort(), GermlineHeterozygous(), penalty: 1e6);

        Assert.Multiple(() =>
        {
            foreach (var (segmentation, index) in segmentations.Select((s, i) => (s, i)))
            {
                Assert.That(segmentation.Segments.Select(s => s.Chromosome), Is.EqualTo(new[] { "1", "2" }),
                    $"ONCO-ASCAT-001: sample {index + 1} keeps one segment per chromosome at a large gamma " +
                    "(Nilsen et al. 2012)");
            }
        });
    }

    // A two-sample cohort over 120 shared probes: chromosome 1 carries a step in the second sample only and
    // chromosome 2 is flat, with a fixed deterministic jitter lattice (no randomness) and every seventh probe
    // germline-homozygous. The joint breakpoints and levels are locked by the backing unit; this fixture asserts the
    // contract, so the levels themselves are not expected values here.
    private static IReadOnlyList<AlleleSpecificLocusItem>[] Cohort()
    {
        AlleleSpecificLocusItem[] Sample(bool stepped)
        {
            var loci = new List<AlleleSpecificLocusItem>();
            for (int i = 0; i < 60; i++)
            {
                double level = stepped && i >= 30 ? 0.6 : 0.0;
                double baf = stepped && i >= 30 ? 0.75 : 0.5;
                loci.Add(new AlleleSpecificLocusItem("1", 1000L + (i * 1000L), level + (((i % 7) - 3) * 0.01), baf));
            }

            for (int i = 0; i < 60; i++)
            {
                loci.Add(new AlleleSpecificLocusItem("2", 1000L + (i * 1000L), ((i % 7) - 3) * 0.01, 0.5));
            }

            return [.. loci];
        }

        return [Sample(stepped: false), Sample(stepped: true)];
    }

    private static bool[] GermlineHeterozygous() =>
        [.. Enumerable.Range(0, 120).Select(i => i % 7 != 0)];

    #endregion
}
