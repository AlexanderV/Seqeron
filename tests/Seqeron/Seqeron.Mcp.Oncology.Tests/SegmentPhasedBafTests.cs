// MCP-ONCO-001 - MCP tool `segment_phased_baf` (delegates to OncologyAnalyzer.SegmentPhasedBaf(IReadOnlyList<PhasedBafSnp>, BattenbergPhasedSegmentationOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 109)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S171 / D171 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md (section F40), tests/TestSpecs/ONCO-ASCAT-001.md section 14 (track t1)
// Source: Wedge-lab/battenberg master (57a8f7e) R/segmentation.R segment.baf.phased with R/fastPCF.R - the phased BAF
//   of each SNP is corrected for the haplotype block it sits in, then piecewise-constant fitted (PCF) per chromosome,
//   and each segment's BAFseg is the mean or median of its phased BAFs (calc_seg_baf_option);
//   https://github.com/Wedge-lab/battenberg
// Source: Nik-Zainal S et al. (2012), Cell 149(5):994-1007 (Battenberg); https://doi.org/10.1016/j.cell.2012.04.023
// The three segments and their BAFseg values below are the output of those ORIGINAL R functions sourced verbatim in
// R 4.3.3 on track t1 (ONCO-ASCAT-001 section 14), not read off this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SegmentPhasedBafTests
{
    #region segment_phased_baf

    // S171 - schema: the SNP list is required, a phased BAF is a fraction in [0, 1], the PCF parameters stay in their
    // documented ranges (kmin at least 1, the phasing kmin below the block size, a finite gamma) and the BAF option
    // only accepts the three documented calc_seg_baf_option names (INV-6).
    [Test]
    public void SegmentPhasedBaf_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SegmentPhasedBaf(PhasedBafTrackData.Track1()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SegmentPhasedBaf(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentPhasedBaf(
                [new PhasedBafSnpItem("1", 1, 1.2)]), "ONCO-ASCAT-001: a phased BAF is a fraction in [0, 1]");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentPhasedBaf(
                [new PhasedBafSnpItem("1", 1, 0.5)], new BattenbergPhasedSegmentationOptionsItem { Kmin = 0 }),
                "ONCO-ASCAT-001: the PCF kmin is at least 1");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentPhasedBaf(
                [new PhasedBafSnpItem("1", 1, 0.5)], new BattenbergPhasedSegmentationOptionsItem { Gamma = double.NaN }),
                "ONCO-ASCAT-001: the PCF gamma must be finite");
            Assert.Throws<ArgumentException>(() => OncologyTools.SegmentPhasedBaf(
                [new PhasedBafSnpItem("1", 1, 0.5)],
                new BattenbergPhasedSegmentationOptionsItem { SegmentBafOption = "Average" }),
                "MCP-ONCO-001 INV-6: only Mean, Median and MedianUnlessExtreme are accepted");
        });
    }

    // D171 - ONCO-ASCAT-001 track t1 (segment.baf.phased run in R 4.3.3): the 300-SNP track segments into three runs
    // of 100 SNPs each - 2000-101000 with BAFseg 0.49788217067718499, 102000-201000 with 0.71850197553634598 and
    // 202000-301000 with 0.58956708192825302.
    [Test]
    public void SegmentPhasedBaf_Binding_InvokesSuccessfully()
    {
        var rows = OncologyTools.SegmentPhasedBaf(PhasedBafTrackData.Track1());
        var runs = Runs(rows);

        Assert.That(rows, Has.Count.EqualTo(300),
            "ONCO-ASCAT-001 t1: every SNP is returned with its BAFphased and BAFseg (Battenberg)");
        Assert.That(runs, Has.Count.EqualTo(3), "ONCO-ASCAT-001 t1: three BAFseg runs (segment.baf.phased in R)");
        Assert.Multiple(() =>
        {
            Assert.That(runs.Select(r => (r.First, r.Last, r.Count)), Is.EqualTo(new[]
            {
                (2_000L, 101_000L, 100), (102_000L, 201_000L, 100), (202_000L, 301_000L, 100),
            }),
                "ONCO-ASCAT-001 t1: the three segment extents (segment.baf.phased in R)");
            Assert.That(runs[0].BafSegment, Is.EqualTo(0.49788217067718499).Within(1e-12),
                "ONCO-ASCAT-001 t1: BAFseg of the balanced segment (segment.baf.phased in R)");
            Assert.That(runs[1].BafSegment, Is.EqualTo(0.71850197553634598).Within(1e-12),
                "ONCO-ASCAT-001 t1: BAFseg of the imbalanced segment (segment.baf.phased in R)");
            Assert.That(runs[2].BafSegment, Is.EqualTo(0.58956708192825302).Within(1e-12),
                "ONCO-ASCAT-001 t1: BAFseg of the third segment (segment.baf.phased in R)");
        });
    }

    // D171 / ONCO-ASCAT-001 t1: the haplotype-block correction and the segmented values are locked by their sums as
    // well - sum(BAFphased) = 176.48445771217348 and sum(BAFseg) = 180.59512281417841 in R.
    [Test]
    public void SegmentPhasedBaf_Binding_HaplotypeBlockCorrectionMatchesBattenberg()
    {
        var rows = OncologyTools.SegmentPhasedBaf(PhasedBafTrackData.Track1());

        Assert.Multiple(() =>
        {
            Assert.That(rows.Sum(r => r.BafPhased), Is.EqualTo(176.48445771217348).Within(1e-12 * 176.5),
                "ONCO-ASCAT-001 t1: sum of BAFphased after the block correction (segment.baf.phased in R)");
            Assert.That(rows.Sum(r => r.BafSegment), Is.EqualTo(180.59512281417841).Within(1e-12 * 180.6),
                "ONCO-ASCAT-001 t1: sum of BAFseg (R sums in long double, so a relative tolerance)");
        });
    }

    private static List<(string Chromosome, long First, long Last, int Count, double BafSegment)> Runs(
        IReadOnlyList<PhasedBafSegmentedSnpItem> rows)
    {
        var runs = new List<(string, long, long, int, double)>();
        int from = 0;
        for (int i = 0; i < rows.Count; i++)
        {
            if (i < rows.Count - 1
                && rows[i + 1].Chromosome == rows[i].Chromosome
                && rows[i + 1].BafSegment == rows[i].BafSegment)
            {
                continue;
            }

            runs.Add((rows[i].Chromosome, rows[from].Position, rows[i].Position, i - from + 1, rows[i].BafSegment));
            from = i + 1;
        }

        return runs;
    }

    #endregion
}
