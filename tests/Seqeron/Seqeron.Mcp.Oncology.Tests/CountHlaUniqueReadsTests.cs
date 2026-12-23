// MCP-ONCO-001 - MCP tool `count_hla_unique_reads` (delegates to OncologyAnalyzer.CountHlaUniqueReads(IEnumerable<HlaReadSpan>, IEnumerable<int>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S057 / D057 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HLA-001 - docs/Evidence/ONCO-HLA-001-Evidence.md, tests/TestSpecs/ONCO-HLA-001.md (LOHHLA step 4 unique-read counting)
// Source: McGranahan N et al. (2017), Cell 171(6):1259-1271 (LOHHLA) and mskcc/lohhla LOHHLAscript.R - a read
//   covering several mismatch sites must be counted once only, so that the paired t-test over the sites is
//   not inflated; the released code intersects the read spans with the mismatch positions and keeps the first
//   row of every read name; https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/
// Source: the expected counts are the output of `bedtools intersect -loj` 2.31.1 on the same read spans and
//   mismatch positions, reduced to the first row of each read name (ONCO-HLA-001 reference-tool row), not a
//   run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CountHlaUniqueReadsTests
{
    #region count_hla_unique_reads

    // S057 - schema: both lists are required, a read span must not be reversed and every read needs a name
    // (the name is what makes the counting unique).
    [Test]
    public void CountHlaUniqueReads_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CountHlaUniqueReads(Reads(), [30, 10, 20, 20, 90]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CountHlaUniqueReads(null!, [10]));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CountHlaUniqueReads(Reads(), null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CountHlaUniqueReads(
                [new HlaReadSpanItem("r", 5, 4)], [1]),
                "ONCO-HLA-001: a read whose end precedes its start is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.CountHlaUniqueReads(
                [new HlaReadSpanItem("  ", 1, 9)], [1]),
                "ONCO-HLA-001: a read without a name cannot be de-duplicated");
        });
    }

    // D057 - ONCO-HLA-001 (bedtools 2.31.1 `intersect -loj`, first row per read name): of the nine read
    // spans, r2 and r3 each cover more than one mismatch site and are therefore counted only at the first
    // site they cover, giving 10 -> 2, 20 -> 2, 30 -> 1; position 90 is covered by no read and is reported
    // with a count of 0 rather than being omitted.
    [Test]
    public void CountHlaUniqueReads_Binding_InvokesSuccessfully()
    {
        var counts = OncologyTools.CountHlaUniqueReads(Reads(), [30, 10, 20, 20, 90]).Counts;

        Assert.That(counts, Is.EquivalentTo(new Dictionary<int, int> { [10] = 2, [20] = 2, [30] = 1, [90] = 0 }),
            "ONCO-HLA-001: bedtools intersect -loj then the first row of every read name (LOHHLA step 4, " +
            "McGranahan et al. 2017)");
    }

    // ONCO-HLA-001 dataset: r1 ends before the first site, r2 and r3/1 span two sites each, r4 falls between
    // sites, r5 spans two, r6 is a single base before site 30, r7 and r8 start at or after it, and r3/2 is
    // the mate of r3/1, so it carries the same read name stem.
    private static HlaReadSpanItem[] Reads() =>
    [
        new("r1/1", 1, 9),
        new("r2/1", 5, 25),
        new("r3/1", 10, 30),
        new("r4/1", 11, 19),
        new("r5/1", 16, 40),
        new("r6/1", 29, 29),
        new("r7/1", 30, 40),
        new("r3/2", 13, 22),
        new("r8/1", 31, 50),
    ];

    #endregion
}
