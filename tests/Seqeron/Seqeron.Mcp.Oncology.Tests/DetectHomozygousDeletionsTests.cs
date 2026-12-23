// MCP-ONCO-001 - MCP tool `detect_homozygous_deletions` (delegates to OncologyAnalyzer.DetectHomozygousDeletions(IEnumerable<CopyNumberArmSegment>, IReadOnlyList<double>?, double[, double]); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S070 / D070 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-003 - docs/Evidence/ONCO-CNA-003-Evidence.md, tests/TestSpecs/ONCO-CNA-003.md
// Source: Cheng et al. (2017), pan-cancer homozygous deletions, Nat Commun 8:1221 (CN 0) and the cBioPortal discrete copy-number encoding (-2 = deep deletion); https://pmc.ncbi.nlm.nih.gov/articles/PMC5663922/
// Source: CNVkit cnvlib/call.py (reference implementation, opened in Evidence S7): _log2_ratio_to_absolute_pure computes ncopies = ref_copies * 2**log2_ratio; absolute_threshold uses DEL(0) <= -1.1, LOSS(1) <= -0.25, GAIN(3) > +0.2, AMP(4) > +0.7; https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectHomozygousDeletionsTests
{
    #region detect_homozygous_deletions

    // S070 - schema: the segment list is required and each segment is validated.
    [Test]
    public void DetectHomozygousDeletions_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectHomozygousDeletions(Segments()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectHomozygousDeletions(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectHomozygousDeletions(
                new[] { new CopyNumberArmSegmentItem("9p", 10, 10, 1_000_000, -2.0) }));
        });
    }

    // D070 - ONCO-CNA-003 M1-M4: of log2 -2.0, -0.5, 0.0, 0.5 and 1.0 only the -2.0 segment (CN 0) is
    // reported, and the result is a subset of the input in input order (INV-3).
    [Test]
    public void DetectHomozygousDeletions_Binding_InvokesSuccessfully()
    {
        var deletions = OncologyTools.DetectHomozygousDeletions(Segments()).Segments;

        Assert.Multiple(() =>
        {
            Assert.That(deletions, Has.Count.EqualTo(1),
                "ONCO-CNA-003 M1-M4: only the CN-0 segment is a homozygous deletion");
            Assert.That(deletions[0].Log2Ratio, Is.EqualTo(-2.0).Within(1e-10), "ONCO-CNA-003 M1");
        });
    }

    private static CopyNumberArmSegmentItem[] Segments() =>
    [
        new("9p", 0, 500_000, 1_000_000, -2.0),   // M1: CN 0 -> reported
        new("9q", 0, 500_000, 1_000_000, -0.5),   // M2: CN 1
        new("1p", 0, 500_000, 1_000_000, 0.0),    // M3: CN 2
        new("1q", 0, 500_000, 1_000_000, 0.5),    // M4: CN 3
        new("8q", 0, 500_000, 1_000_000, 1.0),    // M4: CN >= 4
    ];

    #endregion
}
