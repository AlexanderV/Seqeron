// MCP-ONCO-001 - MCP tool `classify_binding_rank` (delegates to OncologyAnalyzer.ClassifyBindingRank(double, MhcClass); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S050 / D050 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MHC-001 - docs/Evidence/ONCO-MHC-001-Evidence.md, tests/TestSpecs/ONCO-MHC-001.md M8-M13, S3, S4, C1
// Source: Reynisson B et al. (2020), Nucleic Acids Res 48(W1):W449-W454 (NetMHCpan-4.1) - peptides are
//   reported as strong binders at %Rank < 0.5 and weak binders at %Rank < 2 for MHC class I, and at
//   %Rank < 2 / %Rank < 10 for class II; https://doi.org/10.1093/nar/gkaa379
// The categories below follow those published cutoffs, read as the strict "<" the paper writes, and are not
// taken from a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyBindingRankTests
{
    #region classify_binding_rank

    // S050 - schema: the percentile rank must be a finite number in [0, 100] and the MHC class must be one of
    // the documented enum names.
    [Test]
    public void ClassifyBindingRank_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyBindingRank(0.4, "ClassI"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingRank(-0.1, "ClassI"),
                "ONCO-MHC-001 S3: a percentile below 0 is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingRank(100.1, "ClassI"),
                "ONCO-MHC-001 S3: a percentile above 100 is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingRank(double.NaN, "ClassII"),
                "ONCO-MHC-001 S4: a NaN percentile is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingRank(0.4, "ClassIII"));
        });
    }

    // D050 - ONCO-MHC-001 M8-M13, C1 (NetMHCpan-4.1 %Rank cutoffs, strict "<"):
    //   class I  0.1 -> Strong, 0.4 -> Strong, 0.5 -> Weak, 1.0 -> Weak, 2.0 -> NonBinder, 3.0 -> NonBinder
    //   class II 1.5 -> Strong, 2.0 -> Weak,   5.0 -> Weak, 10.0 -> NonBinder
    [TestCase(0.1, "ClassI", "Strong", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIPointOne")]
    [TestCase(0.4, "ClassI", "Strong", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIPointFour")]
    [TestCase(0.5, "ClassI", "Weak", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIStrongBoundary")]
    [TestCase(1.0, "ClassI", "Weak", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIOne")]
    [TestCase(2.0, "ClassI", "NonBinder", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIWeakBoundary")]
    [TestCase(3.0, "ClassI", "NonBinder", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIThree")]
    [TestCase(1.5, "ClassII", "Strong", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIIOnePointFive")]
    [TestCase(2.0, "ClassII", "Weak", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIIStrongBoundary")]
    [TestCase(5.0, "ClassII", "Weak", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIIFive")]
    [TestCase(10.0, "ClassII", "NonBinder", TestName = "ClassifyBindingRank_Binding_NetMhcPan_ClassIIWeakBoundary")]
    public void ClassifyBindingRank_Binding_InvokesSuccessfully(double percentRank, string mhcClass, string expected)
    {
        Assert.That(OncologyTools.ClassifyBindingRank(percentRank, mhcClass).Strength, Is.EqualTo(expected),
            $"ONCO-MHC-001: %Rank {percentRank} for MHC {mhcClass} under the NetMHCpan-4.1 cutoffs " +
            "(class I SB < 0.5 / WB < 2, class II SB < 2 / WB < 10, strict; Reynisson et al. 2020)");
    }

    #endregion
}
