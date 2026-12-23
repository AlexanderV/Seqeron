// MCP-ONCO-001 - MCP tool `classify_mhc_binding` (delegates to OncologyAnalyzer.ClassifyMhcBinding(int, double, MhcClass); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S051 / D051 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MHC-001 - docs/Evidence/ONCO-MHC-001-Evidence.md, tests/TestSpecs/ONCO-MHC-001.md M20, M21, M21b
// Source: Reynisson B et al. (2020), Nucleic Acids Res 48(W1):W449-W454 (NetMHCpan-4.1), class I peptide
//   window 8-14; https://doi.org/10.1093/nar/gkaa379
// Source: the IEDB affinity thresholds (< 50 nM high affinity, < 500 nM intermediate affinity) and Sette A
//   et al. (1994), J Immunol 153(12):5586-5592 (PMID 7527444) - the ~500 nM binder demarcation, preferably
//   50 nM; https://help.iedb.org/
// The categories follow those published cutoffs, read as the strict "<" the sources write, and are not taken
// from a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyMhcBindingTests
{
    #region classify_mhc_binding

    // S051 - schema: the MHC class must be one of the documented enum names and, once the length gate is
    // passed, the IC50 must be a finite positive concentration.
    [Test]
    public void ClassifyMhcBinding_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyMhcBinding(9, 10.0, "ClassI"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyMhcBinding(9, 10.0, "ClassIII"));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyMhcBinding(9, 0.0, "ClassI"),
                "ONCO-MHC-001 M21b: IC50 must be a positive concentration");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyMhcBinding(9, double.NaN, "ClassI"));
        });
    }

    // D051 - ONCO-MHC-001 M20, M21: the peptide length gates the call, so a 7-mer is never a class I binder
    // however strong its affinity, while a 9-mer at 10 nM is a strong binder.
    [Test]
    public void ClassifyMhcBinding_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyMhcBinding(7, 10.0, "ClassI").Strength, Is.EqualTo("NonBinder"),
                "ONCO-MHC-001 M20: a 7-mer is outside the NetMHCpan-4.1 class I window 8-14, so it is no " +
                "candidate even at 10 nM (Reynisson et al. 2020)");
            Assert.That(OncologyTools.ClassifyMhcBinding(9, 10.0, "ClassI").Strength, Is.EqualTo("Strong"),
                "ONCO-MHC-001 M21: a valid 9-mer at IC50 10 nM < 50 nM is a strong binder (IEDB; Sette et al. 1994)");
        });
    }

    // D051 / ONCO-MHC-001: with a valid length the category follows the IEDB affinity cutoffs, read strictly:
    // < 50 nM Strong, < 500 nM Weak, otherwise NonBinder.
    [TestCase(9, 49.9, "ClassI", "Strong", TestName = "ClassifyMhcBinding_Binding_Iedb_JustBelowFiftyNm")]
    [TestCase(9, 50.0, "ClassI", "Weak", TestName = "ClassifyMhcBinding_Binding_Iedb_FiftyNmBoundary")]
    [TestCase(9, 200.0, "ClassI", "Weak", TestName = "ClassifyMhcBinding_Binding_Iedb_TwoHundredNm")]
    [TestCase(9, 500.0, "ClassI", "NonBinder", TestName = "ClassifyMhcBinding_Binding_Iedb_FiveHundredNmBoundary")]
    [TestCase(9, 1000.0, "ClassI", "NonBinder", TestName = "ClassifyMhcBinding_Binding_Iedb_ThousandNm")]
    [TestCase(15, 10.0, "ClassII", "Strong", TestName = "ClassifyMhcBinding_Binding_Iedb_ClassIIFifteenMer")]
    [TestCase(12, 10.0, "ClassII", "NonBinder", TestName = "ClassifyMhcBinding_Binding_Iedb_ClassIIBelowWindow")]
    public void ClassifyMhcBinding_Binding_AffinityCutoffsAfterTheLengthGate(
        int peptideLength, double ic50Nm, string mhcClass, string expected)
    {
        Assert.That(OncologyTools.ClassifyMhcBinding(peptideLength, ic50Nm, mhcClass).Strength, Is.EqualTo(expected),
            $"ONCO-MHC-001: a {peptideLength}-mer at IC50 {ic50Nm} nM under MHC {mhcClass} " +
            "(IEDB < 50 nM high / < 500 nM intermediate affinity, strict; Sette et al. 1994)");
    }

    #endregion
}
