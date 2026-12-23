// MCP-ONCO-001 - MCP tool `classify_binding_affinity` (delegates to OncologyAnalyzer.ClassifyBindingAffinity(double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S038 / D038 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MHC-001 - docs/Evidence/ONCO-MHC-001-Evidence.md, tests/TestSpecs/ONCO-MHC-001.md
// Source: IEDB analysis-resource documentation and Reynisson et al. (2020), NetMHCpan-4.1, Nucleic Acids Res 48(W1):W449-W454 - the conventional affinity cut-offs are IC50 < 50 nM for strong binders and < 500 nM for weak binders (strict <); https://doi.org/10.1093/nar/gkaa379
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyBindingAffinityTests
{
    #region classify_binding_affinity

    // S038 - schema: the IC50 is a positive finite concentration in nM.
    [Test]
    public void ClassifyBindingAffinity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyBindingAffinity(10.0));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingAffinity(0.0));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingAffinity(-1.0));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyBindingAffinity(double.NaN));
        });
    }

    // D038 - ONCO-MHC-001 M1-M4: the IEDB / NetMHCpan cut-offs are strict, so IC50 10 nM is a strong binder,
    // 50 nM and 200 nM are weak binders (50 is not < 50) and 500 nM is a non-binder (500 is not < 500).
    [TestCase(10.0, "Strong", "ONCO-MHC-001 M1: IC50 < 50 nM is a strong binder (IEDB)")]
    [TestCase(50.0, "Weak", "ONCO-MHC-001 M2: 50 nM is not < 50, so it is only a weak binder (strict <)")]
    [TestCase(200.0, "Weak", "ONCO-MHC-001 M3: IC50 < 500 nM is a weak binder (IEDB)")]
    [TestCase(500.0, "NonBinder", "ONCO-MHC-001 M4: 500 nM is not < 500, so it is a non-binder (strict <)")]
    public void ClassifyBindingAffinity_Binding_InvokesSuccessfully(double ic50Nm, string expected, string because)
    {
        Assert.That(OncologyTools.ClassifyBindingAffinity(ic50Nm).BindingStrength, Is.EqualTo(expected), because);
    }

    #endregion
}
