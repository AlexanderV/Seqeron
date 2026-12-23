// MCP-ONCO-001 - MCP tool `get_mutational_process` (delegates to OncologyAnalyzer.GetMutationalProcess(string); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S115 / D115 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-004 - docs/Evidence/ONCO-SIG-004-Evidence.md, tests/TestSpecs/ONCO-SIG-004.md
// Source: COSMIC Mutational Signatures, SBS aetiologies (SBS1/SBS5 clock-like / ageing, SBS2/SBS13 APOBEC, SBS4 tobacco smoking, SBS7a ultraviolet light, SBS6/SBS15/SBS20/SBS26 mismatch-repair deficiency); https://cancer.sanger.ac.uk/signatures/sbs/ ; Alexandrov et al. (2020), Nature 578:94-101, https://doi.org/10.1038/s41586-020-1943-3
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class GetMutationalProcessTests
{
    #region get_mutational_process

    // S115 - schema: the signature label is required; an unknown label maps to the Unknown process
    // rather than throwing (COSMIC lists more signatures than the curated aetiology table).
    [Test]
    public void GetMutationalProcess_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.GetMutationalProcess("SBS1"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.GetMutationalProcess(""));
            Assert.That(OncologyTools.GetMutationalProcess("SBS999").Process, Is.EqualTo("Unknown"),
                "a label outside the curated COSMIC aetiology table is Unknown");
        });
    }

    // D115 - ONCO-SIG-004 TestSpec M9 (process lookup, each aetiology): the COSMIC SBS aetiologies.
    [TestCase("SBS1", "Aging")]
    [TestCase("SBS5", "Aging")]
    [TestCase("SBS2", "Apobec")]
    [TestCase("SBS13", "Apobec")]
    [TestCase("SBS4", "TobaccoSmoking")]
    [TestCase("SBS7a", "UltravioletLight")]
    [TestCase("SBS6", "MismatchRepairDeficiency")]
    [TestCase("SBS15", "MismatchRepairDeficiency")]
    [TestCase("SBS20", "MismatchRepairDeficiency")]
    [TestCase("SBS26", "MismatchRepairDeficiency")]
    public void GetMutationalProcess_Binding_InvokesSuccessfully(string label, string expected)
    {
        Assert.That(OncologyTools.GetMutationalProcess(label).Process, Is.EqualTo(expected),
            $"ONCO-SIG-004 M9: COSMIC SBS aetiology of {label}");
    }

    #endregion
}
