// MCP-ONCO-001 - MCP tool `classify_mutational_process` (delegates to OncologyAnalyzer.ClassifyMutationalProcess(IReadOnlyList<(string, double)>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S047 / D047 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-004 - docs/Evidence/ONCO-SIG-004-Evidence.md, tests/TestSpecs/ONCO-SIG-004.md
// Source: Rosenthal et al. (2016), deconstructSigs, Genome Biology 17:31 - signature.cutoff 0.06: a signature whose normalised contribution is below 6% is set to zero; https://doi.org/10.1186/s13059-016-0893-4
// Source: COSMIC Mutational Signatures, SBS aetiologies (SBS1/SBS5 clock-like / ageing, SBS2/SBS13 APOBEC, SBS4 tobacco smoking, SBS7a ultraviolet light, SBS6/SBS15/SBS20/SBS26 mismatch-repair deficiency); https://cancer.sanger.ac.uk/signatures/sbs/ ; Alexandrov et al. (2020), Nature 578:94-101, https://doi.org/10.1038/s41586-020-1943-3
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyMutationalProcessTests
{
    #region classify_mutational_process

    private static SignatureExposureItem[] Exposures() =>
    [
        new("SBS2", 50.0), new("SBS13", 30.0), new("SBS1", 15.0), new("SBS4", 5.0),
    ];

    // S047 - schema: the exposure list is required, exposures are non-negative and the contribution
    // cut-off is a fraction in [0, 1].
    [Test]
    public void ClassifyMutationalProcess_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyMutationalProcess(Exposures()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyMutationalProcess(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyMutationalProcess(
                new[] { new SignatureExposureItem("SBS1", -1.0) }));
            Assert.Catch<ArgumentException>(() => OncologyTools.ClassifyMutationalProcess(
                Exposures(), contributionCutoff: 1.5));
        });
    }

    // D047 - ONCO-SIG-004 M1/M2: exposures SBS2 50, SBS13 30, SBS1 15, SBS4 5 sum to 100, so the
    // normalised contributions are 0.50, 0.30, 0.15 and 0.05. The deconstructSigs signature.cutoff is
    // 0.06, so SBS4 (0.05) is not active; APOBEC (SBS2 + SBS13 = 0.80) is the dominant process.
    [Test]
    public void ClassifyMutationalProcess_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.ClassifyMutationalProcess(Exposures());

        Assert.Multiple(() =>
        {
            Assert.That(result.DominantProcess, Is.EqualTo("Apobec"),
                "ONCO-SIG-004 M1: SBS2 + SBS13 = 0.80 of the normalised contribution (COSMIC aetiology)");
            Assert.That(result.ActiveProcesses.Select(p => p.Process),
                Does.Not.Contain("TobaccoSmoking"),
                "ONCO-SIG-004 M2: SBS4 at 0.05 is below the deconstructSigs cut-off of 0.06");
            Assert.That(result.ActiveProcesses.Single(p => p.Process == "Apobec").Contribution,
                Is.EqualTo(0.80).Within(1e-10),
                "ONCO-SIG-004 M1: (50 + 30) / 100 (deconstructSigs normalises by the exposure sum)");
            Assert.That(result.ActiveProcesses.Single(p => p.Process == "Aging").Contribution,
                Is.EqualTo(0.15).Within(1e-10), "ONCO-SIG-004 M1: SBS1 15 / 100");
        });
    }

    #endregion
}
