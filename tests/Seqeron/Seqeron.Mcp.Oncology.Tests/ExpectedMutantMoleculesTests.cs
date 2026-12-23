// MCP-ONCO-001 - MCP tool `expected_mutant_molecules` (delegates to OncologyAnalyzer.ExpectedMutantMolecules(int, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S095 / D095 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md (Poisson mean of M7)
// Source: US Patent 11,085,084 B2 (CAPP-Seq detection model) and the Natera Signatera analytical-validation
//   white paper, Figure 2: the number of mutant molecules sampled is Poisson with mean lambda = n * d * k
//   (n genome equivalents, d mutant allele fraction, k tracked reporters); the detection probability of
//   ONCO-CTDNA-001 is 1 - e^(-lambda) of exactly this mean.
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
public sealed class ExpectedMutantMoleculesTests
{
    #region expected_mutant_molecules

    // S095 - schema: genome equivalents are non-negative, the mutant allele fraction is a fraction in
    // [0, 1] and at least one reporter is tracked (same domain as ctdna_detection_probability).
    [Test]
    public void ExpectedMutantMolecules_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ExpectedMutantMolecules(15_000, 0.001));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.ExpectedMutantMolecules(-1, 0.01));
            Assert.Catch<ArgumentException>(() => OncologyTools.ExpectedMutantMolecules(100, 1.1));
            Assert.Catch<ArgumentException>(() => OncologyTools.ExpectedMutantMolecules(100, double.NaN));
            Assert.Catch<ArgumentException>(() => OncologyTools.ExpectedMutantMolecules(100, 0.01, reporterCount: 0));
        });
    }

    // D095 - ONCO-CTDNA-001 worked example of the Poisson mean: 15000 genome equivalents at a mutant
    // allele fraction of 0.001 with one reporter give lambda = 15; ten reporters give lambda = 150
    // (lambda = n * d * k, US Patent 11,085,084 B2).
    [Test]
    public void ExpectedMutantMolecules_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ExpectedMutantMolecules(15_000, 0.001, 1).ExpectedMutantMolecules,
                Is.EqualTo(15.0).Within(1e-12),
                "ONCO-CTDNA-001: lambda = n * d * k = 15000 * 0.001 * 1 = 15 (CAPP-Seq Poisson mean)");
            Assert.That(OncologyTools.ExpectedMutantMolecules(15_000, 0.001, 10).ExpectedMutantMolecules,
                Is.EqualTo(150.0).Within(1e-12),
                "ONCO-CTDNA-001: lambda is multiplicative in the reporter count k = 10 -> 150");
            Assert.That(OncologyTools.ExpectedMutantMolecules(15_000, 0.0, 1).ExpectedMutantMolecules,
                Is.EqualTo(0.0).Within(1e-12),
                "ONCO-CTDNA-001: no mutant allele fraction means no expected mutant molecule");
        });
    }

    #endregion
}
