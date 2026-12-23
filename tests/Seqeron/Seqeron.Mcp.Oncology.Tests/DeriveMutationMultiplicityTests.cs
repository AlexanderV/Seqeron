// MCP-ONCO-001 - MCP tool `derive_mutation_multiplicity` (delegates to OncologyAnalyzer.DeriveMultiplicity(double, double, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S065 / D065 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ASCAT-001 - docs/Evidence/ONCO-ASCAT-001-Evidence.md, tests/TestSpecs/ONCO-ASCAT-001.md
// Source: Van Loo et al. (2010), ASCAT, PNAS 107:16910 and McGranahan et al. (2016), Science 351:1463 - the mutation multiplicity is recovered from the observed VAF, purity and the allele-specific copy number; https://doi.org/10.1073/pnas.1009843107
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DeriveMutationMultiplicityTests
{
    #region derive_mutation_multiplicity

    // S065 - schema: VAF in [0, 1], purity in (0, 1], total copy number at least 1 and the major copy
    // number between 1 and the total.
    [Test]
    public void DeriveMutationMultiplicity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DeriveMutationMultiplicity(0.40, 0.80, 2, 1));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.DeriveMutationMultiplicity(1.1, 0.80, 2, 1));
            Assert.Throws<ArgumentException>(() => OncologyTools.DeriveMutationMultiplicity(0.40, 0.0, 2, 1));
            Assert.Throws<ArgumentException>(() => OncologyTools.DeriveMutationMultiplicity(0.40, 0.80, 2, 3),
                "the major copy number cannot exceed the total copy number");
        });
    }

    // D065 - ONCO-ASCAT-001 TestSpec M5: a VAF of 0.40 produced by one mutant copy in a balanced diploid
    // region (total CN 2 = 1 + 1) at purity 0.80 is recovered as multiplicity m = 1.
    [Test]
    public void DeriveMutationMultiplicity_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.DeriveMutationMultiplicity(0.40, 0.80, 2, 1).Multiplicity, Is.EqualTo(1),
            "ONCO-ASCAT-001 M5: m = 1 recovered from VAF 0.40, rho 0.80, CN 2 (1+1) (Van Loo et al. 2010)");
    }

    #endregion
}
