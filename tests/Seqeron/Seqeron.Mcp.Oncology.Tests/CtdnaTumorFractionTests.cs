// MCP-ONCO-001 - MCP tool `ctdna_tumor_fraction` (delegates to OncologyAnalyzer.CalculateTumorFraction(IEnumerable<VariantObservation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S060 / D060 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CTDNA-001 - docs/Evidence/ONCO-CTDNA-001-Evidence.md, tests/TestSpecs/ONCO-CTDNA-001.md
// Source: ONCO-CTDNA-001 TestSpec M7 - the tumour fraction of a plasma sample is twice the mean VAF of clonal heterozygous SNVs (Newman et al. 2014, CAPP-Seq, Nat Med 20(5):548-554; https://pmc.ncbi.nlm.nih.gov/articles/PMC4016134/)
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CtdnaTumorFractionTests
{
    #region ctdna_tumor_fraction

    // S060 - schema: the reporter list is required and must not be empty; read counts are validated.
    [Test]
    public void CtdnaTumorFraction_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CtdnaTumorFraction(Reporters()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CtdnaTumorFraction(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.CtdnaTumorFraction(Array.Empty<VariantObservationItem>()));
        });
    }

    // D060 - ONCO-CTDNA-001 TestSpec M7: two clonal heterozygous SNVs at VAF 0.10 and 0.20 have a mean VAF
    // of 0.15, so the tumour fraction is 2 x 0.15 = 0.30.
    [Test]
    public void CtdnaTumorFraction_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.CtdnaTumorFraction(Reporters()).TumorFraction, Is.EqualTo(0.30).Within(1e-10),
            "ONCO-CTDNA-001 M7: tumour fraction = 2 x mean VAF (CAPP-Seq)");
    }

    private static VariantObservationItem[] Reporters() =>
    [
        new("chr1", 100, "A", "T", 10, 100, 0, 100),
        new("chr2", 200, "C", "G", 20, 100, 0, 100),
    ];

    #endregion
}
