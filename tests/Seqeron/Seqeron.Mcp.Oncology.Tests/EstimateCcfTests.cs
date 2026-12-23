// MCP-ONCO-001 - MCP tool `estimate_ccf` (delegates to OncologyAnalyzer.EstimateCcf(double, double, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S079 / D079 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CCF-001 - docs/Evidence/ONCO-CCF-001-Evidence.md, tests/TestSpecs/ONCO-CCF-001.md
// Source: Tarabichi et al. (2021), Nature Methods, subclonal reconstruction guide, Box 1 and McGranahan et al. (2016), Science 351:1463-1469 - CCF = VAF * (rho * N_T + 2 * (1 - rho)) / (rho * m); https://pmc.ncbi.nlm.nih.gov/articles/PMC7867630/ , https://www.science.org/doi/10.1126/science.aaf1490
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
public sealed class EstimateCcfTests
{
    #region estimate_ccf

    // S079 - schema: purity is in (0, 1], VAF in [0, 1], the tumour copy number is at least 1 and the
    // multiplicity is between 1 and the tumour copy number (ONCO-CCF-001 M7-M10).
    [Test]
    public void EstimateCcf_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateCcf(0.40, 0.80, 2, 1));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateCcf(0.40, 0.0, 2, 1),
                "ONCO-CCF-001 M7: purity 0 is outside the formula's domain");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateCcf(0.40, 1.2, 2, 1),
                "ONCO-CCF-001 M7: purity above 1 is invalid");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateCcf(-0.1, 0.80, 2, 1),
                "ONCO-CCF-001 M8: VAF is a fraction in [0, 1]");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateCcf(0.40, 0.80, 0, 1),
                "ONCO-CCF-001 M9: the tumour copy number is at least 1");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateCcf(0.40, 0.80, 2, 3),
                "ONCO-CCF-001 M10: the multiplicity cannot exceed the tumour copy number");
        });
    }

    // D079 - ONCO-CCF-001 M1-M4 and M6, derived from CCF = VAF * (rho * N_T + 2(1 - rho)) / (rho * m):
    //   (0.40, 0.80, 2, 1) -> 0.40 * (1.6 + 0.4) / 0.80 = 1.0
    //   (0.20, 0.80, 2, 1) -> 0.5
    //   (0.50, 1.00, 4, 2) -> 0.50 * 4 / 2 = 1.0
    //   (0.60, 0.80, 2, 1) -> raw 1.5, reported capped at 1.0 (ONCO-CCF-001 M6 / CNAqc)
    [Test]
    public void EstimateCcf_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.EstimateCcf(0.40, 0.80, 2, 1).Ccf, Is.EqualTo(1.0).Within(1e-10),
                "ONCO-CCF-001 M1: 0.40 * (0.8*2 + 2*0.2) / (0.8*1) = 1.0 (Tarabichi 2021 Box 1)");
            Assert.That(OncologyTools.EstimateCcf(0.20, 0.80, 2, 1).Ccf, Is.EqualTo(0.5).Within(1e-10),
                "ONCO-CCF-001 M2: half the VAF gives half the CCF");
            Assert.That(OncologyTools.EstimateCcf(0.50, 1.0, 4, 2).Ccf, Is.EqualTo(1.0).Within(1e-10),
                "ONCO-CCF-001 M3: 0.50 * 4 / 2 = 1.0 (multi-copy case)");
            Assert.That(OncologyTools.EstimateCcf(0.25, 0.50, 2, 1).Ccf, Is.EqualTo(1.0).Within(1e-10),
                "ONCO-CCF-001 M4: 0.25 * (1.0 + 1.0) / 0.5 = 1.0");
            Assert.That(OncologyTools.EstimateCcf(0.60, 0.80, 2, 1).RawCcf, Is.EqualTo(1.5).Within(1e-10),
                "ONCO-CCF-001 M6: the raw CCF may exceed 1");
            Assert.That(OncologyTools.EstimateCcf(0.60, 0.80, 2, 1).Ccf, Is.EqualTo(1.0).Within(1e-10),
                "ONCO-CCF-001 M6: the reported CCF is capped at 1 (CNAqc)");
        });
    }

    #endregion
}
