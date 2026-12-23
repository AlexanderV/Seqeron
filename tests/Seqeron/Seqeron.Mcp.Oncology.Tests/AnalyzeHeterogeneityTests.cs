// MCP-ONCO-001 - MCP tool `analyze_heterogeneity` (delegates to OncologyAnalyzer.AnalyzeHeterogeneity(IReadOnlyList<double>, IReadOnlyList<double>, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S004 / D004 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-HETERO-001 - docs/Evidence/ONCO-HETERO-001-Evidence.md, tests/TestSpecs/ONCO-HETERO-001.md
// Source: Mroz & Rocco (2013), Oral Oncology 49(3):211-215 - MATH = 100 * 1.4826 * MAD / median of the VAF distribution; maftools mathScore.R; https://pubmed.ncbi.nlm.nih.gov/23079694/
// Source: Martinez et al. (2017), Sci Rep 7:3248 and Shannon (1948), A Mathematical Theory of Communication - Shannon diversity of the clone sizes; oracle scipy.stats.entropy (ONCO-HETERO-001 M12); https://pmc.ncbi.nlm.nih.gov/articles/PMC5468233/
// Source: Landau et al. (2013), Cell 152(4):714-726 - a mutation is clonal only when its CCF exceeds 0.95 (strict >); https://doi.org/10.1016/j.cell.2013.01.019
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
public sealed class AnalyzeHeterogeneityTests
{
    #region analyze_heterogeneity

    // S004 - schema: both lists are required and non-empty, VAFs and CCFs are fractions and the cluster
    // count is between 1 and the number of CCF values.
    [Test]
    public void AnalyzeHeterogeneity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AnalyzeHeterogeneity(Vafs(), Ccfs(), clusterCount: 2));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnalyzeHeterogeneity(null!, Ccfs(), 2));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnalyzeHeterogeneity(Vafs(), null!, 2));
            Assert.Catch<ArgumentException>(() => OncologyTools.AnalyzeHeterogeneity(Vafs(), Ccfs(), clusterCount: 0));
            Assert.Catch<ArgumentException>(() => OncologyTools.AnalyzeHeterogeneity(
                new[] { 1.5 }, Ccfs(), clusterCount: 2));
        });
    }

    // D004 - ONCO-HETERO-001 M10 (aggregate): each component matches its own derivation.
    //   MATH over {0.1, 0.2, 0.3, 0.4, 0.5}: median 0.30, MAD 0.10 -> 100 * 1.4826 * 0.10 / 0.30 = 49.42 (M1)
    //   Shannon over the k = 2 clustering of {0.20, 0.21, 0.22, 0.90} (cluster sizes 3 and 1):
    //     0.5623351446188083 (M12, oracle scipy.stats.entropy([3, 1]))
    //   SubcloneCount = 2 occupied clusters (M8 richness)
    //   SubclonalFraction = 1.0, because every CCF is <= 0.95 and the clonality cut-off is strict > 0.95 (M9b)
    //
    // NOTE (U5): this fixture passed its 5 VAFs against 4 CCFs in ONE call. The backing unit rejects that -
    // a VAF and a CCF are two measurements of the SAME mutation, so the lists must be aligned, which is the
    // unit's own validated contract (ONCO-HETERO-001 S5,
    // OncologyAnalyzer_AnalyzeHeterogeneity_Tests.AnalyzeHeterogeneity_MismatchedLengths_Throws). The four
    // published numbers cannot hold on a single aligned call, because entropy([3, 1]) needs four CCFs while
    // MATH 49.42 needs the five VAFs {0.1 .. 0.5}. The assertions are therefore split over the unit's own
    // two aligned datasets and every expected value below is that unit's oracle, unchanged: the MATH pair
    // from AnalyzeHeterogeneity_MathComponent_MatchesCalculateITH (vafs {0.10 .. 0.50},
    // ccf {0.20, 0.22, 0.90, 0.92, 0.95}) and the Shannon pair from
    // AnalyzeHeterogeneity_UnequalClones_ShannonMatchesScipy (vafs {0.10, 0.11, 0.12, 0.45},
    // ccf {0.20, 0.21, 0.22, 0.90}).
    [Test]
    public void AnalyzeHeterogeneity_Binding_InvokesSuccessfully()
    {
        var math = OncologyTools.AnalyzeHeterogeneity(Vafs(), Ccfs(), clusterCount: 2);
        var shannon = OncologyTools.AnalyzeHeterogeneity(
            [0.10, 0.11, 0.12, 0.45], [0.20, 0.21, 0.22, 0.90], clusterCount: 2);

        Assert.Multiple(() =>
        {
            Assert.That(math.MathScore, Is.EqualTo(49.42).Within(1e-9),
                "ONCO-HETERO-001 M1: 100 * 1.4826 * 0.10 / 0.30 (Mroz & Rocco 2013)");
            Assert.That(shannon.ShannonDiversity, Is.EqualTo(0.5623351446188083).Within(1e-12),
                "ONCO-HETERO-001 M12: scipy.stats.entropy([3, 1]) (Martinez et al. 2017)");
            Assert.That(shannon.SubcloneCount, Is.EqualTo(2),
                "ONCO-HETERO-001 M8: two occupied clusters (Martinez et al. 2017 richness)");
            Assert.That(math.SubclonalFraction, Is.EqualTo(1.0).Within(1e-12),
                "ONCO-HETERO-001 M9b: every CCF is <= 0.95, and clonality is strict > 0.95 (Landau et al. 2013)");
        });
    }

    // ONCO-HETERO-001 M10 aggregate dataset: the M1 VAFs with the CCFs they are aligned with.
    private static double[] Vafs() => [0.1, 0.2, 0.3, 0.4, 0.5];

    private static double[] Ccfs() => [0.20, 0.22, 0.90, 0.92, 0.95];

    #endregion
}
