// MCP-ONCO-001 - MCP tool `detect_fusions` (delegates to OncologyAnalyzer.DetectFusions(IEnumerable<FusionCandidate>, FusionDetectionThresholds?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S068 / D068 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-001 - docs/Evidence/ONCO-FUSION-001-Evidence.md, tests/TestSpecs/ONCO-FUSION-001.md
// Source: STAR-Fusion source (reference implementation) - defaults MIN_JUNCTION_READS = 1, MIN_SUM_FRAGS = 2, MIN_SPANNING_FRAGS_ONLY = 5 (a candidate with no junction read needs at least 5 spanning fragments); https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
// Source: Arriba output-file specification (Uhrig et al. 2021, Genome Research 31(3):448) - split_reads1, split_reads2 and discordant_mates are the supporting-read columns; https://github.com/suhrig/arriba/wiki/05-Output-files
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectFusionsTests
{
    #region detect_fusions

    // S068 - schema: the candidate list is required; thresholds, when given, are non-negative.
    [Test]
    public void DetectFusions_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectFusions(Candidates()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectFusions(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectFusions(
                Candidates(), minJunctionReads: -1));
        });
    }

    // D068 - ONCO-FUSION-001 M1/M3: EML4-ALK with 3 + 2 split reads and 4 discordant mates is detected
    // with total support 9; NCOA4-RET with no split read and only 4 spanning fragments is rejected,
    // because STAR-Fusion requires MIN_SPANNING_FRAGS_ONLY = 5 when there is no junction read.
    [Test]
    public void DetectFusions_Binding_InvokesSuccessfully()
    {
        var calls = OncologyTools.DetectFusions(Candidates()).Calls;

        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(1),
                "ONCO-FUSION-001 M3: the spanning-fragment-only candidate is rejected (4 < 5, STAR-Fusion)");
            Assert.That((calls[0].Gene5Prime, calls[0].Gene3Prime), Is.EqualTo(("EML4", "ALK")),
                "ONCO-FUSION-001 M1");
            Assert.That(calls[0].TotalSupport, Is.EqualTo(9),
                "ONCO-FUSION-001 M1: 3 + 2 split reads + 4 discordant mates");
            Assert.That(calls[0].JunctionReads, Is.EqualTo(5),
                "ONCO-FUSION-001 M1: junction reads = split_reads1 + split_reads2 (Arriba)");
        });
    }

    private static FusionCandidateItem[] Candidates() =>
    [
        new("EML4", "ALK", 3, 2, 4),      // M1: detected
        new("NCOA4", "RET", 0, 0, 4),     // M3: no junction read and only 4 spanning fragments -> rejected
    ];

    #endregion
}
