// MCP-ONCO-001 - MCP tool `fusion_total_support` (delegates to OncologyAnalyzer.ComputeTotalSupport(FusionCandidate); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S112 / D112 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-001 - docs/Evidence/ONCO-FUSION-001-Evidence.md, tests/TestSpecs/ONCO-FUSION-001.md
// Source: Arriba output-file specification (Uhrig et al. 2021, Genome Research 31(3):448) - split_reads1, split_reads2 and discordant_mates are the supporting-read columns; https://github.com/suhrig/arriba/wiki/05-Output-files
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FusionTotalSupportTests
{
    #region fusion_total_support

    // S112 - schema: the candidate is required, gene names are non-empty and read counts are non-negative.
    [Test]
    public void FusionTotalSupport_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FusionTotalSupport(
            new FusionCandidateItem("EML4", "ALK", 3, 2, 4)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FusionTotalSupport(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.FusionTotalSupport(
                new FusionCandidateItem("", "ALK", 3, 2, 4)));
            Assert.Throws<ArgumentException>(() => OncologyTools.FusionTotalSupport(
                new FusionCandidateItem("EML4", "ALK", -1, 2, 4)));
        });
    }

    // D112 - ONCO-FUSION-001 M1: total support = split_reads1 + split_reads2 + discordant_mates
    // (Arriba output-file columns), i.e. 3 + 2 + 4 = 9.
    [Test]
    public void FusionTotalSupport_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.FusionTotalSupport(
                new FusionCandidateItem("EML4", "ALK", 3, 2, 4)).TotalSupport,
            Is.EqualTo(9),
            "ONCO-FUSION-001 M1: 3 + 2 + 4 = 9 supporting reads (Arriba split_reads1/2 + discordant_mates)");
    }

    #endregion
}
