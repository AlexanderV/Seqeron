// MCP-ONCO-001 - MCP tool `analyze_fusion_breakpoint` (delegates to OncologyAnalyzer.AnalyzeBreakpoint(FusionBreakpoint); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S003 / D003 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-003 - docs/Evidence/ONCO-FUSION-003-Evidence.md, tests/TestSpecs/ONCO-FUSION-003.md
// Source: AGFusion model.py (Murphy & Elemento 2016, reference implementation) - the fusion is in frame when (5' coding bases - 3' start phase) is divisible by 3; https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py
// Source: Arriba output-file specification (Uhrig et al. 2021, Genome Research 31(3):448) - split_reads1, split_reads2 and discordant_mates are the supporting-read columns; https://github.com/suhrig/arriba/wiki/05-Output-files
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AnalyzeFusionBreakpointTests
{
    #region analyze_fusion_breakpoint

    private static FusionBreakpointItem Breakpoint(int codingBases, int startPhase) =>
        new("EML4", "ALK", "Cds", "Cds", codingBases, startPhase);

    // S003 - schema: the breakpoint record is required, the two breakpoint sites are case-insensitive
    // enum names and the start phase is a codon position.
    [Test]
    public void AnalyzeFusionBreakpoint_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AnalyzeFusionBreakpoint(Breakpoint(10, 1)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AnalyzeFusionBreakpoint(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeFusionBreakpoint(
                new FusionBreakpointItem("EML4", "ALK", "Promoter", "Cds", 10, 1)),
                "an unknown BreakpointSite name must list the allowed names (INV-8)");
            Assert.Throws<ArgumentException>(() => OncologyTools.AnalyzeFusionBreakpoint(Breakpoint(10, 3)));
        });
    }

    // D003 - ONCO-FUSION-003 M2/M4: with 10 coding bases on the 5' side, a 3' start phase of 1 is in frame
    // ((10 - 1) % 3 == 0) and a phase of 0 is out of frame ((10 - 0) % 3 == 1); both breakpoints fall in
    // coding sequence (AGFusion frame rule, Arriba breakpoint sites).
    [Test]
    public void AnalyzeFusionBreakpoint_Binding_InvokesSuccessfully()
    {
        var inFrame = OncologyTools.AnalyzeFusionBreakpoint(Breakpoint(10, 1));
        var outOfFrame = OncologyTools.AnalyzeFusionBreakpoint(Breakpoint(10, 0));

        Assert.Multiple(() =>
        {
            Assert.That(inFrame.FrameStatus, Is.EqualTo("InFrame"),
                "ONCO-FUSION-003 M2: (10 - 1) % 3 == 0 (AGFusion model.py)");
            Assert.That(inFrame.BreakpointInCoding, Is.True,
                "ONCO-FUSION-003 M2: both sites are Cds (Arriba site vocabulary)");
            Assert.That(outOfFrame.FrameStatus, Is.EqualTo("OutOfFrame"),
                "ONCO-FUSION-003 M4: (10 - 0) % 3 == 1 (AGFusion model.py)");
            Assert.That((outOfFrame.Gene5Prime, outOfFrame.Gene3Prime), Is.EqualTo(("EML4", "ALK")),
                "the partners are carried through unchanged");
        });
    }

    #endregion
}
