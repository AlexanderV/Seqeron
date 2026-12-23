// MCP-ONCO-001 - MCP tool `list_sbs96_channels` (delegates to OncologyAnalyzer.EnumerateSbs96Channels(); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S145 / D145 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-001 - docs/Evidence/ONCO-SIG-001-Evidence.md, tests/TestSpecs/ONCO-SIG-001.md
// Source: COSMIC SBS96 classification (Sanger) and Bergstrom et al. (2019), SigProfilerMatrixGenerator, BMC Genomics 20:685 - the 96 channels are 5'[pyrimidine reference > alternate]3'; a purine reference is reported on the pyrimidine strand, i.e. both bases complemented and the flanks reverse-complemented; https://cancer.sanger.ac.uk/signatures/sbs/sbs96/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ListSbs96ChannelsTests
{
    #region list_sbs96_channels

    // S145 - schema: the tool takes no argument.
    [Test]
    public void ListSbs96Channels_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ListSbs96Channels());
    }

    // D145 - ONCO-SIG-001: the COSMIC SBS96 classification has exactly 96 distinct channels
    // (6 pyrimidine substitution types x 4 5'-flanks x 4 3'-flanks) and contains A[C>A]A.
    [Test]
    public void ListSbs96Channels_Binding_InvokesSuccessfully()
    {
        var channels = OncologyTools.ListSbs96Channels().Channels;

        Assert.Multiple(() =>
        {
            Assert.That(channels, Has.Count.EqualTo(96),
                "ONCO-SIG-001: COSMIC SBS96 = 6 substitution types x 4 x 4 trinucleotide contexts");
            Assert.That(channels.Distinct().Count(), Is.EqualTo(96), "the 96 channels are distinct");
            Assert.That(channels, Does.Contain("A[C>A]A"), "ONCO-SIG-001 M1: COSMIC SBS96 channel name form");
        });
    }

    #endregion
}
