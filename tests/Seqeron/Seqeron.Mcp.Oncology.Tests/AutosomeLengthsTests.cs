// MCP-ONCO-001 - MCP tool `autosome_lengths` (delegates to OncologyAnalyzer.GetAutosomeLengths(ReferenceGenome); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S015 / D015 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md
// Source: UCSC Genome Browser hg38.chrom.sizes (opened by curl, client Seqeron-review/1.0, 2026-12-23):
//   chr1 248956422, chr22 50818468, sum over chr1-chr22 = 2875001522
//   https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/latest/hg38.chrom.sizes
// Source: ONCO-PLOIDY-001 TestSpec M14/M16 - the 22 autosome lengths equal the UCSC hg38.chrom.sizes /
//   hg19.chrom.sizes values exactly; GRCh38 autosomal total 2,875,001,522 bp, GRCh37 2,881,033,286 bp
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AutosomeLengthsTests
{
    #region autosome_lengths

    // S015 - schema: the reference genome is a case-insensitive string.
    [Test]
    public void AutosomeLengths_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AutosomeLengths("GRCh38"));
        Assert.Throws<ArgumentException>(() => OncologyTools.AutosomeLengths("T2T"));
    }

    // D015 - ONCO-PLOIDY-001 TestSpec M14: the 22 GRCh38 autosome lengths are the UCSC hg38.chrom.sizes
    // values, in chromosome order, and they sum to the GRCh38 autosomal genome length of M16.
    [Test]
    public void AutosomeLengths_Binding_InvokesSuccessfully()
    {
        var lengths = OncologyTools.AutosomeLengths("GRCh38").Lengths;

        Assert.Multiple(() =>
        {
            Assert.That(lengths, Has.Count.EqualTo(22), "ONCO-PLOIDY-001 M14: chr1-chr22");
            Assert.That(lengths[0], Is.EqualTo(248_956_422L),
                "ONCO-PLOIDY-001 M14: chr1 of UCSC hg38.chrom.sizes");
            Assert.That(lengths[21], Is.EqualTo(50_818_468L),
                "ONCO-PLOIDY-001 M14: chr22 of UCSC hg38.chrom.sizes");
            Assert.That(lengths.Sum(), Is.EqualTo(2_875_001_522L),
                "ONCO-PLOIDY-001 M16: the 22 lengths sum to the GRCh38 autosomal genome length");
        });
    }

    #endregion
}
