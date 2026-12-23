// MCP-ONCO-001 - MCP tool `autosomal_genome_length` (delegates to OncologyAnalyzer.GetAutosomalGenomeLength(ReferenceGenome); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S014 / D014 (M17 schema+binding, M18 delegation)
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
public sealed class AutosomalGenomeLengthTests
{
    #region autosomal_genome_length

    // S014 - schema: the reference genome is a case-insensitive string; an unknown name lists the
    // allowed names (Evidence D-3, INV-8).
    [Test]
    public void AutosomalGenomeLength_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AutosomalGenomeLength("GRCh38"));
        Assert.DoesNotThrow(() => OncologyTools.AutosomalGenomeLength("grch37"));
        Assert.Throws<ArgumentException>(() => OncologyTools.AutosomalGenomeLength("hg18"));
    }

    // D014 - ONCO-PLOIDY-001 TestSpec M16: the sum of the 22 autosome lengths.
    [Test]
    public void AutosomalGenomeLength_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.AutosomalGenomeLength("GRCh38").Length, Is.EqualTo(2_875_001_522L),
                "ONCO-PLOIDY-001 M16: GRCh38 autosomal genome length (UCSC hg38.chrom.sizes chr1-chr22)");
            Assert.That(OncologyTools.AutosomalGenomeLength("GRCh37").Length, Is.EqualTo(2_881_033_286L),
                "ONCO-PLOIDY-001 M16: GRCh37 autosomal genome length (UCSC hg19 chr1-chr22)");
        });
    }

    #endregion
}
