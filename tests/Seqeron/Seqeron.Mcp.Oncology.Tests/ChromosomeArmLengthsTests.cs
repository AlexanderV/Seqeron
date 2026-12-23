// MCP-ONCO-001 - MCP tool `chromosome_arm_lengths` (delegates to OncologyAnalyzer.GetChromosomeArmLengths(ReferenceGenome); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S043 / D043 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CNA-002 - docs/Evidence/ONCO-CNA-002-Evidence.md, tests/TestSpecs/ONCO-CNA-002.md F55 (FIN-B24 WP26)
// Source: UCSC cytoBand `acen` rows, as bundled with GISTIC2 (broadinstitute/gistic2 26c590bd,
//   refgenes/hg38.UCSC.add_mir.160920/cytoBand.txt for hg38 and the cyto struct of
//   support/refgenefiles/hg19.UCSC.add_miR.140312.refgene.mat for hg19) - the p/q split is the acen band
//   boundary, exactly as GISTIC2 `normalize_by_arm_length.m` takes it;
//   https://github.com/broadinstitute/gistic2
// Source: UCSC hg38.chrom.sizes / hg19.chrom.sizes for the chromosome ends.
// The arm lengths below were computed from those cytoBand files and also equal GISTIC2's own
// chrarms{1}.length run in Octave on the same cyto struct (ONCO-CNA-002 F55); they are not a run of this
// library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Globalization;
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ChromosomeArmLengthsTests
{
    #region chromosome_arm_lengths

    // S043 - schema: the reference genome is required and must be one of the documented enum names.
    //
    // NOTE (U5): this fixture asked for "grch38" to be REJECTED, citing INV-6. INV-6 is the determinism
    // invariant, not a case rule, and the server's own contract is the opposite: every enumeration reaches
    // the model as a string and is matched CASE-INSENSITIVELY (docs/Evidence/MCP-ONCO-001-Evidence.md D-3;
    // tests/TestSpecs/MCP-ONCO-001.md S-4, "named presets are accepted case-insensitively"). The sibling
    // fixture AutosomalGenomeLengthTests asserts exactly that with Assert.DoesNotThrow("grch37"), so the
    // assertion is inverted here to match the contract both the Evidence and the TestSpec fix.
    [Test]
    public void ChromosomeArmLengths_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ChromosomeArmLengths("GRCh38"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ChromosomeArmLengths(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ChromosomeArmLengths("GRCh99"));
            Assert.DoesNotThrow(() => OncologyTools.ChromosomeArmLengths("grch38"),
                "the enum names are matched case-insensitively (Evidence D-3, TestSpec S-4)");
        });
    }

    // D043 - ONCO-CNA-002 F55 (UCSC cytoBand acen rows): the table covers chromosomes 1-22, X and Y in that
    // order, and for GRCh38 the p arms sum to 1,030,800,000 bp and the q arms to 2,057,469,832 bp, with chr1
    // split at the acen band 121,700,000-125,100,000.
    [TestCase("GRCh38", 1_030_800_000L, 2_057_469_832L, 123_400_000L, 125_556_422L, 121_700_000L, 125_100_000L,
        TestName = "ChromosomeArmLengths_Binding_CytoBand_GRCh38")]
    [TestCase("GRCh37", 1_040_600_000L, 2_055_077_412L, 125_000_000L, 124_250_621L, 121_500_000L, 128_900_000L,
        TestName = "ChromosomeArmLengths_Binding_CytoBand_GRCh37")]
    public void ChromosomeArmLengths_Binding_InvokesSuccessfully(
        string genome, long sumP, long sumQ, long chr1P, long chr1Q, long acenStart, long acenEnd)
    {
        var arms = OncologyTools.ChromosomeArmLengths(genome).Arms;

        Assert.Multiple(() =>
        {
            Assert.That(arms.Select(a => a.Chromosome), Is.EqualTo(
                Enumerable.Range(1, 22).Select(i => i.ToString(CultureInfo.InvariantCulture)).Append("X").Append("Y")),
                "ONCO-CNA-002 F55: chromosomes 1-22, X, Y in that order (UCSC cytoBand)");
            Assert.That(arms.Sum(a => a.PArmLength), Is.EqualTo(sumP),
                $"ONCO-CNA-002 F55: sum of the p arms of {genome} (UCSC cytoBand acen rows)");
            Assert.That(arms.Sum(a => a.QArmLength), Is.EqualTo(sumQ),
                $"ONCO-CNA-002 F55: sum of the q arms of {genome} (UCSC cytoBand acen rows)");
            Assert.That((arms[0].PArmLength, arms[0].QArmLength, arms[0].CentromereStart, arms[0].CentromereEnd),
                Is.EqualTo((chr1P, chr1Q, acenStart, acenEnd)),
                $"ONCO-CNA-002 F55: the chr1 acen rows of {genome} (UCSC cytoBand)");
        });
    }

    // D043 / ONCO-CNA-002 F55: spot values of the acrocentric and sex chromosomes, where the GISTIC2 split is
    // also the acen band boundary.
    [Test]
    public void ChromosomeArmLengths_Binding_AcrocentricAndSexChromosomeSpotValues()
    {
        var grch38 = OncologyTools.ChromosomeArmLengths("GRCh38").Arms;
        var grch37 = OncologyTools.ChromosomeArmLengths("GRCh37").Arms;

        Assert.Multiple(() =>
        {
            Assert.That((grch38[12].Chromosome, grch38[12].CentromereStart, grch38[12].PArmEnd,
                    grch38[12].CentromereEnd, grch38[12].Length),
                Is.EqualTo(("13", 16_500_000L, 17_700_000L, 18_900_000L, 114_364_328L)),
                "ONCO-CNA-002 F55: chr13 is acrocentric (UCSC hg38 cytoBand acen rows)");
            Assert.That((grch38[22].Chromosome, grch38[22].CentromereStart, grch38[22].PArmEnd,
                    grch38[22].CentromereEnd, grch38[22].Length),
                Is.EqualTo(("X", 58_100_000L, 61_000_000L, 63_800_000L, 156_040_895L)),
                "ONCO-CNA-002 F55: chrX (UCSC hg38 cytoBand acen rows, hg38.chrom.sizes)");
            Assert.That((grch38[23].Chromosome, grch38[23].CentromereStart, grch38[23].PArmEnd,
                    grch38[23].CentromereEnd, grch38[23].Length),
                Is.EqualTo(("Y", 10_300_000L, 10_400_000L, 10_600_000L, 57_227_415L)),
                "ONCO-CNA-002 F55: chrY (UCSC hg38 cytoBand acen rows, hg38.chrom.sizes)");
            Assert.That((grch37[8].Chromosome, grch37[8].CentromereStart, grch37[8].PArmEnd,
                    grch37[8].CentromereEnd, grch37[8].Length),
                Is.EqualTo(("9", 47_300_000L, 49_000_000L, 50_700_000L, 141_213_431L)),
                "ONCO-CNA-002 F55: chr9 under GRCh37 (hg19 cytoBand acen rows, hg19.chrom.sizes)");
            Assert.That(grch37[23].QArmLength, Is.EqualTo(46_873_566L),
                "ONCO-CNA-002 F55: the chrY q arm under GRCh37 (hg19 cytoBand)");
        });
    }

    #endregion
}
