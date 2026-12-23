// MCP-ONCO-001 - MCP tool `detect_whole_genome_doubling` (delegates to OncologyAnalyzer.DetectWholeGenomeDoubling(IEnumerable<AlleleSpecificSegment>) / (…, ReferenceGenome); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S076 / D076 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PLOIDY-001 - docs/Evidence/ONCO-PLOIDY-001-Evidence.md, tests/TestSpecs/ONCO-PLOIDY-001.md M8-M12, M18, S1, S3, F9
// Source: Bielski CM et al. (2018), Nat Genet 50:1189-1195 (PMID 30013179) - a genome is whole-genome doubled
//   when more than half of it carries a major allele copy number of at least 2;
//   https://doi.org/10.1038/s41588-018-0165-1
// Source: facets-suite R/copy-number-scores.R `is_genome_doubled` - frac = sum(length[mcn >= 2 and
//   chrom in 1:22]) / autosomal_genome, wgd = frac > 0.5 (strictly greater);
//   https://github.com/mskcc/facets-suite
// Source: UCSC hg38.chrom.sizes and hg19.chrom.sizes - the autosomal genome (sum of chr1-22) is
//   2,875,001,522 bp for GRCh38 and 2,881,033,286 bp for GRCh37 (retrieved 2026-06-22).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectWholeGenomeDoublingTests
{
    // Sum of chr1-22 of UCSC hg38.chrom.sizes / hg19.chrom.sizes.
    private const long GRCh38AutosomalGenome = 2_875_001_522L;
    private const long GRCh37AutosomalGenome = 2_881_033_286L;

    #region detect_whole_genome_doubling

    // S076 - schema: the segment list is required (an empty list is not doubled rather than an error, because
    // the denominator is the reference genome), coordinates must not be inverted and the reference genome
    // must be one of the documented enum names.
    [Test]
    public void DetectWholeGenomeDoubling_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectWholeGenomeDoubling(
            [new AlleleSpecificSegmentItem("1", 0, 100_000_000, 2, 2)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectWholeGenomeDoubling(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 100, 50, 2, 1)]));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, 100, 2, 1)], genome: "GRCh99"));
        });
    }

    // D076 - ONCO-PLOIDY-001 M8/M9/M10 (facets-suite is_genome_doubled against the UCSC GRCh38 autosomal
    // genome): one base more than half of the autosomal genome at major copy number 2 is doubled, exactly
    // half is not (the threshold is strictly greater than 0.5) and one base less is not.
    [Test]
    public void DetectWholeGenomeDoubling_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, (GRCh38AutosomalGenome / 2) + 1, 2, 0)],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.True,
                "ONCO-PLOIDY-001 M8: just over half of sum(chr1-22) at major CN >= 2 is whole-genome doubled " +
                "(Bielski et al. 2018; facets-suite is_genome_doubled)");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, GRCh38AutosomalGenome / 2, 2, 1)],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 M9: a fraction of exactly 0.5 is not strictly greater than 0.5 (facets-suite)");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, (GRCh38AutosomalGenome / 2) - 1, 2, 2)],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 M10: just under half of the autosomal genome is not doubled (facets-suite)");
        });
    }

    // D076 / ONCO-PLOIDY-001 M11, M12, M18, S1, S3: the rule keys on the MAJOR allele copy number, the
    // denominator is the reference genome (so a small fully amplified region is not a doubling), a 2:0 LOH
    // segment counts as elevated, sex-chromosome segments are excluded, and an empty profile is not doubled.
    [Test]
    public void DetectWholeGenomeDoubling_Binding_PublishedNumeratorAndDenominator()
    {
        long overHalf = (GRCh38AutosomalGenome / 2) + 1;

        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [
                    new AlleleSpecificSegmentItem("1", 0, 200_000_000, 1, 1),
                    new AlleleSpecificSegmentItem("2", 0, 200_000_000, 1, 1),
                ],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 M11: balanced diploid segments have major CN 1, so the numerator is 0");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, 100_000_000, 2, 2)],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 M12: 100 Mb is about 3.5 % of the GRCh38 autosomal genome, not a doubling");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, overHalf, 2, 0)],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.True,
                "ONCO-PLOIDY-001 S1: a 2:0 LOH segment has major CN 2 and counts as elevated");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("X", 0, overHalf, 2, 2)],
                genome: "GRCh38").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 S3: facets-suite restricts the numerator to chrom in 1:22");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                Array.Empty<AlleleSpecificSegmentItem>(), genome: "GRCh38").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 M18: with a fixed reference denominator an empty profile gives fraction 0");
        });
    }

    // D076 / ONCO-PLOIDY-001: the denominator follows the requested assembly - GRCh37's autosomal genome is
    // 2,881,033,286 bp, so a span that is just over half of the GRCh38 genome is just under half of it.
    [Test]
    public void DetectWholeGenomeDoubling_Binding_UsesTheRequestedAssemblyDenominator()
    {
        long justOverHalfOfGRCh38 = (GRCh38AutosomalGenome / 2) + 1;

        Assert.Multiple(() =>
        {
            Assert.That(justOverHalfOfGRCh38, Is.LessThan(GRCh37AutosomalGenome / 2),
                "the GRCh37 autosomal genome (UCSC hg19.chrom.sizes) is the larger of the two");
            Assert.That(OncologyTools.DetectWholeGenomeDoubling(
                [new AlleleSpecificSegmentItem("1", 0, justOverHalfOfGRCh38, 2, 1)],
                genome: "GRCh37").IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001: the same span is below half of sum(chr1-22) under GRCh37 " +
                "(UCSC hg19.chrom.sizes)");
        });
    }

    #endregion
}
