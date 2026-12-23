// MCP-ONCO-001 - MCP tool `detect_whole_genome_doubling_supplied_length` (delegates to OncologyAnalyzer.DetectWholeGenomeDoublingFromSuppliedLength(IEnumerable<AlleleSpecificSegment>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S077 / D077 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-PLOIDY-001 - docs/Evidence/ONCO-PLOIDY-001-Evidence.md, tests/TestSpecs/ONCO-PLOIDY-001.md L1-L4, F9
// Source: facets-suite R/copy-number-scores.R - `calculate_fraction_cna` passes `get_sample_genome(segs)`
//   (per chromosome, size = max(end) - min(start)) to `is_genome_doubled`, so the denominator is the
//   interrogated span rather than the reference assembly: autosomal_genome = sum(size[chr in 1:22]),
//   frac = sum(length[mcn >= 2 and chrom in 1:22]) / autosomal_genome, wgd = frac > 0.5;
//   https://github.com/mskcc/facets-suite
// Source: Bielski CM et al. (2018), Nat Genet 50:1189-1195 (PMID 30013179);
//   https://doi.org/10.1038/s41588-018-0165-1
// The expected fractions are those of a line-by-line port of parse_segs / get_sample_genome /
// is_genome_doubled (ONCO-PLOIDY-001 F9), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DetectWholeGenomeDoublingSuppliedLengthTests
{
    #region detect_whole_genome_doubling_supplied_length

    // S077 - schema: the segment list is required and, unlike the reference-assembly tool, must not be empty
    // and must contain an autosomal segment - the supplied-length denominator is otherwise 0 and the fraction
    // undefined (facets-suite computes 0/0 = NaN there).
    [Test]
    public void DetectWholeGenomeDoublingSuppliedLength_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DetectWholeGenomeDoublingSuppliedLength(SixtyPercentElevated()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.DetectWholeGenomeDoublingSuppliedLength(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                Array.Empty<AlleleSpecificSegmentItem>()),
                "ONCO-PLOIDY-001 L3: the supplied-length fraction is undefined for an empty segment set");
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                [new AlleleSpecificSegmentItem("X", 0, 100_000_000, 2, 2)]),
                "ONCO-PLOIDY-001 F9: with no autosomal segment facets-suite gets 0/0 = NaN");
            Assert.Throws<ArgumentException>(() => OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                [new AlleleSpecificSegmentItem("1", 100, 50, 2, 1)]));
        });
    }

    // D077 - ONCO-PLOIDY-001 L1 / L2: 60 Mb elevated out of a 100 Mb interrogated span is a fraction of 0.60
    // and therefore doubled, while exactly half is not (the facets-suite threshold is strictly > 0.5).
    [Test]
    public void DetectWholeGenomeDoublingSuppliedLength_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.DetectWholeGenomeDoublingSuppliedLength(SixtyPercentElevated())
                .IsWholeGenomeDoubled,
                Is.True,
                "ONCO-PLOIDY-001 L1: 60e6 / 100e6 = 0.60 > 0.5 (facets-suite is_genome_doubled)");
            Assert.That(OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                [
                    new AlleleSpecificSegmentItem("1", 0, 50_000_000, 2, 1),
                    new AlleleSpecificSegmentItem("2", 0, 50_000_000, 1, 1),
                ]).IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 L2: a fraction of exactly 0.50 is not strictly greater than 0.5");
        });
    }

    // D077 / ONCO-PLOIDY-001 F9: the denominator is `get_sample_genome`, so a gap inside a chromosome still
    // counts toward the interrogated span, the span starts at the first segment's start rather than at 0, and
    // the sex chromosomes leave both the numerator and the denominator.
    [Test]
    public void DetectWholeGenomeDoublingSuppliedLength_Binding_FacetsSuiteSampleGenomeDenominator()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                [
                    new AlleleSpecificSegmentItem("1", 0, 60_000_000, 2, 2),
                    new AlleleSpecificSegmentItem("1", 100_000_000, 140_000_000, 1, 1),
                ]).IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 F9: 60e6 / (140e6 - 0) = 0.4286 - the 40 Mb gap is inside get_sample_genome's size");
            Assert.That(OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                [
                    new AlleleSpecificSegmentItem("chr1", 10_000_000, 70_000_000, 2, 2),
                    new AlleleSpecificSegmentItem("chr1", 70_000_000, 110_000_000, 1, 1),
                ]).IsWholeGenomeDoubled,
                Is.True,
                "ONCO-PLOIDY-001 F9: size = max(end) - min(start) = 100e6, so 60e6/100e6 = 0.6 > 0.5");
            Assert.That(OncologyTools.DetectWholeGenomeDoublingSuppliedLength(
                [
                    new AlleleSpecificSegmentItem("1", 0, 40_000_000, 2, 2),
                    new AlleleSpecificSegmentItem("1", 40_000_000, 100_000_000, 1, 1),
                    new AlleleSpecificSegmentItem("X", 0, 100_000_000, 2, 2),
                ]).IsWholeGenomeDoubled,
                Is.False,
                "ONCO-PLOIDY-001 F9: chrX is not in 1:22, so the fraction is 40e6/100e6 = 0.4");
        });
    }

    // ONCO-PLOIDY-001 L1 dataset.
    private static AlleleSpecificSegmentItem[] SixtyPercentElevated() =>
    [
        new("1", 0, 60_000_000, 2, 0),
        new("2", 0, 40_000_000, 1, 1),
    ];

    #endregion
}
