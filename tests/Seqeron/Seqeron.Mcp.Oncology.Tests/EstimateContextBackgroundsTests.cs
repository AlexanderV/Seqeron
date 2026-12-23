// MCP-ONCO-001 - MCP tool `estimate_context_backgrounds` (delegates to OncologyAnalyzer.EstimateContextBackgrounds(IEnumerable<OffTargetObservation>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S080 / D080 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M36
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `calculateBackgroundError` +
//   `errorTableComplementaryClasses` (type `locus_noise.both_strands`): off-target reads are counted per
//   mutation class and trinucleotide context, a class is merged with its reverse complement, records that
//   fail the locus-noise or both-strands filter are dropped, and the rate is mutant reads / depth; a class
//   with no passing record has no rate (NA in R). https://github.com/nrlab-CRUK/INVAR2
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimateContextBackgroundsTests
{
    #region estimate_context_backgrounds

    // S080 - schema: the observations are required; the trinucleotide is exactly three bases whose middle
    // base is the reference base, and the alternate base (when present) differs from the reference and is
    // one of A, C, G, T.
    [Test]
    public void EstimateContextBackgrounds_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateContextBackgrounds(Invar2Observations()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateContextBackgrounds(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateContextBackgrounds(
                [new OffTargetObservationItem("C", "T", "AGG", 0, 0, 1)]),
                "the middle base of the trinucleotide must be the reference base");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateContextBackgrounds(
                [new OffTargetObservationItem("C", "C", "ACG", 0, 0, 1)]),
                "the alternate base must differ from the reference base");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateContextBackgrounds(
                [new OffTargetObservationItem("C", "N", "ACG", 0, 0, 1)]),
                "N is not a substitution");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateContextBackgrounds(
                [new OffTargetObservationItem("C", "T", "AC", 0, 0, 1)]),
                "the trinucleotide context is three bases");
        });
    }

    // D080 - ONCO-MRD-001 M36 (INVAR2 calculateBackgroundError + errorTableComplementaryClasses):
    //   A[C>T]G: 5 mutant reads of 5000 merged with the complementary G>A in CGT (2 of 3000) and the
    //            reference depths of both contexts -> 7 / 25000;
    //   the strand-biased A[C>T]G record (4 forward, 0 reverse) is dropped by the both-strands filter;
    //   A[C>A]G: the only record fails the locus-noise filter -> 0 mutant reads over the 15000 reference
    //            depth of the context;
    //   A[T>G]A: 3 of 100 merged with the complementary A>C in TAT, whose record is strand-biased, so only
    //            its reference depth (450) counts -> 3 / 1450.
    [Test]
    public void EstimateContextBackgrounds_Binding_InvokesSuccessfully()
    {
        var rates = OncologyTools.EstimateContextBackgrounds(Invar2Observations()).Backgrounds;

        Assert.That(rates.Keys, Is.EquivalentTo(new[] { "A[C>A]G", "A[C>T]G", "A[T>G]A" }),
            "ONCO-MRD-001 M36: one rate per mutation class and trinucleotide context (INVAR2)");
        Assert.Multiple(() =>
        {
            Assert.That(rates["A[C>T]G"].MutantReads, Is.EqualTo(7),
                "ONCO-MRD-001 M36: 5 (A[C>T]G) + 2 (complementary G>A in CGT); the strand-biased record is dropped");
            Assert.That(rates["A[C>T]G"].Depth, Is.EqualTo(25_000),
                "ONCO-MRD-001 M36: 15000 + 10000 reference depth of the merged complementary contexts");
            Assert.That(rates["A[C>T]G"].BackgroundErrorRate, Is.EqualTo(7.0 / 25_000).Within(1e-15),
                "ONCO-MRD-001 M36: rate = mutant reads / depth (INVAR2 calculateBackgroundError)");
            Assert.That(rates["A[C>A]G"].BackgroundErrorRate, Is.EqualTo(0.0).Within(1e-15),
                "ONCO-MRD-001 M36: the only A[C>A]G record fails the locus-noise filter => no mutant read counts");
            Assert.That(rates["A[T>G]A"].MutantReads, Is.EqualTo(3), "ONCO-MRD-001 M36: 3 mutant reads of A[T>G]A");
            Assert.That(rates["A[T>G]A"].Depth, Is.EqualTo(1450),
                "ONCO-MRD-001 M36: 1000 (ATA) + 450 (reference depth of the filtered complementary TAT record)");
        });
    }

    // D080 / ONCO-MRD-001 M36 corner case: a class whose every record is filtered out has no rate at all
    // (NA in the INVAR2 R table), rather than a zero rate.
    [Test]
    public void EstimateContextBackgrounds_Binding_ClassWithoutAPassingRecordIsOmitted()
    {
        Assert.That(OncologyTools.EstimateContextBackgrounds(
                [new OffTargetObservationItem("C", "T", "ACG", 4, 0, 1000)]).Backgrounds,
            Is.Empty,
            "ONCO-MRD-001 M36: the strand-biased record is dropped and nothing is left to estimate (INVAR2 NA)");
    }

    // ONCO-MRD-001 M36 dataset (INVAR2 oracle).
    private static OffTargetObservationItem[] Invar2Observations() =>
    [
        new("C", null, "ACG", 0, 0, 10_000),
        new("C", "T", "ACG", 3, 2, 5000),
        new("C", "T", "ACG", 4, 0, 1000),
        new("G", "A", "CGT", 1, 1, 3000),
        new("G", null, "CGT", 0, 0, 7000),
        new("C", "A", "ACG", 2, 2, 800, LocusNoisePass: false),
        new("T", null, "ATA", 0, 0, 900),
        new("T", "G", "ATA", 1, 2, 100),
        new("A", "C", "TAT", 5, 0, 50),
        new("A", null, "TAT", 0, 0, 450),
    ];

    #endregion
}
