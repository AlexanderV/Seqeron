// MCP-ONCO-001 - MCP tool `is_invar_contamination_risk` (delegates to OncologyAnalyzer.IsInvarContaminationRisk(IEnumerable<InvarLocus>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S140 / D140 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M37
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `getContaminatedSamples`: a sample is unusable
//   as a control when the pooled allele fraction over the patient-specific loci that pass the locus-noise and
//   both-strands filters exceeds (strictly) the allele-frequency threshold; https://github.com/nrlab-CRUK/INVAR2
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IsInvarContaminationRiskTests
{
    #region is_invar_contamination_risk

    // S140 - schema: the locus list is required (an empty list is a valid "nothing to pool") and the allele
    // frequency threshold is a fraction in [0, 1].
    [Test]
    public void IsInvarContaminationRisk_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsInvarContaminationRisk(
            [new InvarLocusItem(21, 1000, 0.4, 0.001), new InvarLocusItem(0, 1000, 0.4, 0.001)]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IsInvarContaminationRisk(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.IsInvarContaminationRisk(
                [new InvarLocusItem(21, 1000, 0.4, 0.001)], alleleFrequencyThreshold: 1.5));
            Assert.Catch<ArgumentException>(() => OncologyTools.IsInvarContaminationRisk(
                [new InvarLocusItem(21, 1000, 0.4, 0.001)], alleleFrequencyThreshold: -0.1));
        });
    }

    // D140 - ONCO-MRD-001 M37 (INVAR2 getContaminatedSamples, default threshold 0.01 = 10 of 1000 reads
    // pooled over two loci): 21 of 2000 reads is a pooled AF of 0.0105 > 0.01 and flags contamination,
    // while 20 of 2000 is exactly 0.01 and does NOT (the comparison is strict). A locus that fails the
    // locus-noise filter is left out of the pool even when it carries half the reads.
    [Test]
    public void IsInvarContaminationRisk_Binding_InvokesSuccessfully()
    {
        var noisy = new InvarLocusItem(500, 1000, 0.4, 0.001) { LocusNoisePass = false };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IsInvarContaminationRisk(
                    [new InvarLocusItem(21, 1000, 0.4, 0.001), new InvarLocusItem(0, 1000, 0.4, 0.001)]).IsContaminationRisk,
                Is.True,
                "ONCO-MRD-001 M37: pooled AF 21/2000 = 0.0105 exceeds the threshold (INVAR2 getContaminatedSamples)");
            Assert.That(OncologyTools.IsInvarContaminationRisk(
                    [new InvarLocusItem(20, 1000, 0.4, 0.001), new InvarLocusItem(0, 1000, 0.4, 0.001), noisy]).IsContaminationRisk,
                Is.False,
                "ONCO-MRD-001 M37: 20/2000 = 0.01 is not above the threshold and the noisy locus is excluded (INVAR2)");
            Assert.That(OncologyTools.IsInvarContaminationRisk(Array.Empty<InvarLocusItem>()).IsContaminationRisk,
                Is.False,
                "ONCO-MRD-001 M37: with no poolable locus there is no contamination evidence (INVAR2)");
        });
    }

    #endregion
}
