// MCP-ONCO-001 - MCP tool `estimate_locus_background` (delegates to OncologyAnalyzer.EstimateLocusBackground(IEnumerable<ControlLocusObservation>, double, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S085 / D085 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M21-M24 (INV-13)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `createLociErrorRateTable`: the per-locus
//   background allele frequency is the pooled control rate sum(ALT_F + ALT_R) / sum(DP), and a locus passes
//   the locus-noise filter when the share of control samples carrying signal stays below the control
//   proportion AND the pooled background stays below the maximum background allele frequency;
//   https://github.com/nrlab-CRUK/INVAR2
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
public sealed class EstimateLocusBackgroundTests
{
    #region estimate_locus_background

    // S085 - schema: the control observations are required and non-empty, every observation names its
    // control sample, and the two filter thresholds are fractions in (0, 1].
    [Test]
    public void EstimateLocusBackground_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateLocusBackground(Controls(total: 20, withSignal: 1, altPerSignal: 1, depth: 1000)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateLocusBackground(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateLocusBackground(Array.Empty<ControlLocusObservationItem>()));
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateLocusBackground(
                [new ControlLocusObservationItem(null!, 0, 0, 10)]), "a control observation must name its sample");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateLocusBackground(
                [new ControlLocusObservationItem("C0", 20, 0, 10)]), "more alt reads than depth is impossible");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateLocusBackground(
                Controls(total: 20, withSignal: 1, altPerSignal: 1, depth: 1000), maxBackgroundAlleleFrequency: 0.0));
        });
    }

    // D085 - ONCO-MRD-001 M22: 20 control samples at depth 1000, one of them carrying a single mutant read.
    // The pooled background is 1/20000 = 5e-5 and one control carries signal, so the signal share 0.05 stays
    // below the default control proportion 0.1 and the locus passes the noise filter (INVAR2).
    [Test]
    public void EstimateLocusBackground_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.EstimateLocusBackground(Controls(total: 20, withSignal: 1, altPerSignal: 1, depth: 1000));

        Assert.Multiple(() =>
        {
            Assert.That(result.BackgroundErrorRate, Is.EqualTo(5e-5).Within(1e-12),
                "ONCO-MRD-001 M22: BACKGROUND_AF = sum(alt)/sum(DP) = 1/20000 (INVAR2 createLociErrorRateTable)");
            Assert.That(result.ControlSampleCount, Is.EqualTo(20), "ONCO-MRD-001 M22: 20 distinct control samples");
            Assert.That(result.ControlSamplesWithSignal, Is.EqualTo(1),
                "ONCO-MRD-001 M22: one control sample carries a mutant read");
            Assert.That(result.LocusNoisePass, Is.True,
                "ONCO-MRD-001 M22: signal share 0.05 < 0.1 and background 5e-5 < 0.01 => LOCUS_NOISE.PASS (INVAR2)");
        });
    }

    // D085 / ONCO-MRD-001 M21: 20 clean controls with 2 mutant reads of 1000 each recover the injected
    // per-locus error rate 40/20000 = 0.002. M23: signal in 5 of 20 controls is a recurrently noisy locus
    // (share 0.25 >= 0.1), which fails the filter.
    [Test]
    public void EstimateLocusBackground_Binding_PooledRateAndRecurrentSignal()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.EstimateLocusBackground(
                    Controls(total: 20, withSignal: 20, altPerSignal: 2, depth: 1000)).BackgroundErrorRate,
                Is.EqualTo(0.002).Within(1e-12),
                "ONCO-MRD-001 M21: the pooled control allele fraction recovers the injected error rate 0.002 (INVAR2)");
            Assert.That(OncologyTools.EstimateLocusBackground(
                    Controls(total: 20, withSignal: 5, altPerSignal: 1, depth: 1000)).LocusNoisePass,
                Is.False,
                "ONCO-MRD-001 M23: signal in 5/20 controls is a share of 0.25 >= 0.1 => the locus is noisy (INVAR2)");
        });
    }

    // Control panel: the first `withSignal` samples carry `altPerSignal` mutant reads split over the two
    // strands, the rest carry none; every sample has the same depth (ONCO-MRD-001 control-panel helper).
    private static ControlLocusObservationItem[] Controls(int total, int withSignal, int altPerSignal, int depth)
    {
        var observations = new ControlLocusObservationItem[total];
        for (int i = 0; i < total; i++)
        {
            int alt = i < withSignal ? altPerSignal : 0;
            int forward = alt / 2;
            observations[i] = new ControlLocusObservationItem($"C{i}", forward, alt - forward, depth);
        }

        return observations;
    }

    #endregion
}
