// MCP-ONCO-001 - MCP tool `calibrate_invar_detection_threshold` (delegates to OncologyAnalyzer.CalibrateInvarDetectionThreshold(IEnumerable<InvarScoreObservation>, IEnumerable<InvarScoreObservation>, long); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S026 / D026 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M38
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - `cutPointGLRT`: the detection cut-off is the
//   OptimalCutpoints `MaxSpSe` point of the patient-versus-control GLRT scores, and controls shallower than
//   every patient sample are left out; https://github.com/nrlab-CRUK/INVAR2
// Source: Lopez-Raton et al. (2014), J. Stat. Softw. 61(8), "OptimalCutpoints: An R Package for Selecting
//   Optimal Cutpoints in Diagnostic Tests" (the `MaxSpSe` criterion); https://doi.org/10.18637/jss.v061.i08
// The expected numbers are the R-locked oracle of ONCO-MRD-001 M38, not a run of this library.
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
public sealed class CalibrateInvarDetectionThresholdTests
{
    // ONCO-MRD-001 M38 dataset: five patient GLRT scores and ten control GLRT scores.
    private static readonly double[] PatientScores = { 0.002, 0.01, 0.0004, 0.03, 0.0008 };
    private static readonly double[] ControlScores = { 0, 0, 0.001, 0.0002, 0, 0.003, 0.0005, 0, 0.0009, 0.004 };

    #region calibrate_invar_detection_threshold

    // S026 - schema: both score series are required, at least one patient sample must be usable, and the
    // minimum number of informative reads is non-negative.
    [Test]
    public void CalibrateInvarDetectionThreshold_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CalibrateInvarDetectionThreshold(
            Scores(PatientScores, 50_000), Scores(ControlScores, 60_000)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalibrateInvarDetectionThreshold(
                null!, Scores(ControlScores, 60_000)));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalibrateInvarDetectionThreshold(
                Scores(PatientScores, 50_000), null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.CalibrateInvarDetectionThreshold(
                Array.Empty<InvarScoreObservationItem>(), Scores(ControlScores, 60_000)),
                "a cut-off cannot be calibrated without a patient sample");
            Assert.Catch<ArgumentException>(() => OncologyTools.CalibrateInvarDetectionThreshold(
                Scores(PatientScores, 50_000), Scores(ControlScores, 60_000), minimumInformativeReads: -1));
        });
    }

    // D026 - ONCO-MRD-001 M38: the M38 patient and control score series give the INVAR2 / OptimalCutpoints
    // `MaxSpSe` cut-off 0.0013999999999999985 at a specificity of 0.8 (8 of the 10 controls stay below it).
    [Test]
    public void CalibrateInvarDetectionThreshold_Binding_InvokesSuccessfully()
    {
        var cutoff = OncologyTools.CalibrateInvarDetectionThreshold(
            Scores(PatientScores, 50_000), Scores(ControlScores, 60_000));

        Assert.Multiple(() =>
        {
            Assert.That(cutoff.ScoreThreshold, Is.EqualTo(0.0013999999999999985).Within(1e-15),
                "ONCO-MRD-001 M38: INVAR2 cutPointGLRT with OptimalCutpoints MaxSpSe");
            Assert.That(cutoff.Specificity, Is.EqualTo(0.8).Within(1e-15),
                "ONCO-MRD-001 M38: 8 of 10 control samples stay below the cut-off");
        });
    }

    // D026 / ONCO-MRD-001 M38 corner case: controls that are all at zero give the tiny floor threshold
    // 1e-31 at a specificity of 1, so only a positive score is a detection (INVAR2 cutPointGLRT).
    [Test]
    public void CalibrateInvarDetectionThreshold_Binding_ZeroControlsUseTheFloorThreshold()
    {
        var controls = new InvarScoreObservationItem[]
        {
            new(0.5, false, 60_000),
            new(0, true, 60_000),
            new(9, true, 20_000),
        };

        var cutoff = OncologyTools.CalibrateInvarDetectionThreshold(Scores([0.002, 0.01], 15_000), controls);

        Assert.Multiple(() =>
        {
            Assert.That(cutoff.ScoreThreshold, Is.EqualTo(1e-31).Within(1e-45),
                "ONCO-MRD-001 M38: all usable controls at 0 leave the INVAR2 floor cut-off 1e-31");
            Assert.That(cutoff.Specificity, Is.EqualTo(1.0),
                "ONCO-MRD-001 M38: no control exceeds the floor cut-off");
        });
    }

    private static InvarScoreObservationItem[] Scores(double[] scores, params long[] informativeReads) =>
        [.. scores.Select((score, i) => new InvarScoreObservationItem(score, true, informativeReads[i % informativeReads.Length]))];

    #endregion
}
