// ONCO-MRD-001 — INVAR per-sample final call
// Source: nrlab-CRUK/INVAR2 6b9ecf36, R/5_analysis/analysisCalculations.R (getIFPatientData, scaleInvarScores, cutPointGLRT).
// Reference values: unmodified R code, tools/review/oracles/B25/mrd_invar2_calls_oracle.R (R 4.3.3, OptimalCutpoints 1.1-5).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_InvarSampleCalls_Tests
{
    private static readonly InvarSampleScore[] Patients =
    {
        new("S1", 0.004, true, 50_000, 0.002, 0.0031),
        new("S2", 0.05, true, 70_000, 0.01, 0.012),
        new("S3", 1e-6, true, 40_000, 0.0004, 0.0002),
        new("S4", 0.0, false, 15_000, 0.0005, 0.0007),
        new("S5", 0.0008, true, 18_000, 0.0008, 0.0060),
        new("S6", 1e-5, true, 12_000, 0.00001, 0.00003),
    };

    private static readonly InvarSampleScore[] Controls =
    {
        new("S1", 1e-5, true, 60_000, 0.0002, 0.0001),
        new("S1", 1e-5, true, 60_000, 0.0030, 0.0040),
        new("S2", 0.02, true, 60_000, 0.9, 0.9), // own IMAF 0.05: contamination risk
        new("S3", 1e-5, true, 60_000, 0.0005, 0.0004),
        new("S3", 0.0, false, 30_000, 0.7, 0.7), // no mutant read: score 0
        new("S4", 1e-5, true, 25_000, 0.0009, 0.0002),
        new("S4", 1e-5, true, 20_000, 0.8, 0.8), // not more than 20 000 reads
        new("S5", 1e-5, true, 45_000, 0.00001), // no sized score: 0
        new("S6", 1e-5, true, 45_000, 0.0001, 0.0003),
        new("S6", 1e-5, true, 45_000, 0.0, 0.0),
    };

    private static void AssertCall(
        InvarSampleCall call, string id, double imaf, InvarCall withoutSize, InvarCall withSize, bool lowSensitivity)
    {
        Assert.Multiple(() =>
        {
            Assert.That(call.SampleId, Is.EqualTo(id));
            Assert.That(call.AdjustedImaf, Is.EqualTo(imaf).Within(1e-18), id);
            Assert.That(call.WithoutSize, Is.EqualTo(withoutSize), id);
            Assert.That(call.WithSize, Is.EqualTo(withSize), id);
            Assert.That(call.LowSensitivity, Is.EqualTo(lowSensitivity), id);
            Assert.That(call.Detected, Is.EqualTo(withSize.Detected), id);
        });
    }

    // FC1 — whole cohort: ADJUSTED_IMAF, DETECTED, SPECIFICITY and LOW_SENSITIVITY of every sample.
    [Test]
    public void CallInvarSamples_Cohort_MatchesInvar2()
    {
        InvarCohortCalls result = CallInvarSamples(Patients, Controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.CutoffWithoutSize.ScoreThreshold, Is.EqualTo(0.0003125).Within(1e-17));
            Assert.That(result.CutoffWithoutSize.Specificity, Is.EqualTo(0.625));
            Assert.That(result.CutoffWithSize!.Value.ScoreThreshold, Is.EqualTo(0.00085).Within(1e-17));
            Assert.That(result.CutoffWithSize!.Value.Specificity, Is.EqualTo(0.875));
            Assert.That(result.ControlCount, Is.EqualTo(8));
            Assert.That(result.Samples, Has.Count.EqualTo(6));
        });
        AssertCall(result.Samples[0], "S1", 0.004, new(0.002, true, 0.875), new(0.0031, true, 0.875), false);
        AssertCall(result.Samples[1], "S2", 0.05, new(0.01, true, 1.0), new(0.012, true, 1.0), false);
        AssertCall(result.Samples[2], "S3", 2.5e-5, new(0.0004, true, 0.625), new(0.0002, false, 0.5), false);
        AssertCall(result.Samples[3], "S4", 1.0 / 15_000, new(0.0, false, 0.0), new(0.0, false, 0.0), true);
        AssertCall(result.Samples[4], "S5", 0.0008, new(0.0008, true, 0.75), new(0.006, true, 1.0), false);
        AssertCall(result.Samples[5], "S6", 1.0 / 12_000, new(0.00001, false, 0.25), new(0.00003, false, 0.375), true);
    }

    // FC2 — a contamination limit of 1 lets the high-IMAF sample S2 back in as a control.
    [Test]
    public void CallInvarSamples_ContaminationLimitOne_KeepsAllControls()
    {
        InvarCohortCalls result = CallInvarSamples(Patients, Controls, contaminationAlleleFrequency: 1.0);

        Assert.Multiple(() =>
        {
            Assert.That(result.ControlCount, Is.EqualTo(9));
            Assert.That(result.CutoffWithoutSize.ScoreThreshold, Is.EqualTo(0.00033333333333333338).Within(1e-17));
            Assert.That(result.CutoffWithSize!.Value.ScoreThreshold, Is.EqualTo(0.0012).Within(1e-17));
            Assert.That(result.Samples.Select(s => s.WithSize!.Value.Specificity),
                Is.EqualTo(new[] { 7.0 / 9, 8.0 / 9, 4.0 / 9, 0.0, 8.0 / 9, 3.0 / 9 }).Within(1e-15));
        });
    }

    // FC3 — controls shallower than the shallowest patient sample do not calibrate the cut-off but count for SPECIFICITY.
    [Test]
    public void CallInvarSamples_DeepPatients_CalibratesOnDeepControlsOnly()
    {
        InvarCohortCalls result = CallInvarSamples(Patients.Take(3), Controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.CutoffWithoutSize.ScoreThreshold, Is.EqualTo(0.00091666666666666741).Within(1e-17));
            Assert.That(result.CutoffWithoutSize.Specificity, Is.EqualTo(5.0 / 6).Within(1e-15));
            Assert.That(result.CutoffWithSize!.Value.ScoreThreshold, Is.EqualTo(0.001).Within(1e-17));
            Assert.That(result.ControlCount, Is.EqualTo(8));
        });
        AssertCall(result.Samples[2], "S3", 2.5e-5, new(0.0004, false, 0.625), new(0.0002, false, 0.5), false);
    }

    // FC4 — without sized scores the unsized verdicts stay the same and decide (library convention).
    [Test]
    public void CallInvarSamples_NoSizedScores_UsesScoresWithoutSize()
    {
        InvarCohortCalls sized = CallInvarSamples(Patients, Controls);
        InvarCohortCalls result = CallInvarSamples(Patients.Select(s => s with { ScoreWithSize = null }), Controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.CutoffWithSize, Is.Null);
            Assert.That(result.Samples.Select(s => s.WithSize), Is.All.Null);
            Assert.That(result.Samples.Select(s => s.WithoutSize), Is.EqualTo(sized.Samples.Select(s => s.WithoutSize)));
            Assert.That(result.Samples.Select(s => s.Detected), Is.EqualTo(new[] { true, true, true, false, true, false }));
            Assert.That(result.Samples.Select(s => s.LowSensitivity), Is.EqualTo(new[] { false, false, false, true, false, true }));
        });
    }

    [Test]
    public void CallInvarSamples_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => CallInvarSamples(null!, Controls));
            Assert.Throws<ArgumentNullException>(() => CallInvarSamples(Patients, null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => CallInvarSamples(Patients, Controls, contaminationAlleleFrequency: 1.1));
            Assert.Throws<ArgumentException>(() => CallInvarSamples(Array.Empty<InvarSampleScore>(), Controls));
            Assert.Throws<ArgumentException>(() => CallInvarSamples(Patients, Array.Empty<InvarSampleScore>()));
            Assert.Throws<ArgumentException>(() => CallInvarSamples(Patients.Append(Patients[0]), Controls), "repeated sample");
            foreach (InvarSampleScore bad in new[]
                     {
                         Patients[0] with { SampleId = "" }, Patients[0] with { Imaf = 1.5 }, Patients[0] with { Imaf = double.NaN },
                         Patients[0] with { InformativeReads = 0 }, Patients[0] with { ScoreWithoutSize = double.NaN },
                         Patients[0] with { ScoreWithSize = double.PositiveInfinity }, Patients[0] with { ScoreWithSize = null },
                     })
            {
                Assert.Throws<ArgumentException>(() => CallInvarSamples(Patients.Skip(1).Append(bad), Controls), bad.ToString());
            }
        });
    }
}
