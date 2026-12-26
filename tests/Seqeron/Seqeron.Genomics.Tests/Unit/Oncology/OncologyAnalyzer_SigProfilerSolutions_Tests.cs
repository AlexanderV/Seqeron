using System.Globalization;
using System.IO.Compression;
using System.Text.Json;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-002: the solutions <c>SelectRank</c> returns, against SigProfilerExtractor 1.6.1. The stored cases come from the
/// unmodified <c>sigProfilerExtractor()</c>, from its input check to <c>stabVsRError</c>, with SigProfilerAssignment 1.1.6 for
/// the exposures (TestData/Oncology/sigprofiler_selectrank_oracle.py). The NMF factors are part of a case: both sides
/// start from the same ones, because the reference factorises with PyTorch.
/// </summary>
[TestFixture]
public class OncologyAnalyzer_SigProfilerSolutions_Tests
{
    private sealed record OracleRank(
        int Rank, double[][] Signatures, double[][] Exposures, double[] Stability, double[] Total, double[] L2,
        double Minimum, double Average, double Frobenius);

    private sealed record OracleSpread(
        double[][] Signatures, double[][] Exposures, double[][] Replicates, double?[][] Samples, double?[] Summary);

    private sealed record OracleCase(
        int Case, double[][] V, int Min, int Max, int Runs, int Seed, bool Resample, JsonElement Normalization,
        double[] Thresholds, int[] Kept, double[][][][] W, double[][][][] H, OracleRank[] Ranks, OracleSpread[] Spread,
        double[][] Replicate, int? Solution, JsonElement[][] Choices, string[]? P, bool Unstable, string Distance = "cosine");

    private static readonly Dictionary<int, OracleCase> Cases = Load();

    private static IEnumerable<int> CaseNumbers => Cases.Keys;

    private static Dictionary<int, OracleCase> Load()
    {
        using Stream raw = typeof(OncologyAnalyzer_SigProfilerSolutions_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Oncology.sigprofiler_selectrank_oracle.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var options = new JsonSerializerOptions { PropertyNameCaseInsensitive = true };
        var cases = new Dictionary<int, OracleCase>();
        while (reader.ReadLine() is { } line)
        {
            OracleCase c = JsonSerializer.Deserialize<OracleCase>(line, options)!;
            cases.Add(c.Case, c);
        }

        return cases;
    }

    private static (RankSelectionResult Result, double[][] LastReplicate) Run(
        OracleCase c, bool exome = false, bool allowStabilityDrop = false, SignatureDistance? distance = null)
    {
        distance ??= c.Distance == "correlation" ? SignatureDistance.Correlation : SignatureDistance.Cosine;
        long? cutoff = c.Normalization.ValueKind == JsonValueKind.Number ? c.Normalization.GetInt64() : null;
        NmfMatrixNormalization method = c.Normalization.ToString() switch
        {
            "100X" => NmfMatrixNormalization.HundredTimesChannels,
            "log2" => NmfMatrixNormalization.Log2,
            "none" => NmfMatrixNormalization.None,
            _ => NmfMatrixNormalization.GaussianMixture,
        };
        double[][] last = [];
        RankSelectionResult result = SelectRank(
            c.V, c.Min, c.Max, c.Runs,
            new StabilityThresholds(c.Thresholds[0], c.Thresholds[1], c.Thresholds[2], exome, allowStabilityDrop), c.Seed,
            RandomStream.NumPyPcg64Dxsm, c.Resample, method, cutoff,
            (replicate, rank, run, _) =>
            {
                last = replicate;
                int i = rank - c.Ranks[0].Rank;
                double[][] signatures = c.W[i][run];
                double[][] w = replicate.Select((_, channel) => signatures.Select(s => s[channel]).ToArray()).ToArray();
                return (w, c.H[i][run], 0.0, (int)c.Spread[i].Replicates[run][6]);
            },
            distance.Value);
        return (result, last);
    }

    [TestCaseSource(nameof(CaseNumbers))]
    public void SelectRank_ReturnsTheSolutionsOfSigProfilerExtractor(int number)
    {
        OracleCase c = Cases[number];
        (RankSelectionResult result, double[][] replicate) = Run(c);

        Assert.Multiple(() =>
        {
            Assert.That(result.SampleIndices, Is.EqualTo(c.Kept), "samples with mutations");
            Assert.That(result.PerRank.Select(r => r.Rank), Is.EqualTo(c.Ranks.Select(r => r.Rank)), "ranks evaluated");
            Assert.That(replicate, Is.EqualTo(c.Replicate), "matrix given to the NMF");
        });
        for (int i = 0; i < c.Ranks.Length; i++)
        {
            OracleRank expected = c.Ranks[i];
            RankSolution solution = result.Solutions[i];
            RankStability stability = result.PerRank[i];
            Assert.Multiple(() =>
            {
                Assert.That(solution.Rank, Is.EqualTo(expected.Rank));
                Assert.That(solution.Signatures, Is.EqualTo(expected.Signatures).Within(1e-12), "signatures");
                Assert.That(solution.Exposures, Is.EqualTo(expected.Exposures), "exposures");
                Assert.That(solution.Exposures.Select(row => row.Sum()), Is.EqualTo(expected.Total), "total mutations");
                Assert.That(solution.SignatureStabilities, Is.EqualTo(expected.Stability), "stability of the signatures");
                Assert.That(solution.SampleRelativeL2Errors, Is.EqualTo(expected.L2).Within(1e-9), "L2_Norm_%");
                Assert.That(stability.AverageStability, Is.EqualTo(expected.Stability.Average()).Within(1e-12));
                Assert.That(Math.Round(stability.AverageStability, 2), Is.EqualTo(expected.Average), "avgStability");
                Assert.That(Math.Round(stability.MinimumStability, 2), Is.EqualTo(expected.Minimum), "Stability");
                Assert.That(Math.Round(stability.RelativeFrobeniusError / 100.0, 4), Is.EqualTo(expected.Frobenius), "Matrix Frobenius%");
            });
        }
    }

    // clustering_distance="correlation": these cases would have other stabilities with the default distance.
    [Test]
    public void SelectRank_CorrelationDistance_IsNotTheCosineDistance()
    {
        OracleCase[] cases = Cases.Values.Where(c => c.Distance == "correlation").ToArray();

        Assert.That(cases, Has.Length.EqualTo(7));
        foreach (OracleCase c in cases)
        {
            double[] cosine = Run(c, distance: SignatureDistance.Cosine).Result.PerRank.Select(r => r.AverageStability).ToArray();
            Assert.That(cosine, Is.Not.EqualTo(c.Ranks.Select(r => r.Stability.Average())).Within(1e-6), $"case {c.Case}");
        }
    }

    // *_Signatures_SEM_Error.txt, *_NMF_Activities_SEM_Error.txt and *_NMF_Convergence_Information.txt before they are
    // formatted. The last column of the latter is what the factorisation reported.
    [TestCaseSource(nameof(CaseNumbers))]
    public void SelectRank_StandardErrorsAndReplicateFits_AreThoseOfSigProfilerExtractor(int number)
    {
        OracleCase c = Cases[number];
        RankSelectionResult result = Run(c).Result;

        for (int i = 0; i < c.Ranks.Length; i++)
        {
            OracleSpread expected = c.Spread[i];
            RankSolution solution = result.Solutions[i];
            Assert.Multiple(() =>
            {
                Assert.That(solution.SignatureStandardErrors, Is.EqualTo(expected.Signatures).Within(1e-14), "signatures");
                Assert.That(solution.ExposureStandardErrors, Is.EqualTo(expected.Exposures).Within(1e-9), "activities");
                Assert.That(solution.Replicates, Has.Count.EqualTo(c.Runs));
                for (int run = 0; run < c.Runs; run++)
                {
                    Assert.That(Measures(solution.Replicates[run]), Is.EqualTo(expected.Replicates[run]).Within(1e-9), $"replicate {run}");
                }
            });
        }
    }

    // *_Samples_stats.txt and the columns of All_solutions_stat.csv that stabVsRError derives from it.
    [TestCaseSource(nameof(CaseNumbers))]
    public void SelectRank_SampleFits_AreThoseOfSigProfilerExtractor(int number)
    {
        OracleCase c = Cases[number];
        RankSelectionResult result = Run(c).Result;

        for (int i = 0; i < c.Ranks.Length; i++)
        {
            RankSolution solution = result.Solutions[i];
            Assert.Multiple(() =>
            {
                Assert.That(solution.SampleFits.Select(Measures), Is.EqualTo(c.Spread[i].Samples.Select(OrNaN)).Within(1e-9), "samples");
                Assert.That(Measures(result.PerRank[i].SampleFits), Is.EqualTo(OrNaN(c.Spread[i].Summary)).Within(1e-9), "summary");
                Assert.That(solution.SampleFits.Select(fit => fit.RelativeL2Norm), Is.EqualTo(solution.SampleRelativeL2Errors));
            });
        }
    }

    // The generator writes null for NaN.
    private static double[] OrNaN(double?[] row) => row.Select(x => x ?? double.NaN).ToArray();

    // In the order of the columns of the reference.
    private static double[] Measures(SampleFit fit) =>
    [
        fit.TotalMutations, fit.CosineSimilarity, fit.L1Norm, fit.RelativeL1Norm, fit.L2Norm, fit.RelativeL2Norm,
        fit.KullbackLeiblerDivergence, fit.Correlation,
    ];

    private static double[] Measures(SampleFitSummary fits) =>
    [
        fits.MedianRelativeL1Norm, fits.MaximumRelativeL1Norm, fits.MedianRelativeL2Norm, fits.MaximumRelativeL2Norm,
        fits.MeanKullbackLeiblerDivergence, fits.MaximumKullbackLeiblerDivergence, fits.MeanCosineDistance,
        fits.MaximumCosineDistance, fits.MeanCorrelation, fits.MinimumCorrelation,
    ];

    private static double[] Measures(ReplicateFit fit) =>
    [
        fit.L1Norm, fit.RelativeL1Norm, fit.L2Norm, fit.RelativeL2Norm, fit.KullbackLeiblerDivergence, fit.Correlation,
        fit.ConvergenceIterations,
    ];

    // Without a stable rank the reference walks over all ranks, against its own message; the smallest rank is returned here.
    [TestCaseSource(nameof(CaseNumbers))]
    public void SelectRank_SelectsTheRankOfSigProfilerExtractor(int number)
    {
        OracleCase c = Cases[number];
        RankSelectionResult result = Run(c).Result;
        int expected = c.Unstable ? c.Ranks[0].Rank : c.Solution!.Value;

        Assert.Multiple(() =>
        {
            Assert.That(result.SelectedRank, Is.EqualTo(expected));
            Assert.That(result.GetSelectedSolution().Rank, Is.EqualTo(expected));
            if (!c.Unstable)
            {
                // "N/A" and "Most Stab Sigs" stand for no comparison; numbers are printed as {:.2e}.
                Assert.That(PrintedPValues(result), Is.EqualTo(Numbers(c.P!)), "P-value");
            }
        });
    }

    private static IEnumerable<string> PrintedPValues(RankSelectionResult result) => result.PerRank.Select(
        r => double.IsNaN(r.RankSumPValue) ? "" : r.RankSumPValue.ToString("0.00e+00", CultureInfo.InvariantCulture));

    private static IEnumerable<string> Numbers(IEnumerable<string> column) => column.Select(p => char.IsDigit(p[0]) ? p : "");

    private static int OptionIndex(bool exome, bool allowStabilityDrop) => (exome ? 2 : 0) + (allowStabilityDrop ? 1 : 0);

    // stabVsRError with sequence = "exome" (exome=True) and with allow_stability_drop=True on the tables of every case.
    [Test]
    public void SelectRank_ExomeAndStabilityDrop_SelectTheRankOfSigProfilerExtractor(
        [ValueSource(nameof(CaseNumbers))] int number, [Values] bool exome, [Values] bool allowStabilityDrop)
    {
        OracleCase c = Cases[number];
        RankSelectionResult result = Run(c, exome, allowStabilityDrop).Result;

        if (c.Unstable)
        {
            Assert.That(result.SelectedRank, Is.EqualTo(c.Ranks[0].Rank), "no stable rank: the smallest one");
            return;
        }

        JsonElement[] expected = c.Choices[OptionIndex(exome, allowStabilityDrop)];
        Assert.Multiple(() =>
        {
            Assert.That(result.SelectedRank, Is.EqualTo(expected[0].GetInt32()));
            Assert.That(PrintedPValues(result), Is.EqualTo(Numbers(expected[1].Deserialize<string[]>()!)), "P-value");
        });
    }

    // NumPy adds eight and more values in another order than from left to right; in case 10191 this decides the second decimal
    // of avgStability (0.29, not 0.30).
    [Test]
    public void SelectRank_EightSignatures_AverageStabilityIsThatOfNumPy()
    {
        OracleCase c = Cases[10191];
        double average = Run(c).Result.PerRank[0].AverageStability;
        double leftToRight = c.Ranks[0].Stability.Aggregate((sum, x) => sum + x) / c.Ranks[0].Rank;

        Assert.Multiple(() =>
        {
            Assert.That(c.Ranks[0].Rank, Is.EqualTo(8));
            Assert.That(Math.Round(average, 2), Is.EqualTo(c.Ranks[0].Average).And.EqualTo(0.29));
            Assert.That(Math.Round(leftToRight, 2), Is.EqualTo(0.3), "the case tells the two orders apart");
        });
    }

    [Test]
    public void Oracle_CoversTheBranches()
    {
        int Changed(int option) => Cases.Values.Count(c => !c.Unstable && c.Choices[option][0].GetInt32() != c.Solution);
        Assert.Multiple(() =>
        {
            Assert.That(Cases, Has.Count.EqualTo(64));
            Assert.That(Cases.Values.Count(c => c.Kept.Length < c.V[0].Length), Is.EqualTo(25), "samples without mutations");
            Assert.That(Cases.Values.Count(c => c.Ranks[^1].Rank < c.Max), Is.EqualTo(39), "range lowered to the samples");
            Assert.That(Cases.Values.Count(c => c.Ranks[0].Rank < c.Min), Is.EqualTo(19), "both limits lowered");
            Assert.That(Cases.Values.Count(c => c.Normalization.ValueKind == JsonValueKind.Number), Is.EqualTo(18), "manual cutoff");
            Assert.That(Cases.Values.Count(c => c.Unstable), Is.EqualTo(6), "no stable rank");
            Assert.That(Changed(OptionIndex(true, false)), Is.EqualTo(7), "another rank for exomes");
            Assert.That(Changed(OptionIndex(false, true)), Is.EqualTo(2), "another rank when the stability may drop");
        });
    }

    // The two switches of the public method reach the rank choice: this matrix gives another rank with each of them.
    [Test]
    public void SelectRank_ExomeAndStabilityDrop_ArePassedToTheRankChoice()
    {
        double[][] counts =
        [
            [19, 196, 19, 5, 154, 101], [14, 7, 9, 20, 15, 15], [18, 33, 4, 11, 9, 191], [2, 3, 12, 180, 28, 16],
            [6, 124, 17, 2, 80, 13], [13, 154, 3, 5, 15, 10], [2, 5, 15, 5, 3, 125],
        ];
        RankSelectionResult Select(bool exome, bool drop)
            => SelectRank(counts, 1, 4, runs: 4, maxIterations: 60, exome: exome, allowStabilityDrop: drop);
        int Expected(bool exome, bool drop)
        {
            RankSelectionResult result = Select(false, false);
            return ChooseRank(
                result.PerRank.ToList(), result.Solutions.Select(s => s.SampleRelativeL2Errors.ToArray()).ToList(),
                DefaultRankStabilityThreshold, DefaultMinSignatureStability, DefaultCombinedStabilityThreshold, exome, drop);
        }

        Assert.Multiple(() =>
        {
            Assert.That(Select(false, false).SelectedRank, Is.EqualTo(3));
            Assert.That(Select(true, false).SelectedRank, Is.EqualTo(4).And.EqualTo(Expected(true, false)));
            Assert.That(Select(false, true).SelectedRank, Is.EqualTo(2).And.EqualTo(Expected(false, true)));
            Assert.That(Select(true, true).SelectedRank, Is.EqualTo(4).And.EqualTo(Expected(true, true)));
        });
    }

    // Channels × samples; sample 2 has no mutations.
    private static readonly double[][] Counts =
        [[120, 4, 0, 90], [60, 9, 0, 40], [3, 80, 0, 5], [1, 160, 0, 7], [20, 20, 0, 18], [9, 2, 0, 6]];

    private static double[][] Columns(double[][] matrix, params int[] samples)
        => matrix.Select(row => samples.Select(s => row[s]).ToArray()).ToArray();

    private static string Text(RankSelectionResult result) => JsonSerializer.Serialize(
        new { result.SelectedRank, result.PerRank, result.Solutions },
        new JsonSerializerOptions { NumberHandling = System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals });

    // sigpro.py check_input_samples, and startProcess / endProcess = min(requested, number of samples).
    [Test]
    public void SelectRank_SampleWithoutMutations_IsLeftOut()
    {
        RankSelectionResult with = SelectRank(Counts, 1, 6, runs: 4, maxIterations: 200);
        RankSelectionResult without = SelectRank(Columns(Counts, 0, 1, 3), 1, 3, runs: 4, maxIterations: 200);

        Assert.Multiple(() =>
        {
            Assert.That(Text(with), Is.EqualTo(Text(without)));
            Assert.That(with.SampleIndices, Is.EqualTo(new[] { 0, 1, 3 }));
            Assert.That(with.PerRank.Select(r => r.Rank), Is.EqualTo(new[] { 1, 2, 3 }));
            Assert.That(Enumerable.Range(0, 3).Select(j => with.GetSelectedSolution().Exposures.Sum(row => row[j])),
                Is.EqualTo(new double[] { 213, 275, 166 }), "every sample keeps its number of mutations");
            Assert.That(with.Solutions.SelectMany(s => s.SampleFits.Select(fit => fit.TotalMutations)),
                Is.EqualTo(new double[] { 213, 275, 166, 213, 275, 166, 213, 275, 166 }), "one fit per sample that is kept");
        });
    }

    [Test]
    public void SelectRank_MinRankAboveTheSamples_EvaluatesTheNumberOfSamples()
        => Assert.That(SelectRank(Counts, 5, 6, runs: 2, maxIterations: 50).PerRank.Select(r => r.Rank), Is.EqualTo(new[] { 3 }));

    // The reference stops at rank 2 with one replicate, but with one sample it evaluates rank 1 only.
    [Test]
    public void SelectRank_OneReplicate_NeedsAnAnalysisOfRankOneOnly()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SelectRank(Columns(Counts, 0, 2), 1, 6, runs: 1, maxIterations: 50).SelectedRank, Is.EqualTo(1));
            Assert.That(Assert.Throws<ArgumentException>(() => SelectRank(Counts, 1, 6, runs: 1))!.ParamName, Is.EqualTo("runs"));
        });
    }

    [Test]
    public void SelectRank_NoMutationsOrLog2BelowOne_NamesTheMatrix()
    {
        double[][] small = [[0.2, 5], [0.3, 7]];
        Assert.Multiple(() =>
        {
            Assert.That(Assert.Throws<ArgumentException>(() => SelectRank([[0.0, 0], [0, 0]], 1, 1))!.ParamName, Is.EqualTo("countMatrix"));
            Assert.That(Assert.Throws<ArgumentException>(() => SelectRank(small, 1, 1, normalization: NmfMatrixNormalization.Log2))!.ParamName,
                Is.EqualTo("countMatrix"));
            Assert.That(SelectRank(Counts, 1, 1, runs: 2, normalization: NmfMatrixNormalization.Log2).SelectedRank, Is.EqualTo(1));
        });
    }

    // check_matrix_normalization accepts the four names and whole numbers above 0.
    [Test]
    public void SelectRank_Normalization_IsCheckedAsInSigProfilerExtractor()
    {
        void Run(NmfMatrixNormalization normalization, long? cutoff) => SelectRank(
            Counts, 1, 1, runs: 1, maxIterations: 5, normalization: normalization, manualCutoff: cutoff);

        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => Run(NmfMatrixNormalization.GaussianMixture, 1));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => Run(NmfMatrixNormalization.GaussianMixture, 0))!.ParamName, Is.EqualTo("manualCutoff"));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => Run(NmfMatrixNormalization.GaussianMixture, -5))!.ParamName, Is.EqualTo("manualCutoff"));
            Assert.That(Assert.Throws<ArgumentException>(() => Run(NmfMatrixNormalization.Log2, 5000))!.ParamName, Is.EqualTo("manualCutoff"));
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => Run((NmfMatrixNormalization)9, null))!.ParamName, Is.EqualTo("normalization"));
        });
    }

    // "100X" is the cutoff 100 × channels.
    [Test]
    public void SelectRank_ManualCutoff_IsUsedInsteadOfTheMixtureCutoff()
    {
        double[][] large = Counts.Select(row => row.Select(x => x * 10).ToArray()).ToArray();
        RankSelectionResult Run(NmfMatrixNormalization normalization, long? cutoff) => SelectRank(
            large, 2, 2, runs: 3, maxIterations: 100, normalization: normalization, manualCutoff: cutoff);

        string manual = Text(Run(NmfMatrixNormalization.GaussianMixture, 600));
        Assert.Multiple(() =>
        {
            Assert.That(manual, Is.EqualTo(Text(Run(NmfMatrixNormalization.HundredTimesChannels, null))));
            Assert.That(manual, Is.Not.EqualTo(Text(Run(NmfMatrixNormalization.GaussianMixture, null))));
        });
    }

    // MeanReconstructionError is the mean objective of the replicates, not the error of the returned solution: two samples
    // that are the two signatures themselves leave no error, whatever the replicates report.
    [Test]
    public void SelectRank_ReconstructionErrors_AreTwoQuantities()
    {
        double[] objectives = [1.0, 2.0, 6.0];
        RankSelectionResult result = SelectRank(
            [[10, 0], [30, 0], [0, 50]], 2, 2, 3, new StabilityThresholds(0.8, 0.2, 1.0), 1, RandomStream.DotNet, false,
            NmfMatrixNormalization.None, null, (_, _, run, _) => ([[0.25, 0], [0.75, 0], [0, 1]], [[40, 0], [0, 50]], objectives[run], 0));

        Assert.Multiple(() =>
        {
            Assert.That(result.PerRank[0].MeanReconstructionError, Is.EqualTo(3.0).Within(1e-12));
            Assert.That(result.PerRank[0].RelativeFrobeniusError, Is.Zero.Within(1e-12));
            Assert.That(result.Solutions[0].Signatures, Is.EqualTo(new double[][] { [0, 0, 1], [0.25, 0.75, 0] }).Within(1e-12));
            Assert.That(result.Solutions[0].Exposures, Is.EqualTo(new double[][] { [0, 50], [40, 0] }));
        });
    }

    // SigProfilerExtractor subroutines.replicate_diagnostics(V, W, H, n) executed on these matrices. Sample 1 is constant (no
    // correlation), W·H of sample 2 has a zero where the sample has not (divergence 1000 instead of infinity) and sample 3 is
    // not explained at all (neither correlation nor divergence); the means leave out what is undefined.
    [Test]
    public void MeasureReplicate_UndefinedAndInfiniteValues_AsInReplicateDiagnostics()
    {
        double[][] w = [[0.5, 0], [0.3, 0], [0.2, 0.25], [0, 0.75]];
        double[][] h = [[40, 3, 12, 0], [8, 1, 0, 0]];
        double[][] v = [[21, 1e-4, 6, 2], [10, 1e-4, 5, 3], [12, 1e-4, 1, 1e-4], [7, 1e-4, 2, 1]];

        Assert.Multiple(() =>
        {
            Assert.That(Measures(MeasureReplicate(w, h, v, 7)),
                Is.EqualTo(new[] { 5.2, 250036.571, 2.9505, 260536.5795, 333.34868666666665, 0.8825, 7 }).Within(1e-9));
            Assert.That(Measures(MeasureReplicate(w, Columns(h, 1, 3), Columns(v, 1, 3), 0)),
                Is.EqualTo(new[] { 5.0, 500049.999, 2.913, 521050.0045, 0.03752, double.NaN, 0 }).Within(1e-9));
        });
    }

    // calculate_similarities and stabVsRError executed on the matrices of the test above; the last sample alone leaves nothing to
    // correlate. Without samples every value is undefined.
    [Test]
    public void SummarizeSampleFits_UndefinedAndInfiniteValues_AsInStabVsRError()
    {
        double[][] fitted = [[20, 1.5, 6, 0], [12, 0.9, 3.6, 0], [10, 0.85, 2.4, 0], [6, 0.75, 0, 0]];
        double[][] v = [[21, 1e-4, 6, 2], [10, 1e-4, 5, 3], [12, 1e-4, 1, 1e-4], [7, 1e-4, 2, 1]];
        const double Undefined = double.NaN;
        SampleFit[] fits = Enumerable.Range(0, 4)
            .Select(s => MeasureSample(v.Select(row => row[s]).ToArray(), fitted.Select(row => row[s]).ToArray())).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(fits.Select(Measures), Is.EqualTo(new double[][]
            {
                [50, 0.994, 6, 12, 3.162, 11.671, 0.00854, 0.958],
                [4e-4, 0.959, 4, 1e6, 2.084, 1042000, 0.03752, Undefined],
                [14, 0.938, 4.8, 34.286, 2.814, 34.638, 1000, 0.807],
                [6.0001, 0, 6, 99.998, 3.742, 100.009, Undefined, Undefined],
            }).Within(1e-9));
            Assert.That(Measures(Summarize(fits)), Is.EqualTo(new[]
                { 67.14, 1e6, 67.32, 1042000, 333.3487, 1000, 0.277, 1, 0.883, 0.807 }).Within(1e-9));
            Assert.That(Measures(Summarize([fits[3]])), Is.EqualTo(new[]
                { 100, 100, 100.01, 100.01, Undefined, Undefined, 1, 1, Undefined, Undefined }).Within(1e-9));
            Assert.That(Measures(Summarize([])), Is.All.NaN);
            Assert.That(Measures(new RankStability(2, 1, 1, 1, 0).SampleFits), Is.All.NaN);
        });
    }

    // A refitted exposure, and so a channel of the reconstruction, can be negative: scipy.special.rel_entr is infinite there,
    // also in a channel without mutations. calculate_similarities executed on these pairs.
    [Test]
    public void MeasureSample_NegativeReconstruction_AsInCalculateSimilarities()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Measures(MeasureSample([3, 5, 2], [4, 7, -1])),
                Is.EqualTo(new[] { 10, 0.899, 6, 60, 3.742, 60.703, 1000, 0.945 }).Within(1e-9));
            Assert.That(Measures(MeasureSample([3, 5, 0], [4, 7, -1])),
                Is.EqualTo(new[] { 8, 0.992, 4, 50, 2.449, 42, 1000, 1 }).Within(1e-9));
        });
    }

    // stabVsRError executed on a table with these columns. The order of NumPy's additions decides the third decimal of both means:
    // from left to right they are 0.640 and 0.497.
    [Test]
    public void SummarizeSampleFits_EightSamples_MeansAreThoseOfPandas()
    {
        double[] cosine = [0.575, 0.063, 0.486, 0.409, 0.154, 0.178, 0.505, 0.506];
        double[] correlation = [0.649, 0.962, 0.251, 0.291, 0.118, 0.293, 0.515, 0.893];
        double[] divergence = [0.55834, 0.57428, 0.89081, 0.84742, 0.46485, 0.55693, 0.30984, 0.53716];
        double[] l1 = [48.033, 30.166, 35.416, 23.154, 0.368, 6.203, 49.255, 40.972];
        double[] l2 = [47.721, 35.569, 37.756, 29.496, 23.52, 17.542, 22.401, 15.961];
        SampleFit[] fits = Enumerable.Range(0, 8)
            .Select(s => new SampleFit(1, cosine[s], 1, l1[s], 1, l2[s], divergence[s], correlation[s])).ToArray();

        Assert.That(Measures(Summarize(fits)),
            Is.EqualTo(new[] { 32.79, 49.26, 26.51, 47.72, 0.5925, 0.8908, 0.641, 0.937, 0.496, 0.118 }).Within(1e-12));
    }

    // scipy.stats.sem(one value, ddof=1) is NaN.
    [Test]
    public void SelectRank_OneReplicate_HasNoStandardErrors()
    {
        RankSolution solution = SelectRank(Columns(Counts, 0, 1), 1, 1, runs: 1, maxIterations: 50).Solutions[0];
        Assert.Multiple(() =>
        {
            Assert.That(solution.SignatureStandardErrors[0], Has.Count.EqualTo(6).And.All.NaN);
            Assert.That(solution.ExposureStandardErrors[0], Has.Count.EqualTo(2).And.All.NaN);
            Assert.That(solution.Replicates, Has.Count.EqualTo(1));
        });
    }

    // nmf_cpu.NMF.conv is 0 unless the loss test ended the factorisation.
    [Test]
    public void SelectRank_ConvergenceIterations_AreZeroWhenTheLimitEndsTheReplicate()
    {
        int[] Iterations(int limit) => SelectRank(Counts, 2, 2, runs: 5, maxIterations: limit, tolerance: 1e-4)
            .Solutions[0].Replicates.Select(fit => fit.ConvergenceIterations).ToArray();

        int[] free = Iterations(10_000);
        int slowest = free.Max();
        Assert.Multiple(() =>
        {
            Assert.That(free, Is.All.GreaterThan(1), "every replicate meets the tolerance");
            Assert.That(free.Distinct().Count(), Is.GreaterThan(1), "at different iterations");
            Assert.That(Iterations(slowest), Is.EqualTo(free), "the limit is not reached before the tolerance");
            Assert.That(Iterations(slowest - 1), Is.EqualTo(free.Select(n => n == slowest ? 0 : n)), "one iteration less");
        });
    }

    // fit_signatures_pool(np.full((10, 1), 0.6), np.eye(10), 0): ten times 0.6 round to 1, the first takes up 6 - 10.
    [Test]
    public void RefitSamples_FewMutationsOnManySignatures_LargestExposureTakesTheDifference_AsInTheReference()
    {
        double[][] identity = Enumerable.Range(0, 10).Select(i => Enumerable.Range(0, 10).Select(j => i == j ? 1.0 : 0.0).ToArray()).ToArray();
        double[][] exposures = RefitSamples(identity, Enumerable.Repeat(new[] { 0.6 }, 10).ToArray());
        Assert.That(exposures.Select(row => row[0]), Is.EqualTo(new double[] { -3, 1, 1, 1, 1, 1, 1, 1, 1, 1 }));
    }

    [Test]
    public void GetSelectedSolution_ResultWithoutSolutions_Throws()
        => Assert.Throws<InvalidOperationException>(() => new RankSelectionResult(2, []).GetSelectedSolution());

    [Test]
    public void ExtractSignatures_ToleranceNotANumber_Throws()
    {
        double[][] counts = Columns(Counts, 0, 1, 3);
        Assert.That(Assert.Throws<ArgumentException>(() => ExtractSignatures(counts, 2, tolerance: double.NaN))!.ParamName, Is.EqualTo("tolerance"));
    }

    // The iteration limit used to be the capacity of the objective history: 16 GB for int.MaxValue.
    [Test]
    public void ExtractSignatures_LargestIterationLimit_DoesNotReserveMemory()
    {
        double[][] counts = Columns(Counts, 0, 1, 3);
        SignatureExtractionResult unlimited = ExtractSignatures(counts, 2, maxIterations: int.MaxValue, tolerance: 1e-3);
        Assert.That(unlimited.ObjectiveHistory, Is.EqualTo(ExtractSignatures(counts, 2, maxIterations: 1000, tolerance: 1e-3).ObjectiveHistory));
    }
}
