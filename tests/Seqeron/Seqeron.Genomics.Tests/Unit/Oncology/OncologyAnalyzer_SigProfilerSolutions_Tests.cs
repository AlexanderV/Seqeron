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

    private sealed record OracleCase(
        int Case, double[][] V, int Min, int Max, int Runs, int Seed, bool Resample, JsonElement Normalization,
        double[] Thresholds, int[] Kept, double[][][][] W, OracleRank[] Ranks, double[][] Replicate, int? Solution,
        string[]? P, bool Unstable);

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

    private static (RankSelectionResult Result, double[][] LastReplicate) Run(OracleCase c)
    {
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
            c.V, c.Min, c.Max, c.Runs, new StabilityThresholds(c.Thresholds[0], c.Thresholds[1], c.Thresholds[2]), c.Seed,
            RandomStream.NumPyPcg64Dxsm, c.Resample, method, cutoff,
            (replicate, rank, run, _) =>
            {
                last = replicate;
                double[][] signatures = c.W[rank - c.Ranks[0].Rank][run];
                double[][] w = replicate.Select((_, channel) => signatures.Select(s => s[channel]).ToArray()).ToArray();
                return (w, signatures.Select(_ => new double[replicate[0].Length]).ToArray(), 0.0);
            });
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
            Assert.That(replicate, Is.EqualTo(c.Replicate).Within(1e-12).Percent, "matrix given to the NMF");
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
                Assert.That(
                    result.PerRank.Select(r => double.IsNaN(r.RankSumPValue) ? "" : r.RankSumPValue.ToString("0.00e+00", CultureInfo.InvariantCulture)),
                    Is.EqualTo(c.P!.Select(p => char.IsDigit(p[0]) ? p : "")), "P-value");
            }
        });
    }

    [Test]
    public void Oracle_CoversTheBranches()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Cases, Has.Count.EqualTo(48));
            Assert.That(Cases.Values.Count(c => c.Kept.Length < c.V[0].Length), Is.EqualTo(16), "samples without mutations");
            Assert.That(Cases.Values.Count(c => c.Ranks[^1].Rank < c.Max), Is.EqualTo(31), "range lowered to the samples");
            Assert.That(Cases.Values.Count(c => c.Ranks[0].Rank < c.Min), Is.EqualTo(19), "both limits lowered");
            Assert.That(Cases.Values.Count(c => c.Normalization.ValueKind == JsonValueKind.Number), Is.EqualTo(12), "manual cutoff");
            Assert.That(Cases.Values.Count(c => c.Unstable), Is.EqualTo(5), "no stable rank");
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
            NmfMatrixNormalization.None, null, (_, _, run, _) => ([[0.25, 0], [0.75, 0], [0, 1]], [[40, 0], [0, 50]], objectives[run]));

        Assert.Multiple(() =>
        {
            Assert.That(result.PerRank[0].MeanReconstructionError, Is.EqualTo(3.0).Within(1e-12));
            Assert.That(result.PerRank[0].RelativeFrobeniusError, Is.Zero.Within(1e-12));
            Assert.That(result.Solutions[0].Signatures, Is.EqualTo(new double[][] { [0, 0, 1], [0.25, 0.75, 0] }).Within(1e-12));
            Assert.That(result.Solutions[0].Exposures, Is.EqualTo(new double[][] { [0, 50], [40, 0] }));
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
