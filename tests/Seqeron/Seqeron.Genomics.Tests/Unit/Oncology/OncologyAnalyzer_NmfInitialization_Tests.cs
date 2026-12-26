using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-002: start values of the NMF, against <c>NMF._initialise_wh</c> and <c>Nndsvd.initialize</c> of SigProfilerExtractor
/// 1.6.1 (TestData/Oncology/sigprofiler_nndsvd_oracle.py), and the options of <c>ExtractSignatures</c> and <c>SelectRank</c>.
/// </summary>
[TestFixture]
public class OncologyAnalyzer_NmfInitialization_Tests
{
    private sealed record OracleCase(int Case, bool Floor, double[][] V, int Rank, Dictionary<string, double[][][]> Starts);

    private static readonly OracleCase[] Cases = Load();

    private static readonly NmfInitialization[] SvdStarts =
        [NmfInitialization.Nndsvd, NmfInitialization.NndsvdAverage, NmfInitialization.NndsvdRandom, NmfInitialization.NndsvdMinimum];

    // Three samples of two signatures with zeros of their own.
    private static readonly double[][] Counts =
    [
        [120.0, 10.0, 44.0], [60.0, 5.0, 22.0], [20.0, 0.0, 6.0], [0.0, 90.0, 30.0], [0.0, 30.0, 10.0], [8.0, 45.0, 18.0],
    ];

    private static OracleCase[] Load()
    {
        using Stream raw = typeof(OncologyAnalyzer_NmfInitialization_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Oncology.sigprofiler_nndsvd_oracle.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var options = new JsonSerializerOptions { PropertyNameCaseInsensitive = true };
        return reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(line => JsonSerializer.Deserialize<OracleCase>(line, options)!).ToArray();
    }

    private static IEnumerable<TestCaseData> OracleStarts()
        => from c in Cases
           from method in new[]
           {
               ("nndsvd", NmfInitialization.Nndsvd), ("nndsvda", NmfInitialization.NndsvdAverage),
               ("nndsvdar", NmfInitialization.NndsvdRandom), ("nndsvd_min", NmfInitialization.NndsvdMinimum),
           }
           select new TestCaseData(c.Case, method.Item2, method.Item1).SetArgDisplayNames($"{c.Case}", method.Item1);

    [TestCaseSource(nameof(OracleStarts))]
    public void NndsvdFactors_AreThoseOfSigProfilerExtractor(int number, NmfInitialization initialization, string method)
    {
        OracleCase c = Cases.Single(x => x.Case == number);
        NumPyRandom generator = NumPyRandom.Create(RandomStream.NumPyPcg64Dxsm, new NumPySeedSequence(number));

        (double[][] w, double[][] h) = NndsvdFactors(c.V, c.Rank, initialization, generator.NextDouble);

        double tolerance = 1e-12 * c.V.Max(row => row.Max());
        Assert.Multiple(() =>
        {
            Assert.That(w, Is.EqualTo(c.Starts[method][0]).Within(tolerance), "W");
            Assert.That(h, Is.EqualTo(c.Starts[method][1]).Within(tolerance), "H");
        });
    }

    [Test]
    public void NndsvdFactors_ChannelWithoutMutations_KeepsTheFirstComponent()
    {
        // 0 comes out of an SVD as +-1e-17. If its sign is not that of the other values, the reference does not turn the first
        // vector around, takes the positive part, and starts with nothing but this noise.
        double[][] v = [[5.0, 1.0, 2.0], [0.0, 0.0, 0.0], [3.0, 4.0, 1.0], [2.0, 2.0, 6.0]];

        (double[][] w, double[][] h) = NndsvdFactors(v, 2, NmfInitialization.Nndsvd, () => 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(new[] { w[0][0], w[2][0], w[3][0] }, Is.All.GreaterThan(1.0));
            Assert.That(w[1], Is.All.Zero);
            Assert.That(h[0], Is.All.GreaterThan(1.0));
            Assert.That(w[0][0] * h[0][0], Is.EqualTo(4.0).Within(1.5), "leading part of the matrix");
        });
    }

    [Test]
    public void ExtractSignatures_SvdStart_DoesNotDependOnTheSeedUnlessItDrawsNumbers()
    {
        SignatureExtractionResult Run(NmfInitialization start, int seed)
            => ExtractSignatures(Counts, 2, NmfObjective.KullbackLeibler, 50, 1e-12, seed, start);

        Assert.Multiple(() =>
        {
            foreach (NmfInitialization start in new[] { NmfInitialization.Nndsvd, NmfInitialization.NndsvdAverage })
            {
                Assert.That(Run(start, 1).ObjectiveHistory, Is.EqualTo(Run(start, 2).ObjectiveHistory), $"{start}");
            }

            foreach (NmfInitialization start in new[] { NmfInitialization.Random, NmfInitialization.NndsvdRandom })
            {
                Assert.That(Run(start, 1).ObjectiveHistory, Is.Not.EqualTo(Run(start, 2).ObjectiveHistory), $"{start}");
            }

            Assert.That(
                ExtractSignatures(Counts, 2, NmfObjective.KullbackLeibler, 50, 1e-12, 1).ObjectiveHistory,
                Is.EqualTo(Run(NmfInitialization.Random, 1).ObjectiveHistory), "default");
        });
    }

    [Test]
    public void ExtractSignatures_SvdStart_ReachesTheOptimum([Values] NmfInitialization start)
    {
        double best = ExtractSignatures(Counts, 2, NmfObjective.KullbackLeibler, 20000, 1e-12, 7).FinalResidual;

        SignatureExtractionResult result = ExtractSignatures(Counts, 2, NmfObjective.KullbackLeibler, 20000, 1e-12, 7, start);

        Assert.Multiple(() =>
        {
            Assert.That(result.FinalResidual, Is.EqualTo(best).Within(1e-3));
            Assert.That(result.ObjectiveHistory, Is.Ordered.Descending.Using<double>((a, b) => a < b - 1e-9 ? -1 : a > b + 1e-9 ? 1 : 0));
            Assert.That(result.Signatures.Select(s => s.Sum()), Is.All.EqualTo(1.0).Within(1e-9));
        });
    }

    [Test]
    public void ExtractSignatures_ZerosOfTheSvdStart_AreAwaitedByTheTolerance([Values(1e-6, 1e-10)] double tolerance)
    {
        // The objective settles near 1.55 after about 20 iterations, while values that started at 0 are still too small to matter.
        SignatureExtractionResult result = ExtractSignatures(
            Counts, 2, NmfObjective.KullbackLeibler, 20000, tolerance, 7, NmfInitialization.Nndsvd);

        Assert.Multiple(() =>
        {
            Assert.That(result.FinalResidual, Is.LessThan(0.05));
            Assert.That(result.Iterations, Is.LessThan(20000), "ended by the tolerance");
        });
    }

    [Test]
    public void ExtractSignatures_ZerosOfTheSvdStart_CanGrow()
    {
        // The second singular vectors have both signs, so that W and H start with zeros. Left at 0 they would stay there, and the
        // rank-2 matrix [[1,2],[2,1]] could not be reached from the start [[a,b],[a,0]].
        double[][] v = [[10.0, 20.0], [20.0, 10.0]];
        (double[][] w, double[][] h) = NndsvdFactors(v, 2, NmfInitialization.Nndsvd, () => 0.5);

        SignatureExtractionResult result = ExtractSignatures(v, 2, NmfObjective.Frobenius, 20000, 1e-14, 1, NmfInitialization.Nndsvd);

        Assert.Multiple(() =>
        {
            Assert.That(w.Concat(h).SelectMany(row => row).Count(x => x == 0.0), Is.EqualTo(2));
            Assert.That(result.FinalResidual, Is.LessThan(1e-6));
        });
    }

    [Test]
    public void SelectRank_StartWithoutRandomNumbers_GivesIdenticalReplicatesWithoutResampling()
    {
        RankSelectionResult Run(NmfInitialization start) => SelectRank(
            Counts, 1, 2, runs: 3, maxIterations: 40, resample: false, normalization: NmfMatrixNormalization.None, initialization: start);

        Assert.Multiple(() =>
        {
            foreach (NmfInitialization start in new[] { NmfInitialization.Nndsvd, NmfInitialization.NndsvdAverage })
            {
                RankSelectionResult result = Run(start);
                Assert.That(result.PerRank.Select(r => r.MinimumStability), Is.All.EqualTo(1.0).Within(1e-12), $"{start}");
                Assert.That(result.Solutions[1].SignatureStandardErrors.SelectMany(s => s), Is.All.LessThan(1e-12), $"{start}");
            }

            Assert.That(Run(NmfInitialization.Random).Solutions[1].SignatureStandardErrors.SelectMany(s => s).Max(), Is.GreaterThan(1e-6));
        });
    }

    [Test]
    public void SelectRank_ConstantSignature_HasNoCorrelationAndCountsAsUnrelated()
    {
        // Rank 2: a constant signature and a peak, the same in both replicates. Correlation distance of a constant signature: 1 to
        // every signature, also to its own copy, so its silhouette is 0; the reference stops with NaN.
        double[][] v = [[4.0, 1.0], [4.0, 1.0], [4.0, 7.0]];

        RankSelectionResult Run(SignatureDistance distance) => SelectRank(
            v, 2, 2, 2, new StabilityThresholds(0.8, 0.2, 1.0), 1, RandomStream.NumPyPcg64Dxsm, false, NmfMatrixNormalization.None, null,
            (_, _, _, _) => ([[1.0, 0.0], [1.0, 0.0], [1.0, 9.0]], [[4.0, 1.0], [0.0, 6.0 / 9.0]], 0.0, 0), distance);

        Assert.Multiple(() =>
        {
            Assert.That(Run(SignatureDistance.Cosine).PerRank[0].MinimumStability, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(
                Run(SignatureDistance.Correlation).Solutions[0].SignatureStabilities, Is.EquivalentTo(new[] { 0.0, 1.0 }), "constant signature and peak");
        });
    }

    [Test]
    public void Options_Undefined_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => ExtractSignatures(
                Counts, 2, NmfObjective.KullbackLeibler, 5, 1e-6, 1, (NmfInitialization)5));
            Assert.Throws<ArgumentOutOfRangeException>(() => SelectRank(Counts, 1, 2, initialization: (NmfInitialization)(-1)));
            Assert.Throws<ArgumentOutOfRangeException>(() => SelectRank(Counts, 1, 2, clusteringDistance: (SignatureDistance)2));
        });
        Assert.That(SvdStarts.Append(NmfInitialization.Random), Is.EquivalentTo(Enum.GetValues<NmfInitialization>()));
    }
}
