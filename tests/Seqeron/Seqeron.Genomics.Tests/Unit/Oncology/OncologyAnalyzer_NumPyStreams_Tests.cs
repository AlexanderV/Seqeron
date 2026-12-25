using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-002 / ONCO-SIG-003 with NumPy random streams. Expected values come from the reference functions themselves
/// under NumPy 2.5.3: SigProfilerExtractor 1.6.1 <c>subroutines.py</c> and MSA <c>bin/run_NNLS.py</c>.
/// </summary>
[TestFixture]
public class OncologyAnalyzer_NumPyStreams_Tests
{
    private static readonly int[] Catalog = [0, 3, 120, 1, 40, 0, 836, 17];

    private static readonly double[][] Signatures =
    [
        [0.01, 0.01, 0.8, 0.01, 0.1, 0.01, 0.05, 0.01],
        [0.02, 0.03, 0.02, 0.05, 0.06, 0.1, 0.6, 0.12],
    ];

    private static readonly double[][] Counts = [[120.0, 0.0, 9000.0], [3.0, 14.0, 2500.0], [44.0, 0.0, 31000.0], [0.0, 7.0, 12.0], [260.0, 1.0, 4000.0]];

    // main() with --seed 7: iteration i seeds np.random from SeedSequence([7, i]), then bootstrap_mutation_table.
    [Test]
    public void ResampleCatalogs_RandomState_EqualsMsaSeededRun()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ResampleCatalogs(Catalog, 3, 7, BootstrapResampling.Binomial, RandomStream.NumPyRandomState),
                Is.EqualTo(new double[][] { [0.0, 2.0, 136.0, 0.0, 40.0, 0.0, 862.0, 24.0], [0.0, 2.0, 133.0, 1.0, 33.0, 0.0, 836.0, 22.0], [0.0, 2.0, 126.0, 0.0, 35.0, 0.0, 849.0, 18.0] }));
            Assert.That(ResampleCatalogs(Catalog, 3, 7, BootstrapResampling.Multinomial, RandomStream.NumPyRandomState),
                Is.EqualTo(new double[][] { [0.0, 2.0, 136.0, 0.0, 39.0, 0.0, 817.0, 23.0], [0.0, 2.0, 133.0, 1.0, 32.0, 0.0, 830.0, 19.0], [0.0, 2.0, 126.0, 0.0, 34.0, 0.0, 841.0, 14.0] }));
        });
    }

    // rng = np.random.default_rng(7), called once per replicate.
    [Test]
    public void ResampleCatalogs_DefaultRng_EqualsNumPy()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ResampleCatalogs(Catalog, 2, 7, BootstrapResampling.Poisson, RandomStream.NumPyPcg64),
                Is.EqualTo(new double[][] { [0.0, 4.0, 134.0, 2.0, 36.0, 0.0, 814.0, 17.0], [0.0, 5.0, 124.0, 0.0, 40.0, 0.0, 885.0, 17.0] }));
            Assert.That(ResampleCatalogs(Catalog, 2, 7, BootstrapResampling.Multinomial, RandomStream.NumPyPcg64),
                Is.EqualTo(new double[][] { [0.0, 3.0, 122.0, 2.0, 31.0, 0.0, 839.0, 20.0], [0.0, 3.0, 125.0, 0.0, 47.0, 0.0, 815.0, 27.0] }));
        });
    }

    // The three MSA resamples above, each fitted with scipy.optimize.nnls.
    [Test]
    public void BootstrapExposures_RandomState_SummarisesMsaReplicates()
    {
        IReadOnlyList<ExposureConfidenceInterval> intervals = BootstrapExposures(
            Catalog, Signatures, 3, 0.95, 7, BootstrapResampling.Binomial, RandomStream.NumPyRandomState);

        Assert.Multiple(() =>
        {
            Assert.That(intervals.Select(i => i.Mean), Is.EqualTo(new double[] { 122.2492760202381, 1300.5656296881255 }).Within(1e-9));
            Assert.That(intervals.Select(i => i.Lower), Is.EqualTo(new double[] { 115.59128609881407, 1281.2945320066153 }).Within(1e-9));
            Assert.That(intervals.Select(i => i.Upper), Is.EqualTo(new double[] { 127.2823879880294, 1320.2649392103583 }).Within(1e-9));
        });
    }

    // Root seed 77, ranks 2-4, replicate 2: BootstrapCancerGenomes and prepare_replicate("100X").
    [Test]
    public void RankSelectionReplicate_Pcg64Dxsm_EqualsSigProfiler()
    {
        var streams = new NmfRandomStreams(77, RandomStream.NumPyPcg64Dxsm, 2, 4);
        double[][] counts = PrepareReplicate(Counts, streams.Noise(2), NmfMatrixNormalization.None, double.PositiveInfinity, 5, 3).Matrix;
        double[][] normalised = PrepareReplicate(Counts, streams.Noise(2), NmfMatrixNormalization.HundredTimesChannels, 500.0, 5, 3).Matrix;
        double[][] expected = [[116.0, 0.0001, 95.13673890608875], [6.0, 15.0, 27.326281389748882], [42.0, 0.0001, 333.8600791193671], [0.0001, 6.0, 0.13974888200894395], [263.0, 1.0, 43.53715170278638]];

        Assert.Multiple(() =>
        {
            Assert.That(counts, Is.EqualTo(new double[][] { [116.0, 0.0001, 8850.0], [6.0, 15.0, 2542.0], [42.0, 0.0001, 31057.0], [0.0001, 6.0, 13.0], [263.0, 1.0, 4050.0] }));
            for (int c = 0; c < expected.Length; c++)
            {
                Assert.That(normalised[c], Is.EqualTo(expected[c]).Within(1e-12).Percent);
            }
        });
    }

    // rng.random((channels, k)) then rng.random((k, samples)) of nmf_cpu "random"; cluster_converge_innerloop centroids.
    [Test]
    public void RankSelectionStarts_Pcg64Dxsm_EqualSigProfiler()
    {
        var streams = new NmfRandomStreams(77, RandomStream.NumPyPcg64Dxsm, 2, 4);
        Func<double> uniform = streams.Factors(3, 2);
        double[] w = [0.5398839284304958, 0.6306068423092973, 0.19095591154541203, 0.17809979662638276, 0.5693513253927023, 0.007864639207696422, 0.6825925767020836, 0.6498566687399122, 0.40359205142545895, 0.2246086177539912, 0.08124131753161634, 0.6513160976969861, 0.825533467729657, 0.720463476514536, 0.6126599481229035];
        double[] h = [0.2687555452526682, 0.014534446784851385, 0.4374688116039517, 0.1306844674312635, 0.3456521860990318, 0.6564301602152435, 0.39847139883254745, 0.9015052312376428, 0.5772339420629945];
        double[][] centroids = [[0.29338501146334506, 0.4104784394941573, 0.8914863568261191, 0.5618689206171861, 0.9073622890338494], [0.9511621276641894, 0.8532144898056692, 0.4114891797455331, 0.32351249429793094, 0.2160124187546032], [0.6355911206250764, 0.18378801520516885, 0.4643386688268557, 0.7477560750756586, 0.19239858775930796]];

        Assert.Multiple(() =>
        {
            Assert.That(w.Concat(h).Select(_ => uniform()), Is.EqualTo(w.Concat(h)));
            Assert.That(streams.Centroids(3, 5, 2), Is.EqualTo(centroids));
        });
    }

    [Test]
    public void SelectRank_NumPyStream_IsDeterministicAndDiffersFromDefault()
    {
        RankSelectionResult Run(RandomStream stream)
            => SelectRank(Counts, 2, 3, runs: 3, maxIterations: 50, seed: 77, stream: stream);

        RankSelectionResult first = Run(RandomStream.NumPyPcg64Dxsm);
        Assert.Multiple(() =>
        {
            Assert.That(Run(RandomStream.NumPyPcg64Dxsm).PerRank, Is.EqualTo(first.PerRank));
            Assert.That(Run(RandomStream.DotNet).PerRank, Is.Not.EqualTo(first.PerRank));
        });
    }

    [Test]
    public void InvalidStreamOrSeed_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => ResampleCatalogs(Catalog, 2, -1, stream: RandomStream.NumPyRandomState));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResampleCatalogs(Catalog, 2, -1, stream: RandomStream.NumPyPcg64));
            Assert.Throws<ArgumentOutOfRangeException>(() => ResampleCatalogs(Catalog, stream: (RandomStream)9));
            Assert.DoesNotThrow(() => ResampleCatalogs(Catalog, 2, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => BootstrapExposures(Catalog, Signatures, stream: (RandomStream)9));
            Assert.Throws<ArgumentOutOfRangeException>(() => SelectRank(Counts, 1, 2, seed: -1, stream: RandomStream.NumPyPcg64Dxsm));
            Assert.Throws<ArgumentOutOfRangeException>(() => SelectRank(Counts, 1, 2, stream: (RandomStream)9));
        });
    }
}
