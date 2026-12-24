// EPIGEN-CHROM-001 (audit R2-A3.6) — the numeric engines behind `macs3 hmmratac`: scikit-learn 1.10 KMeans (k-means++, Lloyd), hmmlearn 0.3.3
// GaussianHMM(full) / PoissonHMM (Baum-Welch, 10 iterations, tol 1e-2) and CPython's random.shuffle. Every expected value was produced by the
// packages named, on the data below, with RandomState(MT19937(SeedSequence(seed))) as the random state.

namespace Seqeron.Genomics.Tests.Unit.Core;

using PythonRandom = Seqeron.Genomics.Infrastructure.PythonRandom;

[TestFixture]
public class BaumWelchHmm_Tests
{
    private static readonly double[][] X =
    [
        [1.4210651060447612, 0.0001],
        [1.3315842742865183, 0.1227772632377564],
        [6.448890682607923, 1.610296001442663],
        [7.089391436964918, 1.2996345119656394],
        [2.2345285660374627, 8.202870271297094],
        [3.65411078658651, 10.182434846319932],
        [3.502617337450113, 8.808983086551482],
        [6.628321016260151, 2.8509346292927438],
        [1.801841762822853, 0.6639199935006443],
        [1.3480700861108583, 1.0708446009195849],
        [1.0878064948689588, 1.1035227501033464],
        [1.778159356486857, 0.6561154707178202],
        [5.783775330788883, 1.2156519177472471],
        [6.640189441798762, 2.5911512027400416],
        [4.11645110003742, 8.766865095634433],
        [2.621713099186433, 9.506366227076981],
        [3.9855879140972497, 8.565253880887958],
        [6.870148635920693, 3.158896569790252],
        [0.17515465318222956, 1.4303364720684835],
        [1.0993896920164297, 1.3931604192407927],
        [0.8774685780819129, 0.6950033642107376],
        [1.4811712149406682, 0.6877094233530847],
        [5.495353791736218, 2.4881076832007496],
        [7.263506121683084, 2.35145677617082],
        [1.843078592595912, 9.17469570120816],
        [3.839092424782116, 9.738306904518174],
        [2.0140274947123413, 8.637876312089597],
        [7.457009542046575, 2.1897017182646317],
        [0.9411214108060848, 0.9466739413617656],
        [0.8463003505361397, 1.7139044119193738],
        [1.9402701738396286, 1.1269800877464269],
        [1.2967494867839935, 1.2258756622080473],
        [5.352904101869703, 2.121396638339483],
        [5.2131154352289135, 1.5257158403281035],
        [3.6656730988911113, 8.834951795283851],
        [3.0355406398569995, 9.023051981568196],
        [2.217427114296216, 8.379900119990323],
        [5.102559905233953, 2.1368650813735313],
        [0.34224565600450796, 0.3828491397551317],
        [0.0001, 0.5050113653289823],
        [0.7461701580338717, 1.1264207921762535],
        [1.0369814343964132, 0.9795343935598472],
        [4.845906225806942, 0.3304487763473851],
        [8.294504486851654, 2.8483569677541545],
        [2.657807146060768, 8.893088124821052],
        [2.9089703889967855, 8.760568109865586],
        [0.8993692218103604, 8.031686591324286],
        [6.173967096910549, 1.8005773709820652],
        [1.2252466094639682, 1.2511751914792906],
        [1.7772079435765407, 2.070237695081003],
        [0.0001, 0.0001],
        [1.5965253334341392, 0.17341367863749035],
        [5.6313046244686245, 0.3788075315994883],
        [5.844531487908164, 2.2571489723189364],
        [2.5907147940336865, 9.689436514068422],
        [1.6419154540817542, 9.569623509555807],
        [3.0602979187224233, 7.408697592116256],
        [6.455611240347775, 1.9116732674945665],
        [0.6182156122424991, 0.9788552483680402],
        [1.6975505986318637, 1.8509271734097346]
    ];

    private static readonly int[] Lengths = [20, 25, 15];

    private static NumPyRandom Rs(uint seed) => NumPyRandom.RandomState(new NumPySeedSequence(seed));

    private static double[][] Floor(double[][] x) => x.Select(r => r.Select(Math.Floor).ToArray()).ToArray();

    [Test]
    public void KMeans_MatchesScikitLearn()
    {
        KMeansResult r = KMeansClustering.Fit(X, 3, Rs(3), starts: 10);
        Assert.Multiple(() =>
        {
            Assert.That(r.Centers[0], Is.EqualTo(new[] { 6.255055033579638, 1.9481567476195836 }).Within(1e-12));
            Assert.That(r.Centers[1], Is.EqualTo(new[] { 2.80494017179087, 8.898592036898753 }).Within(1e-12));
            Assert.That(r.Centers[2], Is.EqualTo(new[] { 1.1027706661079875, 0.9231436890993185 }).Within(1e-12));
            Assert.That(r.Inertia, Is.EqualTo(61.30957907746651).Within(1e-9));
            Assert.That(r.Iterations, Is.EqualTo(2));
            Assert.That(r.Labels.Take(10), Is.EqualTo(new[] { 2, 2, 0, 0, 1, 1, 1, 0, 2, 2 }));
            Assert.That(r.Labels.Skip(50), Is.EqualTo(new[] { 2, 2, 0, 0, 1, 1, 1, 0, 2, 2 }));
        });
    }

    [Test]
    public void GaussianHmm_Fit_MatchesHmmlearn()
    {
        GaussianHmm m = GaussianHmm.Fit(X, Lengths, Rs(5));
        Assert.Multiple(() =>
        {
            Assert.That(m.Converged, Is.True);
            Assert.That(m.StartProbability, Is.EqualTo(new[] { 0.12683241831293682, 0.2065009150203962, 0.6666666666666671 }).Within(1e-10));
            Assert.That(m.TransitionMatrix[0], Is.EqualTo(new[] { 0.10437080345530961, 0.8305937400406338, 0.06503545650405661 }).Within(1e-10));
            Assert.That(m.TransitionMatrix[1], Is.EqualTo(new[] { 0.03817040229094899, 0.4346960562422388, 0.5271335414668122 }).Within(1e-10));
            Assert.That(m.TransitionMatrix[2], Is.EqualTo(new[] { 0.14861524276911203, 0.0013847572308883546, 0.8499999999999996 }).Within(1e-10));
            Assert.That(m.Means[0], Is.EqualTo(new[] { 2.847568203023699, 8.94142264477152 }).Within(1e-9));
            Assert.That(m.Means[1], Is.EqualTo(new[] { 2.7751930187291043, 8.868703519618641 }).Within(1e-9));
            Assert.That(m.Means[2], Is.EqualTo(new[] { 3.3108925378815517, 1.3624349998937175 }).Within(1e-9));
            Assert.That(m.Covariances[0].SelectMany(r => r), Is.EqualTo(new[] { 0.6034221074011643, -0.042889782258968015, -0.042889782258968015, 0.204354745060215 }).Within(1e-9));
            Assert.That(m.LogLikelihoodHistory, Is.EqualTo(new[]
            {
                -326.891262158402, -283.03546001327874, -253.82939403162385, -241.10493664487672, -239.01222237095845,
                -237.07272765883246, -234.87681127293732, -230.870114151821, -219.43153122761137, -207.21643720316476,
            }).Within(1e-8));
            Assert.That(m.PredictProba(X.Take(20).ToArray(), [20])[5], Is.EqualTo(new[] { 0.018924536834000114, 0.9810754631659969, 1.1532187283293546e-47 }).Within(1e-10));
        });
    }

    [Test]
    public void PoissonHmm_Fit_MatchesHmmlearn()
    {
        double[][] counts = Floor(X);
        PoissonHmm m = PoissonHmm.Fit(counts, Lengths, Rs(5));
        Assert.Multiple(() =>
        {
            Assert.That(m.StartProbability, Is.EqualTo(new[] { 7.158265385064611e-09, 0.3333301827000146, 0.6666698101417201 }).Within(1e-10));
            Assert.That(m.TransitionMatrix[0], Is.EqualTo(new[] { 3.2813849884561592e-06, 0.4540901651722845, 0.5459065534427271 }).Within(1e-9));
            Assert.That(m.TransitionMatrix[1], Is.EqualTo(new[] { 0.9996137294855784, 0.00027361583076060576, 0.00011265468366100408 }).Within(1e-9));
            Assert.That(m.TransitionMatrix[2], Is.EqualTo(new[] { 0.15096255200063802, 7.451559229736143e-05, 0.8489629324070646 }).Within(1e-9));
            Assert.That(m.Lambdas[0], Is.EqualTo(new[] { 2.255828952736869, 8.054848208489316 }).Within(1e-8));
            Assert.That(m.Lambdas[1], Is.EqualTo(new[] { 2.336075836118119, 8.993968901499747 }).Within(1e-8));
            Assert.That(m.Lambdas[2], Is.EqualTo(new[] { 2.8320209837552466, 0.9274435583704534 }).Within(1e-8));
            Assert.That(m.LogLikelihoodHistory[0], Is.EqualTo(-327.0977254455716).Within(1e-7));
            Assert.That(m.LogLikelihoodHistory[9], Is.EqualTo(-248.3560833406503).Within(1e-7));
            Assert.That(m.PredictProba(counts.Take(20).ToArray(), [20])[5], Is.EqualTo(new[] { 4.6034458209367774e-05, 0.9999538801651061, 8.537667942211891e-08 }).Within(1e-10));
        });
    }

    [Test]
    public void FromParameters_ReproducesTheFittedPosteriors()
    {
        GaussianHmm fitted = GaussianHmm.Fit(X, Lengths, Rs(5));
        GaussianHmm rebuilt = GaussianHmm.FromParameters(fitted.StartProbability, fitted.TransitionMatrix, fitted.Means, fitted.Covariances);
        double[][] a = fitted.PredictProba(X, Lengths);
        double[][] b = rebuilt.PredictProba(X, Lengths);
        for (int i = 0; i < a.Length; i++) Assert.That(b[i], Is.EqualTo(a[i]).Within(1e-12));
        Assert.That(a.All(row => Math.Abs(row.Sum() - 1) < 1e-9), Is.True);
    }

    [Test]
    public void PythonRandom_Shuffle_MatchesCPython()
    {
        // random.seed(1); random.shuffle(list(range(10)))  and  random.seed(10151); random.shuffle(list(range(2000)))
        var ten = Enumerable.Range(0, 10).ToList();
        new PythonRandom(1).Shuffle(ten);
        var big = Enumerable.Range(0, 2000).ToList();
        new PythonRandom(10151).Shuffle(big);
        Assert.Multiple(() =>
        {
            Assert.That(ten, Is.EqualTo(new[] { 6, 8, 9, 7, 5, 3, 0, 4, 1, 2 }));
            Assert.That(big.Take(8), Is.EqualTo(new[] { 1752, 115, 1238, 1159, 602, 230, 1739, 896 }));
            Assert.That(big.Select((v, i) => (long)v * i).Sum(), Is.EqualTo(1991934693L));
            // seeds beyond 32 bits use several words of init_by_array: random.seed(2**33 + 5); getrandbits(5), getrandbits(32)
            var r = new PythonRandom((1L << 33) + 5);
            Assert.That(r.GetRandBits(5), Is.EqualTo(23u));
            Assert.That(r.GetRandBits(32), Is.EqualTo(1209197118u));
        });
    }

    [Test]
    public void NumPyRandom_GeneratorShuffle_AndLegacyDirichletGamma_MatchNumPy()
    {
        // numpy.random.default_rng(1).shuffle(arange(10)) and (arange(100))
        var ten = Enumerable.Range(0, 10).ToArray();
        NumPyRandom.Create(RandomStream.NumPyPcg64, 1).Shuffle(ten);
        var hundred = Enumerable.Range(0, 100).ToArray();
        NumPyRandom.Create(RandomStream.NumPyPcg64, 1).Shuffle(hundred);
        // RandomState(MT19937(SeedSequence(5))): dirichlet(full(3, 1/3)), dirichlet(full(3, 1/3), size=3), gamma(2.5, 1.5, (2, 2)), standard_gamma(1.0)
        NumPyRandom rs = Rs(5);
        double[] first = rs.Dirichlet([1.0 / 3, 1.0 / 3, 1.0 / 3]);
        double[] third = [1.0 / 3, 1.0 / 3, 1.0 / 3];
        double[][] rows = [rs.Dirichlet(third), rs.Dirichlet(third), rs.Dirichlet(third)];
        double[] gammas = [rs.Gamma(2.5, 1.5), rs.Gamma(2.5, 1.5), rs.Gamma(2.5, 1.5), rs.Gamma(2.5, 1.5)];
        double standard = rs.StandardGamma(1.0);
        Assert.Multiple(() =>
        {
            Assert.That(ten, Is.EqualTo(new[] { 8, 4, 7, 0, 1, 2, 5, 9, 6, 3 }));
            Assert.That(hundred.Take(10), Is.EqualTo(new[] { 48, 8, 16, 81, 6, 99, 38, 5, 55, 34 }));
            Assert.That(hundred.Select((v, i) => (long)v * i).Sum(), Is.EqualTo(252216L));
            Assert.That(first, Is.EqualTo(new[] { 0.04071431, 0.91780999, 0.0414757 }).Within(1e-8));
            Assert.That(rows[0], Is.EqualTo(new[] { 0.004214533466427054, 0.7444779591173558, 0.2513075074162172 }).Within(1e-13));
            Assert.That(rows[1], Is.EqualTo(new[] { 0.4724724399059436, 0.31590990692916604, 0.2116176531648903 }).Within(1e-13));
            Assert.That(rows[2], Is.EqualTo(new[] { 0.14875715195773573, 0.0013921345448430417, 0.8498507134974213 }).Within(1e-13));
            Assert.That(gammas, Is.EqualTo(new[] { 3.2087841055225166, 5.118260136414894, 2.4540493324965817, 6.779858984123911 }).Within(1e-12));
            Assert.That(standard, Is.EqualTo(0.4358223853416499).Within(1e-13));
        });
    }
}
