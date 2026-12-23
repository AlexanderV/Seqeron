using Seqeron.Genomics.Population;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Unsupervised (joint F and Q) ancestry estimation and moving-block-bootstrap standard errors.
/// Test Unit: POP-ANCESTRY-001
/// Evidence: docs/Evidence/POP-ANCESTRY-001-Evidence.md
/// Reference values: ADMIXTURE 1.3.0 (same data, -C=1e-10, seeds 1-8 agree; bootstrap -B5000 -C=1e-8).
/// ADMIXTURE's .P is the frequency of the allele that the genotype code does not count, so F here is 1 - P.
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_UnsupervisedAncestry_Tests
{
    private static (string, IReadOnlyList<int>)[] Individuals(string[] rows) => rows
        .Select((row, i) => ($"i{i}", (IReadOnlyList<int>)row.Select(c => c == '.' ? -1 : c - '0').ToArray()))
        .ToArray();

    // 16 individuals x 80 SNPs, two populations.
    private static readonly string[] TwoPopulations =
    [
        "12200202.10210022222001001121020202002100200210222220201212122202120102122011220",
        "1120020220.22112220221200202002010221210.0121222222201211121222101002020220.1000",
        "12100.12210001102202011010121010201210220212200.12210100222120112.20102012022200",
        "22.01212210200222112.1101122022010210111.101220212020220212222101110202022011120",
        "212001122102022121220010001201001101202000022101022000102021202010011020.1012100",
        "12100202210.0002222201200222.010102012100122022212221110222122210120202022022110",
        "221002022212201222121120021201202011010.012212.022220210.0202211122020202202.120",
        "2220020112022112221202200212122020121111012212022221112020222211012020202.012120",
        "2.0002022011112222120220012210121022211.0012022.02210210212021202000202122012210",
        "11200211220202212102010121122020001100010101110212210200212221211110102022021210",
        "11200202210101112112012001..2120201102000101011222110000.2222121210121202201121.",
        "22200202210201102212002001221121201022200222122222121101212.22211010102021020220",
        "210002022002211222110.10.21212111022.110122022221211002020222212.010202022020210",
        "22200201210102212102000001121011201110010002110202211200212020112110202122.01200",
        "110002.220021111212.12200212102021221110.0220202121202.0212121201110202022022020",
        "222001222001121122120020010211101010002001022101220100002021201011001022.2021220"
    ];

    // 24 individuals x 150 SNPs, three populations.
    private static readonly string[] ThreePopulations =
    [
        "101222120200002202021122222120022210..100120220121012222200020222210102211012102.02122111221120022212202.2210112011112022122.1210110101001010121111021",
        "11022222000002221002022220012011210010010010221022012201110022112000000222.12121000021201202022011211.110222001222222202222122101200120102002220122001",
        "0102222110100222.112022121212000120011010000221022111211110.22122100000221022220102022222212022022111212.2220.12122.1101122121221200120102012200121110",
        "20002211022001221202112212202010111012100221211120002222210022211210001222.2..12202220201111110022200201012111221.212202222021000200211001000201020021",
        "2.1222010020022212121221202020211100020001212221220212202000212111200001121220121021202221122210.210110001222000022212021121112202002222.1011221212000",
        "1101222102200022021001212110.011210102000220220022012211210021201110001121.020201.2121012110220012201.0001210012.22202122.2122100200222001011200012010",
        "2011122202000021.2.12222.121202021011210.0202212221012202000112202102012210020112012200202111220122001000021022102221212212021010200020101000211221010",
        "121.2222011002120012122.21122112121020000110210022000200200022122110.002220.22202000222112120220122012000112101221222102021220202201120202000200022200",
        "20102222010002220201122122202022210102101220221.120011212100211101100.1222111101201221122221120012111100001201210122021222202202020022.000000212221022",
        ".01111210110022201122121221020212001021002202202221121202100202102200012211120012001200112210200222001000110121120210202212022010201121000011211221022",
        "2021222102100222120212202.1220012200021001202101220112202100202012.00012211220121011211011012100222021000111212202120202202.22010200010012010211122020",
        "201222210110002101010020221120220110022001.22102221021112000202122101002212010010011202112101200222011000211201101221212202121001200112000011211020010",
        "201122220020012100020222221120122200200.012122002201111001002111110000022211212211001220021202201221120102210202212222121221212112000100010021.0021001",
        "202212120010012102121222220220022210111101102200221012000000202220100002221121222000222101100020211212000112000221222102112121210200220002101100111100",
        "1012212201101022.21.0222222220011200020111112220221112102000212121200002121120022021212102111210221021010112010222222112022222210100221001001211120000",
        "00121221001002201111122222122010120010010011210021002201000.220202100002121120201000122211011220222112000012001210222202122120111210020201011200021100",
        "2011222201100122221100222220210.110002110120221020010221200001222220001111122002112012110210112.222022010201220201222212202220120210110000000200102000",
        "101222220210002100120122210220022200120001102200221011212000101120.000022112201220202220122111102212220101121102122222022021221202101201022212200.2010",
        "20112212000000220111002.221.20010200010001202210220211222000002222200011121120020220212201112120221022010.11110212222212202221210220211002100222121011",
        "202222220120022101121120221020211001020211202011120021212100102102101002120020121111212102111200222022000221221002120222202122210200110101000222121011",
        "200122110120.02212112222221020222110.120121022111200202011002122021.1.11221221121000201121202200221102010021102101220212202022120200110200001201021021",
        "10222112012001221211002222222102220002110121221012002222200010122200.12221222012102022000210102022112200011.01020122120220211111010021101020020002.0.0",
        "10021.21101002220102.12222022.0112102101011022102221021120002211112000022202.021002022110221.221222121000221000122202202112022200210221002010100120102",
        "110222220110012201011122211120111200111101101210210002001.00121111101012220021202011211121.10220221112001222112001221102212120120200022.01001200022021"
    ];

    private static readonly double[][] AdmixtureQ2 =
    [
        [0.363013, 0.636987],
        [1e-05, 0.99999],
        [0.904601, 0.095399],
        [0.3627, 0.6373],
        [0.99999, 1e-05],
        [1e-05, 0.99999],
        [1e-05, 0.99999],
        [1e-05, 0.99999],
        [0.357151, 0.642849],
        [0.945589, 0.054411],
        [0.601061, 0.398939],
        [0.307023, 0.692977],
        [1e-05, 0.99999],
        [0.99999, 1e-05],
        [0.176161, 0.823839],
        [0.896688, 0.103312]
    ];

    private static readonly double[][] AdmixtureQ3 =
    [
        [0.277451, 1e-05, 0.722539],
        [1e-05, 0.99998, 1e-05],
        [0.022388, 0.977602, 1e-05],
        [0.729655, 1e-05, 0.270335],
        [0.486108, 0.187561, 0.326331],
        [0.615331, 0.175264, 0.209405],
        [0.850502, 0.149488, 1e-05],
        [1e-05, 0.99998, 1e-05],
        [0.99998, 1e-05, 1e-05],
        [0.99998, 1e-05, 1e-05],
        [0.609826, 1e-05, 0.390164],
        [0.619173, 0.081639, 0.299188],
        [0.005423, 0.733327, 0.26125],
        [1e-05, 0.690786, 0.309204],
        [1e-05, 0.337972, 0.662018],
        [1e-05, 0.99998, 1e-05],
        [1e-05, 1e-05, 0.99998],
        [1e-05, 0.362841, 0.637149],
        [1e-05, 1e-05, 0.99998],
        [0.66788, 1e-05, 0.33211],
        [0.905614, 0.094376, 1e-05],
        [1e-05, 1e-05, 0.99998],
        [1e-05, 0.764439, 0.235551],
        [0.397838, 0.586466, 0.015696]
    ];

    private static readonly double[][] AdmixtureF2 =
    [
        [0.785585, 0.788965, 0.949126, 1e-05, 1e-05, 0.827685],
        [0.777953, 0.808558, 0.514194, 1e-05, 0.05441, 0.99999]
    ];

    private static readonly double[][] AdmixtureF3 =
    [
        [0.99999, 1e-05, 0.365277, 0.452726, 0.890807, 0.939403],
        [0.379612, 0.381565, 0.240571, 0.99999, 0.801779, 0.99999],
        [0.801298, 1e-05, 0.713029, 0.778044, 0.99999, 0.864261]
    ];

    // Population labels are arbitrary: map each reference column to the estimated column closest to it.
    private static int[] MatchPopulations(PopulationGeneticsAnalyzer.AncestryModelResult result, double[][] q)
    {
        int k = q[0].Length;
        return Enumerable.Range(0, k).Select(reference => Enumerable.Range(0, k).MinBy(estimated =>
            result.Individuals.Select((x, i) => Math.Abs(x.Proportions[$"K{estimated + 1}"] - q[i][reference])).Sum())).ToArray();
    }

    private static IEnumerable<TestCaseData> References()
    {
        yield return new TestCaseData(2, -1023.928446).SetName("{m}(K=2)");
        yield return new TestCaseData(3, -2914.442483).SetName("{m}(K=3)");
    }

    [TestCaseSource(nameof(References))]
    public void EstimateAncestryUnsupervised_MatchesAdmixture(int populations, double logLikelihood)
    {
        var rows = populations == 2 ? TwoPopulations : ThreePopulations;
        var q = populations == 2 ? AdmixtureQ2 : AdmixtureQ3;
        var f = populations == 2 ? AdmixtureF2 : AdmixtureF3;

        var result = PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(
            Individuals(rows), populations, new() { Tolerance = 1e-10, MaxIterations = 5000 });
        int[] match = MatchPopulations(result, q);

        Assert.Multiple(() =>
        {
            Assert.That(result.Converged, Is.True);
            Assert.That(result.LogLikelihood, Is.EqualTo(logLikelihood).Within(1e-4));
            Assert.That(match, Is.Unique);
            for (int i = 0; i < rows.Length; i++)
            {
                for (int k = 0; k < populations; k++)
                    Assert.That(result.Individuals[i].Proportions[$"K{match[k] + 1}"], Is.EqualTo(q[i][k]).Within(5e-5), $"q[{i},{k}]");
            }
            for (int k = 0; k < populations; k++)
            {
                for (int snp = 0; snp < f[k].Length; snp++)
                    Assert.That(result.Populations[match[k]].AlleleFrequencies[snp], Is.EqualTo(f[k][snp]).Within(5e-5), $"f[{k},{snp}]");
            }
        });
    }

    [TestCase(PopulationGeneticsAnalyzer.AncestryAlgorithm.BlockRelaxation, 0)]
    [TestCase(PopulationGeneticsAnalyzer.AncestryAlgorithm.BlockRelaxation, 1)]
    [TestCase(PopulationGeneticsAnalyzer.AncestryAlgorithm.FrappeEm, 3)]
    [TestCase(PopulationGeneticsAnalyzer.AncestryAlgorithm.FrappeEm, 0)]
    public void EstimateAncestryUnsupervised_EveryOptimizer_ReachesTheAdmixtureLikelihood(
        PopulationGeneticsAnalyzer.AncestryAlgorithm algorithm, int secantConditions)
    {
        var result = PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(TwoPopulations), 2,
            new() { Algorithm = algorithm, SecantConditions = secantConditions, Tolerance = 1e-9, MaxIterations = 20000 });

        Assert.That(result.LogLikelihood, Is.EqualTo(-1023.928446).Within(1e-3));
    }

    [Test]
    public void EstimateAncestryUnsupervised_SameSeed_IsDeterministic_AndSumsToOne()
    {
        var first = PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(ThreePopulations), 3, new() { Seed = 7 });
        var second = PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(ThreePopulations), 3, new() { Seed = 7 });

        Assert.Multiple(() =>
        {
            Assert.That(second.LogLikelihood, Is.EqualTo(first.LogLikelihood));
            Assert.That(second.Iterations, Is.EqualTo(first.Iterations));
            foreach (var individual in first.Individuals)
            {
                Assert.That(individual.Proportions.Values.Sum(), Is.EqualTo(1).Within(1e-12));
                Assert.That(individual.Proportions.Values, Is.All.InRange(1e-5 - 1e-12, 1));
            }
            Assert.That(first.Populations.SelectMany(p => p.AlleleFrequencies), Is.All.InRange(1e-5, 1 - 1e-5));
        });
    }

    [Test]
    public void EstimateAncestryUnsupervised_SnpWithoutGenotypes_HasNaNFrequency()
    {
        var rows = TwoPopulations.Select(r => r + ".").ToArray();

        var result = PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(rows), 2);

        Assert.That(result.Populations.Select(p => p.AlleleFrequencies[^1]), Is.All.NaN);
    }

    [Test]
    public void EstimateAncestryUnsupervised_InvalidInput_Throws()
    {
        var data = Individuals(["012", "210"]);

        Assert.Multiple(() =>
        {
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(null!, 2),
                NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(data, 1),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised([], 2), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(["012", "21"]), 2),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(["012", "..."]), 2),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(data, 2, new() { SecantConditions = -1 }),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(data, 2, new() { Bootstrap = new() }),
                NUnit.Framework.Throws.ArgumentException, "no block size");
            Assert.That(() => PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(data, 2,
                    new() { Bootstrap = new() { BlockSize = 3 } }),
                NUnit.Framework.Throws.ArgumentException, "one block gives no standard error");
        });
    }

    #region Bootstrap standard errors

    // 16 individuals x 200 SNPs spaced 1 Mb apart, so ADMIXTURE uses blocks of 10 SNPs.
    private static readonly string[] BootstrapRows =
    [
        "21000220222221111010021101002011012010021022022102020001021000202221012111102211012221121021122021010002102202022220201201001120001202201221200110121002001200212022221012201121112222001000222220022222",
        "21001210221221101021022212012010012020021022022002020012100000211210210211100210121221020021022022210112222212122120000210202220111202201220211000120112000110222021210002211120111221000002122220122222",
        "22000220222200101010012112012022112010022222022212110012111010200221101211001220111222011212011012010200221210120100001010102010222202100211110020021102000211212022220021201220212222112200122212120222",
        "22100210222221200010022212002011221020021110011002120021020000201221101212100220020220220221022021201101111212122010101211102020002202100222210100020001000200102022221021210021201222000100112221121222",
        "22100200222210200101022201011021021010020111022102211012201000201211211212200210111222120120021012101202222202222211012122021020211202101221201100020002001220100021220121201021011121001000202211122222",
        "22110210221211101010022212002012111010021021021012121002011000202221211111201210010220121221012021202101122200021110221210102120101202200220100000020002000010112021221022210110010221000001012210120222",
        "22200220221200101010022112001021200021022012022102110022100010200201001010101220012211221112121021100101202201122211201120112111010202000011211100121122100110102022221010200110211122011101212200011221",
        "22100210220221202001012112012022202020022022012122110022220000200221111101202221021221222111022011010200211221122211110020212110211202100111000010020011000220201001221110210220110121102101222120121122",
        "22210120221201101010122222011022120011020022022122210012102000201211220211001110122222111212112001000200210220222221001220012011121202010122020110022212000220202121221001202220202222202202212110200122",
        "22000220221211201010022212021012222010020120122122220012011000201221201202100220120221220020021011100110202222111210002120212122122211101222111110021012000210111022222020202211111221012100212210221122",
        "22000220221220200020121222002000022020020121021012120011012000200210100210201210122222120221022021201101001202122210001100102020002202200221201000021012001210102022110010110000222222011000022210021222",
        "22100220221202102010112012012022211020020122022212001022021010202201200212002220020221122220022000110100120120022210000022012100220201000122101210020002000210111021220021211220201222021200222200120222",
        "22210210221211201022122122002010101020022021022002202022010000211210200211102210012221120020111020100201222212122210002220111020211222202222200110020021011210211022221012201120111221211201122200121222",
        "21100210222201000010022222022012200012021221022221210011212000201210200200000220111220112211101011110201211221222211000121112210221210010212020100010012000220210022222201202221200122112201202201220122",
        "21102210221220210022122222002001012010020012022002220012020010202221200212201220122220021120022121201001202202022110010200011020102202200220201200120001001010212020220021121021222221101002012210122122",
        "22100210221201202010022211002010002010021212022002221012000000202201211221101220010221221022021021201111222212211210101111011011202211100122000000020002010210211021221101111011101121101100122210120221"
    ];

    private static readonly double[][] BootstrapQ =
    [
        [1e-05, 0.99999],
        [1e-05, 0.99999],
        [0.793727, 0.206273],
        [0.123185, 0.876815],
        [0.326995, 0.673005],
        [0.14149, 0.85851],
        [0.589989, 0.410011],
        [0.662489, 0.337511],
        [0.99999, 1e-05],
        [0.60097, 0.39903],
        [1e-05, 0.99999],
        [0.99999, 1e-05],
        [0.366784, 0.633216],
        [0.99999, 1e-05],
        [1e-05, 0.99999],
        [0.398436, 0.601564]
    ];

    // ADMIXTURE .Q_se, -B5000 with replicates re-estimated to convergence (-c=1e-8); both columns are equal for K = 2.
    private static readonly double[] BootstrapSe =
    [
        0.0806, 0.0826, 0.082, 0.0899, 0.0879, 0.0927, 0.082, 0.1033, 0.013, 0.1095, 0.0362, 0.1141, 0.0928, 0.0053, 0.0, 0.1073
    ];

    [Test]
    public void EstimateAncestryUnsupervised_Bootstrap_StandardErrorsMatchAdmixture()
    {
        var positions = Enumerable.Range(1, 200).Select(j => ("1", j * 1_000_000L)).ToArray();

        var result = PopulationGeneticsAnalyzer.EstimateAncestryUnsupervised(Individuals(BootstrapRows), 2,
            new() { Bootstrap = new() { Replicates = 600, SnpPositions = positions, Iterations = 10 } });
        int[] match = MatchPopulations(result, BootstrapQ);

        Assert.Multiple(() =>
        {
            Assert.That(result.Bootstrap!.BlockSize, Is.EqualTo(10));
            Assert.That(result.Bootstrap.Replicates, Is.EqualTo(600));
            for (int i = 0; i < BootstrapRows.Length; i++)
            {
                Assert.That(result.Individuals[i].Proportions[$"K{match[0] + 1}"], Is.EqualTo(BootstrapQ[i][0]).Within(1e-3));
                // Individuals on the boundary (q = 1e-5) have a heavy-tailed replicate distribution, so only
                // interior ones are compared; the tolerance is the Monte Carlo error of the two bootstraps.
                if (BootstrapQ[i][0] is > 0.001 and < 0.999)
                {
                    Assert.That(result.Bootstrap.StandardErrors[i].Proportions[$"K{match[0] + 1}"],
                        Is.EqualTo(BootstrapSe[i]).Within(0.004 + 0.08 * BootstrapSe[i]), $"se[{i}]");
                }
            }
        });
    }

    [Test]
    public void EstimateAncestryBootstrap_Supervised_KeepsThePointEstimate_AndIsDeterministic()
    {
        var references = new (string, IReadOnlyList<double>)[]
        {
            ("A", Enumerable.Range(0, 200).Select(j => 0.1 + 0.8 * (j % 7) / 6.0).ToArray()),
            ("B", Enumerable.Range(0, 200).Select(j => 0.9 - 0.8 * (j % 5) / 4.0).ToArray()),
        };
        var individuals = Individuals(BootstrapRows);
        var options = new PopulationGeneticsAnalyzer.AncestryBootstrapOptions { Replicates = 50, BlockSize = 10 };

        var point = PopulationGeneticsAnalyzer.EstimateAncestry(individuals, references).ToList();
        var first = PopulationGeneticsAnalyzer.EstimateAncestryBootstrap(individuals, references, options);
        var second = PopulationGeneticsAnalyzer.EstimateAncestryBootstrap(individuals, references, options);

        Assert.Multiple(() =>
        {
            for (int i = 0; i < point.Count; i++)
            {
                Assert.That(first.Individuals[i].Proportions["A"], Is.EqualTo(point[i].Proportions["A"]));
                var se = first.Bootstrap.StandardErrors[i].Proportions;
                Assert.That(second.Bootstrap.StandardErrors[i].Proportions["A"], Is.EqualTo(se["A"]));
                Assert.That(se["A"], Is.EqualTo(se["B"]).Within(1e-9), "q_B = 1 - q_A");
                Assert.That(first.Bootstrap.Bias[i].Proportions.Values.Sum(), Is.EqualTo(0).Within(1e-9));
            }
            Assert.That(first.Bootstrap.StandardErrors.Sum(x => x.Proportions["A"]), Is.GreaterThan(0));
        });
    }

    // ADMIXTURE: "Block size that will be used for block bootstrap" = ceil(10 Mb / mean marker spacing),
    // spacing taken within chromosomes (30 kb -> 334; a single chromosome with mean 55001.3 bp -> 182).
    [TestCase(30_000, 0, 334)]
    [TestCase(30_000, 500_000_000, 182)]
    public void EstimateAncestryBootstrap_BlockSizeFromPositions_MatchesAdmixture(int spacing, int gap, int expected)
    {
        var positions = Enumerable.Range(0, 20000)
            .Select(j => gap == 0
                ? (j < 10000 ? "1" : "2", (long)(j % 10000 + 1) * spacing)
                : ("1", (long)(j + 1) * spacing + (j >= 10000 ? gap : 0)))
            .ToArray();
        var genotypes = new (string, IReadOnlyList<int>)[] { ("x", Enumerable.Range(0, 20000).Select(j => j % 3).ToArray()) };
        var references = new (string, IReadOnlyList<double>)[]
        {
            ("A", Enumerable.Repeat(0.2, 20000).ToArray()),
            ("B", Enumerable.Repeat(0.8, 20000).ToArray()),
        };

        var result = PopulationGeneticsAnalyzer.EstimateAncestryBootstrap(
            genotypes, references, new() { Replicates = 2, SnpPositions = positions });

        Assert.That(result.Bootstrap.BlockSize, Is.EqualTo(expected));
    }

    #endregion
}
