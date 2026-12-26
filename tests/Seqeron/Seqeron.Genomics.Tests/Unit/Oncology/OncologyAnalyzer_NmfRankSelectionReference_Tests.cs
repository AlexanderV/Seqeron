// ONCO-SIG-002 part 2 - de-novo NMF extraction, rank selection and reference matching, locked to reference
// implementations (B23 review, F3-F8). Every expected number below was produced by the cited tool, not by this code:
//   NMF: scikit-learn 1.10 non_negative_factorization(solver="mu") from the same initial factors (Lee & Seung 2001);
//   partition clustering / silhouette: SigProfilerExtractor 1.6.1 subroutines.py (scipy linear_sum_assignment,
//     sklearn silhouette_samples(metric="cosine")); cophenetic: R 4.3 hclust(method="average") + cophenetic + cor,
//     the NMF::cophcor definition (Brunet 2004); rank-sum: scipy.stats.ranksums; GMM cutoff:
//     SigProfilerExtractor get_normalization_cutoff; refit error: SigProfilerAssignment fit_signatures_pool +
//     SigProfilerExtractor calculate_similarities (L2_Norm_%); rank choice: SigProfilerExtractor stabVsRError
//     selection block executed verbatim; matching: scipy.spatial.distance.cdist(metric="cosine").
// TestSpec: tests/TestSpecs/ONCO-SIG-002.md   Evidence: docs/Evidence/ONCO-SIG-002-Evidence.md

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_NmfRankSelectionReference_Tests
{
    private static IReadOnlyList<IReadOnlyList<double>> AsMatrix(double[][] rows) =>
        rows.Select(r => (IReadOnlyList<double>)r).ToList();

    private static readonly double[][] NmfV = new double[][]
    {
        new[] { 6.0, 28.0, 5.0, 10.0, 10.0, 5.0 },
        new[] { 38.0, 19.0, 2.0, 45.0, 40.0, 43.0 },
        new[] { 6.0, 17.0, 3.0, 23.0, 29.0, 8.0 },
        new[] { 43.0, 92.0, 16.0, 58.0, 52.0, 43.0 },
        new[] { 9.0, 15.0, 3.0, 12.0, 12.0, 9.0 },
        new[] { 14.0, 19.0, 3.0, 35.0, 41.0, 18.0 },
        new[] { 36.0, 46.0, 8.0, 55.0, 54.0, 40.0 },
        new[] { 6.0, 10.0, 2.0, 15.0, 17.0, 8.0 }
    };

    #region NMF multiplicative updates vs scikit-learn (Lee & Seung 2001, Theorems 1 and 2)

    // 200 multiplicative-update iterations from the library's seeded initial factors (System.Random(42), U(0,1] + 1e-12,
    // W drawn before H). scikit-learn updates W first, so it is run on the transposed problem with swapped initial
    // factors, which reproduces the library's H-then-W order. Signatures are L1-normalised, scale absorbed in H.
    [Test]
    public void ExtractSignatures_Frobenius_Matches_Sklearn_MultiplicativeUpdates()
    {
        double[][] expectedW = new double[][]
    {
        new[] { 0.13061465710242348, 0.0949501922389077, 0.025919426178082447, 0.4418264655858418, 0.06859354953836391, 0.026968214342843407, 0.18812774021383769, 0.02299975479969956 },
        new[] { 0.051341720341733184, 0.014832561898462146, 0.21348614334599544, 0.1535768280197471, 0.03753079286472269, 0.24398644795605376, 0.18518900996069412, 0.10005649561259158 },
        new[] { 3.78786109399606e-17, 0.30886218986712577, 0.04343122787173412, 0.1867590576333198, 0.04773044109208893, 0.11942273988151564, 0.24554668454707176, 0.04824765910714391 }
    };
        double[][] expectedH = new double[][]
    {
        new[] { 51.75155242262496, 188.649616413043, 32.49889061143753, 51.10414909257087, 32.20804159177683, 41.286161733847244 },
        new[] { 0.31539230584275757, 56.81782254634987, 9.914692716789423, 75.98559450110973, 108.53004903409183, 6.548500833937104 },
        new[] { 106.84489545866519, 0.1324694439606686, 3.661636056273332e-06, 126.69656449251566, 113.86796282365654, 126.54349362583588 }
    };
        var r = OncologyAnalyzer.ExtractSignatures(AsMatrix(NmfV), 3, OncologyAnalyzer.NmfObjective.Frobenius,
            maxIterations: 200, tolerance: 0.0, seed: 42);
        AssertFactors(r, expectedW, expectedH, 4.584169819009819);
    }

    [Test]
    public void ExtractSignatures_KullbackLeibler_Matches_Sklearn_MultiplicativeUpdates()
    {
        double[][] expectedW = new double[][]
    {
        new[] { 0.13041328577019629, 0.09054658114787212, 0.027594451574274696, 0.4407699624126345, 0.07002672413937601, 0.027717678418280416, 0.18877374487410908, 0.0241575716632569 },
        new[] { 0.06248832091614901, 0.006998173683580109, 0.21312499630499046, 0.1555977602832998, 0.037437771740908635, 0.24159460908986863, 0.18213071408216516, 0.10062765389903816 },
        new[] { 8.025894410441432e-08, 0.30295979364694836, 0.040798685527732005, 0.2035688485888388, 0.0490717556204975, 0.1136381440839532, 0.2441551376379105, 0.04580755463517553 }
    };
        double[][] expectedH = new double[][]
    {
        new[] { 46.1440571539962, 189.5023545583123, 31.933509016829806, 41.03627682786952, 23.66727121538687, 33.858530143603645 },
        new[] { 0.36535803028524394, 54.93102750260811, 10.064364118971303, 76.82187723133428, 109.29158078315992, 8.577244351992077 },
        new[] { 111.492846416819, 1.5540626717382897, 6.211220066889146e-09, 135.14572522925312, 122.04562247366584, 131.56829226796327 }
    };
        var r = OncologyAnalyzer.ExtractSignatures(AsMatrix(NmfV), 3, OncologyAnalyzer.NmfObjective.KullbackLeibler,
            maxIterations: 200, tolerance: 0.0, seed: 42);
        AssertFactors(r, expectedW, expectedH, 0.3138916936993923);
    }

    private static void AssertFactors(
        OncologyAnalyzer.SignatureExtractionResult r, double[][] w, double[][] h, double objective)
    {
        Assert.Multiple(() =>
        {
            Assert.That(r.Iterations, Is.EqualTo(200));
            Assert.That(r.FinalResidual, Is.EqualTo(objective).Within(1e-9 * objective));
            for (int a = 0; a < w.Length; a++)
            {
                for (int c = 0; c < w[a].Length; c++)
                {
                    Assert.That(r.Signatures[a][c], Is.EqualTo(w[a][c]).Within(1e-9), $"W[{c},{a}]");
                }

                for (int s = 0; s < h[a].Length; s++)
                {
                    Assert.That(r.Exposures[a][s], Is.EqualTo(h[a][s]).Within(1e-7), $"H[{a},{s}]");
                }
            }
        });
    }

    #endregion

    #region Hungarian assignment vs scipy.optimize.linear_sum_assignment

    private static readonly double[][][] AssignmentCosts =
    {
        new double[][]
            {
                new[] { 3.27, 9.87, 3.19, 7.89 },
                new[] { 8.7, 3.91, 4.38, 3.73 },
                new[] { 1.07, 4.79, 2.41, 2.57 },
                new[] { 1.85, 1.94, 8.14, 4.23 }
            },
        new double[][]
            {
                new[] { 2.56, 5.91, 6.04, 6.47, 9.11 },
                new[] { 1.5, 3.71, 2.85, 0.17, 1.82 },
                new[] { 3.95, 3.93, 6.17, 4.52, 6.07 },
                new[] { 2.23, 1.34, 3.29, 0.96, 3.66 },
                new[] { 4.6, 7.19, 8.67, 0.52, 9.56 }
            },
        new double[][]
            {
                new[] { 7.2, 9.89, 1.19, 3.75, 5.02, 7.47 },
                new[] { 3.11, 4.5, 2.76, 4.49, 5.1, 5.65 },
                new[] { 7.04, 2.42, 6.3, 0.9, 6.11, 4.59 },
                new[] { 1.35, 2.57, 0.65, 3.72, 4.04, 4.89 },
                new[] { 0.7, 7.16, 3.19, 2.82, 8.91, 6.01 },
                new[] { 6.59, 5.31, 2.16, 1.51, 1.84, 3.41 }
            }
    };

    private static readonly int[][] AssignmentExpected =
    {
        new[] { 2, 3, 0, 1 },
        new[] { 0, 4, 1, 2, 3 },
        new[] { 2, 5, 3, 1, 0, 4 }
    };

    [TestCase(0)]
    [TestCase(1)]
    [TestCase(2)]
    public void SolveAssignment_Matches_Scipy_LinearSumAssignment(int index)
    {
        int[] assignment = OncologyAnalyzer.SolveAssignment(AssignmentCosts[index]);
        Assert.That(assignment, Is.EqualTo(AssignmentExpected[index]));
    }

    // Matrices with several optimal assignments: the one of scipy.optimize.linear_sum_assignment 1.18.1, executed.
    private static readonly (double[][] Costs, int[] Expected)[] TiedAssignments =
    [
        ([[1, 2, 3], [1, 0, 3], [1, 3, 2], [1, 2, 3]], [0, 1, 2, -1]),
        ([[2, 2], [2, 2], [3, 2], [0, 1]], [-1, 1, -1, 0]),
        ([[1], [3], [1]], [0, -1, -1]),
        ([[3, 2], [2, 2], [2, 3], [2, 2], [1, 3], [1, 2]], [1, -1, -1, -1, 0, -1]),
        ([[3, 0, 3, 0], [3, 2, 3, 3], [1, 3, 3, 0]], [1, 2, 3]),
        ([[1, 3], [1, 3], [3, 0]], [0, -1, 1]),
        ([[2, 1, 2, 2, 0], [1, 2, 1, 2, 0]], [1, 4]),
        ([[5, 5, 5], [5, 5, 5], [5, 5, 5]], [0, 1, 2]),
    ];

    [Test]
    public void SolveAssignment_EqualCosts_GivesTheAssignmentOfScipy()
    {
        Assert.Multiple(() =>
        {
            foreach ((double[][] costs, int[] expected) in TiedAssignments)
            {
                Assert.That(OncologyAnalyzer.SolveAssignment(costs), Is.EqualTo(expected),
                    string.Join(" / ", costs.Select(row => string.Join(' ', row))));
            }
        });
    }

    #endregion

    #region Partition clustering and silhouette stability (SigProfilerExtractor)

    private static readonly double[][] ReplicateSignatures = new double[][]
    {
        new[] { 0.0227795068938171, 0.6332678765571528, 0.0027190753448970593, 0.13568603508398333, 0.05444747772562588, 0.01753074720322206, 0.03138953063039624, 0.10217975056090559 },
        new[] { 0.21739444368501262, 0.03804383438647998, 0.1316535257942929, 0.02090401830324793, 0.03423990639011529, 0.038645803135248256, 0.06452116079957008, 0.4545973075060329 },
        new[] { 0.23760472464440377, 0.08097609459310219, 0.02749281270676612, 0.41204803253760625, 0.011029576901434225, 0.0586627527725993, 0.014121424074663944, 0.1580645817694242 },
        new[] { 0.07727384144917375, 0.6112663679742069, 0.03795885974210172, 0.08363291407009002, 0.03622227594967416, 0.10361019460270503, 0.013807740701556095, 0.0362278055104923 },
        new[] { 0.26012722796476573, 0.01648421531639948, 0.06997137957565869, 0.018015001757015432, 0.05361828221918435, 0.03839834278356412, 0.10169352829236701, 0.44169202209104513 },
        new[] { 0.2718993494945, 0.14043849223082486, 0.04586232231648655, 0.2698004971453502, 0.0010139630677970762, 0.010639771814213566, 0.07780997050835943, 0.18253563342246826 },
        new[] { 0.002439271499560218, 0.6963411279070482, 0.015546574660544162, 0.1625884926250083, 0.04701389766556079, 0.014006098939631452, 0.0006163277379170043, 0.061448208964729835 },
        new[] { 0.16979117887642667, 0.016831234024923685, 0.10167188609426979, 0.04778859336991469, 0.13874520226437226, 0.06029349645607003, 0.09090664904369104, 0.37397175987033177 },
        new[] { 0.2104829449858088, 0.11713395567419813, 0.02956825134676592, 0.3478851242002783, 0.03828968705561125, 0.058513277684376135, 0.01509758795816298, 0.18302917109479847 },
        new[] { 0.012790627858199559, 0.6452450184337807, 0.03800992594250913, 0.12697752457210065, 0.04520092814952752, 0.046040535168259615, 0.06292408813055085, 0.022811351745071932 },
        new[] { 0.19085515498664832, 0.05948675943834373, 0.09935573761087647, 0.016191513952284613, 0.10068991615533085, 0.03956736122061618, 0.06613507276693141, 0.4277184838689683 },
        new[] { 0.17540241318398578, 0.044139690820604434, 0.03954024931269385, 0.41042403784552783, 0.06500846323552575, 0.022074091166384636, 0.05343274035893413, 0.18997831407634355 }
    };

    // 4 replicates x 3 signatures (replicate-major), true cluster of row i is i % 3. The global optimum of the
    // partition clustering is this labelling, so every random restart that reaches it gives the same consensus
    // signatures (cluster means) and silhouettes (sklearn silhouette_samples, metric="cosine", mean per cluster).
    [Test]
    public void PartitionSignatures_RecoversClustersWithSklearnSilhouette()
    {
        double[][] expectedCentroids = new double[][]
    {
        new[] { 0.028820811925187657, 0.6465300977180471, 0.02355860892251302, 0.12722124158779557, 0.04572114487259708, 0.045296893978454544, 0.02718442180010505, 0.05566677919529991 },
        new[] { 0.20954200137821333, 0.03271151079153672, 0.10066313226877446, 0.025724781845615666, 0.08182332675725068, 0.04422625089887464, 0.0808141027256399, 0.4244948933340945 },
        new[] { 0.22384735807717457, 0.0956720583296824, 0.035615908920678105, 0.3600394229321906, 0.028835422565092077, 0.03747247335939341, 0.04011543072503012, 0.1784019250907586 }
    };
        double[] expectedStability = new[] { 0.9764671307264632, 0.9435620592878338, 0.8848163846231047 };

        (double[][] centroids, double[] stability, _) =
            OncologyAnalyzer.PartitionSignatures(
                ReplicateSignatures, 3, 4, 8, new OncologyAnalyzer.NmfRandomStreams(5, RandomStream.DotNet, 3, 3));

        Assert.Multiple(() =>
        {
            for (int c = 0; c < 3; c++)
            {
                int match = Enumerable.Range(0, 3)
                    .OrderByDescending(j => OncologyAnalyzer.CosineSimilarity(centroids[j], expectedCentroids[c])).First();
                Assert.That(centroids[match], Is.EqualTo(expectedCentroids[c]).Within(1e-12), $"centroid {c}");
                Assert.That(stability[match], Is.EqualTo(expectedStability[c]).Within(1e-12), $"stability {c}");
            }
        });
    }

    // silhouette_stability: with a single cluster (rank 1) the silhouette is undefined and every signature is 1.0.
    [Test]
    public void ClusterSilhouettes_SingleCluster_IsOne()
    {
        double[] s = OncologyAnalyzer.ClusterSilhouettes(new[] { new[] { 0.0, 0.2 }, new[] { 0.2, 0.0 } }, new[] { 0, 0 }, 1, 2);
        Assert.That(s, Is.EqualTo(new[] { 1.0 }));
    }

    #endregion

    #region Cophenetic correlation vs R hclust(average) / cophenetic / cor (NMF::cophcor)

    private static readonly double[][][] Consensus =
    {
        new double[][]
            {
                new[] { 1.0, 0.8, 0.8, 0.2, 0.6, 0.4 },
                new[] { 0.8, 1.0, 0.6, 0.4, 0.4, 0.6 },
                new[] { 0.8, 0.6, 1.0, 0.0, 0.8, 0.6 },
                new[] { 0.2, 0.4, 0.0, 1.0, 0.2, 0.4 },
                new[] { 0.6, 0.4, 0.8, 0.2, 1.0, 0.8 },
                new[] { 0.4, 0.6, 0.6, 0.4, 0.8, 1.0 }
            },
        new double[][]
            {
                new[] { 1.0, 0.0, 0.2857142857142857, 0.14285714285714285, 0.42857142857142855, 0.42857142857142855, 0.5714285714285714, 0.42857142857142855, 0.2857142857142857 },
                new[] { 0.0, 1.0, 0.42857142857142855, 0.42857142857142855, 0.14285714285714285, 0.42857142857142855, 0.2857142857142857, 0.42857142857142855, 0.0 },
                new[] { 0.2857142857142857, 0.42857142857142855, 1.0, 0.14285714285714285, 0.14285714285714285, 0.2857142857142857, 0.5714285714285714, 0.2857142857142857, 0.2857142857142857 },
                new[] { 0.14285714285714285, 0.42857142857142855, 0.14285714285714285, 1.0, 0.5714285714285714, 0.5714285714285714, 0.42857142857142855, 0.42857142857142855, 0.42857142857142855 },
                new[] { 0.42857142857142855, 0.14285714285714285, 0.14285714285714285, 0.5714285714285714, 1.0, 0.5714285714285714, 0.2857142857142857, 0.42857142857142855, 0.42857142857142855 },
                new[] { 0.42857142857142855, 0.42857142857142855, 0.2857142857142857, 0.5714285714285714, 0.5714285714285714, 1.0, 0.42857142857142855, 0.5714285714285714, 0.14285714285714285 },
                new[] { 0.5714285714285714, 0.2857142857142857, 0.5714285714285714, 0.42857142857142855, 0.2857142857142857, 0.42857142857142855, 1.0, 0.2857142857142857, 0.42857142857142855 },
                new[] { 0.42857142857142855, 0.42857142857142855, 0.2857142857142857, 0.42857142857142855, 0.42857142857142855, 0.5714285714285714, 0.2857142857142857, 1.0, 0.2857142857142857 },
                new[] { 0.2857142857142857, 0.0, 0.2857142857142857, 0.42857142857142855, 0.42857142857142855, 0.14285714285714285, 0.42857142857142855, 0.2857142857142857, 1.0 }
            },
        new double[][]
            {
                new[] { 1.0, 0.25, 0.5, 0.5, 0.0, 0.25, 0.0, 0.0, 0.25, 0.25, 0.25, 0.25 },
                new[] { 0.25, 1.0, 0.0, 0.25, 0.75, 0.0, 0.25, 0.0, 0.25, 0.25, 0.75, 0.25 },
                new[] { 0.5, 0.0, 1.0, 0.5, 0.0, 0.25, 0.5, 0.5, 0.0, 0.5, 0.25, 0.25 },
                new[] { 0.5, 0.25, 0.5, 1.0, 0.5, 0.0, 0.0, 0.0, 0.25, 0.5, 0.0, 0.75 },
                new[] { 0.0, 0.75, 0.0, 0.5, 1.0, 0.0, 0.25, 0.0, 0.5, 0.5, 0.5, 0.5 },
                new[] { 0.25, 0.0, 0.25, 0.0, 0.0, 1.0, 0.5, 0.75, 0.5, 0.0, 0.0, 0.25 },
                new[] { 0.0, 0.25, 0.5, 0.0, 0.25, 0.5, 1.0, 0.75, 0.0, 0.5, 0.5, 0.25 },
                new[] { 0.0, 0.0, 0.5, 0.0, 0.0, 0.75, 0.75, 1.0, 0.25, 0.25, 0.25, 0.25 },
                new[] { 0.25, 0.25, 0.0, 0.25, 0.5, 0.5, 0.0, 0.25, 1.0, 0.25, 0.25, 0.25 },
                new[] { 0.25, 0.25, 0.5, 0.5, 0.5, 0.0, 0.5, 0.25, 0.25, 1.0, 0.5, 0.25 },
                new[] { 0.25, 0.75, 0.25, 0.0, 0.5, 0.0, 0.5, 0.25, 0.25, 0.5, 1.0, 0.0 },
                new[] { 0.25, 0.25, 0.25, 0.75, 0.5, 0.25, 0.25, 0.25, 0.25, 0.25, 0.0, 1.0 }
            }
    };

    private static readonly double[] CopheneticExpected = new[] { 0.847225714342373, 0.622254798502878, 0.686889210281689 };

    // Consensus matrices are tie-heavy (entries are multiples of 1/runs); R hclust resolves ties by lowest index.
    [TestCase(0)]
    [TestCase(1)]
    [TestCase(2)]
    public void CopheneticCorrelation_Matches_R_Hclust_Average(int index)
    {
        double[][] c = Consensus[index];
        Assert.That(OncologyAnalyzer.CopheneticCorrelation(c, c.Length),
            Is.EqualTo(CopheneticExpected[index]).Within(1e-12));
    }

    // Brunet 2004: a perfect (all-ones) consensus has cophenetic correlation 1 (R's cor() gives NA for the 0/0).
    [Test]
    public void CopheneticCorrelation_PerfectConsensus_IsOne()
    {
        var ones = new[] { new[] { 1.0, 1, 1 }, new[] { 1.0, 1, 1 }, new[] { 1.0, 1, 1 } };
        Assert.That(OncologyAnalyzer.CopheneticCorrelation(ones, 3), Is.EqualTo(1.0));
    }

    // All distances equal and fractional: the correlation is 0/0 and R's cor() returns NA.
    [Test]
    public void CopheneticCorrelation_ConstantFractionalDistance_IsNaN()
    {
        var half = new[] { new[] { 1.0, 0.5, 0.5 }, new[] { 0.5, 1.0, 0.5 }, new[] { 0.5, 0.5, 1.0 } };
        Assert.That(double.IsNaN(OncologyAnalyzer.CopheneticCorrelation(half, 3)));
    }

    #endregion

    #region Rank-sum test vs scipy.stats.ranksums

    // scipy.stats.ranksums: normal approximation, no tie correction, two-sided.
    [Test]
    public void RankSumPValue_Matches_Scipy_Ranksums_WithTies()
    {
        double[] x = new[] { 1.5, 2.0, 2.0, 3.25, 4.0, 4.0, 5.5, 0.5 };
        double[] y = new[] { 2.0, 3.25, 6.0, 6.5, 7.0, 4.0, 8.25, 9.0, 3.25 };
        Assert.That(OncologyAnalyzer.RankSumPValue(x, y), Is.EqualTo(0.03426400773486914).Within(1e-9));
    }

    #endregion

    #region Normalisation cutoff and replicate matrices (SigProfilerExtractor)

    private static double[][] ConstantTotals(double[] totals) =>
        Enumerable.Range(0, 4).Select(_ => totals.Select(t => t / 4.0).ToArray()).ToArray();

    // get_normalization_cutoff on 60 totals ~ N(1500, 200) plus three hypermutated samples (42000-61000):
    // the GMM separates them, the cutoff is mean + 2 SD of the rest (floored at manual_cutoff = 100 x channels = 400).
    [Test]
    public void GaussianMixtureCutoff_WithHypermutators_Matches_SigProfiler()
    {
        double[] totals = new[] { 1720.0, 1568.0, 1392.0, 1248.0, 1121.0, 1504.0, 1338.0, 1326.0, 1456.0, 1490.0, 1045.0, 1685.0, 1095.0, 1872.0, 1618.0, 1406.0, 1769.0, 1504.0, 1638.0, 1521.0, 1719.0, 1712.0, 1319.0, 1378.0, 1569.0, 1458.0, 1043.0, 1905.0, 1065.0, 1084.0, 1245.0, 1613.0, 1859.0, 1453.0, 1422.0, 1535.0, 1427.0, 1516.0, 1272.0, 1588.0, 1579.0, 1013.0, 1478.0, 1533.0, 1612.0, 1337.0, 1234.0, 1310.0, 1610.0, 1330.0, 1347.0, 1729.0, 1343.0, 1320.0, 1482.0, 1540.0, 1708.0, 1324.0, 1186.0, 1476.0, 42000.0, 55000.0, 61000.0 };
        Assert.That(OncologyAnalyzer.GaussianMixtureCutoff(ConstantTotals(totals), 4, totals.Length, 2968811710),
            Is.EqualTo(1877));
    }

    [Test]
    public void GaussianMixtureCutoff_HomogeneousTotals_Matches_SigProfiler()
    {
        double[] totals = new[] { 1629.0, 1204.0, 1403.0, 1561.0, 1546.0, 1517.0, 1449.0, 1340.0, 1314.0, 1731.0, 1277.0, 1746.0, 1237.0, 2081.0, 1152.0, 1821.0, 1321.0, 1477.0, 1487.0, 1370.0, 1946.0, 1519.0, 1236.0, 1629.0, 1642.0, 1271.0, 1607.0, 1514.0, 1664.0, 1642.0, 1498.0, 1418.0, 1682.0, 1563.0, 1202.0, 1391.0, 1403.0, 1448.0, 1957.0, 1425.0 };
        Assert.That(OncologyAnalyzer.GaussianMixtureCutoff(ConstantTotals(totals), 4, totals.Length, 2968811710),
            Is.EqualTo(1933));
    }

    // k-means++ can end in different optima: scikit-learn 1.10.0 gives 3855 or 2713 for these totals.
    [TestCase(0u, 3855)]
    [TestCase(1u, 2713)]
    [TestCase(4u, 3855)]
    [TestCase(5u, 2713)]
    public void GaussianMixtureCutoff_FollowsTheRandomState_AsSklearn(uint randomState, long expected)
    {
        double[] totals = { 2424, 3000, 2388, 8392, 6668, 340, 656, 2588, 2124, 3536, 3544 };
        Assert.That(OncologyAnalyzer.GaussianMixtureCutoff(ConstantTotals(totals), 4, totals.Length, randomState),
            Is.EqualTo(expected));
    }

    // Components of equal size and SD 0: argmax and argmin both name the first label, whose mean is the cutoff.
    [TestCase(0u, 3600)]
    [TestCase(1u, 2000)]
    public void GaussianMixtureCutoff_EqualComponents_UsesFirstLabel_AsSigProfiler(uint randomState, long expected)
    {
        double[] totals = { 2000, 2000, 3600, 3600 };
        Assert.That(OncologyAnalyzer.GaussianMixtureCutoff(ConstantTotals(totals), 4, totals.Length, randomState),
            Is.EqualTo(expected));
    }

    // sigpro.py: gmm_random_state = SeedSequence(seed).generate_state(1)[0], whatever stream draws the resamples.
    [TestCase(RandomStream.DotNet)]
    [TestCase(RandomStream.NumPyPcg64Dxsm)]
    public void GaussianMixtureState_IsDerivedFromTheRootSeed_AsSigProfiler(RandomStream stream)
        => Assert.That(new OncologyAnalyzer.NmfRandomStreams(0, stream, 1, 2).GaussianMixtureState, Is.EqualTo(2968811710u));

    private static readonly double[][] NormalizationInput = new double[][]
    {
        new[] { 11.0, 8.0, 17.0, 509.0, 21.0, 1945.0, 2.0 },
        new[] { 11.0, 6.0, 19.0, 653.0, 79.0, 3014.0, 2.0 },
        new[] { 60.0, 19.0, 1.0, 290.0, 5.0, 4459.0, 7.0 },
        new[] { 27.0, 15.0, 12.0, 284.0, 31.0, 1597.0, 47.0 },
        new[] { 22.0, 22.0, 31.0, 511.0, 15.0, 3965.0, 18.0 },
        new[] { 3.0, 10.0, 7.0, 941.0, 33.0, 3909.0, 3.0 }
    };

    // normalize_samples ("100X": cutoff = 100 x rows; "log2": rescale to log2(total); "gmm": cutoff scale-down).
    [Test]
    public void PrepareReplicate_HundredTimesChannels_Matches_NormalizeSamples()
    {
        double[][] expected = new double[][]
    {
        new[] { 11.0, 8.0, 17.0, 95.79673776662484, 21.0, 61.781989517708716, 2.0 },
        new[] { 11.0, 6.0, 19.0, 122.89836888331241, 79.0, 95.73826036317433, 2.0 },
        new[] { 60.0, 19.0, 1.0, 54.57967377666248, 5.0, 141.63799036476257, 7.0 },
        new[] { 27.0, 15.0, 12.0, 53.4504391468005, 31.0, 50.727936894488856, 47.0 },
        new[] { 22.0, 22.0, 31.0, 96.17314930991218, 15.0, 125.94631796283552, 18.0 },
        new[] { 3.0, 10.0, 7.0, 177.10163111668757, 33.0, 124.16750489703001, 3.0 }
    };
        AssertMatrix(OncologyAnalyzer.PrepareReplicate(NormalizationInput, null,
            OncologyAnalyzer.NmfMatrixNormalization.HundredTimesChannels, 600.0, 6, 7).Matrix, expected);
    }

    [Test]
    public void PrepareReplicate_Log2_Matches_NormalizeSamples()
    {
        double[][] expected = new double[][]
    {
        new[] { 0.5800520977241455, 0.6321928094887364, 1.2589659704531997, 1.8582069887770232, 0.8586673971586808, 1.4627152407607762, 0.15958938602980008 },
        new[] { 0.5800520977241455, 0.47414460711655215, 1.4070796140359292, 2.3839079836373207, 3.230224970263609, 2.2666445941660562, 0.15958938602980008 },
        new[] { 3.163920533040794, 1.5014579225357485, 0.07405682179136469, 1.0587033924269877, 0.20444461837111447, 3.3533404928289468, 0.5585628511043003 },
        new[] { 1.423764239868357, 1.1853615177913805, 0.8886818614963763, 1.0367991843078086, 1.26755663390091, 1.2010057786606476, 3.7503505717003014 },
        new[] { 1.160104195448291, 1.738530226094025, 2.2957614755323053, 1.8655083914834163, 0.6133338551133435, 2.9818333828362356, 1.4363044742682007 },
        new[] { 0.15819602665203966, 0.7902410118609203, 0.5183977525395528, 3.435309973357915, 1.3493344812493555, 2.9397192165212718, 0.23938407904470013 }
    };
        AssertMatrix(OncologyAnalyzer.PrepareReplicate(NormalizationInput, null,
            OncologyAnalyzer.NmfMatrixNormalization.Log2, double.PositiveInfinity, 6, 7).Matrix, expected);
    }

    [Test]
    public void PrepareReplicate_Gmm_ManualCutoff_Matches_NormalizeSamples()
    {
        double[][] expected = new double[][]
    {
        new[] { 11.0, 8.0, 17.0, 47.89836888331242, 21.0, 30.890994758854358, 2.0 },
        new[] { 11.0, 6.0, 19.0, 61.44918444165621, 79.0, 47.86913018158717, 2.0 },
        new[] { 60.0, 19.0, 1.0, 27.28983688833124, 5.0, 70.81899518238129, 7.0 },
        new[] { 27.0, 15.0, 12.0, 26.72521957340025, 31.0, 25.363968447244428, 47.0 },
        new[] { 22.0, 22.0, 31.0, 48.08657465495609, 15.0, 62.97315898141776, 18.0 },
        new[] { 3.0, 10.0, 7.0, 88.55081555834379, 33.0, 62.08375244851501, 3.0 }
    };
        AssertMatrix(OncologyAnalyzer.PrepareReplicate(NormalizationInput, null,
            OncologyAnalyzer.NmfMatrixNormalization.GaussianMixture, 300.0, 6, 7).Matrix, expected);
    }

    [Test]
    public void PrepareReplicate_None_FloorsCellsAtOneTenThousandth()
    {
        double[][] v = { new[] { 0.0, 5.0 }, new[] { 3.0, 0.0 } };
        double[][] r = OncologyAnalyzer.PrepareReplicate(v, null, OncologyAnalyzer.NmfMatrixNormalization.None,
            double.PositiveInfinity, 2, 2).Matrix;
        Assert.That(r, Is.EqualTo(new[] { new[] { 1e-4, 5.0 }, new[] { 3.0, 1e-4 } }));
    }

    private static void AssertMatrix(double[][] actual, double[][] expected)
    {
        Assert.Multiple(() =>
        {
            for (int i = 0; i < expected.Length; i++)
            {
                for (int j = 0; j < expected[i].Length; j++)
                {
                    Assert.That(actual[i][j], Is.EqualTo(expected[i][j]).Within(1e-9 * Math.Max(1.0, expected[i][j])), $"[{i},{j}]");
                }
            }
        });
    }

    #endregion

    #region Per-sample refit error (SigProfilerAssignment fit_signatures_pool + calculate_similarities L2_Norm_%)

    // Refit by NNLS, rescale to the sample total, round to integers (sum conserved), L2_Norm_% rounded to 3 decimals.
    [Test]
    public void MeasureSolution_RelativeL2Norms_Match_SigProfilerAssignment()
    {
        double[][] signatures = new double[][]
    {
        new[] { 0.20815890215124605, 0.006200036904596802, 0.17483679473990837, 0.015253383826868581, 0.23018477776399413, 0.0645913343022538, 0.0015275187406116057, 0.03404502953991337, 0.11006156934876292, 0.15514065268184427 },
        new[] { 3.948195834205506e-05, 0.035198681951698535, 0.12732073476374603, 0.04925610892183543, 0.14188325588495304, 0.05134466621101214, 0.0030477683976943212, 0.08341772526918069, 0.06255704582995672, 0.44593453081158113 },
        new[] { 0.18113650613795254, 0.14197391941951457, 0.0020877638380220843, 0.018732861528709736, 0.14327940765537872, 0.06221332472594165, 0.010026940901747336, 0.3917263505845182, 0.045887685647961786, 0.0029352395602534154 }
    };
        double[][] v = new double[][]
    {
        new[] { 109.0, 106.0, 26.0, 43.0, 26.0 },
        new[] { 48.0, 35.0, 9.0, 24.0, 15.0 },
        new[] { 48.0, 79.0, 16.0, 57.0, 57.0 },
        new[] { 15.0, 27.0, 2.0, 16.0, 23.0 },
        new[] { 98.0, 132.0, 23.0, 74.0, 61.0 },
        new[] { 34.0, 59.0, 13.0, 19.0, 28.0 },
        new[] { 5.0, 4.0, 0.0, 2.0, 3.0 },
        new[] { 136.0, 99.0, 21.0, 52.0, 54.0 },
        new[] { 36.0, 62.0, 14.0, 32.0, 33.0 },
        new[] { 64.0, 108.0, 45.0, 101.0, 130.0 }
    };
        double[] expected = new[] { 5.243, 9.371, 17.697, 7.52, 9.447 };
        IEnumerable<double> actual = OncologyAnalyzer.MeasureSolution(signatures, OncologyAnalyzer.RefitSamples(signatures, v), v).Samples
            .Select(fit => fit.RelativeL2Norm);
        Assert.That(actual, Is.EqualTo(expected).Within(1e-3));
    }

    #endregion

    #region Rank choice vs SigProfilerExtractor stabVsRError

    private sealed record ChooseCase(double[] Average, double[] Minimum, double[][] Errors, int Expected);

    private static readonly ChooseCase[] ChooseCases =
    {
        new(new[] { 1.0, 0.79, 0.69, 0.93, 0.96 }, new[] { 1.0, 0.3, 0.66, 0.84, 0.91 },
            new double[][]
                {
                    new[] { 4.58, 21.301, 7.752, 10.404, 19.974, 13.144, 11.793, 10.579, 5.147, 8.208, 18.134, 16.386, 14.238, 20.014, 6.655, 13.687, 19.816, 9.22, 13.501, 40.152 },
                    new[] { 5.258, 23.836, 5.802, 9.853, 20.337, 10.497, 11.075, 12.621, 5.822, 7.097, 11.526, 14.598, 11.153, 21.097, 5.62, 12.752, 17.223, 8.262, 16.969, 32.578 },
                    new[] { 5.469, 22.579, 5.462, 10.594, 21.094, 12.832, 11.537, 11.083, 4.87, 7.728, 15.156, 14.085, 9.881, 21.154, 5.92, 12.647, 15.375, 7.48, 16.202, 33.769 },
                    new[] { 4.855, 23.096, 5.665, 10.051, 19.559, 11.33, 10.227, 10.669, 4.933, 6.977, 13.307, 12.355, 9.469, 17.25, 5.98, 12.326, 15.142, 6.706, 14.832, 30.809 },
                    new[] { 4.393, 18.134, 5.234, 8.863, 17.206, 10.514, 10.119, 9.874, 4.674, 6.156, 11.831, 11.956, 8.729, 16.778, 5.136, 10.065, 14.318, 6.709, 13.194, 27.881 }
                }, 5),
        new(new[] { 1.0, 0.85, 0.97, 0.84, 0.86 }, new[] { 1.0, 0.71, 0.7, 0.39, 0.66 },
            new double[][]
                {
                    new[] { 5.115, 8.643, 10.027, 8.196, 12.145, 12.699, 11.62, 8.682, 6.203, 19.387, 15.255, 3.655, 16.96, 3.98, 3.003, 13.465, 14.732, 10.986, 15.542, 14.567 },
                    new[] { 7.243, 11.732, 7.749, 7.708, 8.696, 15.648, 10.412, 15.358, 5.876, 18.453, 12.673, 3.223, 14.654, 4.019, 3.264, 12.207, 17.466, 10.703, 21.399, 10.835 },
                    new[] { 8.802, 13.912, 11.24, 9.639, 14.641, 15.485, 11.39, 15.359, 6.782, 18.989, 13.973, 4.258, 17.245, 3.671, 3.636, 14.613, 16.828, 11.262, 20.81, 14.06 },
                    new[] { 6.766, 13.077, 11.936, 8.126, 15.023, 18.3, 10.914, 17.784, 7.281, 20.201, 14.416, 4.266, 15.875, 3.602, 3.381, 12.6, 15.694, 9.331, 20.189, 14.884 },
                    new[] { 6.134, 11.23, 10.581, 7.05, 11.958, 15.605, 10.351, 14.41, 6.382, 17.006, 12.768, 3.489, 15.079, 3.121, 3.142, 11.196, 14.602, 9.046, 18.437, 13.177 }
                }, 3),
        new(new[] { 1.0, 0.91, 1.0, 0.88, 0.88 }, new[] { 1.0, 0.6, 0.7, 0.46, 0.67 },
            new double[][]
                {
                    new[] { 13.325, 7.683, 5.302, 8.148, 13.213, 17.015, 14.036, 6.812, 3.195, 17.496, 2.886, 13.816, 7.903, 12.308, 25.622, 12.44, 5.001, 10.404, 6.306, 4.331 },
                    new[] { 13.638, 9.929, 5.906, 9.941, 15.209, 18.953, 18.265, 7.904, 4.757, 26.689, 3.824, 17.175, 9.023, 13.515, 26.111, 23.584, 6.215, 15.423, 8.916, 7.017 },
                    new[] { 12.02, 9.473, 4.995, 7.77, 9.424, 16.507, 13.754, 7.251, 4.249, 17.797, 3.544, 16.262, 7.671, 9.612, 16.052, 16.792, 5.197, 16.556, 6.601, 4.746 },
                    new[] { 13.587, 8.24, 5.383, 7.692, 11.285, 14.216, 13.075, 7.858, 4.421, 20.754, 3.15, 13.001, 7.301, 11.017, 18.282, 16.975, 6.237, 14.543, 7.447, 4.978 },
                    new[] { 12.282, 9.468, 5.168, 7.556, 11.692, 15.45, 13.251, 8.529, 4.419, 20.899, 3.223, 15.152, 7.151, 11.349, 19.618, 16.243, 5.635, 13.255, 7.71, 5.555 }
                }, 2),
        new(new[] { 1.0, 0.77, 0.95, 1.0, 0.79 }, new[] { 1.0, 0.46, 0.64, 0.89, 0.41 },
            new double[][]
                {
                    new[] { 20.963, 23.063, 13.379, 12.85, 22.625, 19.277, 7.942, 23.15, 23.821, 22.751, 10.656, 16.871, 13.446, 16.587, 9.866, 21.349, 17.799, 4.697, 33.991, 6.46 },
                    new[] { 19.109, 23.611, 11.466, 11.51, 19.992, 14.4, 6.879, 17.903, 22.705, 20.953, 10.587, 19.644, 13.957, 13.822, 9.901, 22.547, 16.888, 4.784, 37.704, 5.899 },
                    new[] { 19.832, 23.349, 11.794, 11.217, 22.073, 13.791, 6.936, 20.818, 26.025, 20.761, 10.483, 18.207, 13.162, 12.786, 10.458, 22.177, 14.041, 4.502, 30.998, 6.02 },
                    new[] { 16.139, 18.664, 10.477, 8.926, 18.525, 12.912, 5.433, 15.942, 19.301, 19.042, 10.023, 15.884, 10.131, 11.681, 7.878, 17.015, 13.377, 3.53, 23.509, 5.179 },
                    new[] { 16.108, 20.075, 10.002, 9.441, 17.23, 12.806, 5.42, 17.31, 19.675, 16.919, 8.5, 16.116, 10.019, 11.049, 7.798, 17.713, 13.811, 3.797, 22.687, 4.937 }
                }, 4)
    };

    // The selection block of stabVsRError executed verbatim on the same stability / per-sample error tables
    // (stability 0.8, min_stability 0.2, combined 1.0, genome => rank-sum threshold 0.05).
    [TestCase(0)]
    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void ChooseRank_Matches_StabVsRError(int index)
    {
        ChooseCase c = ChooseCases[index];
        var perRank = c.Average.Select((a, i) => new OncologyAnalyzer.RankStability(
            i + 1, 1.0, a, c.Minimum[i], 0.0, StatisticsMedian(c.Errors[i]))).ToList();
        int selected = OncologyAnalyzer.ChooseRank(perRank, c.Errors.ToList(), 0.8, 0.2, 1.0);
        Assert.That(selected, Is.EqualTo(c.Expected));
    }

    private static double StatisticsMedian(double[] values) => StatisticsHelper.Median(values);

    // No rank passes the thresholds: the reference prints "We are selecting the lowest possible number of signatures".
    [Test]
    public void ChooseRank_NoStableRank_ReturnsSmallestRank()
    {
        var perRank = new List<OncologyAnalyzer.RankStability>
        {
            new(2, 1.0, 0.5, 0.1, 0.0, 5.0), new(3, 1.0, 0.7, 0.2, 0.0, 4.0),
        };
        var errors = new List<double[]> { new[] { 5.0, 5.1, 4.9 }, new[] { 4.0, 4.1, 3.9 } };
        Assert.That(OncologyAnalyzer.ChooseRank(perRank, errors, 0.8, 0.2, 1.0), Is.EqualTo(2));
    }

    #endregion

    #region SelectRank behaviour

    [Test]
    public void SelectRank_SingleRun_AtRankAboveOne_Throws()
    {
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.SelectRank(AsMatrix(NmfV), 1, 2, runs: 1));
    }

    [Test]
    public void SelectRank_CombinedStabilityOutOfRange_Throws()
    {
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.SelectRank(AsMatrix(NmfV), 1, 2, combinedStability: 2.5));
    }

    // Rank 1: one cluster, silhouette conventionally 1.0 (SigProfilerExtractor silhouette_stability); consensus all ones.
    [Test]
    public void SelectRank_RankOne_StabilityIsOne_AndMedianErrorReported()
    {
        var result = OncologyAnalyzer.SelectRank(AsMatrix(NmfV), 1, 1, runs: 1);
        var r = result.PerRank.Single();
        Assert.Multiple(() =>
        {
            Assert.That(r.AverageStability, Is.EqualTo(1.0));
            Assert.That(r.MinimumStability, Is.EqualTo(1.0));
            Assert.That(r.CopheneticCorrelation, Is.EqualTo(1.0));
            Assert.That(r.MedianSampleRelativeL2Error, Is.GreaterThan(0.0));
            Assert.That(result.SelectedRank, Is.EqualTo(1));
        });
    }

    private static readonly double[][] PlantedThree = new double[][]
    {
        new[] { 37.0, 1.0, 2.0, 27.0, 6.0, 1.0, 47.0, 1.0, 9.0, 43.0, 1.0, 7.0, 46.0, 5.0, 0.0 },
        new[] { 17.0, 151.0, 99.0, 22.0, 95.0, 74.0, 35.0, 231.0, 41.0, 25.0, 80.0, 46.0, 17.0, 66.0, 26.0 },
        new[] { 0.0, 2.0, 0.0, 0.0, 1.0, 1.0, 0.0, 3.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0 },
        new[] { 16.0, 4.0, 74.0, 18.0, 8.0, 62.0, 26.0, 6.0, 14.0, 23.0, 6.0, 27.0, 15.0, 5.0, 30.0 },
        new[] { 13.0, 19.0, 21.0, 25.0, 16.0, 18.0, 29.0, 31.0, 22.0, 21.0, 17.0, 13.0, 29.0, 8.0, 6.0 },
        new[] { 0.0, 2.0, 0.0, 3.0, 3.0, 0.0, 1.0, 7.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0 },
        new[] { 2.0, 5.0, 5.0, 5.0, 7.0, 3.0, 6.0, 5.0, 0.0, 6.0, 4.0, 1.0, 5.0, 3.0, 5.0 },
        new[] { 2.0, 0.0, 5.0, 1.0, 0.0, 5.0, 4.0, 0.0, 2.0, 3.0, 0.0, 1.0, 2.0, 0.0, 0.0 },
        new[] { 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
        new[] { 21.0, 0.0, 45.0, 12.0, 5.0, 49.0, 21.0, 1.0, 13.0, 21.0, 3.0, 20.0, 21.0, 3.0, 11.0 },
        new[] { 6.0, 13.0, 8.0, 2.0, 11.0, 3.0, 7.0, 11.0, 7.0, 6.0, 6.0, 1.0, 9.0, 4.0, 3.0 },
        new[] { 61.0, 5.0, 22.0, 39.0, 2.0, 10.0, 51.0, 7.0, 17.0, 71.0, 6.0, 10.0, 68.0, 5.0, 7.0 }
    };

    // Planted ground truth: 3 signatures over 12 channels, 15 samples each dominated by one signature.
    [Test]
    public void SelectRank_PlantedThreeSignatures_SelectsThree()
    {
        var result = OncologyAnalyzer.SelectRank(AsMatrix(PlantedThree), 1, 5,
            runs: 8, maxIterations: 3000, tolerance: 1e-8, seed: 11);
        Assert.Multiple(() =>
        {
            Assert.That(result.SelectedRank, Is.EqualTo(3));
            Assert.That(result.PerRank[2].AverageStability, Is.GreaterThanOrEqualTo(0.8));
        });
    }

    #endregion

    #region MatchToReferenceSignatures vs scipy cdist(cosine)

    // 1 - cdist(metric="cosine") of the extracted vs reference signatures, argmax per extracted signature.
    [Test]
    public void MatchToReferenceSignatures_Matches_Scipy_Cosine()
    {
        double[][] extracted = { new[] { 0.2, 0.3, 0.5 }, new[] { 0.9, 0.05, 0.05 }, new[] { 0.0, 1.0, 0.0 } };
        double[][] references = { new[] { 0.1, 0.1, 0.8 }, new[] { 0.6, 0.3, 0.1 }, new[] { 0.3, 0.3, 0.4 } };
        double[] expectedCosine = new[] { 0.9737260471306499, 0.91459812518659, 0.5144957554275265 };
        int[] expectedIndex = { 2, 1, 2 };
        var matches = OncologyAnalyzer.MatchToReferenceSignatures(AsMatrix(extracted), AsMatrix(references));
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 3; i++)
            {
                Assert.That(matches[i].ReferenceIndex, Is.EqualTo(expectedIndex[i]));
                Assert.That(matches[i].CosineSimilarity, Is.EqualTo(expectedCosine[i]).Within(1e-12));
            }
        });
    }

    // MutationalPatterns rename_nmf_signatures, executed with cutoff 0 on the same matrices: equal cosines go to the first
    // reference, also when a reference with a lower cosine precedes them and when the vectors differ.
    [Test]
    public void MatchToReferenceSignatures_EqualCosines_NamesTheReferenceOfMutationalPatterns()
    {
        double[][] scaled = [[1, 0, 3, 0], [2, 1, 4, 3], [4, 2, 8, 6], [2, 1, 4, 3]];
        double[][] symmetric = [[0, 1, 1, 0], [1, 0, 1, 0], [1, 1, 0, 0], [2, 2, 2, 0], [1, 1, 1, 0]];
        int Nearest(double[] extracted, params double[][] references)
            => OncologyAnalyzer.MatchToReferenceSignatures([extracted], references)[0].ReferenceIndex;

        Assert.Multiple(() =>
        {
            Assert.That(Nearest([2, 1, 4, 3], scaled), Is.EqualTo(1));
            Assert.That(Nearest([1, 3, 2, 4], scaled), Is.EqualTo(1));
            Assert.That(Nearest([1, 1, 1, 0], symmetric[..3]), Is.Zero);
            Assert.That(Nearest([1, 1, 1, 0], symmetric), Is.EqualTo(3));
        });
    }

    // SigProfilerExtractor evaluation (cdist and linear_sum_assignment), executed: which of several equal signatures is
    // paired with which.
    [Test]
    public void MatchToReferenceSignatures_OneToOne_EqualSignatures_ArePairedAsInTheReference()
    {
        double[] a = [1, 0, 3], b = [0, 2, 1], c = [4, 1, 1];
        (double[][] Extracted, double[][] References, int[] Expected)[] cases =
        [
            ([a], [b, a, a], [1]),
            ([a, a], [a, b, a], [0, 2]),
            ([a, b], [b, a, a, b], [1, 0]),
            ([a, a, a], [a, a], [0, 1, -1]),
            ([b, a, a], [a, c], [-1, 0, 1]),
            ([a, a, b, b], [b, a], [1, -1, 0, -1]),
            ([a, b, c], [c, c, c], [0, 1, 2]),
        ];
        Assert.Multiple(() =>
        {
            for (int i = 0; i < cases.Length; i++)
            {
                Assert.That(
                    OncologyAnalyzer.MatchToReferenceSignatures(cases[i].Extracted, cases[i].References, oneToOne: true).Select(m => m.ReferenceIndex),
                    Is.EqualTo(cases[i].Expected), $"case {i}");
            }
        });
    }

    // numpy argmax / MutationalPatterns which.max: the first reference wins a tie.
    [Test]
    public void MatchToReferenceSignatures_Tie_PicksFirstReference()
    {
        double[][] references = { new[] { 1.0, 0.0 }, new[] { 2.0, 0.0 } };
        var m = OncologyAnalyzer.MatchToReferenceSignatures(AsMatrix(new[] { new[] { 3.0, 0.0 } }), AsMatrix(references));
        Assert.That(m[0].ReferenceIndex, Is.EqualTo(0));
    }

    [Test]
    public void MatchToReferenceSignatures_NonFiniteValue_Throws()
    {
        double[][] bad = { new[] { double.NaN, 1.0 } };
        double[][] ok = { new[] { 1.0, 0.0 } };
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.MatchToReferenceSignatures(AsMatrix(bad), AsMatrix(ok)));
    }

    #endregion
}
