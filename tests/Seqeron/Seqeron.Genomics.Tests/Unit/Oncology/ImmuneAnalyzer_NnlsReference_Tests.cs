// ONCO-IMMUNE-001 — the Lawson–Hanson NNLS solver behind DeconvoluteImmuneCells against scipy.optimize.nnls (SciPy; the
// same algorithm), on the small systems of tools/review/oracles/B26/nnls_unit_cases.py (entries are multiples of 1/4 — 1/16 for the
// nearly collinear case — exact in binary), on one random system of tools/review/oracles/B26/nnls_systems.py and one harsh system
// of tools/review/oracles/B26/nnls_harsh_systems.py (both printed with 17 significant digits, so every entry round-trips
// exactly), and against the KKT optimality conditions of Lawson & Hanson (1995, Thm 23.4). A wider comparison (280 random systems
// of seven kinds: worst absolute residual excess over scipy 3.6e-15, worst |dx| on unique-solution systems 1.1e-14; 12 ABIS-sized
// systems: 5.7e-14; 60 harsh systems with columns equal to within 1e-6..1e-8: see the Evidence file) is in
// docs/Evidence/ONCO-IMMUNE-001-Evidence.md (tools/review/oracles/B26/nnls_systems.py).

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
[Category("ONCO-IMMUNE-001")]
public class ImmuneAnalyzer_NnlsReference_Tests
{
    public sealed record NnlsRef(string Name, double[,] A, double[] B, double[] X, double RNorm)
    {
        public override string ToString() => Name;
    }

    // scipy.optimize.nnls(A, b): x and ||A x - b||
    private static readonly NnlsRef[] References =
    {
        // signed: 7 x 3
        new NnlsRef("signed",
            new double[,]
            {
            { -7.75, -0.5, 2.75 },
            { 4.5, 1.75, -4.5 },
            { -1.5, -0.0, -0.5 },
            { -0.25, -3.0, -2.25 },
            { -5.75, 3.5, -1.0 },
            { 2.0, 1.0, -0.5 },
            { -1.75, 0.75, -1.25 },
            },
            new[] { -1.25, 0.0, 2.5, 1.75, -0.5, 1.25, -0.5 },
            new[] { 0.09572301425661912, 0.0, 0.0 }, 3.436968807319136),
        // noisy: 9 x 4
        new NnlsRef("noisy",
            new double[,]
            {
            { 9.75, 2.5, 11.25, 8.0 },
            { 6.25, 8.0, 5.75, 2.0 },
            { 4.25, 9.5, 1.75, 2.25 },
            { 2.5, 2.75, 1.25, 5.5 },
            { 7.25, 1.5, 0.75, 7.0 },
            { 4.75, 2.5, 8.75, 7.5 },
            { 3.5, 5.0, 5.5, 6.0 },
            { 3.25, 8.0, 5.5, 7.75 },
            { 2.75, 2.5, 3.0, 9.5 },
            },
            new[] { 36.75, 17.75, 8.5, 7.5, 12.25, 25.75, 17.5, 17.0, 14.0 },
            new[] { 0.9780266227414454, 0.0, 1.9759136586126969, 0.5173359981330689 }, 1.670097146534633),
        // rankdef: 8 x 5
        new NnlsRef("rankdef",
            new double[,]
            {
            { 5.5, 5.5, 5.5, 1.5, 0.0 },
            { 3.75, 3.75, 2.5, 3.25, 0.0 },
            { 3.25, 3.25, 5.25, 5.0, 0.0 },
            { 5.0, 5.0, 6.0, 1.75, 0.0 },
            { 4.75, 4.75, 1.25, 4.0, 0.0 },
            { 1.0, 1.0, 1.25, 5.25, 0.0 },
            { 2.0, 2.0, 1.25, 2.25, 0.0 },
            { 1.0, 1.0, 4.75, 3.75, 0.0 },
            },
            new[] { 17.0, 15.5, 19.5, 17.0, 18.25, 13.25, 9.0, 12.0 },
            new[] { 2.018161946244595, 0.0, 0.5472981643332029, 1.9983645496186884, 0.0 }, 0.31836554855848576),
        // wide: 3 x 6
        new NnlsRef("wide",
            new double[,]
            {
            { 2.25, 1.25, 3.75, 1.0, 0.75, 2.0 },
            { 3.75, 3.0, 0.5, 3.25, 0.0, 0.5 },
            { 1.0, 0.75, 2.0, 2.0, 3.25, 1.75 },
            },
            new[] { 5.75, 2.5, 0.0 },
            new[] { 0.5887246340277652, 0.0, 0.8499018672236527, 0.0, 0.0, 0.0 }, 2.605416522787847),
        // negb: 6 x 3
        new NnlsRef("negb",
            new double[,]
            {
            { 2.0, 2.0, 1.25 },
            { 1.0, 2.5, 2.75 },
            { 1.5, 0.5, 1.0 },
            { 1.25, 3.0, 0.75 },
            { 2.75, 1.25, 3.25 },
            { 1.0, 1.5, 0.25 },
            },
            new[] { -1.25, -2.25, -1.25, -1.5, -1.5, -0.25 },
            new[] { 0.0, 0.0, 0.0 }, 3.570714214271425),
        // nearcollinear: 10 x 3
        new NnlsRef("nearcollinear",
            new double[,]
            {
            { 1.9375, 2.0, 1.875 },
            { 3.6875, 3.625, 3.8125 },
            { 7.3125, 7.3125, 7.5 },
            { 5.9375, 6.0625, 6.125 },
            { 8.25, 8.3125, 8.375 },
            { 4.0625, 4.125, 4.0 },
            { 1.3125, 1.4375, 1.5 },
            { 1.9375, 1.875, 1.875 },
            { 1.8125, 1.75, 1.9375 },
            { 2.25, 2.1875, 2.375 },
            },
            new[] { 3.5, 6.4375, 12.9375, 10.625, 14.5625, 7.125, 2.375, 3.25, 3.0625, 3.9375 },
            new[] { 0.5954256873566374, 0.9994467994176051, 0.1620903510980512 }, 0.18017472188891467),
        // consistent15x8: 15 x 8, b = A x for x with three zero entries (sweep system 182 of tools/review/oracles/B26/nnls_systems.py)
        new NnlsRef("consistent15x8",
            new double[,]
            {
            { 0.49615467753908793, 7.3642098571986105, 7.672569998378043, 3.718566162053869, 8.607822570050807, 7.800909246571434, 8.255545247248282, 1.2776929456600128 },
            { 5.797087499185512, 9.845568857058325, 4.896497643121657, 7.491477417661359, 1.9369646378476435, 0.7806048531294374, 4.648378816298708, 9.356633917779911 },
            { 5.0842315271913385, 2.8704761316537484, 3.219336127361511, 9.547767070162367, 1.4584192882887936, 3.0207662465530416, 5.43028442039849, 0.7263572386043371 },
            { 5.922615789066537, 4.259501527866575, 4.204198207363631, 9.259904704443574, 4.846627045999949, 4.95070347500017, 5.548287369505007, 8.450704722029831 },
            { 5.650181423724401, 9.058100433856186, 7.929432654823976, 6.307176676732302, 1.3564456217745746, 2.74027263869264, 7.4649491396931165, 6.262154896501518 },
            { 1.1225354876230031, 5.339514780124067, 5.926957565138813, 1.9132986153426013, 9.193829578488735, 1.2817017838724332, 4.202752557286077, 2.890372614106289 },
            { 3.2743402098064367, 3.023977669577096, 6.731011109343996, 5.164935420539808, 2.525100192332932, 3.6751894889461214, 0.5432374146226127, 8.023178575025648 },
            { 7.254046086537499, 5.533959752280387, 6.825953918177273, 0.4613608792924262, 8.081850293787562, 9.180645396190817, 7.155880117701275, 5.637580139710147 },
            { 8.975145963606874, 1.7798994412124047, 4.139130055534204, 7.1014964016621605, 2.8894309627051085, 2.1758835491179527, 6.2902045837932254, 2.3738910298518734 },
            { 6.68062886913758, 6.6995334313749275, 5.764638196082295, 2.535988653806751, 3.528165013022856, 8.169392421959662, 7.455565065444388, 5.4221841373131054 },
            { 1.5791068959988086, 8.191146249599482, 1.666634663406522, 9.26286168562546, 9.823061545428047, 7.626909820274309, 4.241036477059483, 7.243105492194877 },
            { 1.6385700287708438, 8.253746885794245, 9.796408092382762, 8.836140923352605, 3.777738765913644, 9.890424414785658, 9.370380694849295, 0.5655691737041135 },
            { 7.566039647681103, 6.795919462474554, 5.719949524234615, 1.635722567846497, 0.7855478155597795, 1.0216898659115548, 9.3222100562793, 9.16372518014416 },
            { 5.997455571824037, 3.743703690923886, 3.873663440517603, 4.225254647949655, 6.662620400856529, 0.2652249605728807, 8.2908707892911, 3.7477278801704985 },
            { 8.776591830132286, 1.2315486901804873, 7.6911384947827255, 9.34413241477082, 0.4756406690078685, 1.4382538003466916, 0.6856851585354429, 7.857592488945575 },
            },
            new[] { 12.566173056170927, 11.205017503675908, 7.9575176733638635, 10.51140371462302, 13.97236786202825, 10.225048447732657, 8.919687637287998, 14.995877183635768, 11.344250167363898, 12.871768942477571, 7.788724843169493, 14.123886130035466, 13.079013827760946, 11.33827441667629, 11.999359243054421 },
            new[] { 0.5823852057016505, 0.2170679232908605, 0.8221154806133776, 0.0, 0.27317506300227384, 0.0, 0.24462407590620017, 0.0 }, 3.838074880629958e-15),
        // collinear25x4: 25 x 4, four columns equal to within 1e-7 (system 23 of tools/review/oracles/B26/nnls_harsh_systems.py);
        // the column that enters first has the largest dual, a numerically dependent one comes next (Lawson-Hanson step 6)
        new NnlsRef("collinear25x4",
            new double[,]
            {
            { 1.167037877593802, 1.16703791924612, 1.1670378768877914, 1.167037917015725 },
            { 3.8513560312038986, 3.85135606382179, 3.8513560159128244, 3.8513560143398093 },
            { 2.4431456453005453, 2.44314559842473, 2.44314564361004, 2.443145586162842 },
            { 1.6166053769934612, 1.6166054323352559, 1.6166053361971104, 1.6166054248771906 },
            { 4.441191440816066, 4.441191452345142, 4.441191368911916, 4.441191446622822 },
            { 3.054776554242937, 3.054776586510956, 3.0547765491161285, 3.0547766354902826 },
            { 4.380579007811983, 4.380579071905875, 4.380579047417924, 4.380579032734701 },
            { 0.33945693316671494, 0.33945696890191396, 0.33945696407481296, 0.33945699462148143 },
            { 1.0090324968823756, 1.0090324698941453, 1.0090324858981574, 1.0090324694723531 },
            { 0.1955159530260209, 0.19551599775745798, 0.19551594159688357, 0.1955159427558692 },
            { 3.0401905930077953, 3.0401905816548407, 3.040190535250413, 3.0401905432409313 },
            { 3.7385308531401606, 3.7385308830138015, 3.7385309189710734, 3.738530905993171 },
            { 1.6036352421847004, 1.6036351897791998, 1.6036351924758978, 1.6036351645650135 },
            { 1.0433924737337783, 1.043392430567753, 1.0433924741871237, 1.0433924837515525 },
            { 2.868731051533944, 2.868731096363183, 2.8687310591978568, 2.8687311187306244 },
            { 4.172440483453635, 4.172440489625736, 4.1724404979773455, 4.1724404333870995 },
            { 4.102562206305366, 4.102562186066424, 4.1025621549836435, 4.102562177027603 },
            { 4.950795784413283, 4.950795744190298, 4.950795715044233, 4.95079570495091 },
            { 2.1412761678521637, 2.1412762041681423, 2.141276155472361, 2.141276210082461 },
            { 1.7912432743657787, 1.7912432788232173, 1.7912433134579233, 1.7912432889937306 },
            { 2.650179587007133, 2.650179566650342, 2.6501795940124557, 2.6501796061066245 },
            { 0.5943579719775094, 0.5943580112571574, 0.5943579581286343, 0.5943579661200182 },
            { 4.140725866311494, 4.14072593972486, 4.14072586111798, 4.140725929603616 },
            { 1.7648134982920562, 1.7648135497722457, 1.7648135053679443, 1.7648135319003089 },
            { 0.8637742986361714, 0.8637742548292285, 0.8637742602303604, 0.8637742412526446 },
            },
            new[] { 2.6538525315059087, 8.75546722488246, 5.558284211964277, 3.677067092621124, 10.097552041194263, 6.948647455257713, 9.961613757580098, 0.7714232740766317, 2.2941886900455977, 0.44563031438814454, 6.914496018423256, 8.501181947929766, 3.6468942001757934, 2.3717209681877063, 6.525221501452413, 9.48924094920892, 9.330964492238184, 11.257770627921738, 4.869678494190553, 4.0754800194642264, 6.026464355576949, 1.3515719704224767, 9.416283949280889, 4.012814397107329, 1.964505577844615 },
            new[] { 0.0, 0.0, 2.2740958052033267, 0.0 }, 0.0059592339701557044)
    };

    private static IEnumerable<TestCaseData> AllCases() => References.Select(r => new TestCaseData(r).SetName($"SolveNnls_{r.Name}_MatchesScipy"));

    private static double[] Multiply(double[,] a, double[] x)
    {
        int m = a.GetLength(0), n = a.GetLength(1);
        var y = new double[m];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < n; j++)
                y[i] += a[i, j] * x[j];
        return y;
    }

    private static double ResidualNorm(double[,] a, double[] b, double[] x)
    {
        double[] fit = Multiply(a, x);
        return Math.Sqrt(fit.Zip(b, (f, v) => (f - v) * (f - v)).Sum());
    }

    [TestCaseSource(nameof(AllCases))]
    public void SolveNnls_ReachesTheScipyResidual(NnlsRef r)
    {
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        Assert.Multiple(() =>
        {
            Assert.That(x, Is.All.GreaterThanOrEqualTo(0.0), "non-negativity");
            Assert.That(ResidualNorm(r.A, r.B, x), Is.EqualTo(r.RNorm).Within(1e-9), "||Ax - b|| of scipy");
            Assert.That(ResidualNorm(r.A, r.B, x), Is.LessThanOrEqualTo(ResidualNorm(r.A, r.B, r.X) + 1e-9), "no worse than scipy's solution");
        });
    }

    [TestCase("signed")]
    [TestCase("noisy")]
    [TestCase("negb")]
    [TestCase("nearcollinear")]
    public void SolveNnls_UniqueSolution_EqualsScipy(string name)
    {
        var r = References.Single(c => c.Name == name);
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        Assert.That(x, Is.EqualTo(r.X).Within(1e-8));
    }

    [Test]
    public void SolveNnls_ConsistentSystem_ReachesTheRoundOffResidualOfScipy()
    {
        // b = A x exactly (up to round-off) with a unique solution that has three exact zeros. scipy (Householder QR updates)
        // returns ||Ax - b|| = 3.8e-15. The normal equations alone leave 5.8e-14 here (cond(A_p)^2 · eps); with the guarded
        // iterative refinement of the passive-set solve the residual is again at the round-off level.
        var r = References.Single(c => c.Name == "consistent15x8");
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        Assert.Multiple(() =>
        {
            Assert.That(ResidualNorm(r.A, r.B, x), Is.LessThan(2e-14), "||Ax - b||");
            Assert.That(x, Is.EqualTo(r.X).Within(1e-13), "unique solution of scipy");
        });
    }

    [Test]
    public void SolveNnls_NearlyDependentCandidate_IsRejectedAndTheNextCandidateEnters()
    {
        // Columns equal to within 1e-7: after the first column has entered, a numerically dependent column has the largest dual
        // (2e-10) but gets the coefficient 0 in the passive-set fit. Lawson & Hanson (1995, step 6) and scipy reject it (w = 0)
        // and take the next candidate; without that rule the same column is chosen again and again until the iteration limit
        // and the fit stays 5.8e-8 above scipy's residual.
        var r = References.Single(c => c.Name == "collinear25x4");
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        Assert.That(ResidualNorm(r.A, r.B, x), Is.EqualTo(r.RNorm).Within(1e-9));
    }

    [TestCase("rankdef")]
    [TestCase("wide")]
    public void SolveNnls_NonUniqueSolution_HasTheSameFittedValuesAsScipy(string name)
    {
        // Duplicated / zero columns (rankdef) and fewer equations than unknowns (wide): the minimiser x is not unique, A x is.
        var r = References.Single(c => c.Name == name);
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        Assert.That(Multiply(r.A, x), Is.EqualTo(Multiply(r.A, r.X)).Within(1e-8));
    }

    [TestCaseSource(nameof(AllCases))]
    public void SolveNnls_SatisfiesTheKktConditions(NnlsRef r)
    {
        // Lawson & Hanson (1995) Thm 23.4: x >= 0 is the NNLS solution iff w = A^T (b - A x) satisfies w_j <= 0 where x_j = 0
        // and w_j = 0 where x_j > 0.
        int m = r.A.GetLength(0), n = r.A.GetLength(1);
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, m, n, 1000);
        double[] fit = Multiply(r.A, x);
        for (int j = 0; j < n; j++)
        {
            double w = 0.0;
            for (int i = 0; i < m; i++)
                w += r.A[i, j] * (r.B[i] - fit[i]);
            if (x[j] > 0.0)
                Assert.That(w, Is.EqualTo(0.0).Within(1e-8), $"x[{j}] > 0 requires a zero gradient");
            else
                Assert.That(w, Is.LessThanOrEqualTo(1e-8), $"x[{j}] = 0 requires a non-positive gradient");
        }
    }

    [Test]
    public void DeconvoluteImmuneCells_NoisyPositiveSystem_FractionsAreTheNormalisedScipySolution()
    {
        // The public method: signature columns = columns of A, mixture = b; fractions = x / sum(x) of scipy's solution.
        var r = References.Single(c => c.Name == "noisy");
        int m = r.A.GetLength(0), n = r.A.GetLength(1);
        var signature = new Dictionary<string, IReadOnlyDictionary<string, double>>();
        for (int j = 0; j < n; j++)
            signature[$"cell{j}"] = Enumerable.Range(0, m).ToDictionary(i => $"g{i}", i => r.A[i, j]);
        var mixture = Enumerable.Range(0, m).ToDictionary(i => $"g{i}", i => r.B[i]);

        var result = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature);

        double total = r.X.Sum();
        Assert.Multiple(() =>
        {
            for (int j = 0; j < n; j++)
                Assert.That(result.CellFractions[$"cell{j}"], Is.EqualTo(r.X[j] / total).Within(1e-9), $"cell{j}");
            Assert.That(result.OverlappingGenes, Is.EqualTo(m));
            Assert.That(result.CellFractions.Values.Sum(), Is.EqualTo(1.0).Within(1e-12));
            Assert.That(result.Correlation, Is.GreaterThan(0.99), "the mixture was planted from the signature");
        });
    }

    [Test]
    public void DeconvoluteImmuneCells_RowOrderOfTheMixtureDoesNotChangeTheFractions()
    {
        var r = References.Single(c => c.Name == "noisy");
        int m = r.A.GetLength(0), n = r.A.GetLength(1);
        var signature = new Dictionary<string, IReadOnlyDictionary<string, double>>();
        for (int j = 0; j < n; j++)
            signature[$"cell{j}"] = Enumerable.Range(0, m).ToDictionary(i => $"g{i}", i => r.A[i, j]);
        var mixture = Enumerable.Range(0, m).ToDictionary(i => $"g{i}", i => r.B[i]);
        var reversed = mixture.Reverse().ToDictionary(kv => kv.Key, kv => kv.Value);

        var a = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature);
        var b = ImmuneAnalyzer.DeconvoluteImmuneCells(reversed, signature);
        foreach (string cell in signature.Keys)
            Assert.That(b.CellFractions[cell], Is.EqualTo(a.CellFractions[cell]).Within(1e-9));
    }

    [Test]
    public void ComputePearsonCorrelation_IsTheCanonicalStatisticsHelperCorrelation_WithZeroForUndefined()
    {
        double[] x = { 3.5, -1.25, 8.0, 0.5, 2.75, 9.125 };
        double[] y = { 1.0, 4.5, -2.0, 7.25, 3.0, -0.5 };
        Assert.That(ImmuneAnalyzer.ComputePearsonCorrelation(x, y), Is.EqualTo(StatisticsHelper.PearsonCorrelation(x, y)));
        Assert.That(ImmuneAnalyzer.ComputePearsonCorrelation(new[] { 2.0, 2.0, 2.0 }, new[] { 1.0, 2.0, 3.0 }), Is.EqualTo(0.0));
    }
}
