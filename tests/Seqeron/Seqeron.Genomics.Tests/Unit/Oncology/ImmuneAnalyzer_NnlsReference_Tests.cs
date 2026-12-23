// ONCO-IMMUNE-001 — the NNLS solver behind DeconvoluteImmuneCells (ImmuneAnalyzer.SolveNnls = the canonical Householder-QR
// Lawson–Hanson solver OncologyAnalyzer.SolveNonNegativeLeastSquares) against scipy.optimize.nnls (SciPy 1.18.1; the same
// algorithm, Lawson & Hanson 1974/1995 ch. 23), on
//   * the small systems of tools/review/oracles/B26/nnls_unit_cases.py (entries are multiples of 1/4 — 1/16 for the nearly
//     collinear case — exact in binary), one random system of nnls_systems.py and one harsh system of nnls_harsh_systems.py (both
//     printed with 17 significant digits, so every entry round-trips exactly);
//   * the 60 harsh near-collinear systems (columns equal to within 1e-6 / 1e-7 / 1e-8) and the 280 random systems of seven kinds
//     of those oracles, embedded as TestData/Oncology/nnls_scipy_{harsh,random}_systems.txt.gz (written by
//     tools/review/oracles/B26/nnls_testdata.py, 17 significant digits);
//   * 12 synthetic mixtures of the bundled 1296 x 17 ABIS-Seq matrix (nnls_abis_mixtures.py; the right-hand sides are rebuilt here
//     from the LCG of cibersort_mixtures.py, so only scipy's x and residual norm are embedded);
//   * the KKT optimality conditions of Lawson & Hanson (1995, Thm 23.4).
// The tolerances are about ten times the worst deviations observed on these 360 systems (recorded in the WP2 section of
// docs/Evidence/ONCO-IMMUNE-001-Evidence.md); every failing assertion prints the observed value. The result of the solver does not
// depend on the units of the data: A and b scaled together by 1e-12 or 1e12 give the scipy solution again (the earlier
// Cholesky/normal-equations solver used absolute tolerances of 1e-15 and returned x = 0 for data of about 1e-9).

using System.Globalization;
using System.IO.Compression;
using System.Text;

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

    // ---- embedded scipy systems: 60 harsh near-collinear + 280 random of seven kinds ----

    private const string HarshResource = "Seqeron.Genomics.Tests.TestData.Oncology.nnls_scipy_harsh_systems.txt.gz";
    private const string RandomResource = "Seqeron.Genomics.Tests.TestData.Oncology.nnls_scipy_random_systems.txt.gz";

    private static readonly Lazy<IReadOnlyList<NnlsRef>> HarshSystems = new(() => LoadSystems(HarshResource));
    private static readonly Lazy<IReadOnlyList<NnlsRef>> RandomSystems = new(() => LoadSystems(RandomResource));

    private static IReadOnlyList<NnlsRef> LoadSystems(string resource)
    {
        using Stream raw = typeof(ImmuneAnalyzer_NnlsReference_Tests).Assembly.GetManifestResourceStream(resource)
                           ?? throw new InvalidOperationException($"embedded resource {resource} not found");
        using var gz = new GZipStream(raw, CompressionMode.Decompress);
        using var reader = new StreamReader(gz, Encoding.ASCII);
        var systems = new List<NnlsRef>();
        while (reader.ReadLine() is { } line)
        {
            if (!line.StartsWith("SYSTEM ", StringComparison.Ordinal))
                continue;
            string[] head = line.Split(' ');   // SYSTEM <id> <kind> <m> <n>
            int m = int.Parse(head[3], CultureInfo.InvariantCulture), n = int.Parse(head[4], CultureInfo.InvariantCulture);
            var a = new double[m, n];
            for (int i = 0; i < m; i++)
            {
                double[] row = ParseRow(reader.ReadLine()!);
                for (int j = 0; j < n; j++)
                    a[i, j] = row[j];
            }

            double[] b = ParseRow(reader.ReadLine()!);
            double[] x = ParseRow(reader.ReadLine()!);
            double rnorm = double.Parse(reader.ReadLine()!.Split(' ')[1], CultureInfo.InvariantCulture);
            systems.Add(new NnlsRef($"{head[2]}#{head[1]}", a, b, x, rnorm));
        }

        return systems;
    }

    private static double[] ParseRow(string line) =>
        line.Split(' ', StringSplitOptions.RemoveEmptyEntries).Select(t => double.Parse(t, CultureInfo.InvariantCulture)).ToArray();

    // ---- helpers ----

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

    private static double Norm(IEnumerable<double> v) => Math.Sqrt(v.Sum(t => t * t));

    private static double[,] Scale(double[,] a, double scale)
    {
        int m = a.GetLength(0), n = a.GetLength(1);
        var s = new double[m, n];
        for (int i = 0; i < m; i++)
            for (int j = 0; j < n; j++)
                s[i, j] = a[i, j] * scale;
        return s;
    }

    /// <summary>Systems with duplicated / zero columns or fewer equations than unknowns: x is not unique, A·x is.</summary>
    private static bool IsNonUnique(string name) => name.StartsWith("rankdef", StringComparison.Ordinal) || name.StartsWith("wide", StringComparison.Ordinal);

    private readonly record struct Deviation(double Residual, double Solution, double Kkt, double MinX);

    private readonly record struct Tolerance(double Residual, double Solution, double Kkt, double IllConditionedSolution);

    private static double MaxAbsDifference(IReadOnlyList<double> actual, IReadOnlyList<double> expected)
        => Enumerable.Range(0, expected.Count).Max(i => Math.Abs(actual[i] - expected[i]));

    /// <summary>Asserts deviation &lt;= tolerance and prints the observed value, so that the tolerance can be re-derived from the log.</summary>
    private static void AssertDeviation(string what, double deviation, double tolerance)
    {
        TestContext.Out.WriteLine($"observed {what}: {deviation:E2} (tolerance {tolerance:E0})");
        Assert.That(deviation, Is.LessThanOrEqualTo(tolerance), what);
    }

    /// <summary>
    /// Solves (scale·A) x = scale·b and compares with scipy's solution of the unscaled system (x is unchanged by a common scaling).
    /// Residual: |‖A_s x − b_s‖/scale − rnorm_scipy| / ‖b‖. Solution: max |x − x_scipy| / max(1, ‖x_scipy‖∞) for a unique minimiser,
    /// else max |A_s x/scale − A x_scipy| / ‖b‖ (the fitted values). KKT: the largest violation of w ≤ 0 (x_j = 0) / w = 0 (x_j &gt; 0)
    /// of w = A_sᵀ(b_s − A_s x), per column normalised by ‖A_s,j‖·‖b_s‖.
    /// </summary>
    private static Deviation Measure(NnlsRef r, double scale)
    {
        int m = r.A.GetLength(0), n = r.A.GetLength(1);
        double[,] a = Scale(r.A, scale);
        double[] b = r.B.Select(v => v * scale).ToArray();
        double[] x = ImmuneAnalyzer.SolveNnls(a, b, m, n, 1000);
        double bNorm = Norm(r.B);
        if (bNorm == 0.0)
            bNorm = 1.0; // b = 0 (a planted solution of all zeros): x = 0 and the residual 0 — compare absolutely

        double residual = Math.Abs(ResidualNorm(a, b, x) / scale - r.RNorm) / bNorm;

        double solution;
        if (IsNonUnique(r.Name))
        {
            double[] fit = Multiply(a, x), reference = Multiply(r.A, r.X);
            solution = Enumerable.Range(0, m).Max(i => Math.Abs(fit[i] / scale - reference[i])) / bNorm;
        }
        else
        {
            double xScale = Math.Max(1.0, r.X.Max(v => Math.Abs(v)));
            solution = Enumerable.Range(0, n).Max(j => Math.Abs(x[j] - r.X[j])) / xScale;
        }

        double[] fitted = Multiply(a, x);
        double bScaledNorm = Norm(b);
        double kkt = 0.0;
        for (int j = 0; j < n; j++)
        {
            double w = 0.0, columnNorm = 0.0;
            for (int i = 0; i < m; i++)
            {
                w += a[i, j] * (b[i] - fitted[i]);
                columnNorm += a[i, j] * a[i, j];
            }

            double denominator = Math.Sqrt(columnNorm) * bScaledNorm;
            if (denominator == 0.0)
                continue;
            kkt = Math.Max(kkt, x[j] > 0.0 ? Math.Abs(w) / denominator : w / denominator);
        }

        return new Deviation(residual, solution, kkt, x.Min());
    }

    private static void AssertMatchScipy(IReadOnlyList<NnlsRef> systems, double scale, Tolerance tol)
    {
        var failures = new List<string>();
        var worstByKind = new SortedDictionary<string, Deviation>(StringComparer.Ordinal);
        foreach (NnlsRef r in systems)
        {
            Deviation d = Measure(r, scale);
            string kind = r.Name.Split('#')[0];
            double solutionTolerance = kind == "illcond" ? tol.IllConditionedSolution : tol.Solution;
            worstByKind[kind] = worstByKind.TryGetValue(kind, out Deviation w)
                ? new Deviation(Math.Max(w.Residual, d.Residual), Math.Max(w.Solution, d.Solution), Math.Max(w.Kkt, d.Kkt), Math.Min(w.MinX, d.MinX))
                : d;
            if (!(d.MinX >= 0.0 && d.Residual <= tol.Residual && d.Solution <= solutionTolerance && d.Kkt <= tol.Kkt))
                failures.Add($"{r.Name}: residual {d.Residual:E2}, solution {d.Solution:E2}, KKT {d.Kkt:E2}, min x {d.MinX:E2}");
        }

        TestContext.Out.WriteLine($"{systems.Count} systems at scale {scale:E0}; worst deviation from scipy per kind:");
        foreach ((string kind, Deviation w) in worstByKind)
            TestContext.Out.WriteLine($"  {kind,-14} residual {w.Residual:E2}  solution {w.Solution:E2}  KKT {w.Kkt:E2}  min x {w.MinX:E2}");
        Assert.That(failures, Is.Empty, $"{failures.Count} of {systems.Count} systems deviate from scipy beyond {tol}:\n" + string.Join("\n", failures));
    }

    // Worst deviations observed over the 8 small, 60 harsh, 280 random and 12 ABIS systems at the scales 1, 1e-12 and 1e12 (WP2 section of
    // docs/Evidence/ONCO-IMMUNE-001-Evidence.md): residual 9.4e-16, KKT 2.3e-15, solution 4.3e-15 — and, for the random kind "illcond"
    // (columns equal to within 1e-4, cond(A) ~ 1e5..1e6, so cond * eps ~ 1e-10), solution 1.7e-10. Each tolerance is about ten times the
    // worst observed value, rounded up. The earlier normal-equations solver deviated by 2e-9 (residual), 1.0 (solution: another support),
    // 6e-13 (KKT) on the harsh set and by 4.5e-6 (solution) on "illcond" at scale 1, and by up to 1.0 in all three at scale 1e-12.
    private static readonly Tolerance ScipyTolerance = new(Residual: 1e-14, Solution: 5e-14, Kkt: 3e-14, IllConditionedSolution: 2e-9);

    [TestCaseSource(nameof(AllCases))]
    public void SolveNnls_SmallSystem_MatchesScipyResidualSolutionAndKkt(NnlsRef r)
    {
        // Residual norm, the solution (fitted values for the rank-deficient / wide systems), x >= 0 and the KKT conditions of Lawson &
        // Hanson (1995, Thm 23.4: w = A^T (b - A x) <= 0 where x_j = 0 and w_j = 0 where x_j > 0), all against scipy.optimize.nnls.
        AssertMatchScipy(new[] { r }, 1.0, ScipyTolerance);
    }

    [Test]
    public void SolveNnls_280RandomSystemsOfSevenKinds_MatchScipy()
    {
        // full (planted solution with exact zeros), noisy, signed (negative unconstrained solution), rank-deficient (duplicated and zero
        // columns), wide (fewer equations than unknowns), ill-conditioned (columns equal to within 1e-4) and negative rhs (solution 0).
        Assert.That(RandomSystems.Value, Has.Count.EqualTo(280));
        AssertMatchScipy(RandomSystems.Value, 1.0, ScipyTolerance);
    }

    [Test]
    public void SolveNnls_60HarshNearCollinearSystems_MatchScipy()
    {
        // Columns equal to within 1e-6 / 1e-7 / 1e-8 (condition number up to ~1e8): the earlier normal-equations solver returned
        // residuals up to 7.6e-8 above scipy's here (6 of the 60 systems); the QR solver reaches scipy's residual on all of them.
        Assert.That(HarshSystems.Value, Has.Count.EqualTo(60));
        AssertMatchScipy(HarshSystems.Value, 1.0, ScipyTolerance);
    }

    [TestCase("signed")]
    [TestCase("noisy")]
    [TestCase("negb")]
    [TestCase("nearcollinear")]
    public void SolveNnls_UniqueSolution_EqualsScipy(string name)
    {
        var r = References.Single(c => c.Name == name);
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        AssertDeviation("max |x - x_scipy|", MaxAbsDifference(x, r.X), 5e-14);   // observed <= 3.9e-15 (nearcollinear)
    }

    [Test]
    public void SolveNnls_ConsistentSystem_ReachesTheRoundOffResidualOfScipy()
    {
        // b = A x exactly (up to round-off) with a unique solution that has three exact zeros. scipy (Householder QR updates)
        // returns ||Ax - b|| = 3.8e-15; the canonical QR solver is the same algorithm and stays at the round-off level (the
        // earlier normal equations alone left 5.8e-14 here, cond(A_p)^2 * eps).
        var r = References.Single(c => c.Name == "consistent15x8");
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        Assert.Multiple(() =>
        {
            AssertDeviation("||Ax - b||", ResidualNorm(r.A, r.B, x), 2e-14);   // scipy 3.8e-15
            AssertDeviation("max |x - x_scipy|", MaxAbsDifference(x, r.X), 5e-14);
        });
    }

    [Test]
    public void SolveNnls_NearlyDependentCandidate_IsRejectedAndTheNextCandidateEnters()
    {
        // Columns equal to within 1e-7: after the first column has entered, a numerically dependent column has the largest dual
        // (2e-10) but would get the coefficient 0 in the passive-set fit. Lawson & Hanson (1995, step 6) and scipy reject it (w = 0)
        // and take the next candidate; without that rule the same column is chosen again and again until the iteration limit and
        // the fit stays 5.8e-8 above scipy's residual (the first Cholesky solver; the canonical solver has the rule).
        var r = References.Single(c => c.Name == "collinear25x4");
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        AssertDeviation("| ||Ax - b|| - rnorm_scipy |", Math.Abs(ResidualNorm(r.A, r.B, x) - r.RNorm), 5e-15);   // observed 3.4e-16
    }

    [TestCase("rankdef")]
    [TestCase("wide")]
    public void SolveNnls_NonUniqueSolution_HasTheSameFittedValuesAsScipy(string name)
    {
        // Duplicated / zero columns (rankdef) and fewer equations than unknowns (wide): the minimiser x is not unique, A x is.
        var r = References.Single(c => c.Name == name);
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), 1000);
        AssertDeviation("max |A x - A x_scipy|", MaxAbsDifference(Multiply(r.A, x), Multiply(r.A, r.X)), 1e-13);
    }

    // ---- scale equivariance: no tolerance in absolute units (the Cholesky solver returned x = 0 for data of about 1e-9) ----

    [TestCase(1e-12)]
    [TestCase(1e-9)]
    [TestCase(1e9)]
    [TestCase(1e12)]
    public void SolveNnls_ScaledIdentity_ReturnsTheRatioAtAnyScale(double scale)
    {
        // A = scale * I3, b = scale * (1, 0.5, 2)  =>  x = (1, 0.5, 2) (hand-derived). Dual at x = 0: w = A^T b = scale^2 * (1, 0.5, 2),
        // which is 1e-18..2e-18 for scale = 1e-9 — below the former absolute stopping tolerance 1e-15, which returned x = 0.
        double[] ratio = { 1.0, 0.5, 2.0 };
        var a = new double[3, 3];
        for (int i = 0; i < 3; i++)
            a[i, i] = scale;
        double[] b = ratio.Select(v => v * scale).ToArray();

        double[] x = ImmuneAnalyzer.SolveNnls(a, b, 3, 3, 1000);

        AssertDeviation("max |x - (1, 0.5, 2)|", MaxAbsDifference(x, ratio), 1e-14);
    }

    private const double SmallScaleTolerance = 2e-14;   // observed 1.1e-15

    [TestCase(1e-12)]
    [TestCase(1e12)]
    public void SolveNnls_SmallSystems_MatrixAndRhsScaledTogether_GiveTheSolutionOfTheUnscaledSystem(double scale)
    {
        // x is unchanged when A and b are multiplied by the same factor (relative to max(1, ||x||inf); the fitted values for rank-deficient / wide
        // systems, whose minimiser is not unique).
        var failures = new List<string>();
        double worst = 0.0;
        foreach (NnlsRef r in References)
        {
            int m = r.A.GetLength(0), n = r.A.GetLength(1);
            double[] x1 = ImmuneAnalyzer.SolveNnls(r.A, r.B, m, n, 1000);
            double[,] a = Scale(r.A, scale);
            double[] xs = ImmuneAnalyzer.SolveNnls(a, r.B.Select(v => v * scale).ToArray(), m, n, 1000);

            double deviation;
            if (IsNonUnique(r.Name))
            {
                double[] fit1 = Multiply(r.A, x1), fits = Multiply(a, xs);
                deviation = Enumerable.Range(0, m).Max(i => Math.Abs(fits[i] / scale - fit1[i])) / Norm(r.B);
            }
            else
            {
                deviation = Enumerable.Range(0, n).Max(j => Math.Abs(xs[j] - x1[j])) / Math.Max(1.0, x1.Max(v => Math.Abs(v)));
            }

            worst = Math.Max(worst, deviation);
            if (!(deviation <= SmallScaleTolerance))
                failures.Add($"{r.Name}: {deviation:E2}");
        }

        TestContext.Out.WriteLine($"observed worst deviation at scale {scale:E0}: {worst:E2} (tolerance {SmallScaleTolerance:E0})");

        Assert.That(failures, Is.Empty, "scale " + scale.ToString("E0", CultureInfo.InvariantCulture) + ": " + string.Join("; ", failures));
    }

    [TestCase(1e-12)]
    [TestCase(1e12)]
    public void SolveNnls_280RandomSystems_ScaledTogether_StillMatchScipy(double scale)
        => AssertMatchScipy(RandomSystems.Value, scale, ScipyTolerance);

    [TestCase(1e-12)]
    [TestCase(1e12)]
    public void SolveNnls_60HarshSystems_ScaledTogether_StillMatchScipy(double scale)
        => AssertMatchScipy(HarshSystems.Value, scale, ScipyTolerance);

    // ---- the 1296 x 17 ABIS-Seq matrix (cond(A) = 214): 12 synthetic mixtures vs scipy ----

    /// <summary>
    /// A mixture of tools/review/oracles/B26/cibersort_mixtures.py: b_g = round_1/1024((A f)_g * (1 + noise * (u_g - 0.5))), u_g the 31-bit
    /// LCG of <paramref name="Seed"/> in matrix row order; a null fraction table means 1/17 for every cell type. X and RNorm are scipy's
    /// solution and residual norm (tools/review/oracles/B26/nnls_abis_mixtures.py, scipy 1.18.1).
    /// </summary>
    private sealed record AbisMixture(string Name, Dictionary<string, double>? Fractions, double Noise, long Seed, double[] X, double RNorm);

    private static readonly AbisMixture[] AbisMixtures =
    {
        new("M01_NK_MonoC", new() { ["NK"] = 0.6, ["Monocytes C"] = 0.4 }, 0.0, 1,
            new[] { 0.4000000407751298, 0.599999960445266, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.7640420987362934e-07, 0.0, 0.0, 0.0, 0.0, 0.0 },
            0.00888060012156125),
        new("M02_three", new() { ["T CD8 Memory"] = 0.5, ["B Naive"] = 0.3, ["Monocytes C"] = 0.2 }, 0.0, 2,
            new[] { 0.19999998430275828, 5.4156687743129106e-08, 0.49999990438741065, 0.0, 0.0, 0.30000001676031623, 0.0, 4.5417903513271885e-08, 0.0, 0.0, 4.629048938930769e-08, 0.0, 7.917681880977455e-08, 5.7968531445657194e-08, 5.032696372219656e-09, 6.293305549116476e-10, 0.0 },
            0.009689398552330376),
        new("M03_noise10", new() { ["NK"] = 0.5, ["T CD4 Naive"] = 0.3, ["Neutrophils LD"] = 0.2 }, 0.1, 3,
            new[] { 0.0, 0.5029605029373919, 0.0, 0.2907298153487398, 0.009496531275412244, 0.0, 0.0, 0.0, 0.0, 0.19939376620474614, 0.0, 8.386590525201805e-05, 0.0001024319882712708, 0.0, 0.0, 0.0, 0.0 },
            38.47477714591142),
        new("M04_noise30", new() { ["B Memory"] = 0.4, ["T CD8 Naive"] = 0.35, ["mDCs"] = 0.25 }, 0.3, 4,
            new[] { 0.0, 0.0, 0.0, 0.0, 0.3635967039102932, 0.009045685084287975, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.003696750476514086, 0.3950306211641819, 0.24145454685986556, 0.0, 0.00018913378396460013 },
            179.1244610300624),
        new("M05_pbmc_like", new() { ["T CD4 Naive"] = 0.25, ["T CD4 Memory"] = 0.2, ["T CD8 Naive"] = 0.1, ["T CD8 Memory"] = 0.1, ["NK"] = 0.1, ["B Naive"] = 0.06, ["B Memory"] = 0.04, ["Monocytes C"] = 0.12, ["Monocytes NC+I"] = 0.03 }, 0.15, 5,
            new[] { 0.11580415974239487, 0.0970131625602747, 0.10544400848170826, 0.22514193421483378, 0.11354834894711123, 0.06084397078305081, 0.21639054017188436, 0.0, 0.0, 0.00017134319718268946, 0.0005067256668479434, 0.0002757038564823056, 0.031013298300890446, 0.03861685729666185, 0.00020925732426157494, 0.0, 0.0 },
            47.916970649683755),
        new("M06_all17", null, 0.2, 6,
            new[] { 0.05274376531436829, 0.0619842936586471, 0.05984999715583183, 0.07077678434542234, 0.055413270626233954, 0.0458208217503868, 0.05018985783626125, 0.060173191921388286, 0.0564514647652605, 0.05706587943418784, 0.05777710880135701, 0.061461786313729026, 0.05596875312018917, 0.07645195278825133, 0.061658015589791906, 0.055980974690419134, 0.05842456048265365 },
            158.87112148427929),
        new("M07_plasmablast", new() { ["Plasmablasts"] = 0.9, ["B Naive"] = 0.1 }, 0.05, 7,
            new[] { 0.0, 0.0, 0.0, 0.0, 0.0, 0.08197526966211749, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.022949396275588414, 0.0, 0.0008735665034965023, 0.9082264017444015 },
            443.35316495859985),
        new("M08_gd_MAIT", new() { ["T gd Vd2"] = 0.4, ["MAIT"] = 0.3, ["T gd non-Vd2"] = 0.3 }, 0.25, 8,
            new[] { 0.00014319279929221393, 0.0, 0.0396004009061636, 0.0, 0.0, 4.408483917539468e-05, 0.0, 0.32749219037399674, 0.4173002884534486, 0.0008161244228458373, 0.26785720964010906, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
            209.66260476564798),
        new("M09_baso_pdc", new() { ["Basophils LD"] = 0.7, ["pDCs"] = 0.3 }, 0.4, 9,
            new[] { 0.0, 0.0, 0.0, 0.004385819322473191, 0.0003387891312979792, 0.0, 0.0, 0.0, 7.803302790188117e-05, 0.0010024000022030514, 0.0, 0.6255271686241513, 0.0, 0.0, 0.0, 0.3033717698049385, 2.6957604578741343e-06 },
            159.20992410291382),
        new("M10_pure_noise", new() { ["T CD4 Memory"] = 1.0 }, 0.6, 10,
            new[] { 0.0, 0.0016455021176552335, 0.0, 0.0, 0.004002485926796695, 0.0, 0.9647720899404213, 0.00712249013002469, 0.0, 0.0, 0.0, 0.00040383437097497475, 0.0, 0.0, 0.0035441947200797502, 0.000410387909940319, 3.839062733822183e-06 },
            275.1388262896968),
        new("M11_four", new() { ["Monocytes NC+I"] = 0.4, ["mDCs"] = 0.3, ["NK"] = 0.2, ["pDCs"] = 0.1 }, 0.2, 11,
            new[] { 0.0019743109970130584, 0.1905120672670694, 0.0, 0.0, 0.00523048739887249, 0.0, 0.0, 0.0, 0.0, 0.00045853854225091326, 0.0006164297018072842, 0.000546198530753032, 0.42513132860844594, 0.0, 0.2907078831330722, 0.09620538368622907, 4.333010122166186e-06 },
            179.64245480806355),
        new("M12_tpm_scale", new() { ["NK"] = 0.3, ["T CD8 Memory"] = 0.3, ["B Naive"] = 0.2, ["Neutrophils LD"] = 0.2 }, 0.1, 12,
            new[] { 0.0, 0.3009310731763762, 0.29692088186142906, 0.0, 0.0, 0.19762586307017163, 0.002460070700747906, 0.002173519974705046, 0.0, 0.1986954169147179, 0.0, 2.4848848450969185e-06, 0.0, 0.0001373675774703353, 4.6952388690385454e-05, 0.0, 0.0 },
            51.07627800923316),
    };

    private static IReadOnlyList<NnlsRef> BuildAbisSystems()
    {
        var abis = ImmuneAnalyzer.LoadBundledAbisSignatureMatrix();
        string[] cells = abis.Keys.ToArray();
        string[] genes = abis[cells[0]].Keys.ToArray();
        var a = new double[genes.Length, cells.Length];
        for (int j = 0; j < cells.Length; j++)
            for (int g = 0; g < genes.Length; g++)
                a[g, j] = abis[cells[j]][genes[g]];

        var systems = new List<NnlsRef>();
        foreach (AbisMixture mix in AbisMixtures)
        {
            double[] f = new double[cells.Length];
            for (int j = 0; j < cells.Length; j++)
                f[j] = mix.Fractions is null ? 1.0 / cells.Length : mix.Fractions.GetValueOrDefault(cells[j]);

            var u = new ReferenceLcg(mix.Seed);
            var b = new double[genes.Length];
            for (int g = 0; g < genes.Length; g++)
            {
                double clean = 0.0;
                for (int j = 0; j < cells.Length; j++)
                    clean += a[g, j] * f[j];
                b[g] = Math.Round(clean * (1.0 + mix.Noise * (u.Next() - 0.5)) * 1024.0) / 1024.0;
            }

            systems.Add(new NnlsRef($"abis#{mix.Name}", a, b, mix.X, mix.RNorm));
        }

        return systems;
    }

    [TestCase(1.0)]
    [TestCase(1e-12)]
    [TestCase(1e12)]
    public void SolveNnls_12AbisMixtures_MatchScipy(double scale)
    {
        // Planted exact and noisy (up to 60 %) mixtures on the real matrix: up to 17 positive coefficients, i.e. 17 inner iterations.
        var systems = BuildAbisSystems();
        Assert.That(systems, Has.Count.EqualTo(12));
        AssertMatchScipy(systems, scale, ScipyTolerance);
    }

    // ---- inner-iteration limit: nnls.f ITMAX; the canonical solver throws at the limit (reference MODE = 3) ----

    [Test]
    public void SolveNnls_IterationLimitBelowTheNeededIterations_Throws()
    {
        // The noisy 9 x 4 system has three positive coefficients and needs exactly three inner iterations (one per entering column,
        // no step back: scipy.optimize.nnls raises for maxiter = 3 and succeeds for maxiter = 4, i.e. needs 3 iterations; nnls.f tests
        // ITER .GT. ITMAX). The earlier solver returned the partial result of the first iterations silently.
        var r = References.Single(c => c.Name == "noisy");
        int m = r.A.GetLength(0), n = r.A.GetLength(1);

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidOperationException>(() => ImmuneAnalyzer.SolveNnls(r.A, r.B, m, n, 2));
            Assert.Throws<InvalidOperationException>(() => ImmuneAnalyzer.SolveNnls(r.A, r.B, m, n, 1));
            AssertDeviation("max |x - x_scipy| at the limit 3", MaxAbsDifference(ImmuneAnalyzer.SolveNnls(r.A, r.B, m, n, 3), r.X), 2e-14);   // observed 1.3e-15
        });
    }

    [TestCase(0)]
    [TestCase(-7)]
    public void SolveNnls_NonPositiveIterationLimit_SelectsTheReferenceDefaultOfThreeN(int limit)
    {
        var r = References.Single(c => c.Name == "noisy");
        double[] x = ImmuneAnalyzer.SolveNnls(r.A, r.B, r.A.GetLength(0), r.A.GetLength(1), limit);
        AssertDeviation("max |x - x_scipy|", MaxAbsDifference(x, r.X), 5e-14);
    }

    [Test]
    public void SolveNnls_InvalidArguments_Throw()
    {
        var a = new double[,] { { 1, 0 }, { 0, 1 }, { 1, 1 } };
        var b = new double[] { 1, 2, 3 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => ImmuneAnalyzer.SolveNnls(null!, b, 3, 2, 10));
            Assert.Throws<ArgumentNullException>(() => ImmuneAnalyzer.SolveNnls(a, null!, 3, 2, 10));
            Assert.Throws<ArgumentException>(() => ImmuneAnalyzer.SolveNnls(a, b, 2, 2, 10), "nRows does not match the matrix");
            Assert.Throws<ArgumentException>(() => ImmuneAnalyzer.SolveNnls(a, b, 3, 3, 10), "nCols does not match the matrix");
            Assert.Throws<ArgumentException>(() => ImmuneAnalyzer.SolveNnls(a, new double[] { 1, 2 }, 3, 2, 10), "rhs length");
            Assert.Throws<ArgumentException>(() => ImmuneAnalyzer.SolveNnls(new double[0, 0], Array.Empty<double>(), 0, 0, 10), "empty");
        });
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
                AssertDeviation($"cell{j} fraction", Math.Abs(result.CellFractions[$"cell{j}"] - r.X[j] / total), 5e-15);   // observed <= 4.4e-16
            Assert.That(result.OverlappingGenes, Is.EqualTo(m));
            AssertDeviation("|sum of fractions - 1|", Math.Abs(result.CellFractions.Values.Sum() - 1.0), SumTolerance);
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
        AssertDeviation("max fraction difference between row orders",
            signature.Keys.Max(cell => Math.Abs(b.CellFractions[cell] - a.CellFractions[cell])), 5e-15);   // observed 0 (bit-identical)
    }

    // ---- DeconvoluteImmuneCells: units of the profile and the signature, iteration limit ----

    /// <summary>The normalised fractions are x_j / sum(x); the sum of at most 22 terms each rounded to 1.1e-16 (n * eps = 2.4e-15; observed 2.2e-16).</summary>
    private const double SumTolerance = 1e-14;

    private static (Dictionary<string, double> Mixture, Dictionary<string, IReadOnlyDictionary<string, double>> Signature) Build(NnlsRef r, double scale)
    {
        int m = r.A.GetLength(0), n = r.A.GetLength(1);
        var signature = new Dictionary<string, IReadOnlyDictionary<string, double>>();
        for (int j = 0; j < n; j++)
            signature[$"cell{j}"] = Enumerable.Range(0, m).ToDictionary(i => $"g{i}", i => r.A[i, j] * scale);
        return (Enumerable.Range(0, m).ToDictionary(i => $"g{i}", i => r.B[i] * scale), signature);
    }

    private const double ScaledFractionTolerance = 3e-14;   // observed 2.3e-15

    [TestCase("noisy", 1e-9)]
    [TestCase("noisy", 1e-12)]
    [TestCase("noisy", 1e9)]
    [TestCase("noisy", 1e12)]
    [TestCase("consistent15x8", 1e-9)]
    [TestCase("consistent15x8", 1e-12)]
    [TestCase("consistent15x8", 1e12)]
    [TestCase("nearcollinear", 1e-9)]
    [TestCase("nearcollinear", 1e12)]
    public void DeconvoluteImmuneCells_ProfileAndSignatureScaledTogether_GiveTheSameFractions(string name, double scale)
    {
        // The fractions (and the scale-free correlation) do not depend on the units of the data; RMSE is in the units of the profile.
        // The earlier Cholesky solver stopped at an absolute dual of 1e-15: at 1e-9 it returned x = 0, i.e. every fraction 0.
        var r = References.Single(c => c.Name == name);
        var (mixture1, signature1) = Build(r, 1.0);
        var (mixtureS, signatureS) = Build(r, scale);

        var reference = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture1, signature1);
        var scaled = ImmuneAnalyzer.DeconvoluteImmuneCells(mixtureS, signatureS);

        Assert.Multiple(() =>
        {
            AssertDeviation("|sum of the unscaled fractions - 1|", Math.Abs(reference.CellFractions.Values.Sum() - 1.0), SumTolerance);
            AssertDeviation("max fraction difference", signature1.Keys.Max(cell => Math.Abs(scaled.CellFractions[cell] - reference.CellFractions[cell])), ScaledFractionTolerance);
            AssertDeviation("correlation difference", Math.Abs(scaled.Correlation - reference.Correlation), ScaledFractionTolerance);
            AssertDeviation("relative RMSE difference (RMSE in the units of the profile)",
                Math.Abs(scaled.Rmse / scale - reference.Rmse) / Math.Max(1.0, reference.Rmse), ScaledFractionTolerance);
            Assert.That(scaled.OverlappingGenes, Is.EqualTo(reference.OverlappingGenes));
        });
    }

    [TestCase(1.0)]
    [TestCase(1e-9)]
    [TestCase(1e-12)]
    [TestCase(1e12)]
    public void DeconvoluteImmuneCells_ThreeSingleGeneCellTypes_HandDerivedFractionsAtAnyScale(double scale)
    {
        // Cell type c_j has expression `scale` in gene g_j only; the mixture is scale * (1, 0.5, 2). NNLS: f = (1, 0.5, 2), normalised
        // (1, 0.5, 2) / 3.5. The reconstruction S f_normalised = scale * (1, 0.5, 2) / 3.5, so the RMSE is
        // scale * (1 - 1/3.5) * sqrt((1 + 0.25 + 4) / 3) = scale * (5/7) * sqrt(1.75); the correlation of two proportional vectors is 1.
        var signature = new Dictionary<string, IReadOnlyDictionary<string, double>>
        {
            ["c0"] = new Dictionary<string, double> { ["g0"] = scale },
            ["c1"] = new Dictionary<string, double> { ["g1"] = scale },
            ["c2"] = new Dictionary<string, double> { ["g2"] = scale },
        };
        var mixture = new Dictionary<string, double> { ["g0"] = scale, ["g1"] = 0.5 * scale, ["g2"] = 2.0 * scale };

        var result = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature);

        Assert.Multiple(() =>
        {
            AssertDeviation("c0 fraction", Math.Abs(result.CellFractions["c0"] - 1.0 / 3.5), 5e-15);   // observed <= 3.3e-16
            AssertDeviation("c1 fraction", Math.Abs(result.CellFractions["c1"] - 0.5 / 3.5), 5e-15);
            AssertDeviation("c2 fraction", Math.Abs(result.CellFractions["c2"] - 2.0 / 3.5), 5e-15);
            AssertDeviation("correlation - 1", Math.Abs(result.Correlation - 1.0), 5e-15);
            AssertDeviation("RMSE / scale - 5/7 sqrt(1.75)", Math.Abs(result.Rmse / scale - 5.0 / 7.0 * Math.Sqrt(1.75)), 5e-15);
        });
    }

    [TestCase(1.0)]
    [TestCase(1e-12)]
    [TestCase(1e12)]
    public void DeconvoluteImmuneCells_BundledAbisMatrixScaled_RecoversThePlantedFractions(double scale)
    {
        // The real 1296-gene x 17-cell-type ABIS matrix (cond(A) = 214): a mixture planted from three cell types is recovered exactly
        // (unique minimiser, zero residual), whatever the unit of the expression values.
        var abis = ImmuneAnalyzer.LoadBundledAbisSignatureMatrix();
        string[] planted = abis.Keys.OrderBy(k => k, StringComparer.Ordinal).Take(3).ToArray();
        double[] fractions = { 0.5, 0.3, 0.2 };
        var signature = abis.ToDictionary(
            kv => kv.Key,
            kv => (IReadOnlyDictionary<string, double>)kv.Value.ToDictionary(g => g.Key, g => g.Value * scale));
        var mixture = new Dictionary<string, double>();
        foreach (string gene in abis[planted[0]].Keys)
            mixture[gene] = scale * Enumerable.Range(0, 3).Sum(t => fractions[t] * abis[planted[t]][gene]);

        var result = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature);

        Assert.Multiple(() =>
        {
            Assert.That(result.OverlappingGenes, Is.EqualTo(abis[planted[0]].Count));
            for (int t = 0; t < 3; t++)
                AssertDeviation($"fraction of {planted[t]}", Math.Abs(result.CellFractions[planted[t]] - fractions[t]), 1e-14);   // observed <= 6.7e-16
            AssertDeviation("fractions of the other 14 cell types", result.CellFractions.Where(kv => !planted.Contains(kv.Key)).Sum(kv => kv.Value), 1e-14);
            AssertDeviation("correlation - 1", Math.Abs(result.Correlation - 1.0), 1e-14);
        });
    }

    [Test]
    public void DeconvoluteImmuneCells_IterationLimitBelowTheNeededIterations_ThrowsInvalidOperationException()
    {
        // CONTRACT CHANGE (2026-12-23): the former loop returned a partial result silently at maxIterations; the canonical solver
        // throws (nnls.f MODE = 3). The noisy system needs 3 inner iterations (see SolveNnls_IterationLimitBelowTheNeededIterations_Throws).
        var r = References.Single(c => c.Name == "noisy");
        var (mixture, signature) = Build(r, 1.0);

        Assert.Throws<InvalidOperationException>(() => ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature, 2));

        var atLimit = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature, 3);
        var byDefault = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature);
        foreach (string cell in signature.Keys)
            Assert.That(atLimit.CellFractions[cell], Is.EqualTo(byDefault.CellFractions[cell]), cell);   // the same algorithm, bit-identical
    }

    [TestCase(0)]
    [TestCase(-3)]
    public void DeconvoluteImmuneCells_NonPositiveIterationLimit_SelectsTheReferenceDefault(int limit)
    {
        // Formerly 0 returned all-zero fractions without any iteration; now <= 0 means the reference default 3 * (number of cell types).
        var r = References.Single(c => c.Name == "noisy");
        var (mixture, signature) = Build(r, 1.0);

        var result = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature, limit);
        var byDefault = ImmuneAnalyzer.DeconvoluteImmuneCells(mixture, signature);

        foreach (string cell in signature.Keys)
            Assert.That(result.CellFractions[cell], Is.EqualTo(byDefault.CellFractions[cell]), cell);   // the same algorithm, bit-identical
        AssertDeviation("|sum of fractions - 1|", Math.Abs(result.CellFractions.Values.Sum() - 1.0), SumTolerance);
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
