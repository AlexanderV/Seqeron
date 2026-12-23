using Seqeron.Genomics.Population;
using P = Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// ADMIXTURE <c>--supervised</c>, <c>--cv</c> and penalized (<c>-l</c>/<c>-e</c>) estimation.
/// Test Unit: POP-ANCESTRY-001
/// Evidence: docs/Evidence/POP-ANCESTRY-001-Evidence.md
/// Sources: Alexander &amp; Lange 2011, BMC Bioinformatics 12:246; ADMIXTURE manual sections 2.1, 2.10, 2.12.
/// Reference values: ADMIXTURE 1.3.0 run on the same data with -C=1e-8 (seeds 1-3 agree); the counted allele of the
/// .bed file is the one counted here.
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_AncestrySupervisedCv_Tests
{
    // 12 individuals x 30 SNPs; individuals 0-3 are references of A, 4-7 of B, 8-11 unlabelled.
    private static readonly string[] Rows =
    [
        "201010112220202111022202111222",
        "111002102221102101121210221201",
        "111012112120202221022220211212",
        "121022202121002022010210121221",
        "212020210221022112122210122200",
        "222010100211022112221210212001",
        "222011210211122012212221022000",
        "222020200222022111121210112100",
        "222020210201022222212210111200",
        "112000201221112121110220111201",
        "212001200211122122221221111210",
        "122012200121022102121220021221",
    ];

    private static readonly string?[] Labels = ["A", "A", "A", "A", "B", "B", "B", "B", "-", "", null, "?"];

    // Reference allele frequencies of the projection tests (columns of the ADMIXTURE .P.in file).
    private static readonly double[] PanelA = [0.397619, 0.337873, 0.766268, 0.015164, 0.162957, 0.617706, 0.734261, 0.216668, 0.996849, 0.835508, 0.961848, 0.185735, 0.739417, 0.533970, 0.999936, 0.562700, 0.516946, 0.630103, 0.394203, 0.865411, 0.554387, 0.935435, 0.624996, 0.340992, 0.842045, 0.755647, 0.593735, 0.985146, 0.398691, 0.625206];
    private static readonly double[] PanelB = [0.999786, 0.736180, 0.975649, 0.023312, 0.555962, 0.096277, 0.729107, 0.068416, 0.035129, 0.861027, 0.621567, 0.609241, 0.051643, 0.958589, 0.998866, 0.393378, 0.510642, 0.992214, 0.640258, 0.834432, 0.703823, 0.998805, 0.724756, 0.133482, 0.305049, 0.625624, 0.878786, 0.666899, 0.318466, 0.126343];

    private static (string, IReadOnlyList<int>)[] Individuals() => Rows
        .Select((row, i) => ($"i{i}", (IReadOnlyList<int>)row.Select(c => c - '0').ToArray()))
        .ToArray();

    private static (string, IReadOnlyList<double>)[] Panels() => [("A", PanelA), ("B", PanelB)];

    private static double Penalty(IEnumerable<P.AncestryProportion> q, double epsilon) =>
        q.Sum(a => a.Proportions.Values.Sum(v => Math.Log(1 + v / epsilon))) / Math.Log(1 + 1 / epsilon);

    // λ = 0: ADMIXTURE "Loglikelihood: -311.518763"; λ = 5: "Objective function: -377.171944",
    // "Loglikelihood: -312.278147" (the default ε = 0.1).
    [TestCase(0, -311.518763, -311.518763, new[] { 0.00001, 0.509777, 0.203970, 0.470150 })]
    [TestCase(5, -312.278147, -377.171944, new[] { 0.00001, 0.490316, 0.00001, 0.405845 })]
    public void EstimateAncestrySupervised_MatchesAdmixture(
        double lambda, double logLikelihood, double objective, double[] unlabelledA)
    {
        var result = P.EstimateAncestrySupervised(Individuals(), Labels, new() { Lambda = lambda, Tolerance = 1e-8 });

        Assert.Multiple(() =>
        {
            Assert.That(result.LogLikelihood, Is.EqualTo(logLikelihood).Within(2e-5));
            Assert.That(result.Objective, Is.EqualTo(objective).Within(2e-5));
            Assert.That(result.LogLikelihood - lambda * Penalty(result.Individuals, 0.1),
                Is.EqualTo(result.Objective).Within(1e-9), "G = L - lambda * sum log(1+q/eps)/log(1+1/eps)");
            Assert.That(result.Populations.Select(x => x.PopulationId), Is.EqualTo(new[] { "A", "B" }));
            for (int i = 0; i < 4; i++)
            {
                // Reference q is fixed: 1 - (K-1)*1e-5 as in the ADMIXTURE .Q file.
                Assert.That(result.Individuals[i].Proportions["A"], Is.EqualTo(0.99999).Within(1e-12));
                Assert.That(result.Individuals[i + 4].Proportions["B"], Is.EqualTo(0.99999).Within(1e-12));
                Assert.That(result.Individuals[i + 8].Proportions["A"], Is.EqualTo(unlabelledA[i]).Within(1e-4));
            }
        });
    }

    // ADMIXTURE -P (projection): λ = 0 "Loglikelihood: -339.113542"; λ = 3 "Objective function: -380.608947".
    [TestCase(0, -339.113542, new[] { 0.747177, 0.047553, 0.057027, 0.626527, 0.229245, 0.307824 }, 1e-5)]
    [TestCase(3, -380.608947, new[] { 0.840605, 0.00001, 0.026112, 0.659941, 0.139818, 0.261263 }, 2e-4)]
    public void EstimateAncestry_Penalized_MatchesAdmixtureProjection(
        double lambda, double objective, double[] q, double tolerance)
    {
        var result = P.EstimateAncestry(
            Individuals(), Panels(), 1000, P.AncestryAlgorithm.BlockRelaxation, 1e-8, lambda).ToList();

        var panels = new[] { PanelA, PanelB };
        double logLikelihood = 0;
        for (int i = 0; i < Rows.Length; i++)
        {
            for (int j = 0; j < PanelA.Length; j++)
            {
                double f = Math.Clamp(result[i].Proportions["A"] * panels[0][j] + result[i].Proportions["B"] * panels[1][j],
                    1e-12, 1 - 1e-12);
                int g = Rows[i][j] - '0';
                logLikelihood += g * Math.Log(f) + (2 - g) * Math.Log(1 - f);
            }
        }

        Assert.Multiple(() =>
        {
            // ADMIXTURE keeps q >= 1e-5, the projection here allows 0: the objective differs by that margin only.
            Assert.That(logLikelihood - lambda * Penalty(result, 0.1), Is.EqualTo(objective).Within(0.01));
            int[] rows = [3, 6, 7, 9, 10, 11];
            for (int i = 0; i < rows.Length; i++)
                Assert.That(result[rows[i]].Proportions["A"], Is.EqualTo(q[i]).Within(tolerance));
        });
    }

    // K = 1 with one genotype per fold is leave-one-out: f is the allele frequency of the other individuals and
    // the error is the mean of d(n, 2f) (Alexander & Lange 2011, Equation 3), computed independently. Each fold is
    // re-estimated to convergence here (the ADMIXTURE default of 3 iterations stops slightly short of it).
    [Test]
    public void CrossValidateAncestry_LeaveOneOut_IsTheMeanDevianceResidual()
    {
        var result = P.CrossValidateAncestry(Individuals(), 1, folds: 360, iterations: 50);

        Assert.Multiple(() =>
        {
            Assert.That(result.Error, Is.EqualTo(0.6899780014).Within(1e-6));
            Assert.That(result.FoldErrors, Has.Count.EqualTo(360));
            Assert.That(result.FoldErrors.Average(), Is.EqualTo(result.Error).Within(1e-12));
            Assert.That(result.Model.Individuals, Has.Count.EqualTo(12));
        });
    }

    [Test]
    public void CrossValidateAncestry_IsDeterministic_AndSupportsSupervisedMode()
    {
        var first = P.CrossValidateAncestry(Individuals(), 2, options: new() { Seed = 7 }, populationLabels: Labels);
        var second = P.CrossValidateAncestry(Individuals(), 2, options: new() { Seed = 7 }, populationLabels: Labels);
        var full = P.EstimateAncestrySupervised(Individuals(), Labels, new() { Seed = 7 });

        Assert.Multiple(() =>
        {
            Assert.That(first.FoldErrors, Has.Count.EqualTo(5), "ADMIXTURE default --cv is 5 folds");
            Assert.That(second.FoldErrors, Is.EqualTo(first.FoldErrors));
            Assert.That(first.Error, Is.GreaterThan(0));
            Assert.That(first.Model.LogLikelihood, Is.EqualTo(full.LogLikelihood));
        });
    }

    // The .pop rules of the manual: K = number of distinct labels, in order of first appearance.
    [Test]
    public void SupervisedCvAndPenalty_InvalidInput_Throws()
    {
        var data = Individuals();
        Assert.Multiple(() =>
        {
            Assert.That(() => P.EstimateAncestrySupervised(data, null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => P.EstimateAncestrySupervised(data, ["A"]), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => P.EstimateAncestrySupervised(data, new string?[12]), NUnit.Framework.Throws.ArgumentException, "no reference");
            Assert.That(() => P.CrossValidateAncestry(data, 3, populationLabels: Labels), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => P.CrossValidateAncestry(data, 2, folds: 1), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => P.CrossValidateAncestry(data, 2, folds: 361), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => P.CrossValidateAncestry(data, 2, iterations: 0), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => P.EstimateAncestryUnsupervised(data, 2, new() { Lambda = -1 }),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => P.EstimateAncestryUnsupervised(data, 2, new() { Lambda = 1, Epsilon = 1 }),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            // ADMIXTURE 1.3.0: "Penalized EM algorithm not implemented!"
            Assert.That(() => P.EstimateAncestryUnsupervised(
                data, 2, new() { Lambda = 1, Algorithm = P.AncestryAlgorithm.FrappeEm }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => P.EstimateAncestry(data, Panels(), 10, P.AncestryAlgorithm.FrappeEm, 1e-4, 1).ToList(),
                NUnit.Framework.Throws.ArgumentException);
        });
    }
}
