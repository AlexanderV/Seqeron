// TRANS-DIFF-001 — trends of a variance over the mean. Reference values: locfit 1.5-9.8 and R splines::ns,
// tools/review/oracles/B19/diff_trend_oracle.R.

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class LocalRegression_Tests
{
    private static readonly double[] X = [1.2, 1.9, 2.3, 2.4, 3.1, 3.6, 4.0, 4.4, 5.2, 5.9, 6.1, 7.5, 8.8, 9.0];
    private static readonly double[] Y =
        [0.656, 0.306, 0.666, 0.734, 0.372, -0.115, 0.035, 0.464, 0.235, -0.196, -0.045, -0.062, 0.495, 0.494];
    private static readonly double[] At = [-1, 1.2, 1.5, 2.35, 3.3, 4.7, 6.7, 9, 12];

    private static double[] Ones(int count) => Enumerable.Repeat(1.0, count).ToArray();

    [Test]
    public void LocalRegression_MatchesLocfit()
    {
        double[] expected =
        [
            1.558641960645767, 0.7694992058376642, 0.6996750160681112, 0.4610732603632416, 0.1156986266281826,
            0.1949161462487122, -0.1312713857762493, 0.5433983027701648, 2.741276068396144,
        ];
        int[] order = [5, 0, 13, 7, 2, 9, 1, 12, 3, 11, 4, 10, 6, 8];
        foreach (int[] permutation in new[] { Enumerable.Range(0, X.Length).ToArray(), order })
        {
            var curve = LocalRegression.Fit(permutation.Select(i => X[i]).ToArray(), permutation.Select(i => Y[i]).ToArray(),
                permutation.Select(i => X[i] * X[i]).ToArray())!;
            Assert.That(At.Select(curve.Evaluate), Is.EqualTo(expected).Within(1e-7), "inside and outside the range");
        }
    }

    [Test]
    public void LocalRegression_SixPoints_MatchesLocfit()
    {
        var curve = LocalRegression.Fit(X[..6], Y[..6], Ones(6))!;
        Assert.That(At[1..5].Select(curve.Evaluate),
            Is.EqualTo(new[] { 0.6560000000638314, 0.3532727280907385, 0.7011000000091433, 0.2000428570442522 }).Within(1e-7));
    }

    [Test]
    public void LocalRegression_ReproducesAQuadratic()
    {
        double Quadratic(double x) => 3 - 2 * x + .25 * x * x;
        var curve = LocalRegression.Fit(X, X.Select(Quadratic).ToArray(), X)!;
        Assert.That(At.Select(curve.Evaluate), Is.EqualTo(At.Select(Quadratic)).Within(1e-11));
    }

    [Test]
    public void LocalRegression_DegenerateInput()
    {
        Assert.That(LocalRegression.Fit([2, 2, 2], [1, 2, 6], [1, 1, 2])!.Evaluate(5), Is.EqualTo(3.75).Within(1e-15), "one position: the mean");
        Assert.That(LocalRegression.Fit([1, 2], [1, 2], [1, 1]), Is.Null, "the bandwidth holds one point only");
        Assert.That(LocalRegression.Fit([1, 1, 1, 1, 2], [1, 2, 3, 4, 5], Ones(5)), Is.Null, "most points at one position");
        Assert.Throws<ArgumentException>(() => LocalRegression.Fit([], [], []));
        Assert.Throws<ArgumentException>(() => LocalRegression.Fit([1, 2], [1], [1, 1]));
        Assert.Throws<ArgumentException>(() => LocalRegression.Fit([1, double.NaN], [1, 2], [1, 1]));
        Assert.Throws<ArgumentException>(() => LocalRegression.Fit([1, 2], [1, 2], [1, 0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => LocalRegression.Fit(X, Y, X, span: 0));
    }

    [TestCase(2, new[] { 0.5061371813572272, 0.4217136903521567, 0.4102013961241925, 0.3775832291449607, 0.3411276307564075,
        0.2874035910259081, 0.2106549628394804, 0.1223940404250885, 0.007271098145446797 })]
    [TestCase(3, new[] { 1.367503549104388, 0.763376961752122, 0.6811588559927411, 0.4567534097583305, 0.2425485067882875,
        0.05955025560011412, 0.1031049790305864, 0.399167880528611, 0.845140522014465 })]
    [TestCase(4, new[] { 0.903731167893142, 0.6393840214506006, 0.6031976328268869, 0.4933700256745002, 0.3393591634433993,
        0.06330831615478442, -0.009851774553097027, 0.4703855446393424, 1.240584123660696 })]
    public void NaturalCubicSpline_MatchesR(int degreesOfFreedom, double[] expected)
    {
        var spline = NaturalCubicSpline.Fit(X, Y, degreesOfFreedom);
        Assert.That(spline.DegreesOfFreedom, Is.EqualTo(degreesOfFreedom));
        Assert.That(At.Select(spline.Evaluate), Is.EqualTo(expected).Within(1e-10));
    }

    [Test]
    public void NaturalCubicSpline_DegenerateInput()
    {
        var constant = NaturalCubicSpline.Fit([2, 2, 2], [1, 2, 6], 4);
        Assert.That((constant.DegreesOfFreedom, constant.Evaluate(7)), Is.EqualTo((1, 3.0)));
        var line = NaturalCubicSpline.Fit([0, 0, 1], [1, 3, 5], 4);
        Assert.That((line.DegreesOfFreedom, line.Evaluate(2)), Is.EqualTo((2, 8.0)), "two positions: a line");
        Assert.That(NaturalCubicSpline.Fit([0, 0, 0, 0, 0, 1, 2, 3], Ones(8), 4).DegreesOfFreedom, Is.EqualTo(3), "a knot falls on the edge");
        Assert.Throws<ArgumentException>(() => NaturalCubicSpline.Fit([], [], 2));
        Assert.Throws<ArgumentException>(() => NaturalCubicSpline.Fit([1, 2], [1, double.NaN], 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => NaturalCubicSpline.Fit(X, Y, 0));
    }
}
