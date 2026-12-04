// StatisticsHelper.NormalPDF / NegativeBinomialLogPmf — B10 R3-WP1 (A20-18, F360/F361): the private normal-pdf copies in
// SequenceAssembler (GapEst truncation), BesstEstimators and the GenomeScope negative-binomial pmf were moved here.
// Reference values: scipy 1.18.1 stats.norm.pdf(x, loc, scale) and stats.nbinom.logpmf(k, n, p) (repr, last digit);
// oracle script tools/review/oracles/B10/statshelper_normal_nb_oracle.py. Tolerance 1e-12 relative (floor 1 for the log pmf, which crosses 0).

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_NormalNegBin_Tests
{
    [TestCase(0, 0, 1, 0.3989422804014327)]
    [TestCase(1, 0, 1, 0.24197072451914337)]
    [TestCase(-1, 0, 1, 0.24197072451914337)]
    [TestCase(0.5, 0, 1, 0.35206532676429947)]
    [TestCase(2.5, 0, 1, 0.017528300493568537)]
    [TestCase(-3.3, 0, 1, 0.0017225689390536812)]
    [TestCase(5, 0, 1, 1.4867195147342979e-06)]
    [TestCase(8, 0, 1, 5.052271083536893e-15)]
    [TestCase(10, 2, 3, 0.003798662007932481)]
    [TestCase(0, 2, 3, 0.10648266850745075)]
    [TestCase(100, 100, 15, 0.02659615202676218)]
    [TestCase(95, 100, 15, 0.025158881846199545)]
    [TestCase(130, 100, 15, 0.003599397767545871)]
    [TestCase(300, 250, 40, 0.0045662271347255475)]
    [TestCase(-5, -2, 0.5, 1.2151765699646572e-08)]
    [TestCase(0.001, 0, 0.01, 39.69525474770118)]
    [TestCase(0.02, 0, 0.01, 5.399096651318806)]
    [TestCase(7.25, 7, 0.125, 0.4319277321055045)]
    [TestCase(1000, 1020, 35.5, 0.009588700542372357)]
    [TestCase(12.5, 10, 2.5, 0.09678828980765734)]
    [TestCase(-10, 5, 7, 0.005737297205843303)]
    [TestCase(2, 2, 0.001, 398.9422804014327)]
    [TestCase(1.5, 0, 100, 0.003988974019193495)]
    [TestCase(400, 400, 0.6, 0.6649038006690545)]
    [TestCase(3, 0, 0.3, 2.56486620890214e-22)]
    public void NormalPDF_MatchesScipyNormPdf(double x, double mean, double sd, double expected)
        => Assert.That(StatisticsHelper.NormalPDF(x, mean, sd), Is.EqualTo(expected).Within(1e-12 * expected));

    [Test]
    public void NormalPDF_InvalidSd_IsNaN()
    {
        Assert.That(StatisticsHelper.NormalPDF(0, 0, 0), Is.NaN);
        Assert.That(StatisticsHelper.NormalPDF(0, 0, -1), Is.NaN);
        Assert.That(StatisticsHelper.NormalPDF(double.NaN, 0, 1), Is.NaN);
    }

    [TestCase(0.0, 1, 0.5, -0.6931471805599453)]
    [TestCase(1.0, 1, 0.5, -1.3862943611198906)]
    [TestCase(5.0, 2.5, 0.3, -2.331117107004734)]
    [TestCase(10.0, 10, 0.5, -2.4292994771563947)]
    [TestCase(20.0, 3.7, 0.1, -3.728988328733642)]
    [TestCase(0.0, 0.5, 0.9, -0.05268025782891314)]
    [TestCase(3.0, 0.5, 0.9, -8.123586346616731)]
    [TestCase(50.0, 12.3, 0.25, -4.176782373781453)]
    [TestCase(100.0, 40, 0.4, -7.826675743486675)]
    [TestCase(7.0, 7, 0.99, -24.85879237284324)]
    [TestCase(15.0, 2, 0.05, -3.988275240681458)]
    [TestCase(30.0, 30.5, 0.5, -2.9681941235383817)]
    [TestCase(2.0, 0.01, 0.5, -6.681592868620359)]
    [TestCase(1.0, 100, 0.9, -8.233466472788603)]
    [TestCase(200.0, 150, 0.45, -4.318198211175769)]
    [TestCase(60.0, 20, 0.3, -4.156912682694035)]
    [TestCase(8.0, 4.5, 0.6, -3.9530331235914433)]
    [TestCase(1000.0, 300, 0.25, -6.411277397764991)]
    [TestCase(0.0, 5, 1.0, 0.0)]
    [TestCase(40.0, 0.2, 0.01, -5.800219823269412)]
    [TestCase(25.0, 8, 0.75, -21.929622735542416)]
    [TestCase(9.0, 9, 0.9, -11.572867410556682)]
    [TestCase(4.0, 0.75, 0.2, -2.6724160027859183)]
    [TestCase(80.0, 60, 0.55, -7.67913716561668)]
    [TestCase(300.0, 100, 0.3, -6.930585492723338)]
    public void NegativeBinomialLogPmf_MatchesScipyNbinomLogpmf(double k, double size, double prob, double expected)
        => Assert.That(StatisticsHelper.NegativeBinomialLogPmf(k, size, prob), Is.EqualTo(expected).Within(1e-12 * Math.Max(1, Math.Abs(expected))));

    [Test]
    public void NegativeBinomialLogPmf_EdgeCases_MatchScipy()
    {
        Assert.That(StatisticsHelper.NegativeBinomialLogPmf(12, 1, 1.0), Is.EqualTo(double.NegativeInfinity)); // p = 1: all mass at 0
        Assert.That(StatisticsHelper.NegativeBinomialLogPmf(-1, 2, 0.5), Is.EqualTo(double.NegativeInfinity));
        Assert.That(StatisticsHelper.NegativeBinomialLogPmf(2.5, 2, 0.5), Is.EqualTo(double.NegativeInfinity));
        Assert.That(StatisticsHelper.NegativeBinomialLogPmf(3, 0, 0.5), Is.NaN);
        Assert.That(StatisticsHelper.NegativeBinomialLogPmf(3, 2, 0), Is.NaN);
        Assert.That(StatisticsHelper.NegativeBinomialLogPmf(3, 2, 1.5), Is.NaN);
    }

    [Test]
    public void NegativeBinomialLogPmf_SumsToOne()
    {
        double sum = 0;
        for (int k = 0; k < 2000; k++) sum += Math.Exp(StatisticsHelper.NegativeBinomialLogPmf(k, 7.3, 0.2));
        Assert.That(sum, Is.EqualTo(1.0).Within(1e-12));
    }
}
