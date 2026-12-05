// StatisticsHelper.LogGamma / Erfc / RegularizedGammaP / RegularizedGammaQ / GammaDensity — B10 R2-WP2 (A19-5..A19-7, F270..F272):
// the private copies QuakeLogGamma, LogGammaLanczos (GenomeScope fit), BlastStatistics.ErfC, QuakePGamma and QuakeDGamma were moved
// here unchanged. Reference values: scipy 1.18.1 special.gammaln, special.erfc, special.gammainc, special.gammaincc and
// stats.gamma.pdf (printed with repr, i.e. to the last digit); tolerances are relative (floor 1 for gammaln, which crosses 0).

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_GammaErfc_Tests
{
    [TestCase(0.1, 2.252712651734206)]
    [TestCase(0.25, 1.2880225246980774)]
    [TestCase(0.5, 0.5723649429247)]
    [TestCase(0.75, 0.20328095143129538)]
    [TestCase(1.0, 0.0)]
    [TestCase(1.5, -0.12078223763524526)]
    [TestCase(2.0, 0.0)]
    [TestCase(2.5, 0.2846828704729192)]
    [TestCase(3.3, 0.9870985778947343)]
    [TestCase(5.0, 3.1780538303479458)]
    [TestCase(7.5, 7.534364236758734)]
    [TestCase(10.0, 12.801827480081469)]
    [TestCase(12.3, 18.238983407092245)]
    [TestCase(25.0, 54.78472939811232)]
    [TestCase(50.5, 146.51925549072064)]
    [TestCase(100.0, 359.1342053695754)]
    [TestCase(171.5, 709.1431630309283)]
    [TestCase(500.0, 2605.115850361734)]
    [TestCase(1000.0, 5905.220423209181)]
    [TestCase(10000.0, 82099.71749644238)]
    [TestCase(100000.0, 1051287.7089736569)]
    [TestCase(1000000.0, 12815504.569147611)]
    [TestCase(0.001, 6.907178885383853)]
    [TestCase(-0.5, 1.2655121234846454)]
    [TestCase(-1.5, 0.860047015376481)]
    public void LogGamma_MatchesScipyGammaln(double x, double expected)
        => Assert.That(StatisticsHelper.LogGamma(x), Is.EqualTo(expected).Within(1e-12 * Math.Max(1, Math.Abs(expected))));

    [Test]
    public void LogGamma_AtPole_IsPositiveInfinity()
        => Assert.That(StatisticsHelper.LogGamma(0.0), Is.EqualTo(double.PositiveInfinity));

    [TestCase(0.0, 1.0)]
    [TestCase(0.1, 0.8875370839817152)]
    [TestCase(0.25, 0.7236736098317631)]
    [TestCase(0.5, 0.4795001221869535)]
    [TestCase(0.75, 0.2888443663464849)]
    [TestCase(1.0, 0.15729920705028516)]
    [TestCase(1.5, 0.03389485352468927)]
    [TestCase(2.0, 0.004677734981047266)]
    [TestCase(2.4, 0.0006885138966450789)]
    [TestCase(2.5, 0.00040695201744495886)]
    [TestCase(2.6, 0.000236034416529349)]
    [TestCase(3.0, 2.2090496998585445e-05)]
    [TestCase(3.5, 7.430983723414129e-07)]
    [TestCase(4.0, 1.541725790028002e-08)]
    [TestCase(5.0, 1.5374597944280347e-12)]
    [TestCase(6.0, 2.1519736712498913e-17)]
    [TestCase(7.0, 4.183825607779414e-23)]
    [TestCase(8.0, 1.1224297172982928e-29)]
    [TestCase(9.0, 4.137031746513811e-37)]
    [TestCase(10.0, 2.0884875837625446e-45)]
    [TestCase(-0.5, 1.5204998778130465)]
    [TestCase(-2.0, 1.9953222650189528)]
    public void Erfc_MatchesScipyErfc_IncludingTails(double x, double expected)
        => Assert.That(StatisticsHelper.Erfc(x), Is.EqualTo(expected).Within(1e-11 * Math.Abs(expected) + 1e-14));

    [Test]
    public void Erfc_NaN_IsNaN() => Assert.That(double.IsNaN(StatisticsHelper.Erfc(double.NaN)), Is.True);

    [TestCase(0.5, 0.1, 0.34527915398142317, 0.6547208460185768)]
    [TestCase(0.5, 2.0, 0.9544997361036415, 0.04550026389635857)]
    [TestCase(1.0, 1.0, 0.6321205588285577, 0.36787944117144245)]
    [TestCase(1.0, 5.0, 0.9932620530009145, 0.006737946999085468)]
    [TestCase(2.0, 0.5, 0.09020401043104986, 0.9097959895689501)]
    [TestCase(2.0, 3.0, 0.8008517265285442, 0.1991482734714558)]
    [TestCase(3.5, 3.0, 0.4602506496044429, 0.539749350395557)]
    [TestCase(3.5, 4.5, 0.7473439535034361, 0.252656046496564)]
    [TestCase(5.0, 2.0, 0.052653017343711125, 0.9473469826562889)]
    [TestCase(5.0, 5.0, 0.5595067149347879, 0.44049328506521257)]
    [TestCase(5.0, 12.0, 0.992399609318933, 0.007600390681066992)]
    [TestCase(10.0, 4.0, 0.008132242796933871, 0.9918677572030661)]
    [TestCase(10.0, 10.0, 0.5420702855281478, 0.4579297144718523)]
    [TestCase(10.0, 25.0, 0.9997785233617512, 0.0002214766382487835)]
    [TestCase(20.5, 15.0, 0.10224107602099708, 0.8977589239790029)]
    [TestCase(20.5, 30.0, 0.9720590475678459, 0.027940952432154113)]
    [TestCase(50.0, 40.0, 0.07033506665939494, 0.9296649333406051)]
    [TestCase(50.0, 80.0, 0.9998692160234086, 0.0001307839765914092)]
    [TestCase(100.0, 90.0, 0.15822098918643007, 0.84177901081357)]
    [TestCase(100.0, 150.0, 0.9999940754596646, 5.924540335483916e-06)]
    [TestCase(0.1, 0.01, 0.6626212599544796, 0.3373787400455204)]
    [TestCase(7.3, 0.2, 7.138579626095234e-10, 0.999999999286142)]
    [TestCase(2.5, 40.0, 0.9999999999999991, 8.391825114831597e-16)]
    public void RegularizedGamma_MatchesScipyGammaincAndGammaincc(double a, double x, double p, double q)
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.RegularizedGammaP(a, x), Is.EqualTo(p).Within(1e-11 * p + 1e-15));
            Assert.That(StatisticsHelper.RegularizedGammaQ(a, x), Is.EqualTo(q).Within(1e-11 * q + 1e-15));
        });
    }

    [Test]
    public void RegularizedGamma_NonPositiveX_IsZeroAndOne()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.RegularizedGammaP(2.0, 0.0), Is.EqualTo(0.0));
            Assert.That(StatisticsHelper.RegularizedGammaP(2.0, -1.0), Is.EqualTo(0.0));
            Assert.That(StatisticsHelper.RegularizedGammaQ(2.0, 0.0), Is.EqualTo(1.0));
        });
    }

    // The copies replaced in SequenceAssembler.Quake used the same series/continued-fraction split at x = a + 1; both branches
    // are covered above (e.g. a = 5: x = 2 series, x = 12 continued fraction; a = 100, x = 90 / 150).

    [TestCase(1.5, 0.5, 2.0, 0.15386632280545526)]
    [TestCase(2.0, 1.0, 0.5, 0.03663127777746836)]
    [TestCase(1.2, 2.0, 3.0, 0.08937600613808523)]
    [TestCase(6.0, 5.0, 0.7, 0.0608666541475355)]
    [TestCase(15.0, 9.5, 2.0, 0.06355783966826759)]
    [TestCase(0.0, 3.0, 1.0, 0.0)]
    [TestCase(0.0, 0.5, 1.0, double.PositiveInfinity)]
    [TestCase(0.0, 1.0, 2.0, 0.5)]
    [TestCase(22.0, 40.0, 0.5, 0.09487288298239782)]
    [TestCase(3.3, 2.2, 4.0, 0.078938350933782)]
    public void GammaDensity_MatchesScipyGammaPdf(double x, double shape, double scale, double expected)
        => Assert.That(StatisticsHelper.GammaDensity(x, shape, scale),
            double.IsInfinity(expected) ? Is.EqualTo(expected) : Is.EqualTo(expected).Within(1e-11 * expected + 1e-15));

    [Test]
    public void GammaDensity_NegativeX_IsZero() => Assert.That(StatisticsHelper.GammaDensity(-1.0, 2.0, 1.0), Is.EqualTo(0.0));
}
