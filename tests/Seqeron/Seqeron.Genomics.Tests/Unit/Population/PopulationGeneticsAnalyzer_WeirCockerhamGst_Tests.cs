using Seqeron.Genomics.Population;
using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Tests for Weir &amp; Cockerham (1984) F-statistics over any number of populations and multi-allelic loci
/// (<see cref="PopulationGeneticsAnalyzer.CalculateWeirCockerham"/>) and Nei &amp; Chesser (1983) gene diversities / G<sub>ST</sub>
/// (<see cref="PopulationGeneticsAnalyzer.CalculateNeiGst"/>). Test Unit: POP-FST-001 (audit items A15, A16).
///
/// Reference values (not produced by this code): R hierfstat 0.5-11 <c>wc</c> and <c>basic.stats</c>, R mmod
/// <c>Gst_Nei</c>/<c>Gst_Hedrick</c>/<c>D_Jost</c>, scikit-allel 1.3.13 <c>weir_cockerham_fst</c> (F<sub>IT</sub>).
/// The three data sets are random 2-locus samples (3-4 populations, 2-6 alleles, 8 %-25 % missing genotypes) taken
/// from a 150-data-set comparison in which every statistic agreed to better than 2e-15.
/// Genotype encoding: loci '/', populations '|', individuals ' ', each genotype two allele digits, "--" missing.
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_WeirCockerhamGst_Tests
{
    private const double Tol = 1e-12;

    public sealed record Overall(double Ho, double Hs, double Ht, double Dst, double Dstp, double Htp, double Gst, double GstPrime, double DJost, double Fis);

    public sealed record Case(
        string Name, string Data,
        double wcFst, double wcFis, double wcFit, double[] wcLocFst, double[] wcLocFis, double[] wcLocFit,
        Overall overall, double[] locHo, double[] locHs, double[] locHt, double[] locGst, double[] locGstPrime, double[] locDest, double[] locFis,
        double mmodGst, double mmodHedrick, double mmodD, double[] mmodLocGst, double[] mmodLocHedrick, double[] mmodLocD)
    {
        public override string ToString() => Name;
    }

    private static readonly Case[] Cases =
    [
        new("case77", "41 43 43 44 41 33 44 11 61 11 23 43 34 13 11 11|43 43 33 32 34 14 24 34|24 34 44 44 23 44 22 14 23 34 55 34 42 44 22 41/25 13 64 22 31|45 34 23 23 45 13 14 51 52 43 14 34 42 43 43|44 13 44 44 11 44 42 22 22 15 21 14 51 43 24 21",
            wcFst: 0.0348633635067745, wcFis: 0.0638436452412185, wcFit: 0.0964812045363509,
            wcLocFst: new[] { 0.061064854247423, 0.0097905309852175 }, wcLocFis: new[] { 0.123222748815166, 0.00996464159434266 }, wcLocFit: new[] { 0.176763023866224, 0.019657613447274125 },
            overall: new(0.727083333333333, 0.758796476859074, 0.773534010804877, 0.014737533945802, 0.022106300918704, 0.780902777777778, 0.019052211977684, 0.028308646796739, 0.09164999180293, 0.041794004707313),
            locHo: new[] { 0.666666666666667, 0.7875 }, locHs: new[] { 0.708333333333333, 0.809259620384815 }, locHt: new[] { 0.736111111111111, 0.810956910498642 }, locGst: new[] { 0.037735849056604, 0.002092947346343 }, locGstPrime: new[] { 0.055555555555556, 0.003136139132477 }, locDest: new[] { 0.142857142857143, 0.01334764655432 }, locFis: new[] { 0.058823529411764, 0.026888306096958 },
            mmodGst: 0.0203906536365179, mmodHedrick: 0.124730939159619, mmodD: 0.0974027368645778,
            mmodLocGst: new[] { 0.0394088669950738, 0.00313289387484625 }, mmodLocHedrick: new[] { 0.19753086419753, 0.024437017012234 }, mmodLocD: new[] { 0.148148148148148, 0.0198381061717372 }),
        new("case130", "11 11 12 -- 21 31 12 22 21 11 32 21 21 22 11 11 21|-- 11 12 11 22 31 32 12 11 22 12 12 11 31 12 31 11 12 12 23 -- 33 12 21 32 11 12 12 21|23 -- 21 23 21 23 12 21 23/11 21 22 33|13 12 13 12 31 22 13 11 13 23 33 --|-- 22 11 33 22 12 31 23 11 -- 12 22 32 11 21 21 12 32 31 -- 32",
            wcFst: -0.00554452536610004, wcFis: -0.00544318110408864, wcFit: -0.011017886325892734,
            wcLocFst: new[] { 0.0190311172491522, -0.0282599124187274 }, wcLocFis: new[] { -0.139422941060108, 0.112699488569844 }, wcLocFit: new[] { -0.1177384494724194, 0.08762445382773587 },
            overall: new(0.636258417508418, 0.65817820136618, 0.652263104159097, -0.005915097207083, -0.008872645810625, 0.649305555555556, -0.009068575501766, -0.013664823494438, -0.025956933835368, 0.033303722019757),
            locHo: new[] { 0.743055555555556, 0.52946127946128 }, locHs: new[] { 0.607067425014673, 0.709288977717688 }, locHt: new[] { 0.62365210463452, 0.680874103683674 }, locGst: new[] { 0.026592838373514, -0.041732934003927 }, locGstPrime: new[] { 0.039365832943814, -0.063933466576531 }, locDest: new[] { 0.063311165867835, -0.146614017990794 }, locFis: new[] { -0.224008281349631, 0.253532345638654 },
            mmodGst: -0.00527831737210581, mmodHedrick: -0.0229739749095862, mmodD: -0.0149171295419883,
            mmodLocGst: new[] { 0.0208822671328047, -0.029458642915568 }, mmodLocHedrick: new[] { 0.0799692385542745, -0.147803176627224 }, mmodLocD: new[] { 0.0505361160308263, -0.0985354510848159 }),
        new("case79", "22 -- -- 22 -- -- 42 -- 24|22 24 24 -- -- 22 34 42 23 --|-- -- 32 43 41 -- 33 32 23 33 41 22|44 -- 23 23 -- --/43 -- 33 32 -- -- 32|22 12 22 42 22 22 -- 22 22 -- -- 14 23 -- -- -- 22 22 -- 22 34|22 -- 22|23 -- 42 32 23 44 -- 32 22 22 22 43 -- 22 32 22 32 -- -- 23 -- -- 23 22",
            wcFst: 0.0828904654021823, wcFis: -0.00113783369767467, wcFit: 0.08184694726925812,
            wcLocFst: new[] { 0.0572301618260695, 0.115088185409042 }, wcLocFis: new[] { -0.00234466588511139, 0.000475469150182834 }, wcLocFit: new[] { 0.05501968154899095, 0.11550893367751203 },
            overall: new(0.530374649859944, 0.528756308471832, 0.589983219080298, 0.061226910608467, 0.081635880811289, 0.610392189283121, 0.103777376420826, 0.133743324774792, 0.173234957366871, -0.003060656416165),
            locHo: new[] { 0.636904761904762, 0.423844537815126 }, locHs: new[] { 0.642375425703531, 0.415137191240132 }, locHt: new[] { 0.662743327325354, 0.517223110835243 }, locGst: new[] { 0.030732714735917, 0.197373082247342 }, locGstPrime: new[] { 0.040561432008161, 0.246919051571691 }, locDest: new[] { 0.075937740620468, 0.232729039052359 }, locFis: new[] { 0.008516303052499, -0.020974624193468 },
            mmodGst: 0.103490013762992, mmodHedrick: 0.28318090280973, mmodD: 0.172851411229202,
            mmodLocGst: new[] { 0.0314640092849831, 0.195710214298932 }, mmodLocHedrick: new[] { 0.115882636486766, 0.419616168404183 }, mmodLocD: new[] { 0.0775872061310206, 0.23131414745495 }),
    ];

    private static IReadOnlyList<IReadOnlyList<IReadOnlyList<(int, int)>>> Parse(string data) =>
        data.Split('/').Select(locus => (IReadOnlyList<IReadOnlyList<(int, int)>>)locus.Split('|').Select(pop =>
            (IReadOnlyList<(int, int)>)pop.Split(' ', StringSplitOptions.RemoveEmptyEntries)
                .Select(g => g == "--" ? (-1, -1) : (g[0] - '0', g[1] - '0')).ToList()).ToList()).ToList();

    private static void AssertClose(double expected, double actual, string what) =>
        Assert.That(actual, Is.EqualTo(expected).Within(Tol), what);

    // ---------------- Weir & Cockerham ----------------

    [TestCaseSource(nameof(Cases))]
    public void WeirCockerham_MatchesHierfstatAndScikitAllel(Case c)
    {
        var r = CalculateWeirCockerham(Parse(c.Data));
        Assert.Multiple(() =>
        {
            AssertClose(c.wcFst, r.Fst, "theta (hierfstat wc FST)");
            AssertClose(c.wcFis, r.Fis, "f (hierfstat wc FIS)");
            AssertClose(c.wcFit, r.Fit, "F (scikit-allel 1 - c/(a+b+c))");
            Assert.That(r.LociAnalysed, Is.EqualTo(c.wcLocFst.Length));
            for (int l = 0; l < c.wcLocFst.Length; l++)
            {
                AssertClose(c.wcLocFst[l], r.Loci[l].Fst, $"locus {l} theta");
                AssertClose(c.wcLocFis[l], r.Loci[l].Fis, $"locus {l} f");
                AssertClose(c.wcLocFit[l], r.Loci[l].Fit, $"locus {l} F");
            }
        });
    }

    [TestCaseSource(nameof(Cases))]
    public void WeirCockerham_PartitionIdentityHolds(Case c)
    {
        // 1 - F = (1 - f)(1 - theta): algebraic for c/(a+b+c) = [c/(b+c)] [(b+c)/(a+b+c)].
        var r = CalculateWeirCockerham(Parse(c.Data));
        Assert.That(1 - r.Fit, Is.EqualTo((1 - r.Fis) * (1 - r.Fst)).Within(1e-13));
    }

    [Test]
    public void WeirCockerham_ComponentsAreSummedOverAllelesAndLoci()
    {
        var r = CalculateWeirCockerham(Parse(Cases[1].Data));
        Assert.Multiple(() =>
        {
            Assert.That(r.A, Is.EqualTo(r.Loci.Sum(l => l.A)).Within(1e-13));
            Assert.That(r.Loci.All(l => Math.Abs(l.A - l.Alleles.Sum(a => a.A)) < 1e-13), Is.True);
            Assert.That(r.Loci[0].Alleles.Select(a => a.Allele), Is.Ordered.And.Unique);
            Assert.That(r.Fst, Is.EqualTo(r.A / (r.A + r.B + r.C)).Within(1e-15));
        });
    }

    [Test]
    public void WeirCockerham_TwoPopulationsBiallelic_EqualsCalculateFStatistics()
    {
        // The two-population method works on (heterozygotes, n, allele frequency); here frequencies are exact c/(2n).
        var pop1 = new[] { (0, 0), (0, 0), (0, 1), (1, 1), (0, 1), (1, 1), (0, 0), (0, 1) }; // allele 1 = count of '1'
        var pop2 = new[] { (0, 1), (1, 1), (1, 1), (0, 1), (1, 1), (0, 0), (1, 1), (0, 1), (1, 1), (0, 1) };
        var multi = CalculateWeirCockerham(new[] { (IReadOnlyList<IReadOnlyList<(int, int)>>)new[] { pop1, pop2 } });

        (int Het, int N, double Freq) Summarise((int, int)[] pop) =>
            (pop.Count(g => g.Item1 != g.Item2), pop.Length, pop.Sum(g => g.Item1 + g.Item2) / (2.0 * pop.Length));
        var (h1, n1, f1) = Summarise(pop1);
        var (h2, n2, f2) = Summarise(pop2);
        var two = CalculateFStatistics("p1", "p2", [(h1, n1, h2, n2, f1, f2)], FStatisticsEstimator.WeirCockerham);

        Assert.Multiple(() =>
        {
            Assert.That(multi.Fst, Is.EqualTo(two.Fst).Within(1e-13));
            Assert.That(multi.Fis, Is.EqualTo(two.Fis).Within(1e-13));
            Assert.That(multi.Fit, Is.EqualTo(two.Fit).Within(1e-13));
        });
    }

    [Test]
    public void WeirCockerham_PopulationOrderAndAlleleLabelsDoNotMatter()
    {
        var baseResult = CalculateWeirCockerham(Parse(Cases[1].Data));
        var reordered = Parse(Cases[1].Data).Select(locus => (IReadOnlyList<IReadOnlyList<(int, int)>>)locus.Reverse().ToList()).ToList();
        var relabelled = Parse(Cases[1].Data).Select(locus => (IReadOnlyList<IReadOnlyList<(int, int)>>)locus.Select(pop =>
            (IReadOnlyList<(int, int)>)pop.Select(g => g.Item1 < 0 ? g : (g.Item1 + 10, g.Item2 + 10)).ToList()).ToList()).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(CalculateWeirCockerham(reordered).Fst, Is.EqualTo(baseResult.Fst).Within(1e-13));
            Assert.That(CalculateWeirCockerham(relabelled).Fis, Is.EqualTo(baseResult.Fis).Within(1e-13));
        });
    }

    [Test]
    public void WeirCockerham_HalfMissingGenotypeCountsAsUngenotyped()
    {
        var full = Parse("11 12 22 11 12|22 22 12 12 11|11 12 12 22 22");
        var withHalf = Parse("11 12 22 11 12 1-|22 22 12 12 11|11 12 12 22 22 -2");
        Assert.That(CalculateWeirCockerham(withHalf).Fst, Is.EqualTo(CalculateWeirCockerham(full).Fst).Within(1e-15));
    }

    [Test]
    public void WeirCockerham_IdenticalPopulations_ThetaNotPositive()
    {
        var data = Parse("11 12 22 12 11 12 22 12|11 12 22 12 11 12 22 12|11 12 22 12 11 12 22 12");
        Assert.That(CalculateWeirCockerham(data).Fst, Is.LessThanOrEqualTo(1e-15));
    }

    [Test]
    public void WeirCockerham_FixedDifferentialAlleles_ThetaIsOne()
    {
        // Complete differentiation without heterozygotes: b = c = 0, so theta = a/a = 1 and F = 1.
        var data = Parse("11 11 11 11|22 22 22 22|33 33 33 33");
        var r = CalculateWeirCockerham(data);
        Assert.Multiple(() =>
        {
            Assert.That(r.Fst, Is.EqualTo(1).Within(1e-13));
            Assert.That(r.Fit, Is.EqualTo(1).Within(1e-13), "c = 0: no heterozygotes");
        });
    }

    [Test]
    public void WeirCockerham_Monomorphic_IsNaN()
    {
        var r = CalculateWeirCockerham(Parse("11 11 11|11 11 11"));
        Assert.Multiple(() =>
        {
            Assert.That(r.Fst, Is.NaN);
            Assert.That(r.Fit, Is.NaN);
            Assert.That(r.Fis, Is.NaN);
        });
    }

    [Test]
    public void WeirCockerham_LocusWithOnePopulationOrUnitSampleSize_IsSkipped()
    {
        var r = CalculateWeirCockerham(Parse("11 12 22|--").Concat(Parse("11|12")).Concat(Parse("11 12 22 12|12 22 11 11")).ToList());
        Assert.Multiple(() =>
        {
            Assert.That(r.Loci[0].Analysed, Is.False);
            Assert.That(r.Loci[0].PopulationsWithData, Is.EqualTo(1));
            Assert.That(r.Loci[1].Analysed, Is.False, "mean sample size 1");
            Assert.That(r.Loci[2].Analysed, Is.True);
            Assert.That(r.LociAnalysed, Is.EqualTo(1));
            Assert.That(r.Fst, Is.EqualTo(r.Loci[2].Fst).Within(1e-15));
        });
        Assert.That(CalculateWeirCockerham(Parse("11 12|--")).Fst, Is.NaN);
        Assert.That(CalculateWeirCockerham(Array.Empty<IReadOnlyList<IReadOnlyList<(int, int)>>>()).Fst, Is.NaN);
    }

    [Test]
    public void WeirCockerham_NullInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => CalculateWeirCockerham(null!));
        Assert.Throws<ArgumentNullException>(() => CalculateWeirCockerham(new IReadOnlyList<IReadOnlyList<(int, int)>>[] { null! }));
    }

    // ---------------- Nei & Chesser (1983) ----------------

    private static void AssertStats(GeneDiversityStatistics s, Overall o, string what)
    {
        AssertClose(o.Ho, s.Ho, what + " Ho");
        AssertClose(o.Hs, s.Hs, what + " Hs");
        AssertClose(o.Ht, s.Ht, what + " Ht");
        AssertClose(o.Dst, s.Dst, what + " Dst");
        AssertClose(o.Dstp, s.Dstp, what + " Dstp");
        AssertClose(o.Htp, s.Htp, what + " Htp");
        AssertClose(o.Gst, s.Gst, what + " Gst");
        AssertClose(o.GstPrime, s.GstPrime, what + " G'st (hierfstat Fstp)");
        AssertClose(o.DJost, s.DJost, what + " D (hierfstat Dest)");
        AssertClose(o.Fis, s.Fis, what + " Fis");
    }

    [TestCaseSource(nameof(Cases))]
    public void NeiChesser_MatchesHierfstatBasicStats(Case c)
    {
        var r = CalculateNeiGst(Parse(c.Data));
        Assert.Multiple(() =>
        {
            Assert.That(r.Estimator, Is.EqualTo(GeneDiversityEstimator.NeiChesser1983));
            AssertStats(r.Overall, c.overall, "overall");
            for (int l = 0; l < c.locHo.Length; l++)
            {
                var s = r.Loci[l];
                AssertClose(c.locHo[l], s.Ho, $"locus {l} Ho");
                AssertClose(c.locHs[l], s.Hs, $"locus {l} Hs");
                AssertClose(c.locHt[l], s.Ht, $"locus {l} Ht");
                AssertClose(c.locGst[l], s.Gst, $"locus {l} Gst");
                AssertClose(c.locGstPrime[l], s.GstPrime, $"locus {l} G'st");
                AssertClose(c.locDest[l], s.DJost, $"locus {l} D");
                AssertClose(c.locFis[l], s.Fis, $"locus {l} Fis");
            }
        });
    }

    [TestCaseSource(nameof(Cases))]
    public void AlleleSampling_MatchesMmod(Case c)
    {
        var r = CalculateNeiGst(Parse(c.Data), GeneDiversityEstimator.AlleleSampling);
        Assert.Multiple(() =>
        {
            AssertClose(c.mmodGst, r.Overall.Gst, "Gst_Nei global");
            AssertClose(c.mmodHedrick, r.Overall.GstHedrick, "Gst_Hedrick global");
            AssertClose(c.mmodD, r.Overall.DJost, "D_Jost global");
            for (int l = 0; l < c.mmodLocGst.Length; l++)
            {
                AssertClose(c.mmodLocGst[l], r.Loci[l].Gst, $"locus {l} Gst_Nei");
                AssertClose(c.mmodLocHedrick[l], r.Loci[l].GstHedrick, $"locus {l} Gst_Hedrick");
                AssertClose(c.mmodLocD[l], r.Loci[l].DJost, $"locus {l} D_Jost");
            }
            Assert.That(r.Overall.Ho, Is.NaN);
            Assert.That(r.Overall.Fis, Is.NaN);
        });
    }

    [Test]
    public void NeiChesser_HedrickEqualsStandardisedForm()
    {
        // hierfstat Fstp / (1 - Hs) = Hedrick's G'st only up to the Hs of the same estimator; check the identity
        // G'st_Hedrick = s·Dst / ((s·Ht - Hs)(1 - Hs)) directly.
        var o = CalculateNeiGst(Parse(Cases[0].Data)).Overall;
        const int s = 3;
        Assert.That(o.GstHedrick, Is.EqualTo(s * o.Dst / ((s * o.Ht - o.Hs) * (1 - o.Hs))).Within(1e-15));
    }

    [Test]
    public void NeiGst_UndefinedLoci_AreNaNAndLeftOutOfMeans()
    {
        var good = Parse("11 12 22 12 11|12 22 11 11 12|22 22 12 11 12");
        var onePop = Parse("11 12 22 12|--");
        var both = good.Concat(onePop).ToList();
        var a = CalculateNeiGst(good);
        var b = CalculateNeiGst(both);
        Assert.Multiple(() =>
        {
            Assert.That(b.Loci[1].Hs, Is.NaN);
            Assert.That(b.LociAnalysed, Is.EqualTo(1));
            Assert.That(b.Overall.Gst, Is.EqualTo(a.Overall.Gst).Within(1e-15));
        });
        Assert.That(CalculateNeiGst(Parse("11|12")).Overall.Gst, Is.NaN, "harmonic mean sample size 1");
        Assert.That(CalculateNeiGst(Array.Empty<IReadOnlyList<IReadOnlyList<(int, int)>>>()).Overall.Gst, Is.NaN);
    }

    [Test]
    public void NeiGst_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => CalculateNeiGst(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateNeiGst(Parse(Cases[0].Data), (GeneDiversityEstimator)7));
    }

    [Test]
    public void CalculateNeiGst_OverallWithUnitWithinDiversity_IsNaNNotInfinite()
    {
        // One heterozygote per population, mmod form (2n/(2n−1)·H): Hs = 1 exactly and Ht = 0.75, so
        // Hedrick's G'st and Jost's D divide by 1 − Hs = 0: undefined, as at locus level (found by B16 fuzzing).
        var locus = new[] { new[] { (0, 1) }, new[] { (0, 1) } };

        var result = CalculateNeiGst(new[] { locus }, GeneDiversityEstimator.AlleleSampling);

        Assert.Multiple(() =>
        {
            Assert.That(result.Overall.Hs, Is.EqualTo(1.0));
            Assert.That(result.Overall.Ht, Is.EqualTo(0.75));
            Assert.That(result.Overall.Gst, Is.EqualTo(-1.0 / 3).Within(1e-15));
            Assert.That(result.Overall.GstHedrick, Is.NaN);
            Assert.That(result.Overall.DJost, Is.NaN);
            Assert.That(result.Loci[0].DJost, Is.NaN);
        });
    }
}
