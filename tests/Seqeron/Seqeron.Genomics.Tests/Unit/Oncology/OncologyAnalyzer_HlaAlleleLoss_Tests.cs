// ONCO-HLA-001 — LOHHLA steps 3-5: allele copy number, allelic imbalance and LOH from allele-specific coverage
// Source: McGranahan N et al. (2017). Cell 171(6):1259–1271, STAR Methods; reference code mskcc/lohhla LOHHLAscript.R.
// Expected numbers: output of the original LOHHLA code (R 4.3.3) on the same synthetic loci,
// tools/review/oracles/B25/hla_lohhla_oracle.R.

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_HlaAlleleLoss_Tests
{
    #region Synthetic locus (same generator as the R oracle)

    private static List<HlaPositionDepth> Locus(long seed, int from, int to, int percent)
    {
        long x = seed;
        long Next() => x = 16807 * x % 2147483647;
        var depths = new List<HlaPositionDepth>();
        for (int position = from; position <= to; position++)
        {
            long r = Next();
            long normal = r % 17 == 0 ? 20 : 50 + r % 41;
            long tumor = normal * percent * (80 + Next() % 41) / 10000;
            depths.Add(new HlaPositionDepth(position, (int)tumor, (int)normal));
        }

        return depths;
    }

    private static IEnumerable<int> Steps(int from, int to, int by)
    {
        for (int p = from; p <= to; p += by)
        {
            yield return p;
        }
    }

    // Substitutions, a 3-base gap in allele 2 (500..502 against 500) and a 2-base gap in allele 1 (700 against 697, 698).
    private static readonly HlaMismatchSite[] Sites =
    [
        .. Steps(60, 497, 23).Select(p => new HlaMismatchSite(p, p)),
        new(500, 500), new(501, 500), new(502, 500),
        .. Steps(520, 690, 17).Select(p => new HlaMismatchSite(p, p - 3)),
        new(700, 697), new(700, 698),
        .. Steps(720, 960, 29).Select(p => new HlaMismatchSite(p, p - 1)),
    ];

    private static HlaAlleleCoverage Coverage(string name, List<HlaPositionDepth> depths, IEnumerable<int> mismatches)
    {
        HashSet<int> positions = [.. mismatches];
        return new HlaAlleleCoverage(name, depths, depths
            .Where(d => positions.Contains(d.Position))
            .Select(d => new HlaPositionDepth(d.Position, d.TumorDepth / 8, d.NormalDepth / 8))
            .ToList());
    }

    private static HlaAlleleCoverage Allele1(int percent) =>
        Coverage("HLA-A*01:01:01:01", Locus(12345, 41, 1000, percent), Sites.Select(s => s.Position1));

    private static HlaAlleleCoverage Allele2(int percent) =>
        Coverage("HLA-A*24:02:01:01", Locus(67890, 38, 990, percent), Sites.Select(s => s.Position2));

    private static readonly HlaAlleleLossOptions LohOptions =
        new() { TumorPurity = 0.6, TumorPloidy = 2.3, LibrarySizeFactor = 1.15 };

    #endregion

    #region Comparison with the original LOHHLA code

    public sealed record Expected(
        double LogR1, double LogR2, int SiteCount, double Support,
        double?[][] Copies, // withBAFBin, withoutBAFBin, withBAF, withoutBAF, each for allele 1 then 2: median, lower, upper
        double PairedUnique, double UnpairedUnique, double PairedAll, double UnpairedAll,
        double SiteMedian1, double SiteMedian2, HlaLohResult Loh);

    private static IEnumerable<TestCaseData> OracleCases()
    {
        yield return new TestCaseData(130, 25, LohOptions,
            new Expected(0.55531246015325353, -1.8465503360664655, 39, 100,
                [
                    [2.0805093616393919, 1.9111953874565388, 2.192172463883642],
                    [-0.21896255886782956, -0.35257923146507997, -0.019216321726666652],
                    [2.0078531726712097, 1.9679186433669862, 2.062185268763753],
                    [-0.15961724676483727, -0.16589415860846646, -0.14857466265683161],
                    [2.0732240437158462, 1.9672912125220907, 2.2310614850467703],
                    [-0.19586854460093914, -0.21256690767698055, -0.15920140587022516],
                    [1.9762550200803206, 1.8817957850507037, 2.0964378691644017],
                    [-0.15776709401709427, -0.18347904129674042, -0.14571355528296923],
                ],
                6.6484789555499499e-35, 8.9826196542214359e-56, 7.2904779844481537e-37, 1.3420942201327828e-63,
                2.0452769808036937, -0.17871325036306562, new HlaLohResult(true, HlaLostAllele.Allele2, true))).SetArgDisplayNames("LOH of allele 2");
        yield return new TestCaseData(100, 98, new HlaAlleleLossOptions { TumorPurity = 0.7, TumorPloidy = 2, LibrarySizeFactor = 0.97 },
            new Expected(-0.061538061818747061, -0.09173217757871252, 39, 53.846153846153847,
                [
                    [1.0314527331306267, 0.7721988451887204, 1.2371860141618003],
                    [0.80722924235712457, 0.59507744397924645, 1.0905979590829735],
                    [0.93866666666666665, 0.91075124528055484, 0.96892608236692201],
                    [0.92180046011031236, 0.90688463795353724, 0.9386051174748633],
                    [0.97985948477751761, 0.91257648845748185, 1.0476328116807931],
                    [0.84166666666666679, 0.78701375894658643, 0.91938950275065179],
                    [0.92375215146299483, 0.86904793879906517, 0.97892670323454889],
                    [0.92019047619047623, 0.86353690920072201, 0.95942987351097109],
                ],
                0.94547616774818888, 0.94125453519514557, 0.79101345221661634, 0.7748292173923812,
                0.95631160170373231, 0.89127545839091837, new HlaLohResult(false, HlaLostAllele.None, false))).SetArgDisplayNames("balanced");
        yield return new TestCaseData(115, 2, new HlaAlleleLossOptions { TumorPurity = 0.8, TumorPloidy = 3.1, LibrarySizeFactor = 1.3 },
            new Expected(0.55479385784083823, -5.6982643926003256, 39, 100,
                [
                    [2.4296166432912578, 2.3758630413856614, 2.4662362855037223],
                    [-0.21830823716888242, -0.22456198346599249, -0.20457880948954948],
                    [2.3931974921630097, 2.3521737761145278, 2.4506209743250666],
                    [-0.21794370147745365, -0.21850450002870919, -0.21698967924071452],
                    [2.4736065573770496, 2.3626952080309871, 2.6241528474200542],
                    [-0.21657142857142864, -0.22246909352222749, -0.21548590972714571],
                    [2.3719277108433734, 2.2772803815363334, 2.4916938228554892],
                    [-0.21507462686567158, -0.22228374038030826, -0.2140398314156165],
                ],
                2.5688988626305393e-39, 3.1895474026499663e-66, 5.9059153554828254e-21, 2.3678590243249717e-21,
                2.4306024942611435, -0.217559016000274, new HlaLohResult(true, HlaLostAllele.Allele2, true))).SetArgDisplayNames("allele 2 nearly absent");
        yield return new TestCaseData(1, 2, new HlaAlleleLossOptions { TumorPurity = 0.8, TumorPloidy = 3.1, LibrarySizeFactor = 1.3 },
            new Expected(double.NegativeInfinity, -5.6982643926003256, 39, 100,
                [
                    [-0.24999999999999994, null, null],
                    [-0.21608695652173904, -0.21651226253042155, -0.21581965506412784],
                    [-0.24999999999999994, null, null],
                    [-0.21794370147745365, -0.21850450002870919, -0.21698967924071452],
                    [-0.24999999999999994, null, null],
                    [-0.2160851756550963, -0.21796464439409041, -0.21451580031846273],
                    [-0.24999999999999994, null, null],
                    [-0.21507462686567158, -0.22228374038030826, -0.2140398314156165],
                ],
                0.01108964344732709, 0.0097922678308773013, 1.5993745352285921e-20, 1.5993745352285921e-20,
                -0.24999999999999994, -0.21608695652173904, new HlaLohResult(false, HlaLostAllele.Both, false))).SetArgDisplayNames("nearly no tumour reads");
        yield return new TestCaseData(130, 25, LohOptions with { HasMatchedNormal = false },
            new Expected(1.5133862144149723, -1.0473057147783567, 45, 100,
                [
                    [4.5124053016792454, 4.189755907037167, 4.8378635056467481],
                    [0.17797581398150647, -0.064515046753272631, 0.5594762792306468],
                    [4.461021505376344, 4.3611985382730651, 4.5999125728380452],
                    [0.27096774193548373, 0.25562782974154485, 0.30584170430863411],
                    [4.5782258064516128, 3.9747885136205348, 4.801214217220906],
                    [0.2123655913978495, 0.16109396634854153, 0.30828647399964043],
                    [4.5782258064516128, 3.9581247844752392, 4.7945719084156009],
                    [0.21236559139784933, 0.16029731607682657, 0.307567372098629],
                ],
                8.4747349666806118e-26, 7.8783877274282462e-38, 1.1970113707564836e-24, 4.8623289848234935e-38,
                4.5049582891179432, 0.2494180238287938, new HlaLohResult(true, HlaLostAllele.Allele2, true))).SetArgDisplayNames("no matched normal");
        yield return new TestCaseData(60, 140, new HlaAlleleLossOptions { TumorPurity = 0.45, TumorPloidy = 3.4, LibrarySizeFactor = 0.8, MinimumNormalDepth = 60, BinSize = 400 },
            new Expected(-1.0588936890535685, 0.16349873228287926, 19, 100,
                [
                    [0.2143331929228911, -0.81077601829774371, 1.2394424041435257],
                    [1.8860918601005254, 0.94776960760250051, 2.8244141125985505],
                    [0.15056016045516862, 0.063017605812696484, 0.23810271509764075],
                    [2.0595929844996403, 1.8745967768577489, 2.2445891921415315],
                    [0.19274853801169581, 0.094273050254113255, 0.28232137423812592],
                    [1.8493106244931068, 1.7698493088871452, 2.2134381050321004],
                    [0.1804444444444443, 0.075529504656095273, 0.25407674221377119],
                    [2.0506666666666664, 1.8795744387051818, 2.2192450365976355],
                ],
                2.185254410407857e-12, 1.9047348661194738e-17, 3.7117724861289156e-14, 1.1789836194553227e-21,
                0.21571674146425893, 1.8847083115591574, new HlaLohResult(true, HlaLostAllele.Allele1, true))).SetArgDisplayNames("bin 400, depth > 60");
    }

    [TestCaseSource(nameof(OracleCases))]
    public void EstimateHlaAlleleLoss_SyntheticLocus_EqualsOriginalLohhla(
        int percent1, int percent2, HlaAlleleLossOptions options, Expected expected)
    {
        HlaAlleleLossEstimate r = OncologyAnalyzer.EstimateHlaAlleleLoss(Allele1(percent1), Allele2(percent2), Sites, options);
        HlaAlleleLossEstimate perBinMedian = OncologyAnalyzer.EstimateHlaAlleleLoss(
            Allele1(percent1), Allele2(percent2), Sites, options with { BinSummary = HlaBinSummary.SiteMedian });

        HlaCopyNumberEstimate?[] actual =
        [
            r.Allele1CopyNumbers.BinnedWithBaf, r.Allele2CopyNumbers.BinnedWithBaf,
            r.Allele1CopyNumbers.BinnedWithoutBaf, r.Allele2CopyNumbers.BinnedWithoutBaf,
            r.Allele1CopyNumbers.PerSiteWithBaf, r.Allele2CopyNumbers.PerSiteWithBaf,
            r.Allele1CopyNumbers.PerSiteWithoutBaf, r.Allele2CopyNumbers.PerSiteWithoutBaf,
        ];
        Assert.Multiple(() =>
        {
            Assert.That(r.Assessment, Is.EqualTo(HlaLossAssessment.Assessed));
            Assert.That(r.Warnings, Is.EqualTo(HlaLossWarnings.None));
            AssertClose(r.Allele1MedianLogR, expected.LogR1, "logR 1");
            AssertClose(r.Allele2MedianLogR, expected.LogR2, "logR 2");
            Assert.That(r.CoveredMismatchSites, Is.EqualTo(expected.SiteCount));
            AssertClose(r.SupportingSitePercent, expected.Support, "supporting sites");
            for (int i = 0; i < actual.Length; i++)
            {
                AssertClose(actual[i]?.CopyNumber, expected.Copies[i][0], $"copy number {i}");
                AssertClose(actual[i]?.Lower, expected.Copies[i][1], $"lower limit {i}");
                AssertClose(actual[i]?.Upper, expected.Copies[i][2], $"upper limit {i}");
            }

            AssertClose(r.AllelicImbalancePValue, expected.PairedUnique, "paired p");
            AssertClose(r.UnpairedPValue, expected.UnpairedUnique, "unpaired p");
            AssertClose(r.AllReadsPairedPValue, expected.PairedAll, "paired p, all reads");
            AssertClose(r.AllReadsUnpairedPValue, expected.UnpairedAll, "unpaired p, all reads");
            Assert.That(r.Loh, Is.EqualTo(expected.Loh));
            Assert.That(r.LowerCoverageAllele, Is.EqualTo(expected.LogR1 < expected.LogR2 ? HlaLostAllele.Allele1 : HlaLostAllele.Allele2));
            AssertClose(perBinMedian.Allele1CopyNumbers.BinnedWithBaf?.CopyNumber, expected.SiteMedian1, "median per bin, allele 1");
            AssertClose(perBinMedian.Allele2CopyNumbers.BinnedWithBaf?.CopyNumber, expected.SiteMedian2, "median per bin, allele 2");
        });
    }

    private static void AssertClose(double? actual, double? expected, string what)
    {
        if (expected is not double e || double.IsInfinity(e))
        {
            Assert.That(actual, Is.EqualTo(expected), what);
            return;
        }

        Assert.That(actual, Is.Not.Null, what);
        Assert.That(actual!.Value, Is.EqualTo(e).Within(1e-11 * Math.Abs(e)), what);
    }

    #endregion

    #region Behaviour

    // The alleles are treated alike: swapping them swaps the result. Only the bins depend on the order (they are
    // looked up by the allele-1 position), so the unbinned estimates are compared.
    [Test]
    public void EstimateHlaAlleleLoss_SwappedAlleles_SwapsResult()
    {
        HlaMismatchSite[] swapped = Sites.Select(s => new HlaMismatchSite(s.Position2, s.Position1)).ToArray();

        HlaAlleleLossEstimate r = OncologyAnalyzer.EstimateHlaAlleleLoss(Allele1(130), Allele2(25), Sites, LohOptions);
        HlaAlleleLossEstimate s = OncologyAnalyzer.EstimateHlaAlleleLoss(Allele2(25), Allele1(130), swapped, LohOptions);

        Assert.Multiple(() =>
        {
            AssertClose(s.Allele2CopyNumbers.PerSiteWithBaf?.CopyNumber, r.Allele1CopyNumbers.PerSiteWithBaf?.CopyNumber, "BAF, 1");
            AssertClose(s.Allele1CopyNumbers.PerSiteWithBaf?.CopyNumber, r.Allele2CopyNumbers.PerSiteWithBaf?.CopyNumber, "BAF, 2");
            AssertClose(s.AllelicImbalancePValue, r.AllelicImbalancePValue, "p");
            Assert.That(s.Loh, Is.EqualTo(new HlaLohResult(true, HlaLostAllele.Allele1, true)));
            Assert.That(s.LowerCoverageAllele, Is.EqualTo(HlaLostAllele.Allele1));
        });
    }

    // Without purity and ploidy LOHHLA only tests the imbalance (CopyNumLoc = FALSE).
    [Test]
    public void EstimateHlaAlleleLoss_NoPurityAndPloidy_TestsImbalanceOnly()
    {
        HlaAlleleLossEstimate r = OncologyAnalyzer.EstimateHlaAlleleLoss(
            Allele1(130), Allele2(25), Sites, new HlaAlleleLossOptions { LibrarySizeFactor = 1.15 });

        Assert.Multiple(() =>
        {
            Assert.That(r.Allele1CopyNumbers, Is.EqualTo(default(HlaAlleleCopyNumberEstimates)));
            Assert.That(r.Loh, Is.Null);
            AssertClose(r.AllelicImbalancePValue, 6.6484789555499499e-35, "p");
        });
    }

    // A locus shorter than one bin is one bin; copy numbers follow from the formulas: ρ = 1, ψ = 2, T₁/N₁ = 60/40,
    // T₂/N₂ = 20/40 give logR = log2(80/80) = 0, BAF = 0.75, n₁ = 0.75·2 = 1.5, n₂ = 0.5; the differences are constant,
    // so R's t.test (and LOHHLA) gives no p value and no LOH is called.
    [Test]
    public void EstimateHlaAlleleLoss_ShortLocusWithConstantCoverage_HasCopyNumbersButNoPValue()
    {
        static HlaAlleleCoverage Constant(string name, int tumor) =>
            new(name, Enumerable.Range(1, 60).Select(p => new HlaPositionDepth(p, tumor, 40)).ToList(), []);

        HlaAlleleLossEstimate r = OncologyAnalyzer.EstimateHlaAlleleLoss(
            Constant("a", 60), Constant("b", 20), [new(10, 10), new(30, 30)],
            new HlaAlleleLossOptions { TumorPurity = 1.0, TumorPloidy = 2.0 });

        Assert.Multiple(() =>
        {
            Assert.That(r.Allele1CopyNumbers.BinnedWithBaf, Is.EqualTo(new HlaCopyNumberEstimate(1.5, null, null)));
            Assert.That(r.Allele2CopyNumbers.BinnedWithBaf, Is.EqualTo(new HlaCopyNumberEstimate(0.5, null, null)));
            Assert.That(r.Allele1CopyNumbers.PerSiteWithoutBaf?.CopyNumber, Is.EqualTo(1.5).Within(1e-15));
            Assert.That(r.AllelicImbalancePValue, Is.Null);
            Assert.That(r.Loh, Is.Null);
            Assert.That(r.Warnings, Is.EqualTo(HlaLossWarnings.FewMismatchSites));
        });
    }

    [Test]
    public void EstimateHlaAlleleLoss_NotAssessableLoci_ReportReason()
    {
        HlaAlleleCoverage a = Allele1(100);
        HlaAlleleCoverage b = Allele2(100);
        HlaLossAssessment Assess(HlaAlleleCoverage x, HlaAlleleCoverage y, params HlaMismatchSite[] sites) =>
            OncologyAnalyzer.EstimateHlaAlleleLoss(x, y, sites, LohOptions).Assessment;

        Assert.Multiple(() =>
        {
            Assert.That(Assess(a, a, Sites), Is.EqualTo(HlaLossAssessment.NoMismatchSites), "homozygous");
            Assert.That(Assess(a, b), Is.EqualTo(HlaLossAssessment.NoMismatchSites));
            Assert.That(Assess(a, new HlaAlleleCoverage("x", [], []), Sites), Is.EqualTo(HlaLossAssessment.NoCoveredPosition));
            Assert.That(Assess(a, new HlaAlleleCoverage("x", [new(60, 10, 30)], []), Sites),
                Is.EqualTo(HlaLossAssessment.NoCoveredPosition), "a normal depth of exactly 30 does not pass '> 30'");
            Assert.That(Assess(a, b, new HlaMismatchSite(5000, 60)), Is.EqualTo(HlaLossAssessment.NoCoveredMismatchSite));
        });
    }

    // LOHHLA: "Check that the HLA type is correct" when one allele has < 5 % of the covered mismatches of the other.
    [Test]
    public void EstimateHlaAlleleLoss_AlleleWithFewCoveredMismatches_WarnsAboutItsType()
    {
        HlaAlleleCoverage few = Allele2(100);
        few = few with { Depths = few.Depths.Where(d => d.Position == 60).ToList() };

        HlaAlleleLossEstimate r = OncologyAnalyzer.EstimateHlaAlleleLoss(Allele1(100), few, Sites, LohOptions);

        Assert.That(r.Warnings, Is.EqualTo(HlaLossWarnings.CheckAllele2Type));
    }

    private static readonly HlaAlleleLossOptions[] InvalidOptions =
    [
        new() { TumorPurity = 0.5 },
        new() { TumorPloidy = 2 },
        new() { TumorPurity = 0, TumorPloidy = 2 },
        new() { TumorPurity = 1.01, TumorPloidy = 2 },
        new() { TumorPurity = double.NaN, TumorPloidy = 2 },
        new() { TumorPurity = 0.5, TumorPloidy = 0 },
        new() { TumorPurity = 0.5, TumorPloidy = double.PositiveInfinity },
        new() { LibrarySizeFactor = 0 },
        new() { LibrarySizeFactor = double.NaN },
        new() { MinimumNormalDepth = -1 },
        new() { BinSize = 0 },
        new() { BinSummary = (HlaBinSummary)7 },
    ];

    [TestCaseSource(nameof(InvalidOptions))]
    public void EstimateHlaAlleleLoss_InvalidOption_ThrowsArgumentException(HlaAlleleLossOptions options)
    {
        Assert.That(() => OncologyAnalyzer.EstimateHlaAlleleLoss(Allele1(100), Allele2(100), Sites, options),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    [Test]
    public void EstimateHlaAlleleLoss_InvalidDepths_Throw()
    {
        HlaAlleleCoverage a = Allele1(100);
        void Rejects(HlaAlleleCoverage bad) => Assert.That(
            () => OncologyAnalyzer.EstimateHlaAlleleLoss(a, bad, Sites), NUnit.Framework.Throws.InstanceOf<ArgumentException>());

        Assert.Multiple(() =>
        {
            Rejects(new HlaAlleleCoverage("x", [new(1, -1, 40)], []));
            Rejects(new HlaAlleleCoverage("x", [new(1, 1, 40), new(1, 2, 40)], []));
            Rejects(new HlaAlleleCoverage("x", [], [new(1, 1, -2)]));
            Rejects(null!);
        });
    }

    #endregion

    #region FindHlaMismatchSites / CountHlaUniqueReads

    // Positions from LOHHLA's getMisMatchPositionsPairwiseAlignment on Biostrings 2.70.2 pairwiseAlignment
    // (local, +2/−1, gapOpening −2, gapExtension −4): score 64; seq1 7 20 21 36, seq2 7 20 20 34.
    [Test]
    public void FindHlaMismatchSites_LocalAffineAlignment_EqualsLohhla()
    {
        AlignmentResult alignment = SequenceAligner.LocalAlignAffine(
            "ACGTACGTTAGCCATGGATCCGATTACAGGCATCGATCGGAT", "ACGTACCTTAGCCATGGATGATTACAGGCATCGTTCGGAT", new ScoringMatrix(2, -1, -2, -4));

        Assert.Multiple(() =>
        {
            Assert.That(alignment.Score, Is.EqualTo(64));
            Assert.That(OncologyAnalyzer.FindHlaMismatchSites(alignment),
                Is.EqualTo(new HlaMismatchSite[] { new(7, 7), new(20, 20), new(21, 20), new(36, 34) }));
        });
    }

    // The local alignment starts at base 6 / 3 (Biostrings start()); LOHHLA reports 7 for the first mismatch, which is
    // base 12 (G) of sequence 1 and base 9 (C) of sequence 2, the coordinates that the reads have.
    [Test]
    public void FindHlaMismatchSites_TrimmedLocalAlignment_UsesSequenceCoordinates()
    {
        const string allele1 = "GGGGGACGTACGTTAGCCATGGATCCGATTACAGGC";
        const string allele2 = "TTACGTACCTTAGCCATGGATCCGACACAGGC";

        HlaMismatchSite first = OncologyAnalyzer.FindHlaMismatchSites(
            SequenceAligner.LocalAlignAffine(allele1, allele2, new ScoringMatrix(2, -1, -2, -4)))[0];

        Assert.Multiple(() =>
        {
            Assert.That(first, Is.EqualTo(new HlaMismatchSite(12, 9)));
            Assert.That(allele1[first.Position1 - 1], Is.EqualTo('G'));
            Assert.That(allele2[first.Position2 - 1], Is.EqualTo('C'));
        });
    }

    [Test]
    public void FindHlaMismatchSites_EmptyOrInvalidAlignment()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.FindHlaMismatchSites(AlignmentResult.Empty), Is.Empty);
            Assert.That(() => OncologyAnalyzer.FindHlaMismatchSites(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
            Assert.That(() => OncologyAnalyzer.FindHlaMismatchSites(AlignmentResult.Empty with { AlignedSequence1 = "A" }),
                NUnit.Framework.Throws.TypeOf<ArgumentException>());
        });
    }

    // bedtools 2.31.1: intersect -loj, then the first row of every read name -> 10: 2, 20: 2, 30: 1.
    [Test]
    public void CountHlaUniqueReads_ReadCoveringSeveralSites_CountsAtFirstSite()
    {
        HlaReadSpan[] reads =
        [
            new("r1/1", 1, 9), new("r2/1", 5, 25), new("r3/1", 10, 30), new("r4/1", 11, 19), new("r5/1", 16, 40),
            new("r6/1", 29, 29), new("r7/1", 30, 40), new("r3/2", 13, 22), new("r8/1", 31, 50),
        ];

        IReadOnlyDictionary<int, int> counts = OncologyAnalyzer.CountHlaUniqueReads(reads, [30, 10, 20, 20, 90]);

        Assert.That(counts, Is.EquivalentTo(new Dictionary<int, int> { [10] = 2, [20] = 2, [30] = 1, [90] = 0 }));
    }

    [Test]
    public void CountHlaUniqueReads_ReversedSpan_ThrowsArgumentException()
    {
        Assert.That(() => OncologyAnalyzer.CountHlaUniqueReads([new("r", 5, 4)], [1]),
            NUnit.Framework.Throws.TypeOf<ArgumentException>());
    }

    // R 4.3.3 qt().
    [TestCase(0.975, 1, 12.706204736174694)]
    [TestCase(0.975, 2, 4.3026527297494619)]
    [TestCase(0.975, 9, 2.2621571627982049)]
    [TestCase(0.975, 91, 1.9863771544186175)]
    [TestCase(0.975, 3.7, 2.8675207071911917)]
    [TestCase(0.975, 100000, 1.9599877075346088)]
    [TestCase(0.1, 5, -1.4758840488244802)]
    [TestCase(0.6, 5, 0.26718086570414518)]
    [TestCase(1e-12, 5, -393.95695957760387)]
    [TestCase(0.5, 5, 0.0)]
    public void StudentTQuantile_EqualsR(double probability, double degreesOfFreedom, double expected)
    {
        Assert.That(StatisticsHelper.StudentTQuantile(probability, degreesOfFreedom),
            Is.EqualTo(expected).Within(1e-13 * Math.Abs(expected)));
    }

    [TestCase(0.0, 5)]
    [TestCase(1.0, 5)]
    [TestCase(double.NaN, 5)]
    [TestCase(0.5, 0)]
    public void StudentTQuantile_OutOfRange_Throws(double probability, double degreesOfFreedom)
    {
        Assert.That(() => StatisticsHelper.StudentTQuantile(probability, degreesOfFreedom),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion
}
