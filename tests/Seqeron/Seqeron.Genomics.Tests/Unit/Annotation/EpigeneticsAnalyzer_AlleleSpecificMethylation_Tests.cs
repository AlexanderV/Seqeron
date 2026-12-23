// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R2-A1) — AIMER imprinting-like allele-specific methylated regions.
// Source: Luo et al. (2024) Comput Struct Biotechnol J 23:566-576 (Methods 2.3-2.5, Supplementary Fig. S1) and the AIMER 0.1.1
// package examples (MIT): TestData/Epigenetics/aimer_example_bin.bed -> aimer_example_extended.bed (shipped get_bin / bin_extension outputs).
// EM oracle: TestData/Epigenetics/aimer_em_oracle.tsv, an independent numpy transcription of the paper's E/M steps (seeded simulated reads).
// The five get_amr regression coefficients are not published (only in the compiled reference module), so tests use a caller-supplied model.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using AimerBin = EpigeneticsAnalyzer.AimerBin;
using AimerReadCalls = EpigeneticsAnalyzer.AimerReadCalls;
using AimerRegion = EpigeneticsAnalyzer.AimerRegion;

[TestFixture]
public class EpigeneticsAnalyzer_AlleleSpecificMethylation_Tests
{
    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    private static List<string[]> Table(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_AlleleSpecificMethylation_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.Length > 0 && !line.StartsWith('#')) rows.Add(line.Split('\t'));
        }

        return rows;
    }

    // -------- get_bin EM --------

    [Test]
    public void FitAimerBinMixture_MatchesIndependentNumpyTranscription()
    {
        var rows = Table("aimer_em_oracle.tsv");
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (var r in rows)
        {
            var reads = r[4].Split(';').Select(x => x.Split(':')).Select(x => new AimerReadCalls(int.Parse(x[0]), int.Parse(x[1]))).ToList();
            var fit = EpigeneticsAnalyzer.FitAimerBinMixture(reads, D(r[1]), D(r[2]), D(r[3]));
            Assert.Multiple(() =>
            {
                Assert.That(fit.M1, Is.EqualTo(D(r[5])).Within(1e-9), r[0] + " m1");
                Assert.That(fit.M2, Is.EqualTo(D(r[6])).Within(1e-9), r[0] + " m2");
                Assert.That(fit.Alpha1, Is.EqualTo(D(r[7])).Within(1e-9), r[0] + " alpha1");
                Assert.That(fit.LogLikelihood, Is.EqualTo(D(r[8])).Within(1e-6), r[0] + " logL");
                Assert.That(fit.Iterations, Is.EqualTo(int.Parse(r[9])), r[0] + " iterations");
            });
        }
    }

    [Test]
    public void FitAimerBinMixture_ResponsibilitiesSumToAlpha1TimesN()
    {
        var reads = new[] { new AimerReadCalls(5, 0), new AimerReadCalls(0, 6), new AimerReadCalls(4, 1), new AimerReadCalls(1, 5) };
        var fit = EpigeneticsAnalyzer.FitAimerBinMixture(reads);
        Assert.That(fit.Responsibilities.Sum(), Is.EqualTo(fit.Alpha1 * reads.Length).Within(1e-9));
        Assert.That(fit.Responsibilities[0], Is.GreaterThan(0.5));
        Assert.That(fit.Responsibilities[1], Is.LessThan(0.5));
    }

    [Test]
    public void FitAimerBinMixture_StopsAtMaxIterations()
    {
        var reads = Enumerable.Range(0, 20).Select(i => new AimerReadCalls(i % 4, 3 - i % 4)).ToList();
        Assert.That(EpigeneticsAnalyzer.FitAimerBinMixture(reads, maxIterations: 3, tolerance: 0).Iterations, Is.EqualTo(3));
    }

    [Test]
    public void FitAimerBinMixture_Validates()
    {
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.FitAimerBinMixture(null!));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FitAimerBinMixture(Array.Empty<AimerReadCalls>()));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FitAimerBinMixture(new[] { new AimerReadCalls(-1, 2) }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.FitAimerBinMixture(new[] { new AimerReadCalls(1, 2) }, m1Init: 1.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FitAimerBinMixture(new[] { new AimerReadCalls(1, 2) }, maxIterations: 0));
    }

    [Test]
    public void CallAimerBin_DerivesTheGetBinColumns()
    {
        // 12 hypermethylated and 12 hypomethylated reads of 4 CpGs (an imprinted-like bin)
        var reads = Enumerable.Repeat(new AimerReadCalls(4, 0), 12).Concat(Enumerable.Repeat(new AimerReadCalls(0, 4), 12)).ToList();
        var bin = EpigeneticsAnalyzer.CallAimerBin("chr1", 6000, 6300, 15, reads)!;
        Assert.Multiple(() =>
        {
            Assert.That(Math.Max(bin.M1, bin.M2), Is.EqualTo(1.0).Within(1e-6));
            Assert.That(Math.Min(bin.M1, bin.M2), Is.EqualTo(0.0).Within(1e-6));
            Assert.That(bin.Group1Reads + bin.Group2Reads, Is.EqualTo(24));
            Assert.That(bin.MinorFraction, Is.EqualTo(0.5).Within(1e-12));
            Assert.That(bin.AverageMethylation, Is.EqualTo(0.5).Within(1e-12));
            Assert.That(bin.DiffScore, Is.EqualTo(1.0).Within(1e-6));
            Assert.That(bin.Diff, Is.EqualTo(bin.M2 - bin.M1));
            Assert.That(bin.CpGCount, Is.EqualTo(15));
        });
    }

    [Test]
    public void CallAimerBin_FiltersLowCoverageAndLowCpGCount()
    {
        var reads = Enumerable.Repeat(new AimerReadCalls(4, 0), 10).ToList(); // needs > 10
        Assert.That(EpigeneticsAnalyzer.CallAimerBin("chr1", 0, 300, 15, reads), Is.Null);
        reads.Add(new AimerReadCalls(0, 4));
        Assert.That(EpigeneticsAnalyzer.CallAimerBin("chr1", 0, 300, 15, reads), Is.Not.Null);
        Assert.That(EpigeneticsAnalyzer.CallAimerBin("chr1", 0, 300, 4, reads), Is.Null);
        // reads without a CpG are dropped before counting
        var padded = reads.Concat(Enumerable.Repeat(new AimerReadCalls(0, 0), 20)).ToList();
        Assert.That(EpigeneticsAnalyzer.CallAimerBin("chr1", 0, 300, 15, padded)!.Group1Reads + EpigeneticsAnalyzer.CallAimerBin("chr1", 0, 300, 15, padded)!.Group2Reads, Is.EqualTo(11));
    }

    [Test]
    public void CallAimerReadCpGs_CountsBothStrandsThroughTheBismarkCaller()
    {
        //            0123456789
        string refSeq = "ACGTTACGAA"; // CpG at 1 (C) and 6 (C); G of CpG at 2 and 7
        // top-strand read: C kept at 1 (methylated), C->T at 6 (unmethylated)
        var top = new EpigeneticsAnalyzer.BisulfiteRead("ACGTTATGAA", 0);
        var calls = EpigeneticsAnalyzer.CallAimerReadCpGs(refSeq, top, 0, 10);
        Assert.That(calls, Is.EqualTo(new AimerReadCalls(1, 1)));
        // restricting the bin to [0, 5) keeps only the first CpG
        Assert.That(EpigeneticsAnalyzer.CallAimerReadCpGs(refSeq, top, 0, 5), Is.EqualTo(new AimerReadCalls(1, 0)));
    }

    // -------- bin_extension --------

    private static List<AimerBin> ExampleBins() =>
        Table("aimer_example_bin.bed").Select(r =>
        {
            double m1 = D(r[3]);
            double m2 = m1 + D(r[9]); // the file's (unrounded) signed diff = m2 - m1
            return new AimerBin(r[0], int.Parse(r[1]), int.Parse(r[2]), m1, m2, int.Parse(r[5]), int.Parse(r[6]), D(r[8]), int.Parse(r[10]), D(r[11]));
        }).ToList();

    [Test]
    public void ExampleBinFile_HasTheDocumentedShape()
    {
        var bins = ExampleBins();
        Assert.That(bins, Has.Count.EqualTo(239));
        Assert.That(bins[0].MinorFraction * 100, Is.EqualTo(46.88).Within(0.0051)); // the alpha1 column (2 dp)
        Assert.That(bins[0].DiffScore, Is.EqualTo(0.9464048977111246).Within(1e-12));
    }

    [TestCase("chr1")]
    [TestCase("chr5")]
    [TestCase("chr7")]
    [TestCase("chr9")]
    [TestCase("chr11")]
    [TestCase("chr16")]
    public void ExtendAimerBins_ReproducesShippedRegions(string chromosome)
    {
        var expected = Table("aimer_example_extended.bed").Single(r => r[0] == chromosome);
        var region = EpigeneticsAnalyzer.ExtendAimerBins(ExampleBins()).Single(r => r.Chromosome == chromosome);
        Assert.Multiple(() =>
        {
            Assert.That(region.Start, Is.EqualTo(int.Parse(expected[1])));
            Assert.That(region.End, Is.EqualTo(int.Parse(expected[2])));
            Assert.That(region.Length, Is.EqualTo(int.Parse(expected[4])));
            Assert.That(Math.Round(region.Score, 2), Is.EqualTo(D(expected[3])).Within(1e-12));
            Assert.That(region.MaxCpG, Is.EqualTo(int.Parse(expected[5])));
            Assert.That(Math.Round(region.Ratio, 2), Is.EqualTo(D(expected[6])).Within(1e-12));
        });
    }

    private static AimerBin Bin(string chr, int start, double m1, double m2, int r1, int r2, int cg) =>
        new(chr, start, start + 300, m1, m2, r1, r2, 0.5, cg, 0.5);

    [Test]
    public void ExtendAimerBins_JoinsValidBinsWithinTheGapAndIncludesBinsBetween()
    {
        var bins = new[]
        {
            Bin("c", 1000, 0.02, 0.98, 20, 20, 12),   // valid (0.96, 0.5)
            Bin("c", 1300, 0.4, 0.6, 20, 20, 5),      // invalid between
            Bin("c", 1700, 0.02, 0.98, 20, 20, 8),    // valid, gap 100
            Bin("c", 2701, 0.02, 0.98, 20, 20, 30),   // valid, but 701 bp after the previous valid bin ends at 2000 -> new group
        };
        var regions = EpigeneticsAnalyzer.ExtendAimerBins(bins, new EpigeneticsAnalyzer.AimerExtensionOptions { MinMeanDiffScore = 0.7, LongestPerChromosome = false });
        Assert.That(regions.Select(r => (r.Start, r.End, r.BinCount)), Is.EqualTo(new[] { (1000, 2000, 3), (2701, 3001, 1) }));
        Assert.That(regions[0].Score, Is.EqualTo((0.96 + 0.2 + 0.96) / 3).Within(1e-12));
        Assert.That(regions[0].MaxCpG, Is.EqualTo(12));
    }

    [Test]
    public void ExtendAimerBins_AppliesTheValidityAndFinalThresholds()
    {
        // minor fraction 0.3 is not valid (strictly greater); diff score 0.85 is not valid
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(new[] { Bin("c", 0, 0, 1, 30, 70, 20) }), Is.Empty);
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(new[] { Bin("c", 0, 0, 0.85, 50, 50, 20) }), Is.Empty);
        // valid single bin, mean diff 0.9 is not > 0.9
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(new[] { Bin("c", 0, 0.05, 0.95, 50, 50, 20) }), Is.Empty);
        // CpG count must exceed 10
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(new[] { Bin("c", 0, 0, 1, 50, 50, 10) }), Is.Empty);
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(new[] { Bin("c", 0, 0, 1, 50, 50, 11) }), Has.Count.EqualTo(1));
        // mean minor fraction must exceed 0.4
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(new[] { Bin("c", 0, 0, 1, 40, 60, 20) }), Is.Empty);
    }

    [Test]
    public void ExtendAimerBins_KeepsTheLongestRegionPerChromosome()
    {
        var bins = new[]
        {
            Bin("c", 0, 0, 1, 50, 50, 20),
            Bin("c", 5000, 0, 1, 50, 50, 20), Bin("c", 5300, 0, 1, 50, 50, 20),
            Bin("d", 0, 0, 1, 50, 50, 20),
        };
        var longest = EpigeneticsAnalyzer.ExtendAimerBins(bins);
        Assert.That(longest.Select(r => (r.Chromosome, r.Start, r.End)), Is.EquivalentTo(new[] { ("c", 5000, 5600), ("d", 0, 300) }));
        Assert.That(EpigeneticsAnalyzer.ExtendAimerBins(bins, new EpigeneticsAnalyzer.AimerExtensionOptions { LongestPerChromosome = false }), Has.Count.EqualTo(3));
    }

    // -------- get_amr --------

    [Test]
    public void LogisticModel_IsTheSigmoidOfTheLinearPredictor()
    {
        var model = new EpigeneticsAnalyzer.AimerLogisticModel(-4.0, 2.0, 0.001, 0.05, 1.5);
        var region = new AimerRegion("c", 100, 1100, 0.95, 20, 0.45, 3);
        double z = -4.0 + 2.0 * 0.95 + 0.001 * 1000 + 0.05 * 20 + 1.5 * 0.45;
        Assert.That(model.Probability(region), Is.EqualTo(1.0 / (1.0 + Math.Exp(-z))).Within(1e-15));
        Assert.That(new EpigeneticsAnalyzer.AimerLogisticModel(0, 0, 0, 0, 0).Probability(region), Is.EqualTo(0.5));
    }

    [Test]
    public void ScoreAimerRegions_OrdersByProbabilityAndAnnotates()
    {
        var model = new EpigeneticsAnalyzer.AimerLogisticModel(-3.0, 0, 0.001, 0, 0); // longer = more imprinting-like
        var shortRegion = new AimerRegion("chr6", 7000, 7300, 0.95, 20, 0.45, 1);
        var longRegion = new AimerRegion("chr9", 5000, 8000, 0.95, 20, 0.45, 10);
        var genes = new[]
        {
            new EpigeneticsAnalyzer.AimerGene("Peg10", "chr6", 10000, 15000, false),     // TSS 10000: 2700 from the region end
            new EpigeneticsAnalyzer.AimerGene("Rasgrf1", "chr9", 1000, 11000, true),      // TSS 10999: window starts at 7999, inside [5000, 8000)
            new EpigeneticsAnalyzer.AimerGene("Far", "chr9", 20000, 21000, false),
        };
        var known = new[] { new EpigeneticsAnalyzer.AimerKnownDmr("chr9", 7900, 9000, "gdmr9") };
        var tissues = new Dictionary<string, IReadOnlyCollection<string>> { ["Lung"] = new[] { "peg10" }, ["Colon"] = new[] { "Zzz" } };

        var amrs = EpigeneticsAnalyzer.ScoreAimerRegions(new[] { shortRegion, longRegion }, model, genes, known, tissues);
        Assert.Multiple(() =>
        {
            Assert.That(amrs.Select(a => a.Region.Chromosome), Is.EqualTo(new[] { "chr9", "chr6" }));
            Assert.That(amrs[0].Probability, Is.EqualTo(1 / (1 + Math.Exp(0.0))).Within(1e-12)); // z = -3 + 3 = 0
            Assert.That(amrs[0].Genes, Is.EqualTo(new[] { "Rasgrf1" }));
            Assert.That(amrs[0].KnownDmrs, Is.EqualTo(new[] { "gdmr9" }));
            Assert.That(amrs[0].Tissues, Is.Empty);
            Assert.That(amrs[1].Genes, Is.EqualTo(new[] { "Peg10" }));
            Assert.That(amrs[1].Tissues, Is.EqualTo(new[] { "Lung" }));
            Assert.That(amrs[1].KnownDmrs, Is.Empty);
        });

        var excluded = EpigeneticsAnalyzer.ScoreAimerRegions(new[] { shortRegion, longRegion }, model, genes, known, tissues, excludedTissue: "lung");
        Assert.That(excluded.Select(a => a.Region.Chromosome), Is.EqualTo(new[] { "chr9" }));

        var narrow = EpigeneticsAnalyzer.ScoreAimerRegions(new[] { shortRegion }, model, genes, tssWindow: 2000);
        Assert.That(narrow[0].Genes, Is.Empty);
    }

    [Test]
    public void ScoreAimerRegions_Validates()
    {
        var model = new EpigeneticsAnalyzer.AimerLogisticModel(0, 0, 0, 0, 0);
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.ScoreAimerRegions(null!, model));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.ScoreAimerRegions(Array.Empty<AimerRegion>(), null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.ScoreAimerRegions(Array.Empty<AimerRegion>(), model, tssWindow: -1));
    }
}
