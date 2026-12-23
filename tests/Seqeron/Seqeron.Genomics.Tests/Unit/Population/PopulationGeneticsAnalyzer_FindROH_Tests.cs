// POP-ROH-001 — Runs of Homozygosity (PLINK --homozyg scanning window, consecutive runs) and F_ROH
// Evidence: docs/Evidence/POP-ROH-001-Evidence.md
// TestSpec: tests/TestSpecs/POP-ROH-001.md
// Expected runs: FindROH from PLINK 1.90b7.2 (--homozyg); FindROHConsecutive from detectRUNS
// consecutiveRUNS.run (Marras et al. 2015). F_ROH = ΣL_roh / L_auto (McQuillan et al. 2008).

using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

[TestFixture]
public class PopulationGeneticsAnalyzer_FindROH_Tests
{
    private const double Tol = 1e-12;

    // n SNPs at positions 0, spacing, 2·spacing, …; heterozygous at the listed indices.
    private static List<(int Position, int Genotype)> Snps(int n, int spacing, params int[] hetIndices)
    {
        var het = new HashSet<int>(hetIndices);
        return Enumerable.Range(0, n).Select(i => (i * spacing, het.Contains(i) ? 1 : 0)).ToList();
    }

    // '.' homozygous, 'h' heterozygous, 'm' missing; positions first, first + spacing, …
    private static List<(int Position, int Genotype)> Track(string calls, int first, int spacing) =>
        calls.Select((c, i) => (first + i * spacing, c == 'h' ? 1 : c == 'm' ? -1 : 0)).ToList();

    private const string Mixed =
        "hh.h.hh.hhhhh.hh.m.hmh.hhhh.h................h....m................m..mm.m................h.......m" +
        "...........m....h....hhh.hhhhhhhhhhh..hhhhh.m..hhhh.hhm.h.h.m";

    #region FindROH — PLINK scanning window

    [Test]
    public void FindROH_SingleHomozygousRun_ReportsExactBoundsAndCount()
    {
        var roh = FindROH(Snps(100, 20_000)).ToList();

        Assert.That(roh, Is.EqualTo(new[] { (0, 1_980_000, 100) }));
    }

    // Three adjacent hets: PLINK leaves runs of 99 and 96 SNPs, both below --homozyg-snp 100.
    [Test]
    public void FindROH_HetCluster_MatchesPlinkAtTwoSnpThresholds()
    {
        var snps = Snps(200, 20_000, 100, 101, 102);

        Assert.Multiple(() =>
        {
            Assert.That(FindROH(snps), Is.Empty);
            Assert.That(FindROH(snps, minSnps: 50),
                Is.EqualTo(new[] { (0, 1_960_000, 99), (2_080_000, 3_980_000, 96) }));
        });
    }

    // Without --homozyg-het the final run keeps the het that the window tolerates.
    [Test]
    public void FindROH_IsolatedHeterozygote_IsInsideRunByDefault()
    {
        var roh = FindROH(Snps(120, 20_000, 60)).ToList();

        Assert.That(roh, Is.EqualTo(new[] { (0, 2_380_000, 120) }));
    }

    // Window scanning, --homozyg-het splitting, threshold and missing limits on one mixed track.
    [TestCase(null, 1, 5, 0.05, "300000-1200000:91")]
    [TestCase(0, 1, 5, 0.05, "300000-450000:16;470000-900000:44;920000-1150000:24")]
    [TestCase(1, 1, 5, 0.05, "300000-900000:61;910000-1150000:25")]
    [TestCase(null, 0, 5, 0.05, "470000-900000:44;920000-1150000:24")]
    [TestCase(null, 1, 5, 0.5, "390000-1110000:73")]
    [TestCase(null, 1, 0, 0.05, "300000-500000:21;750000-980000:24")]
    public void FindROH_MixedTrack_MatchesPlink(int? maxHet, int windowHet, int windowMissing, double threshold, string expected)
    {
        var roh = FindROH(Track(Mixed, 10_000, 10_000), minSnps: 10, minLength: 100_000,
            maxHeterozygotes: maxHet, windowSnps: 20, windowMaxHeterozygotes: windowHet,
            windowMaxMissing: windowMissing, windowThreshold: threshold);

        Assert.That(string.Join(";", roh.Select(r => $"{r.Start}-{r.End}:{r.SnpCount}")), Is.EqualTo(expected));
    }

    // PLINK: no ROH on a chromosome with fewer SNPs than the window; with exactly 50 SNPs its
    // hit-rate denominator leaves only SNPs 30..49 eligible.
    [Test]
    public void FindROH_ChromosomeAroundWindowSize_MatchesPlink()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindROH(Snps(49, 20_000), minSnps: 10, minLength: 1_000), Is.Empty);
            Assert.That(FindROH(Snps(50, 20_000), minSnps: 10, minLength: 1_000),
                Is.EqualTo(new[] { (600_000, 980_000, 20) }));
        });
    }

    // --homozyg-gap splits only when the distance exceeds the limit.
    [Test]
    public void FindROH_Gap_SplitsOnlyWhenExceeded()
    {
        var atLimit = Enumerable.Range(0, 10).Select(i => (i < 5 ? i * 1_000 : 999_000 + i * 1_000, 0)).ToList();
        var above = atLimit.Select((s, i) => (i < 5 ? s.Item1 : s.Item1 + 1, 0)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(FindROH(atLimit, minSnps: 2, minLength: 1, windowSnps: 3, maxBpPerSnp: 1_000_000_000),
                Is.EqualTo(new[] { (0, 1_008_000, 10) }));
            Assert.That(FindROH(above, minSnps: 2, minLength: 1, windowSnps: 3),
                Is.EqualTo(new[] { (0, 4_000, 5), (1_004_001, 1_008_001, 5) }));
        });
    }

    // PLINK length is End − Start + 1 = 9001 bp: passes --homozyg-kb 9.001, not 9.002;
    // passes a density of 901 bp/SNP, not 900.
    [Test]
    public void FindROH_LengthAndDensity_UsePlinkInclusiveLength()
    {
        var snps = Snps(10, 1_000);

        Assert.Multiple(() =>
        {
            Assert.That(FindROH(snps, minSnps: 2, minLength: 9_001, windowSnps: 5), Has.Exactly(1).Items);
            Assert.That(FindROH(snps, minSnps: 2, minLength: 9_002, windowSnps: 5), Is.Empty);
            Assert.That(FindROH(snps, minSnps: 2, minLength: 1, windowSnps: 5, maxBpPerSnp: 901), Has.Exactly(1).Items);
            Assert.That(FindROH(snps, minSnps: 2, minLength: 1, windowSnps: 5, maxBpPerSnp: 900), Is.Empty);
            Assert.That(FindROH(snps, minSnps: 11, minLength: 1, windowSnps: 5), Is.Empty);
        });
    }

    [Test]
    public void FindROH_UnsortedInputAndHomozygousAlternate_GiveTheSameRun()
    {
        var snps = Snps(100, 20_000).Select((s, i) => (s.Position, Genotype: i % 2 == 0 ? 0 : 2))
            .Reverse().ToList();

        Assert.That(FindROH(snps), Is.EqualTo(new[] { (0, 1_980_000, 100) }));
    }

    [Test]
    public void FindROH_EmptyInput_ReturnsEmpty()
    {
        Assert.That(FindROH(new List<(int, int)>()), Is.Empty);
    }

    [Test]
    public void FindROH_InvalidArguments_Throw()
    {
        var snps = Snps(10, 20_000);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FindROH(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, minSnps: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, minLength: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, maxHeterozygotes: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, maxGap: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, windowSnps: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, windowMaxHeterozygotes: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, windowMaxMissing: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, windowThreshold: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, windowThreshold: 1.01));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, windowThreshold: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROH(snps, maxBpPerSnp: 0));
            Assert.Throws<ArgumentException>(() => FindROH(new[] { (1, 3) }).ToList());
        });
    }

    #endregion

    #region FindROHConsecutive — detectRUNS consecutiveRUNS.run

    [TestCase("h.........h", 1, 0, "2000-11000:10")]
    [TestCase("....h....h....", 0, 0, "1000-4000:4;6000-9000:4;11000-14000:4")]
    [TestCase("....h....h....", 1, 0, "1000-9000:9;11000-14000:4")]
    [TestCase(".....hhh.....", 1, 0, "1000-6000:6;9000-13000:5")]
    [TestCase("hh......hh", 1, 0, "3000-9000:7")]
    [TestCase("...mm...mmm...", 0, 2, "1000-8000:8;12000-14000:3")]
    public void FindROHConsecutive_MatchesDetectRuns(string calls, int maxHet, int maxMissing, string expected)
    {
        var roh = FindROHConsecutive(Track(calls, 1_000, 1_000), minSnps: 2, minLength: 1,
            maxHeterozygotes: maxHet, maxMissing: maxMissing);

        Assert.That(string.Join(";", roh.Select(r => $"{r.Start}-{r.End}:{r.SnpCount}")), Is.EqualTo(expected));
    }

    // detectRUNS ends a run when the distance reaches maxGap; length is End − Start.
    [Test]
    public void FindROHConsecutive_GapAndMinimumLength()
    {
        var snps = Snps(10, 1_000);

        Assert.Multiple(() =>
        {
            Assert.That(FindROHConsecutive(snps, minSnps: 2, minLength: 9_000, maxGap: 1_001),
                Is.EqualTo(new[] { (0, 9_000, 10) }));
            Assert.That(FindROHConsecutive(snps, minSnps: 2, minLength: 9_001), Is.Empty);
            Assert.That(FindROHConsecutive(snps, minSnps: 2, minLength: 1, maxGap: 1_000), Is.Empty);
            Assert.That(FindROHConsecutive(snps, minSnps: 11, minLength: 1), Is.Empty);
        });
    }

    [Test]
    public void FindROHConsecutive_InvalidArguments_Throw()
    {
        var snps = Snps(10, 20_000);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FindROHConsecutive(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROHConsecutive(snps, minSnps: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROHConsecutive(snps, minLength: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROHConsecutive(snps, maxHeterozygotes: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROHConsecutive(snps, maxGap: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindROHConsecutive(snps, maxMissing: -1));
        });
    }

    #endregion

    #region CalculateInbreedingFromROH

    [Test]
    public void CalculateInbreedingFromROH_TwoSegments_MatchesFRohFormula()
    {
        var segments = new List<(int, int)> { (0, 10_000_000), (50_000_000, 60_000_000) };

        Assert.That(CalculateInbreedingFromROH(segments, 100_000_000), Is.EqualTo(0.20).Within(Tol));
    }

    // PLINK .hom for this track: 2760.001 kb + 2560.001 kb. McQuillan's L_auto (2,673,768 kb) does not fit Int32.
    [Test]
    public void CalculateInbreedingFromROH_PlinkRunsOverHumanAutosome()
    {
        var runs = FindROH(Enumerable.Range(1, 300)
            .Select(i => (i * 20_000, i > 140 && i <= 170 ? 1 : 0))).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(runs, Is.EqualTo(new[] { (20_000, 2_780_000, 139), (3_440_000, 6_000_000, 129) }));
            Assert.That(CalculateInbreedingFromROH(runs.Select(r => (r.Start, r.End)), 2_673_768_000L),
                Is.EqualTo(5_320_000.0 / 2_673_768_000.0).Within(Tol));
            Assert.That(CalculateInbreedingFromROH(runs.Select(r => (r.Start, r.End + 1)), 2_673_768_000L),
                Is.EqualTo(5_320_002.0 / 2_673_768_000.0).Within(Tol));
        });
    }

    [Test]
    public void CalculateInbreedingFromROH_NoSegments_ReturnsZero()
    {
        Assert.That(CalculateInbreedingFromROH(new List<(int, int)>(), 300_000_000), Is.Zero);
    }

    [Test]
    public void CalculateInbreedingFromROH_InvalidInput_HandledPerContract()
    {
        var segments = new List<(int, int)> { (0, 1_000_000) };

        Assert.Multiple(() =>
        {
            Assert.That(CalculateInbreedingFromROH(segments, 0), Is.NaN);
            Assert.That(CalculateInbreedingFromROH(segments, -1), Is.NaN);
            Assert.Throws<ArgumentNullException>(() => CalculateInbreedingFromROH(null!, 100));
            Assert.Throws<ArgumentException>(() => CalculateInbreedingFromROH(new[] { (10, 5) }, 100));
        });
    }

    #endregion
}
