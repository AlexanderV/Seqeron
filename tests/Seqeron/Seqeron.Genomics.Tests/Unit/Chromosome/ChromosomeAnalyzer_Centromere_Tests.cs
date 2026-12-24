using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for AnalyzeCentromere and FindCentromereCandidates (CHROM-CENT-001).
///
/// Evidence: Melters et al. (2013) Genome Biology 14:R10 (the most abundant tandem repeat is the candidate centromeric
/// repeat), quarTeT CentroMiner (Lin et al. 2023; parameters), Levan et al. (1964) (arm ratio), CHM13v2.0 censat track.
/// TestSpec: TestSpecs/CHROM-CENT-001.md
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_Centromere_Tests
{
    /// <summary>An array may run a few chance matches into its flank.</summary>
    private const int EdgeTolerance = 15;

    private static string Random(int length, int seed) => SyntheticSatellite.Random(length, seed);

    /// <summary>The seed differs from those of the flanks, which would otherwise start with a copy of the monomer.</summary>
    private static string Satellite(int length, int period = 171, int seed = 1000) =>
        SyntheticSatellite.Array(length, period, seed);

    private static CentromereSearchParameters Limits(int minRegionLength, int maxGap) =>
        new() { MinRegionLength = minRegionLength, MaxGap = maxGap };

    private static void AssertRegion(CentromereCandidate region, int start, int end)
    {
        Assert.That(region.Start, Is.EqualTo(start).Within(EdgeTolerance));
        Assert.That(region.End, Is.EqualTo(end).Within(EdgeTolerance));
    }

    #region No candidate (M1, M2, M4b)

    [TestCase("")]
    [TestCase(null)]
    [TestCase("A")]
    public void AnalyzeCentromere_NothingToAnalyse_ReturnsUnknown(string? sequence)
    {
        Assert.That(AnalyzeCentromere("chr1", sequence!),
            Is.EqualTo(new CentromereResult("chr1", null, null, 0, "Unknown", 0, false)));
    }

    [Test]
    public void AnalyzeCentromere_RandomSequence_ReturnsUnknown()
    {
        Assert.That(AnalyzeCentromere("chr1", Random(200_000, 12345), windowSize: 5000),
            Is.EqualTo(new CentromereResult("chr1", null, null, 0, "Unknown", 0, false)));
    }

    // Melters 2013: "Very short repeats, with monomer lengths <50 bp, were also excluded". 20 and 42 bp (human satellite 1A)
    // have multiples inside 100-200 bp: "we only retained the shortest repeat".
    [TestCase("A")]
    [TestCase("CA")]
    [TestCase("TTAGGG")]
    [TestCase("AATGGAAATGAAATCCAACT")]
    [TestCase("ACATAAAATATCAAAGTACACAAAATATATATTATATACTGT")]
    public void AnalyzeCentromere_ShortPeriodRepeat_IsNotACentromereCandidate(string unit)
    {
        string sequence = Random(3000, 1) + SyntheticSatellite.Tile(unit, 7000) + Random(3000, 2);

        Assert.That(AnalyzeCentromere("chr1", sequence, windowSize: 5000).CentromereType, Is.EqualTo("Unknown"));
    }

    [Test]
    public void AnalyzeCentromere_ArrayShorterThanWindow_ReturnsUnknown()
    {
        string sequence = Random(5000, 1) + Satellite(4000) + Random(5000, 2);

        Assert.Multiple(() =>
        {
            Assert.That(AnalyzeCentromere("chr1", sequence, windowSize: 5000).Start, Is.Null);
            Assert.That(AnalyzeCentromere("chr1", sequence, windowSize: 3000).Start, Is.Not.Null);
        });
    }

    [Test]
    public void AnalyzeCentromere_SequenceExactlyWindowSize_IsAnalysed()
    {
        var result = AnalyzeCentromere("chr", Satellite(2400), windowSize: 2400);

        Assert.That((result.Start, result.End, result.CentromereType), Is.EqualTo((0, 2400, "Metacentric")));
    }

    #endregion

    #region CHM13v2.0 (CC0) against the censat annotation

    // chr22:12,290,000-12,335,000: mon_22_10, hor_22_8(S4C22H3) and mon_22_11 at 8066-37143 between unique sequence.
    // TRF 4.09.1 (2 7 7 80 10 50 200) reports 171-bp arrays at 8068-13161 and 13167-37135 (1-based, inclusive).
    [Test]
    public void AnalyzeCentromere_HumanAlphaSatelliteIsland_MatchesCensatAnnotation()
    {
        var result = AnalyzeCentromere("chr22", AlphaSatelliteSlices.Get("island_22"), windowSize: 10_000);

        Assert.Multiple(() =>
        {
            Assert.That((result.Start, result.End), Is.EqualTo((8067, 37135)));
            Assert.That(result.Length, Is.EqualTo(29068));
            Assert.That(result.MonomerLength, Is.EqualTo(171));
            Assert.That(result.TandemRepeatContent, Is.EqualTo((29068 - 5) / 29068.0).Within(1e-12));
            Assert.That(result.AlphaSatelliteContent, Is.GreaterThan(0.99).And.LessThanOrEqualTo(1));
        });
    }

    [Test]
    public void AnalyzeCentromere_ReverseStrand_FindsTheSameRegion()
    {
        string slice = AlphaSatelliteSlices.Get("island_22");

        var result = AnalyzeCentromere("chr22", DnaSequence.GetReverseComplementString(slice), windowSize: 10_000);

        Assert.Multiple(() =>
        {
            Assert.That(result.Start, Is.EqualTo(slice.Length - 37135).Within(EdgeTolerance));
            Assert.That(result.End, Is.EqualTo(slice.Length - 8067).Within(EdgeTolerance));
            Assert.That(result.AlphaSatelliteContent, Is.GreaterThan(0.99));
        });
    }

    // Slices of other classes of the track. HSat1A (42 bp) and HSat3 (5 bp) have periodicities inside 100-200 bp.
    [TestCase("hsat1A_14_1")]
    [TestCase("hsat2_7_6")]
    [TestCase("hsat3_7_6")]
    [TestCase("bsat_8_1")]
    [TestCase("ct_1_7")]
    public void AnalyzeCentromere_OtherHumanSequence_ReturnsUnknown(string slice)
    {
        Assert.That(AnalyzeCentromere("chr", AlphaSatelliteSlices.Get(slice), windowSize: 1000).CentromereType,
            Is.EqualTo("Unknown"));
    }

    #endregion

    #region Contents

    [Test]
    public void AnalyzeCentromere_SatelliteOfAnotherSpecies_HasRepeatContentButNoAlphaSatellite()
    {
        string sequence = Random(5000, 1) + Satellite(20_000, period: 155) + Random(5000, 2);

        var result = AnalyzeCentromere("chr1", sequence, windowSize: 10_000);

        Assert.Multiple(() =>
        {
            Assert.That(result.MonomerLength, Is.EqualTo(155));
            Assert.That(result.TandemRepeatContent, Is.EqualTo(1));
            Assert.That(result.AlphaSatelliteContent, Is.Zero);
        });
    }

    [Test]
    public void AnalyzeCentromere_MinimumContent_AppliesToTheRepeatCoverageOfTheRegion()
    {
        // Two 6-kb arrays 11 kb apart: 12 of 23 kb = 0.52.
        string sequence = Random(5000, 1) + Satellite(6000) + Random(11_000, 2) + Satellite(6000) + Random(5000, 3);

        var accepted = AnalyzeCentromere("chr1", sequence, windowSize: 22_500, minAlphaSatelliteContent: 0.5);

        Assert.Multiple(() =>
        {
            Assert.That(accepted.TandemRepeatContent, Is.EqualTo(12 / 23.0).Within(0.002));
            Assert.That(accepted.Start, Is.EqualTo(5000).Within(EdgeTolerance));
            Assert.That(accepted.End, Is.EqualTo(28_000).Within(EdgeTolerance));
            Assert.That(AnalyzeCentromere("chr1", sequence, 22_500, 0.55).Start, Is.Null);
        });
    }

    #endregion

    #region Classification per Levan et al. (1964) (M5-M8)

    // Lengths of the arms about the midpoint of a 10-kb array; r = long / short.
    [TestCase(20_000, 20_000, "Metacentric")]     // 25 / 25 = 1
    [TestCase(10_000, 25_000, "Submetacentric")]  // 30 / 15 = 2
    [TestCase(5000, 45_000, "Subtelocentric")]    // 50 / 10 = 5
    [TestCase(45_000, 5000, "Subtelocentric")]
    [TestCase(0, 45_000, "Acrocentric")]          // 50 / 5 = 10
    public void AnalyzeCentromere_ClassifiesByArmRatio(int left, int right, string expected)
    {
        string sequence = Random(left, 1) + Satellite(10_000) + Random(right, 2);

        var result = AnalyzeCentromere("chr7", sequence, windowSize: 5000);

        Assert.Multiple(() =>
        {
            Assert.That(result.Chromosome, Is.EqualTo("chr7"));
            Assert.That(result.Start, Is.EqualTo(left).Within(EdgeTolerance));
            Assert.That(result.End, Is.EqualTo(left + 10_000).Within(EdgeTolerance));
            Assert.That(result.Length, Is.EqualTo(result.End - result.Start));
            Assert.That(result.CentromereType, Is.EqualTo(expected));
            Assert.That(result.IsAcrocentric, Is.EqualTo(expected == "Acrocentric"));
        });
    }

    #endregion

    #region Parameters and input (S1-S3)

    [TestCase(1000)]
    [TestCase(10_000)]
    [TestCase(20_000)]
    public void AnalyzeCentromere_WindowSizesUpToTheArrayLength_GiveTheSameRegion(int windowSize)
    {
        string sequence = Random(30_000, 55) + Satellite(20_500) + Random(30_000, 56);

        Assert.That(AnalyzeCentromere("chr1", sequence, windowSize), Is.EqualTo(AnalyzeCentromere("chr1", sequence, 5000)));
    }

    [Test]
    public void AnalyzeCentromere_LowerCase_GivesTheSameResult()
    {
        string slice = AlphaSatelliteSlices.Get("island_22");

        Assert.That(AnalyzeCentromere("c", slice.ToLowerInvariant(), 10_000), Is.EqualTo(AnalyzeCentromere("c", slice, 10_000)));
    }

    [Test]
    public void AnalyzeCentromere_TinyWindow_Terminates()
    {
        Assert.That(AnalyzeCentromere("chr", string.Concat(Enumerable.Repeat("ACGT", 50)), windowSize: 1).CentromereType,
            Is.EqualTo("Unknown"));
    }

    [TestCase(0)]
    [TestCase(-5)]
    public void AnalyzeCentromere_NonPositiveWindow_Throws(int windowSize)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalyzeCentromere("chr", "ACGTACGT", windowSize));
    }

    [Test]
    public void FindCentromereCandidates_InvalidArguments_Throw()
    {
        CentromereSearchParameters[] invalid =
        [
            new() { MinPeriod = 0 }, new() { MinPeriod = 201 }, new() { MaxPeriod = 2001 },
            new() { MinMonomerIdentity = -0.1 }, new() { MinMonomerIdentity = 1.1 }, new() { MinMonomerIdentity = double.NaN },
            new() { MaxPeriodDifference = -1 }, new() { MaxGap = -1 }, new() { MinRegionLength = 0 }
        ];
        Assert.Multiple(() =>
        {
            foreach (var parameters in invalid)
                Assert.Throws<ArgumentOutOfRangeException>(
                    () => FindCentromereCandidates("chr", "ACGT", parameters), parameters.ToString());
            Assert.Throws<ArgumentNullException>(() => FindCentromereCandidates(null!));
        });
    }

    [Test]
    public void CentromereSearchParameters_Defaults_AreThoseOfCentroMiner()
    {
        // quarTeT 1.3.1 CentroMiner: -n 100 -m 200 -s 0.8 -d 10 -g 50000 -l 100000.
        Assert.That(new CentromereSearchParameters(), Is.EqualTo(new CentromereSearchParameters
        {
            MinPeriod = 100, MaxPeriod = 200, MinMonomerIdentity = 0.8, MaxPeriodDifference = 10,
            MaxGap = 50_000, MinRegionLength = 100_000
        }));
    }

    #endregion

    #region Families, regions and ranking

    [Test]
    public void FindCentromereCandidates_RanksRegionsByAbundanceOfTheirFamily()
    {
        // Family A: 6 + 5 kb in two regions; family B: 8 kb in one.
        string sequence = Random(5000, 1) + Satellite(6000, 171, seed: 10) + Random(5000, 2) + Satellite(8000, 150, seed: 11)
            + Random(5000, 3) + Satellite(5000, 171, seed: 10) + Random(5000, 4);

        var candidates = FindCentromereCandidates("chr1", sequence, Limits(3000, 1000));

        Assert.That(candidates, Has.Count.EqualTo(3));
        Assert.Multiple(() =>
        {
            AssertRegion(candidates[0], 5000, 11_000);
            AssertRegion(candidates[1], 29_000, 34_000);
            AssertRegion(candidates[2], 16_000, 24_000);
            Assert.That(candidates.Select(c => c.Monomer.Length), Is.EqualTo(new[] { 171, 171, 150 }));
            Assert.That(candidates[0].FamilyLength, Is.EqualTo(candidates[0].RepeatLength + candidates[1].RepeatLength));
            Assert.That(candidates[1].FamilyLength, Is.EqualTo(candidates[0].FamilyLength));
            Assert.That(candidates[2].FamilyLength, Is.EqualTo(candidates[2].RepeatLength));
        });
    }

    [Test]
    public void FindCentromereCandidates_WholeGenome_PrefersTheRepeatSharedByTheChromosomes()
    {
        // chr1 has a private satellite (8 kb) that is larger than its share of the common one (6 kb).
        string chr1 = Random(4000, 1) + Satellite(8000, 150, seed: 11) + Random(4000, 2) + Satellite(6000, 171, seed: 10);
        string chr2 = Random(4000, 3) + Satellite(6000, 171, seed: 10) + Random(4000, 4);
        var parameters = Limits(3000, 1000);

        var alone = FindCentromereCandidates("chr1", chr1, parameters);
        var genome = FindCentromereCandidates([("chr1", chr1), ("chr2", chr2)], parameters);

        Assert.Multiple(() =>
        {
            Assert.That(alone.Select(c => c.Monomer.Length), Is.EqualTo(new[] { 150, 171 }));
            Assert.That(genome.Select(c => c.Monomer.Length), Is.EqualTo(new[] { 171, 171, 150 }));
            Assert.That(genome.Take(2).Select(c => c.Chromosome), Is.EquivalentTo(new[] { "chr1", "chr2" }));
            Assert.That(genome[0].FamilyLength, Is.EqualTo(genome[0].RepeatLength + genome[1].RepeatLength));
        });
    }

    [TestCase(1900, 2)]
    [TestCase(2100, 1)]
    public void FindCentromereCandidates_JoinsArraysUpToTheGap(int maxGap, int expectedRegions)
    {
        string sequence = Random(3000, 1) + Satellite(5000) + new string('N', 2000) + Satellite(5000) + Random(3000, 3);

        Assert.That(FindCentromereCandidates("chr1", sequence, Limits(3000, maxGap)), Has.Count.EqualTo(expectedRegions));
    }

    // One family: identity 1 - 17/171 = 0.90; two: 1 - 60/171 = 0.65 (limit 0.8).
    [TestCase(17, 1)]
    [TestCase(60, 2)]
    public void FindCentromereCandidates_GroupsMonomersByIdentity_InAnyRotationAndStrand(int substitutions, int expectedFamilies)
    {
        string monomer = Random(171, 10);
        string other = SyntheticSatellite.Mutate(monomer, substitutions);
        string rotated = other[80..] + other[..80];
        string sequence = Random(3000, 1) + SyntheticSatellite.Tile(monomer, 6000)
            + Random(3000, 2) + SyntheticSatellite.Tile(rotated, 5000)
            + Random(3000, 3) + SyntheticSatellite.Tile(DnaSequence.GetReverseComplementString(rotated), 4000);

        var candidates = FindCentromereCandidates("chr1", sequence, Limits(3000, 1000));

        Assert.Multiple(() =>
        {
            Assert.That(candidates, Has.Count.EqualTo(3));
            Assert.That(candidates.Select(c => c.Monomer).Distinct().Count(), Is.EqualTo(expectedFamilies));
        });
    }

    // Ten single copies, 129 bp apart, between two arrays 3 kb apart and one 500 bp after them.
    [TestCase(17, true)]  // identity 1 - 17/171 = 0.90
    [TestCase(60, false)] // 0.65, limit 0.8
    public void FindCentromereCandidates_CopiesOutsideTheArrays_BelongToTheRegion(int substitutions, bool found)
    {
        string monomer = Random(171, 10);
        string copy = SyntheticSatellite.Mutate(monomer, substitutions);
        string reverse = DnaSequence.GetReverseComplementString(copy);
        string between = string.Concat(Enumerable.Range(0, 10).Select(i => Random(129, 100 + i) + (i % 2 == 0 ? copy : reverse)))
            + Random(129, 110);
        string sequence = Random(5000, 1) + SyntheticSatellite.Tile(monomer, 5130) + between
            + SyntheticSatellite.Tile(monomer, 5130) + Random(500, 2) + copy + Random(5000, 3);

        var region = FindCentromereCandidates("chr1", sequence, Limits(3000, 4000)).Single();

        int arrays = 2 * 5130;
        Assert.Multiple(() =>
        {
            AssertRegion(region, 5000, 5000 + arrays + 3129 + (found ? 671 : 0));
            Assert.That(region.RepeatLength, Is.EqualTo(arrays + (found ? 11 * 171 : 0)).Within(3 * EdgeTolerance));
            Assert.That(region.FamilyLength, Is.EqualTo(arrays).Within(3 * EdgeTolerance), "abundance counts tandem arrays");
        });
    }

    // The array ends inside a monomer; the rest of that monomer has 25 substitutions. The whole monomer is a copy (identity
    // 1 - 25/171 = 0.85, limit 0.8) with 120 of its 171 bases in the array: the array's own last copy, not one outside it.
    [Test]
    public void FindCentromereCandidates_CopyMostlyInsideAnArray_DoesNotExtendTheRegion()
    {
        string monomer = Random(171, 10);
        string rest = SyntheticSatellite.Mutate(monomer[120..], 25);
        string sequence = Random(5000, 1) + SyntheticSatellite.Tile(monomer, 5130 + 120) + rest + Random(5000, 2);

        var region = FindCentromereCandidates("chr1", sequence, Limits(3000, 1000)).Single();

        AssertRegion(region, 5000, 5000 + 5130 + 120);
        Assert.That(region.RepeatLength, Is.EqualTo(region.FamilyLength), "no copy outside the array");
    }

    // Dispersed repeats can also form short arrays (Alu fragments on human chromosomes).
    [Test]
    public void FindCentromereCandidates_DispersedCopies_NeitherRankNorFormRegions()
    {
        string dispersed = SyntheticSatellite.Random(130, 20);
        string copies = string.Concat(Enumerable.Range(0, 100).Select(i => dispersed + Random(170, 200 + i)));
        string sequence = copies + Random(5000, 1) + SyntheticSatellite.Tile(dispersed, 3900) + Random(5000, 2) + Satellite(6000)
            + Random(5000, 3);

        var candidates = FindCentromereCandidates("chr1", sequence, Limits(3000, 1000));

        Assert.That(candidates.Select(c => c.Monomer.Length), Is.EqualTo(new[] { 171, 130 }));
        AssertRegion(candidates[1], 35_000, 38_900);
    }

    [Test]
    public void FindCentromereCandidates_HigherOrderRepeat_IsReportedAsItsMonomer()
    {
        // Dimeric HOR: two monomers 12 % apart; identical dimers of 300 bp.
        string monomer = Random(150, 10);
        string dimer = monomer + SyntheticSatellite.Mutate(monomer, 18);
        string sequence = Random(3000, 1) + SyntheticSatellite.Tile(dimer, 12_000) + Random(3000, 2);

        var candidates = FindCentromereCandidates("chr1", sequence,
            new CentromereSearchParameters { MaxPeriod = 500, MinRegionLength = 3000, MaxGap = 1000 });

        Assert.That(candidates, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            AssertRegion(candidates[0], 3000, 15_000);
            Assert.That(candidates[0].Monomer, Has.Length.EqualTo(150));
        });
    }

    [Test]
    public void FindCentromereCandidates_LongMonomer_NeedsALargerMaxPeriod()
    {
        // 728 bp: monkeyflower centromeric repeat (Melters et al. 2013).
        string sequence = Random(3000, 1) + Satellite(12_000, 728) + Random(3000, 2);
        var wide = Limits(3000, 1000) with { MaxPeriod = 2000 };

        Assert.Multiple(() =>
        {
            Assert.That(FindCentromereCandidates("chr1", sequence, Limits(3000, 1000)), Is.Empty);
            Assert.That(FindCentromereCandidates("chr1", sequence, wide).Single().Monomer, Has.Length.EqualTo(728));
        });
    }

    #endregion

    #region Constants Tests

    [Test]
    public void AlphaSatelliteConsensus_IsValidDnaSequence()
    {
        // Assert - Vissel & Choo 1987 consensus (ENA X07685.1)
        string consensus = ChromosomeAnalyzer.AlphaSatelliteConsensus;

        Assert.Multiple(() =>
        {
            Assert.That(consensus, Is.Not.Null.And.Not.Empty);
            Assert.That(consensus.Length, Is.EqualTo(171),
                "the consensus monomer is 171 bp");
            Assert.That(consensus.ToUpperInvariant().All(c => "ACGT".Contains(c)), Is.True,
                "Consensus must contain only valid DNA bases");
        });
    }

    #endregion
}
