using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Heterochromatin regions named by their repeat. Real data: slices of T2T-CHM13v2.0 (CC0) with the class of the T2T
/// centromere/satellite annotation.
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_Heterochromatin_Tests
{
    private static string Slice(string name) => AlphaSatelliteSlices.Get(name);

    // Coordinates from the independent decomposition: heterochromatin_oracle.py regions.
    [Test]
    public void FindHeterochromatinRegions_Chm13Slices_GetTheirAnnotatedClass()
    {
        string sequence = string.Join(new string('N', 200), new[]
        {
            "hsat1A_14_1", "mon_5_1", "hsat2_7_6", "hsat3_7_6", "bsat_8_1", "gsat_8_6", "censat_21_16", "ct_1_7", "hsat1B_21_2", "D7Z1"
        }.Select(Slice));

        var regions = FindHeterochromatinRegions(sequence, minRepeatLength: 1000);

        Assert.Multiple(() =>
        {
            Assert.That(regions.Select(r => (r.Start, r.End, r.Type)), Is.EqualTo(new[]
            {
                (0, 2949, HeterochromatinType.HumanSatellite1A),
                (3289, 6605, HeterochromatinType.AlphaSatellite),
                (6904, 9910, HeterochromatinType.HumanSatellite2),
                (10105, 12990, HeterochromatinType.HumanSatellite3),
                (13388, 16210, HeterochromatinType.BetaSatellite),
                (16529, 19454, HeterochromatinType.GammaSatellite),
                (19785, 22179, HeterochromatinType.OtherCentromericSatellite),
                // ct_1_7 (centromeric transition, no satellite) at 22400-25400 gives nothing.
                (25638, 30601, HeterochromatinType.HumanSatellite1B),
                (30805, 34893, HeterochromatinType.AlphaSatellite)
            }));

            // Equally good decompositions differ by single bases, which can bring a copy at 65 % identity in or out.
            int[] repeatLengths = [2949, 3069, 3006, 2885, 2500, 2925, 2394, 3976, 4088];
            Assert.That(regions.Select(r => r.RepeatLength), Is.EqualTo(repeatLengths).Within(200));
        });
    }

    // The former version named a region by its position on the sequence.
    [TestCase(0, 10_000)]
    [TestCase(5_000, 5_000)]
    [TestCase(10_000, 0)]
    public void FindHeterochromatinRegions_ClassDoesNotDependOnPosition(int before, int after)
    {
        string sequence = new string('N', before) + Slice("hsat3_7_6") + new string('N', after);

        Assert.That(FindHeterochromatinRegions(sequence, minRepeatLength: 2500).Single().Type, Is.EqualTo(HeterochromatinType.HumanSatellite3));
    }

    [TestCase("hsat2_7_6", HeterochromatinType.HumanSatellite2)]
    [TestCase("bsat_8_1", HeterochromatinType.BetaSatellite)]
    public void FindHeterochromatinRegions_ReverseStrandAndLowerCase(string slice, HeterochromatinType type)
    {
        string reverse = DnaSequence.GetReverseComplementString(Slice(slice)).ToLowerInvariant();

        Assert.That(FindHeterochromatinRegions(reverse, minRepeatLength: 2000).Single().Type, Is.EqualTo(type));
    }

    [Test]
    public void FindHeterochromatinRegions_Telomeres_OnlyAtTheEndsInTheRightOrientation()
    {
        string left = SyntheticSatellite.Tile("CCCTAA", 1200), right = SyntheticSatellite.Tile("TTAGGG", 1800);
        string unique = "G" + SyntheticSatellite.Random(2998, 3) + "C"; // neither end continues a repeat

        var regions = FindHeterochromatinRegions(left + unique + right + unique + right);

        Assert.That(regions, Is.EqualTo(new[]
        {
            new HeterochromatinRegion(0, 1200, HeterochromatinType.Telomere, 1200),
            new HeterochromatinRegion(9_000, 10_800, HeterochromatinType.Telomere, 1800),
        }));
    }

    // Two arrays of nine exact J1 monomers (1539 bases each) with 1000 bases of satellite 3 between them. The limits leave a
    // few bases for equally good block borders.
    [TestCase(3060, 1010, 1)]
    [TestCase(3090, 1010, 0)]
    [TestCase(1550, 990, 0)]
    [TestCase(1530, 990, 2)]
    public void FindHeterochromatinRegions_GapAndMinimum_Limits(int minRepeatLength, int maxGap, int expected)
    {
        string array = SyntheticSatellite.Tile(AlphaSatelliteSlices.Consensus("J1"), 171 * 9);
        string sequence = array + SyntheticSatellite.Tile("CATTC", 1000) + array;

        Assert.That(FindHeterochromatinRegions(sequence, minRepeatLength, maxGap)
            .Where(r => r.Type == HeterochromatinType.AlphaSatellite).ToList(), Has.Count.EqualTo(expected));
    }

    // One exact monomer (171 bases) after every spacer of satellite 3: coverage 171/511 = 0.33 and 171/681 = 0.25; minimum 0.3.
    [TestCase(340, 1)]
    [TestCase(510, 0)]
    public void FindHeterochromatinRegions_SparseCopies_AreNoRegion(int spacer, int expected)
    {
        string unit = AlphaSatelliteSlices.Consensus("J1") + SyntheticSatellite.Tile("CATTC", spacer);
        string sequence = SyntheticSatellite.Tile(unit, 20 * unit.Length);

        Assert.That(FindHeterochromatinRegions(sequence, minRepeatLength: 1000).Count(r => r.Type == HeterochromatinType.AlphaSatellite),
            Is.EqualTo(expected));
    }

    // Long sequences are decomposed in pieces: at most one monomer is lost at each of the two borders.
    [Test]
    public void FindSatelliteCopies_InPieces_LosesAtMostAMonomerPerBorder()
    {
        string array = Slice("DYZ3");
        int Covered(int chunkLength) => FindSatelliteCopies(array, chunkLength).Sum(c => c.End - c.Start);

        int whole = Covered(array.Length);

        Assert.That(whole, Is.GreaterThan(0.95 * array.Length));
        Assert.That(Covered(5000), Is.InRange(whole - 2 * 175, whole + 2 * 175));
    }

    // A 234-bp satellite of no human family, as in other species.
    [Test]
    public void FindHeterochromatinRegions_UnknownSatellite_OnlyOnRequest()
    {
        string array = SyntheticSatellite.Array(6000, period: 234, seed: 4);
        string sequence = new string('N', 500) + array + new string('N', 500) + Slice("hsat3_7_6");

        Assert.Multiple(() =>
        {
            Assert.That(FindHeterochromatinRegions(sequence, 2500).Select(r => r.Type), Is.EqualTo(new[] { HeterochromatinType.HumanSatellite3 }));
            var regions = FindHeterochromatinRegions(sequence, 2500, minUnclassifiedLength: 6000);
            Assert.That(regions.Select(r => r.Type),
                Is.EqualTo(new[] { HeterochromatinType.UnclassifiedTandemRepeat, HeterochromatinType.HumanSatellite3 }));
            Assert.That(regions[0], Is.EqualTo(new HeterochromatinRegion(500, 6500, HeterochromatinType.UnclassifiedTandemRepeat, 6000)));
            Assert.That(FindHeterochromatinRegions(sequence, 2500, minUnclassifiedLength: 6001), Has.Count.EqualTo(1));
        });
    }

    // Repetitive, but no satellite: the former k-mer density called these heterochromatin.
    [Test]
    public void FindHeterochromatinRegions_NoSatellite_NoRegions()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindHeterochromatinRegions(null!), Is.Empty);
            Assert.That(FindHeterochromatinRegions(""), Is.Empty);
            Assert.That(FindHeterochromatinRegions(new string('N', 5000)), Is.Empty);
            Assert.That(FindHeterochromatinRegions(new string('A', 5000)), Is.Empty);
            Assert.That(FindHeterochromatinRegions(SyntheticSatellite.Random(10_000, 11)), Is.Empty);
        });
    }

    [Test]
    public void FindHeterochromatinRegions_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => FindHeterochromatinRegions("ACGT", minRepeatLength: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindHeterochromatinRegions("ACGT", maxGap: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindHeterochromatinRegions("ACGT", minUnclassifiedLength: 0));
        });
    }
}
