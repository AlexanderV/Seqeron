// ASSEMBLY-SCAFFOLD-001 R1-WP16 (A5-2) — SSPACE-Basic read-pair links: counting, -k / -a / -z filters, layout
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R1-WP16 addendum)
// TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Source: Boetzer, Henkel, Jansen, Butler & Pirovano 2011 Bioinformatics 27:578; SSPACE_Basic_v2.0 (SSPACE_Basic.pl,
//         bin/PairingAndScaffolding.pl: pairContigs, determineRepeats, establishLink, estimateLinksPerGap,
//         buildScaffolds, computeLayout) read as text. Oracle: tools/review/oracles/B10/sspace_links_oracle.py
//         (line-by-line transcription; 20000/20000 random cases identical to the C#).

using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SspaceLinks_Tests
{
    private const double Insert = 300;
    private const double Sd = 30;
    private const double Error = 0.25; // min allowed distance -75

    // Mates of reads of 50 bases: mate 1 forward on A with len(A) - start = 100, mate 2 reverse on B with outer end at 200 - dist,
    // so d = insert - (100 + 200 - dist) = dist.
    private static ReadPairPlacement[] Fr(int a, int lenA, int b, int lenB, int dist, int n = 1)
        => Enumerable.Repeat(new ReadPairPlacement(a, lenA - 100, 50, false, b, (200 - dist) - 50, 50, true), n).ToArray();

    // Mate 2 forward as well (A-> <-rB): len(B) - start = 200 - dist.
    private static ReadPairPlacement[] FrBothForward(int a, int lenA, int b, int lenB, int dist, int n = 1)
        => Enumerable.Repeat(new ReadPairPlacement(a, lenA - 100, 50, false, b, lenB - 200 + dist, 50, false), n).ToArray();

    private static IReadOnlyList<ScaffoldLink> Build(int[] lengths, IEnumerable<ReadPairPlacement> pairs, int k = 5, double a = 0.7,
        LibraryOrientation o = LibraryOrientation.FR, int z = 0, double error = Error)
        => BuildScaffoldLinks(lengths, pairs, Insert, Sd, k, a, o, z, error);

    // orientation, insert, insert size error, -k, -a, contig lengths, placements (c1, start1, len1, rev1, c2, start2, len2, rev2),
    // expected links (c1, c2, gap, rev1, rev2, weight) — sspace_links_oracle.py, seed 2026 (random and genome-simulated pairs).
    private static readonly object[][] OracleRows =
    {
        new object[] { "FR", 300.0, 0.1, 2, 0.5, new[] { 196,72,330,261,193,225 }, new[] { (4,149,30,true,5,32,30,true),(2,193,30,false,1,34,30,true),(4,116,30,false,3,89,30,true),(2,32,30,true,3,55,30,false),(2,139,30,true,3,224,30,false),(4,145,30,true,5,15,30,true),(3,75,30,false,2,76,30,true),(3,62,30,false,2,29,30,true),(3,78,30,false,2,3,30,true),(4,143,30,true,5,16,30,true),(3,96,30,true,4,95,30,false),(5,139,30,true,4,69,30,true),(2,284,30,true,2,56,30,false),(1,30,30,false,0,32,30,false),(3,12,30,true,4,71,30,false),(2,5,30,true,3,88,30,false),(4,55,30,false,3,34,30,true),(2,243,30,true,2,4,30,false),(3,5,30,false,2,21,30,true),(4,46,30,true,5,147,30,true),(2,176,30,true,3,203,30,false),(0,21,30,false,1,37,30,false) }, new[] { (5,4,59,true,false,5),(4,3,103,false,false,4),(3,2,47,false,false,8),(0,1,92,false,true,2) } },  // seed 2026 case 14
        new object[] { "FR", 200.0, 0.1, 4, 0.9, new[] { 117,110,57,134,190 }, new[] { (4,93,30,false,3,87,30,false),(3,73,30,true,2,24,30,true),(0,74,30,false,1,56,30,true),(1,30,30,true,0,78,30,false),(4,146,30,false,3,31,30,false),(4,113,30,false,3,76,30,false),(0,82,30,false,1,29,30,true),(3,74,30,false,4,160,30,false),(2,4,30,true,3,49,30,true),(4,152,30,false,3,60,30,false),(1,25,30,true,0,81,30,false),(3,59,30,false,4,115,30,false),(2,20,30,false,1,2,30,false),(3,55,30,false,4,92,30,false),(3,57,30,false,4,132,30,false),(2,24,30,true,3,72,30,true),(3,90,30,false,4,89,30,false),(3,65,30,false,4,94,30,false),(0,55,30,false,1,25,30,true),(3,58,30,false,4,109,30,false),(3,27,30,true,2,7,30,true),(2,12,30,true,3,46,30,true) }, new[] { (4,3,58,false,true,11),(3,2,72,true,false,5),(0,1,94,false,false,5) } },  // seed 2026 case 24
        new object[] { "FR", 400.0, 0.5, 3, 0.3, new[] { 127,343,281,165 }, new[] { (0,92,30,false,1,239,30,true),(2,125,30,false,1,127,30,false),(1,246,30,false,2,29,30,false),(1,184,30,true,0,80,30,false),(1,87,30,true,0,2,30,false),(1,60,30,false,2,138,30,false),(0,59,30,false,1,180,30,true),(0,90,30,false,1,290,30,true),(3,93,30,true,2,189,30,true),(0,1,30,false,1,148,30,true),(0,57,30,false,1,157,30,true),(1,134,30,false,2,116,30,false),(0,42,30,false,1,111,30,true),(3,14,30,true,2,217,30,true),(1,194,30,true,0,36,30,false),(1,198,30,true,0,92,30,false),(3,110,30,true,2,151,30,true) }, new[] { (0,1,119,false,false,10),(1,2,19,false,true,4),(2,3,82,true,false,3) } },  // seed 2026 case 29
        new object[] { "FR", 300.0, 0.25, 1, 0.7, new[] { 170,135,157,287 }, new[] { (0,6,30,false,1,55,30,true),(1,81,30,true,0,7,30,false),(2,45,30,false,3,108,30,true),(2,66,30,false,3,90,30,true),(3,11,30,true,1,81,30,false),(2,114,30,true,1,37,30,false),(3,106,30,true,2,4,30,false),(3,182,30,true,2,99,30,false),(0,100,30,false,2,41,30,true),(2,62,30,false,3,107,30,true),(3,186,30,true,2,95,30,false),(1,14,30,false,2,122,30,true),(3,162,30,true,2,109,30,false) }, new[] { (0,1,38,false,false,2),(1,2,42,false,false,2),(2,3,47,false,false,7) } },  // seed 2026 case 39
        new object[] { "FR", 300.0, 0.25, 3, 0.3, new[] { 139,106,285,113,304 }, new[] { (2,172,30,false,3,46,30,true),(0,18,30,true,2,50,30,true),(4,146,30,true,3,18,30,false),(3,17,30,true,2,180,30,false),(3,48,30,true,2,125,30,false),(1,23,30,true,2,82,30,true),(3,77,30,false,4,192,30,true),(1,18,30,true,2,127,30,true),(4,157,30,true,3,18,30,false),(4,191,30,true,3,80,30,false),(4,146,30,true,3,41,30,false),(2,6,30,true,1,76,30,true),(3,19,30,false,4,152,30,true),(3,38,30,true,2,117,30,false) }, new[] { (1,2,129,true,false,3),(2,3,96,false,false,4),(3,4,35,false,false,6) } },  // seed 2026 case 43
        new object[] { "FR", 200.0, 0.1, 1, 0.7, new[] { 264,108,168,200 }, new[] { (2,26,30,true,3,17,30,true),(0,33,30,false,0,186,30,true),(1,15,30,true,0,112,30,false),(3,25,30,true,2,13,30,true),(0,165,30,true,0,12,30,false),(1,71,30,false,2,136,30,false),(0,184,30,false,1,65,30,true),(1,24,30,true,0,129,30,false),(3,17,30,false,3,140,30,true),(0,178,30,true,0,17,30,false),(1,68,30,true,0,135,30,false),(0,109,30,false,1,3,30,true),(0,63,30,false,0,224,30,true),(0,14,30,false,0,167,30,true),(0,178,30,false,1,69,30,true),(1,20,30,true,0,138,30,false),(2,21,30,true,3,10,30,true),(3,45,30,true,2,14,30,true) }, new[] { (0,1,15,false,false,6),(1,2,131,false,true,1),(2,3,97,true,false,4) } },  // seed 2026 case 71
        new object[] { "FR", 200.0, 0.25, 2, 0.9, new[] { 247,207,221,106 }, new[] { (2,49,30,true,1,175,30,false),(0,211,30,false,1,25,30,true),(3,52,30,false,2,96,30,false),(1,173,30,false,2,7,30,true),(2,4,30,true,1,105,30,false),(1,153,30,false,2,1,30,true),(1,173,30,false,2,39,30,true),(2,7,30,true,1,135,30,false),(3,65,30,false,2,63,30,false),(1,175,30,false,2,70,30,true),(0,2,30,false,0,206,30,true),(3,49,30,false,2,96,30,false),(2,21,30,true,1,159,30,false),(3,72,30,false,2,68,30,false),(2,161,30,true,2,39,30,false),(0,5,30,false,0,183,30,true),(2,27,30,false,2,178,30,true),(2,179,30,true,2,1,30,false),(0,51,30,false,0,216,30,true),(0,185,30,false,1,16,30,true),(2,191,30,false,3,1,30,false),(1,16,30,true,0,215,30,false),(3,72,30,false,2,42,30,false),(0,167,30,true,0,9,30,false),(2,118,30,false,3,27,30,false),(2,34,30,true,1,146,30,false),(2,11,30,false,2,178,30,true),(0,202,30,true,0,15,30,false),(3,5,30,false,2,142,30,false),(3,61,30,false,2,93,30,false),(0,181,30,false,1,34,30,true),(2,121,30,false,3,34,30,false),(0,195,30,true,0,29,30,false),(0,169,30,true,0,29,30,false),(0,193,30,true,0,33,30,false),(3,69,30,false,2,72,30,false),(0,199,30,true,0,1,30,false) }, new[] { (0,1,98,false,false,4),(1,2,92,false,false,9),(2,3,19,false,true,11) } },  // seed 2026 case 77
        new object[] { "FR", 200.0, 0.1, 4, 0.5, new[] { 276,86,258,137 }, new[] { (3,33,30,true,2,162,30,false),(1,18,30,false,0,179,30,false),(2,38,30,false,2,182,30,true),(0,95,30,false,0,241,30,true),(1,14,30,false,0,178,30,false),(0,219,30,false,1,7,30,false),(0,34,30,false,0,183,30,true),(0,180,30,false,1,54,30,false),(2,9,30,false,2,185,30,true),(2,159,30,false,3,49,30,true),(3,82,30,true,2,204,30,false),(0,211,30,false,1,5,30,false),(2,10,30,false,2,187,30,true),(0,161,30,false,1,8,30,false),(2,179,30,false,3,50,30,true),(1,30,30,true,2,68,30,true),(0,34,30,false,0,206,30,true),(2,72,30,true,1,15,30,true),(2,16,30,true,1,43,30,true),(3,46,30,true,2,213,30,false),(0,129,30,false,1,46,30,false),(2,161,30,false,3,11,30,true),(1,34,30,false,0,161,30,false),(1,6,30,true,2,79,30,true),(1,43,30,true,2,30,30,true) }, new[] { (0,1,38,false,true,8),(1,2,59,true,false,5),(2,3,46,false,false,6) } },  // seed 2026 case 98
        new object[] { "FR", 200.0, 0.25, 1, 0.7, new[] { 283,124,111,222,169,78 }, new[] { (0,165,30,true,0,26,30,false),(2,62,30,false,3,14,30,true),(3,173,30,false,4,114,30,false),(4,81,30,false,3,188,30,false),(2,5,30,true,1,41,30,true),(0,8,30,false,0,212,30,true),(0,73,30,false,0,253,30,true),(3,25,30,false,3,192,30,true),(1,88,30,false,0,13,30,true),(5,2,30,false,4,41,30,true),(3,105,30,false,4,134,30,false),(4,75,30,true,5,44,30,false),(0,36,30,false,0,229,30,true),(1,13,30,true,2,47,30,true),(4,98,30,false,3,182,30,false),(4,55,30,true,5,4,30,false),(0,51,30,false,0,217,30,true),(0,187,30,true,0,22,30,false),(0,241,30,true,0,84,30,false),(0,5,30,false,0,194,30,true),(0,57,30,false,0,228,30,true),(0,213,30,true,0,87,30,false),(0,253,30,true,0,98,30,false),(3,179,30,false,4,75,30,false),(0,29,30,false,0,190,30,true),(1,38,30,false,0,18,30,true),(0,248,30,true,0,71,30,false),(4,64,30,true,5,29,30,false),(0,203,30,true,0,28,30,false),(0,224,30,true,0,53,30,false),(0,249,30,true,0,62,30,false),(0,234,30,true,0,53,30,false),(0,43,30,true,1,94,30,false),(3,41,30,true,2,63,30,false),(0,67,30,false,0,201,30,true),(0,32,30,false,0,199,30,true),(0,76,30,false,0,222,30,true) }, new[] { (5,4,53,false,false,4),(4,3,74,false,true,5),(3,2,94,true,true,2),(2,1,87,true,false,2),(1,0,94,false,false,3) } },  // seed 2026 case 114
        new object[] { "FR", 300.0, 0.1, 4, 0.5, new[] { 200,283,153,132,133,264 }, new[] { (0,160,30,false,1,148,30,true),(0,94,30,false,1,58,30,true),(2,77,30,false,1,123,30,false),(5,121,30,false,4,73,30,false),(0,77,30,false,1,45,30,true),(4,67,30,false,5,113,30,false),(0,69,30,false,1,97,30,true),(1,115,30,false,2,66,30,false),(5,132,30,false,4,100,30,false),(1,149,30,false,2,40,30,false),(5,69,30,false,4,102,30,false),(2,96,30,false,1,113,30,false),(0,138,30,false,1,92,30,true),(0,141,30,false,1,120,30,true),(1,186,30,true,0,140,30,false),(4,76,30,true,3,75,30,true),(0,124,30,false,1,96,30,true),(0,145,30,false,1,97,30,true),(0,98,30,false,1,81,30,true),(4,2,30,false,5,174,30,false),(3,69,30,true,4,103,30,true),(0,60,30,false,1,82,30,true),(0,42,30,false,1,31,30,true),(1,91,30,false,2,62,30,false),(4,33,30,false,5,134,30,false),(4,53,30,false,5,148,30,false),(5,195,30,false,4,35,30,false),(5,182,30,false,4,55,30,false),(1,34,30,true,0,11,30,false),(0,101,30,false,1,104,30,true),(1,78,30,false,2,110,30,false),(4,72,30,true,3,80,30,true),(1,125,30,false,2,79,30,false),(2,75,30,false,1,122,30,false),(0,73,30,false,1,30,30,true) }, new[] { (0,1,81,false,false,15),(1,2,54,false,true,8),(5,4,101,false,true,9) } },  // seed 2026 case 119
    };

    [TestCaseSource(nameof(OracleRows))]
    public void BuildScaffoldLinks_MatchesTheSspaceTranscriptionOracle(
        string orientation, double insert, double error, int k, double a, int[] lengths,
        (int, int, int, bool, int, int, int, bool)[] placements, (int, int, int, bool, bool, int)[] expected)
    {
        var pairs = placements.Select(p => new ReadPairPlacement(p.Item1, p.Item2, p.Item3, p.Item4, p.Item5, p.Item6, p.Item7, p.Item8));

        var got = BuildScaffoldLinks(lengths, pairs, insert, 10, k, a, Enum.Parse<LibraryOrientation>(orientation), 0, error);

        got.Select(l => (l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight)).Should().Equal(expected);
    }

    [Test]
    public void BuildScaffoldLinks_FivePairs_GiveOneLinkWithTheDistanceAndWeight()
    {
        var links = Build(new[] { 1000, 1000 }, Fr(0, 1000, 1, 1000, 100, 5));

        links.Should().Equal(new ScaffoldLink(0, 1, 100, false, false, 5));
    }

    [Test]
    public void BuildScaffoldLinks_GapIsTheMeanDistanceTruncatedTowardZero()
    {
        // distances 100, 100, 100, 100, 103: mean 100.6 -> int() = 100 (a rounded estimate would be 101)
        var pairs = new[] { 100, 100, 100, 100, 103 }.SelectMany(d => Fr(0, 1000, 1, 1000, d));

        Build(new[] { 1000, 1000 }, pairs).Should().Equal(new ScaffoldLink(0, 1, 100, false, false, 5));
    }

    [Test]
    public void BuildScaffoldLinks_NegativeMeanDistance_IsTruncatedTowardZero()
    {
        var pairs = new[] { -50, -50, -50, -50, -53 }.SelectMany(d => Fr(0, 1000, 1, 1000, d));

        Build(new[] { 1000, 1000 }, pairs).Should().Equal(new ScaffoldLink(0, 1, -50, false, false, 5)); // -50.6 -> -50
    }

    [Test]
    public void BuildScaffoldLinks_MinimumLinks_IsInclusive()
    {
        var four = Fr(0, 1000, 1, 1000, 100, 4);

        Build(new[] { 1000, 1000 }, four).Should().BeEmpty("default -k is 5");
        Build(new[] { 1000, 1000 }, four, k: 4).Should().Equal(new ScaffoldLink(0, 1, 100, false, false, 4));
    }

    [Test]
    public void BuildScaffoldLinks_DistanceBelowMinusErrorTimesInsert_IsNotCounted()
    {
        var pairs = Fr(0, 1000, 1, 1000, -80, 5); // -80 < -0.25 * 300

        Build(new[] { 1000, 1000 }, pairs).Should().BeEmpty();
        Build(new[] { 1000, 1000 }, pairs, error: 0.3).Should().Equal(new ScaffoldLink(0, 1, -80, false, false, 5)); // -90 allowed
        Build(new[] { 1000, 1000 }, Fr(0, 1000, 1, 1000, -75, 5)).Should().HaveCount(1, "d >= min_allowed is inclusive");
    }

    [Test]
    public void BuildScaffoldLinks_ErrorDefaultsToSdOverInsert()
    {
        var pairs = Fr(0, 1000, 1, 1000, -40, 5);

        BuildScaffoldLinks(new[] { 1000, 1000 }, pairs, 300, 30).Should().BeEmpty("min allowed = -0.1 * 300 = -30");
        BuildScaffoldLinks(new[] { 1000, 1000 }, pairs, 300, 30, insertSizeError: 0.25).Should().HaveCount(1);
    }

    [Test]
    public void BuildScaffoldLinks_BothMatesForward_ReverseComplementsTheSecondContig()
    {
        var links = Build(new[] { 1000, 1000 }, FrBothForward(0, 1000, 1, 1000, 100, 6));

        links.Should().Equal(new ScaffoldLink(0, 1, 100, false, true, 6));
    }

    [Test]
    public void BuildScaffoldLinks_FirstMateReverse_PutsTheSecondContigFirst()
    {
        // mate 1 reverse on A near the contig start, mate 2 forward on B near the contig end: B -> A
        var pairs = Enumerable.Repeat(new ReadPairPlacement(0, 50, 50, true, 1, 1000 - 150, 50, false), 6).ToArray();
        // d = insert - ((lenB - startB) + startA) with startB = 850, startA = 100: 300 - (150 + 100) = 50

        Build(new[] { 1000, 1000 }, pairs).Should().Equal(new ScaffoldLink(1, 0, 50, false, false, 6));
    }

    [Test]
    public void BuildScaffoldLinks_RfLibrary_SwapsTheMappedStrandsOfBothMates()
    {
        // the same geometry as the FR test with both strands flipped is an RF (mate-pair) library
        var flipped = Fr(0, 1000, 1, 1000, 100, 5)
            .Select(p => p with { Reverse1 = !p.Reverse1, Reverse2 = !p.Reverse2 }).ToArray();

        Build(new[] { 1000, 1000 }, flipped, o: LibraryOrientation.RF).Should().Equal(new ScaffoldLink(0, 1, 100, false, false, 5));
        Build(new[] { 1000, 1000 }, flipped, o: LibraryOrientation.FR).Should().NotEqual(Build(new[] { 1000, 1000 }, flipped, o: LibraryOrientation.RF));
    }

    [Test]
    public void BuildScaffoldLinks_PairsOnOneContig_AreNotUsed()
    {
        var pairs = Enumerable.Repeat(new ReadPairPlacement(0, 100, 50, false, 0, 400, 50, true), 10);

        Build(new[] { 1000, 1000 }, pairs).Should().BeEmpty();
    }

    [Test]
    public void BuildScaffoldLinks_ContigsShorterThanZ_AreLeftOut()
    {
        var pairs = Fr(0, 1000, 1, 800, 100, 5);

        Build(new[] { 1000, 800 }, pairs, z: 800).Should().HaveCount(1);
        Build(new[] { 1000, 800 }, pairs, z: 801).Should().BeEmpty();
    }

    [Test]
    public void BuildScaffoldLinks_IdenticalReadPairs_AreCountedOnce()
    {
        var one = Fr(0, 1000, 1, 1000, 100)[0];
        var dups = new[]
        {
            one with { Read1 = "ACGTACGT", Read2 = "TTGACCAA" },
            one with { Read1 = "ACGTACGT", Read2 = "TTGACCAA" },
            // the reverse complement of "ACGTACGT:TTGACCAA" is "TTGGTCAA:ACGTACGT"
            one with { Read1 = "TTGGTCAA", Read2 = "ACGTACGT" },
            one with { Read1 = "GGGGCCCC", Read2 = "TTGACCAA" },
        };

        Build(new[] { 1000, 1000 }, dups, k: 1).Should().Equal(new ScaffoldLink(0, 1, 100, false, false, 2));
        Build(new[] { 1000, 1000 }, dups.Select(d => d with { Read1 = null, Read2 = null }), k: 1)[0].Weight.Should().Be(4);
    }

    // ---- repeat / link-ratio filter (determineRepeats)

    [Test]
    public void BuildScaffoldLinks_TwoPartnersWithRatioAboveMax_MakeTheEndARepeat_AllLinksRemoved()
    {
        // end of contig 0: contig 1 (10 links, d 50) and contig 2 (8 links, d 100): 8/10 = 0.8 >= 0.7
        var pairs = Fr(0, 1000, 1, 1000, 50, 10).Concat(Fr(0, 1000, 2, 1000, 100, 8));

        Build(new[] { 1000, 1000, 1000 }, pairs).Should().BeEmpty();
    }

    [Test]
    public void BuildScaffoldLinks_TwoPartnersWithRatioBelowMax_KeepsTheBestPartnerOnly()
    {
        // 5/10 = 0.5 < 0.7 and links per space 5/250 over 10/250 = 0.5 < 0.7: the 10-link partner is kept
        var pairs = Fr(0, 1000, 1, 1000, 50, 10).Concat(Fr(0, 1000, 2, 1000, 50, 5));
        var lengths = new[] { 1000, 1000, 1000 };

        Build(lengths, pairs).Should().Equal(new ScaffoldLink(0, 1, 50, false, false, 10));
        // the ratio test is >=: at -a 0.5 the same end is a repeat
        Build(lengths, pairs, a: 0.5).Should().BeEmpty();
    }

    [Test]
    public void BuildScaffoldLinks_PartnerWithHigherLinkDensity_MakesTheEndARepeat()
    {
        // contig 2 is only 60 long: 6 links / 60 = 0.1 per base > 10 / 250 = 0.04 although it has fewer links (6/10 = 0.6 < 0.7):
        // the best-links partner differs from the best-density partner -> repeat
        var pairs = Fr(0, 1000, 1, 1000, 50, 10).Concat(Fr(0, 1000, 2, 60, 150, 6));

        Build(new[] { 1000, 1000, 60 }, pairs).Should().BeEmpty();
    }

    [Test]
    public void BuildScaffoldLinks_PartnerBelowMinimumLinks_DoesNotMakeARepeat()
    {
        var pairs = Fr(0, 1000, 1, 1000, 50, 10).Concat(Fr(0, 1000, 2, 1000, 50, 4));

        Build(new[] { 1000, 1000, 1000 }, pairs).Should().Equal(new ScaffoldLink(0, 1, 50, false, false, 10));
    }

    [Test]
    public void BuildScaffoldLinks_TwoPartnersLinkedToEachOther_AreChained()
    {
        // contig 0 has links to 1 (d 20) and 2 (d 150) and 1 -> 2 is linked as well (7 links): 0 -> 1 -> 2 (establishLink)
        var pairs = Fr(0, 1000, 1, 500, 20, 6).Concat(Fr(0, 1000, 2, 400, 150, 6)).Concat(Fr(1, 500, 2, 400, 60, 7));

        Build(new[] { 1000, 500, 400 }, pairs).Should().Equal(
            new ScaffoldLink(0, 1, 20, false, false, 6),
            new ScaffoldLink(1, 2, 60, false, false, 7));
    }

    [Test]
    public void BuildScaffoldLinks_Chain_FeedsScaffoldAndKeepsEveryContig()
    {
        var lengths = new[] { 1000, 1000, 1000 };
        var pairs = Fr(0, 1000, 1, 1000, 100, 6).Concat(Fr(1, 1000, 2, 1000, 50, 6));
        var links = Build(lengths, pairs);
        var contigs = new[] { new string('A', 1000), new string('C', 1000), new string('G', 1000) };

        var scaffolds = Scaffold(contigs, links);

        scaffolds.Should().Equal(contigs[0] + new string('N', 100) + contigs[1] + new string('N', 50) + contigs[2]);
    }

    [Test]
    public void BuildScaffoldLinks_ChainWalksLeftFromTheSeed()
    {
        // the longest contig (1) is the seed; contig 0 precedes it and contig 2 follows it
        var lengths = new[] { 800, 1000, 900 };
        var pairs = Fr(0, 800, 1, 1000, 100, 6).Concat(Fr(1, 1000, 2, 900, 50, 6));

        Build(lengths, pairs).Should().Equal(
            new ScaffoldLink(0, 1, 100, false, false, 6),
            new ScaffoldLink(1, 2, 50, false, false, 6));
    }

    // ---- options

    [Test]
    public void BuildScaffoldLinks_ReportStdDev_IsSigmaOverRootLinks()
    {
        var links = BuildScaffoldLinks(new[] { 1000, 1000 }, Fr(0, 1000, 1, 1000, 100, 9), Insert, Sd, 5, 0.7,
            LibraryOrientation.FR, 0, Error, reportStdDev: true);

        links.Should().ContainSingle().Which.StdDev.Should().BeApproximately(10.0, 1e-12);
        Build(new[] { 1000, 1000 }, Fr(0, 1000, 1, 1000, 100, 9)).Single().StdDev.Should().Be(0);
    }

    [Test]
    public void BuildScaffoldLinks_MaximumLikelihoodGaps_UseEstimateGapSizeOnTheMeanDistance()
    {
        var pairs = new[] { 100, 100, 100, 100, 103 }.SelectMany(d => Fr(0, 1000, 1, 1000, d)).ToArray();

        var link = BuildScaffoldLinks(new[] { 1000, 1000 }, pairs, Insert, Sd, 5, 0.7, LibraryOrientation.FR, 0, Error,
            maximumLikelihoodGaps: true).Single();

        // observations o = insert - d (mean 199.4), read length 50
        var expected = EstimateGapSize(Insert, Sd, 50, 1000, 1000, new[] { Insert - 100.6 });
        link.GapSize.Should().Be((int)Math.Round(expected.Gap, MidpointRounding.AwayFromZero));
        expected.UsedMaximumLikelihood.Should().BeTrue();
        link.Weight.Should().Be(5);
    }

    [Test]
    public void BuildScaffoldLinks_InvalidArguments_Throw()
    {
        var lengths = new[] { 1000, 1000 };
        var ok = Fr(0, 1000, 1, 1000, 100, 5);

        Assert.Throws<ArgumentNullException>(() => BuildScaffoldLinks(null!, ok, Insert, Sd));
        Assert.Throws<ArgumentNullException>(() => BuildScaffoldLinks(lengths, null!, Insert, Sd));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, ok, 0, Sd));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, ok, Insert, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, ok, Insert, Sd, minLinks: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, ok, Insert, Sd, maxLinkRatio: 1.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, ok, Insert, Sd, minContigLength: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, ok, Insert, Sd, orientation: (LibraryOrientation)9));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(new[] { 1000, 0 }, ok, Insert, Sd));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, new[] { new ReadPairPlacement(0, 990, 50, false, 1, 0, 50, true) }, Insert, Sd));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, new[] { new ReadPairPlacement(2, 0, 50, false, 1, 0, 50, true) }, Insert, Sd));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinks(lengths, new[] { new ReadPairPlacement(0, -1, 50, false, 1, 0, 50, true) }, Insert, Sd));
    }

    [Test]
    public void BuildScaffoldLinks_NoPairs_NoLinks()
    {
        Build(new[] { 1000, 1000 }, Array.Empty<ReadPairPlacement>()).Should().BeEmpty();
        Build(Array.Empty<int>(), Array.Empty<ReadPairPlacement>()).Should().BeEmpty();
    }
}
