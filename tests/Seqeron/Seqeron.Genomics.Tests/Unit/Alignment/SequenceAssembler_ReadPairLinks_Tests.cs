// ASSEMBLY-SCAFFOLD-001 R1-WP27b (A2-6a) — end-to-end read pairs -> SSPACE links (PlaceReadPairs, BuildScaffoldLinksFromPairs)
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R1-WP27b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Source: SSPACE_Basic_v2.0 SSPACE_Basic.pl (`bowtie -v $gaps -m 1 ... --suppress 6,7 -f`), bin/PairingAndScaffolding.pl
//         (readBowtieOneThread: both mates must map, duplicate pair filter; pairContigs ...), read as text.
// Oracle: tools/review/oracles/B10/readpairs_oracle.py — brute-force Hamming placement (<= 4 substitutions = Bowtie 2
//         end-to-end default at L = 40), -m 1 uniqueness, then the line-by-line SSPACE transcription sspace_links_oracle.py;
//         34 random cases embedded as TestData/Assembly/readpairs_links_oracle.jsonl.gz (explicit ReadPlacementOptions.Exhaustive since R21b).
// R21b (F1520-F1529): the default placement is the Bowtie 2 heuristic; readpairs_links_real_oracle.jsonl.gz holds the same 34 cases with the links built
//         from the placements of the real bowtie2 2.5.2 (tools/review/oracles/B10/bowtie2_default_flip_oracle.py links).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ReadPairLinks_Tests
{
    private static List<JsonElement> ResourceRows(string name) => OracleData.ReadRows(name);

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>R21b (F1520): the explicit Bowtie 2 heuristic placement (the default until F2260) against the links built from the REAL bowtie2 2.5.2 placements of the same 34 cases.</summary>
    [Test]
    public void BuildScaffoldLinksFromPairs_Bowtie2Mode_MatchesRealBowtie2PlacementAndSspaceOracle()
    {
        int cases = 0, withLinks = 0, differFromHamming = 0;
        foreach (var c in ResourceRows("readpairs_links_real_oracle.jsonl"))
        {
            var contigs = c.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var pairs = c.GetProperty("pairs").EnumerateArray()
                .Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
            double insert = c.GetProperty("insert").GetDouble(), sd = c.GetProperty("sd").GetDouble();
            var orientation = Enum.Parse<LibraryOrientation>(c.GetProperty("ori").GetString()!);
            var got = BuildScaffoldLinksFromPairs(contigs, pairs, insert, sd, c.GetProperty("k").GetInt32(), c.GetProperty("a").GetDouble(),
                orientation, c.GetProperty("z").GetInt32(), placement: ReadPlacementOptions.EndToEnd, uniqueOnly: c.GetProperty("unique").GetBoolean());
            Assert.That(got.Select(l => (l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight)),
                Is.EqualTo(LinkTuples(c.GetProperty("exp"))), $"case {cases}");
            cases++;
            if (c.GetProperty("exp").GetArrayLength() > 0) withLinks++;
            if (c.GetProperty("exp").GetRawText() != c.GetProperty("exp_hamming_model").GetRawText()) differFromHamming++;
        }

        Assert.That(cases, Is.EqualTo(34));
        Assert.That(withLinks, Is.GreaterThanOrEqualTo(15));
        Assert.That(differFromHamming, Is.EqualTo(15), "the real tool changes 15 of the 34 expectations of the old Hamming-model corpus");
    }

    private static List<(int C1, int C2, int Gap, bool R1, bool R2, int W)> LinkTuples(JsonElement exp) =>
        exp.EnumerateArray().Select(l => (C1: l[0].GetInt32(), C2: l[1].GetInt32(), Gap: l[2].GetInt32(), R1: l[3].GetBoolean(), R2: l[4].GetBoolean(), W: l[5].GetInt32())).ToList();

    /// <summary>The explicit exhaustive model (the default before R21b) keeps the brute-force Hamming-model corpus of R1-WP27b (substitutions &lt;= 4, <c>-m 1</c>).</summary>
    [Test]
    public void BuildScaffoldLinksFromPairs_ExhaustiveModel_MatchesPlacementAndSspaceOracle()
    {
        int cases = 0, withLinks = 0;
        foreach (var c in ResourceRows("readpairs_links_oracle.jsonl"))
        {
            var contigs = c.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var pairs = c.GetProperty("pairs").EnumerateArray()
                .Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();
            double insert = c.GetProperty("insert").GetDouble(), sd = c.GetProperty("sd").GetDouble();
            var orientation = Enum.Parse<LibraryOrientation>(c.GetProperty("ori").GetString()!);
            var got = BuildScaffoldLinksFromPairs(contigs, pairs, insert, sd, c.GetProperty("k").GetInt32(), c.GetProperty("a").GetDouble(),
                orientation, c.GetProperty("z").GetInt32(), placement: ReadPlacementOptions.Exhaustive, uniqueOnly: c.GetProperty("unique").GetBoolean());
            Assert.That(got.Select(l => (l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight)),
                Is.EqualTo(LinkTuples(c.GetProperty("exp"))), $"case {cases}");
            cases++;
            if (c.GetProperty("exp").GetArrayLength() > 0) withLinks++;
        }

        Assert.That(cases, Is.EqualTo(34));
        Assert.That(withLinks, Is.GreaterThanOrEqualTo(15));
    }

    [Test]
    public void PlaceReadPairs_FrFragmentAcrossTwoContigs_GivesSspacePlacement()
    {
        var rng = new Random(11);
        string G(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = G(200), gapSeq = G(60), b = G(200), genome = a + gapSeq + b;
        var contigs = new[] { a, b };
        // fragment of 300 starting 50 bases before the end of A: left mate forward on A, right mate = reverse complement inside B
        string left = genome.Substring(150, 40), right = Rc(genome.Substring(150 + 300 - 40, 40));
        var p = PlaceReadPairs(contigs, [(left, right)]).Single();
        Assert.That(p, Is.EqualTo(new ReadPairPlacement(0, 150, 40, false, 1, 300 - 40 + 150 - 260, 40, true, left, Rc(right))));
        // swapped mate order: the same fragment, mate 2 first
        var q = PlaceReadPairs(contigs, [(right, left)]).Single();
        Assert.That((q.Contig1, q.Reverse1, q.Contig2, q.Reverse2), Is.EqualTo((1, true, 0, false)));
    }

    [Test]
    public void PlaceReadPairs_UniqueOnly_DropsRepeatMatesAndSecondBestMates()
    {
        var rng = new Random(5);
        string G(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string rep = G(40), a = G(80) + rep + G(80), b = G(50) + rep + G(80), u = G(40);
        string ua = G(30) + u + G(30);
        var contigs = new[] { a, b, ua };
        Assert.That(PlaceReadPairs(contigs, [(rep, u)]), Is.Empty, "mate 1 matches two contigs: bowtie -m 1 suppresses it");
        Assert.That(PlaceReadPairs(contigs, [(rep, u)], uniqueOnly: false).Single().Contig1, Is.EqualTo(0), "best score tie: lower contig");
        Assert.That(PlaceReadPairs([a + rep + G(30)], [(rep, a[10..50])]), Is.Empty, "two placements on one contig are not unique");
        Assert.That(PlaceReadPairs(contigs, [(G(40), u)]), Is.Empty, "an unplaced mate drops the pair");
    }

    [Test]
    public void BuildScaffoldLinksFromPairs_FeedsScaffold_AndDuplicateFragmentsCountOnce()
    {
        var rng = new Random(2);
        string G(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = G(300), b = G(300), genome = a + G(40) + b;
        var pairs = new List<(string, string)>();
        for (int i = 0; i < 12; i++)
        {
            int s = 200 + i * 5; // fragments of 250 spanning the gap
            pairs.Add((genome.Substring(s, 40), Rc(genome.Substring(s + 250 - 40, 40))));
        }

        var links = BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 5);
        Assert.That(links, Has.Count.EqualTo(1));
        Assert.That((links[0].Contig1, links[0].Contig2, links[0].Weight, links[0].Contig1Reversed, links[0].Contig2Reversed),
            Is.EqualTo((0, 1, 12, false, false)));
        Assert.That(Scaffold([a, b], links), Is.Not.Empty);

        pairs.AddRange(pairs.Take(5)); // exact duplicate pairs: SSPACE's seq1:seq2 filter
        Assert.That(BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 5)[0].Weight, Is.EqualTo(12));
    }

    [Test]
    public void PlaceReadPairs_Validation()
    {
        Assert.Throws<ArgumentNullException>(() => PlaceReadPairs(null!, []));
        Assert.Throws<ArgumentNullException>(() => PlaceReadPairs(["ACGT"], null!));
        Assert.Throws<ArgumentException>(() => PlaceReadPairs([""], []));
        Assert.Throws<ArgumentException>(() => PlaceReadPairs(["ACGTACGT"], [(null!, "ACGT")]));
        Assert.Throws<ArgumentOutOfRangeException>(() => BuildScaffoldLinksFromPairs(["ACGTACGT"], [], 0, 10));
    }
}
