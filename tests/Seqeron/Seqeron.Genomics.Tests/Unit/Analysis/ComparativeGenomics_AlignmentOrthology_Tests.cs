// COMPGEN-ORTHO-001 — alignment-based reciprocal best hits and InParanoid groups.
// Evidence: docs/Evidence/COMPGEN-ORTHO-001-Evidence.md
// Sources: Moreno-Hagelsieb & Latimer (2008) Bioinformatics 24:319 (bit-score ranking, E <= 1e-6, >= 50% coverage);
//          Remm, Storm & Sonnhammer (2001) J Mol Biol 314:1041 and InParanoid 4.1 (in-paralog rules and defaults).
// Reference values: NCBI BLAST+ 2.12.0 blastp -seg no -comp_based_stats 0 -use_sw_tback.

using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_AlignmentOrthology_Tests
{
    // P1 = 80 residues; Q1 = P1 with every 5th residue substituted (no shared 5-mer, 80% identity); O1 unrelated.
    private const string P1 = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ";
    private const string Q1 = "MSKGDELFTAVVPIMVELDADVNGYKFSVTGEGEADATYAKLTLRFICTSGKLPIPWPTMVTTFTYGVQSFSRYADHMKE";
    private const string O1 = "MAHHHHHHVGTGSNDDDDKSPMGYRDPMSDNPRRWQWCCNNAPLLQRSTAVWYHIKMFEDCPQNGA";

    private static Gene Protein(string id, string sequence) => new(id, "g", 0, sequence.Length, '+', sequence);

    private static HomologyHit Hit(string q, string s, double bits, double eValue = 1e-20, int span = 100)
        => new(q, s, bits, eValue, 100, 100, span, span, span, span);

    [Test]
    public void SearchProteinHits_MatchesBlastp()
    {
        var hit = SearchProteinHits(
            new[] { Protein("p1", P1) }, new[] { Protein("q1", Q1), Protein("o1", O1) })
            .Single(h => h.SubjectId == "q1");

        Assert.Multiple(() =>
        {
            // blastp: score 361, bit score 143 (361 -> (0.267*361 - ln 0.041)/ln 2), E 8.61e-52, 64/80 identities.
            Assert.That(hit.BitScore, Is.EqualTo((0.267 * 361 - Math.Log(0.041)) / Math.Log(2)).Within(1e-9));
            Assert.That(hit.EValue, Is.EqualTo(8.61e-52).Within(0.005e-52));
            Assert.That(hit.Identities, Is.EqualTo(64));
            Assert.That(hit.AlignmentColumns, Is.EqualTo(80));
            Assert.That(hit.QueryMatchSpan, Is.EqualTo(80));
        });
    }

    [Test]
    public void FindOrthologsByAlignment_DivergedProteins_FoundWhereKmerRankingFindsNothing()
    {
        var g1 = new[] { Protein("p1", P1) };
        var g2 = new[] { Protein("q1", Q1), Protein("o1", O1) };

        var pair = FindOrthologsByAlignment(g1, g2).Single();

        Assert.Multiple(() =>
        {
            Assert.That(FindOrthologs(g1, g2), Is.Empty, "no shared 5-mer");
            Assert.That((pair.Gene1Id, pair.Gene2Id), Is.EqualTo(("p1", "q1")));
            Assert.That(pair.Identity, Is.EqualTo(0.8).Within(1e-12));
            Assert.That(pair.Coverage, Is.EqualTo(1.0));
            Assert.That(pair.AlignmentLength, Is.EqualTo(80));
        });
    }

    [Test]
    public void FindOrthologsFromHits_AppliesEValueCoverageAndBitScoreThenEValueRanking()
    {
        // Moreno-Hagelsieb & Latimer: E <= 1e-6; aligned fraction >= 0.5 of either protein; bit score, then E-value.
        var forward = new[]
        {
            Hit("a", "weakE", 500, eValue: 1e-5),
            Hit("a", "short", 400, span: 49),
            Hit("a", "x", 100, eValue: 1e-20),
            Hit("a", "y", 100, eValue: 1e-30),
        };
        var backward = new[] { Hit("weakE", "a", 500), Hit("short", "a", 400), Hit("x", "a", 100), Hit("y", "a", 100) };

        var pair = FindOrthologsFromHits(forward, backward).Single();

        Assert.That((pair.Gene1Id, pair.Gene2Id), Is.EqualTo(("a", "y")));
    }

    // InParanoid: seed a1-b1 scores 100, self score 200. a2: s(a1,a2)=150 >= best inter-species score of a1 and of a2
    // => in-paralog with confidence (150-100)/(200-100) = 0.5. a3: s(a1,a3)=80 < 100 => out-paralog, excluded.
    // a4: s(a1,a4)=102 => confidence 0.02 < 0.05, not reported.
    private static IReadOnlyList<InParanoidGroup> Cluster(InParanoidOptions? options = null) =>
        FindInParanoidGroupsFromHits(
            new[] { "a1", "a2", "a3", "a4" },
            new[] { "b1" },
            new[] { Hit("a1", "b1", 100) },
            new[] { Hit("b1", "a1", 100) },
            new[] { Hit("a1", "a1", 200), Hit("a1", "a2", 150), Hit("a1", "a4", 102), Hit("a1", "a3", 80) },
            new[] { Hit("b1", "b1", 200) },
            options);

    [Test]
    public void InParanoid_InParalogConfidenceAndOutParalogExclusion()
    {
        var group = Cluster().Single();

        Assert.Multiple(() =>
        {
            Assert.That((group.Score, group.SeedA, group.SeedB), Is.EqualTo((100, "a1", "b1")));
            Assert.That(group.MembersA, Is.EqualTo(new[] { new InParalog("a1", 1.0), new InParalog("a2", 0.5) }));
            Assert.That(group.MembersB, Is.EqualTo(new[] { new InParalog("b1", 1.0) }));
            Assert.That(Cluster(new InParanoidOptions { ConfidenceCutoff = 0 }).Single().MembersA.Select(m => m.GeneId),
                Is.EqualTo(new[] { "a1", "a2", "a4" }));
        });
    }

    [TestCase(50.0, 75)]  // both directions: (100 + 50) / 2
    [TestCase(30.0, -1)]  // reverse hit below 40 bits is no hit at all: no mutual best hit
    public void InParanoid_SymmetrisesInterSpeciesScores(double reverseBits, int expectedScore)
    {
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a1" }, new[] { "b1" },
            new[] { Hit("a1", "b1", 100) }, new[] { Hit("b1", "a1", reverseBits) },
            new[] { Hit("a1", "a1", 200) }, new[] { Hit("b1", "b1", 200) });

        Assert.That(groups.Select(g => g.Score),
            Is.EqualTo(expectedScore < 0 ? Array.Empty<int>() : new[] { expectedScore }));
    }

    [Test]
    public void InParanoid_MergesEquallyScoringSeedPairs()
    {
        // a1 hits b1 and b2 equally (grey zone 0): two seed pairs sharing a1 form one group.
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a1" }, new[] { "b1", "b2" },
            new[] { Hit("a1", "b1", 100), Hit("a1", "b2", 100) },
            new[] { Hit("b1", "a1", 100), Hit("b2", "a1", 100) },
            new[] { Hit("a1", "a1", 200) },
            new[] { Hit("b1", "b1", 200), Hit("b1", "b2", 90), Hit("b2", "b2", 200), Hit("b2", "b1", 90) });

        Assert.That(groups.Single().MembersB.Select(m => (m.GeneId, m.Confidence)),
            Is.EqualTo(new[] { ("b1", 1.0), ("b2", 1.0) }));
    }

    [TestCase(150.0, 1)]
    [TestCase(151.0, 0)]
    public void InParanoid_OutgroupRejectsSeedPairOnlyAbove50Bits(double outgroupBits, int expectedGroups)
    {
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a1" }, new[] { "b1" },
            new[] { Hit("a1", "b1", 100) }, new[] { Hit("b1", "a1", 100) },
            new[] { Hit("a1", "a1", 200) }, new[] { Hit("b1", "b1", 200) },
            hitsAOutgroup: new[] { Hit("a1", "c1", outgroupBits) });

        Assert.That(groups, Has.Count.EqualTo(expectedGroups));
    }

    [Test]
    public void FindInParanoidGroups_FromSequences_GroupsRecentDuplicate()
    {
        // p1' differs from P1 in one residue: closer to P1 than the ortholog Q1 is => in-paralog of P1.
        string duplicate = P1.Remove(10, 1).Insert(10, "A");
        var groups = FindInParanoidGroups(
            new[] { Protein("p1", P1), Protein("p1dup", duplicate) },
            new[] { Protein("q1", Q1), Protein("o1", O1) });

        var group = groups.Single();
        Assert.Multiple(() =>
        {
            Assert.That(group.MembersA.Select(m => m.GeneId), Is.EqualTo(new[] { "p1", "p1dup" }));
            Assert.That(group.MembersB.Select(m => m.GeneId), Is.EqualTo(new[] { "q1" }));
        });
    }

    [Test]
    public void AlignmentOrthology_NullAndDuplicateArguments_Throw()
    {
        var one = new[] { Protein("a", P1) };
        var none = Array.Empty<HomologyHit>();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FindOrthologsByAlignment(null!, one));
            Assert.Throws<ArgumentNullException>(() => FindOrthologsFromHits(none, null!));
            Assert.Throws<ArgumentNullException>(() => SearchProteinHits(one, null!));
            Assert.Throws<ArgumentNullException>(() => FindInParanoidGroups(one, null!));
            Assert.Throws<ArgumentException>(() => FindInParanoidGroupsFromHits(
                new[] { "a", "a" }, new[] { "b" }, none, none, none, none));
        });
    }

    [Test]
    public void KmerRanking_IsCaseInsensitive()
    {
        var pair = FindOrthologs(
            new[] { Protein("a", "ACGTACGTACGTAC") }, new[] { Protein("b", "acgtacgtacgtac") }).Single();

        Assert.That((pair.Identity, pair.Coverage), Is.EqualTo((1.0, 1.0)));
    }
}
