// META-PATHWAY-001 — Metabolic Pathway Enrichment (Over-Representation Analysis)
// Evidence: docs/Evidence/META-PATHWAY-001-Evidence.md
// TestSpec: tests/TestSpecs/META-PATHWAY-001.md
// Source: Boyle EI et al. (2004). Bioinformatics 20(18):3710-3715 (GO::TermFinder);
//         PNNL Proteomics Data Analysis in R/Bioconductor §8.2 Over-Representation Analysis.

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

[TestFixture]
public class MetagenomicsAnalyzer_FindPathwayEnrichment_Tests
{
    private static IReadOnlyDictionary<string, IReadOnlyCollection<string>> Db(
        params (string Id, string[] Genes)[] entries)
        => entries.ToDictionary(e => e.Id, e => (IReadOnlyCollection<string>)e.Genes);

    #region HypergeometricUpperTail — exact probabilities (M1–M7)

    // M1 — PNNL §8.2 worked example: N=8000, M=400, n=100, x=20 → P(X≥20)=7.88e-8.
    [Test]
    public void HypergeometricUpperTail_PnnlWorkedExample_MatchesPublishedPValue()
    {
        double p = MetagenomicsAnalyzer.HypergeometricUpperTail(20, 8000, 400, 100);

        Assert.That(p, Is.EqualTo(7.884747232900224e-08).Within(1e-15),
            "PNNL §8.2: P(X≥20) with N=8000, M=400, n=100 equals 7.88e-8 (published value).");
    }

    // M2 — Hypergeometric symmetry: swapping M↔n leaves P(X≥x) unchanged (same as PNNL example).
    [Test]
    public void HypergeometricUpperTail_SwappedMandN_GivesSameProbability()
    {
        double p = MetagenomicsAnalyzer.HypergeometricUpperTail(20, 8000, 100, 400);

        Assert.That(p, Is.EqualTo(7.884747232900224e-08).Within(1e-15),
            "INV-04: hypergeometric is symmetric under M↔n; (8000,100,400) equals (8000,400,100).");
    }

    // M3 — All query genes in pathway: N=10, M=5, n=5, x=5 → P(X=5)=C(5,5)C(5,0)/C(10,5)=1/252.
    [Test]
    public void HypergeometricUpperTail_AllQueryInPathway_EqualsOneOver252()
    {
        double p = MetagenomicsAnalyzer.HypergeometricUpperTail(5, 10, 5, 5);

        Assert.That(p, Is.EqualTo(1.0 / 252.0).Within(1e-10),
            "P(X≥5)=P(X=5)=C(5,5)C(5,0)/C(10,5)=1/252 by exact rational evaluation.");
    }

    // M4 — Partial overlap: N=4, M=2, n=2, x=1 → P(X≥1)=1−P(X=0)=1−C(2,0)C(2,2)/C(4,2)=5/6.
    [Test]
    public void HypergeometricUpperTail_PartialOverlap_EqualsFiveSixths()
    {
        double p = MetagenomicsAnalyzer.HypergeometricUpperTail(1, 4, 2, 2);

        Assert.That(p, Is.EqualTo(5.0 / 6.0).Within(1e-10),
            "P(X≥1)=1−C(2,0)C(2,2)/C(4,2)=1−1/6=5/6 by exact rational evaluation.");
    }

    // M5 — x=0: empty upper sum ⇒ P=1 (no over-representation possible). PNNL §8.2 corner case.
    [Test]
    public void HypergeometricUpperTail_ZeroOverlap_EqualsOne()
    {
        double p = MetagenomicsAnalyzer.HypergeometricUpperTail(0, 10, 5, 5);

        Assert.That(p, Is.EqualTo(1.0).Within(1e-12),
            "INV-02: x=0 makes the upper sum empty, so P(X≥0)=1.");
    }

    // M6 — At least one: N=10, M=5, n=5, x=1 → P(X≥1)=1−C(5,0)C(5,5)/C(10,5)=1−1/252=251/252.
    [Test]
    public void HypergeometricUpperTail_AtLeastOne_Equals251Over252()
    {
        double p = MetagenomicsAnalyzer.HypergeometricUpperTail(1, 10, 5, 5);

        Assert.That(p, Is.EqualTo(251.0 / 252.0).Within(1e-10),
            "P(X≥1)=1−P(X=0)=1−C(5,0)C(5,5)/C(10,5)=251/252.");
    }

    // M7 — No successes in the population or no draws: X = 0 surely, so P(X≥x) = 0 for x ≥ 1 and 1 for x ≤ 0.
    // scipy.stats.hypergeom.sf(1, 10, 0, 5) = sf(1, 10, 5, 0) = 0.0; R phyper(1, 0, 0, 5, lower.tail=FALSE) = 0.
    [Test]
    public void HypergeometricUpperTail_EmptyPopulationSuccessesOrDraws_IsZeroForPositiveOverlap()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(2, 0, 0, 0), Is.EqualTo(0.0), "N=0");
            Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(2, 10, 0, 5), Is.EqualTo(0.0), "M=0");
            Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(2, 10, 5, 0), Is.EqualTo(0.0), "n=0");
            Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(0, 10, 0, 5), Is.EqualTo(1.0), "x=0");
        });
    }

    // M7c — Impossible parameters (SciPy returns NaN) are rejected.
    [TestCase(1, -1, 0, 0)]
    [TestCase(1, 10, -1, 3)]
    [TestCase(1, 10, 11, 3)]
    [TestCase(1, 10, 3, 11)]
    public void HypergeometricUpperTail_ImpossibleParameters_Throws(int x, int bigN, int bigM, int n)
        => Assert.Throws<ArgumentOutOfRangeException>(
            () => MetagenomicsAnalyzer.HypergeometricUpperTail(x, bigN, bigM, n));

    // Large populations: scipy.stats.hypergeom.sf(x−1, N, M, n), SciPy 1.18.1 (R 4.3.3 phyper agrees).
    [TestCase(1, 20000, 1, 1, 5e-05)]
    [TestCase(60, 20000, 500, 300, 9.326168529839885e-37)]
    [TestCase(900, 20000, 10000, 1500, 4.0859540970930003e-16)]
    [TestCase(2, 20000, 3, 2, 1.5000750037501874e-08)]
    [TestCase(150, 20000, 2000, 200, 1.9890420693108377e-107)]
    [TestCase(5, 20000, 19990, 10, 1.0)]
    public void HypergeometricUpperTail_LargePopulation_MatchesSciPy(int x, int bigN, int bigM, int n, double expected)
        => Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(x, bigN, bigM, n),
            Is.EqualTo(expected).Within(expected * 1e-11));

    // M7b — Infeasible overlap (x > min(M,n)): cannot draw more successes than exist ⇒ P=0.
    // N=10, M=3, n=5, x=4 → upper tail is empty (i ranges x..min(n,M)=3 < 4) ⇒ tail = 0.
    // Cross-checked with SciPy: hypergeom.sf(3, 10, 3, 5) = 0.0.
    [Test]
    public void HypergeometricUpperTail_OverlapExceedsAvailableSuccesses_EqualsZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(4, 10, 3, 5), Is.EqualTo(0.0),
                "x=4 > M=3: no feasible draw of 4 successes from 3 ⇒ P(X≥4)=0 (SciPy sf=0).");
            Assert.That(MetagenomicsAnalyzer.HypergeometricUpperTail(4, 10, 5, 3), Is.EqualTo(0.0),
                "x=4 > n=3: cannot draw 4 successes in only 3 draws ⇒ P(X≥4)=0 (symmetry, SciPy sf=0).");
        });
    }

    #endregion

    #region FindPathwayEnrichment — end-to-end, sorting, fields (M8–M14, S1, S2)

    // M8 / M10 — End-to-end with explicit background: query{g1,g2,g3}, P1={g1..g5}, N=10.
    // Overlap=3, M=5, n=3, N=10 → P(X≥3)=1/12; all PathwayEnrichment fields equal the counts used.
    [Test]
    public void FindPathwayEnrichment_ExplicitBackground_ComputesExactPValueAndFields()
    {
        var query = new[] { "g1", "g2", "g3" };
        var db = Db(("P1", new[] { "g1", "g2", "g3", "g4", "g5" }));
        var background = new[] { "g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g9", "g10" };

        var result = MetagenomicsAnalyzer.FindPathwayEnrichment(query, db, background).Single();

        Assert.Multiple(() =>
        {
            Assert.That(result.Pathway, Is.EqualTo("P1"), "Pathway id passed through.");
            Assert.That(result.Overlap, Is.EqualTo(3), "All 3 query genes are pathway members (x=3).");
            Assert.That(result.PathwaySize, Is.EqualTo(5), "Pathway has 5 members within the background (M=5).");
            Assert.That(result.QuerySize, Is.EqualTo(3), "Distinct query genes (n=3).");
            Assert.That(result.BackgroundSize, Is.EqualTo(10), "Background universe size (N=10).");
            Assert.That(result.PValue, Is.EqualTo(1.0 / 12.0).Within(1e-10),
                "P(X≥3) with N=10,M=5,n=3 = 1/12 by exact evaluation.");
        });
    }

    // M9 — Two pathways, one enriched and one not: results returned ascending by p-value. INV-05.
    [Test]
    public void FindPathwayEnrichment_MultiplePathways_SortedAscendingByPValue()
    {
        var query = new[] { "g1", "g2", "g3" };
        var db = Db(
            ("Enriched", new[] { "g1", "g2", "g3", "g4", "g5" }),   // overlap 3
            ("NotEnriched", new[] { "g6", "g7", "g8" }));            // overlap 0 → p=1
        var background = new[] { "g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g9", "g10" };

        var results = MetagenomicsAnalyzer.FindPathwayEnrichment(query, db, background);

        Assert.Multiple(() =>
        {
            Assert.That(results[0].Pathway, Is.EqualTo("Enriched"), "Most significant pathway first.");
            Assert.That(results[1].Pathway, Is.EqualTo("NotEnriched"), "Least significant pathway last.");
            Assert.That(results[0].PValue, Is.LessThanOrEqualTo(results[1].PValue),
                "INV-05: results ascending by p-value.");
            Assert.That(results[1].PValue, Is.EqualTo(1.0).Within(1e-12),
                "Disjoint pathway has overlap 0 ⇒ p=1.");
        });
    }

    // M11 — Null query → ArgumentNullException.
    [Test]
    public void FindPathwayEnrichment_NullQuery_Throws()
        => Assert.Throws<ArgumentNullException>(
            () => MetagenomicsAnalyzer.FindPathwayEnrichment(null!, Db(("P1", new[] { "g1" }))),
            "Null query genes must throw ArgumentNullException.");

    // M12 — Null pathway database → ArgumentNullException.
    [Test]
    public void FindPathwayEnrichment_NullDatabase_Throws()
        => Assert.Throws<ArgumentNullException>(
            () => MetagenomicsAnalyzer.FindPathwayEnrichment(new[] { "g1" }, null!),
            "Null pathway database must throw ArgumentNullException.");

    // M13 — Empty pathway database → empty result list.
    [Test]
    public void FindPathwayEnrichment_EmptyDatabase_ReturnsEmpty()
    {
        var results = MetagenomicsAnalyzer.FindPathwayEnrichment(
            new[] { "g1" }, Db());

        Assert.That(results, Is.Empty, "No pathways to test ⇒ empty result list.");
    }

    // M14 — Query disjoint from pathway: overlap 0, p=1. INV-02.
    [Test]
    public void FindPathwayEnrichment_NoOverlap_PValueOne()
    {
        var query = new[] { "x1", "x2" };
        var db = Db(("P1", new[] { "g1", "g2", "g3" }));
        var background = new[] { "g1", "g2", "g3", "x1", "x2" };

        var result = MetagenomicsAnalyzer.FindPathwayEnrichment(query, db, background).Single();

        Assert.Multiple(() =>
        {
            Assert.That(result.Overlap, Is.EqualTo(0), "No query gene is a pathway member.");
            Assert.That(result.PValue, Is.EqualTo(1.0).Within(1e-12), "INV-02: overlap 0 ⇒ p=1.");
        });
    }

    // S1 — Default background (none supplied) = union(pathway members ∪ query); N derived from that.
    // query{g1,g2,g3}, P1={g1..g5}; union = {g1..g5} ⇒ N=5, M=5, n=3, x=3 → P(X≥3)=1.0.
    [Test]
    public void FindPathwayEnrichment_DefaultBackground_UsesUnionOfMembersAndQuery()
    {
        var query = new[] { "g1", "g2", "g3" };
        var db = Db(("P1", new[] { "g1", "g2", "g3", "g4", "g5" }));

        var result = MetagenomicsAnalyzer.FindPathwayEnrichment(query, db).Single();

        Assert.Multiple(() =>
        {
            Assert.That(result.BackgroundSize, Is.EqualTo(5),
                "ASSUMPTION: default background = union(pathway ∪ query) = {g1..g5}, N=5.");
            Assert.That(result.PValue, Is.EqualTo(1.0).Within(1e-12),
                "With N=M=5, n=3, x=3 the whole population is the pathway ⇒ P(X≥3)=1.");
        });
    }

    // S2 — Duplicate query genes are counted once (set semantics): n=3, not 5.
    [Test]
    public void FindPathwayEnrichment_DuplicateQueryGenes_CountedOnce()
    {
        var query = new[] { "g1", "g1", "g2", "g3", "g3" };
        var db = Db(("P1", new[] { "g1", "g2", "g3", "g4", "g5" }));
        var background = new[] { "g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g9", "g10" };

        var result = MetagenomicsAnalyzer.FindPathwayEnrichment(query, db, background).Single();

        Assert.Multiple(() =>
        {
            Assert.That(result.QuerySize, Is.EqualTo(3), "Distinct query genes only (n=3).");
            Assert.That(result.PValue, Is.EqualTo(1.0 / 12.0).Within(1e-10),
                "Same as M8 after de-duplication: P(X≥3) with N=10,M=5,n=3 = 1/12.");
        });
    }

    #endregion

    #region Conventions of the reference tools (tools/review/oracles/B17/pathway_enrichment_oracle.py)

    private static readonly string[] OracleQuery = { "g1", "g2", "g3", "z1", "z2" };

    private static IReadOnlyDictionary<string, IReadOnlyCollection<string>> OracleDb() => Db(
        ("P4", new[] { "g9", "g10" }),
        ("P1", new[] { "g1", "g2", "g3", "g4", "g5" }),
        ("P2", new[] { "g1", "g6", "g7" }),
        ("P3", new[] { "g2", "g3", "g8", "y1" }));

    private static readonly string[] OracleBackground = Enumerable.Range(1, 10).Select(i => $"g{i}").ToArray();

    private static void AssertRows(
        IReadOnlyList<MetagenomicsAnalyzer.PathwayEnrichment> actual, int n, int bigN,
        params (string Id, int X, int M, double P, double Q)[] expected)
    {
        Assert.That(actual.Select(r => r.Pathway), Is.EqualTo(expected.Select(r => r.Id)));
        Assert.Multiple(() =>
        {
            foreach (var (row, e) in actual.Zip(expected))
            {
                Assert.That((row.Overlap, row.PathwaySize, row.QuerySize, row.BackgroundSize),
                    Is.EqualTo((e.X, e.M, n, bigN)), e.Id);
                Assert.That(row.PValue, Is.EqualTo(e.P).Within(1e-12), e.Id);
                Assert.That(row.AdjustedPValue, Is.EqualTo(e.Q).Within(1e-12), e.Id);
            }
        });
    }

    // Query genes outside the background (z1, z2) are discarded (GO::TermFinder, enricher, GOATOOLS, GSEApy);
    // BH over the three pathways with a query gene (enricher).
    [Test]
    public void FindPathwayEnrichment_QueryOutsideBackground_DiscardedAndBhAdjusted()
        => AssertRows(
            MetagenomicsAnalyzer.FindPathwayEnrichment(OracleQuery, OracleDb(), OracleBackground), n: 3, bigN: 10,
            ("P1", 3, 5, 0.08333333333333333, 0.25),
            ("P3", 2, 3, 0.18333333333333332, 0.27499999999999997),
            ("P2", 1, 3, 0.7083333333333333, 0.7083333333333333),
            ("P4", 0, 2, 1.0, 1.0));

    // No background: the annotated genes (N = 11, incl. y1); unannotated query genes are discarded (enricher).
    [Test]
    public void FindPathwayEnrichment_DefaultBackground_IsAnnotatedGenes()
        => AssertRows(
            MetagenomicsAnalyzer.FindPathwayEnrichment(OracleQuery, OracleDb()), n: 3, bigN: 11,
            ("P1", 3, 5, 0.0606060606060606, 0.1818181818181818),
            ("P3", 2, 4, 0.27878787878787875, 0.4181818181818181),
            ("P2", 1, 3, 0.6606060606060606, 0.6606060606060606),
            ("P4", 0, 2, 1.0, 1.0));

    // clusterProfiler default for a supplied universe: intersect(annotated, universe).
    [Test]
    public void FindPathwayEnrichment_RestrictBackgroundToAnnotated_DropsUnannotatedGenes()
    {
        var background = OracleBackground.Concat(new[] { "u1", "u2", "u3" }).ToArray();

        var asSupplied = MetagenomicsAnalyzer.FindPathwayEnrichment(OracleQuery, OracleDb(), background);
        var restricted = MetagenomicsAnalyzer.FindPathwayEnrichment(OracleQuery, OracleDb(), background,
            new MetagenomicsAnalyzer.PathwayEnrichmentOptions(RestrictBackgroundToAnnotated: true));

        Assert.Multiple(() =>
        {
            Assert.That(asSupplied[0].BackgroundSize, Is.EqualTo(13));
            Assert.That(restricted[0].BackgroundSize, Is.EqualTo(10));
            Assert.That(restricted[0].PValue, Is.EqualTo(1.0 / 12.0).Within(1e-12));
        });
    }

    // GOATOOLS family: BH over every pathway, zero-overlap ones included (m = 4).
    [Test]
    public void FindPathwayEnrichment_CorrectOverAllPathways_CountsZeroOverlapSets()
        => AssertRows(
            MetagenomicsAnalyzer.FindPathwayEnrichment(OracleQuery, OracleDb(), OracleBackground,
                new MetagenomicsAnalyzer.PathwayEnrichmentOptions(CorrectOverAllPathways: true)), n: 3, bigN: 10,
            ("P1", 3, 5, 0.08333333333333333, 0.3333333333333333),
            ("P3", 2, 3, 0.18333333333333332, 0.36666666666666664),
            ("P2", 1, 3, 0.7083333333333333, 0.9444444444444443),
            ("P4", 0, 2, 1.0, 1.0));

    // minGSSize/maxGSSize act on the size within the background, before the correction.
    [Test]
    public void FindPathwayEnrichment_SizeLimits_FilterBeforeAdjustment()
        => AssertRows(
            MetagenomicsAnalyzer.FindPathwayEnrichment(OracleQuery, OracleDb(), OracleBackground,
                new MetagenomicsAnalyzer.PathwayEnrichmentOptions(MinPathwaySize: 3, MaxPathwaySize: 4)), n: 3, bigN: 10,
            ("P3", 2, 3, 0.18333333333333332, 0.36666666666666664),
            ("P2", 1, 3, 0.7083333333333333, 0.7083333333333333));

    #endregion

    #region Property test (C1)

    // C1 — INV-01: p-value is always within [0,1] over a range of feasible inputs.
    [Test]
    public void HypergeometricUpperTail_VariousInputs_PValueWithinUnitInterval()
    {
        Assert.Multiple(() =>
        {
            for (int bigN = 2; bigN <= 12; bigN++)
                for (int bigM = 1; bigM < bigN; bigM++)
                    for (int n = 1; n < bigN; n++)
                        for (int x = 0; x <= Math.Min(bigM, n); x++)
                        {
                            double p = MetagenomicsAnalyzer.HypergeometricUpperTail(x, bigN, bigM, n);
                            Assert.That(p, Is.InRange(0.0, 1.0),
                                $"INV-01: P must be in [0,1] for x={x},N={bigN},M={bigM},n={n}.");
                        }
        });
    }

    #endregion
}
