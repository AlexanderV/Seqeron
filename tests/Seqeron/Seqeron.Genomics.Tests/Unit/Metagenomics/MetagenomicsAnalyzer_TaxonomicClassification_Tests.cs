namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Test suite for META-CLASS-001: Kraken-style taxonomic classification
/// (taxonomy tree + k-mer LCA database + per-read RTL classification).
///
/// Source: Wood DE, Salzberg SL. "Kraken: ultrafast metagenomic sequence classification
/// using exact alignments." Genome Biology 2014, 15:R46. doi:10.1186/gb-2014-15-3-r46.
/// Verbatim rules used here:
/// - DB build: a record is "a k-mer and the LCA of all organisms whose genomes contain that
///   k-mer"; when a k-mer's LCA is already set, store "the LCA of the stored value and the
///   current sequence's taxon".
/// - Classification: hit taxa and their ancestors form the classification tree; "Each node ...
///   is weighted with the number of k-mers ... that mapped to the taxon associated with that
///   node"; "each root-to-leaf (RTL) path ... is scored by ... the sum of all node weights along
///   the path. The maximum scoring RTL path ... is the classification path"; ties → "the LCA of
///   all those paths' leaves is selected". No hits → unclassified (root here).
///
/// All expected taxa below are hand-derived from these rules on a fixed hand-built taxonomy, and
/// every k-mer used is its own canonical form (kmer == min(kmer, revcomp)) at k = 4, so the
/// k-mer→taxon mapping is fully controlled and Q/C are countable by hand.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_TaxonomicClassification_Tests
{
    // ------------------------------------------------------------------
    // Hand-built taxonomy (NCBI-style ids):
    //
    //                         root(1)
    //              ┌────────────┴───────────────┐
    //         Archaea(5)                    Bacteria(2) [domain]
    //          [domain]                         │
    //                                  Proteobacteria(3) [phylum]
    //                                           │
    //                              Gammaproteobacteria(4) [class]
    //                                           │
    //                            Enterobacteriaceae(10) [family]
    //                              ┌────────────┴───────────┐
    //                       Escherichia(20)[genus]   Salmonella(21)[genus]
    //                        ┌────────┴────────┐            │
    //                  E.coli(100)     E.fergusonii(101)  S.enterica(200)
    //                   [species]        [species]         [species]
    //
    // Hand-derived LCAs:
    //   Lca(100,101) = 20  (siblings → parent genus)
    //   Lca(100,200) = 10  (different genera → family)
    //   Lca(20,100)  = 20  (ancestor/descendant → ancestor)
    //   Lca(100,100) = 100 (self)
    //   Lca(100,5)   = 1   (disjoint top branches → root)
    // ------------------------------------------------------------------
    private static TaxonomyTree BuildTaxonomy() => new(new[]
    {
        new TaxonNode(1,   "root",                "root",    1),
        new TaxonNode(5,   "Archaea",             "domain",  1),
        new TaxonNode(2,   "Bacteria",            "domain",  1),
        new TaxonNode(3,   "Proteobacteria",      "phylum",  2),
        new TaxonNode(4,   "Gammaproteobacteria", "class",   3),
        new TaxonNode(10,  "Enterobacteriaceae",  "family",  4),
        new TaxonNode(20,  "Escherichia",         "genus",   10),
        new TaxonNode(21,  "Salmonella",          "genus",   10),
        new TaxonNode(100, "Escherichia coli",    "species", 20),
        new TaxonNode(101, "Escherichia fergusonii", "species", 20),
        new TaxonNode(200, "Salmonella enterica", "species", 21),
    });

    #region TaxonomyTree.Lca unit tests (hand-derived)

    [Test]
    [Description("LCA: siblings → their shared parent")]
    public void Lca_Siblings_ReturnsParent()
    {
        var t = BuildTaxonomy();
        // E.coli(100) and E.fergusonii(101) are siblings under Escherichia(20).
        Assert.That(t.Lca(100, 101), Is.EqualTo(20));
        // Order independent.
        Assert.That(t.Lca(101, 100), Is.EqualTo(20));
    }

    [Test]
    [Description("LCA: ancestor/descendant → the ancestor")]
    public void Lca_AncestorDescendant_ReturnsAncestor()
    {
        var t = BuildTaxonomy();
        Assert.That(t.Lca(20, 100), Is.EqualTo(20));
        Assert.That(t.Lca(100, 20), Is.EqualTo(20));
    }

    [Test]
    [Description("LCA: a node with itself → itself")]
    public void Lca_SameNode_ReturnsItself()
    {
        var t = BuildTaxonomy();
        Assert.That(t.Lca(100, 100), Is.EqualTo(100));
    }

    [Test]
    [Description("LCA: disjoint top-level branches → root")]
    public void Lca_DisjointBranches_ReturnsRoot()
    {
        var t = BuildTaxonomy();
        // Archaea(5) and E.coli(100) share only the root.
        Assert.That(t.Lca(5, 100), Is.EqualTo(1));
    }

    [Test]
    [Description("LCA: different genera resolve to their common family")]
    public void Lca_DifferentGenera_ReturnsFamily()
    {
        var t = BuildTaxonomy();
        // E.coli(100, genus Escherichia) vs S.enterica(200, genus Salmonella) → family(10).
        Assert.That(t.Lca(100, 200), Is.EqualTo(10));
    }

    [Test]
    [Description("LCA over a set folds pairwise: {100,101,200} → family(10)")]
    public void Lca_OfSet_FoldsPairwise()
    {
        var t = BuildTaxonomy();
        // Lca(100,101)=20, then Lca(20,200)=10.
        Assert.That(t.Lca(new[] { 100, 101, 200 }), Is.EqualTo(10));
    }

    [Test]
    [Description("Tree helpers: path-to-root, depth, ancestry")]
    public void Tree_PathAndAncestry_AreCorrect()
    {
        var t = BuildTaxonomy();
        Assert.Multiple(() =>
        {
            Assert.That(t.GetPathToRoot(100), Is.EqualTo(new[] { 100, 20, 10, 4, 3, 2, 1 }));
            Assert.That(t.GetDepth(1), Is.EqualTo(0));
            Assert.That(t.GetDepth(100), Is.EqualTo(6));
            Assert.That(t.IsAncestorOf(20, 100), Is.True);
            Assert.That(t.IsAncestorOf(100, 20), Is.False);
            Assert.That(t.IsAncestorOf(100, 100), Is.True, "a taxon is its own ancestor");
        });
    }

    #endregion

    #region BuildKmerDatabase tests

    [Test]
    [Description("Empty reference set → empty database")]
    public void BuildKmerDatabase_EmptyInput_ReturnsEmpty()
    {
        var t = BuildTaxonomy();
        var db = MetagenomicsAnalyzer.BuildKmerDatabase(
            new List<(int, string)>(), t, k: 4);
        Assert.That(db, Is.Empty);
    }

    [Test]
    [Description("Reference shorter than k → no k-mers")]
    public void BuildKmerDatabase_SequenceShorterThanK_ReturnsEmpty()
    {
        var t = BuildTaxonomy();
        var db = MetagenomicsAnalyzer.BuildKmerDatabase(
            new[] { (100, "AGC") }, t, k: 4);
        Assert.That(db, Is.Empty);
    }

    [Test]
    [Description("Single reference: each canonical k-mer maps to that taxon")]
    public void BuildKmerDatabase_SingleReference_MapsToTaxon()
    {
        var t = BuildTaxonomy();
        // "AAAACAA" (k=4): windows AAAA, AAAC, AACA, ACAA — all distinct, all self-canonical.
        var db = MetagenomicsAnalyzer.BuildKmerDatabase(
            new[] { (100, "AAAACAA") }, t, k: 4);

        Assert.Multiple(() =>
        {
            Assert.That(db.Count, Is.EqualTo(4), "7 - 4 + 1 = 4 distinct canonical k-mers");
            Assert.That(db.Values.All(v => v == 100), Is.True);
            Assert.That(db.ContainsKey("AAAA"), Is.True);
        });
    }

    [Test]
    [Description("Kraken DB-build LCA: a k-mer shared by two species collapses to their LCA (genus)")]
    public void BuildKmerDatabase_SharedKmer_CollapsesToLca()
    {
        var t = BuildTaxonomy();
        // Both references contain the (palindromic, self-canonical) k-mer AGCT:
        //   E.coli(100)        ref "AGCTAAAA" → AGCT, GCTA, CTAA, TAAA
        //   E.fergusonii(101)  ref "AGCTCCCC" → AGCT(shared), GCTC(canon GAGC), CTCC, TCCC(canon GGGA)
        // AGCT is owned by 100 and 101 ⇒ stored value = Lca(100,101) = Escherichia(20).
        var db = MetagenomicsAnalyzer.BuildKmerDatabase(
            new[] { (100, "AGCTAAAA"), (101, "AGCTCCCC") }, t, k: 4);

        Assert.Multiple(() =>
        {
            Assert.That(db["AGCT"], Is.EqualTo(20), "shared k-mer → LCA = genus Escherichia(20)");
            Assert.That(db["GCTA"], Is.EqualTo(100), "E.coli-only k-mer stays at species 100");
            Assert.That(db["GAGC"], Is.EqualTo(101), "E.fergusonii-only k-mer (canon of GCTC) stays at species 101");
        });
    }

    [Test]
    [Description("DB build skips ambiguous (non-ACGT) k-mers and uppercases input")]
    public void BuildKmerDatabase_AmbiguousSkipped_MixedCaseHandled()
    {
        var t = BuildTaxonomy();
        // lowercase + an N: only the all-ACGT windows are indexed; all keys uppercase ACGT.
        var db = MetagenomicsAnalyzer.BuildKmerDatabase(
            new[] { (100, "aaaaNcaa") }, t, k: 4);

        Assert.Multiple(() =>
        {
            Assert.That(db.Count, Is.GreaterThan(0));
            foreach (var key in db.Keys)
                Assert.That(key, Does.Match("^[ACGT]+$"), $"k-mer '{key}' must be uppercase ACGT");
        });
    }

    [Test]
    [Description("DB build rejects a reference taxon not present in the taxonomy tree")]
    public void BuildKmerDatabase_UnknownTaxon_Throws()
    {
        var t = BuildTaxonomy();
        Assert.Throws<KeyNotFoundException>(() =>
            MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (999, "AAAACAA") }, t, k: 4));
    }

    #endregion

    #region ClassifyReads tests (RTL / LCA, hand-derived)

    private static MetagenomicsAnalyzer.TaxonomicClassification ClassifyOne(
        string sequence, IReadOnlyDictionary<string, int> db, TaxonomyTree tree, int k = 4)
        => MetagenomicsAnalyzer.ClassifyReads(new[] { ("r", sequence) }, db, tree, k).Single();

    [Test]
    [Description("Read hitting one species → that species (RTL path = single leaf)")]
    public void ClassifyReads_SingleSpecies_AssignsThatSpecies()
    {
        var t = BuildTaxonomy();
        // All 4 windows of "AAAACAA" map to E.coli(100).
        var db = new Dictionary<string, int>
        {
            ["AAAA"] = 100, ["AAAC"] = 100, ["AACA"] = 100, ["ACAA"] = 100,
        };

        var r = ClassifyOne("AAAACAA", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(100), "single leaf 100 → assigned E.coli");
            Assert.That(r.TaxonName, Is.EqualTo("Escherichia coli"));
            Assert.That(r.Rank, Is.EqualTo("species"));
            Assert.That(r.RtlScore, Is.EqualTo(4), "RTL score = sum of node weights on root→100 = 4");
            Assert.That(r.TotalKmers, Is.EqualTo(4), "Q = 4 non-ambiguous k-mers");
            Assert.That(r.MatchedKmers, Is.EqualTo(4), "C = clade(100) k-mers = 4");
            Assert.That(r.Confidence, Is.EqualTo(1.0).Within(1e-9));
            Assert.That(r.Genus, Is.EqualTo("Escherichia"));
            Assert.That(r.Species, Is.EqualTo("Escherichia coli"));
        });
    }

    [Test]
    [Description("Read splitting equally between two species of one genus → the genus (LCA of tied leaves)")]
    public void ClassifyReads_SplitWithinGenus_AssignsGenusLca()
    {
        var t = BuildTaxonomy();
        // 2 windows → E.coli(100), 2 windows → E.fergusonii(101).
        // Leaves {100,101} each score 2 (own weight only; sibling paths are disjoint below genus).
        // Tie → Lca(100,101) = Escherichia(20).
        var db = new Dictionary<string, int>
        {
            ["AAAA"] = 100, ["AAAC"] = 100, ["AACA"] = 101, ["ACAA"] = 101,
        };

        var r = ClassifyOne("AAAACAA", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(20), "tied species leaves → LCA = genus Escherichia(20)");
            Assert.That(r.TaxonName, Is.EqualTo("Escherichia"));
            Assert.That(r.Rank, Is.EqualTo("genus"));
            Assert.That(r.RtlScore, Is.EqualTo(2), "each tied RTL path scores 2");
            Assert.That(r.TotalKmers, Is.EqualTo(4));
            Assert.That(r.MatchedKmers, Is.EqualTo(4), "C = clade(20) = both species' 4 k-mers");
            Assert.That(r.Confidence, Is.EqualTo(1.0).Within(1e-9));
        });
    }

    [Test]
    [Description("Read splitting equally across two genera → their family (LCA of tied leaves)")]
    public void ClassifyReads_SplitAcrossGenera_AssignsFamilyLca()
    {
        var t = BuildTaxonomy();
        // 2 windows → E.coli(100), 2 windows → S.enterica(200). Tie → Lca(100,200)=family(10).
        var db = new Dictionary<string, int>
        {
            ["AAAA"] = 100, ["AAAC"] = 100, ["AACA"] = 200, ["ACAA"] = 200,
        };

        var r = ClassifyOne("AAAACAA", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(10), "tied across genera → LCA = Enterobacteriaceae(10)");
            Assert.That(r.Rank, Is.EqualTo("family"));
            Assert.That(r.RtlScore, Is.EqualTo(2));
            Assert.That(r.MatchedKmers, Is.EqualTo(4), "C = clade(10) = all 4 k-mers");
            Assert.That(r.Confidence, Is.EqualTo(1.0).Within(1e-9));
        });
    }

    [Test]
    [Description("RTL with ancestor weight: a clear single max path wins (no tie)")]
    public void ClassifyReads_RtlAncestorWeight_SingleWinner()
    {
        var t = BuildTaxonomy();
        // Hits: E.coli(100)×1, E.fergusonii(101)×2, genus Escherichia(20)×1 (a collapsed shared k-mer).
        // Leaves = {100,101} (20 is their ancestor → internal node, contributes weight to both paths).
        //   RTL(100) = w(100)+w(20) = 1+1 = 2
        //   RTL(101) = w(101)+w(20) = 2+1 = 3   ← unique maximum
        // Assigned = 101 (E.fergusonii). C = clade(101) = 2; Q = 4.
        var db = new Dictionary<string, int>
        {
            ["AAAA"] = 100, ["AAAC"] = 101, ["AACA"] = 101, ["ACAA"] = 20,
        };

        var r = ClassifyOne("AAAACAA", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(101), "max RTL path leaf = E.fergusonii(101)");
            Assert.That(r.RtlScore, Is.EqualTo(3), "RTL(101) = w(101)+w(20) = 2+1 = 3");
            Assert.That(r.TotalKmers, Is.EqualTo(4));
            Assert.That(r.MatchedKmers, Is.EqualTo(2), "C = clade(101) k-mers = 2 (genus hit is outside the clade)");
            Assert.That(r.Confidence, Is.EqualTo(0.5).Within(1e-9), "C/Q = 2/4");
        });
    }

    [Test]
    [Description("Read with no k-mer hits → unclassified (root, taxon 1), confidence 0")]
    public void ClassifyReads_NoHits_Unclassified()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int> { ["GGGG"] = 100 }; // nothing the read produces
        var r = ClassifyOne("AAAACAA", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(TaxonomyTree.RootId), "no hits → root/unclassified");
            Assert.That(r.TaxonName, Is.EqualTo("root"));
            Assert.That(r.RtlScore, Is.EqualTo(0));
            Assert.That(r.MatchedKmers, Is.EqualTo(0));
            Assert.That(r.TotalKmers, Is.EqualTo(4), "Q still counts the 4 queried k-mers");
            Assert.That(r.Confidence, Is.EqualTo(0.0));
        });
    }

    [Test]
    [Description("Empty / short reads → unclassified with Q = 0")]
    public void ClassifyReads_EmptyOrShort_Unclassified()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int> { ["AAAA"] = 100 };

        var empty = ClassifyOne("", db, t);
        var shortRead = ClassifyOne("AAA", db, t); // shorter than k=4

        Assert.Multiple(() =>
        {
            Assert.That(empty.TaxonId, Is.EqualTo(TaxonomyTree.RootId));
            Assert.That(empty.TotalKmers, Is.EqualTo(0));
            Assert.That(shortRead.TaxonId, Is.EqualTo(TaxonomyTree.RootId));
            Assert.That(shortRead.TotalKmers, Is.EqualTo(0));
        });
    }

    [Test]
    [Description("Ambiguous k-mers are excluded from Q (Kraken: only non-ambiguous k-mers are queried)")]
    public void ClassifyReads_AmbiguousKmers_ExcludedFromQ()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int> { ["AAAA"] = 100 };
        // "NNNNNNN": every window contains N → Q = 0 → unclassified.
        var r = ClassifyOne("NNNNNNN", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TotalKmers, Is.EqualTo(0), "no non-ambiguous k-mers queried");
            Assert.That(r.TaxonId, Is.EqualTo(TaxonomyTree.RootId));
        });
    }

    [Test]
    [Description("Canonical lookup: a read window's reverse complement matches a self-canonical DB key")]
    public void ClassifyReads_CanonicalLookup_MatchesReverseComplement()
    {
        var t = BuildTaxonomy();
        // DB key AACC (self-canonical; its reverse complement is GGTT) → E.coli(100).
        // Read "AGGTT" windows: AGGT (canon ACCT, not in DB), GGTT (canon AACC → 100).
        // The read contains no literal "AACC" — the match is via canonicalization of GGTT. Q=2.
        var db = new Dictionary<string, int> { ["AACC"] = 100 };
        var r = ClassifyOne("AGGTT", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(100), "RC window GGTT canonicalizes to DB key AACC");
            Assert.That(r.TotalKmers, Is.EqualTo(2));
            Assert.That(r.MatchedKmers, Is.EqualTo(1));
        });
    }

    [Test]
    [Description("Output count equals input read count, in order")]
    public void ClassifyReads_OutputCountAndOrder_Preserved()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int> { ["AAAA"] = 100 };
        var reads = new[]
        {
            ("read1", "AAAACAA"),
            ("read2", ""),
            ("read3", "GGGGGGGG"),
        };

        var results = MetagenomicsAnalyzer.ClassifyReads(reads, db, t, k: 4).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(3));
            Assert.That(results.Select(r => r.ReadId), Is.EqualTo(new[] { "read1", "read2", "read3" }));
        });
    }

    #endregion

    #region Invariants

    [Test]
    [Description("Invariant: confidence ∈ [0,1] for every read; MatchedKmers ≤ TotalKmers")]
    public void ClassifyReads_Invariants_Hold()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int>
        {
            ["AAAA"] = 100, ["AAAC"] = 101, ["AACA"] = 200, ["ACAA"] = 20,
        };
        var reads = new[]
        {
            ("a", "AAAACAA"),
            ("b", "NNNNNNN"),
            ("c", ""),
            ("d", "GGGGGGGG"),
        };

        var results = MetagenomicsAnalyzer.ClassifyReads(reads, db, t, k: 4).ToList();

        foreach (var r in results)
        {
            Assert.That(r.Confidence, Is.InRange(0.0, 1.0), $"confidence for {r.ReadId}");
            Assert.That(r.MatchedKmers, Is.LessThanOrEqualTo(r.TotalKmers), $"C ≤ Q for {r.ReadId}");
        }
    }

    [Test]
    [Description("Invariant: unclassified reads have MatchedKmers = 0 and taxon = root")]
    public void ClassifyReads_Unclassified_ZeroMatched()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int> { ["AAAA"] = 100 };
        var r = ClassifyOne("GGGGGGGG", db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(TaxonomyTree.RootId));
            Assert.That(r.MatchedKmers, Is.EqualTo(0));
        });
    }

    [Test]
    [Description("Validation: null/invalid arguments are rejected")]
    public void ClassifyReads_InvalidArguments_Throw()
    {
        var t = BuildTaxonomy();
        var db = new Dictionary<string, int>();
        var reads = new[] { ("r", "AAAACAA") };

        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentNullException>(() =>
                MetagenomicsAnalyzer.ClassifyReads(null!, db, t, 4).ToList());
            Assert.Throws<System.ArgumentNullException>(() =>
                MetagenomicsAnalyzer.ClassifyReads(reads, null!, t, 4).ToList());
            Assert.Throws<System.ArgumentNullException>(() =>
                MetagenomicsAnalyzer.ClassifyReads(reads, db, null!, 4).ToList());
            Assert.Throws<System.ArgumentOutOfRangeException>(() =>
                MetagenomicsAnalyzer.ClassifyReads(reads, db, t, 0).ToList());
        });
    }

    [Test]
    [Description("TaxonomyTree construction rejects malformed trees")]
    public void TaxonomyTree_Construction_ValidatesShape()
    {
        Assert.Multiple(() =>
        {
            // No root.
            Assert.Throws<System.ArgumentException>(() => new TaxonomyTree(new[]
            {
                new TaxonNode(2, "a", "x", 1), // parent 1 missing & not self-parented
            }));
            // Two roots.
            Assert.Throws<System.ArgumentException>(() => new TaxonomyTree(new[]
            {
                new TaxonNode(1, "r1", "root", 1),
                new TaxonNode(2, "r2", "root", 2),
            }));
            // Duplicate id.
            Assert.Throws<System.ArgumentException>(() => new TaxonomyTree(new[]
            {
                new TaxonNode(1, "r", "root", 1),
                new TaxonNode(1, "dup", "x", 1),
            }));
        });
    }

    [Test]
    [Description("TaxonomyTree rejects a parent cycle that does not reach the root (rooted tree is acyclic)")]
    public void TaxonomyTree_Construction_RejectsParentCycle()
    {
        // Regression: 2→3→2 has one self-parented root and all parents present, so it used to be
        // accepted; IsAncestorOf / GetPathToRoot / Lca on 2 or 3 then never terminated (Kraken's
        // krakenutil.cpp lca/resolve_tree likewise assume every parent chain reaches the root).
        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentException>(() => new TaxonomyTree(new[]
            {
                new TaxonNode(1, "r", "root", 1),
                new TaxonNode(2, "a", "x", 3),
                new TaxonNode(3, "b", "x", 2),
            }), "2-cycle");
            Assert.Throws<System.ArgumentException>(() => new TaxonomyTree(new[]
            {
                new TaxonNode(1, "r", "root", 1),
                new TaxonNode(2, "ok", "x", 1),
                new TaxonNode(7, "c1", "x", 8),
                new TaxonNode(8, "c2", "x", 9),
                new TaxonNode(9, "c3", "x", 7),
                new TaxonNode(10, "tail", "x", 9), // hangs off the cycle
            }), "3-cycle with a tail");
            // A deep but acyclic chain is still accepted.
            var chain = new List<TaxonNode> { new(1, "r", "root", 1) };
            for (int i = 2; i <= 500; i++) chain.Add(new TaxonNode(i, "n" + i, "x", i - 1));
            var deep = new TaxonomyTree(chain);
            Assert.That(deep.GetDepth(500), Is.EqualTo(499));
            Assert.That(deep.Lca(500, 250), Is.EqualTo(250));
        });
    }

    [Test]
    [Description("Kraken 2 manual worked example '562:13 561:4 A:31 0:1 562:3' → label 562, C/Q = 16/21")]
    public void ClassifyReads_Kraken2ManualConfidenceExample()
    {
        // Kraken 2 MANUAL.markdown, "Confidence Scoring" (561 = genus parent of species 562):
        // "a label of #562 ... would have a score of C/Q = (13+3)/(13+4+1+3) = 16/21".
        // Mapped onto the hand taxonomy: 562 → E.coli(100), 561 → Escherichia(20); k = 4.
        // Read = 20 ACGT bases (17 windows: 13→100, 4→20), N×28 (31 ambiguous windows),
        // 7 ACGT bases (4 windows: 1 miss "CCAG", 3→100). All 21 canonical 4-mers are distinct.
        // Independent check (Python literal port of Kraken 1 krakenutil.cpp resolve_tree):
        // call = 100, max RTL score = 16 + 4 = 20, C = 16, Q = 21.
        var t = BuildTaxonomy();
        const string read = "TCAGCACGAAACTTGTTGGC" + "NNNNNNNNNNNNNNNNNNNNNNNNNNNN" + "CCAGTGT";
        var db = new Dictionary<string, int>();
        for (int i = 0; i < 13; i++) db[Canon(read.Substring(i, 4))] = 100;
        for (int i = 13; i < 17; i++) db[Canon(read.Substring(i, 4))] = 20;
        for (int i = 49; i < 52; i++) db[Canon(read.Substring(i, 4))] = 100;
        Assert.That(db, Has.Count.EqualTo(20), "precondition: distinct canonical k-mers");

        var r = ClassifyOne(read, db, t);

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(100), "label #562 (species)");
            Assert.That(r.RtlScore, Is.EqualTo(20), "RTL(562) = 16 + 4");
            Assert.That(r.MatchedKmers, Is.EqualTo(16), "C = 13 + 3");
            Assert.That(r.TotalKmers, Is.EqualTo(21), "Q = 13 + 4 + 1 + 3 (31 ambiguous excluded)");
            Assert.That(r.Confidence, Is.EqualTo(16.0 / 21.0).Within(1e-12));
        });

        static string Canon(string kmer)
        {
            string rc = DnaSequence.GetReverseComplementString(kmer);
            return string.CompareOrdinal(kmer, rc) <= 0 ? kmer : rc;
        }
    }

    [Test]
    [Description("NCBI 'superkingdom'/'domain' fill Kingdom (kraken2 reports.cc rank code D); D-level wins over 'kingdom'")]
    public void ClassifyReads_SuperkingdomAndDomainRanks_FillKingdom()
    {
        // kraken2 src/reports.cc maps both "superkingdom" and "domain" to report code "D"
        // and "kingdom" to "K". Lineage Kingdom slot = D-level taxon; K only when no D exists.
        var bacteria = new TaxonomyTree(new[]
        {
            new TaxonNode(1, "root", "no rank", 1),
            new TaxonNode(2, "Bacteria", "superkingdom", 1),
            new TaxonNode(3, "Pseudomonadota", "phylum", 2),
            new TaxonNode(4, "Escherichia", "genus", 3),
            new TaxonNode(5, "Escherichia coli", "species", 4),
        });
        var euk = new TaxonomyTree(new[]
        {
            new TaxonNode(1, "root", "no rank", 1),
            new TaxonNode(2, "Eukaryota", "domain", 1),
            new TaxonNode(3, "Fungi", "kingdom", 2),
            new TaxonNode(4, "Saccharomyces cerevisiae", "species", 3),
        });
        var kOnly = new TaxonomyTree(new[]
        {
            new TaxonNode(1, "root", "no rank", 1),
            new TaxonNode(3, "Fungi", "kingdom", 1),
            new TaxonNode(4, "Saccharomyces cerevisiae", "species", 3),
        });
        const string read = "ACGTAC";
        var db5 = MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (5, read) }, bacteria, 4);
        var db4 = MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (4, read) }, euk, 4);
        var db4k = MetagenomicsAnalyzer.BuildKmerDatabase(new[] { (4, read) }, kOnly, 4);

        var rb = ClassifyOne(read, db5, bacteria);
        var re = ClassifyOne(read, db4, euk);
        var rk = ClassifyOne(read, db4k, kOnly);

        Assert.Multiple(() =>
        {
            Assert.That(rb.Kingdom, Is.EqualTo("Bacteria"), "superkingdom → Kingdom");
            Assert.That(rb.Phylum, Is.EqualTo("Pseudomonadota"));
            Assert.That(re.Kingdom, Is.EqualTo("Eukaryota"), "domain (D) wins over kingdom (K)");
            Assert.That(rk.Kingdom, Is.EqualTo("Fungi"), "kingdom used when no D-level node");
        });
        var profile = MetagenomicsAnalyzer.GenerateTaxonomicProfile(new[] { rb });
        Assert.That(profile.ClassifiedReads, Is.EqualTo(1), "superkingdom-ranked read counts as classified");
    }

    #endregion

    #region A1-16: confidence threshold and paired reads

    // Kraken 2 manual "Confidence Scoring": '562:13 561:4 A:31 0:1 562:3' (562 -> 100, 561 -> 20; 1 = root).
    // "If a user specified a --confidence threshold over 16/21, the classifier would adjust the original label
    // from #562 to #561; if the threshold was greater than 20/21, the sequence would become unclassified."
    // The root holds no extra k-mers here. Same results from kraken2 v2.1.3 ResolveTree and kraken-filter
    // (tools/review/oracles/B17/confidence_oracle.py).
    [TestCase(0.0, 100, 16)]
    [TestCase(0.76, 100, 16)]  // ceil(0.76·21) = 16
    [TestCase(0.77, 20, 20)]   // ceil = 17 > 16
    [TestCase(0.95, 20, 20)]   // ceil = 20
    [TestCase(0.96, 1, 0)]     // ceil = 21 > 20: unclassified
    [TestCase(1.0, 1, 0)]
    public void ClassifyReads_ConfidenceThreshold_MovesLabelUpTheTree(double threshold, int taxon, int matched)
    {
        var (read, db) = ManualConfidenceRead();

        var r = MetagenomicsAnalyzer.ClassifyReads(new[] { ("r", read) }, db, BuildTaxonomy(), 4, threshold).Single();

        Assert.Multiple(() =>
        {
            Assert.That(r.TaxonId, Is.EqualTo(taxon));
            Assert.That(r.MatchedKmers, Is.EqualTo(matched));
            Assert.That(r.TotalKmers, Is.EqualTo(21));
            Assert.That(r.Confidence, Is.EqualTo(matched / 21.0).Within(1e-12));
            Assert.That(r.RtlScore, Is.EqualTo(matched == 0 ? 0 : 20));
        });
    }

    [TestCase(-0.01)]
    [TestCase(1.01)]
    [TestCase(double.NaN)]
    public void ClassifyReads_ConfidenceThresholdOutsideUnitInterval_Throws(double threshold) =>
        Assert.Throws<System.ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.ClassifyReads(
            new[] { ("r", "ACGT") }, new Dictionary<string, int>(), BuildTaxonomy(), 4, threshold));

    [Test]
    public void ClassifyReadPairs_PoolsMates_WithoutJunctionKmers()
    {
        var tree = BuildTaxonomy();
        // AAAA, AAAC -> E.coli; CCAG -> Escherichia. "ACCC" would only arise by joining the mates end to end.
        var db = new Dictionary<string, int> { ["AAAA"] = 100, ["AAAC"] = 100, ["CCAG"] = 20, ["ACCA"] = 101 };

        var r = MetagenomicsAnalyzer.ClassifyReadPairs(new[] { ("p", "AAAAC", "CAG") }, db, tree, 4).Single();
        var joined = MetagenomicsAnalyzer.ClassifyReads(new[] { ("p", "AAAACCAG") }, db, tree, 4).Single();
        var both = MetagenomicsAnalyzer.ClassifyReadPairs(new[] { ("p", "AAAAC", "CCAG") }, db, tree, 4).Single();

        Assert.Multiple(() =>
        {
            Assert.That(r.TotalKmers, Is.EqualTo(2), "mate 2 is shorter than k; no k-mer spans the junction");
            Assert.That(r.TaxonId, Is.EqualTo(100));
            Assert.That(joined.TotalKmers, Is.EqualTo(5));
            Assert.That(both.TotalKmers, Is.EqualTo(3), "2 + 1");
            Assert.That(both.MatchedKmers, Is.EqualTo(2), "C: the two E. coli k-mers of mate 1");
            Assert.That(both.RtlScore, Is.EqualTo(3), "root -> genus (1) -> species (2)");
        });
    }

    private static (string Read, Dictionary<string, int> Database) ManualConfidenceRead()
    {
        const string read = "TCAGCACGAAACTTGTTGGC" + "NNNNNNNNNNNNNNNNNNNNNNNNNNNN" + "CCAGTGT";
        var db = new Dictionary<string, int>();
        foreach (var (start, count, taxon) in new[] { (0, 13, 100), (13, 4, 20), (49, 3, 100) })
            for (int i = start; i < start + count; i++)
            {
                string kmer = read.Substring(i, 4);
                string rc = DnaSequence.GetReverseComplementString(kmer);
                db[string.CompareOrdinal(kmer, rc) <= 0 ? kmer : rc] = taxon;
            }
        return (read, db);
    }

    #endregion
}
