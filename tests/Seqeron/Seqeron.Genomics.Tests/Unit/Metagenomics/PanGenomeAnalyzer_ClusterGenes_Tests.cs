// PANGEN-CLUSTER-001 — Gene Clustering (homolog grouping by global sequence identity)
// Evidence: docs/Evidence/PANGEN-CLUSTER-001-Evidence.md
// TestSpec: tests/TestSpecs/PANGEN-CLUSTER-001.md
// Source: Li W, Godzik A (2006) Bioinformatics 22(13):1658 (CD-HIT); CD-HIT User's Guide / Algorithm wiki;
//         Page AJ et al. (2015) Bioinformatics 31(22):3691 (Roary).

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

[TestFixture]
public class PanGenomeAnalyzer_ClusterGenes_Tests
{
    private static Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> Genomes(
        params (string Genome, (string GeneId, string Sequence)[] Genes)[] entries)
    {
        var dict = new Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>();
        foreach (var (genome, genes) in entries)
            dict[genome] = genes.ToList();
        return dict;
    }

    // Evidence worked-value sequences (CD-HIT global identity = identical positions / shorter length).
    private const string S = "ATGCATGC";          // 8 bp
    private const string S1Sub = "ATGCATGG";       // 7/8 = 0.875 vs S
    private const string SLong = "ATGCATGCAAAA";   // 12 bp; vs S -> 8/8 over shorter(8) = 1.0
    private const string Diff = "CGTACGTA";        // 0/8 vs S

    #region ClusterGenes — identity-based grouping (CD-HIT global identity)

    // M1 — Identical sequence in 3 genomes -> one cluster spanning all 3 genomes; AverageIdentity 1.0.
    [Test]
    public void ClusterGenes_IdenticalSequences_SingleClusterAllGenomes()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S) }),
            ("g2", new[] { ("b", S) }),
            ("g3", new[] { ("c", S) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1),
                "Three identical sequences (identity 1.0) collapse into one cluster (CD-HIT greedy join).");
            Assert.That(clusters[0].GenomeCount, Is.EqualTo(3),
                "All 3 genomes contribute a member -> GenomeCount 3 (INV-05).");
            Assert.That(clusters[0].AverageIdentity, Is.EqualTo(1.0).Within(1e-10),
                "Identical members -> mean pairwise global identity 1.0 (CD-HIT -G 1).");
        });
    }

    // M2 — Three fully distinct sequences -> three singleton clusters.
    [Test]
    public void ClusterGenes_DisjointSequences_SeparateClusters()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S), ("b", Diff), ("c", "GGGGGGGG") }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();

        Assert.That(clusters, Has.Count.EqualTo(3),
            "Pairwise identity 0.0 between all three distinct sequences -> 3 singleton clusters (CD-HIT).");
    }

    // M3 — Substitution identity 0.875 < threshold 0.9 -> two clusters.
    [Test]
    public void ClusterGenes_SubstitutionBelowThreshold_SeparateClusters()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S) }),
            ("g2", new[] { ("b", S1Sub) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();

        Assert.That(clusters, Has.Count.EqualTo(2),
            "Identity 7/8=0.875 is below the 0.9 cutoff -> the two genes do not cluster (CD-HIT -c).");
    }

    // M4 — Substitution identity exactly at threshold (0.875 vs threshold 0.875) -> inclusive '>=' groups them.
    [Test]
    public void ClusterGenes_SubstitutionAtThreshold_SingleCluster()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S) }),
            ("g2", new[] { ("b", S1Sub) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.875).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1),
                "Identity 0.875 meets the inclusive 0.875 cutoff -> single cluster (CD-HIT '>=' rule).");
            Assert.That(clusters[0].GenomeCount, Is.EqualTo(2),
                "Both genomes contribute -> GenomeCount 2.");
        });
    }

    // M5 — Length difference, full identity over the shorter length; representative is the longest member.
    [Test]
    public void ClusterGenes_LengthDifferenceFullIdentity_GroupsAndPicksLongestRepresentative()
    {
        // SLong (12) and S (8) share an 8/8 identical prefix -> identity over shorter(8) = 1.0.
        var genomes = Genomes(
            ("g1", new[] { ("short", S) }),
            ("g2", new[] { ("long", SLong) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 1.0).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1),
                "Global identity over the shorter length is 1.0 -> one cluster even at threshold 1.0 (CD-HIT shorter-length denominator).");
            Assert.That(clusters[0].ConsensusSequence, Is.EqualTo(SLong),
                "CD-HIT sorts long->short; the longest member (SLong) is the representative/consensus (INV-05).");
            Assert.That(clusters[0].GeneIds[0], Is.EqualTo("long"),
                "The representative (longest) member is listed first.");
        });
    }

    // M6 — Greedy hand-derived dataset (Evidence): R,Q1,Q2,Q3 at threshold 0.8 -> exactly 2 clusters.
    [Test]
    public void ClusterGenes_GreedyHandDerivedDataset_TwoClusters()
    {
        // Flatten order R,Q1,Q2,Q3. Long->short puts Q2(12) first as representative.
        // Q2 rep; R(10/10=1.0) joins; Q1(9/10=0.9>=0.8) joins; Q3(0/10=0.0) -> new cluster.
        var genomes = Genomes(
            ("g1", new[]
            {
                ("R", "AAAAAAAAAA"),    // 10
                ("Q1", "AAAAAAAAAT"),   // 10, 9/10=0.9 vs R/Q2
                ("Q2", "AAAAAAAAAAAA"), // 12 -> representative
                ("Q3", "CCCCCCCCCC"),   // 10, 0.0
            }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.8).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(2),
                "Greedy long->short: {Q2,R,Q1} group (>=0.8 to Q2) and {Q3} alone -> 2 clusters (CD-HIT Algorithm wiki).");
            var big = clusters.OrderByDescending(c => c.GeneIds.Count).First();
            Assert.That(big.GeneIds, Has.Count.EqualTo(3),
                "The Q2 cluster contains Q2, R and Q1.");
            Assert.That(big.ConsensusSequence, Is.EqualTo("AAAAAAAAAAAA"),
                "Q2 (longest, 12 bp) is the representative.");
        });
    }

    // M7 — Lowering the threshold merges near-identical sequences that a higher threshold separates.
    [Test]
    public void ClusterGenes_LoweredThreshold_MergesNearIdentical()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S) }),       // ATGCATGC
            ("g2", new[] { ("b", S1Sub) }));  // ATGCATGG, identity 0.875

        var at09 = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).Count();
        var at07 = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.7).Count();

        Assert.Multiple(() =>
        {
            Assert.That(at09, Is.EqualTo(2),
                "0.875 < 0.9 -> two clusters at threshold 0.9.");
            Assert.That(at07, Is.EqualTo(1),
                "0.875 >= 0.7 -> one merged cluster at threshold 0.7 (CD-HIT -c controls granularity).");
        });
    }

    // M8 — AverageIdentity of a 2-member cluster equals the global identity 0.875 (Evidence worked value).
    [Test]
    public void ClusterGenes_TwoMembers_AverageIdentityMatchesGlobalIdentity()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S) }),       // ATGCATGC
            ("g2", new[] { ("b", S1Sub) }));  // ATGCATGG -> 7/8 = 0.875

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.8).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1), "Both members cluster at threshold 0.8.");
            Assert.That(clusters[0].AverageIdentity, Is.EqualTo(0.875).Within(1e-10),
                "Single pair -> AverageIdentity = global identity = 7/8 = 0.875 (CD-HIT -G 1).");
        });
    }

    // M8b — AverageIdentity of a 3-member cluster is the MEAN of all 3 pairwise global
    // identities (not a single pair). Members Q2(AAAAAAAAAAAA,12), R(AAAAAAAAAA,10),
    // Q1(AAAAAAAAAT,10): id(Q2,R)=10/10=1.0, id(Q2,Q1)=9/10=0.9, id(R,Q1)=9/10=0.9
    // -> mean = (1.0+0.9+0.9)/3 = 2.8/3 = 0.9333... (CD-HIT -G 1 global identity, mean over
    // all C(3,2) pairs). Exercises the multi-pair averaging path (sum/pairs) with an exact
    // hand-computed value, not just the 2-member single-pair shortcut (M8).
    [Test]
    public void ClusterGenes_ThreeMembers_AverageIdentityIsMeanOfAllPairs()
    {
        var genomes = Genomes(
            ("g1", new[] { ("R", "AAAAAAAAAA") }),     // 10
            ("g2", new[] { ("Q1", "AAAAAAAAAT") }),    // 10, 9/10 = 0.9
            ("g3", new[] { ("Q2", "AAAAAAAAAAAA") })); // 12 -> representative

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.8).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1),
                "All three group at threshold 0.8 (>= 0.9 to the Q2 representative).");
            Assert.That(clusters[0].GeneIds, Has.Count.EqualTo(3), "Cluster holds R, Q1 and Q2.");
            Assert.That(clusters[0].AverageIdentity, Is.EqualTo(2.8 / 3.0).Within(1e-10),
                "Mean of the 3 pairwise global identities (1.0+0.9+0.9)/3 = 0.9333... (CD-HIT -G 1).");
        });
    }

    // M9 — Partition invariant: every input gene appears in exactly one cluster (INV-01/INV-02).
    [Test]
    public void ClusterGenes_MixedInput_ClustersPartitionAllGenes()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S), ("b", Diff) }),
            ("g2", new[] { ("c", S), ("d", "GGGGGGGG") }),
            ("g3", new[] { ("e", S1Sub) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();

        var totalMembers = clusters.Sum(c => c.GeneIds.Count);
        var distinctMembers = clusters.SelectMany(c => c.GeneIds).Distinct().Count();

        Assert.Multiple(() =>
        {
            Assert.That(totalMembers, Is.EqualTo(5),
                "INV-02: cluster sizes sum to the 5 input genes.");
            Assert.That(distinctMembers, Is.EqualTo(5),
                "INV-01: each gene appears in exactly one cluster (no gene duplicated or dropped).");
        });
    }

    #endregion

    #region Edge cases — empty / null / no-genes / singleton

    // S1 — Empty genomes -> no clusters.
    [Test]
    public void ClusterGenes_EmptyGenomes_ReturnsEmpty()
    {
        var clusters = PanGenomeAnalyzer.ClusterGenes(
            new Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>()).ToList();

        Assert.That(clusters, Is.Empty, "No genomes -> no gene clusters.");
    }

    // S2 — Null genomes -> empty (no throw), matching the sibling ConstructPanGenome contract.
    [Test]
    public void ClusterGenes_NullGenomes_ReturnsEmpty()
    {
        var clusters = PanGenomeAnalyzer.ClusterGenes(null!).ToList();

        Assert.That(clusters, Is.Empty, "Null input -> empty enumeration (no exception), per documented contract.");
    }

    // S3 — Genome present but with an empty gene list -> no clusters.
    [Test]
    public void ClusterGenes_GenomeWithNoGenes_ReturnsEmpty()
    {
        var genomes = Genomes(("g1", System.Array.Empty<(string, string)>()));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes).ToList();

        Assert.That(clusters, Is.Empty, "A genome with no genes contributes nothing to cluster.");
    }

    // S4 — Single gene -> one singleton cluster with AverageIdentity 1.0 (INV-06).
    [Test]
    public void ClusterGenes_SingleGene_SingletonAverageIdentityOne()
    {
        var genomes = Genomes(("g1", new[] { ("a", S) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1), "One gene -> one singleton cluster.");
            Assert.That(clusters[0].GenomeCount, Is.EqualTo(1), "Singleton spans one genome.");
            Assert.That(clusters[0].AverageIdentity, Is.EqualTo(1.0).Within(1e-10),
                "INV-06: a singleton cluster has AverageIdentity 1.0 (self-identity).");
        });
    }

    // S5 — CreatePresenceAbsenceMatrix delegate: one row per genome with correct present-gene counts.
    [Test]
    public void CreatePresenceAbsenceMatrix_FromClusters_RowPerGenome()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S), ("b", Diff) }),
            ("g2", new[] { ("c", S) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();
        var matrix = PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(genomes, clusters)
            .ToDictionary(r => r.GenomeId);

        Assert.Multiple(() =>
        {
            Assert.That(matrix, Has.Count.EqualTo(2), "One presence/absence row per genome.");
            // S clusters g1.a + g2.c (identity 1.0); Diff is g1-only.
            Assert.That(matrix["g1"].PresentGenes, Is.EqualTo(2),
                "g1 carries both clusters (the shared S cluster and the Diff cluster).");
            Assert.That(matrix["g2"].PresentGenes, Is.EqualTo(1),
                "g2 carries only the shared S cluster.");
        });
    }

    // S6 — Empty-sequence identity branches: two empty sequences are identical (1.0) and
    // cluster together; an empty and a non-empty sequence are disjoint (0.0).
    [Test]
    public void ClusterGenes_EmptyAndNonEmptySequences_IdentityBranchesHonoured()
    {
        var genomes = Genomes(
            ("g1", new[] { ("empty1", ""), ("real", S) }),
            ("g2", new[] { ("empty2", "") }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 1.0).ToList();

        Assert.Multiple(() =>
        {
            // empty1 + empty2 (identity 1.0) cluster; S stands alone (0.0 vs empty).
            Assert.That(clusters, Has.Count.EqualTo(2),
                "Two empty sequences cluster (identity 1.0); the non-empty sequence is separate (0.0).");
            var emptyCluster = clusters.First(c => c.ConsensusSequence.Length == 0);
            Assert.That(emptyCluster.GenomeCount, Is.EqualTo(2),
                "Both empty-sequence genes (across 2 genomes) form one cluster (identity 1.0).");
        });
    }

    #endregion

    #region Determinism and property-based (O(g^2 . s) algorithm)

    // C1 — Determinism: identical input yields identical clustering across calls.
    [Test]
    public void ClusterGenes_CalledTwice_ProducesIdenticalClustering()
    {
        var genomes = Genomes(
            ("g1", new[] { ("a", S), ("b", Diff) }),
            ("g2", new[] { ("c", S), ("d", S1Sub) }));

        var c1 = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();
        var c2 = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(c2, Has.Count.EqualTo(c1.Count), "Cluster count is deterministic.");
            for (int i = 0; i < c1.Count; i++)
                Assert.That(c2[i].GeneIds, Is.EqualTo(c1[i].GeneIds),
                    $"Cluster {i} membership is deterministic (stable long->short order).");
        });
    }

    // C2 — Property (INV-03): all AverageIdentity values lie in [0,1] across structured inputs.
    [Test]
    public void ClusterGenes_VariedPairs_AverageIdentityInUnitInterval()
    {
        string[] pool = { S, S1Sub, SLong, Diff, "GGGGGGGG", "TTTTTTTT" };

        Assert.Multiple(() =>
        {
            for (double t = 0.5; t <= 1.0 + 1e-9; t += 0.1)
            {
                var genomes = new Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>();
                for (int g = 0; g < pool.Length; g++)
                    genomes[$"g{g}"] = new[] { ($"x{g}", pool[g]) };

                foreach (var cluster in PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: t))
                    Assert.That(cluster.AverageIdentity, Is.InRange(0.0, 1.0),
                        $"INV-03: AverageIdentity must lie in [0,1] (threshold={t:F1}).");
            }
        });
    }

    #endregion

    #region CD-HIT band alignment, precision and word filter (B18 review, F3-F5)

    // Values below come from CD-HIT 4.8.x itself (weizhongli/cdhit master, built locally):
    // cd-hit-est / cd-hit .clstr output and its own diag_test_aapn(_est) + local_band_align
    // called on the pair (iden_no, query length).

    // 60-nt gene and the same gene with one internal deletion (position 30).
    private const string IndelGene = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG";
    private const string IndelGeneDel = "GCTAAAGACAATTACATAACATACACGTCACACGAAACTTGTTGGCCCAGTGTGAATCG";

    // F3 — an internal indel: cd-hit-est -c 0.9 -r 0 clusters the 59-nt copy at "+/100.00%"
    // (59 identities / 59). The former ungapped comparison gave 38/59 = 0.644 and split them.
    [Test]
    public void ClusterGenes_InternalDeletion_GappedIdentityGroupsAsCdHitEst()
    {
        var genomes = Genomes(
            ("g1", new[] { ("g", IndelGene) }),
            ("g2", new[] { ("d", IndelGeneDel) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(clusters, Has.Count.EqualTo(1), "cd-hit-est puts both genes in Cluster 0.");
            Assert.That(clusters[0].GeneIds, Is.EqualTo(new[] { "g", "d" }), "the 60-nt gene is the representative.");
            Assert.That(clusters[0].AverageIdentity, Is.EqualTo(1.0).Within(1e-12), "59/59 identities (cd-hit-est 100.00%).");
        });
    }

    // F3 — protein path (cd-hit, BLOSUM62, gap -11/-1): a 60-aa protein and the copy lacking
    // residues 26-27; cd-hit -c 0.9 -n 5 reports the 58-aa copy "at 100.00%" (58/58).
    [Test]
    public void ClusterGenes_ProteinInternalDeletion_GroupsAsCdHit()
    {
        const string p = "PWPPTYEQTSVQDPICNWRVMPVQVATNRREGVAPLPYETGISANPHFWNHLGTIANYDM";
        const string q = "PWPPTYEQTSVQDPICNWRVMPVQVNRREGVAPLPYETGISANPHFWNHLGTIANYDM";
        var genomes = Genomes(("g1", new[] { ("p", p) }), ("g2", new[] { ("q", q) }));

        var auto = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).ToList();
        var explicitProtein = PanGenomeAnalyzer.ClusterGenes(
            genomes, 0.9, PanGenomeAnalyzer.GeneSequenceType.Protein).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(auto, Has.Count.EqualTo(1), "cd-hit: one cluster (Auto detects a protein alphabet).");
            Assert.That(auto[0].AverageIdentity, Is.EqualTo(1.0).Within(1e-12), "58/58 identities.");
            Assert.That(explicitProtein.Select(c => c.GeneIds), Is.EqualTo(auto.Select(c => c.GeneIds)));
        });
    }

    // F4 — CD-HIT compares a single-precision identity with the cutoff: 90/100 = 0.9f
    // (0.899999976) is below -c 0.9. cd-hit-est -n 10 -r 0: two clusters at -c 0.9, one at
    // -c 0.89 ("+/90.00%").
    [Test]
    public void ClusterGenes_IdentityExactlyAtCutoff_SinglePrecisionAsCdHit()
    {
        const string s = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCA";
        const string t = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGATGGTGGTTCATAGTAAGTATCCCACAGGGTCGGATCCGGCTGAGGTCA";
        var genomes = Genomes(("g1", new[] { ("s", s) }), ("g2", new[] { ("t", t) }));

        var at090 = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).ToList();
        var at089 = PanGenomeAnalyzer.ClusterGenes(genomes, 0.89).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(at090, Has.Count.EqualTo(2), "cd-hit-est -c 0.9: s and t are separate clusters.");
            Assert.That(at089, Has.Count.EqualTo(1), "cd-hit-est -c 0.89: t joins s.");
            Assert.That(at089[0].AverageIdentity, Is.EqualTo(0.9).Within(1e-12), "90/100 identities.");
        });
    }

    // F4 — CD-HIT reads letters only, upper-cased (Sequence::Read: isalpha + toupper), so
    // case and non-letters do not change identity.
    [Test]
    public void ClusterGenes_LowerCaseAndNonLetters_ReadAsCdHit()
    {
        var genomes = Genomes(
            ("g1", new[] { ("upper", IndelGene) }),
            ("g2", new[] { ("lower", IndelGene.ToLowerInvariant().Insert(20, " \n").Insert(40, "*")) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, 1.0).ToList();

        Assert.That(clusters, Has.Count.EqualTo(1), "same residues after CD-HIT's reading -> identity 1.0.");
    }

    // F5 — word-filter emulation. cd-hit-est -c 0.9 -n 10 -r 0 on s1 (41 nt), s2 (42), s3 (41)
    // gives Cluster 0 = s2*, s3 "+/97.56%" (40/41) and Cluster 1 = s1: s1 vs s2 aligns at 37/41
    // = 0.902 but has 23 4-mer hits in the band < required_aas 24, so CD-HIT never aligns it.
    private const string WfS1 = "CTGCCGTTAGTTACGGGGAATAGAAACGGAACTAGGAGGTA";
    private const string WfS2 = "CTGCCGTTGGTAAACGGGGAATATAAACGGACTAGGGAGGTA";
    private const string WfS3 = "CTGCCGTTGGTAAACGGGGAATATAAACGGACTAGGAGGTC";

    [Test]
    public void ClusterGenes_EmulatedWordFilter_ReproducesCdHitEstClusters()
    {
        var genomes = Genomes(("g1", new[] { ("s1", WfS1), ("s2", WfS2), ("s3", WfS3) }));

        var emulated = PanGenomeAnalyzer.ClusterGenes(
            genomes, 0.9, PanGenomeAnalyzer.GeneSequenceType.Nucleotide, emulateCdHitWordFilter: true).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(emulated.Select(c => c.GeneIds), Is.EqualTo(new[] { new[] { "s2", "s3" }, new[] { "s1" } }),
                "cd-hit-est .clstr: {s2*, s3}, {s1*}.");
            Assert.That(emulated[0].AverageIdentity, Is.EqualTo(40.0 / 41.0).Within(1e-12), "s3 at 97.56% = 40/41.");
        });
    }

    // F5 — without the word filter every representative is aligned, so s1 (37/41 >= 0.9) joins s2.
    [Test]
    public void ClusterGenes_DefaultWithoutWordFilter_AlignsEveryRepresentative()
    {
        var genomes = Genomes(("g1", new[] { ("s1", WfS1), ("s2", WfS2), ("s3", WfS3) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).ToList();

        Assert.That(clusters.Select(c => c.GeneIds), Is.EqualTo(new[] { new[] { "s2", "s1", "s3" } }),
            "s1 (41 nt, input before s3) and s3 both pass CD-HIT's alignment test against s2.");
    }

    #endregion

    #region Both strands (cd-hit-est -r)

    // Oracle: cd-hit-est 4.8.1, -c 0.9 -n 10 -d 0, with -r 1 (its default) and -r 0.
    private const string StrandQ = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTG";
    // rc(Q with 7 substitutions) + 1 nt (101 nt).
    private const string StrandA = "CAAGTAAAGGCGTATGCATCACACTTACTTAACCCTTAAGCGATTCACACTGGGCCAACAAGTTTCGTGCTGACGTGTATGTTTGCGTTGTGTCTTTAGCG";
    // Q with 7 other substitutions (100 nt).
    private const string StrandB = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGGAACCTTGTTAAGTAAGTGTGATGCATACGCCTTTACTTG";

    private static string Rc(string sequence) => DnaSequence.GetReverseComplementString(sequence);

    // A reverse-complemented copy: -r 1 "1 100nt, >r... at -/100.00%"; -r 0 two clusters.
    [Test]
    public void ClusterGenes_ReverseComplementCopy_JoinsOnMinusStrandAsCdHitEst()
    {
        var genomes = Genomes(("g1", new[] { ("g", StrandQ) }), ("g2", new[] { ("r", Rc(StrandQ)) }));

        var both = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).ToList();
        var plusOnly = PanGenomeAnalyzer.ClusterGenes(
            genomes, 0.9, PanGenomeAnalyzer.GeneSequenceType.Auto,
            emulateCdHitWordFilter: false, compareBothStrands: false).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(both.Select(c => c.GeneIds), Is.EqualTo(new[] { new[] { "g", "r" } }));
            Assert.That(both[0].GeneStrands, Is.EqualTo(new[] { '+', '-' }));
            Assert.That(both[0].AverageIdentity, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(plusOnly.Select(c => c.GeneIds), Is.EqualTo(new[] { new[] { "g" }, new[] { "r" } }));
            Assert.That(plusOnly[1].GeneStrands, Is.EqualTo(new[] { '+' }));
        });
    }

    // q matches B (second cluster) on the plus strand at 93 % and A (first cluster) on the minus
    // strand at 96 %. cd-hit-est -r 1: q in Cluster 0 "at -/96.00%"; -r 0: in Cluster 1 "+/93.00%".
    [TestCase(false)]
    [TestCase(true)]
    public void ClusterGenes_MinusStrandMatchToEarlierCluster_WinsOverPlusMatch(bool emulate)
    {
        var genomes = Genomes(("g1", new[] { ("A", StrandA), ("B", StrandB), ("q", StrandQ) }));

        var both = PanGenomeAnalyzer.ClusterGenes(
            genomes, 0.9, PanGenomeAnalyzer.GeneSequenceType.Nucleotide, emulate, compareBothStrands: true).ToList();
        var plusOnly = PanGenomeAnalyzer.ClusterGenes(
            genomes, 0.9, PanGenomeAnalyzer.GeneSequenceType.Nucleotide, emulate, compareBothStrands: false).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(both.Select(c => c.GeneIds), Is.EqualTo(new[] { new[] { "A", "q" }, new[] { "B" } }));
            Assert.That(both[0].GeneStrands, Is.EqualTo(new[] { '+', '-' }));
            Assert.That(both[0].AverageIdentity, Is.EqualTo(0.96).Within(1e-12));
            Assert.That(plusOnly.Select(c => c.GeneIds), Is.EqualTo(new[] { new[] { "A" }, new[] { "B", "q" } }));
            Assert.That(plusOnly[1].AverageIdentity, Is.EqualTo(0.93).Within(1e-12));
        });
    }

    // Both strands of a reverse-complement palindrome match the same representative: the plus
    // strand is kept (cd-hit-est -r 1: "at +/100.00%").
    [Test]
    public void ClusterGenes_SameClusterOnBothStrands_ReportsPlus()
    {
        string palindrome = StrandQ[..40] + Rc(StrandQ[..40]);
        var genomes = Genomes(("g1", new[] { ("p", palindrome) }), ("g2", new[] { ("p2", palindrome) }));

        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).ToList();

        Assert.That(clusters.Single().GeneStrands, Is.EqualTo(new[] { '+', '+' }));
    }

    // Members on the minus strand are reverse-complemented before the columns are compared.
    [TestCase(false)]
    [TestCase(true)]
    public void CreateCoreGenomeAlignments_MinusStrandMember_IsOrientedLikeTheRepresentative(bool rna)
    {
        string gene = rna ? StrandQ.Replace('T', 'U') : StrandQ;
        string other = rna ? Rc(StrandQ).Replace('T', 'U') : Rc(StrandQ);
        var genomes = Genomes(("g1", new[] { ("g", gene) }), ("g2", new[] { ("r", other) }));
        var clusters = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).ToList();

        var rows = PanGenomeAnalyzer.CreateCoreGenomeAlignments(genomes, clusters);

        Assert.Multiple(() =>
        {
            Assert.That(rows["g1"], Is.EqualTo(gene));
            Assert.That(rows["g2"], Is.EqualTo(gene));
        });
    }

    #endregion

    // cd-hit rejects -c above 1.0 ("invalid clstr threshold"); NaN and negative fractions are no thresholds either.
    // The check is made at the call, also for empty input and before the result is enumerated.
    [TestCase(double.NaN)]
    [TestCase(-0.1)]
    [TestCase(1.0001)]
    [TestCase(5)]
    public void PanGenomeCutoffs_OutOfRange_Throw(double cutoff)
    {
        var genomes = Genomes(("g1", new[] { ("a", S) }));
        var empty = Genomes();

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => PanGenomeAnalyzer.ClusterGenes(genomes, cutoff));
            Assert.Throws<ArgumentOutOfRangeException>(() => PanGenomeAnalyzer.ConstructPanGenome(genomes, cutoff));
            Assert.Throws<ArgumentOutOfRangeException>(() => PanGenomeAnalyzer.ConstructPanGenome(empty, 0.9, cutoff));
            Assert.Throws<ArgumentOutOfRangeException>(() => PanGenomeAnalyzer.FitHeapsLaw(empty, cutoff));
            Assert.Throws<ArgumentOutOfRangeException>(() => PanGenomeAnalyzer.FitExponentialDecay(empty, cutoff));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PanGenomeAnalyzer.GetCoreGeneClusters(Array.Empty<PanGenomeAnalyzer.GeneCluster>(), 3, cutoff));
        });
    }

    // Repeated sequences are aligned once, but every pair still counts: pairs (A,A), (A,B), (A,B) with B one
    // substitution (15/16) from A give (1 + 2 * 15/16) / 3.
    [Test]
    public void ClusterGenes_RepeatedMembers_AverageIdentityCountsEveryPair()
    {
        const string a = "ACGTTGCAGGCTAACG";
        const string b = "ACGTTGCAGGCTAACT";
        var genomes = Genomes(("g1", new[] { ("a1", a), ("b", b) }), ("g2", new[] { ("a2", a) }));

        var cluster = PanGenomeAnalyzer.ClusterGenes(genomes, 0.9).Single();

        Assert.That(cluster.AverageIdentity, Is.EqualTo((1.0 + 2 * 15.0 / 16) / 3).Within(1e-12));
    }

    [Test]
    public void ClusterPresenceAbsence_EqualsMatrixOfClusterGenes()
    {
        var genomes = Genomes(("g1", new[] { ("a", S), ("d", Diff) }), ("g2", new[] { ("b", S1Sub) }));
        var expected = PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(
            genomes, PanGenomeAnalyzer.ClusterGenes(genomes, 0.8).ToList()).ToList();

        var rows = PanGenomeAnalyzer.ClusterPresenceAbsence(genomes, 0.8);

        Assert.Multiple(() =>
        {
            Assert.That(rows.Select(r => r.GenomeId), Is.EqualTo(expected.Select(r => r.GenomeId)));
            for (int i = 0; i < expected.Count; i++)
                Assert.That(rows[i].GenePresence, Is.EquivalentTo(expected[i].GenePresence));
            Assert.That(PanGenomeAnalyzer.ClusterPresenceAbsence(Genomes()), Is.Empty);
        });
    }
}
