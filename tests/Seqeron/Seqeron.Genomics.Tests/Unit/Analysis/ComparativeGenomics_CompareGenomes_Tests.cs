// COMPGEN-COMPARE-001 — Comprehensive Genome Comparison (core/dispensable partition + syntenic-gene fraction)
// Evidence: docs/Evidence/COMPGEN-COMPARE-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-COMPARE-001.md
// Source: Tettelin H et al. (2005). PNAS 102(39):13950–13955. https://doi.org/10.1073/pnas.0506758102
//         Moreno-Hagelsieb & Latimer (2008). Bioinformatics 24(3):319–324. (RBH = shared genes)
//         Synteny overview — "fraction of syntenic genes" metric (OverallSynteny).

using G = Seqeron.Genomics.Analysis.ComparativeGenomics.Gene;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_CompareGenomes_Tests
{
    #region Test Data

    // Five DISTINCT >=60-nt sequences, each shared identically by both genomes.
    // Distinct content guarantees an unambiguous reciprocal-best-hit matching
    // (a_i <-> c_i), so the conserved set is exactly these pairs (Source: RBH).
    private static readonly string[] Shared =
    {
        "ATGGCAAAGCTTGATCCGTACGGGTTAACCGGATCAGGTTCAAAGCTTGATCCGTACGGG",
        "TTACCGGATCAGGTTCATGGCAAAGCTTGATCCGTACGGGAATTACCGGATCAGGTTCAT",
        "GGCCAATTGGCCAATTACGTACGTGGCCAATTGGCCAATTACGTACGTGGCCAATTGGCC",
        "CTGACTGACAAATTTGGGCCCCTGACTGACAAATTTGGGCCCCTGACTGACAAATTTGGG",
        "AGAGAGTCTCTCAAAGGGCCCTTTAGAGAGTCTCTCAAAGGGCCCTTTAGAGAGTCTCTC",
        "TCGATGCATCGATGCAACGGTACGGTACTGTGCAGCTGCATGCTAGCTAGGATCCGATCG",
        "CATCATGTGTCACACTCGCGATATATCGCGAGTGTGACACATGATGCTCTAGAGCATGCA",
    };

    // Genome-specific sequences: mutually dissimilar 60-nt, share no 5-mers with each other
    // or with the Shared set, so they yield no ortholog (dispensable genes). (Source: Tettelin)
    private const string Unique1 = "CCCCCCGGGGGGTTTTTTAAAAAACCCCCCGGGGGGTTTTTTAAAAAACCCCCCGGGGGG";
    private const string Unique2 = "TTGGAACCTTGGAACCTTGGAACCTTGGAACCTTGGAACCTTGGAACCTTGGAACCTTGG";
    private const string Unique3 = "GATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATTACAGATT";
    private const string Unique4 = "ACGTAAACCCGGGTTTACGTAAACCCGGGTTTACGTAAACCCGGGTTTACGTAAACCCGG";

    private static List<G> GenomeOf(string prefix, string genomeId, params string[] seqs)
    {
        var list = new List<G>(seqs.Length);
        for (int i = 0; i < seqs.Length; i++)
            list.Add(new G($"{prefix}{i}", genomeId, i * 100, i * 100 + 60, '+', seqs[i]));
        return list;
    }

    #endregion

    #region CompareGenomes — core/dispensable partition

    // M1 — Tettelin (2005): a gene shared by both genomes is CORE (conserved); a gene unique to
    // one genome is that genome's DISPENSABLE (genome-specific) gene. One shared pair + one unique
    // each => Conserved=1, Specific1=1, Specific2=1. A wrong (e.g. one-directional or no-ortholog)
    // implementation would give Conserved=0 / Specific=2, so this value rejects such defects.
    [Test]
    public void CompareGenomes_OneSharedOneUnique_PartitionsCoreAndSpecific()
    {
        var g1 = GenomeOf("a", "G1", Shared[0], Unique1);
        var g2 = GenomeOf("c", "G2", Shared[0], Unique2);

        var result = ComparativeGenomics.CompareGenomes(g1, g2);

        Assert.Multiple(() =>
        {
            Assert.That(result.ConservedGenes, Is.EqualTo(1),
                "One sequence is shared by both genomes -> exactly 1 core gene (Tettelin 2005 core = present in all).");
            Assert.That(result.Orthologs.Count, Is.EqualTo(1),
                "ConservedGenes must equal the RBH ortholog-pair count (INV-01).");
            Assert.That(result.GenomeSpecificGenes1, Is.EqualTo(1),
                "Unique1 has no ortholog -> 1 dispensable gene in genome 1 (Tettelin: unique to each strain).");
            Assert.That(result.GenomeSpecificGenes2, Is.EqualTo(1),
                "Unique2 has no ortholog -> 1 dispensable gene in genome 2.");
            Assert.That(result.ConservedGenes + result.GenomeSpecificGenes1, Is.EqualTo(g1.Count),
                "core + dispensable must equal genome-1 size (INV-02).");
            Assert.That(result.ConservedGenes + result.GenomeSpecificGenes2, Is.EqualTo(g2.Count),
                "core + dispensable must equal genome-2 size (INV-02).");
        });
    }

    // M2 — Tettelin (2005): with no shared genes, the core is empty and every gene is "unique to
    // each strain" (all dispensable). Conserved=0, Specific1=2, Specific2=2.
    [Test]
    public void CompareGenomes_DisjointContent_NoCoreAllSpecific()
    {
        var g1 = GenomeOf("a", "G1", Unique1, Unique3);
        var g2 = GenomeOf("c", "G2", Unique2, Unique4);

        var result = ComparativeGenomics.CompareGenomes(g1, g2);

        Assert.Multiple(() =>
        {
            Assert.That(result.ConservedGenes, Is.EqualTo(0),
                "No sequence is shared -> empty core genome (Tettelin 2005).");
            Assert.That(result.Orthologs, Is.Empty,
                "No reciprocal best hits exist for disjoint content.");
            Assert.That(result.GenomeSpecificGenes1, Is.EqualTo(2),
                "All of genome 1 is genome-specific (dispensable).");
            Assert.That(result.GenomeSpecificGenes2, Is.EqualTo(2),
                "All of genome 2 is genome-specific (dispensable).");
        });
    }

    // C1 — Tettelin (2005): if every gene is shared, the dispensable genome is empty for both.
    [Test]
    public void CompareGenomes_AllGenesShared_NoGenomeSpecificGenes()
    {
        var g1 = GenomeOf("a", "G1", Shared[0], Shared[1]);
        var g2 = GenomeOf("c", "G2", Shared[0], Shared[1]);

        var result = ComparativeGenomics.CompareGenomes(g1, g2);

        Assert.Multiple(() =>
        {
            Assert.That(result.ConservedGenes, Is.EqualTo(2),
                "Both genes shared -> 2 core genes.");
            Assert.That(result.GenomeSpecificGenes1, Is.EqualTo(0),
                "No gene of genome 1 is unique -> empty dispensable set (Tettelin 2005).");
            Assert.That(result.GenomeSpecificGenes2, Is.EqualTo(0),
                "No gene of genome 2 is unique -> empty dispensable set.");
        });
    }

    #endregion

    #region CompareGenomes — synteny fraction & full result

    // M3 — Core partition + "fraction of syntenic genes" metric. Five collinear shared orthologs
    // form one MCScanX block (score 5*50=250 >= 250); plus one unique gene each.
    // Conserved=5, Specific=1/1. OverallSynteny = genes-in-blocks / min(|g1|,|g2|) = 5/6 = 0.8333...
    // Identity permutation => 0 rearrangements. (Sources: Tettelin core; synteny fraction; MCScanX.)
    [Test]
    public void CompareGenomes_IdenticalCollinearContent_ReportsCoreAndSyntenyFraction()
    {
        var g1 = GenomeOf("a", "G1", Shared[0], Shared[1], Shared[2], Shared[3], Shared[4], Shared[5], Shared[6], Unique1);
        var g2 = GenomeOf("c", "G2", Shared[0], Shared[1], Shared[2], Shared[3], Shared[4], Shared[5], Shared[6], Unique2);

        var result = ComparativeGenomics.CompareGenomes(g1, g2);

        const double expectedSynteny = 7.0 / 8.0; // genes in block (7) / smaller genome (8)

        Assert.Multiple(() =>
        {
            Assert.That(result.ConservedGenes, Is.EqualTo(7),
                "Seven sequences are shared -> 7 core genes (Tettelin 2005).");
            Assert.That(result.GenomeSpecificGenes1, Is.EqualTo(1),
                "Unique1 is the single dispensable gene of genome 1.");
            Assert.That(result.GenomeSpecificGenes2, Is.EqualTo(1),
                "Unique2 is the single dispensable gene of genome 2.");
            Assert.That(result.SyntenicBlocks.Count, Is.EqualTo(1),
                "Seven collinear orthologs form one significant MCScanX block (score 350, E = 4.6e-6).");
            Assert.That(result.SyntenicBlocks[0].GeneCount, Is.EqualTo(7),
                "The block contains all 7 collinear conserved genes.");
            Assert.That(result.OverallSynteny, Is.EqualTo(expectedSynteny).Within(1e-10),
                "OverallSynteny = fraction of syntenic genes = 7/8 (Synteny overview metric).");
            Assert.That(result.Rearrangements, Is.Empty,
                "Identity gene order has no breakpoints -> no rearrangements.");
        });
    }

    // S1 — MCScanX threshold boundary (Assumption 2): with only 3 collinear orthologs the block
    // score (3*50=150) is below the 250 report rule, so NO block is reported and OverallSynteny=0,
    // even though there ARE conserved orthologs. Conserved still equals the ortholog count.
    [Test]
    public void CompareGenomes_FewCollinearOrthologs_ConservedButZeroSynteny()
    {
        var g1 = GenomeOf("a", "G1", Shared[0], Shared[1], Shared[2], Unique1);
        var g2 = GenomeOf("c", "G2", Shared[0], Shared[1], Shared[2], Unique2);

        var result = ComparativeGenomics.CompareGenomes(g1, g2);

        Assert.Multiple(() =>
        {
            Assert.That(result.ConservedGenes, Is.EqualTo(3),
                "Three sequences are shared -> 3 core genes regardless of block reporting.");
            Assert.That(result.SyntenicBlocks, Is.Empty,
                "3 collinear anchors score 150 < 250 -> no MCScanX block reported (Assumption 2).");
            Assert.That(result.OverallSynteny, Is.EqualTo(0.0).Within(1e-10),
                "No syntenic block -> fraction of syntenic genes is 0.");
        });
    }

    // S2 — INV-04: the RBH matching is symmetric, so swapping the genomes keeps ConservedGenes and
    // swaps Specific1 <-> Specific2. Use an asymmetric layout (2 unique in g1, 1 unique in g2).
    [Test]
    public void CompareGenomes_SwappedGenomes_SwapsGenomeSpecificCounts()
    {
        var g1 = GenomeOf("a", "G1", Shared[0], Shared[1], Unique1, Unique3);
        var g2 = GenomeOf("c", "G2", Shared[0], Shared[1], Unique2);

        var forward = ComparativeGenomics.CompareGenomes(g1, g2);
        var swapped = ComparativeGenomics.CompareGenomes(g2, g1);

        Assert.Multiple(() =>
        {
            Assert.That(forward.ConservedGenes, Is.EqualTo(2),
                "Two shared genes -> 2 core genes.");
            Assert.That(forward.GenomeSpecificGenes1, Is.EqualTo(2),
                "Genome 1 has 2 unique genes.");
            Assert.That(forward.GenomeSpecificGenes2, Is.EqualTo(1),
                "Genome 2 has 1 unique gene.");
            Assert.That(swapped.ConservedGenes, Is.EqualTo(forward.ConservedGenes),
                "Conserved count is invariant under genome swap (INV-04).");
            Assert.That(swapped.GenomeSpecificGenes1, Is.EqualTo(forward.GenomeSpecificGenes2),
                "Swapping genomes swaps the dispensable counts (INV-04).");
            Assert.That(swapped.GenomeSpecificGenes2, Is.EqualTo(forward.GenomeSpecificGenes1),
                "Swapping genomes swaps the dispensable counts (INV-04).");
        });
    }

    #endregion

    #region CompareGenomes — collinear-gene fraction, supplied orthologs, significance gate (review 2026-09)

    private static List<G> Ordered(string prefix, string genomeId, int count) =>
        Enumerable.Range(0, count)
            .Select(i => new G($"{prefix}{i}", genomeId, i * 100, i * 100 + 60, '+'))
            .ToList();

    private static ComparativeGenomics.OrthologPair Pair(int i, int j) => new($"a{i}", $"b{j}", 1, 1, 60);

    // Reference: MCScanX (mcscan.cc, -a -b 2) on the same genes and anchors: a forward block a0..a6/b10..b16 and an
    // inverted block a3,a7..a12/b13,b9..b4 share the anchor a3-b13; "Number of collinear genes: 26, Percentage: 86.67",
    // "Number of all genes: 30". Summing block sizes over the smaller genome would give 14/13.
    [Test]
    public void CompareGenomes_BlocksSharingAGene_CountEachCollinearGeneOnce()
    {
        var pairs = Enumerable.Range(0, 7).Select(i => Pair(i, 10 + i))
            .Concat(Enumerable.Range(0, 6).Select(j => Pair(7 + j, 9 - j)))
            .ToList();

        var result = ComparativeGenomics.CompareGenomes(Ordered("a", "A", 13), Ordered("b", "B", 17), pairs);

        Assert.Multiple(() =>
        {
            Assert.That(result.SyntenicBlocks.Select(b => (b.GeneCount, b.IsInverted)),
                Is.EqualTo(new[] { (7, false), (7, true) }));
            Assert.That(result.OverallSynteny, Is.EqualTo(26.0 / 30.0).Within(1e-12));
            Assert.That(result.ConservedGenes, Is.EqualTo(13));
            Assert.That((result.GenomeSpecificGenes1, result.GenomeSpecificGenes2), Is.EqualTo((0, 4)));
        });
    }

    // Reference: MCScanX on 7 collinear anchors, genomes of 7 and 100 genes: 14 collinear of 107 genes (13.08 %).
    [Test]
    public void CompareGenomes_UnequalGenomes_FractionOverAllGenesAsMcScanX()
    {
        var pairs = Enumerable.Range(0, 7).Select(i => Pair(i, i)).ToList();

        var result = ComparativeGenomics.CompareGenomes(Ordered("a", "A", 7), Ordered("b", "B", 100), pairs);

        Assert.That(result.OverallSynteny, Is.EqualTo(14.0 / 107.0).Within(1e-12));
    }

    // Block identity = mean OrthologPair.Identity over the block's anchors: identities 0.50, 0.55, ..., 0.80 -> 0.65.
    // A repeated pair counts once (the first occurrence).
    [Test]
    public void CompareGenomes_BlockIdentity_IsMeanOfAnchorPairIdentities()
    {
        var pairs = Enumerable.Range(0, 7)
            .Select(i => new ComparativeGenomics.OrthologPair($"a{i}", $"b{i}", 0.50 + 0.05 * i, 1, 60))
            .Append(new ComparativeGenomics.OrthologPair("a0", "b0", 0.99, 1, 60))
            .ToList();

        var result = ComparativeGenomics.CompareGenomes(Ordered("a", "A", 7), Ordered("b", "B", 7), pairs);

        Assert.That(result.SyntenicBlocks.Single().Identity, Is.EqualTo(0.65).Within(1e-12));
    }

    // Tettelin (2005): dispensable = absent from the other genome. Two in-paralogs a0, a1 of b0 are both present in
    // genome B (co-orthologs, one group); only single-copy pairs are rearrangement markers.
    [Test]
    public void CompareGenomes_CoOrthologs_AreCoreNotGenomeSpecific()
    {
        var pairs = new[] { Pair(0, 0), Pair(1, 0), Pair(2, 1), Pair(2, 1) };

        var result = ComparativeGenomics.CompareGenomes(Ordered("a", "A", 4), Ordered("b", "B", 2), pairs);

        Assert.Multiple(() =>
        {
            Assert.That(result.Orthologs, Has.Count.EqualTo(3), "repeated pair counted once");
            Assert.That(result.ConservedGenes, Is.EqualTo(2), "ortholog groups {a0,a1,b0} and {a2,b1}");
            Assert.That(result.GenomeSpecificGenes1, Is.EqualTo(1));
            Assert.That(result.GenomeSpecificGenes2, Is.EqualTo(0));
            Assert.That(result.Rearrangements, Is.Empty);
        });
    }

    // A rotation is breakpoint-free on a circular chromosome (Tannier et al. 2009), not on a linear one.
    [Test]
    public void CompareGenomes_CircularChromosomes_PassedToRearrangements()
    {
        var pairs = new[] { Pair(0, 2), Pair(1, 3), Pair(2, 0), Pair(3, 1) };
        var a = Ordered("a", "A", 4);
        var b = Ordered("b", "B", 4);

        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CompareGenomes(a, b, pairs).Rearrangements, Is.Not.Empty);
            Assert.That(ComparativeGenomics.CompareGenomes(a, b, pairs, circularChromosomes: new[] { "A", "B" })
                .Rearrangements, Is.Empty);
        });
    }

    [Test]
    public void CompareGenomes_UnknownPairOrRepeatedGeneId_Throws()
    {
        var a = Ordered("a", "A", 2);
        var b = Ordered("b", "B", 2);

        Assert.Multiple(() =>
        {
            Assert.That(() => ComparativeGenomics.CompareGenomes(a, b, new[] { Pair(0, 9) }),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => ComparativeGenomics.CompareGenomes(a.Append(a[0]).ToList(), b),
                NUnit.Framework.Throws.ArgumentException);
        });
    }

    // Linear congruential generator (glibc constants), so the reference run can rebuild the same sequences.
    private static string Lcg(long x, int length)
    {
        var bases = new char[length];
        for (int i = 0; i < length; i++)
        {
            x = (x * 1103515245 + 12345) & 0x7fffffff;
            bases[i] = "ACGT"[(int)((x >> 16) & 3)];
        }

        return new string(bases);
    }

    // Reference: BLAST+ 2.12.0 "blastn -task blastn -strand plus -dust no": Lcg(1,900) vs Lcg(2,900) has no hit even at
    // E <= 10, although their 5-mer Jaccard index is 0.420 and coverage 0.593; the copy with every 15th base
    // substituted scores 1503, E = 0.
    [Test]
    public void CompareGenomes_GeneLengthChanceSimilarity_IsNotAnOrtholog()
    {
        string gene = Lcg(1, 900);
        string unrelated = Lcg(2, 900);
        string variant = new(gene.Select((c, i) => i % 15 == 14 ? "CGTA"["ACGT".IndexOf(c)] : c).ToArray());
        var genome1 = new List<G> { new("a0", "A", 0, 900, '+', gene) };

        var none = ComparativeGenomics.CompareGenomes(genome1, new List<G> { new("b0", "B", 0, 900, '+', unrelated) });
        var one = ComparativeGenomics.CompareGenomes(genome1, new List<G> { new("b0", "B", 0, 900, '+', variant) });

        Assert.Multiple(() =>
        {
            Assert.That(none.ConservedGenes, Is.Zero);
            Assert.That((none.GenomeSpecificGenes1, none.GenomeSpecificGenes2), Is.EqualTo((1, 1)));
            Assert.That(one.ConservedGenes, Is.EqualTo(1));
            Assert.That(one.Orthologs[0].Identity, Is.EqualTo(0.6784203102961918).Within(1e-12));
        });
    }

    #endregion

    #region CompareGenomes — edge cases

    // M4 — empty genomes: no ortholog pairs possible -> all-zero partition, empty collections.
    [Test]
    public void CompareGenomes_EmptyGenomes_ReturnsEmptyPartition()
    {
        var result = ComparativeGenomics.CompareGenomes(new List<G>(), new List<G>());

        Assert.Multiple(() =>
        {
            Assert.That(result.ConservedGenes, Is.EqualTo(0), "No genes -> no core genes.");
            Assert.That(result.GenomeSpecificGenes1, Is.EqualTo(0), "No genes -> no dispensable genes.");
            Assert.That(result.GenomeSpecificGenes2, Is.EqualTo(0), "No genes -> no dispensable genes.");
            Assert.That(result.OverallSynteny, Is.EqualTo(0.0).Within(1e-10), "No genes -> 0 synteny.");
            Assert.That(result.Orthologs, Is.Empty, "No ortholog pairs.");
            Assert.That(result.SyntenicBlocks, Is.Empty, "No syntenic blocks.");
            Assert.That(result.Rearrangements, Is.Empty, "No rearrangements.");
        });
    }

    [Test]
    public void CompareGenomes_NullGenome_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => ComparativeGenomics.CompareGenomes(null!, new List<G>()),
                NUnit.Framework.Throws.ArgumentNullException, "Null genome 1 must throw ArgumentNullException.");
            Assert.That(() => ComparativeGenomics.CompareGenomes(new List<G>(), null!),
                NUnit.Framework.Throws.ArgumentNullException, "Null genome 2 must throw ArgumentNullException.");
        });
    }

    #endregion

    // Duplication sweep (B18): ConservedGenes counts the connected components of the ortholog graph, now with the
    // shared DisjointSets; compared with a naive flood fill on random many-to-many ortholog pairs.
    [Test]
    public void ConservedGenes_RandomManyToManyPairs_EqualsConnectedComponents()
    {
        var random = new Random(18);
        for (int trial = 0; trial < 200; trial++)
        {
            int n1 = random.Next(1, 9), n2 = random.Next(1, 9);
            var genome1 = Enumerable.Range(0, n1)
                .Select(i => new ComparativeGenomics.Gene($"g{i}", "a", i * 10, i * 10 + 5, '+')).ToList();
            var genome2 = Enumerable.Range(0, n2)
                .Select(i => new ComparativeGenomics.Gene($"g{i}", "b", i * 10, i * 10 + 5, '+')).ToList();
            var pairs = Enumerable.Range(0, random.Next(0, 10))
                .Select(_ => new ComparativeGenomics.OrthologPair(
                    $"g{random.Next(n1)}", $"g{random.Next(n2)}", 1, 1, 1))
                .ToList();

            var label = pairs.SelectMany(p => new[] { "1" + p.Gene1Id, "2" + p.Gene2Id })
                .Distinct().Select((node, i) => (node, i)).ToDictionary(x => x.node, x => x.i);
            for (bool changed = true; changed;)
            {
                changed = false;
                foreach (var p in pairs)
                {
                    string a = "1" + p.Gene1Id, b = "2" + p.Gene2Id;
                    if (label[a] != label[b])
                    {
                        label[a] = label[b] = Math.Min(label[a], label[b]);
                        changed = true;
                    }
                }
            }

            var result = ComparativeGenomics.CompareGenomes(genome1, genome2, pairs);

            Assert.That(result.ConservedGenes, Is.EqualTo(label.Values.Distinct().Count()), $"trial {trial}");
        }
    }
}
