namespace Seqeron.Genomics.Tests.Combinatorial;

/// <summary>
/// Combinatorial (pairwise / full-grid) tests for the Comparative Genomics area.
///
/// See <see cref="CompositionCombinatorialTests"/> for the rationale of
/// combinatorial testing. Each grid cell carries a real business assertion;
/// small grids use the exhaustive <c>[Combinatorial]</c> product.
/// — docs/checklists/09_COMBINATORIAL_TESTING.md §Description.
/// </summary>
[TestFixture]
[Category("Combinatorial")]
[Category("Comparative")]
public class ComparativeCombinatorialTests
{
    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-ANI-001 — Average Nucleotide Identity (ANIb) (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 131.
    // Spec: tests/TestSpecs/COMPGEN-ANI-001.md (ComparativeGenomics.CalculateANI).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Goris et al. (2007) ANIb as run by pyani — the query is cut into consecutive fragments (the
    // trailing remainder included); each is searched with BLASTN; matches with identity (over the fragment)
    // > 0.30 and alignable fraction ≥ 0.70 contribute; ANI is the mean of their BLAST identities.
    //
    // Checklist axes kmerSize(3) × genomeLen(3) × divergence(3) map onto the real knobs:
    //   • kmerSize   → fragmentLength ∈ {200, 500, 1000}.
    //   • genomeLen  → sequence length ∈ {1000, 1700, 2400}.
    //   • divergence → the fraction of query bases substituted ∈ {0.0, 0.02, 0.05}.
    // Grid = 3³ = 27 = the checklist's "Full Combos" for this row.
    //
    // Each cell re-derives the expected value independently: with evenly spaced substitutions the BLASTN match
    // of a fragment is the maximum-scoring (+2/−3) segment on the main diagonal.
    // ═══════════════════════════════════════════════════════════════════════

    private const string Bases = "ACGT";

    /// <summary>
    /// For every (fragment length, genome length, divergence) the production ANI equals the ANIb procedure
    /// re-derived independently from the constructed query/reference, and lies in [0, 1].
    /// </summary>
    [Test, Combinatorial]
    public void CalculateANI_FragmentLengthGenomeDivergenceGrid_MatchesAnibProcedure(
        [Values(200, 500, 1000)] int fragmentLength,
        [Values(1000, 1700, 2400)] int genomeLen,
        [Values(0.0, 0.02, 0.05)] double divergence)
    {
        string reference = BuildRandomDna(genomeLen);
        string query = MutateAtDensity(reference, divergence);

        double expected = GroundTruthAni(query, reference, fragmentLength, 0.30, 0.70);

        double ani = ComparativeGenomics.CalculateANI(query, reference, fragmentLength, 0.30, 0.70);

        ani.Should().BeApproximately(expected, 1e-9, "ANI = mean qualifying-match identity (Goris ANIb)");
        ani.Should().BeInRange(0.0, 1.0, "[INV-1] ANI ∈ [0, 1]");
        if (divergence == 0.0)
            ani.Should().BeApproximately(1.0, 1e-9, "[INV-2] identical sequences → ANI = 1.0");
    }

    /// <summary>
    /// Interaction witness (divergence axis monotonicity): at fixed fragment and genome length, higher
    /// query–reference divergence gives a lower ANI. Source: Goris et al. (2007).
    /// </summary>
    [Test]
    public void CalculateANI_DivergenceAxis_IsMonotoneDecreasing()
    {
        string reference = BuildRandomDna(1000);

        double identical = ComparativeGenomics.CalculateANI(reference, reference, 500);
        double low = ComparativeGenomics.CalculateANI(MutateAtDensity(reference, 0.02), reference, 500);
        double high = ComparativeGenomics.CalculateANI(MutateAtDensity(reference, 0.05), reference, 500);

        identical.Should().Be(1.0);
        low.Should().BeLessThan(identical);
        high.Should().BeLessThan(low);
    }

    /// <summary>
    /// Interaction witness (fragmentation): the trailing remainder is a fragment of its own (pyani
    /// <c>fragment_fasta_files</c>), so differences confined to it lower ANI.
    /// </summary>
    [Test]
    public void CalculateANI_TrailingPartialFragment_IsCounted()
    {
        string reference = BuildRandomDna(1250); // 1250 = 2×500 + 250
        string query = reference[..1000] + MutateAtDensity(reference[1000..], 0.02);

        double expected = GroundTruthAni(query, reference, 500, 0.30, 0.70);

        expected.Should().BeLessThan(1.0);
        ComparativeGenomics.CalculateANI(query, reference, 500).Should().BeApproximately(expected, 1e-9);
    }

    /// <summary>Witness (INV-5): empty input yields ANI 0.</summary>
    [Test]
    public void CalculateANI_EmptyInput_IsZero()
    {
        ComparativeGenomics.CalculateANI("", BuildRandomDna(400), 100).Should().Be(0.0);
        ComparativeGenomics.CalculateANI(BuildRandomDna(400), "", 100).Should().Be(0.0);
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-CLUSTER-001 — Conserved gene clusters (common intervals) (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 132.
    // Spec: tests/TestSpecs/COMPGEN-CLUSTER-001.md (ComparativeGenomics.FindConservedClusters).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Uno & Yagiura (2000); Heber & Stoye (2001); Bui-Xuan et al. (2013) — a conserved cluster is
    // a COMMON INTERVAL: a set of ortholog groups that occupies a contiguous window in EVERY genome.
    //
    // Checklist axes nGenomes(3) × identityThreshold(3) map onto the real knobs (this is a synteny model,
    // not an identity one): nGenomes → number of genomes K ∈ {2,3,4}; identityThreshold → minClusterSize ∈
    // {2,3,4} (the cluster-size stringency). Grid = 3 × 3 = 9 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the returned clusters are a JOINT function of how many genomes constrain the
    // synteny and the minimum cluster size — adding genomes can only remove common intervals, and raising
    // minClusterSize filters by size. Each cell re-derives the common intervals by brute force from the
    // permutation definition and checks production returns exactly that size-filtered set.
    // ═══════════════════════════════════════════════════════════════════════

    // Four genomes over labels {A,B,C,D,E} in which the block A,B,C stays contiguous (a synteny block).
    private static readonly string[][] ClusterGenomeLabels =
    {
        new[] { "A", "B", "C", "D", "E" },
        new[] { "D", "A", "B", "C", "E" },
        new[] { "E", "D", "A", "B", "C" },
        new[] { "A", "B", "C", "E", "D" },
    };

    /// <summary>
    /// For every (genome count, minClusterSize) the reported conserved clusters are exactly the common
    /// intervals of the permutations (re-derived by brute force) that meet the size threshold.
    /// </summary>
    [Test, Combinatorial]
    public void FindConservedClusters_GenomeCountMinSizeGrid_MatchesCommonIntervals(
        [Values(2, 3, 4)] int nGenomes,
        [Values(2, 3, 4)] int minClusterSize)
    {
        var labelSets = ClusterGenomeLabels.Take(nGenomes).ToList();
        var (genomes, map) = BuildGenomes(labelSets);

        var expected = BruteForceCommonIntervals(labelSets, minClusterSize);

        var actual = ComparativeGenomics.FindConservedClusters(genomes, map, minClusterSize)
            .Select(c => string.Join(",", c.OrderBy(x => x, StringComparer.Ordinal)))
            .ToHashSet(StringComparer.Ordinal);

        actual.Should().BeEquivalentTo(expected, "reported clusters = size-filtered common intervals");
    }

    /// <summary>
    /// Interaction witness (genome-count axis tightens synteny): a block (D,E) that is contiguous in the
    /// first genome but split apart once a genome that separates them is added is no longer a common
    /// interval — adding genomes can only remove clusters. Source: Bui-Xuan et al. (2013) Def. 1.
    /// </summary>
    [Test]
    public void FindConservedClusters_AddingGenome_CanOnlyRemoveClusters()
    {
        var twoGenomes = ClusterGenomeLabels.Take(2).ToList();   // A B C D E ; D A B C E
        var threeGenomes = ClusterGenomeLabels.Take(3).ToList(); // + E D A B C

        var (g2, m2) = BuildGenomes(twoGenomes);
        var (g3, m3) = BuildGenomes(threeGenomes);

        var two = ComparativeGenomics.FindConservedClusters(g2, m2, 2)
            .Select(c => string.Join(",", c.OrderBy(x => x, StringComparer.Ordinal))).ToHashSet(StringComparer.Ordinal);
        var three = ComparativeGenomics.FindConservedClusters(g3, m3, 2)
            .Select(c => string.Join(",", c.OrderBy(x => x, StringComparer.Ordinal))).ToHashSet(StringComparer.Ordinal);

        three.Should().BeSubsetOf(two, "more genomes can only remove common intervals");
    }

    /// <summary>
    /// Interaction witness (INV-04): with fewer than two genomes the conserved-cluster question is vacuous
    /// and the result is empty. Source: common-interval family definition (K ≥ 2).
    /// </summary>
    [Test]
    public void FindConservedClusters_SingleGenome_IsEmpty()
    {
        var (genomes, map) = BuildGenomes(ClusterGenomeLabels.Take(1).ToList());

        ComparativeGenomics.FindConservedClusters(genomes, map, 2).Should().BeEmpty("fewer than 2 genomes → empty");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-DOTPLOT-001 — Word-match dot plot (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 134.
    // Spec: tests/TestSpecs/COMPGEN-DOTPLOT-001.md (ComparativeGenomics.GenerateDotPlot).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: EMBOSS dottup; Gibbs & McIntyre (1970) — a dot at (x,y) iff sequence1[x..x+w] equals
    // sequence2[y..y+w] (case-insensitive), x sampled by stepSize.
    //
    // Checklist axes wordSize(3) × seqLen(3) × strand(2) map onto the real knobs:
    //   • wordSize → the word (k-tuple) size ∈ {3, 5, 8}.
    //   • seqLen   → sequence length ∈ {10, 20, 40}.
    //   • strand   → the second sequence's orientation {Self (seq2 = seq1, forward), RevComp (seq2 =
    //     reverse complement of seq1)} — forward self-comparison fills the main diagonal; the
    //     reverse-complement plot reveals inverted (palindromic) word matches.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: the dot set is a JOINT function of word size, length and orientation. Each
    // cell re-derives the exact word-match set by brute force and checks production returns exactly it.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (word size, length, orientation) the production dot set equals the exact word-match set
    /// re-derived by brute force; a forward self-comparison additionally contains the full main diagonal.
    /// </summary>
    [Test, Combinatorial]
    public void GenerateDotPlot_WordSizeLengthOrientationGrid_MatchesExactWordMatches(
        [Values(3, 5, 8)] int wordSize,
        [Values(10, 20, 40)] int seqLen,
        [Values(true, false)] bool selfOrientation)
    {
        string seq1 = BuildVariedDna(seqLen);
        string seq2 = selfOrientation ? seq1 : ReverseComplement(seq1);

        var expected = BruteForceDotPlot(seq1, seq2, wordSize);

        var actual = ComparativeGenomics.GenerateDotPlot(seq1, seq2, wordSize).ToHashSet();

        actual.Should().BeEquivalentTo(expected, "[INV-1] dot ⟺ exact word match");
        if (selfOrientation)
            for (int i = 0; i <= seqLen - wordSize; i++)
                actual.Should().Contain((i, i), "[INV-2] self-comparison fills the main diagonal");
    }

    /// <summary>
    /// Interaction witness (length × word, empty): when a sequence is shorter than the word size no dots are
    /// produced. Source: dottup undefined window. INV-3.
    /// </summary>
    [Test]
    public void GenerateDotPlot_SequenceShorterThanWord_IsEmpty()
    {
        ComparativeGenomics.GenerateDotPlot("ACGT", "ACGTACGT", wordSize: 8).Should().BeEmpty("seq1 length 4 < word 8");
    }

    /// <summary>
    /// Witness (INV-5): a non-positive word or step size throws. Source: sibling validation convention.
    /// </summary>
    [Test]
    public void GenerateDotPlot_NonPositiveParameters_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ComparativeGenomics.GenerateDotPlot("ACGT", "ACGT", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ComparativeGenomics.GenerateDotPlot("ACGT", "ACGT", 2, 0));
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-ORTHO-001 — Ortholog detection (reciprocal best hits) (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 135.
    // Spec: tests/TestSpecs/COMPGEN-ORTHO-001.md (ComparativeGenomics.FindOrthologs).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Tatusov et al. (1997); Moreno-Hagelsieb & Latimer (2008) — orthologs are reciprocal best
    // hits (RBH) above an identity and coverage gate; similarity is alignment-free k-mer Jaccard.
    //
    // Checklist axes nGenes(3) × identityThreshold(3) × eValue(2) map onto the real knobs:
    //   • nGenes           → genes per genome ∈ {2, 4, 6} (each with a unique sequence, ortholog i ↔ i).
    //   • identityThreshold→ minIdentity ∈ {0.1, 0.3, 0.5}.
    //   • eValue           → there is no e-value (k-mer model); the analogous quality gate is minCoverage ∈
    //     {0.0, 0.5}.
    // Grid = 3 × 3 × 2 = 18 = the checklist's "Full Combos" for this row.
    //
    // The combinatorial point: across every (gene count, identity, coverage) combination RBH yields a valid
    // ortholog MATCHING — every reported pair is reciprocal (i ↔ i), no gene is reused, and every pair
    // clears both thresholds. Identity-based gating is shown by a diverged-pair witness.
    // ═══════════════════════════════════════════════════════════════════════

    // Distinct dinucleotide patterns with disjoint 5-mer sets, so different genes never cross-match.
    private static readonly string[] OrthoPatterns = { "AC", "AG", "AT", "CG", "CT", "GT" };

    /// <summary>
    /// For every (gene count, identity threshold, coverage threshold) with identical orthologs (i ↔ i), RBH
    /// returns exactly that reciprocal matching: every pair clears both thresholds and no gene is reused.
    /// </summary>
    [Test, Combinatorial]
    public void FindOrthologs_GeneCountIdentityCoverageGrid_YieldsReciprocalMatching(
        [Values(2, 4, 6)] int nGenes,
        [Values(0.1, 0.3, 0.5)] double minIdentity,
        [Values(0.0, 0.5)] double minCoverage)
    {
        var genome1 = new List<ComparativeGenomics.Gene>();
        var genome2 = new List<ComparativeGenomics.Gene>();
        for (int i = 0; i < nGenes; i++)
        {
            string seq = Repeat(OrthoPatterns[i], 12);
            genome1.Add(new ComparativeGenomics.Gene($"G1_{i}", "G1", i * 100, i * 100 + 12, '+', seq));
            genome2.Add(new ComparativeGenomics.Gene($"G2_{i}", "G2", i * 100, i * 100 + 12, '+', seq));
        }

        var orthologs = ComparativeGenomics.FindOrthologs(genome1, genome2, minIdentity, minCoverage).ToList();

        orthologs.Should().HaveCount(nGenes, "each identical ortholog forms one reciprocal pair");
        orthologs.Should().OnlyContain(o => o.Gene1Id.Replace("G1_", "") == o.Gene2Id.Replace("G2_", ""), "[INV-1] reciprocal i ↔ i");
        orthologs.Should().OnlyContain(o => o.Identity >= minIdentity && o.Coverage >= minCoverage, "[INV-5] pairs clear both thresholds");
        orthologs.Select(o => o.Gene1Id).Should().OnlyHaveUniqueItems("[INV-2] genome-1 genes are matched at most once");
        orthologs.Select(o => o.Gene2Id).Should().OnlyHaveUniqueItems("[INV-2] genome-2 genes are matched at most once");
    }

    /// <summary>
    /// Interaction witness (identity-threshold gating): a diverged ortholog pair (k-mer Jaccard ≈ 1/6) is a
    /// reciprocal best hit at minIdentity 0.1 but excluded at 0.3 — the pair flips on the identity axis.
    /// Source: Moreno-Hagelsieb & Latimer (2008) identity gate.
    /// </summary>
    [Test]
    public void FindOrthologs_IdentityThreshold_GatesDivergedPair()
    {
        var genome1 = new[] { new ComparativeGenomics.Gene("G1_0", "G1", 0, 10, '+', "AAAAAAAAAA") };
        var genome2 = new[] { new ComparativeGenomics.Gene("G2_0", "G2", 0, 10, '+', "AAAAACCCCC") };

        ComparativeGenomics.FindOrthologs(genome1, genome2, minIdentity: 0.1, minCoverage: 0.0)
            .Should().ContainSingle("Jaccard ≈ 0.167 ≥ 0.1");
        ComparativeGenomics.FindOrthologs(genome1, genome2, minIdentity: 0.3, minCoverage: 0.0)
            .Should().BeEmpty("Jaccard ≈ 0.167 < 0.3");
    }

    /// <summary>
    /// Witness: genes without a sequence carry no similarity evidence and never form ortholog pairs. Source:
    /// RBH requires a comparable sequence.
    /// </summary>
    [Test]
    public void FindOrthologs_GenesWithoutSequence_ProduceNoPairs()
    {
        var genome1 = new[] { new ComparativeGenomics.Gene("G1_0", "G1", 0, 10, '+', null) };
        var genome2 = new[] { new ComparativeGenomics.Gene("G2_0", "G2", 0, 10, '+', null) };

        ComparativeGenomics.FindOrthologs(genome1, genome2).Should().BeEmpty("no sequence → no similarity");
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-REARR-001 — Genome rearrangement breakpoints (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 137.
    // Spec: tests/TestSpecs/COMPGEN-REARR-001.md (ComparativeGenomics.DetectRearrangements).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: Bafna & Pevzner (1998); Hunter CompBio Lecture 16 — a breakpoint is a consecutive pair (x,y)
    // of the extended signed permutation [0, π…, n+1] with y ≠ x+1; identity order has 0 breakpoints.
    //
    // Checklist axes nBlocks(3) × minBlockSize(3) map onto the real knobs (no minBlockSize parameter
    // exists): nBlocks → number of orthologous markers n ∈ {2,4,6}; minBlockSize → the permutation
    // structure {Identity, Reversed, Rotated}. Grid = 3 × 3 = 9 = the checklist's "Full Combos".
    //
    // The combinatorial point: the breakpoint count is a JOINT function of marker count and permutation
    // structure. Each cell re-derives the breakpoint count from the relabelled permutation (the definition)
    // and checks production reports exactly that many events, within the [0, n+1] bound (INV-4), with the
    // identity order producing none (INV-1).
    // ═══════════════════════════════════════════════════════════════════════

    public enum RearrPermutation { Identity, Reversed, Rotated }

    /// <summary>
    /// For every (marker count, permutation) the number of detected rearrangement events equals the
    /// breakpoint count re-derived from the relabelled permutation, lies in [0, n+1], and is 0 for identity.
    /// </summary>
    [Test, Combinatorial]
    public void DetectRearrangements_MarkerCountPermutationGrid_MatchesBreakpointCount(
        [Values(2, 4, 6)] int nMarkers,
        [Values] RearrPermutation permutation)
    {
        int[] perm = BuildPermutation(nMarkers, permutation); // perm[p] = marker at genome-2 position p

        var genome1 = new List<ComparativeGenomics.Gene>();
        var genome2 = new List<ComparativeGenomics.Gene>();
        var map = new Dictionary<string, string>();
        for (int i = 0; i < nMarkers; i++)
            genome1.Add(new ComparativeGenomics.Gene($"G1_{i}", "G1", i * 100, i * 100 + 50, '+'));
        for (int p = 0; p < nMarkers; p++)
            genome2.Add(new ComparativeGenomics.Gene($"G2_{p}", "G2", p * 100, p * 100 + 50, '+'));
        for (int i = 0; i < nMarkers; i++)
        {
            int p = Array.IndexOf(perm, i);     // genome-2 position of marker i
            map[$"G1_{i}"] = $"G2_{p}";
        }

        // Independent ground truth: relabelled[i] = genome-2 rank of marker i; breakpoints over [0, …, n+1].
        var relabelled = new int[nMarkers];
        for (int i = 0; i < nMarkers; i++) relabelled[i] = Array.IndexOf(perm, i) + 1;
        int expected = CountBreakpoints(relabelled);

        int events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).Count();

        events.Should().Be(expected, "events = breakpoints of the extended signed permutation");
        events.Should().BeInRange(0, nMarkers + 1, "[INV-4] breakpoint count ∈ [0, n+1]");
        if (permutation == RearrPermutation.Identity)
            events.Should().Be(0, "[INV-1] identical order → no breakpoints");
    }

    /// <summary>
    /// Interaction witness (permutation axis): a reversed gene order introduces breakpoints relative to the
    /// identity, while the identity order produces none. Source: Hunter Lecture 16.
    /// </summary>
    [Test]
    public void DetectRearrangements_ReversedOrder_HasBreakpoints()
    {
        int n = 4;
        var genome1 = new List<ComparativeGenomics.Gene>();
        var genome2 = new List<ComparativeGenomics.Gene>();
        var map = new Dictionary<string, string>();
        for (int i = 0; i < n; i++)
            genome1.Add(new ComparativeGenomics.Gene($"G1_{i}", "G1", i * 100, i * 100 + 50, '+'));
        int[] reversed = BuildPermutation(n, RearrPermutation.Reversed);
        for (int p = 0; p < n; p++)
            genome2.Add(new ComparativeGenomics.Gene($"G2_{p}", "G2", p * 100, p * 100 + 50, '+'));
        for (int i = 0; i < n; i++)
            map[$"G1_{i}"] = $"G2_{Array.IndexOf(reversed, i)}";

        ComparativeGenomics.DetectRearrangements(genome1, genome2, map).Should().NotBeEmpty("a reversal breaks adjacencies");
    }

    /// <summary>Witness (INV: &lt; 2 markers): a single orthologous marker has no internal adjacency → no events.</summary>
    [Test]
    public void DetectRearrangements_SingleMarker_HasNoEvents()
    {
        var genome1 = new[] { new ComparativeGenomics.Gene("G1_0", "G1", 0, 50, '+') };
        var genome2 = new[] { new ComparativeGenomics.Gene("G2_0", "G2", 0, 50, '+') };
        var map = new Dictionary<string, string> { ["G1_0"] = "G2_0" };

        ComparativeGenomics.DetectRearrangements(genome1, genome2, map).Should().BeEmpty();
    }

    private static int[] BuildPermutation(int n, RearrPermutation type)
    {
        var perm = new int[n];
        for (int p = 0; p < n; p++)
            perm[p] = type switch
            {
                RearrPermutation.Identity => p,
                RearrPermutation.Reversed => n - 1 - p,
                RearrPermutation.Rotated => (p + 1) % n,
                _ => throw new ArgumentOutOfRangeException(nameof(type)),
            };
        return perm;
    }

    private static int CountBreakpoints(int[] relabelled)
    {
        int n = relabelled.Length, prev = 0, count = 0;
        for (int i = 0; i <= n; i++)
        {
            int curr = i < n ? relabelled[i] : n + 1;
            if (curr != prev + 1) count++;
            prev = curr;
        }
        return count;
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-REVERSAL-001 — Reversal distance (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 138.
    // Spec: tests/TestSpecs/COMPGEN-REVERSAL-001.md (ComparativeGenomics.CalculateReversalDistance).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Source of truth: the definition (fewest reversals), computed by breadth-first search.
    //
    // Checklist axes nGenes(3) × nReversals(3) map onto the real knobs: permutation length n ∈ {4,6,8};
    // number of reversals applied to build permutation1 from the identity r ∈ {0,1,2}. Grid = 3 × 3 = 9.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (length, applied-reversal count) the reversal distance equals the breadth-first shortest
    /// path, never exceeds the reversals applied, is symmetric, and is 0 for the identity.
    /// </summary>
    [Test, Combinatorial]
    public void CalculateReversalDistance_LengthReversalGrid_MatchesBreadthFirstSearch(
        [Values(4, 6, 8)] int nGenes,
        [Values(0, 1, 2)] int nReversals)
    {
        int[] identity = Enumerable.Range(0, nGenes).ToArray();
        int[] permuted = ApplyReversals(identity, nReversals);

        int expected = GroundTruthReversalDistance(permuted, identity);
        int distance = ComparativeGenomics.CalculateReversalDistance(permuted, identity);

        distance.Should().Be(expected, "shortest reversal path");
        distance.Should().BeGreaterThanOrEqualTo(0, "[INV-2] distance ≥ 0");
        distance.Should().BeLessThanOrEqualTo(nReversals, "[INV-5] the distance never exceeds the reversals applied");
        ComparativeGenomics.CalculateReversalDistance(identity, permuted).Should().Be(distance, "[INV-3] symmetric");
        if (nReversals == 0)
            distance.Should().Be(0, "[INV-1] d(π, π) = 0");
    }

    /// <summary>
    /// Interaction witness (reversal axis): a single whole-permutation reversal of the identity has reversal
    /// distance 1 (one reversal restores it). Source: Bafna & Pevzner (1998).
    /// </summary>
    [Test]
    public void CalculateReversalDistance_FullReversal_IsOne()
    {
        int[] identity = { 0, 1, 2, 3, 4, 5 };
        int[] reversed = identity.Reverse().ToArray();

        ComparativeGenomics.CalculateReversalDistance(reversed, identity).Should().Be(1, "one reversal restores the identity");
    }

    /// <summary>Witness: permutations of different length throw.</summary>
    [Test]
    public void CalculateReversalDistance_LengthMismatch_Throws()
    {
        Assert.Throws<ArgumentException>(() =>
            ComparativeGenomics.CalculateReversalDistance(new[] { 0, 1, 2 }, new[] { 0, 1 }));
    }

    private static int[] ApplyReversals(int[] identity, int reversals)
    {
        var p = (int[])identity.Clone();
        int n = p.Length;
        for (int k = 0; k < reversals; k++)
        {
            // Deterministic distinct reversals: reverse the suffix starting at position k.
            int lo = k % (n - 1), hi = n - 1;
            while (lo < hi) { (p[lo], p[hi]) = (p[hi], p[lo]); lo++; hi--; }
        }
        return p;
    }

    /// <summary>Shortest reversal path by breadth-first search (the definition of the distance).</summary>
    private static int GroundTruthReversalDistance(IReadOnlyList<int> p1, IReadOnlyList<int> p2)
    {
        string goal = string.Join(',', p2);
        var seen = new HashSet<string> { string.Join(',', p1) };
        var frontier = new List<int[]> { p1.ToArray() };
        int d = 0;
        while (true)
        {
            var next = new List<int[]>();
            foreach (var order in frontier)
            {
                if (string.Join(',', order) == goal)
                    return d;

                for (int i = 0; i < order.Length; i++)
                {
                    for (int j = i + 1; j < order.Length; j++)
                    {
                        var reversed = (int[])order.Clone();
                        Array.Reverse(reversed, i, j - i + 1);
                        if (seen.Add(string.Join(',', reversed)))
                            next.Add(reversed);
                    }
                }
            }

            frontier = next;
            d++;
        }
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Unit: COMPGEN-SYNTENY-001 — Syntenic block detection (MCScanX) (Comparative)
    // Checklist: docs/checklists/09_COMBINATORIAL_TESTING.md, row 139.
    // Spec: tests/TestSpecs/COMPGEN-SYNTENY-001.md (ComparativeGenomics.FindSyntenicBlocks).
    // ADVANCED_TESTING_CHECKLIST.md §10.
    //
    // Sources: MCScanX reference (dagchainer.cc) — chains scored count·50 − gaps, kept iff score ≥
    // 50·minAnchors (-s); a pair extends a chain iff intervening genes ≤ maxGap (-m). The E-value test is
    // opened (maxEValue = ∞) so the grid isolates these gates.
    //
    // Axes: anchor count ∈ {3,6,10}, minAnchors ∈ {2,5,8}, maxGap ∈ {0,1,25}. Anchors are placed two
    // genes apart in genome 2 (one intervening gene) so all three axes gate. Grid = 27 cells, each
    // reproduced with the compiled MCScanX program.
    // ═══════════════════════════════════════════════════════════════════════

    /// <summary>
    /// For every (anchor count, minAnchors, maxGap) the number of reported syntenic blocks matches the
    /// MCScanX gate (gap survival × score ≥ 50·minAnchors), and every block satisfies the size and
    /// coordinate invariants.
    /// </summary>
    [Test, Combinatorial]
    public void FindSyntenicBlocks_AnchorsMinSizeMaxGapGrid_MatchesMcScanXGate(
        [Values(3, 6, 10)] int nAnchors,
        [Values(2, 5, 8)] int minAnchors,
        [Values(0, 1, 25)] int maxGap)
    {
        var (genome1, genome2, map) = BuildSyntenyGenomes(nAnchors, inverted: false);

        // Anchors are 2 apart (1 intervening gene) → chain survives iff maxGap ≥ 1; a forward chain of n
        // anchors scores 50·n − (n−1).
        bool gapOk = maxGap >= 1;
        int score = 50 * nAnchors - (nAnchors - 1);
        bool reported = gapOk && nAnchors >= minAnchors && score >= 50 * minAnchors;
        int expectedBlocks = reported ? 1 : 0;

        var blocks = ComparativeGenomics.FindSyntenicBlocks(
            genome1, genome2, map, minAnchors, maxGap, double.PositiveInfinity).ToList();

        blocks.Should().HaveCount(expectedBlocks, "block reported iff gap-survived and score ≥ 50·minAnchors");
        blocks.Should().OnlyContain(b => b.GeneCount >= minAnchors, "[INV-1] block size ≥ minAnchors");
        blocks.Should().OnlyContain(b => b.Start1 <= b.End1 && b.Start2 <= b.End2, "[INV-5] valid coordinates");
        if (reported)
        {
            blocks[0].GeneCount.Should().Be(nAnchors);
            blocks[0].IsInverted.Should().BeFalse("forward collinear anchors");
        }
    }

    /// <summary>
    /// Interaction witness (INV-4 inverted block): anchors whose genome-2 order decreases form an inverted
    /// syntenic block. Source: Wang et al. (2012) (both transcriptional directions).
    /// </summary>
    [Test]
    public void FindSyntenicBlocks_DecreasingGenome2Order_IsInverted()
    {
        var (genome1, genome2, map) = BuildSyntenyGenomes(10, inverted: true);

        var blocks = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, map, minAnchors: 5, maxGap: 3).ToList();

        blocks.Should().ContainSingle().Which.IsInverted.Should().BeTrue("decreasing genome-2 order → inverted");
    }

    /// <summary>Witness (INV-7): empty genomes / no anchors yield no blocks (no exception).</summary>
    [Test]
    public void FindSyntenicBlocks_NoGenes_IsEmpty()
    {
        ComparativeGenomics.FindSyntenicBlocks(
            Array.Empty<ComparativeGenomics.Gene>(), Array.Empty<ComparativeGenomics.Gene>(),
            new Dictionary<string, string>()).Should().BeEmpty();
    }

    /// <summary>
    /// Builds two genomes and an anchor map where genome-1 gene i maps to genome-2 position 2·i (forward) or
    /// 2·(n−1−i) (inverted) — one intervening gene between consecutive anchors.
    /// </summary>
    private static (List<ComparativeGenomics.Gene> g1, List<ComparativeGenomics.Gene> g2, Dictionary<string, string> map)
        BuildSyntenyGenomes(int nAnchors, bool inverted)
    {
        var g1 = new List<ComparativeGenomics.Gene>();
        var g2 = new List<ComparativeGenomics.Gene>();
        var map = new Dictionary<string, string>();
        for (int i = 0; i < nAnchors; i++)
            g1.Add(new ComparativeGenomics.Gene($"G1_{i}", "G1", i * 100, i * 100 + 50, '+'));
        for (int p = 0; p < 2 * nAnchors; p++)
            g2.Add(new ComparativeGenomics.Gene($"G2_{p}", "G2", p * 100, p * 100 + 50, '+'));
        for (int i = 0; i < nAnchors; i++)
        {
            int pos2 = inverted ? 2 * (nAnchors - 1 - i) : 2 * i;
            map[$"G1_{i}"] = $"G2_{pos2}";
        }
        return (g1, g2, map);
    }

    // ───────────────────────────────────────────────────────────────────────
    // Helpers — engineered constructs + independent ANIb ground truth
    // ───────────────────────────────────────────────────────────────────────

    private static string Repeat(string pattern, int length)
    {
        var chars = new char[length];
        for (int i = 0; i < length; i++) chars[i] = pattern[i % pattern.Length];
        return new string(chars);
    }


    private static string ReverseComplement(string dna)
    {
        var chars = new char[dna.Length];
        for (int i = 0; i < dna.Length; i++)
        {
            char c = dna[dna.Length - 1 - i];
            chars[i] = c switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C', _ => c };
        }
        return new string(chars);
    }

    private static HashSet<(int, int)> BruteForceDotPlot(string s1, string s2, int wordSize)
    {
        var set = new HashSet<(int, int)>();
        string a = s1.ToUpperInvariant(), b = s2.ToUpperInvariant();
        for (int i = 0; i + wordSize <= a.Length; i++)
        {
            string word = a.Substring(i, wordSize);
            for (int j = 0; j + wordSize <= b.Length; j++)
                if (b.Substring(j, wordSize) == word) set.Add((i, j));
        }
        return set;
    }


    /// <summary>Builds genomes (Gene lists) and the shared gene→group map from per-genome ortholog-group label arrays.</summary>
    private static (List<IReadOnlyList<ComparativeGenomics.Gene>> genomes, Dictionary<string, string> map)
        BuildGenomes(IReadOnlyList<string[]> labelSets)
    {
        var genomes = new List<IReadOnlyList<ComparativeGenomics.Gene>>();
        var map = new Dictionary<string, string>();
        for (int g = 0; g < labelSets.Count; g++)
        {
            string genomeId = $"G{g}";
            var genes = new List<ComparativeGenomics.Gene>();
            for (int i = 0; i < labelSets[g].Length; i++)
            {
                string geneId = $"{genomeId}_{i}";
                genes.Add(new ComparativeGenomics.Gene(geneId, genomeId, i * 100, i * 100 + 50, '+'));
                map[geneId] = labelSets[g][i];
            }
            genomes.Add(genes);
        }
        return (genomes, map);
    }

    /// <summary>
    /// Brute-force common intervals (Bui-Xuan et al. 2013, Def. 1): every label set that occupies a
    /// contiguous, foreign-free window in EVERY genome, filtered to size ≥ max(minSize, 2). Returns the
    /// canonical sorted-joined keys.
    /// </summary>
    private static HashSet<string> BruteForceCommonIntervals(IReadOnlyList<string[]> genomes, int minSize)
    {
        int effectiveMin = Math.Max(minSize, 2);
        var result = new HashSet<string>(StringComparer.Ordinal);
        string[] g0 = genomes[0];

        for (int start = 0; start < g0.Length; start++)
        {
            var set = new SortedSet<string>(StringComparer.Ordinal);
            for (int end = start; end < g0.Length; end++)
            {
                set.Add(g0[end]);
                if (set.Count < effectiveMin) continue;
                if (IsCommonInterval(set, genomes))
                    result.Add(string.Join(",", set));
            }
        }
        return result;
    }

    private static bool IsCommonInterval(SortedSet<string> set, IReadOnlyList<string[]> genomes)
    {
        foreach (string[] genome in genomes)
        {
            int min = int.MaxValue, max = int.MinValue, found = 0;
            for (int i = 0; i < genome.Length; i++)
            {
                if (set.Contains(genome[i]))
                {
                    min = Math.Min(min, i);
                    max = Math.Max(max, i);
                    found++;
                }
            }
            if (found != set.Count) return false;           // a member is missing from this genome
            if (max - min + 1 != set.Count) return false;    // a foreign group sits inside the window
        }
        return true;
    }


    /// <summary>Builds a low-repeat DNA sequence so that the best ungapped placement is at the aligned offset.</summary>
    private static string BuildVariedDna(int length)
    {
        var chars = new char[length];
        for (int i = 0; i < length; i++)
            chars[i] = Bases[(i * 7 + (i / 4) * 3 + 1) % 4];
        return new string(chars);
    }

    /// <summary>Linear congruential generator DNA (seed 11).</summary>
    private static string BuildRandomDna(int length)
    {
        uint x = 11;
        var chars = new char[length];
        for (int i = 0; i < length; i++)
        {
            x = unchecked(x * 1103515245u + 12345u) & 0x7FFFFFFF;
            chars[i] = Bases[(int)((x >> 16) & 3)];
        }
        return new string(chars);
    }

    /// <summary>Substitutes every (1/divergence)-th base, starting half a stride in; 0 returns the input.</summary>
    private static string MutateAtDensity(string sequence, double divergence)
    {
        if (divergence <= 0.0) return sequence;
        int stride = (int)Math.Round(1.0 / divergence);
        var chars = sequence.ToCharArray();
        for (int i = stride / 2; i < chars.Length; i += stride)
            chars[i] = Bases[(Bases.IndexOf(chars[i]) + 1) % 4];
        return new string(chars);
    }

    /// <summary>Independent ground truth for substitution-only pairs: best +2/−3 segment per fragment.</summary>
    private static double GroundTruthAni(string query, string reference, int fragLen, double minId, double minFrac)
    {
        var identities = new List<double>();
        for (int start = 0; start < query.Length; start += fragLen)
        {
            int length = Math.Min(fragLen, query.Length - start);
            int best = 0, bestMatches = 0, bestColumns = 0, score = 0, matches = 0, columns = 0;
            for (int k = start; k < start + length; k++)
            {
                bool same = query[k] == reference[k];
                score += same ? 2 : -3;
                matches += same ? 1 : 0;
                columns++;
                if (score <= 0) { score = 0; matches = 0; columns = 0; }
                if (score > best) { best = score; bestMatches = matches; bestColumns = columns; }
            }

            if (bestMatches / (double)length > minId && bestColumns / (double)length >= minFrac)
                identities.Add(bestMatches / (double)bestColumns);
        }

        return identities.Count > 0 ? identities.Average() : 0.0;
    }

    private static (double identity, double alignableFraction) BestUngappedMatch(string fragment, string reference)
    {
        int fragLen = fragment.Length;
        if (reference.Length < fragLen) return (0.0, 0.0);

        int best = 0;
        for (int offset = 0; offset + fragLen <= reference.Length; offset++)
        {
            int matches = 0;
            for (int k = 0; k < fragLen; k++)
                if (fragment[k] == reference[offset + k]) matches++;
            if (matches > best) best = matches;
        }
        return (Math.Min((double)best / fragLen, 1.0), 1.0);
    }
}
