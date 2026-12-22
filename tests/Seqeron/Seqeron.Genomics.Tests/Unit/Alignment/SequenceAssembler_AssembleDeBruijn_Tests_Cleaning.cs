// Continuation of SequenceAssembler_AssembleDeBruijn_Tests.cs (R16-WP19 C4 file split: Velvet graph cleaning and bubble removal regions, unchanged).
namespace Seqeron.Genomics.Tests.Unit.Alignment;

public partial class SequenceAssembler_AssembleDeBruijn_Tests
{
    #region Velvet graph cleaning (A2-1 coverage cut-off, A2-2 tip clipping)

    // Sources: Velvet 1.2.10 (dzerbino/velvet) src/concatenatedPreGraph.c isEligibleTip/clipTips_pg, src/correctedGraph.c
    // getTipLength/clipTipsHard, src/graphStats.c removeLowCoverageNodesAndDenounceDubiousReads/estimated_cov, src/run2.c
    // (pipeline order); Zerbino & Birney (2008). Oracle: tools/review/oracles/B10/wp5_oracle.py (literal transcription,
    // node-centric unitigs, bidirected twins); the values below are the oracle's, the C# side agrees on 1200 random cases
    // (3 seeds x 400, see ASSEMBLY-DBG-001-Evidence.md "R1-WP5").

    // 50-nt repeat-free genome (no shared 6-mer between it and its reverse complement) read at k = 7.
    private const string TipGenome = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCA";

    // Two reads cover the genome at 2x; the third carries a substitution at its last base (TipGenome[..29] + 'C'),
    // i.e. one erroneous k-mer hanging off the genome (a tip of length 1 < 2k).
    private static readonly string[] TipReads =
    {
        "GCTAAAGACAATTACATAACATACACGTCAGCACGA", "GCTAAAGACAATTACATAACATACACGTCAGCACGA",
        "CATAACATACACGTCAGCACGAAACTTGTTGGCCCA", "CATAACATACACGTCAGCACGAAACTTGTTGGCCCA",
        "GCTAAAGACAATTACATAACATACACGTCC",
    };

    [Test]
    public void AssembleDeBruijn_TipClipping_IsOnByDefault_AndRemovesTheErroneousTip()
    {
        var clipped = DbgOverlap(TipReads, K(7));
        var unclipped = DbgOverlap(TipReads, K(7), includeReverseComplement: true, clipTips: false, removeBubbles: false);

        Assert.Multiple(() =>
        {
            Assert.That(clipped.Contigs, Is.EqualTo(new[] { TipGenome }), "Velvet clipTips: the erroneous k-mer is clipped, the genome is one contig.");
            Assert.That(unclipped.Contigs, Is.EqualTo(new[]
            {
                "CACGTCAGCACGAAACTTGTTGGCCCA", "CACGTCC", "GACGTGTATGTTATGTAATTGTCTTTAGC",
            }), "Without cleaning the tip forks the unitig graph (BA3M contigs).");
            Assert.That(clipped.AssembledReads, Is.EqualTo(5), "the erroneous read still has genome k-mers in the contig (Velvet usedReads)");
        });
    }

    [Test]
    public void AssembleDeBruijn_TipClipping_SingleStrandModel()
    {
        // Same genome, forward strand only: the oracle (rc = false) gives the genome as one contig.
        var clipped = DbgOverlap(TipReads, K(7), includeReverseComplement: false);
        Assert.That(clipped.Contigs, Is.EqualTo(new[] { TipGenome }));
    }

    [Test]
    public void AssembleDeBruijn_MinTipLength_IsInKmers_AndALengthEqualToTheCutoffIsNotATip()
    {
        // Velvet: a chain is a tip when its length (in k-mers) is < 2k; the erroneous tail is 1 k-mer.
        var atLength = DbgOverlap(TipReads, K(7), true, clipTips: true, minTipLength: 1);
        var above = DbgOverlap(TipReads, K(7), true, clipTips: true, minTipLength: 2);
        var zeroIsTwoK = DbgOverlap(TipReads, K(7), true, clipTips: true, minTipLength: 0);

        Assert.Multiple(() =>
        {
            Assert.That(atLength.Contigs.Count, Is.EqualTo(3), "1 < 1 is false: the tip stays");
            Assert.That(above.Contigs, Is.EqualTo(new[] { TipGenome }));
            Assert.That(zeroIsTwoK.Contigs, Is.EqualTo(new[] { TipGenome }));
        });
    }

    [Test]
    public void AssembleDeBruijn_IsolatedSnippetShorterThanTwoK_IsRemoved_UnlessItsLengthReachesTheCutoff()
    {
        // Velvet isEligibleTip: "If isolated snippet" (the dead-end walk reaches no junction) -> removed when < 2k k-mers.
        // The 12-nt read TTTCCTCATGCA shares no 6-mer with the genome or its reverse complement: 6 k-mers at k = 7.
        string[] reads = { TipGenome, TipGenome, "TTTCCTCATGCA" };
        var byDefault = DbgOverlap(reads, K(7));
        var cutoff7 = DbgOverlap(reads, K(7), true, minTipLength: 7);
        var cutoff6 = DbgOverlap(reads, K(7), true, minTipLength: 6);
        var unclipped = DbgOverlap(reads, K(7), true, clipTips: false, removeBubbles: false);

        Assert.Multiple(() =>
        {
            Assert.That(byDefault.Contigs, Is.EqualTo(new[] { TipGenome }));
            Assert.That(cutoff7.Contigs, Is.EqualTo(new[] { TipGenome }), "6 < 7");
            Assert.That(cutoff6.Contigs, Is.EqualTo(new[] { TipGenome, "TGCATGAGGAAA" }), "6 < 6 is false");
            Assert.That(unclipped.Contigs, Is.EqualTo(new[] { TipGenome, "TGCATGAGGAAA" }));
            Assert.That(byDefault.AssembledReads, Is.EqualTo(2));
        });
    }

    [Test]
    public void AssembleDeBruijn_TipClipping_CleanReadsAreUnchanged()
    {
        // Error-free reads of a repeat-free genome have no tips: clipping changes nothing.
        string[] reads = { TipGenome[..36], TipGenome[14..] };
        Assert.That(DbgOverlap(reads, K(7)).Contigs,
            Is.EqualTo(DbgOverlap(reads, K(7), true, clipTips: false, removeBubbles: false).Contigs));
    }

    // Velvet: getTotalCoverage / getNodeLength is an integer division of two int64 values compared with the double cut-off.
    // Single strand, k = 3: unitig ACGT = k-mers ACG (4 reads) + CGT (3): coverage 7, length 2 -> quotient 3.
    [TestCase(3.5, new[] { "GCATTAGC", "GGC" })]
    [TestCase(3.0, new[] { "ACGT", "GCATTAGC", "GGC" })]
    [TestCase(0.0, new[] { "ACGT", "GCATTAGC", "GGC" })]
    public void AssembleDeBruijn_CoverageCutoff_UsesTheIntegerQuotient(double cutoff, string[] expected)
    {
        string[] reads = { "ACGT", "ACGT", "ACGT", "ACG", "GGCATTAGC", "GGCATTAGC", "GGCATTAGC", "GGCATTAGC", "GGCATTAGC" };
        var result = DbgOverlap(reads, K(3), includeReverseComplement: false, clipTips: false, removeBubbles: false, coverageCutoff: cutoff);
        Assert.That(result.Contigs, Is.EqualTo(expected));
    }

    [Test]
    public void AssembleDeBruijn_CoverageCutoff_CountsBothStrandsOfADoubleStrandedRead()
    {
        // Velvet node coverage = k-mer occurrences of either strand (a node and its twin share it): the 3 occurrences
        // (2 forward + 1 reverse complement) of every k-mer give quotient 3.
        string[] reads = { TipGenome, TipGenome, "TGGGCCAACAAGTTTCGTGCTGACGTGTATGTTATGTAATTGTCTTTAGC" };
        string rc = "TGGGCCAACAAGTTTCGTGCTGACGTGTATGTTATGTAATTGTCTTTAGC";
        Assert.That(rc, Is.EqualTo(ReverseComplementOf(TipGenome)));
        var at3 = DbgOverlap(reads, K(7), true, clipTips: false, removeBubbles: false, coverageCutoff: 3);
        var at35 = DbgOverlap(reads, K(7), true, clipTips: false, removeBubbles: false, coverageCutoff: 3.5);
        Assert.Multiple(() =>
        {
            Assert.That(at3.Contigs, Is.EqualTo(new[] { TipGenome }));
            Assert.That(at35.Contigs, Is.Empty);
        });
    }

    private static string ReverseComplementOf(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    [Test]
    public void AssembleDeBruijn_AutoCoverageCutoff_IsHalfTheLengthWeightedMedianCoverage()
    {
        // Velvet estimated_cov: unitigs GAATTCAGGTCCAC (11 k-mers, coverage 3 each), ACATG and GCTGG (2 k-mers, coverage 1):
        // total length 15, half = 7: sorted by coverage B(2) C(4) A(15 >= 7) -> median 3.0 -> cut-off 1.5. An unweighted
        // median over the three nodes is 1 (cut-off 0.5) and would keep B and C.
        string[] reads = { "GAATTCAGGTCCAC", "GAATTCAGGTCCAC", "GAATTCAGGTCCAC", "ACATG", "GCTGG" };
        var auto = DbgOverlap(reads, K(4), false, clipTips: false, removeBubbles: false, autoCoverageCutoff: true);
        var explicitCutoff = DbgOverlap(reads, K(4), false, clipTips: false, removeBubbles: false, coverageCutoff: 1.5);
        var off = DbgOverlap(reads, K(4), false, clipTips: false, removeBubbles: false);
        var explicitWins = DbgOverlap(reads, K(4), false, clipTips: false, removeBubbles: false, coverageCutoff: 0.5, autoCoverageCutoff: true);

        Assert.Multiple(() =>
        {
            Assert.That(auto.Contigs, Is.EqualTo(new[] { "GAATTCAGGTCCAC" }));
            Assert.That(explicitCutoff.Contigs, Is.EqualTo(auto.Contigs));
            Assert.That(off.Contigs, Is.EqualTo(new[] { "ACATG", "GAATTCAGGTCCAC", "GCTGG" }));
            Assert.That(explicitWins.Contigs, Is.EqualTo(off.Contigs), "an explicit cut-off > 0 overrides auto (run2.c: coverageCutoff < 0 && estimateCutoff)");
            Assert.That(auto.AssembledReads, Is.EqualTo(3));
        });
    }

    [Test]
    public void AssembleDeBruijn_CoverageCutoff_RemovesTheLowCoverageBranchThenTheJoinedUnitigsMerge()
    {
        // The error read forks the genome with a 7-k-mer dead-end branch (ACCTGAG after position 24). With clipping off only
        // the coverage rule can remove it: genome coverage 2 per k-mer (read x2), branch coverage 1; cut-off 1.5 removes the
        // branch unitig and the surviving halves concatenate into the genome (Velvet re-concatenates, second pass).
        string errorRead = TipGenome[..24] + "ACCTGAG";
        string[] reads = { TipGenome, TipGenome, errorRead };
        var withTail = DbgOverlap(reads, K(7), false, clipTips: false, removeBubbles: false);
        var cut = DbgOverlap(reads, K(7), false, clipTips: false, removeBubbles: false, coverageCutoff: 1.5);

        Assert.Multiple(() =>
        {
            Assert.That(withTail.Contigs, Is.EqualTo(new[]
            {
                "ATACACCTGAG", "ATACACGTCAGCACGAAACTTGTTGGCCCA", "GCTAAAGACAATTACATAACATACAC",
            }));
            Assert.That(cut.Contigs, Is.EqualTo(new[] { TipGenome }));
        });
    }

    [Test]
    public void AssembleDeBruijn_InvalidCleaningParameters_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => DbgOverlap(TipReads, K(7), true, minTipLength: -1),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => DbgOverlap(TipReads, K(7), true, coverageCutoff: -1),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => DbgOverlap(TipReads, K(7), true, coverageCutoff: double.NaN),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    [Test]
    public void AssembleDeBruijn_Cleaning_SelfComplementaryUnitig_IsTwoTwinNodesJoinedByAHairpinArc()
    {
        // GCTTGACATCGATGTCAAGC is its own reverse complement (k = 7): its unitig passes the self-complementary 6-mer vertex
        // ATCGAT; Velvet never concatenates across a hairpin arc (concatenatePreGraph_pg skips
        // isLoop_pg), so it is two twin nodes of 7 k-mers each; as an isolated snippet the walk sums 7 + 7 = 14 k-mers
        // (Velvet isEligibleTip), so it is a tip below a cut-off of 15 and not at 14 (and 14 is the default 2k).
        string[] reads = { "TTGACATCGATGTCAAGC", "TTGACATCGATGTCAAGC" };
        string[] palindrome = { "GCTTGACATCGATGTCAAGC" };
        Assert.Multiple(() =>
        {
            Assert.That(DbgOverlap(reads, K(7)).Contigs, Is.EqualTo(palindrome), "wp5_oracle.py");
            Assert.That(DbgOverlap(reads, K(7), true, clipTips: false, removeBubbles: false).Contigs, Is.EqualTo(palindrome));
            Assert.That(DbgOverlap(reads, K(7), true, minTipLength: 14).Contigs, Is.EqualTo(palindrome));
            Assert.That(DbgOverlap(reads, K(7), true, minTipLength: 15).Contigs, Is.Empty);
        });
    }

    // Pinned random cases of wp5_oracle.py (seeds 1-3): reads, k, double strand, min contig length, clipTips, cut-off, auto,
    // expected contigs (as reported: strand pairs once, ordinally smaller), expected assembled reads.
    private static readonly object[][] OracleCases =
    {
        new object[] { new[] { "CTACAGCTCGCTAC", "AGCTCTACAGCTCG", "GCTCTACAGCTCGC", "TCGCTACTGCAGAC", "GCTCGCTACTGCAG", "CTCGCTACTGCAGA", "GTAGAGCTTGGGAT", "CAACGATCCCAAGC", "CTACAGCTCGCTAC" }, 5, true, 1, true, 4.5d, true, new[] { "GTAGCGAGCTCGCTAC" }, 8 },
        new object[] { new[] { "ACTTTACA", "CGGTCTTTGGG", "TAGAG", "AAGTAC", "GAATCC", "AGGACTATTCCATCG", "CTGGGACG" }, 3, false, 3, true, 2d, true, new[] { "GGACTT", "GGG", "TTT" }, 4 },
        new object[] { new[] { "GTGT", "TAAATCTTCTATG", "GTCGACTT", "GCAGAATCTCCTAAG", "GAGTATCG", "AGCACACCGTCCAG", "GTTTCCA" }, 3, true, 3, true, 3d, false, new[] { "GAAGA", "GATC", "TCGA" }, 5 },
        new object[] { new[] { "AATTCTTGTCAGACGCC", "AGTTCTTGTCAGACGCC", "TTATCGGCGTCTGACAA", "TCAGACGCCGATAAGCC", "TGTCAGACGCCGATCAG", "CTGGCTTATCGGCGTCT", "TCTGGCTTATCAGCGTC", "CAGACGCCGATAAGCCA", "TTGTCAGACGCCGATAA", "TGTCAGACGCGGATAAG" }, 9, false, 1, true, 1.5d, false, new[] { "AGTTCTTGTCAGACGCCGATAAGCCA" }, 7 },
        new object[] { new[] { "TTTCGCTAGCCCCCACT", "CCTCACTGCAGACCATC", "TGGTCTGCAGTGGGGGC", "TTCGCTAGCCCCCACTG", "CAGTGGGGGCTAGCGAA", "CCCCCGCTGCAGACCAT", "AGCCCCCACTGCAGACC", "GCCCCCACTGCAGACCA" }, 5, true, 1, true, 0d, true, new[] { "CCCCACTGCAGTGGGG", "CCCCC", "GGGGCTAGCCCC" }, 8 },
        new object[] { new[] { "CGGAATTGGCCA", "AACCGACG", "TGTTAGTTAGAGT", "ATGTTTCCGCT", "GACAACATG", "TCGCAGAAAATCGG", "GACGGATGTGCGAGTA", "CCATGGAAGTTTTAG" }, 7, true, 1, true, 0d, false, new[] { "CTAAAACTTCCATGGAAGTTTTAG" }, 1 },
        new object[] { new[] { "GGTGCGGCTCGCCCGG", "GCCTCTTACT", "TCCGGGCCATCGGGT", "GTCTG", "CGCGTTGG" }, 5, false, 5, true, 0d, false, new[] { "CGGGCCATCGGG", "GGTGCGGCTCGCCCGGG" }, 2 },
        new object[] { new[] { "CACATTCAGGTAAAGC", "TGATCCTTGCACAAAG", "AGCTGTACCTGAATGT", "TTTGTGCACGGATCAG", "CTGATCCTTGCACAAA", "TTCAGGTAAAGCTTTG", "AAGCTTTGTGCAAGGA", "TTCAGGTAAAGCTTTG" }, 7, true, 7, false, 2.5d, true, new[] { "AAAGCTTT" }, 3 },
        new object[] { new[] { "AGCACGTCCCAATCC", "ACGTGCTGGCAACGT", "TACGTTGCCAGCACG", "TGCCAGCACGTCCCA", "CGTCCCAATCCGTGG", "AATTACGTTGCCAGC", "ATTACGTTGCCAGCA", "CCAATTACGTTGCCA", "CGTGCTGGCAACGTA", "GATTACGTTGCCAGC" }, 7, false, 1, false, 1.5d, true, new[] { "ATTACGTTGCCAGCACGTCCCAATCCGTGG" }, 8 },
        new object[] { new[] { "GTTAAT", "ATAAGC", "TTATCCGGGATGGAGAG", "CCAAAAG", "GTCGGACCGT", "ACACTAAAGCTGGCAA", "TGGAACTCGTAAGGAG", "TCTAATTCTGCCACT" }, 5, true, 5, false, 2d, false, new[] { "TGCCA" }, 2 },
        new object[] { new[] { "CATGTGAAAATGATCACTG", "AATGATCACTGTACCTATT", "ATCGAATAGGTACAGTGAT", "CATGTGAAAATGATCACTG", "AATAGGTACAGTGATCATT", "CATGTGAAAATGATCACTG", "AAAATGATCACTGTCCCTA", "ATCACTGTACCTATTCGAT" }, 5, false, 10, false, 2d, false, new[] { "GTGAAAATGAT", "TGATCACTGTAC" }, 7 },
        new object[] { new[] { "CGAACATCTGGTAACGAT", "CCACGGGTCCCAGCCATC", "TAATATCTGATCCTCGA", "AAAGGGATATAAAGA" }, 7, true, 14, false, 0d, true, new[] { "AAAGGGATATAAAGA", "ATCGTTACCAGATGTTCG", "CCACGGGTCCCAGCCATC", "TAATATCTGATCCTCGA" }, 4 },
        new object[] { new[] { "TTGTCTAATGATGA" }, 7, false, 7, false, 0d, true, new[] { "TTGTCTAATGATGA" }, 1 },
        new object[] { new[] { "GGTAAAGGGTTCTCCATTGGG", "GTAAAGGGTTCTCCATTGGGT", "GTAACCTTACCCAATGGAGAA", "CCAATGGAGAACCCTTTACCG", "GAACCCCTTACCGACACGTCC", "TAAAGGGTTCTCCATTGGGTA", "TAACGTTACCCAATGGAGAAC" }, 9, true, 1, false, 0d, false, new[] { "CGGTAAAGGGTTCTCCATTGGGTAA", "GAACCCCTTACCGACACGTCC", "GTAACCTTACCCAA", "TTGGGTAACGTTACCCAA" }, 7 },
        new object[] { new[] { "ATTTTGAGGTCACGCT", "GGGGTGACGGGCACGC", "ATCTCCGC", "GTTAGGCAGCGGTGCTC", "TGGAGATGGTGCCTGAGTC" }, 7, false, 14, false, 0d, false, new[] { "ATTTTGAGGTCACGCT", "GGGGTGACGGGCACGC", "GTTAGGCAGCGGTGCTC", "TGGAGATGGTGCCTGAGTC" }, 4 },
    };

    [TestCaseSource(nameof(OracleCases))]
    public void AssembleDeBruijn_Cleaning_MatchesVelvetOracle(
        string[] reads, int k, bool doubleStrand, int minContig, bool clipTips, double cutoff, bool auto,
        string[] expected, int expectedAssembled)
    {
        var result = DbgOverlap(reads, K(k, minContig), doubleStrand, clipTips, 0, cutoff, auto, removeBubbles: false);

        Assert.Multiple(() =>
        {
            Assert.That(result.Contigs.OrderBy(c => c, StringComparer.Ordinal), Is.EqualTo(expected.OrderBy(c => c, StringComparer.Ordinal)));
            Assert.That(result.AssembledReads, Is.EqualTo(expectedAssembled));
        });
    }

    #endregion

    #region Bubble removal (Velvet Tour Bus, R1-WP14)

    // Sources: Velvet 1.2.10 (dzerbino/velvet) src/correctedGraph.c correctGraph / tourBus / tourBusArc / comparePaths /
    // extractSequence / compareSequences / cleanUpRedundancy, src/run2.c (-max_branch_length 100, -max_divergence 0.2,
    // -max_gap_count 3; the tour bus always runs, between clipTips_pg and clipTipsHard); Zerbino & Birney (2008),
    // Genome Res 18:821, "Error removal" (bubbles). Oracle: tools/review/oracles/B10/wp14_oracle.py.
    // Genome (60 bp, seed 5 of the oracle script; no repeated 7-mer or self-complementary 6-mer, so the graph is a plain
    // path) and its variant with C -> A at index 30: one SNP bubble, k = 7, both branches 7 k-mers long, the destination
    // unitig 24 k-mers: Velvet compares the two branches (7 characters each, 6 shared; extractSequence stops before the join node;
    // R4-WP8b - the earlier unitig model compared 7 + 24 = 31 characters, 30 shared).
    private const string BubbleGenome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";
    private const string BubbleVariant = "GGATCACAGTCTACACTGCTCACTCCAACCACGGCCCCTGAGTCCGAGGAGAGGGTGCTT";

    private static string[] Tiles(string s, int length = 24, int step = 6)
    {
        var tiles = new List<string>();
        for (int i = 0; i + length <= s.Length; i += step)
            tiles.Add(s.Substring(i, length));
        tiles.Add(s[^length..]);
        return tiles.ToArray();
    }

    private static string Revc(string s) => ReverseComplementOf(s);

    private static string[] Bubbled(string[] reads, bool removeBubbles = true, int maxLength = 100, double divergence = 0.2, int gaps = 3) =>
        DbgOverlap(reads, K(7), true, removeBubbles: removeBubbles, maxBubbleLength: maxLength,
            maxBubbleDivergence: divergence, maxBubbleGaps: gaps).Contigs.ToArray();

    private static string[] GenomeReadsWithVariant(string variant, int genomeDepth, int variantDepth) =>
        Enumerable.Repeat(Tiles(BubbleGenome), genomeDepth).SelectMany(t => t)
            .Concat(Enumerable.Repeat(Tiles(variant), variantDepth).SelectMany(t => t)).ToArray();

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_IsOnByDefault_AndTheLowerCoverageBranchGoes()
    {
        // Velvet always runs the tour bus; the SNP branch has multiplicity 3 against 9 -> time 7/9 < 7/3: the genome branch is "fast".
        string[] reads = GenomeReadsWithVariant(BubbleVariant, 3, 1);
        var removed = DbgOverlap(reads, K(7));
        var kept = DbgOverlap(reads, K(7), true, removeBubbles: false);
        Assert.Multiple(() =>
        {
            Assert.That(removed.Contigs, Is.EqualTo(new[] { Revc(BubbleGenome) }), "one contig = the error-free genome (reported strand: ordinally smaller)");
            Assert.That(kept.Contigs, Is.EqualTo(new[] { "AAGCACCCTCTCCTCGGACTCAGGGGCCG", "CCAACCACGGCCC", "CCAACCCCGGCCC", "GGATCACAGTCTACACTGCTCACTCCAACC" }),
                "wp14_oracle.py (bubbles off): the shared flanks and the two 13 bp branches");
        });
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_KeepsTheHigherCoverageBranch()
    {
        // Variant 3x, genome 1x: the variant is the fast path, the genome branch is merged into it.
        var contigs = DbgOverlap(GenomeReadsWithVariant(BubbleVariant, 1, 3), K(7)).Contigs;
        Assert.That(contigs, Is.EqualTo(new[] { Revc(BubbleVariant) }));
    }

    [TestCase(6, false)]
    [TestCase(7, true)]
    [TestCase(31, true)]
    [TestCase(100, true)]
    public void AssembleDeBruijn_MaxBubbleLength_BoundsTheSumOfTheNodeLengthsAfterTheOrigin(int maxLength, bool removed)
    {
        // Velvet extractSequence: "seqLength > MAXREADLENGTH" fails; it stops before the terminal marker, so the path is the branch alone (7); the join node (24)
        // is not compared (R4-WP8b: the earlier unitig model counted it, 7 + 24 = 31).
        var contigs = Bubbled(GenomeReadsWithVariant(BubbleVariant, 3, 1), maxLength: maxLength);
        Assert.That(contigs.Length == 1, Is.EqualTo(removed), string.Join(",", contigs));
    }

    [TestCase(0.14, false)]  // 1 - 6/7 = 0.1429 > 0.14 (the branches are 7 characters, the join node is not compared; the unitig model had 1 - 30/31)
    [TestCase(0.15, true)]
    [TestCase(0.2, true)]
    [TestCase(0.0, false)]
    public void AssembleDeBruijn_MaxBubbleDivergence_IsOneMinusLcsOverTheLongerBranch(double divergence, bool removed)
    {
        var contigs = Bubbled(GenomeReadsWithVariant(BubbleVariant, 3, 1), divergence: divergence);
        Assert.That(contigs.Length == 1, Is.EqualTo(removed), string.Join(",", contigs));
    }

    [TestCase(0, false)]  // LCS 6 < 7 - 0
    [TestCase(1, true)]   // LCS 6 >= 7 - 1
    [TestCase(3, true)]
    public void AssembleDeBruijn_MaxBubbleGaps_RequiresTheLcsToBeWithinTheGapAllowance(int gaps, bool removed)
    {
        var contigs = Bubbled(GenomeReadsWithVariant(BubbleVariant, 3, 1), gaps: gaps);
        Assert.That(contigs.Length == 1, Is.EqualTo(removed), string.Join(",", contigs));
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_ThreeSubstitutionsPassAtThreeGapsAndFailAtTwo()
    {
        // Substitutions at 28, 30 and 32: the k-mers that cover them are 11, so the two branches are 11 characters long and differ in 3, LCS 8 = 11 - 3
        // (gaps 3 -> merged, gaps 2 -> kept); the divergence is 3/11 = 0.273, so with Velvet's default 0.2 the bubble stays (the join node is not compared).
        string variant = BubbleGenome[..28] + "A" + BubbleGenome[29..30] + "A" + BubbleGenome[31..32] + "A" + BubbleGenome[33..];
        string[] reads = GenomeReadsWithVariant(variant, 3, 1);
        Assert.Multiple(() =>
        {
            Assert.That(Bubbled(reads, divergence: 0.28), Is.EqualTo(new[] { Revc(BubbleGenome) }));
            Assert.That(Bubbled(reads, divergence: 0.28, gaps: 2), Has.Length.GreaterThan(1));
            Assert.That(Bubbled(reads), Has.Length.GreaterThan(1), "3/11 > 0.2");
        });
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_SingleBaseDeletionBranch_IsComparedOnlyWhenWithinTheGapAllowanceOfK()
    {
        // Deleting one C of the run at 27-30: only the k-mers around the junction differ, the branches are 4 (genome: CGGC) and 3 (deletion: GGC) characters.
        // correctedGraph.c compareSequences: a branch shorter than the word length (7) is compared only when WORDLENGTH - length <= MAXGAPS; 7 - 3 = 4 > 3 -> not compared,
        // the bubble stays (4 contigs; the earlier unitig model compared branch + join node and merged it). maxBubbleGaps 4 admits the pair (LCS 3 of 4, divergence 0.25):
        // merged only when the divergence limit is raised above 0.25. Independent oracle: tourbus_explicit_oracle.py (same graph, 0 merges at the defaults).
        string variant = BubbleGenome[..30] + BubbleGenome[31..];
        string[] reads = GenomeReadsWithVariant(variant, 3, 1);
        Assert.Multiple(() =>
        {
            Assert.That(Bubbled(reads), Has.Length.EqualTo(4));
            Assert.That(Bubbled(reads, gaps: 4), Has.Length.EqualTo(4), "0.25 > 0.2");
            Assert.That(Bubbled(reads, divergence: 0.3, gaps: 4), Is.EqualTo(new[] { Revc(BubbleGenome) }));
            Assert.That(Bubbled(reads, divergence: 0.3, gaps: 3), Has.Length.EqualTo(4));
        });
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_CleanReadsAreUnchanged()
    {
        string[] reads = Tiles(BubbleGenome);
        Assert.That(Bubbled(reads), Is.EqualTo(Bubbled(reads, removeBubbles: false)));
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_IsStrandSymmetric()
    {
        string[] reads = GenomeReadsWithVariant(BubbleVariant, 3, 1);
        Assert.That(Bubbled(reads.Select(Revc).ToArray()), Is.EqualTo(Bubbled(reads)));
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_InvalidParameters_Throw()
    {
        string[] reads = Tiles(BubbleGenome);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => Bubbled(reads, maxLength: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => Bubbled(reads, gaps: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => Bubbled(reads, divergence: -0.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => Bubbled(reads, divergence: 1.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => Bubbled(reads, divergence: double.NaN));
        });
    }

    // Pinned random cases of wp14_oracle.py (seed 20260526; reads, k, double strand, min contig, clipTips, expected contigs
    // with the tour bus on, expected assembled reads); at least one contig differs from the bubble-free assembly in each.
    // R4-WP8 (A21-29): the fifth case (k = 5, 29 reads, 48 -> 43 contigs) changed. Its two bubbles join branches of EQUAL multiplicity, so the branch that
    // is "fast" depends on the order of the starting points and of equal arrival times. The previous expectation broke those ties by the ordinal
    // spelling (documented deviation 11); the new one follows Velvet's Fibonacci heaps (dfib.c dfh_consolidate / dfh_heaplink, fib.c for the
    // starting points inserted +1, -1, +2, ... with key -maxmult, correctedGraph.c determineEligibleStartingPoints) and the unequal-length node
    // splits of remapBackOfNodeOntoNeighbour (correctedGraph.c). Regenerated with tourbus_oracle.py (independent transcription).
    private static readonly object[][] BubbleOracleCases =
    {
        new object[] { new[] { "TCGCCATTTGGCTCTTTAAATCTCA", "ATTTGGCTCTTTAAATCTCAATGGA", "AGCGTACATTCGCCATTTGGCTCTT", "AGAAAACGACATCCATTGAGATTTA", "TTAAATCTCAATGGATGTCGTTTTC", "ACTGTTAGCGTACATTCGCCATTTG", "TTAAATCTCAATGGATGTCGTTTTC", "CCATTTGGCTCTTTAAATCTCAATG", "AGCGTACATTCGCCATTTGGCTCTT", "TATCTGTCCTAAGAAAACGACATCC", "ATGTCGTTTTCTTAGGACAGATAGA", "CTTTAAATCTCAATGGATGTCGTTT", "GCGTACATTCGCCATTTGGCTCTTT", "ACTGTTAGCGTACATTCGCCATTTG", "ATCTCAATGGATGTCGTTTTCTTAG", "TTTGGCTCTTTAAATCTCAATGGAT", "TATCTGTCCTAAGAAAACGACATCC", "AAAGAGCCAAATGGCGAATGTACGC", "CGTACATTCGCCATTTGGCTCTTTA", "ATGTCGTTTTCTTAGGACAGATAGA", "AGAAAACGACATCCATTGAGATTTA", "CATTGAGATTTAAAGAGCCAAAAGG", "CAATGGATGTCGTTTTCTTAGGACA", "AATCTCAATGGATGTCGTTTTCTTA", "TTTTGGCTCTTTAAATCTCAATGGA", "TTAGCGTACATTCGCCTTTTGGCTC", "ATGTCGTTTTCTTAGGACAGATAGA", "CGCCTTTTGGCTCTTTAAATCTCAA" }, 11, true, 11, false, new[] { "ACTGTTAGCGTACATTCGCCATTTGGCTCTTTAAATCTCAATGGATGTCGTTTTCTTAGGACAGATAGA" }, 28 },
        new object[] { new[] { "CTCTAGCACTCCCGGAATTGCAAGT", "GGAATTGCAAGTATGTCGACCTCCC", "TTTGGGAGGTCGACATACTTGCAAT", "TGTCGACCTCCCAAATACTAGCAAG", "TTGCAAGTATGTCGACCTCCCAAAT", "TCGACCTCCCAAATACTAGCAAGTC", "AGACTCTAGCACTCCCGGAATTGCA", "CTAGTATTTGGGAGGTCGACATACT", "CGACATACTTGCAATTCCGGGAGTG", "TGCAAGTATGTCGACCTCCCAAATA", "TGTCGACCTCCCAAATACTAGCAAG", "AAGTATGTCGACCTCCCAAATACTA", "CTCCCGGAATTGCAAGTATGTCGAC", "CCAAATACTAGCAAGTCTGGACGTA", "CTCCCGGAATTGCAAGTATGTCGAC", "TATGTCGACCTCCCAAATACTAGCA", "CTCCCGGAATTGCAAGTATGTCGAC", "TGTCGACCTCCCGAGTACTAGCAAG", "ATGTCGACCTCCCGAGTACTAGCAA", "GTCGACATACTTGCAATTCCGGGAG", "CGAGTACTAGCAAGTCTGGACGTAA" }, 11, true, 1, false, new[] { "AGACTCTAGCACTCCCGGAATTGCAAGTATGTCGACCTCCCAAATACTAGCAAGTCTGGACGTAA" }, 21 },
        new object[] { new[] { "AAGCGTGAATCGCCCGATC", "GATCGGGCGATTCACGCTT", "CGGGCGATTCACGCTTTGT", "TTCACGCTTTGTCAAGCCC", "GGCGATTCACGCTTTGTCA", "GGCTTGACAAAGCGTGAAT", "ATCGGGCGATTCACGCTTT", "ACTGGGCTTGACAAAGCGT", "GGGCGATTCACGCTTTGTC", "CGGGCGATTCACGCTTTGT", "GGGCTTGACAAAGCGCTAA", "CGCTAATCGCCCGATCCCG", "AGCGCTTTGTCAAGCCCAG", "TTAGCGCTTTGTCAAGCCC", "GCGATTAGCGCTTTGTCAA", "AGCGCTTTGTCAAGCCCAG", "GGGCGATTAGCGCTTTGTC", "GGCGATTAGCGCTTTGTCA" }, 11, true, 1, false, new[] { "ACTGGGCTTGACAAAGCGTGAATCGCCCGATCCCG" }, 16 },
        new object[] { new[] { "TGACGTGAGGATTGGCC", "GTGGAGAATGCTCTTAA", "GGTGGAGAATGCTCTTA", "AAGCCCCCGACTCACGT", "GTGAGTCGGGGGCTTGG", "GACGTGAGGATTGGCCA", "TAGCCTGACGTAAGGAT", "TTGGCCAATCCTCACGT", "AGCCCCCGACTCACGTT", "TGACGTGAGGATTGGCC", "AATGCTCTTAACGTGAG", "AAGCCCCCGACTCACGT", "GACTCACGTTAAGAGCA", "CACCTGCATGGCTGTGC", "TTAACGTGAGTCGGGGG", "CACCTGCATGGCTGTGC", "TCGGGGGCTTGGCCAAT" }, 5, true, 10, false, new[] { "ATGCTCTTAA", "CAGGTGGAGAATGC", "CCAATCCTCA", "CCCCGACTCA" }, 17 },
        new object[] { new[] { "TGGGAATGTTGTTAA", "AGTGAAGGTGTACGG", "TATTTAGATAGAGGA", "CTTCACTTAACACCA", "ATATAATTGAATTGC", "TTAAGTGAAGGCGTA", "AAGTGAAGGCGTACG", "TACGCCTTCACTTAA", "TAACACCATTCCCAG", "TATAATTGAATTGCC", "GGCAATTCAATTATA", "TTAGATAGAGGAGCC", "AGTGAAGGCGTACGG", "AGGGAATGGTGTTAA", "CTATATCTAAATATA", "TGGGAATGGTGTTAA", "TGGGAATGGTGTAAA", "AAACATAATTGAATT", "TATATTTAGATAGAG", "GGCGTACGGCGCTCC", "CCCCGTACGCCTTCA", "GAGGAGCCCCTTACG", "TAATTGAATTGCCGA", "TCTAAAAATAATTGA", "ACTTAACACCATTCC", "ATAATTGAATTGCTG", "GGGCTCCTCTATCTG", "AATTGAATTGCCGAC", "TATCTAAATATAATT" }, 5, true, 1, true, new[] { "AAAAA", "AAAAT", "AAATA", "AACAACA", "AACAC", "AACATAA", "AAGGG", "AAGGTGT", "AATAA", "AATAT", "AATTAT", "AATTCCCT", "AATTG", "ACGGC", "ACGGGG", "AGGGG", "ATAGA", "ATATA", "ATATC", "ATTGAA", "ATTGCCG", "ATTTA", "CCGTA", "CCTTA", "CCTTCA", "CGGCGTA", "CGTAA", "CGTAC", "CTATA", "CTATC", "CTTAA", "CTTAC", "GGGGCTCCTCTA", "GTAAA", "GTACA", "GTGTA", "TAAAA", "TAAGTGAA", "TAGATA", "TATAA", "TCTAAA", "TGTAA", "TGTTAA" }, 29 },
        new object[] { new[] { "CGCTGAGCCCCTATGCCATTCTCCC", "AACCGGGAGAATGGCATAGGGGCTC", "ACGTCTGGGTTAAACCGGGAGAATG", "CATTCTCCCGGTTTAACCCAGACGT", "CCCCTATGCCATTCTCCCGGTTTAA", "GGAGAATGGCATAGGGGCTCAGCGT", "GCCATTCTCCCGGTTTAACCCAGAC", "TTAAACCGGGAGAATGGCATAGGGG", "ATGCCATTCTCCCGGTTTAACCCAG", "CTATGCCATTCTCCCGGTTTAACCC", "AGCCCCTATGCCATTCTCCCGGTTT", "CTATGCCATTCTCCCGGTTTAACCC", "AGAATGGAACAGGGGCTCAGCGTCA", "CGCTGAGCCCCTGTTCCATTCTCCC", "CTGTTCCATTCTCCCGGTTTAACCC" }, 11, true, 22, false, new[] { "ACGTCTGGGTTAAACCGGGAGAATGGCATAGGGGCTCAGCGTCA" }, 15 },
        new object[] { new[] { "ACCAAGGTGATGTATTT", "AATGCCGCACCAGTCCG", "AAGGTGATGTATTTCTC", "GTGATGTATTTCTCGGT", "AATGCCGCACCAGTCCG", "GTACACCGGACTGGTGC", "GATGTATTTCTCGGTCG", "GAATGCCGCACCAGTCC", "GAATGCCGCACCAGTCC", "TATTTCTCGGTCGTTTG", "AAGTACACCGGACTGGT", "ACCGAGAAATACATCAC", "ACCAAGGTGATGTATTT", "CGCACCAGTCCGGTGTA", "CACCTTGGTCTATAAGT", "TATTTCTCGGTCGTTTG", "CTATAAGTACACCGGAC", "TTGAATGCCGCACCAGT", "TTTGAATGCCGCACCAG", "ACCAAGGTGATGTATTT", "CATCACCTTGGTCTAGA", "GTACACCGGACTGGTGC", "AAACGACCGAGAAATAC", "CCTTGGTCTAGAAGTAC", "CCAAGGTGATGTATTTC", "AATGCCGCACCAGTCCG" }, 5, true, 1, false, new[] { "ACCAAGGTG", "ACCAGTCCGG", "ACCGAGAA", "ACCGG", "AGAAATACA", "AGAAGTAC", "CACCA", "CACCG", "CGGTC", "GACCA", "GGTCGTTTGAATGCCGCACC", "GGTCTA", "GGTGATGTA", "GGTGTA", "GTACA", "TAGAA", "TCTAGA" }, 26 },
        new object[] { new[] { "AGCTCCACAGGACCGAATACTAT", "GCTCCACAGGACCGAATACTATG", "AGGATCTATCTTGGTACCCGAAA", "GTGGACCGTTTTCGGGTACCAAG", "GGACCGAATACTATGCAGTGGAC", "GTCCGACGAATAGGGCACAGCTC", "CTATGCAGTGGACCGTTTTCGGG", "ACAGGACCGAATACTATGCAGTG", "ACAGCTCCACAGGACCGAATACT", "GGCACAGCTCCACAGGACCGAAT", "TACCCGAAAACGGTCCACTGCAT", "GCACAGCTCCACAGGACCGAATA", "ACAGGACCGAATACTATGCAGTG", "AACGGTCCACTGCATAGTATTCG", "CCCGAAAACGGTCCACTGCATAG", "CCGTTTTCGGGTACCAAGATAGA", "TAGGGCACAGCTCCACAGGACCG", "GTTTTCGGGTACCAAGATAGATC", "TGTGCCCTATTCGTCGGACTATC", "ACTATGCAGTGGACCGTTTTCGG", "GAAAACGGTCCACTGCATAGTAT", "CTCCACAGGACCGAATACTATGC", "CCCTATTCGTCGGACTATCGGTG", "TATCTTGGTACCCGAAAACGGTC", "GACGAATAGGGCACAGCTCCACA", "ATAGGGCACAGCTCCACAGGACC", "AGTCCGACGAATAGGGCACAGCT", "AGGGCACAGCTCCACAGGACCGA", "GGCACAGCTCCACAGGACCGAAT", "CCCGAAAACGGTCCACTGCATAG", "CGAATACTATGCAGTGGACCGTT", "GCTTTCCCCTATTCGTCGGACTA", "TATTCGGTCCTGTGGAGCTTTCC", "CTTTCCCCTATTCGTCGGACTAT" }, 7, true, 7, false, new[] { "AGGATCTATCTTGGTACC", "CACCGATAGTCCGACGAATA", "CGAATACTATGCAGTGGACCG", "CGAATAGGGCACAGCTCCACAGGACCG", "GGACCGAATA", "GGACCGTTTTCGGGTACC" }, 34 },
    };

    [TestCaseSource(nameof(BubbleOracleCases))]
    public void AssembleDeBruijn_BubbleRemoval_MatchesVelvetOracle(
        string[] reads, int k, bool doubleStrand, int minContig, bool clipTips, string[] expected, int expectedAssembled)
    {
        // R4-WP8b: these pinned rows are the oracle of the unitig-graph model of the Tour Bus (wp14 / tourbus_oracle.py), which is kept behind
        // explicitTourBus: false; the explicit node / arc port (the default) has its own oracle corpus (SequenceAssembler_VelvetExplicitTourBus_Tests).
        var result = DbgOverlap(reads, K(k, minContig), doubleStrand, clipTips, explicitTourBus: false);
        Assert.Multiple(() =>
        {
            Assert.That(result.Contigs.OrderBy(c => c, StringComparer.Ordinal), Is.EqualTo(expected.OrderBy(c => c, StringComparer.Ordinal)));
            Assert.That(result.AssembledReads, Is.EqualTo(expectedAssembled));
        });
    }

    #endregion
}
