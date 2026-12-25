// COMPGEN-SYNTENY-001 — Synteny / Collinearity Block Detection
// Evidence: docs/Evidence/COMPGEN-SYNTENY-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-SYNTENY-001.md
// Source: Wang Y et al. (2012). MCScanX. Nucleic Acids Research 40(7):e49.
//         https://pmc.ncbi.nlm.nih.gov/articles/PMC3326336
// Reference implementation: github.com/wyp1125/MCScanX (dagchainer.cc, read_data.cc, mcscan.cc),
//         MATCH_SCORE=50, GAP_PENALTY=-1, MAX_GAPS=25, MATCH_SIZE=5 (score >= 250), E_VALUE=1e-5,
//         OVERLAP_WINDOW=5. Score / E-value literals below are the output of that program compiled
//         and run (-a) on the same gene ranks with genes 100 bp apart.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_FindSyntenicBlocks_Tests
{
    #region Helpers

    private static ComparativeGenomics.Gene G1(int idx, char strand = '+')
        => new($"g{idx}", "genome1", idx * 100, idx * 100 + 50, strand);

    // Build n genome-1 genes g0..g(n-1) in order.
    private static List<ComparativeGenomics.Gene> Genome1(int n)
        => Enumerable.Range(0, n).Select(i => G1(i)).ToList();

    // Build genome-2 genes from a list of target indices (defines genome-2 order/positions).
    private static List<ComparativeGenomics.Gene> Genome2(IEnumerable<int> targetOrder)
        => targetOrder.Select((_, pos) => new ComparativeGenomics.Gene(
               $"h{pos}", "genome2", pos * 100, pos * 100 + 50, '+')).ToList();

    private static List<ComparativeGenomics.Gene> Seq(string prefix, string genome, int n, int firstId = 0)
        => Enumerable.Range(firstId, n)
            .Select(i => new ComparativeGenomics.Gene($"{prefix}{i}", genome, i * 100, i * 100 + 50, '+'))
            .ToList();

    private static Dictionary<string, string> Map(int n, Func<int, int> target)
        => Enumerable.Range(0, n).ToDictionary(i => $"g{i}", i => $"h{target(i)}");

    private static List<ComparativeGenomics.SyntenicBlock> Find(
        int n1, int n2, Dictionary<string, string> map, double maxEValue = 1e-5, int maxGap = 25)
        => ComparativeGenomics.FindSyntenicBlocks(
            Genome1(n1), Seq("h", "genome2", n2), map, maxGap: maxGap, maxEValue: maxEValue).ToList();

    #endregion

    #region FindSyntenicBlocks — MUST Tests

    // M1 — Seven adjacent forward anchors -> one forward block (MCScanX: score=350, e_value=4.6e-06).
    [Test]
    public void FindSyntenicBlocks_SevenAdjacentForwardAnchors_ReturnsSingleForwardBlock()
    {
        var blocks = Find(7, 7, Map(7, i => i));

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(blocks[0].GeneCount, Is.EqualTo(7));
            Assert.That(blocks[0].IsInverted, Is.False);
            Assert.That(blocks[0].Score, Is.EqualTo(350));
            Assert.That(blocks[0].EValue, Is.EqualTo(4.6e-06).Within(0.05e-06));
        });
    }

    // M2 — Reversed genome-2 order -> one inverted block (MCScanX "minus", same score and E-value).
    [Test]
    public void FindSyntenicBlocks_SevenReversedAnchors_ReturnsInvertedBlock()
    {
        var blocks = Find(7, 7, Map(7, i => 6 - i));

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(blocks[0].GeneCount, Is.EqualTo(7));
            Assert.That(blocks[0].IsInverted, Is.True);
            Assert.That(blocks[0].Score, Is.EqualTo(350));
            Assert.That(blocks[0].EValue, Is.EqualTo(4.6e-06).Within(0.05e-06));
        });
    }

    // M9 — The E-value test: 5 and 6 adjacent anchors pass the score cutoff but MCScanX rejects them with
    // the default E_VALUE 1e-5 (e_value 0.0037 and 0.00015); with a permissive cutoff they are reported.
    [TestCase(5, 250, 0.0037)]
    [TestCase(6, 300, 0.00015)]
    [TestCase(8, 400, 1.2e-07)]
    public void FindSyntenicBlocks_ShortRuns_AreGatedByEValue(int n, int score, double eValue)
    {
        var all = Find(n, n, Map(n, i => i), maxEValue: double.PositiveInfinity);
        var significant = Find(n, n, Map(n, i => i));

        Assert.That(all, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(all[0].Score, Is.EqualTo(score));
            Assert.That(all[0].EValue, Is.EqualTo(eValue).Within(eValue * 0.05));
            Assert.That(significant, Has.Count.EqualTo(eValue < 1e-5 ? 1 : 0));
        });
    }

    // M10 — Dynamic programming, not a greedy walk: one misplaced anchor (g4 -> h100) is skipped and the
    // other nine stay one block (MCScanX: score=449, e_value=1.6e-09, N=9).
    [Test]
    public void FindSyntenicBlocks_MisplacedAnchorInsideRun_DoesNotSplitTheBlock()
    {
        var blocks = Find(10, 101, Map(10, i => i == 4 ? 100 : i));

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(blocks[0].GeneCount, Is.EqualTo(9));
            Assert.That(blocks[0].Score, Is.EqualTo(449));
            Assert.That(blocks[0].EValue, Is.EqualTo(1.6e-09).Within(0.08e-09));
        });
    }

    // M11 — The gap limit applies to BOTH genomes: anchors 39 genes apart on genome 1 never chain.
    [Test]
    public void FindSyntenicBlocks_LargeGapsOnGenome1_AreNotChained()
    {
        var genome1 = Seq("g", "genome1", 400);
        var map = Enumerable.Range(0, 10).ToDictionary(i => $"g{i * 40}", i => $"h{i}");

        var blocks = ComparativeGenomics.FindSyntenicBlocks(
            genome1, Seq("h", "genome2", 10), map, maxEValue: double.PositiveInfinity).ToList();

        Assert.That(blocks, Is.Empty);
    }

    // M12 — MAX_GAPS is inclusive (dagchainer.cc: rejected only when gap > 25): with 25 intervening genes
    // the ninth anchor joins (score 425), with 26 it does not (score 400).
    [TestCase(25, 9, 425)]
    [TestCase(26, 8, 400)]
    public void FindSyntenicBlocks_MaxGapBoundary_MatchesMcScanX(int gap, int genes, int score)
    {
        var map = Map(8, i => i);
        map[$"g{8 + gap}"] = $"h{8 + gap}";

        var block = Find(40, 40, map).Single();

        Assert.Multiple(() =>
        {
            Assert.That(block.GeneCount, Is.EqualTo(genes));
            Assert.That(block.Score, Is.EqualTo(score));
        });
    }

    // M13 — OVERLAP_WINDOW collapsing: g3 also hits h4 (tandem); only one representative per window is
    // chained and counted (MCScanX: score=400, N=8, e_value=1.2e-07).
    [Test]
    public void FindSyntenicBlocksFromAnchorPairs_LocalTandemHit_IsCollapsed()
    {
        var pairs = Enumerable.Range(0, 8).Select(i => ($"g{i}", $"h{i}")).Append(("g3", "h4"));

        var block = ComparativeGenomics.FindSyntenicBlocksFromAnchorPairs(
            Genome1(9), Seq("h", "genome2", 9), pairs).Single();

        Assert.Multiple(() =>
        {
            Assert.That(block.GeneCount, Is.EqualTo(8));
            Assert.That(block.Score, Is.EqualTo(400));
            Assert.That(block.EValue, Is.EqualTo(1.2e-07).Within(0.06e-07));
        });
    }

    // M14 — Many-to-many anchors: one genome-1 segment duplicated in genome 2 gives two blocks
    // (MCScanX: two alignments, each score=400, e_value=1.2e-07).
    [Test]
    public void FindSyntenicBlocksFromAnchorPairs_DuplicatedSegment_ReturnsBothBlocks()
    {
        var pairs = Enumerable.Range(0, 8)
            .SelectMany(i => new[] { ($"g{i}", $"h{i}"), ($"g{i}", $"h{30 + i}") });

        var blocks = ComparativeGenomics.FindSyntenicBlocksFromAnchorPairs(
            Genome1(8), Seq("h", "genome2", 40), pairs).ToList();

        Assert.That(blocks.Select(b => (b.Start2, b.GeneCount, b.Score)),
            Is.EquivalentTo(new[] { (0, 8, 400d), (3000, 8, 400d) }));
    }

    // M15 — GenomeId names the chromosome: chains never cross chromosomes (MCScanX works per pair).
    [Test]
    public void FindSyntenicBlocks_TwoChromosomes_BlocksStayWithinChromosomePairs()
    {
        var genome1 = Seq("g", "A1", 7).Concat(Seq("g", "A2", 7, firstId: 7)).ToList();
        var genome2 = Seq("h", "B1", 7).Concat(Seq("h", "B2", 7, firstId: 7)).ToList();

        var blocks = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, Map(14, i => i)).ToList();

        Assert.That(blocks.Select(b => (b.Genome1Id, b.Genome2Id, b.GeneCount, b.Score)),
            Is.EqualTo(new[] { ("A1", "B1", 7, 350d), ("A2", "B2", 7, 350d) }));
    }

    // M16 — Gene order is taken from the coordinates (MCScanX sorts the GFF), not from list order.
    [Test]
    public void FindSyntenicBlocks_ShuffledInputOrder_GivesSameBlock()
    {
        var genome1 = Genome1(7).OrderBy(g => (g.Start / 100 * 3) % 7).ToList();
        var genome2 = Seq("h", "genome2", 7);
        genome2.Reverse();

        var block = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, Map(7, i => i)).Single();

        Assert.Multiple(() =>
        {
            Assert.That(block.GeneCount, Is.EqualTo(7));
            Assert.That(block.IsInverted, Is.False);
            Assert.That((block.Start1, block.End1, block.Start2, block.End2), Is.EqualTo((0, 650, 0, 650)));
        });
    }

    [Test]
    public void FindSyntenicBlocks_NaNEValue_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(
            () => Find(7, 7, Map(7, i => i), maxEValue: double.NaN));

    // M3 — Four adjacent anchors (score 200) are below the 250 / 5-pair threshold -> no block.
    // Source: MCScanX requires >=5 collinear pairs (PMC3326336).
    [Test]
    public void FindSyntenicBlocks_FourAdjacentAnchors_ReturnsNoBlock()
    {
        // Arrange
        var genome1 = Genome1(4);
        var genome2 = Enumerable.Range(0, 4)
            .Select(i => new ComparativeGenomics.Gene($"h{i}", "genome2", i * 100, i * 100 + 50, '+'))
            .ToList();
        var map = Enumerable.Range(0, 4).ToDictionary(i => $"g{i}", i => $"h{i}");

        // Act
        var blocks = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, map).ToList();

        // Assert: 4 * 50 = 200 < 250 => not reported.
        Assert.That(blocks, Is.Empty, "4 collinear pairs score 200 < 250 and are not a reported block");
    }

    // M4 — A gap of >= maxGap intervening genes breaks the chain into sub-runs below threshold.
    // Source: MCScanX NumberofGaps < 25 (PMC3326336). Here maxGap=5 for a small input.
    [Test]
    public void FindSyntenicBlocks_GapExceedsMaxGap_BreaksChainAndReportsNothing()
    {
        // Arrange: genome1 g0..g5 (6 anchors); genome2 positions: 0,1,2 then jump to 50,51,52.
        // Gap between the two runs is |50-2|-1 = 47 intervening genes >> maxGap.
        var genome1 = Genome1(6);
        var positions = new[] { 0, 1, 2, 50, 51, 52 };
        var genome2 = Enumerable.Range(0, 60)
            .Select(i => new ComparativeGenomics.Gene($"h{i}", "genome2", i * 100, i * 100 + 50, '+'))
            .ToList();
        var map = new Dictionary<string, string>();
        for (int i = 0; i < positions.Length; i++)
            map[$"g{i}"] = $"h{positions[i]}";

        // Act: maxGap small so each run (3 anchors) stays separate and below the 5-pair minimum.
        var blocks = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, map, maxGap: 5).ToList();

        // Assert
        Assert.That(blocks, Is.Empty, "gap of 47 genes splits anchors into two 3-pair runs, both < 5 pairs");
    }

    // M5 — Empty genome -> empty result, no exception.
    [Test]
    public void FindSyntenicBlocks_EmptyGenome1_ReturnsEmpty()
    {
        var genome1 = new List<ComparativeGenomics.Gene>();
        var genome2 = Genome2(new[] { 0, 1, 2, 3, 4 });
        var map = new Dictionary<string, string>();

        var blocks = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, map).ToList();

        Assert.That(blocks, Is.Empty, "no genes in genome1 => no anchors => no blocks");
    }

    // M6 — No orthologs -> empty result.
    [Test]
    public void FindSyntenicBlocks_NoOrthologs_ReturnsEmpty()
    {
        var genome1 = Genome1(5);
        var genome2 = Genome2(new[] { 0, 1, 2, 3, 4 });
        var map = new Dictionary<string, string>();

        var blocks = ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, map).ToList();

        Assert.That(blocks, Is.Empty, "empty ortholog map => no anchors => no blocks");
    }

    // M7 — Two separated 7-anchor forward runs -> two non-overlapping blocks
    // (MCScanX with -m 5: two alignments, each score=350, e_value=4.6e-06).
    [Test]
    public void FindSyntenicBlocks_TwoSeparatedRuns_ReturnsTwoBlocks()
    {
        var blocks = Find(14, 40, Map(14, i => i < 7 ? i : 20 + i), maxGap: 5);

        Assert.That(blocks, Has.Count.EqualTo(2));
        Assert.Multiple(() =>
        {
            Assert.That(blocks.Sum(b => b.GeneCount), Is.EqualTo(14), "each anchor belongs to exactly one block");
            Assert.That(blocks.All(b => !b.IsInverted && b.Score == 350), Is.True);
        });
    }

    // M8 — Block coordinates span the parent genes' min/max and satisfy Start<=End.
    // Source: coordinate contract (INV-05).
    [Test]
    public void FindSyntenicBlocks_ForwardBlock_HasCoordinatesWithinParentGeneSpan()
    {
        var block = Find(7, 7, Map(7, i => i)).Single();

        Assert.Multiple(() =>
        {
            Assert.That(block.Start1, Is.EqualTo(0), "block starts at first gene Start");
            Assert.That(block.End1, Is.EqualTo(650), "block ends at last gene End (6*100+50)");
            Assert.That(block.Start2, Is.EqualTo(0));
            Assert.That(block.End2, Is.EqualTo(650));
        });
    }

    #endregion

    // M17 — Bare anchor ids carry no identity.
    [Test]
    public void FindSyntenicBlocks_AnchorsWithoutIdentity_IdentityIsNull()
        => Assert.That(Find(7, 7, Map(7, i => i)).Single().Identity, Is.Null);

    // M18 — Parameters MCScanX has no meaning for are rejected by the canonical chainer, also without anchors.
    [TestCase(0, 25, 5)]
    [TestCase(5, -1, 5)]
    [TestCase(5, 25, -1)]
    public void FindSyntenicBlocks_InvalidParameter_Throws(int minAnchors, int maxGap, int overlapWindow)
        => Assert.Throws<ArgumentOutOfRangeException>(() => ComparativeGenomics.FindSyntenicBlocks(
            Genome1(0), Genome1(0), new Dictionary<string, string>(),
            minAnchors, maxGap, overlapWindow: overlapWindow));

    #region FindSyntenicBlocksWithinGenome — MCScanX -b 1

    // Genes t0..t(n-1) of one chromosome, 100 bp apart.
    private static List<ComparativeGenomics.Gene> Chromosome(string name, string prefix, int n)
        => Enumerable.Range(0, n)
            .Select(i => new ComparativeGenomics.Gene($"{prefix}{i}", name, i * 100, i * 100 + 50, '+'))
            .ToList();

    // W1 — A segment duplicated on the same chromosome and one copied to another chromosome, inverted.
    // MCScanX -a -b 1: "score=400.0 e_value=1.2e-07 N=8 at1&at1 plus" and "score=350.0 e_value=4.6e-06 N=7
    // at1&at2 minus". Pairs are given in both orders and once twice; a gene paired with itself is ignored.
    [Test]
    public void FindSyntenicBlocksWithinGenome_DuplicatedSegments_MatchMcScanX()
    {
        var genes = Chromosome("at2", "b", 20).Concat(Chromosome("at1", "a", 30)).ToList();
        var pairs = Enumerable.Range(0, 8).Select(i => ($"a{15 + i}", $"a{i}"))
            .Concat(Enumerable.Range(0, 7).Select(i => ($"b{10 - i}", $"a{20 + i}")))
            .Append(("a0", "a15"))
            .Append(("a3", "a3"));

        var blocks = ComparativeGenomics.FindSyntenicBlocksWithinGenome(genes, pairs).ToList();

        Assert.That(blocks, Has.Count.EqualTo(2));
        Assert.Multiple(() =>
        {
            Assert.That((blocks[0].Genome1Id, blocks[0].Start1, blocks[0].End1,
                    blocks[0].Genome2Id, blocks[0].Start2, blocks[0].End2, blocks[0].IsInverted),
                Is.EqualTo(("at1", 0, 750, "at1", 1500, 2250, false)));
            Assert.That((blocks[0].GeneCount, blocks[0].Score), Is.EqualTo((8, 400d)));
            Assert.That(blocks[0].EValue, Is.EqualTo(1.2e-07).Within(0.05e-07));
            Assert.That((blocks[1].Genome1Id, blocks[1].Start1, blocks[1].End1,
                    blocks[1].Genome2Id, blocks[1].Start2, blocks[1].End2, blocks[1].IsInverted),
                Is.EqualTo(("at1", 2000, 2650, "at2", 400, 1050, true)));
            Assert.That((blocks[1].GeneCount, blocks[1].Score), Is.EqualTo((7, 350d)));
            Assert.That(blocks[1].EValue, Is.EqualTo(4.6e-06).Within(0.05e-06));
            Assert.That(blocks[0].Identity, Is.Null);
        });
    }

    // W2 — A tandem array (each gene paired with its near neighbours) is not a duplication: MCScanX
    // check_overlap drops the chain whose two segments overlap (MCScanX: 0 alignments).
    [Test]
    public void FindSyntenicBlocksWithinGenome_TandemArray_IsNotABlock()
    {
        var pairs = Enumerable.Range(0, 10).Select(i => ($"a{i}", $"a{i + 6}"));

        var blocks = ComparativeGenomics.FindSyntenicBlocksWithinGenome(Chromosome("at1", "a", 16), pairs);

        Assert.That(blocks, Is.Empty);
    }

    // W3 — An inverted block whose segments do not overlap. MCScanX applies check_overlap to mirrored ranks
    // there and drops it (0 alignments); the canonical chainer reports it (documented deviation).
    [Test]
    public void FindSyntenicBlocksWithinGenome_InvertedDuplication_IsReported()
    {
        var pairs = Enumerable.Range(0, 8).Select(i => ($"a{i}", $"a{19 - i}"));

        var block = ComparativeGenomics.FindSyntenicBlocksWithinGenome(Chromosome("at1", "a", 20), pairs).Single();

        Assert.That((block.IsInverted, block.GeneCount, block.Score, block.Start1, block.End1, block.Start2, block.End2),
            Is.EqualTo((true, 8, 400d, 0, 750, 1200, 1950)));
    }

    // W4 — Null arguments.
    [Test]
    public void FindSyntenicBlocksWithinGenome_NullArgument_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.FindSyntenicBlocksWithinGenome(null!, []));
        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.FindSyntenicBlocksWithinGenome(Genome1(3), null!));
    }

    #endregion

    #region FindSyntenicBlocks — SHOULD Tests

    // S1 — One intervening gene costs one point (MCScanX: 8 anchors score=399, e_value=9.3e-08).
    [Test]
    public void FindSyntenicBlocks_EightAnchorsWithOneGap_ReturnsOneBlock()
    {
        var map = Map(8, i => i < 4 ? i : i + 1);

        var blocks = Find(10, 10, map);

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(blocks[0].GeneCount, Is.EqualTo(8));
            Assert.That(blocks[0].Score, Is.EqualTo(399));
            Assert.That(blocks[0].EValue, Is.EqualTo(9.3e-08).Within(0.5e-08));
        });
    }

    // S2 — Null genome1 -> ArgumentNullException.
    [Test]
    public void FindSyntenicBlocks_NullGenome1_Throws()
    {
        var genome2 = Genome2(new[] { 0, 1, 2 });
        var map = new Dictionary<string, string>();

        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.FindSyntenicBlocks(null!, genome2, map).ToList(),
            "null genome1 must throw ArgumentNullException");
    }

    // S2b — Null genome2 -> ArgumentNullException (contract: all required args validated).
    [Test]
    public void FindSyntenicBlocks_NullGenome2_Throws()
    {
        var genome1 = Genome1(3);
        var map = new Dictionary<string, string>();

        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.FindSyntenicBlocks(genome1, null!, map).ToList(),
            "null genome2 must throw ArgumentNullException");
    }

    // S2c — Null orthologMap -> ArgumentNullException (contract: all required args validated).
    [Test]
    public void FindSyntenicBlocks_NullOrthologMap_Throws()
    {
        var genome1 = Genome1(3);
        var genome2 = Genome2(new[] { 0, 1, 2 });

        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.FindSyntenicBlocks(genome1, genome2, null!).ToList(),
            "null orthologMap must throw ArgumentNullException");
    }

    // S4 — An anchor that reverses the genome-2 order cannot extend the forward chain
    // (MCScanX: one 'plus' block of 7, score=350).
    [Test]
    public void FindSyntenicBlocks_DirectionSwitchAtEnd_IsNotChained()
    {
        var blocks = Find(8, 10, Map(8, i => i < 7 ? i : 5));

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(blocks[0].GeneCount, Is.EqualTo(7));
            Assert.That(blocks[0].IsInverted, Is.False);
        });
    }

    // S3 — An ortholog whose target gene is absent in genome2 is skipped, not a crash.
    [Test]
    public void FindSyntenicBlocks_OrthologTargetAbsent_SkipsAnchor()
    {
        var map = Map(7, i => i);
        map["g7"] = "hDoesNotExist";

        var blocks = Find(8, 7, map);

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.That(blocks[0].GeneCount, Is.EqualTo(7));
    }

    #endregion

    #region FindSyntenicBlocks — COULD Tests

    // C1 — VisualizeSynteny renders one descriptive line per block.
    [Test]
    public void VisualizeSynteny_OneForwardBlock_RendersDescriptiveLine()
    {
        var text = ComparativeGenomics.VisualizeSynteny(Find(7, 7, Map(7, i => i)));

        Assert.That(text, Is.EqualTo("genome1:0-650 <=> genome2:0-650 [forward, 7 genes]"));
    }

    // C2 — Property: every reported block has GeneCount >= 5 and ordered coordinates (INV-01, INV-05).
    [Test]
    public void FindSyntenicBlocks_AllReportedBlocks_SatisfyMinSizeAndCoordinateInvariants()
    {
        // One forward 7-run and one short 3-run.
        var blocks = Find(10, 40, Map(10, i => i < 7 ? i : 25 + i), maxGap: 5);

        Assert.That(blocks, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            foreach (var b in blocks)
            {
                Assert.That(b.GeneCount, Is.GreaterThanOrEqualTo(5), "INV-01");
                Assert.That(b.Start1, Is.LessThanOrEqualTo(b.End1), "INV-05");
                Assert.That(b.Start2, Is.LessThanOrEqualTo(b.End2), "INV-05");
            }
        });
    }

    #endregion
}
