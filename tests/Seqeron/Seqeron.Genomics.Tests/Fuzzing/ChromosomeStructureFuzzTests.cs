using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for collinear blocks, rearrangements, copy numbers of bins, arms and chromosomes, and ploidy.
/// Units: CHROM-SYNT-001, CHROM-ANEU-001, CHROM-KARYO-001.
///
/// Strategies (docs/checklists/03_FUZZING.md): RB — random coordinates with duplicates, overlaps and ties; BE — empty input,
/// single elements and the ends of the integer range; MC — inconsistent coordinates, missing genes, parameters out of range.
/// Every input has to give a result that satisfies the documented invariants, or the documented exception.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class ChromosomeStructureFuzzTests
{
    #region Collinear blocks

    private static List<(string Chromosome, int Start, string Gene)> RandomGenes(Random random, string prefix, int count) =>
        Enumerable.Range(0, count).Select(i => ("chr" + random.Next(3), random.Next(count) * 50, prefix + i)).ToList();

    private static void AssertBlock(CollinearBlock block, CollinearityChainer.Options options, Dictionary<string, (string Chromosome, int Start, string Gene)> genes)
    {
        var pairs = block.GenePairs.Select(p => (A: genes[p.Gene1], B: genes[p.Gene2])).ToList();
        Assert.That(block.Block.GeneCount, Is.EqualTo(pairs.Count));
        Assert.That(block.Score, Is.GreaterThanOrEqualTo(options.MatchScore * options.MatchSize).And.LessThanOrEqualTo(options.MatchScore * pairs.Count));
        Assert.That(block.EValue, Is.LessThan(options.MaxEValue));
        Assert.That(pairs.Select(p => p.A.Chromosome), Is.All.EqualTo(block.Block.Species1Chromosome));
        Assert.That(pairs.Select(p => p.B.Chromosome), Is.All.EqualTo(block.Block.Species2Chromosome));
        Assert.That(pairs.Select(p => p.A.Start), Is.Ordered);
        Assert.That(pairs.Select(p => p.B.Start), block.Block.Strand == '+' ? Is.Ordered : Is.Ordered.Descending);
        Assert.That(block.Block.Species1Start, Is.EqualTo(pairs.Min(p => p.A.Start)));
        Assert.That(block.Block.Species2Start, Is.EqualTo(pairs.Min(p => p.B.Start)));
        Assert.That(block.GenePairs.Distinct().Count(), Is.EqualTo(pairs.Count));
    }

    [Test]
    public void CollinearBlocks_RandomHomologs_AreOrderedChains([Range(1, 30)] int seed)
    {
        var random = new Random(seed);
        var genes1 = RandomGenes(random, "a", random.Next(1, 80));
        var genes2 = RandomGenes(random, "b", random.Next(1, 80));
        var orthologs = Enumerable.Range(0, random.Next(400)).Select(_ => (A: genes1[random.Next(genes1.Count)], B: genes2[random.Next(genes2.Count)]))
            .Select(p => (p.A.Chromosome, p.A.Start, p.A.Start + 40, p.A.Gene, p.B.Chromosome, p.B.Start, p.B.Start + 40, p.B.Gene)).ToList();
        var options = new CollinearityChainer.Options(
            MatchSize: random.Next(1, 7), GapPenalty: -random.Next(3), MaxGaps: random.Next(30), MaxEValue: random.Next(2) == 0 ? double.PositiveInfinity : 1);
        var all = genes1.Concat(genes2).ToDictionary(g => g.Gene);

        var blocks = FindCollinearBlocks(orthologs, genes1, genes2, options);

        foreach (var block in blocks)
            AssertBlock(block, options, all);
        foreach (var sameOrientation in blocks.GroupBy(b => (b.Block.Strand, b.Block.Species1Chromosome, b.Block.Species2Chromosome)))
            Assert.That(sameOrientation.SelectMany(b => b.GenePairs), Is.Unique, "a pair belongs to one chain per orientation");

        var rows = AlignCollinearBlocks(blocks, all.Values);
        Assert.That(rows, Has.Count.EqualTo(all.Count));
        Assert.That(rows.Sum(r => r.Columns.Count(c => c?.Partner is not null)), Is.EqualTo(2 * blocks.Sum(b => b.GenePairs.Count)));
    }

    [Test]
    public void CollinearBlocksWithinGenome_RandomParalogs_AreTwoDifferentSegments([Range(1, 30)] int seed)
    {
        var random = new Random(seed);
        var genes = RandomGenes(random, "g", random.Next(1, 80));
        var paralogs = Enumerable.Range(0, random.Next(400)).Select(_ => (A: genes[random.Next(genes.Count)], B: genes[random.Next(genes.Count)]))
            .Select(p => (p.A.Chromosome, p.A.Start, p.A.Start + 40, p.A.Gene, p.B.Chromosome, p.B.Start, p.B.Start + 40, p.B.Gene)).ToList();
        var options = new CollinearityChainer.Options(MatchSize: random.Next(2, 6), MaxEValue: double.PositiveInfinity);

        var blocks = FindCollinearBlocksWithinGenome(paralogs, genes, options);

        foreach (var block in blocks)
        {
            AssertBlock(block, options, genes.ToDictionary(g => g.Gene));
            Assert.That(block.GenePairs.Select(p => p.Gene1).Intersect(block.GenePairs.Select(p => p.Gene2)), Is.Empty, "the segments do not overlap");
            Assert.That(string.CompareOrdinal(block.Block.Species1Chromosome, block.Block.Species2Chromosome), Is.LessThanOrEqualTo(0));
        }

        var tandem = FindTandemPairs(paralogs.Select(p => (p.Item4, p.Item8)), genes);
        Assert.That(tandem, Is.SubsetOf(paralogs.Select(p => (p.Item4, p.Item8))));
        Assert.That(tandem.Select(p => p.Gene1 == p.Gene2), Has.None.True);
    }

    [Test]
    public void CollinearBlocks_DegenerateInput_IsEmptyOrThrows()
    {
        Assert.That(FindCollinearBlocks([]), Is.Empty);
        Assert.That(FindCollinearBlocksWithinGenome([]), Is.Empty);
        Assert.That(AlignCollinearBlocks([], []), Is.Empty);
        Assert.That(FindTandemPairs([], []), Is.Empty);
        Assert.That(FindCollinearBlocksWithinGenome([("c", 1, 2, "g", "c", 1, 2, "g")]), Is.Empty, "a gene with itself");
        Assert.That(() => FindCollinearBlocks(null!), Throws.ArgumentNullException);
        Assert.That(() => FindCollinearBlocks([("c", 9, 2, "g", "c", 1, 2, "h")]), Throws.ArgumentException);
        Assert.That(() => FindTandemPairs([("x", "y")], [("c", 1, "x")]), Throws.ArgumentException);
        Assert.That(() => FindTandemPairs([], [("c", 1, "x"), ("c", 2, "x")]), Throws.ArgumentException);
        foreach (var options in new CollinearityChainer.Options[]
        {
            new(MatchScore: 0), new(MatchSize: 0), new(GapPenalty: 1), new(MaxGaps: -1), new(MaxEValue: double.NaN), new(OverlapWindow: -1), new(MaxDistance: -1)
        })
            Assert.That(() => FindCollinearBlocks([("c", 1, 2, "g", "c", 1, 2, "h")], options: options), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion

    #region Rearrangements

    private static readonly string[] EventTypes = ["Inversion", "Translocation", "Duplication", "Deletion", "Insertion", "DivergedRegion"];

    [Test]
    public void Rearrangements_RandomBlocks_GiveEventsOnTheirChromosomes([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        int scale = random.Next(2) == 0 ? 3000 : 2_000_000; // many overlaps, or few
        var blocks = Enumerable.Range(0, random.Next(60)).Select(_ =>
        {
            int start1 = random.Next(scale), start2 = random.Next(scale);
            return new SyntenyBlock("chr" + random.Next(3), start1, start1 + random.Next(30_000), "chr" + random.Next(3), start2, start2 + random.Next(30_000),
                "+-"[random.Next(2)], random.Next(1, 50), random.Next(3) == 0 ? double.NaN : random.NextDouble());
        }).ToList();
        bool diverged = random.Next(2) == 0;

        var events = DetectRearrangements(blocks, 1 + 5 * random.NextDouble(), diverged, random.Next(100_000)).ToList();

        foreach (var e in events)
        {
            Assert.That(EventTypes, Does.Contain(e.Type));
            Assert.That(diverged || e.Type != "DivergedRegion");
            Assert.That(e.Size, Is.Null.Or.GreaterThanOrEqualTo(0));
            var chromosome = blocks.Where(b => b.Species1Chromosome == e.Chromosome1).ToList();
            Assert.That(chromosome, Is.Not.Empty);
            Assert.That(e.Position1, Is.InRange(chromosome.Min(b => b.Species1Start), chromosome.Max(b => b.Species1End) + 1));
        }

        Assert.That(events, Is.Unique);
        Assert.That(DetectRearrangements(blocks.Take(1)).Where(e => e.Type is "Deletion" or "Insertion" or "Duplication"), Is.Empty, "one block has no neighbour");
    }

    [Test]
    public void Rearrangements_InvalidInput_Throws()
    {
        var block = new SyntenyBlock("a", 10, 20, "b", 10, 20, '+', 3, double.NaN);
        Assert.That(DetectRearrangements([]), Is.Empty);
        Assert.That(DetectRearrangements([block with { Species1Start = 0, Species1End = int.MaxValue, Species2Start = 0, Species2End = int.MaxValue }]), Is.Empty);
        Assert.That(() => DetectRearrangements(null!).ToList(), Throws.ArgumentNullException);
        foreach (var bad in new[]
        {
            block with { Species1End = 9 }, block with { Species2End = 9 }, block with { Strand = '.' }, block with { SequenceIdentity = -1 },
            block with { SequenceIdentity = double.PositiveInfinity }
        })
            Assert.That(() => DetectRearrangements([bad]).ToList(), Throws.ArgumentException);
        Assert.That(() => DetectRearrangements([block], 0.5).ToList(), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DetectRearrangements([block], double.NaN).ToList(), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DetectRearrangements([block], maxMergeDistance: -1).ToList(), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion

    #region Copy numbers

    [Test]
    public void Aneuploidy_RandomDepthsAndOptions_GiveOneStatePerOccupiedBin([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        int binSize = random.Next(1, 5000), ploidy = random.Next(1, 6), maxCopies = random.Next(1, 20);
        var depths = Enumerable.Range(0, random.Next(1, 300)).Select(_ => (
            Chromosome: "chr" + random.Next(4),
            Position: random.Next(20) == 0 ? int.MaxValue - random.Next(100) : random.Next(50_000),
            Depth: random.Next(5) switch { 0 => 0.0, 1 => 1e300 * random.NextDouble(), 2 => double.Epsilon, _ => 60 * random.NextDouble() })).ToList();

        var states = DetectAneuploidy(depths, 30, binSize, ploidy, 0.01 + 0.99 * random.NextDouble(),
            new Dictionary<string, int> { ["chr1"] = random.Next(4) }, maxCopies).ToList();

        Assert.That(states.Select(s => (s.Chromosome, s.Start / binSize)), Is.EquivalentTo(depths.Select(d => (d.Chromosome, d.Position / binSize)).Distinct()));
        foreach (var s in states)
        {
            Assert.That(s.CopyNumber, Is.InRange(0, maxCopies));
            Assert.That(s.UnroundedCopyNumber, Is.GreaterThanOrEqualTo(0));
            Assert.That(s.CopyNumber, Is.EqualTo((int)Math.Min(maxCopies, Math.Round(s.UnroundedCopyNumber))));
            Assert.That(s.End, Is.GreaterThanOrEqualTo(s.Start));
            Assert.That(s.LogRatio, Is.Not.NaN);
        }

        // The states of the bins are valid input of both chromosome-level methods.
        double fraction = 0.05 + 0.95 * random.NextDouble();
        var arms = IdentifyArmLevelAneuploidy(states, new Dictionary<string, (int, int)> { ["chr0"] = (20_000, 25_000) }, ploidy,
            armFraction: fraction, partialFraction: fraction * (0.01 + 0.99 * random.NextDouble()), maxInterruption: 0.99 * random.NextDouble());
        foreach (var e in arms)
        {
            Assert.That(e.Region, Is.AnyOf("p", "q", "whole"));
            Assert.That(e.Fraction, Is.GreaterThan(0).And.LessThanOrEqualTo(1));
            Assert.That(e.Type.StartsWith("Partial"), Is.EqualTo(e.Fraction < fraction));
            Assert.That(e.CopyNumber, e.Type.EndsWith("Gain") ? Is.GreaterThan(ploidy) : Is.LessThan(ploidy));
            Assert.That(e.Start, Is.LessThanOrEqualTo(e.End));
        }

        foreach (var (chromosome, copies, _) in IdentifyWholeChromosomeAneuploidy(states, fraction, ploidy))
        {
            var bins = states.Where(s => s.Chromosome == chromosome).ToList();
            Assert.That(copies, Is.Not.EqualTo(ploidy));
            Assert.That(bins.Count(b => b.CopyNumber == copies) / (double)bins.Count, Is.GreaterThanOrEqualTo(fraction));
        }
    }

    [Test]
    public void Aneuploidy_GcCorrection_RandomBins_StayFinite([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        int bins = random.Next(50, 300);
        double[] gc = Enumerable.Range(0, bins).Select(_ => random.Next(10) == 0 ? double.NaN : random.Next(5) == 0 ? random.Next(2) : random.NextDouble()).ToArray();
        var depths = Enumerable.Range(0, bins).Select(i => ("c", i * 100, random.Next(10) == 0 ? 0 : 60 * random.NextDouble())).ToList();

        var states = DetectAneuploidy(depths, 30, 100, binGcContent: new Dictionary<string, IReadOnlyList<double>> { ["c"] = gc },
            gcSpan: 0.4 + 0.6 * random.NextDouble()).ToList();

        Assert.That(states, Has.Count.EqualTo(bins));
        Assert.That(states.Select(s => double.IsFinite(s.UnroundedCopyNumber) && s.UnroundedCopyNumber >= 0), Is.All.True);
        for (int i = 0; i < bins; i++)
        {
            if (depths[i].Item3 == 0)
                Assert.That(states[i].CopyNumber, Is.Zero, "a bin without reads stays empty");
            if (double.IsNaN(gc[i]))
                Assert.That(states[i].UnroundedCopyNumber, Is.EqualTo(2 * depths[i].Item3 / 30).Within(1e-9), "a bin without bases is left as it is");
        }
    }

    [Test]
    public void CopyNumbers_InvalidInput_Throws()
    {
        (string, int, double)[] one = [("c", 0, 1.0)];
        var gc = new Dictionary<string, IReadOnlyList<double>> { ["c"] = [0.5] };
        foreach (double purity in new[] { 0, -1, 1.1, double.NaN })
            Assert.That(() => DetectAneuploidy(one, 1, purity: purity), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DetectAneuploidy(one, 1, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DetectAneuploidy(one, 1, ploidy: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DetectAneuploidy(one, 1, maxCopyNumber: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DetectAneuploidy([("c", -1, 1.0)], 1).ToList(), Throws.ArgumentException);
        Assert.That(() => DetectAneuploidy(one, 1, binGcContent: gc).ToList(), Throws.ArgumentException, "too few bins for a fit");
        Assert.That(() => DetectAneuploidy(one, 1, binGcContent: new Dictionary<string, IReadOnlyList<double>>()).ToList(), Throws.ArgumentException);
        Assert.That(() => CalculateBinGcContent("ACGT", 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(CalculateBinGcContent("", 5), Is.Empty);

        var state = new CopyNumberState("c", 0, 9, 3, 0, 3);
        Assert.That(IdentifyArmLevelAneuploidy([]), Is.Empty);
        Assert.That(() => IdentifyArmLevelAneuploidy([state, state]), Throws.ArgumentException, "overlapping states");
        Assert.That(() => IdentifyArmLevelAneuploidy([state with { CopyNumber = -1 }]), Throws.ArgumentException);
        Assert.That(() => IdentifyArmLevelAneuploidy([state with { End = -1 }]), Throws.ArgumentException);
        Assert.That(() => IdentifyArmLevelAneuploidy([state], new Dictionary<string, (int, int)> { ["c"] = (5, 4) }), Throws.ArgumentException);
        foreach (double fraction in new[] { 0, 1.1, double.NaN })
        {
            Assert.That(() => IdentifyArmLevelAneuploidy([state], armFraction: fraction), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => IdentifyArmLevelAneuploidy([state], partialFraction: fraction), Throws.TypeOf<ArgumentOutOfRangeException>());
        }

        Assert.That(() => IdentifyArmLevelAneuploidy([state], maxInterruption: 1), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion

    #region Karyotype and ploidy

    [Test]
    public void Karyotype_RandomNames_AccountForEveryChromosome([Range(1, 30)] int seed)
    {
        var random = new Random(seed);
        string[] names = ["chr1", "chr1_1", "chr1_2", "chr2", "NC_000001", "NC_000002", "2_-1", "3_ 2", "_1", "", "X", "chrX", "Y", "chrW", "Z", "ſ_1", "chr1_99999999999999999999"];
        var chromosomes = Enumerable.Range(0, random.Next(1, 40)).Select(_ => (names[random.Next(names.Length)], (long)random.Next(1, int.MaxValue), random.Next(3) == 0)).ToList();

        var karyotype = AnalyzeKaryotype(chromosomes, random.Next(1, 5), random.Next(2) == 0 ? null : random.Next(5), random.Next(2) == 0 ? null : ["chr1", "chr22"]);

        Assert.That(karyotype.AutosomeCount + karyotype.SexChromosomes.Count, Is.EqualTo(karyotype.TotalChromosomes).And.EqualTo(chromosomes.Count));
        Assert.That(karyotype.TotalGenomeSize, Is.EqualTo(chromosomes.Sum(c => c.Item2)));
        Assert.That(karyotype.HasAneuploidy, Is.EqualTo(karyotype.Abnormalities.Count > 0));
    }

    [Test]
    public void Ploidy_RandomDepths_StayInTheAskedRange([Range(1, 30)] int seed)
    {
        var random = new Random(seed);
        double[] depths = Enumerable.Range(0, random.Next(1, 100)).Select(_ => random.Next(4) == 0 ? 0 : Math.Pow(10, random.Next(-3, 6)) * (1 - random.NextDouble())).Append(1).ToArray();
        int maximum = random.Next(1, 12);

        var (ploidy, unrounded) = DetectPloidy(depths, 0.1 + random.NextDouble(), maximum);
        Assert.That(ploidy, Is.EqualTo((int)Math.Clamp(Math.Round(unrounded), 1, maximum)));

        double low = 0.5 + 2 * random.NextDouble(), high = low + 3 * random.NextDouble();
        var estimate = EstimatePloidyFromSegmentedDepth(depths, low, high, 0.01 + 0.2 * random.NextDouble());
        Assert.That(estimate.Ploidy, Is.InRange(low - 1e-9, high + 1e-9));
        Assert.That(estimate.CopyNumbers, Has.Count.EqualTo(depths.Length).And.All.GreaterThanOrEqualTo(0));
        Assert.That(estimate.SumOfSquares, Is.InRange(0, 0.25 * depths.Length));

        double prior = low + random.NextDouble() * (high - low);
        Assert.That(EstimatePloidyFromSegmentedDepth(depths, low, high, 0.05, prior).Ploidy, Is.EqualTo(prior).Within(0.4));
    }

    [Test]
    public void Ploidy_InvalidInput_Throws()
    {
        foreach (double depth in new[] { -1, double.NaN, double.PositiveInfinity })
        {
            Assert.That(() => DetectPloidy([depth]), Throws.ArgumentException);
            Assert.That(() => EstimatePloidyFromSegmentedDepth([1, depth]), Throws.ArgumentException);
        }

        Assert.That(() => DetectPloidy([1], maxPloidy: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimatePloidyFromSegmentedDepth([0, 0]), Throws.ArgumentException);
        Assert.That(() => EstimatePloidyFromSegmentedDepth([]), Throws.ArgumentException);
        Assert.That(() => EstimatePloidyFromSegmentedDepth([1], step: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimatePloidyFromSegmentedDepth([1], 3, 2), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimatePloidyFromSegmentedDepth([1], priorPloidy: 9), Throws.ArgumentException);
        Assert.That(() => AnalyzeKaryotype([], 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => AnalyzeKaryotype([], 2, -1), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion
}
