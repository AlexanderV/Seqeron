using FsCheck;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for collinear blocks, rearrangements and copy numbers. Expected values come from the construction of the
/// input or from a direct (exhaustive) evaluation of the published definition.
///
/// Test Units: CHROM-SYNT-001, CHROM-ANEU-001, CHROM-KARYO-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Chromosome")]
public class ChromosomeStructureProperties
{
    #region CHROM-SYNT-001: collinear blocks (MCScanX)

    /// <summary>
    /// One collinear run among other genes: score = 50 per pair − 1 per intervening gene (the larger number of the two genomes),
    /// E = 2·P(N, m)·Π(l1·l2)/(L1·L2) (Wang et al. 2006, 2012).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property CollinearBlock_OfAPlantedRun_HasThePublishedScoreAndEValue() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int pairs = random.Next(8, 30); // E < 1e-5 for any spacing
        bool isInverted = random.Next(2) == 0;
        var genes1 = new List<(string Chromosome, int Start, string Gene)>();
        var genes2 = new List<(string Chromosome, int Start, string Gene)>();
        int[] gaps1 = Gaps(genes1, "chr1", "a", _ => random.Next(4)), gaps2 = Gaps(genes2, "chrA", "b", _ => random.Next(4));
        var starts1 = Orthologs(genes1, "a");
        var starts2 = Orthologs(genes2, "b");
        if (isInverted) (starts2, gaps2) = ([.. Enumerable.Reverse(starts2)], [.. Enumerable.Reverse(gaps2)]);
        var orthologs = Enumerable.Range(0, pairs)
            .Select(i => ("chr1", starts1[i].Start, starts1[i].Start + 10, starts1[i].Gene, "chrA", starts2[i].Start, starts2[i].Start + 10, starts2[i].Gene))
            .OrderBy(_ => random.Next()).ToList();

        var block = FindCollinearBlocks(orthologs, genes1, genes2).Single();

        double logE = Math.Log(2) + Enumerable.Range(1, pairs).Sum(n => Math.Log(n));
        foreach (var starts in new[] { starts1, starts2 })
        {
            for (int i = 1; i < pairs; i++)
                logE += Math.Log(Math.Abs((double)starts[i].Start - starts[i - 1].Start) / Math.Abs(starts[^1].Start - starts[0].Start));
        }

        Assert.That(block.Score, Is.EqualTo(50 * pairs - gaps1.Zip(gaps2, Math.Max).Sum()));
        Assert.That(Math.Log(block.EValue), Is.EqualTo(logE).Within(1e-9 * Math.Abs(logE)));
        Assert.That(block.GenePairs, Is.EqualTo(starts1.Zip(starts2, (a, b) => (a.Gene, b.Gene))));
        Assert.That((block.Block.Strand, block.Block.GeneCount), Is.EqualTo((isInverted ? '-' : '+', pairs)));
        Assert.That((block.Block.Species1Start, block.Block.Species1End), Is.EqualTo((starts1[0].Start, starts1[^1].Start + 10)));

        // Genes "a0", "a1", … with gaps[i] other genes after gene i.
        int[] Gaps(List<(string, int, string)> genes, string chromosome, string prefix, Func<int, int> gap)
        {
            int[] gaps = Enumerable.Range(0, pairs - 1).Select(gap).ToArray();
            int position = 0;
            for (int i = 0; i < pairs; i++)
            {
                position += random.Next(20, 1000);
                genes.Add((chromosome, position, prefix + i));
                for (int j = i < gaps.Length ? gaps[i] : 0; j > 0; j--)
                {
                    position += random.Next(20, 1000);
                    genes.Add((chromosome, position, $"{prefix}x{i}.{j}"));
                }
            }

            return gaps;
        }

        (int Start, string Gene)[] Orthologs(List<(string, int Start, string Gene)> genes, string prefix) =>
            genes.Where(g => !g.Gene.StartsWith(prefix + "x")).Select(g => (g.Start, g.Gene)).ToArray();
    });

    /// <summary>
    /// The multiple alignment has one row per gene. Its depth is the number of block segments that cover the gene, and each
    /// segment names the partner of its own pairs (MCScanX, duplication depth).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property AlignedBlocks_DepthCountsTheSegmentsOverAGene() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int geneCount = random.Next(60, 120);
        var genes = Enumerable.Range(0, geneCount).Select(i => (Chromosome: "chr1", Start: 100 * i, Gene: $"g{i:000}")).ToList();
        var paralogs = new List<(string, int, int, string, string, int, int, string)>();
        for (int copies = random.Next(1, 4); copies > 0; copies--)
        {
            int length = random.Next(8, 15), first = random.Next(geneCount / 2 - length), second = random.Next(geneCount / 2, geneCount - length);
            for (int i = 0; i < length; i++)
                paralogs.Add(("chr1", 100 * (first + i), 100 * (first + i) + 50, genes[first + i].Gene,
                    "chr1", 100 * (second + i), 100 * (second + i) + 50, genes[second + i].Gene));
        }

        var blocks = FindCollinearBlocksWithinGenome(paralogs, genes);
        var rows = AlignCollinearBlocks(blocks, genes.OrderBy(_ => random.Next()));

        Assert.That(blocks, Is.Not.Empty);
        Assert.That(rows.Select(r => r.Gene), Is.EqualTo(genes.Select(g => g.Gene)));
        foreach (var row in rows)
        {
            var covering = blocks.SelectMany((b, index) => new[]
            {
                (Block: index, Genes: b.GenePairs.Select(p => p.Gene1).ToList(), Partners: b.GenePairs.ToDictionary(p => p.Gene1, p => p.Gene2)),
                (Block: index, Genes: b.GenePairs.Select(p => p.Gene2).ToList(), Partners: b.GenePairs.ToDictionary(p => p.Gene2, p => p.Gene1))
            }).Where(s => string.CompareOrdinal(s.Genes.Min(), row.Gene) <= 0 && string.CompareOrdinal(s.Genes.Max(), row.Gene) >= 0)
              .Select(s => new CollinearCell(s.Block, s.Partners.GetValueOrDefault(row.Gene)));

            Assert.That(row.Columns.OfType<CollinearCell>(), Is.EquivalentTo(covering));
            Assert.That(row.Depth, Is.EqualTo(covering.Count()));
        }
    });

    /// <summary>Tandem pairs are the homologous neighbours on one chromosome.</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property TandemPairs_AreHomologousNeighbours() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int geneCount = random.Next(2, 40);
        var genes = Enumerable.Range(0, geneCount).Select(i => (Chromosome: "chr" + i % 3, Start: random.Next(1_000_000) * 40 + i, Gene: "g" + i)).ToList();
        var pairs = Enumerable.Range(0, random.Next(100)).Select(_ => (genes[random.Next(geneCount)].Gene, genes[random.Next(geneCount)].Gene)).ToList();

        var expected = pairs.Where(pair =>
        {
            var (a, b) = (genes.Single(g => g.Gene == pair.Item1), genes.Single(g => g.Gene == pair.Item2));
            return a != b && a.Chromosome == b.Chromosome
                && !genes.Any(g => g.Chromosome == a.Chromosome && g.Start > Math.Min(a.Start, b.Start) && g.Start < Math.Max(a.Start, b.Start));
        }).DistinctBy(pair => string.CompareOrdinal(pair.Item1, pair.Item2) < 0 ? pair : (pair.Item2, pair.Item1)); // .tandem names a pair once

        Assert.That(FindTandemPairs(pairs, genes), Is.EqualTo(expected));
    });

    #endregion

    #region CHROM-SYNT-001: rearrangements

    /// <summary>One rearranged segment between collinear ones is reported as one event of its class at its place.</summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Rearrangements_OnePlantedEvent_IsReportedAlone() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        var blocks = CollinearBlocks(random, random.Next(4, 10));
        int changed = random.Next(1, blocks.Count - 1), size = random.Next(5000, 50_000);
        var block = blocks[changed];
        int end2 = blocks[^1].Species2End;
        string type = new[] { "None", "Inversion", "Translocation", "Duplication", "Deletion", "Insertion" }[random.Next(6)];
        (int Position, int Size) expected = (block.Species1Start, block.Species1End - block.Species1Start);
        switch (type)
        {
            case "Inversion":
                blocks[changed] = block with { Strand = '-' };
                break;
            case "Translocation":
                blocks[changed] = block with { Species2Chromosome = "chr2", Species2Start = 5000, Species2End = 5000 + expected.Size };
                blocks.Add(new SyntenyBlock("chr2", 500_000, 900_000, "chr2", 500_000, 900_000, '+', 5, double.NaN));
                break;
            case "Duplication":
                blocks.Add(block with { Species2Start = end2 + 600_000, Species2End = end2 + 600_000 + expected.Size });
                break;
            case "Deletion": // the sequence before the block is longer in genome 1
                expected = (blocks[changed - 1].Species1End, size);
                blocks = blocks.Select((b, i) => i < changed ? b : b with { Species1Start = b.Species1Start + size, Species1End = b.Species1End + size }).ToList();
                break;
            case "Insertion":
                expected = (blocks[changed - 1].Species1End, size);
                blocks = blocks.Select((b, i) => i < changed ? b : b with { Species2Start = b.Species2Start + size, Species2End = b.Species2End + size }).ToList();
                break;
        }

        var events = DetectRearrangements(blocks.OrderBy(_ => random.Next())).ToList();

        Assert.That(events.Select(e => e.Type), Is.EqualTo(type == "None" ? [] : new[] { type }));
        if (type != "None")
            Assert.That((events[0].Position1, events[0].Size), Is.EqualTo((expected.Position, (int?)expected.Size)).Using<(int, int?)>(
                (a, b) => Math.Abs(a.Item1 - b.Item1) <= 1 && Math.Abs(a.Item2!.Value - b.Item2!.Value) <= 1));
    });

    /// <summary>Collinear blocks at equal distances (500-2000 bp) in both genomes.</summary>
    private static List<SyntenyBlock> CollinearBlocks(Random random, int count)
    {
        var blocks = new List<SyntenyBlock>();
        for (int i = 0, position = 1000; i < count; i++)
        {
            int length = random.Next(10_000, 100_000);
            blocks.Add(new SyntenyBlock("chr1", position, position + length, "chr1", position, position + length, '+', 5, double.NaN));
            position += length + random.Next(500, 2000);
        }

        return blocks;
    }

    #endregion

    #region CHROM-ANEU-001: copy numbers

    /// <summary>
    /// Inverse of the mixture depth/baseline = (p·n + (1 − p)·x)/r (CNVkit, absolute_clonal): the copy number n of the abnormal
    /// cells is recovered whatever the purity p, the ploidy r and the normal copies x.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Aneuploidy_MixtureOfCells_GivesTheCopiesOfTheAbnormalOnes() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int ploidy = random.Next(1, 5), normal = random.Next(0, 5), copies = random.Next(0, 11);
        double purity = 0.1 + 0.9 * random.NextDouble(), baseline = 1 + 99 * random.NextDouble();
        double depth = baseline * (purity * copies + (1 - purity) * normal) / ploidy;

        var state = DetectAneuploidy([("chrX", 1234, depth)], baseline, 1000, ploidy, purity,
            new Dictionary<string, int> { ["chrX"] = normal }).Single();

        Assert.That(state.UnroundedCopyNumber, Is.EqualTo(copies).Within(1e-9));
        Assert.That((state.CopyNumber, state.Start, state.End), Is.EqualTo((copies, 1000, 1999)));
    });

    /// <summary>
    /// A depth that depends on GC content only, log-linearly, is flat after the correction: local linear fits reproduce a
    /// straight line. All bins then have the same copy number.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 20)]
    public Property Aneuploidy_PureGcBias_IsRemoved() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double slope = 4 * random.NextDouble() - 2;
        double[] gc = Enumerable.Range(0, random.Next(100, 400)).Select(_ => 0.3 + 0.3 * random.NextDouble()).ToArray();
        var depths = gc.Select((g, i) => ("chr1", i * 1000, 30 * Math.Exp(slope * (g - 0.45)))).ToList();
        double median = depths.Select(d => d.Item3).Order().ElementAt(gc.Length / 2);

        var states = DetectAneuploidy(depths, median, 1000,
            binGcContent: new Dictionary<string, IReadOnlyList<double>> { ["chr1"] = gc }, gcSpan: 0.3).ToList();

        Assert.That(states, Has.Count.EqualTo(gc.Length));
        Assert.That(states.Max(s => s.UnroundedCopyNumber) - states.Min(s => s.UnroundedCopyNumber), Is.LessThan(1e-6));
        Assert.That(states.Select(s => s.CopyNumber), Is.All.EqualTo(2));
    });

    /// <summary>The GC content of the bins is that of their bases, and N counts neither as GC nor as AT.</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property BinGcContent_IsTheFractionOfEveryBin() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        string sequence = new([.. Enumerable.Range(0, random.Next(200)).Select(_ => "ACGTUNacgtunRY-"[random.Next(15)])]);
        int binSize = random.Next(1, 30);

        var expected = sequence.Chunk(binSize).Select(bin =>
        {
            int gc = bin.Count(c => "GCgc".Contains(c)), at = bin.Count(c => "ATUatu".Contains(c));
            return gc + at == 0 ? double.NaN : gc / (double)(gc + at);
        });

        Assert.That(CalculateBinGcContent(sequence, binSize), Is.EqualTo(expected).Within(1e-15));
    });

    /// <summary>
    /// Exhaustive evaluation of the arm rule of Taylor et al. (2018): of all segments between two altered states with at most the
    /// allowed unaltered share, the longest decides by its share of the region.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property ArmLevelAneuploidy_EqualsTheExhaustiveSearch() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int expectedCopies = random.Next(1, 4);
        var states = new List<CopyNumberState>();
        int position = 0;
        for (int i = random.Next(1, 25); i > 0; i--)
        {
            position += random.Next(3) == 0 ? random.Next(50) : 0; // assembly gap
            int length = random.Next(1, 40);
            int copies = random.Next(2) == 0 ? expectedCopies : random.Next(5);
            states.Add(new CopyNumberState("chr1", position, position + length - 1, copies, 0, copies));
            position += length;
        }

        int centromereStart = random.Next(position + 10), centromereEnd = centromereStart + random.Next(20);
        double[] steps = [0.1, 0.2, 0.25, 0.5, 0.8, 1.0];
        double partial = steps[random.Next(4)], complete = steps[random.Next(Array.IndexOf(steps, partial), 6)], interruption = random.Next(5) / 10.0;

        var events = IdentifyArmLevelAneuploidy(states.OrderBy(_ => random.Next()),
            new Dictionary<string, (int, int)> { ["chr1"] = (centromereStart, centromereEnd) }, expectedCopies,
            armFraction: complete, partialFraction: partial, maxInterruption: interruption);

        // Copy number of every base with a state, by region.
        var bases = states.SelectMany(s => Enumerable.Range(s.Start, s.End - s.Start + 1).Select(p => (Position: p, s.CopyNumber))).ToList();
        var expected = new List<(string, string, double)>();
        foreach (var (region, isIn) in new (string, Func<int, bool>)[]
        {
            ("p", p => p < centromereStart), ("q", p => p >= centromereEnd), ("whole", p => p < centromereStart || p >= centromereEnd)
        })
        {
            int[] copies = bases.Where(b => isIn(b.Position)).Select(b => b.CopyNumber).ToArray();
            Add("Gain", c => c > expectedCopies);
            Add("Loss", c => c < expectedCopies);

            void Add(string direction, Func<int, bool> isAltered)
            {
                int[] altered = [0, .. copies.Select((_, i) => copies[..(i + 1)].Count(isAltered))];
                int longest = 0;
                for (int from = 0; from < copies.Length; from++)
                {
                    for (int to = from + longest + 1; to <= copies.Length; to++)
                    {
                        // In tenths, to compare exactly.
                        int unaltered = to - from - (altered[to] - altered[from]);
                        if (isAltered(copies[from]) && isAltered(copies[to - 1]) && 10 * unaltered <= (int)Math.Round(10 * interruption) * (to - from))
                            longest = to - from;
                    }
                }

                double fraction = longest / (double)copies.Length;
                if (longest > 0 && fraction >= partial)
                    expected.Add((region, fraction >= complete ? direction : "Partial" + direction, fraction));
            }
        }

        Assert.That(events.Select(e => (e.Region, e.Type, e.Fraction)), Is.EqualTo(expected));
        foreach (var e in events)
        {
            Assert.That(states.Any(s => s.Start <= e.Start && e.Start <= s.End && IsAltered(s)), "the segment starts with an altered state");
            Assert.That(states.Any(s => s.Start <= e.End && e.End <= s.End && IsAltered(s)), "the segment ends with an altered state");

            bool IsAltered(CopyNumberState s) => e.Type.EndsWith("Gain") ? s.CopyNumber > expectedCopies : s.CopyNumber < expectedCopies;
        }
    });

    #endregion

    #region CHROM-KARYO-001: ploidy from an uncalibrated profile

    /// <summary>No candidate of the grid has a smaller sum of squares (Ginkgo), and the copy numbers are the rounded depths.</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property SegmentedPloidy_MinimisesTheSumOfSquares() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[] depths = Enumerable.Range(0, random.Next(1, 60)).Select(_ => random.Next(6) + 0.1 * random.NextDouble()).ToArray();
        double mean = depths.Average();

        var estimate = EstimatePloidyFromSegmentedDepth(depths);

        double Error(double ploidy) => depths.Sum(d => Math.Pow(d / mean * ploidy - Math.Round(d / mean * ploidy), 2));
        Assert.That(estimate.SumOfSquares, Is.EqualTo(Error(estimate.Ploidy)).Within(1e-9));
        Assert.That(estimate.SumOfSquares, Is.LessThanOrEqualTo(Enumerable.Range(0, 91).Min(i => Error(1.5 + 0.05 * i)) + 1e-9));
        Assert.That(estimate.CopyNumbers, Is.EqualTo(depths.Select(d => (int)Math.Round(d / mean * estimate.Ploidy))));
        Assert.That(estimate.Ploidy, Is.InRange(1.5, 6.0));
    });

    #endregion
}
