using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic tests for collinear blocks, rearrangements and copy numbers.
/// Units: CHROM-SYNT-001, CHROM-ANEU-001, CHROM-KARYO-001.
///
/// Relations, from the definitions:
///   • SWAP:   exchanging the two genomes exchanges the sides of a block, and deletions with insertions.
///   • MIRROR: turning one genome around turns the orientation of every block.
///   • ORDER:  the order of the input carries no information.
///   • SCALE:  depths have no unit: depth and baseline times the same factor are the same copy numbers.
///   • LOCAL:  another chromosome does not change the calls of the first.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class ChromosomeStructureMetamorphicTests
{
    #region Collinear blocks — SWAP, MIRROR, ORDER

    private const int GenomeLength = 1_000_000;

    /// <summary>
    /// Runs of 10-20 ortholog pairs in either orientation, each at its own place in both genomes and with a pair of genes
    /// missing here and there. Runs are more than the 25 genes that MCScanX bridges apart.
    /// </summary>
    private static (List<(string, int, int, string, string, int, int, string)> Orthologs,
        List<(string Chromosome, int Start, string Gene)> Genes1, List<(string Chromosome, int Start, string Gene)> Genes2) Genomes(int seed)
    {
        var random = new Random(seed);
        var genes1 = Enumerable.Range(0, 400).Select(i => (Chromosome: "chr1", Start: 1000 + 2000 * i, Gene: "a" + i)).ToList();
        var genes2 = Enumerable.Range(0, 400).Select(i => (Chromosome: "chr1", Start: 1500 + 2000 * i, Gene: "b" + i)).ToList();
        int[] places = [.. Enumerable.Range(0, 8).OrderBy(_ => random.Next())];
        var orthologs = new List<(string, int, int, string, string, int, int, string)>();
        for (int run = 0; run < 6; run++)
        {
            int length = random.Next(10, 21);
            bool isInverted = random.Next(2) == 0;
            for (int i = 0; i < length; i++)
            {
                if (i % 5 == 3)
                    continue;
                var a = genes1[50 * run + i];
                var b = genes2[50 * places[run] + (isInverted ? length - 1 - i : i)];
                orthologs.Add((a.Chromosome, a.Start, a.Start + 900, a.Gene, b.Chromosome, b.Start, b.Start + 900, b.Gene));
            }
        }

        return (orthologs, genes1, genes2);
    }

    private static IEnumerable<string> Describe(IEnumerable<CollinearBlock> blocks) => blocks.Select(b =>
        $"{b.Block.Strand} {b.Score} {b.EValue:E6} {string.Join(' ', b.GenePairs.Select(p => p.Gene1 + "=" + p.Gene2).Order())}");

    private static (string, int, int, string, string, int, int, string) Swap((string, int, int, string, string, int, int, string) p) =>
        (p.Item5, p.Item6, p.Item7, p.Item8, p.Item1, p.Item2, p.Item3, p.Item4);

    [Test]
    public void CollinearBlocks_GenomesSwapped_AreTheSameBlocks([Range(1, 8)] int seed)
    {
        var (orthologs, genes1, genes2) = Genomes(seed);

        var blocks = FindCollinearBlocks(orthologs, genes1, genes2);
        var swapped = FindCollinearBlocks(orthologs.Select(Swap), genes2, genes1)
            .Select(b => b with { GenePairs = b.GenePairs.Select(p => (p.Gene2, p.Gene1)).ToList() });

        Assert.That(blocks, Has.Count.EqualTo(6));
        Assert.That(Describe(swapped), Is.EquivalentTo(Describe(blocks)));
    }

    [Test]
    public void CollinearBlocks_SecondGenomeTurnedAround_ChangeTheirOrientationOnly([Range(1, 8)] int seed)
    {
        var (orthologs, genes1, genes2) = Genomes(seed);
        const int geneLength = 900;

        var blocks = FindCollinearBlocks(orthologs, genes1, genes2);
        var turned = FindCollinearBlocks(
            orthologs.Select(p => (p.Item1, p.Item2, p.Item3, p.Item4, p.Item5, GenomeLength - p.Item7, GenomeLength - p.Item6, p.Item8)),
            genes1, genes2.Select(g => (g.Chromosome, GenomeLength - g.Start - geneLength, g.Gene)));

        Assert.That(Describe(turned.Select(b => b with { Block = b.Block with { Strand = b.Block.Strand == '+' ? '-' : '+' } })),
            Is.EquivalentTo(Describe(blocks)));
    }

    /// <summary>
    /// A genome written behind the other one has the blocks between them as its duplicated segments: the within-genome search is
    /// the same algorithm on one gene list.
    /// </summary>
    [Test]
    public void CollinearBlocks_BothGenomesAsTwoChromosomesOfOne_AreTheSame([Range(1, 8)] int seed)
    {
        var (orthologs, genes1, genes2) = Genomes(seed);
        var random = new Random(seed);

        var between = FindCollinearBlocks(orthologs, genes1, genes2);
        var within = FindCollinearBlocksWithinGenome(
            orthologs.Select(p => p with { Item5 = "chr2" }).Select(p => random.Next(2) == 0 ? Swap(p) : p).OrderBy(_ => random.Next()),
            genes1.Concat(genes2.Select(g => g with { Chromosome = "chr2" })));

        Assert.That(Describe(within), Is.EquivalentTo(Describe(between)));
    }

    #endregion

    #region Rearrangements — SWAP, ORDER, SHIFT

    private static List<SyntenyBlock> RearrangedBlocks(int seed)
    {
        var random = new Random(seed);
        var pieces = Enumerable.Range(0, 30).Select(i => (Index: i, Length: random.Next(5000, 40_000), Kind: random.Next(8))).ToList();
        var place2 = new int[pieces.Count];
        var order = pieces.Where(p => p.Kind != 0).Concat(pieces.Where(p => p.Kind == 0)).ToList(); // kind 0 moves behind the others
        int position = 1000;
        foreach (var piece in order)
        {
            position += random.Next(100, 900);
            if (piece.Kind == 1)
                position += random.Next(3000, 20_000);
            place2[piece.Index] = position;
            position += piece.Length;
        }

        var blocks = new List<SyntenyBlock>();
        position = 1000;
        foreach (var piece in pieces)
        {
            position += random.Next(100, 900);
            if (piece.Kind == 2)
                position += random.Next(3000, 20_000);
            blocks.Add(new SyntenyBlock("chr1", position, position + piece.Length, "chr1", place2[piece.Index], place2[piece.Index] + piece.Length,
                piece.Kind == 3 ? '-' : '+', 5, double.NaN));
            position += piece.Length;
        }

        return blocks;
    }

    [Test]
    public void Rearrangements_BlockOrder_DoesNotMatter([Range(1, 10)] int seed)
    {
        var blocks = RearrangedBlocks(seed);
        var random = new Random(seed);

        Assert.That(DetectRearrangements(blocks.OrderBy(_ => random.Next())), Is.EqualTo(DetectRearrangements(blocks)));
    }

    [Test]
    public void Rearrangements_GenomesSwapped_ExchangeDeletionsAndInsertions([Range(1, 10)] int seed)
    {
        var blocks = RearrangedBlocks(seed);

        var events = Count(DetectRearrangements(blocks));
        var swapped = Count(DetectRearrangements(blocks.Select(b => new SyntenyBlock(
            b.Species2Chromosome, b.Species2Start, b.Species2End, b.Species1Chromosome, b.Species1Start, b.Species1End, b.Strand, b.GeneCount, b.SequenceIdentity))));

        Assert.That(events.Values.Sum(), Is.Positive);
        foreach (var (type, other) in new[] { ("Deletion", "Insertion"), ("Insertion", "Deletion"), ("Inversion", "Inversion") })
            Assert.That(swapped.GetValueOrDefault(other), Is.EqualTo(events.GetValueOrDefault(type)), type);

        static Dictionary<string, int> Count(IEnumerable<ChromosomalRearrangement> events) => events.GroupBy(e => e.Type).ToDictionary(g => g.Key, g => g.Count());
    }

    [Test]
    public void Rearrangements_SequenceBeforeTheBlocks_MovesTheEvents([Range(1, 5)] int seed)
    {
        var blocks = RearrangedBlocks(seed);

        var moved = DetectRearrangements(blocks.Select(b => b with { Species1Start = b.Species1Start + 70_000, Species1End = b.Species1End + 70_000 }));

        Assert.That(moved.Select(e => (e.Type, e.Position1 - 70_000, e.Size)),
            Is.EqualTo(DetectRearrangements(blocks).Select(e => (e.Type, e.Position1, e.Size))));
    }

    /// <summary>
    /// The ratio only decides how unequal distances are named: with diverged regions reported, a larger ratio turns deletions and
    /// insertions into them, and the other events stay.
    /// </summary>
    [Test]
    public void Rearrangements_LargerAsymmetryRatio_OnlyRenamesGaps([Range(1, 10)] int seed)
    {
        var blocks = RearrangedBlocks(seed);
        string[] gapTypes = ["Deletion", "Insertion", "DivergedRegion"];
        int previous = int.MaxValue;
        string[]? others = null;
        int? gaps = null;
        foreach (double ratio in new[] { 1, 2, 5, double.PositiveInfinity })
        {
            var events = DetectRearrangements(blocks, ratio, reportDivergedRegions: true).ToList();
            string[] rest = events.Where(e => !gapTypes.Contains(e.Type)).Select(e => e.ToString()).ToArray();
            int unequal = events.Count(e => e.Type is "Deletion" or "Insertion");

            Assert.That(rest, Is.EqualTo(others ??= rest));
            Assert.That(events.Count - rest.Length, Is.EqualTo(gaps ??= events.Count - rest.Length));
            Assert.That(unequal, Is.LessThanOrEqualTo(previous));
            previous = unequal;
        }

        Assert.That(previous, Is.Zero, "every distance is positive in both genomes");
    }

    #endregion

    #region Copy numbers — SCALE, LOCAL, ORDER

    private static List<(string Chromosome, int Position, double Depth)> Depths(int seed)
    {
        var random = new Random(seed);
        return Enumerable.Range(0, 300).Select(i => ("chr" + i / 100, i % 100 * 1000 + random.Next(1000), 30 * random.Next(5) / 2.0 + random.NextDouble())).ToList();
    }

    private static Dictionary<string, IReadOnlyList<double>> GcContent(int seed)
    {
        var random = new Random(1000 + seed);
        return Enumerable.Range(0, 3).ToDictionary(c => "chr" + c, _ => (IReadOnlyList<double>)Enumerable.Range(0, 100).Select(_ => 0.3 + 0.3 * random.NextDouble()).ToArray());
    }

    [Test]
    public void Aneuploidy_DepthAndBaselineScaled_GiveTheSameCopyNumbers([Range(1, 5)] int seed, [Values] bool correctGc)
    {
        var gc = correctGc ? GcContent(seed) : null;
        const double factor = 7.3;

        var states = DetectAneuploidy(Depths(seed), 30, 1000, purity: 0.7, binGcContent: gc, gcSpan: 0.3).ToList();
        var scaled = DetectAneuploidy(Depths(seed).Select(d => d with { Depth = d.Depth * factor }), 30 * factor, 1000,
            purity: 0.7, binGcContent: gc, gcSpan: 0.3).ToList();

        Assert.That(scaled.Select(s => s.UnroundedCopyNumber), Is.EqualTo(states.Select(s => s.UnroundedCopyNumber)).Within(1e-9));
        Assert.That(scaled.Select(s => (s.Chromosome, s.Start)), Is.EqualTo(states.Select(s => (s.Chromosome, s.Start))));
    }

    /// <summary>
    /// A bias that is the same factor in every bin of equal GC content is what the correction removes: adding it changes nothing.
    /// </summary>
    [Test]
    public void Aneuploidy_LogLinearGcBiasAdded_IsRemovedByTheCorrection([Range(1, 5)] int seed)
    {
        var gc = GcContent(seed);
        var biased = Depths(seed).Select(d => d with { Depth = d.Depth * Math.Exp(3 * (gc[d.Chromosome][d.Position / 1000] - 0.45)) }).ToList();

        double[] plain = Ratios(Depths(seed)), corrected = Ratios(biased);

        // The robust weights of the fit see the same residuals, so only the common scale (a median) can differ.
        Assert.That(corrected.Zip(plain, (a, b) => a / b), Is.All.EqualTo(corrected[0] / plain[0]).Within(1e-6));

        double[] Ratios(IEnumerable<(string, int, double)> depths) =>
            DetectAneuploidy(depths, 30, 1000, binGcContent: gc, gcSpan: 0.3).Select(s => s.UnroundedCopyNumber).ToArray();
    }

    [Test]
    public void ArmLevelAneuploidy_AnotherChromosome_DoesNotChangeTheCalls([Range(1, 5)] int seed)
    {
        var states = DetectAneuploidy(Depths(seed), 30, 1000).ToList();
        var centromeres = new Dictionary<string, (int, int)> { ["chr0"] = (30_000, 35_000), ["chr1"] = (60_000, 60_000) };

        var together = IdentifyArmLevelAneuploidy(states, centromeres, partialFraction: 0.05);

        Assert.That(together, Is.EqualTo(states.GroupBy(s => s.Chromosome).SelectMany(c => IdentifyArmLevelAneuploidy(c, centromeres, partialFraction: 0.05))));
        Assert.That(together, Is.Not.Empty);
    }

    /// <summary>One copy more everywhere, also in the normal state, exchanges nothing: gains and losses are relative.</summary>
    [Test]
    public void ArmLevelAneuploidy_AllCopiesAndTheExpectedOnesRaised_GivesTheSameEvents([Range(1, 5)] int seed)
    {
        var states = DetectAneuploidy(Depths(seed), 30, 1000).ToList();

        var events = IdentifyArmLevelAneuploidy(states, partialFraction: 0.05);
        var raised = IdentifyArmLevelAneuploidy(states.Select(s => s with { CopyNumber = s.CopyNumber + 1 }), expectedPloidyLevel: 3, partialFraction: 0.05);

        Assert.That(raised.Select(e => e with { CopyNumber = e.CopyNumber - 1 }), Is.EqualTo(events));
    }

    [Test]
    public void SegmentedPloidy_ScaledProfile_IsTheSame([Range(1, 5)] int seed)
    {
        var random = new Random(seed);
        double[] depths = Enumerable.Range(0, 80).Select(_ => 17.0 * random.Next(1, 5) + random.NextDouble()).ToArray();

        var estimate = EstimatePloidyFromSegmentedDepth(depths);
        var scaled = EstimatePloidyFromSegmentedDepth(depths.Select(d => 3.7 * d));

        Assert.That(scaled.Ploidy, Is.EqualTo(estimate.Ploidy).Within(1e-12));
        Assert.That(scaled.CopyNumbers, Is.EqualTo(estimate.CopyNumbers));
    }

    #endregion
}
