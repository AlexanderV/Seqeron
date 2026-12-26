using Gene = Seqeron.Genomics.Analysis.ComparativeGenomics.Gene;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests (degenerate and malformed input) for DCJ / DCJ-indel sorting, signed reversal sorting, unshared gene
/// segments, common intervals / gene teams (linear and circular) and the windowed dot plot: every input gives a
/// well-formed result or the documented exception.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class ComparativeGenomeSortingFuzzTests
{
    private static readonly IReadOnlyList<Gene> None = [];
    private static readonly Dictionary<string, string> NoMap = [];

    private static List<Gene> Genes(string chromosome, params string[] ids) =>
        ids.Select((id, i) => new Gene(id, chromosome, i, i, '+')).ToList();

    [Test]
    public void Dcj_EmptyAndDisjointGenomes_AreWellDefined()
    {
        ComparativeGenomics.CalculateDcjDistance(None, None, NoMap).Should().Be(0);
        ComparativeGenomics.CalculateDcjIndelDistance(None, None, NoMap).Should().Be(0);
        ComparativeGenomics.SortByDcj(None, None, NoMap).Should().BeEmpty();
        ComparativeGenomics.SortByDcjIndel(None, None, NoMap).Should().BeEmpty();
        ComparativeGenomics.FindUnsharedGeneSegments(None, None, NoMap).Should().BeEmpty();

        // One chromosome of unique genes is one segment: deleted (or inserted) in one operation.
        var only = Genes("c", "a", "b", "c");
        foreach (var circular in new[] { Array.Empty<string>(), ["c"] })
        {
            ComparativeGenomics.CalculateDcjDistance(only, None, NoMap, circular).Should().Be(0, "no common gene");
            ComparativeGenomics.CalculateDcjIndelDistance(only, None, NoMap, circular).Should().Be(1);
            ComparativeGenomics.CalculateDcjIndelDistance(None, only, NoMap, circular).Should().Be(1);
            ComparativeGenomics.SortByDcjIndel(only, None, NoMap, circular).Should().ContainSingle()
                .Which.Type.Should().Be(ComparativeGenomics.DcjOperationType.Deletion);
        }

        // Map entries naming genes that do not exist pair nothing.
        ComparativeGenomics.CalculateDcjDistance(only, only, new Dictionary<string, string> { ["zz"] = "yy" }).Should().Be(0);
    }

    [Test]
    public void Rearrangement_NullOrManyToOneInput_Throws()
    {
        var genes = Genes("c", "a", "b");
        var map = new Dictionary<string, string> { ["a"] = "a", ["b"] = "a" };

        Action[] manyToOne =
        [
            () => ComparativeGenomics.CalculateDcjDistance(genes, genes, map),
            () => ComparativeGenomics.CalculateDcjIndelDistance(genes, genes, map),
            () => ComparativeGenomics.SortByDcj(genes, genes, map).ToList(),
            () => ComparativeGenomics.SortByDcjIndel(genes, genes, map),
            () => ComparativeGenomics.FindUnsharedGeneSegments(genes, genes, map).ToList(),
        ];
        foreach (var call in manyToOne)
            call.Should().Throw<ArgumentException>();

        Action[] nulls =
        [
            () => ComparativeGenomics.CalculateDcjDistance(null!, genes, map),
            () => ComparativeGenomics.CalculateDcjIndelDistance(genes, null!, map),
            () => ComparativeGenomics.SortByDcj(genes, genes, null!),
            () => ComparativeGenomics.SortByDcjIndel(null!, genes, map),
            () => ComparativeGenomics.FindUnsharedGeneSegments(genes, null!, map),
        ];
        foreach (var call in nulls)
            call.Should().Throw<ArgumentNullException>();
    }

    [Test]
    public void Reversals_MalformedInput_Throws_AndEmptyIsSorted()
    {
        ComparativeGenomics.CalculateSignedReversalDistance([], [], circular: true).Should().Be(0);
        ComparativeGenomics.SortBySignedReversals([], [], circular: true).Should().BeEmpty();
        ComparativeGenomics.SortByReversals([], [], circular: true).Should().BeEmpty();

        foreach (var (a, b) in new (int[], int[])[]
                 {
                     ([1, 2], [1]), ([1, 1], [1, 2]), ([1, 2], [1, 3]), ([0, 1], [1, 0]),
                 })
        {
            Action distance = () => ComparativeGenomics.CalculateSignedReversalDistance(a, b);
            Action sort = () => ComparativeGenomics.SortBySignedReversals(a, b).ToList();
            distance.Should().Throw<ArgumentException>();
            sort.Should().Throw<ArgumentException>();
        }

        Action budget = () => ComparativeGenomics.SortByReversals([1, 2], [2, 1], maxSearchNodes: -1);
        budget.Should().Throw<ArgumentOutOfRangeException>();
    }

    [Test]
    public void ClustersAndTeams_InvariantUnderGroupRenamingGenomeOrderAndRotation()
    {
        var random = new Random(1810);
        for (int trial = 0; trial < 150; trial++)
        {
            int genomeCount = 2 + random.Next(2);
            var genomes = new List<List<Gene>>();
            var groups = new Dictionary<string, string>();
            for (int g = 0; g < genomeCount; g++)
            {
                var genes = new List<Gene>();
                int length = random.Next(9);
                for (int i = 0; i < length; i++)
                {
                    string id = $"t{g}_{i}";
                    genes.Add(new Gene(id, $"G{g}", i, i, '+'));
                    if (random.Next(5) > 0)
                        groups[id] = "f" + random.Next(5); // repeated groups (paralogs) and ungrouped genes
                }

                genomes.Add(genes);
            }

            var circular = Enumerable.Range(0, genomeCount).Where(_ => random.Next(2) == 0).Select(g => $"G{g}").ToList();
            int maxGap = random.Next(3);
            List<string> Run(IReadOnlyList<List<Gene>> input, IReadOnlyDictionary<string, string> map) =>
                ComparativeGenomics.FindConservedClusters(input, map, 2, maxGap, circular)
                    .Select(c => string.Join(",", c.OrderBy(x => x, StringComparer.Ordinal)))
                    .OrderBy(x => x, StringComparer.Ordinal).ToList();

            var expected = Run(genomes, groups);
            expected.Should().OnlyHaveUniqueItems();

            var rewritten = genomes.Select(genome =>
            {
                if (genome.Count == 0 || !circular.Contains(genome[0].GenomeId))
                    return genome.AsEnumerable().Reverse().ToList(); // a linear chromosome read from the other end
                int cut = random.Next(genome.Count);
                return genome.Skip(cut).Concat(genome.Take(cut)).ToList();
            }).Reverse().ToList();
            Run(rewritten, groups).Should().Equal(expected, $"trial {trial}");

            var renamed = groups.ToDictionary(p => p.Key, p => "zz" + p.Value);
            Run(genomes, renamed).Select(c => c.Replace("zz", "")).Should().Equal(expected);

            if (maxGap > 0)
            {
                ComparativeGenomics.FindGeneTeams(genomes, groups, maxGap, 2, circular)
                    .Should().HaveCount(expected.Count, "FindConservedClusters with a gap is FindGeneTeams");
            }
        }
    }

    [Test]
    public void GeneTeams_DegenerateInput()
    {
        var one = new List<IReadOnlyList<Gene>> { Genes("c", "a", "b") };
        var map = new Dictionary<string, string> { ["a"] = "f", ["b"] = "g" };
        ComparativeGenomics.FindGeneTeams(one, map, 0, circularChromosomes: ["c"]).Should().BeEmpty("one genome");
        ComparativeGenomics.FindGeneTeams([None, None], NoMap, int.MaxValue).Should().BeEmpty();
        Action negative = () => ComparativeGenomics.FindGeneTeams(one, map, -1);
        negative.Should().Throw<ArgumentOutOfRangeException>();
        Action nullGenomes = () => ComparativeGenomics.FindGeneTeams(null!, map, 1);
        nullGenomes.Should().Throw<ArgumentNullException>();
    }

    [Test]
    public void WindowedDotPlot_RandomText_IsTransposable_AndMonotoneInThreshold()
    {
        var random = new Random(1811);
        const string alphabet = "ACGTNacgtXEFQ*- ";
        string Text(int length) => new(Enumerable.Range(0, length).Select(_ => alphabet[random.Next(alphabet.Length)]).ToArray());
        static HashSet<(int, int)> Cells(IEnumerable<ComparativeGenomics.DotPlotSegment> segments) =>
            segments.SelectMany(s => Enumerable.Range(0, s.Length).Select(k => (s.X + k, s.Y + k))).ToHashSet();

        for (int trial = 0; trial < 200; trial++)
        {
            string a = Text(random.Next(30)), b = Text(random.Next(30));
            int window = 1 + random.Next(6), threshold = random.Next(-5, 30);

            var low = ComparativeGenomics.GenerateWindowedDotPlot(a, b, window, threshold).ToList();
            low.Should().OnlyContain(s => s.Length >= window && s.X >= 0 && s.Y >= 0
                && s.X + s.Length <= a.Length && s.Y + s.Length <= b.Length);
            ComparativeGenomics.GenerateWindowedDotPlot(b, a, window, threshold)
                .Select(s => (s.Y, s.X, s.Length)).Should().BeEquivalentTo(low.Select(s => (s.X, s.Y, s.Length)));
            Cells(ComparativeGenomics.GenerateWindowedDotPlot(a, b, window, threshold + 5))
                .IsSubsetOf(Cells(low)).Should().BeTrue("a higher threshold plots no new residue pair");
        }

        ComparativeGenomics.GenerateWindowedDotPlot(null!, "ACGT").Should().BeEmpty();
        Action window0 = () => ComparativeGenomics.GenerateWindowedDotPlot("ACGT", "ACGT", 0);
        window0.Should().Throw<ArgumentOutOfRangeException>();
    }
}
