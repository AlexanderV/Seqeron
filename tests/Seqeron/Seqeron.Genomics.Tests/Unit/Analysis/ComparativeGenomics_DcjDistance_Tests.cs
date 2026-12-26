// COMPGEN-REARR-001 — double cut and join (DCJ) distance and optimal sorting scenario
// Evidence: docs/Evidence/COMPGEN-REARR-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-REARR-001.md
// Sources: Yancopoulos S, Attie O, Friedberg R (2005) Bioinformatics 21:3340-3346 (DCJ, d = b - c).
//          Bergeron A, Mixtacki J, Stoye J (2006) WABI, LNBI 4175:163-173 (d = N - (C + I/2), Algorithm 2,
//          Example 3).
// Oracle: breadth-first search over all DCJ operations (definition 1 of Bergeron et al.), written here
//         independently of the library.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_DcjDistance_Tests
{
    #region Helpers

    // A genome is written as chromosomes separated by '|', genes by ' ', '-' = reverse strand,
    // a leading "o:" marks a circular chromosome: "a c -d|o:b e|f g".
    private sealed record Genome(List<ComparativeGenomics.Gene> Genes, List<string> Circular);

    private static Genome Parse(string text, string genome)
    {
        var genes = new List<ComparativeGenomics.Gene>();
        var circular = new List<string>();
        var chromosomes = text.Split('|');
        for (int c = 0; c < chromosomes.Length; c++)
        {
            string name = $"{genome}{c}";
            string body = chromosomes[c];
            if (body.StartsWith("o:", StringComparison.Ordinal))
            {
                circular.Add(name);
                body = body[2..];
            }

            foreach (var token in body.Split(' ', StringSplitOptions.RemoveEmptyEntries))
            {
                char strand = token[0] == '-' ? '-' : '+';
                genes.Add(new($"{genome}_{token.TrimStart('-')}", name, genes.Count * 100, genes.Count * 100 + 50, strand));
            }
        }

        return new(genes, circular);
    }

    private static (int Distance, List<ComparativeGenomics.DcjOperation> Scenario) Solve(string a, string b)
    {
        var g1 = Parse(a, "A");
        var g2 = Parse(b, "B");
        var map = g1.Genes
            .Where(g => g2.Genes.Any(h => h.Id[2..] == g.Id[2..]))
            .ToDictionary(g => g.Id, g => "B_" + g.Id[2..]);
        var circular = g1.Circular.Concat(g2.Circular).ToList();
        return (ComparativeGenomics.CalculateDcjDistance(g1.Genes, g2.Genes, map, circular),
            ComparativeGenomics.SortByDcj(g1.Genes, g2.Genes, map, circular).ToList());
    }

    // Genome as the set of its adjacencies; extremity = 2*gene (tail) or 2*gene+1 (head).
    private static string Key(IEnumerable<(int, int)> adjacencies) =>
        string.Join(";", adjacencies.Select(a => a.Item1 < a.Item2 ? a : (a.Item2, a.Item1))
            .OrderBy(a => a.Item1).Select(a => $"{a.Item1},{a.Item2}"));

    private static List<(int, int)> Adjacencies(string key) =>
        key.Length == 0
            ? []
            : key.Split(';').Select(p => p.Split(',')).Select(p => (int.Parse(p[0]), int.Parse(p[1]))).ToList();

    private static IEnumerable<string> DcjNeighbours(string key, int genes)
    {
        var adj = Adjacencies(key);
        var used = adj.SelectMany(a => new[] { a.Item1, a.Item2 }).ToHashSet();
        var telomeres = Enumerable.Range(0, 2 * genes).Where(x => !used.Contains(x)).ToList();

        IEnumerable<(int, int)> Without(params int[] indices) => adj.Where((_, i) => !indices.Contains(i));

        for (int i = 0; i < adj.Count; i++)
        {
            var (p, q) = adj[i];
            for (int j = i + 1; j < adj.Count; j++)
            {
                var (r, s) = adj[j];
                yield return Key(Without(i, j).Append((p, r)).Append((s, q)));
                yield return Key(Without(i, j).Append((p, s)).Append((q, r)));
            }

            yield return Key(Without(i));
            foreach (int r in telomeres)
            {
                yield return Key(Without(i).Append((p, r)));
                yield return Key(Without(i).Append((q, r)));
            }
        }

        for (int i = 0; i < telomeres.Count; i++)
            for (int j = i + 1; j < telomeres.Count; j++)
                yield return Key(adj.Append((telomeres[i], telomeres[j])));
    }

    private static Dictionary<string, int> Bfs(string source, int genes)
    {
        var distance = new Dictionary<string, int> { [source] = 0 };
        var queue = new Queue<string>([source]);
        while (queue.Count > 0)
        {
            var current = queue.Dequeue();
            foreach (var next in DcjNeighbours(current, genes))
            {
                if (distance.TryAdd(next, distance[current] + 1))
                    queue.Enqueue(next);
            }
        }

        return distance;
    }

    // Text form of an adjacency set: linear chromosomes from a telomere, then circles.
    private static string Text(string key, int genes)
    {
        var mate = new Dictionary<int, int>();
        foreach (var (p, q) in Adjacencies(key))
        {
            mate[p] = q;
            mate[q] = p;
        }

        var seen = new HashSet<int>();
        var chromosomes = new List<string>();
        void Walk(int entry, string prefix)
        {
            var tokens = new List<string>();
            int? e = entry;
            while (e is { } x && seen.Add(x / 2))
            {
                tokens.Add((x % 2 == 0 ? "" : "-") + $"g{x / 2}");
                e = mate.TryGetValue(x ^ 1, out var m) ? m : null;
            }

            chromosomes.Add(prefix + string.Join(" ", tokens));
        }

        for (int x = 0; x < 2 * genes; x++)
            if (!mate.ContainsKey(x) && !seen.Contains(x / 2))
                Walk(x, "");
        for (int g = 0; g < genes; g++)
            if (!seen.Contains(g))
                Walk(2 * g, "o:");
        return string.Join("|", chromosomes);
    }

    private static string KeyOf(IReadOnlyList<ComparativeGenomics.DcjChromosome> genome)
    {
        var adjacencies = new List<(int, int)>();
        foreach (var chromosome in genome)
        {
            var ends = chromosome.Genes.Select(g =>
            {
                int tail = 2 * int.Parse(g.GeneId[3..]);
                return g.Strand == '+' ? (Left: tail, Right: tail + 1) : (Left: tail + 1, Right: tail);
            }).ToList();
            for (int i = 1; i < ends.Count; i++)
                adjacencies.Add((ends[i - 1].Right, ends[i].Left));
            if (chromosome.IsCircular)
                adjacencies.Add((ends[^1].Right, ends[0].Left));
        }

        return Key(adjacencies);
    }

    #endregion

    // Bergeron, Mixtacki & Stoye 2006, Examples 3-4: d_DCJ(A, B) = 5 for
    // A = {(a, c, -d), circular (b, e), (f, g)} and B = {circular (a, b), (c, d), (e), circular (f, g)}.
    [Test]
    public void Dcj_PublishedExample_DistanceIsFive()
    {
        var (distance, scenario) = Solve("a c -d|o:b e|f g", "o:a b|c d|e|o:f g");

        Assert.That(distance, Is.EqualTo(5));
        Assert.That(scenario, Has.Count.EqualTo(5), "an optimal scenario has d operations");
    }

    // One operation of each kind (Bergeron, Mixtacki & Stoye 2006, section 2, figures 2-4).
    [TestCase("a b c", "a -b c", ComparativeGenomics.DcjOperationType.Inversion)]
    [TestCase("o:a b c", "o:a -b c", ComparativeGenomics.DcjOperationType.Inversion)]
    [TestCase("a b|c d", "a d|c b", ComparativeGenomics.DcjOperationType.Translocation)]
    [TestCase("a b|c d", "a b c d", ComparativeGenomics.DcjOperationType.Fusion)]
    [TestCase("a b c d", "a b|c d", ComparativeGenomics.DcjOperationType.Fission)]
    [TestCase("a b c", "o:a b c", ComparativeGenomics.DcjOperationType.Circularization)]
    [TestCase("o:a b c", "b c a", ComparativeGenomics.DcjOperationType.Linearization)]
    [TestCase("a b c d", "a d|o:b c", ComparativeGenomics.DcjOperationType.Excision)]
    [TestCase("a d|o:b c", "a b c d", ComparativeGenomics.DcjOperationType.Integration)]
    [TestCase("o:a b|o:c d", "o:a b c d", ComparativeGenomics.DcjOperationType.CircularFusion)]
    [TestCase("o:a b c d", "o:a b|o:c d", ComparativeGenomics.DcjOperationType.CircularFission)]
    public void Dcj_SingleOperation_IsNamed(string a, string b, ComparativeGenomics.DcjOperationType expected)
    {
        var (distance, scenario) = Solve(a, b);

        Assert.That(distance, Is.EqualTo(1));
        Assert.That(scenario.Single().Type, Is.EqualTo(expected));
    }

    [Test]
    public void Dcj_Fusion_ReportsCutAndJoinedExtremities()
    {
        var operation = Solve("a b|c d", "a b c d").Scenario.Single();

        Assert.That(operation.Cut, Is.EquivalentTo(new[] { "B_b_h|telomere", "B_c_t|telomere" }));
        Assert.That(operation.Joined, Is.EqualTo(new[] { "B_b_h|B_c_t" }));
        Assert.That(operation.Genome.Single().IsCircular, Is.False);
        Assert.That(operation.Genome.Single().Genes.Select(g => g.GeneId),
            Is.EqualTo(new[] { "B_a", "B_b", "B_c", "B_d" }));
    }

    // A transposition is not one DCJ operation: it costs two (excision and reintegration,
    // Yancopoulos, Attie & Friedberg 2005).
    [Test]
    public void Dcj_Transposition_CostsTwo()
    {
        Assert.That(Solve("a b c d e", "a c d b e").Distance, Is.EqualTo(2));
    }

    [TestCase("a b c|d e", "a b c|d e")]
    [TestCase("a b c|d e", "-e -d|-c -b -a")]
    [TestCase("o:a b c d", "o:-b -a -d -c")]
    public void Dcj_SameGenomeReadDifferently_IsZero(string a, string b)
    {
        var (distance, scenario) = Solve(a, b);

        Assert.That(distance, Is.Zero);
        Assert.That(scenario, Is.Empty);
    }

    // Unequal gene content: x and y have no ortholog, so the induced genomes are compared; no indel is counted.
    [Test]
    public void Dcj_GenesWithoutOrtholog_AreIgnored()
    {
        var (distance, scenario) = Solve("a x b|x2 x3", "a b|y");

        Assert.That(distance, Is.Zero);
        Assert.That(scenario, Is.Empty);
    }

    [Test]
    public void Dcj_NoCommonGenes_IsZero()
    {
        var (distance, scenario) = Solve("a b", "c d");

        Assert.That(distance, Is.Zero);
        Assert.That(scenario, Is.Empty);
    }

    [Test]
    public void Dcj_NullArguments_Throw()
    {
        var genes = Parse("a", "A").Genes;
        var map = new Dictionary<string, string>();

        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateDcjDistance(null!, genes, map));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateDcjDistance(genes, null!, map));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateDcjDistance(genes, genes, null!));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.SortByDcj(null!, genes, map));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.SortByDcj(genes, null!, map));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.SortByDcj(genes, genes, null!));
    }

    [Test]
    public void Dcj_RepeatedMarker_Throws()
    {
        var g1 = Parse("a b", "A").Genes;
        var g2 = Parse("c", "B").Genes;
        var map = new Dictionary<string, string> { ["A_a"] = "B_c", ["A_b"] = "B_c" };

        Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateDcjDistance(g1, g2, map));
        Assert.Throws<ArgumentException>(() => ComparativeGenomics.SortByDcj(g1, g2, map).ToList());
    }

    // Exhaustive: every ordered pair of genomes on 1-3 genes, and every genome on 4 genes against 8 targets.
    // Distance equals the BFS distance; every scenario step is one DCJ operation and the last genome is the target.
    [Test]
    public void Dcj_AgainstBreadthFirstSearch_OverAllDcjOperations()
    {
        var random = new Random(2006);
        for (int genes = 1; genes <= 4; genes++)
        {
            var all = Bfs(Key([]), genes).Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
            Assert.That(all, Has.Count.EqualTo(new[] { 2, 10, 76, 764 }[genes - 1]));
            var targets = genes < 4 ? all : all.OrderBy(_ => random.Next()).Take(8).ToList();

            foreach (var target in targets)
            {
                var expected = Bfs(target, genes);
                foreach (var source in all)
                {
                    var (distance, scenario) = Solve(Text(source, genes), Text(target, genes));

                    Assert.That(distance, Is.EqualTo(expected[source]), () => $"{Text(source, genes)} -> {Text(target, genes)}");
                    Assert.That(scenario, Has.Count.EqualTo(distance));
                    var current = source;
                    foreach (var operation in scenario)
                    {
                        var next = KeyOf(operation.Genome);
                        Assert.That(DcjNeighbours(current, genes), Does.Contain(next));
                        current = next;
                    }

                    Assert.That(current, Is.EqualTo(target));
                }
            }
        }
    }
}
