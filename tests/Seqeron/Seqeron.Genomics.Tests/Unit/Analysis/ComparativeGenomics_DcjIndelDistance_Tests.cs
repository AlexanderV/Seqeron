// COMPGEN-REARR-001 — DCJ-indel distance and optimal sorting scenario (unequal gene content, no duplicated genes)
// Evidence: docs/Evidence/COMPGEN-REARR-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-REARR-001.md
// Sources: Braga MDV, Willing E, Stoye J (2011) J. Comput. Biol. 18:1167-1184; Braga, habilitation thesis, chapter 5
//          (Theorem 8, Algorithm 5.1, Figures 5.2, 5.4, 5.5, 5.6 — the expected distances below).
// Oracle: every scenario is replayed here: each step must be a DCJ (two cuts, two joins at most), a deletion of one
//         segment of genome-1-only genes or an insertion of one segment of genome-2-only genes.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_DcjIndelDistance_Tests
{
    #region Helpers

    // Chromosomes separated by '|', genes by ' ', '-' = reverse strand, leading "o:" = circular. A gene name starting
    // with 'a' or 'b' is unique to genome 1 or genome 2; every other gene is common.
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
                genes.Add(new(token.TrimStart('-'), name, genes.Count * 100, genes.Count * 100 + 50, strand));
            }
        }

        return new(genes, circular);
    }

    private static (int Distance, IReadOnlyList<ComparativeGenomics.DcjOperation> Scenario) Solve(string a, string b)
    {
        var g1 = Parse(a, "x");
        var g2 = Parse(b, "y");
        var map = g1.Genes.Where(g => g2.Genes.Any(h => h.Id == g.Id)).ToDictionary(g => g.Id, g => g.Id);
        var circular = g1.Circular.Concat(g2.Circular).ToList();
        return (ComparativeGenomics.CalculateDcjIndelDistance(g1.Genes, g2.Genes, map, circular),
            ComparativeGenomics.SortByDcjIndel(g1.Genes, g2.Genes, map, circular));
    }

    private sealed record State(HashSet<string> Genes, HashSet<string> Adjacencies);

    private static string Adjacency(string x, string y) => string.CompareOrdinal(x, y) < 0 ? $"{x} {y}" : $"{y} {x}";

    private static State ToState(IEnumerable<(bool Circular, List<(string Id, bool Forward)> Genes)> chromosomes)
    {
        var state = new State([], []);
        foreach (var (circular, genes) in chromosomes)
        {
            state.Genes.UnionWith(genes.Select(g => g.Id));
            for (int i = 0; i + 1 < genes.Count + (circular ? 1 : 0); i++)
            {
                var (left, leftForward) = genes[i];
                var (right, rightForward) = genes[(i + 1) % genes.Count];
                state.Adjacencies.Add(Adjacency(left + (leftForward ? "_h" : "_t"), right + (rightForward ? "_t" : "_h")));
            }
        }

        return state;
    }

    private static State ToState(Genome genome) => ToState(genome.Genes.GroupBy(g => g.GenomeId)
        .Select(c => (genome.Circular.Contains(c.Key), c.Select(g => (g.Id, g.Strand != '-')).ToList())));

    private static State ToState(IReadOnlyList<ComparativeGenomics.DcjChromosome> chromosomes) => ToState(chromosomes
        .Select(c => (c.IsCircular, c.Genes.Select(g => (g.GeneId, g.Strand == '+')).ToList())));

    // The adjacencies left when a segment of genes is taken out: its two flanking extremities are joined.
    private static HashSet<string> Without(State state, HashSet<string> removed)
    {
        var mate = new Dictionary<string, string>();
        foreach (var parts in state.Adjacencies.Select(a => a.Split(' ')))
        {
            mate[parts[0]] = parts[1];
            mate[parts[1]] = parts[0];
        }

        static string Gene(string extremity) => extremity[..^2];
        var result = new HashSet<string>();
        foreach (var gene in state.Genes.Where(g => !removed.Contains(g)))
        {
            foreach (var end in new[] { gene + "_h", gene + "_t" })
            {
                var current = end;
                while (mate.TryGetValue(current, out var next))
                {
                    if (!removed.Contains(Gene(next)))
                    {
                        result.Add(Adjacency(end, next));
                        break;
                    }

                    current = Gene(next) + (next.EndsWith("_h", StringComparison.Ordinal) ? "_t" : "_h");
                }
            }
        }

        return result;
    }

    private static void AssertScenario(string a, string b, int expected)
    {
        var (distance, scenario) = Solve(a, b);

        Assert.That(distance, Is.EqualTo(expected), $"{a} -> {b}");
        Assert.That(scenario, Has.Count.EqualTo(expected), $"{a} -> {b}");
        var state = ToState(Parse(a, "x"));
        foreach (var operation in scenario)
        {
            var next = ToState(operation.Genome);
            if (operation.Type is ComparativeGenomics.DcjOperationType.Deletion
                or ComparativeGenomics.DcjOperationType.Insertion)
            {
                bool insertion = operation.Type == ComparativeGenomics.DcjOperationType.Insertion;
                var (longer, shorter) = insertion ? (next, state) : (state, next);
                var segment = operation.Segment!.Select(g => g.GeneId).ToHashSet();
                Assert.That(longer.Genes.Except(shorter.Genes), Is.EquivalentTo(segment));
                Assert.That(shorter.Genes.IsSubsetOf(longer.Genes), Is.True);
                Assert.That(segment.All(g => g.StartsWith(insertion ? 'b' : 'a')), Is.True, "only unique genes");
                Assert.That(Without(longer, segment), Is.EquivalentTo(shorter.Adjacencies), "one segment");
            }
            else
            {
                Assert.That(next.Genes, Is.EquivalentTo(state.Genes));
                Assert.That(state.Adjacencies.Except(next.Adjacencies).Count(), Is.LessThanOrEqualTo(2));
                Assert.That(next.Adjacencies.Except(state.Adjacencies).Count(), Is.LessThanOrEqualTo(2));
                Assert.That(next.Adjacencies.SetEquals(state.Adjacencies), Is.False);
                Assert.That(operation.Segment, Is.Null);
            }

            state = next;
        }

        var target = ToState(Parse(b, "y"));
        Assert.That(state.Genes, Is.EquivalentTo(target.Genes));
        Assert.That(state.Adjacencies, Is.EquivalentTo(target.Adjacencies));
    }

    #endregion

    // Braga, habilitation thesis, Figures 5.2, 5.4, 5.5 and 5.6 ("optimal" scenarios of 4, 5, 5 and 6 operations).
    [TestCase("1 a1 5 3|4 -a2 2", "1 2 3 4 5", 4)]
    [TestCase("1 2 3 4 5", "1 b1 5 3|4 -b2 2", 4)]
    [TestCase("1 2|3 4", "1|2|3|4", 2)]
    [TestCase("1 a1 2|3 a2 4", "1|b1 2|3|b2 4", 5)]
    [TestCase("a1 -2 1 -a2 -3", "b1 1 b2 2 3", 5)]
    [TestCase("1 a1 5 3|4 -a2 2", "1 b1 2 3 4 b2 5", 6)]
    public void DcjIndelDistance_PublishedExamples(string a, string b, int distance) => AssertScenario(a, b, distance);

    // Values confirmed by exhaustive breadth-first search over DCJ operations, segment insertions and deletions.
    [TestCase("1 2", "1 2", 0)]
    [TestCase("1 a1 2", "1 2", 1)]                        // one deletion
    [TestCase("1 2", "1 b1 b2 2", 1)]                     // one insertion
    [TestCase("a1 a2", "b1", 2)]                          // no common gene
    [TestCase("1|a1 a2|o:a3", "1", 2)]                    // linear and circular chromosomes without common genes
    [TestCase("o:1 a1 2", "o:1 2 b1", 2)]                 // circular: one A-run and one B-run, lambda = 2
    [TestCase("o:1 a1 2 a2 3 a3", "o:1 2 3", 3)]          // three sorted components, one run each: three deletions
    [TestCase("1 a1 2 a2 3", "o:1 2|3", 3)]
    public void DcjIndelDistance_SmallGenomes(string a, string b, int distance) => AssertScenario(a, b, distance);

    [Test]
    public void DcjIndelDistance_EqualGeneContent_IsTheDcjDistance()
    {
        // Bergeron, Mixtacki & Stoye (2006), Example 3: d_DCJ = 5.
        AssertScenario("1 3 -4|o:2 5|6 7", "o:1 2|3 4|o:5|o:6 7", 5);
    }

    [Test]
    public void DcjIndelScenario_ReportsSegmentAndNames()
    {
        var (_, scenario) = Solve("1 a1 a2 2", "1 2");

        var operation = scenario.Single();
        Assert.That(operation.Type, Is.EqualTo(ComparativeGenomics.DcjOperationType.Deletion));
        Assert.That(operation.Segment!.Select(g => g.GeneId + g.Strand), Is.EqualTo(new[] { "a1+", "a2+" }));
        Assert.That(operation.Cut, Is.EquivalentTo(new[] { "1_h|a1_t", "2_t|a2_h" }).Or.EquivalentTo(new[] { "1_h|a1_t", "a2_h|2_t" }));
        Assert.That(operation.Joined, Is.EqualTo(new[] { "1_h|2_t" }));
    }

    [Test]
    public void DcjIndelDistance_NullArgument_Throws()
    {
        var genes = Parse("1", "x").Genes;
        var map = new Dictionary<string, string> { ["1"] = "1" };

        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateDcjIndelDistance(null!, genes, map));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateDcjIndelDistance(genes, null!, map));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateDcjIndelDistance(genes, genes, null!));
        Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.SortByDcjIndel(genes, genes, null!));
    }

    [Test]
    public void DcjIndelDistance_DuplicatedAnchor_Throws()
    {
        var g1 = Parse("1 2", "x").Genes;
        var g2 = Parse("1", "y").Genes;
        var map = new Dictionary<string, string> { ["1"] = "1", ["2"] = "1" };

        Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateDcjIndelDistance(g1, g2, map));
    }
}
