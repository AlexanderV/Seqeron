// ASSEMBLY-SCAFFOLD-001 R4-WP8 (A21-30) - Huson, Reinert & Myers 2002 section 2.3: the transitive-reduction search restricted to
// biconnected components (Hopcroft & Tarjan 1973).
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R4-WP8 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/huson_biconnected_oracle.py (recursive transcription, blocks cross-checked against the
//         common-simple-cycle definition), 400 random link graphs embedded as TestData/Assembly/scaffold_huson_biconnected_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_HusonBiconnected_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("scaffold_huson_biconnected_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static ScaffoldLink Link(JsonElement a) => new(
        a[0].GetInt32(), a[1].GetInt32(), a[2].GetInt32(), a[3].GetBoolean(), a[4].GetBoolean(), a[5].GetInt32(), a[6].GetDouble());

    [Test]
    public void TransitiveReduction_BiconnectedPruning_MatchesIndependentOracle_400Graphs()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        int smaller = 0, changed = 0;
        foreach (var row in rows)
        {
            var lengths = row.GetProperty("lengths").EnumerateArray().Select(x => x.GetInt32()).ToArray();
            var links = row.GetProperty("links").EnumerateArray().Select(Link).ToArray();
            var want = row.GetProperty("reduced").EnumerateArray().Select(Link).ToArray();

            var pruned = TransitiveReduceLinksCore(lengths, links, 3.0, 5, biconnectedPruning: true, out long extPruned);
            var plain = TransitiveReduceLinksCore(lengths, links, 3.0, 5, biconnectedPruning: false, out long extPlain);

            Assert.That(pruned, Is.EqualTo(want), row.ToString());
            Assert.That(plain, Is.EqualTo(want), row.ToString());
            Assert.That(extPruned, Is.EqualTo(row.GetProperty("extPruned").GetInt64()), row.ToString());
            Assert.That(extPlain, Is.EqualTo(row.GetProperty("extPlain").GetInt64()), row.ToString());
            Assert.That(extPruned, Is.LessThanOrEqualTo(extPlain));
            if (extPruned < extPlain) smaller++;
            if (want.Length != links.Length) changed++;
        }

        Assert.That(smaller, Is.GreaterThan(100), "the block restriction must cut the search on a good share of the graphs");
        Assert.That(changed, Is.GreaterThan(100), "the reduction must actually remove edges on a good share of the graphs");
    }

    [Test]
    public void TransitiveReduction_PublicApi_IsThePrunedSearch()
    {
        var links = new[]
        {
            new ScaffoldLink(0, 1, 5, Weight: 1, StdDev: 1),
            new ScaffoldLink(1, 2, 5, Weight: 1, StdDev: 1),
            new ScaffoldLink(0, 2, 20, Weight: 3, StdDev: 1),
        };
        Assert.That(TransitiveReduceLinks(new[] { 10, 10, 10 }, links),
            Is.EqualTo(TransitiveReduceLinksCore(new[] { 10, 10, 10 }, links, 3.0, 5, true, out _)));
    }

    [Test]
    public void BiconnectedEdgeBlocks_TwoTrianglesSharingAVertex_AreTwoBlocks()
    {
        // triangle 0-1-2 and triangle 2-3-4 share vertex 2 (an articulation point); edge 5 = pendant 4-5 is a block of its own
        var edges = new (int, int)[] { (0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2), (4, 5) };
        var b = BiconnectedEdgeBlocks(6, edges);
        Assert.That(b[0], Is.EqualTo(b[1]).And.EqualTo(b[2]));
        Assert.That(b[3], Is.EqualTo(b[4]).And.EqualTo(b[5]));
        Assert.That(b[0], Is.Not.EqualTo(b[3]));
        Assert.That(b[6], Is.Not.EqualTo(b[0]).And.Not.EqualTo(b[3]));
    }

    [Test]
    public void BiconnectedEdgeBlocks_ParallelEdgesShareABlock_AndASelfLoopHasNone()
    {
        var b = BiconnectedEdgeBlocks(3, new (int, int)[] { (0, 1), (0, 1), (1, 2), (2, 2) });
        Assert.That(b[0], Is.EqualTo(b[1]));
        Assert.That(b[2], Is.Not.EqualTo(b[0]));
        Assert.That(b[3], Is.EqualTo(-1));
    }

    [Test]
    public void TransitiveReduction_PathThroughAnotherBlock_IsNeverNeeded_AndPruningSkipsIt()
    {
        // contigs 0,1,2 form the reducible triangle; contig 3 hangs off contig 0 by a single link (a bridge block the search must not enter)
        var links = new[]
        {
            new ScaffoldLink(0, 3, 50, StdDev: 1),
            new ScaffoldLink(0, 1, 5, StdDev: 1), new ScaffoldLink(1, 2, 5, StdDev: 1),
            new ScaffoldLink(0, 2, 20, Weight: 2, StdDev: 1),
        };
        var lengths = new[] { 10, 10, 10, 10 };
        var pruned = TransitiveReduceLinksCore(lengths, links, 3.0, 5, true, out long ep);
        var plain = TransitiveReduceLinksCore(lengths, links, 3.0, 5, false, out long eq);
        Assert.That(pruned, Is.EqualTo(plain));
        Assert.That(pruned, Has.Count.EqualTo(3));
        Assert.That(ep, Is.LessThan(eq));
    }

    [Test]
    public void TransitiveReduction_RandomGraphs_PrunedEqualsUnpruned_Property()
    {
        var rng = new Random(20261206);
        for (int t = 0; t < 400; t++)
        {
            int n = rng.Next(3, 9);
            var lengths = Enumerable.Range(0, n).Select(_ => rng.Next(5, 41)).ToArray();
            var links = new List<ScaffoldLink>();
            int m = rng.Next(3, 18);
            for (int i = 0; i < m; i++)
            {
                int a = rng.Next(n), b = rng.Next(n);
                links.Add(new ScaffoldLink(a, b, rng.Next(-5, 120), rng.Next(6) == 0, rng.Next(6) == 0, rng.Next(1, 5),
                    new[] { 0.0, 0.5, 1.0, 2.0, 5.0 }[rng.Next(5)]));
            }

            var pruned = TransitiveReduceLinksCore(lengths, links, 3.0, 5, true, out long ep);
            var plain = TransitiveReduceLinksCore(lengths, links, 3.0, 5, false, out long eq);
            Assert.That(pruned, Is.EqualTo(plain), $"case {t}");
            Assert.That(ep, Is.LessThanOrEqualTo(eq), $"case {t}");
        }
    }
}
