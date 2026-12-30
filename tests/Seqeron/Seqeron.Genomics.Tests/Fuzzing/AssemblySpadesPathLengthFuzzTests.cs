// BidirectionalPath::cumulative_len_ of the exSPAnder port (assembly_graph/paths/bidirectional_path.hpp): PePath keeps it as start coordinates and one end coordinate, so that growing either end is
// constant time. Invariant after any sequence of pushes, pops and copies, on the path and on its conjugate (which grows at the front): LengthAt(i) = edge lengths from i on + gaps after i.
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

[TestFixture]
[Category("Fuzzing")]
public class AssemblySpadesPathLengthFuzzTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A').ToArray());

    private static SequenceAssembler.PeCore.PeGraph Graph(Random random)
    {
        var edges = new List<SpadesGraphEdge>();
        for (int i = 0; i < 6; i++)
        {
            string s = new(Enumerable.Range(0, random.Next(4, 40)).Select(_ => "ACGT"[random.Next(4)]).ToArray());
            edges.Add(new SpadesGraphEdge(2 * i, 2 * i + 1, s, s.Length - 3, 10));
            edges.Add(new SpadesGraphEdge(2 * i + 1, 2 * i, Rc(s), s.Length - 3, 10));
        }

        return new SequenceAssembler.PeCore.PeGraph(new SequenceAssembler.SpadesDeGraph(edges));
    }

    private static void AssertLengths(SequenceAssembler.PeCore.PePath path, string what)
    {
        long expected = 0;
        for (int i = path.Size - 1; i >= 0; i--)
        {
            expected += path.G.Length(path.At(i)) + (i + 1 < path.Size ? path.Gaps[i + 1].Value : 0);
            Assert.That(path.LengthAt(i), Is.EqualTo(expected), $"{what}, position {i} of {path.Size}");
        }

        Assert.That(path.Length, Is.EqualTo(expected), what);
    }

    [Test]
    public void LengthAt_AfterRandomPushPopAndCopies_EqualsTheDirectSum()
    {
        for (int seed = 0; seed < 300; seed++)
        {
            var random = new Random(seed);
            var graph = Graph(random);
            var container = new SequenceAssembler.PeCore.PeContainer();
            var start = new SequenceAssembler.PeCore.PePath(graph);
            if (seed % 2 == 0) start.PushBack(graph.G.EdgeIds[random.Next(graph.G.EdgeIds.Count)]);
            var (path, conjugate) = container.Add(start);
            for (int step = 0; step < 60; step++)
            {
                if (random.Next(10) < 7) path.PushBack(graph.G.EdgeIds[random.Next(graph.G.EdgeIds.Count)], new SequenceAssembler.PeCore.Gap(random.Next(-3, 20)));
                else path.PopBack(random.Next(1, 4));
                if (step % 17 == 16) path.Clear();
                AssertLengths(path, $"seed {seed}, step {step}, path");
                AssertLengths(conjugate, $"seed {seed}, step {step}, conjugate");
                Assert.That(conjugate.Length, Is.EqualTo(path.Length), $"seed {seed}, step {step}");
            }

            AssertLengths(path.Clone(), $"seed {seed}, clone");
            AssertLengths(path.ConjugateCopy(), $"seed {seed}, conjugate copy");
            AssertLengths(path.SubPath(path.Size / 2), $"seed {seed}, sub path");
        }
    }
}
