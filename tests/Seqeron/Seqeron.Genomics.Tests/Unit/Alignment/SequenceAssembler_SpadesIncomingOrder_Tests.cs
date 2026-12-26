// ASSEMBLY-DBG-001, F3120: SPAdes 3.15.5 GraphCore::IncomingEdges(v) is the id-sorted outgoing list of the
// conjugate vertex mapped through conjugate() (assembly_graph/core/graph_core.hpp), i.e. ascending CONJUGATE edge id.
// PathProcessor std::sorts that list by (distance, coverage desc); for <= 16 elements std::sort is a stable
// insertion sort, so equal keys keep the conjugate order.

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesIncomingOrder_Tests
{
    // k = 3. Three parallel edges AAC -> GGT; their conjugates run ACC -> GTT.
    // Ids in edge order: forward 1, 2, 3; conjugates 13, 11, 12.  Incoming(GGT) by conjugate id: 2 (11), 3 (12), 1 (13).
    private static SequenceAssembler.SpadesDeGraph ParallelEdges()
    {
        var forward = new[] { (Id: 1, Conj: 13, Seq: "AACAGGT"), (Id: 2, Conj: 11, Seq: "AACCGGT"), (Id: 3, Conj: 12, Seq: "AACTGGT") };
        var edges = new List<SpadesGraphEdge>();
        foreach (var (id, conj, seq) in forward)
        {
            edges.Add(new SpadesGraphEdge(id, conj, seq, seq.Length - 3, 10.0));
            string rc = new(seq.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            edges.Add(new SpadesGraphEdge(conj, id, rc, rc.Length - 3, 10.0));
        }

        return new SequenceAssembler.SpadesDeGraph(edges);
    }

    [Test]
    public void IncomingEdges_AreOrderedByConjugateId_OutgoingEdgesById()
    {
        var g = ParallelEdges();

        Assert.Multiple(() =>
        {
            Assert.That(g.Incoming("GGT"), Is.EqualTo(new[] { 2, 3, 1 }));
            Assert.That(g.Outgoing("AAC"), Is.EqualTo(new[] { 1, 2, 3 }));
            Assert.That(g.Incoming("GTT"), Is.EqualTo(new[] { 13, 11, 12 }), "conjugate vertex: ordered by the forward ids 1, 2, 3");
        });
    }

    [Test]
    public void ProcessPaths_EqualDistanceAndCoverage_VisitsPathsInConjugateIdOrder()
    {
        var g = ParallelEdges();
        var dijkstra = new SequenceAssembler.SpadesDistanceEstimation.Dijkstra(g, 100, 3000);
        dijkstra.Run("AAC");
        var paths = new List<int>();

        SequenceAssembler.SpadesDistanceEstimation.ProcessPaths(g, dijkstra, "AAC", "GGT", 0, 100, p => paths.Add(p.Single()));

        Assert.That(paths, Is.EqualTo(new[] { 2, 3, 1 }));
    }
}
