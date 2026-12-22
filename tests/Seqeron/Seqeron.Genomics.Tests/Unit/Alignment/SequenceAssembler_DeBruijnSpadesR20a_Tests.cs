// ASSEMBLY-DBG-001 R20a (F1800-F1869) - SPAdes graph: the edge ids (real spades 3.15.5 as oracle).
//  F1403: the id allocation of the final graph (IdStorage / ReclaimingIdDistributor): clear_state() at the start of every pipeline stage, the SplitEdge / GlueEdges sequence of the bulge remover,
//         CompressAllVertices merging the longest path at once. The edge ids are hashed by the counting Bloom filter of the raw-pair filter (F1402), so they decide which pairs collide.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R20a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/assembly_graph/core/{graph_core.hpp IdStorage, id_distributor.{hpp,cpp}, observable_graph.hpp MergePath/SplitEdge/GlueEdges},
//         common/pipeline/{graph_pack.cpp PrepareForStage, stage.cpp}, common/modules/simplification/{bulge_remover.hpp BulgeGluer/ParallelBulgeRemover, compressor.hpp}, projects/spades/gap_closer.cpp), read as text.
// Oracle: the real spades 3.15.5 binary (tools/review/oracles/B10/spades_edgeids_real.py: the segment names of assembly_graph_after_simplification.gfa are the EdgeId::int_id() of the final graph;
//         `saves` mode writes the .grseq checkpoints of every stage). Corpus spades_r20a_edgeids_real.jsonl: 35 rows (seeds 301-340 x long / short / tangle, k lists up to 21,33,55, 30 rows with irregular ids).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR20a_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static (List<int> Real, List<int> Port, bool SameSequences) Ids(System.Text.Json.JsonElement row)
    {
        var real = row.GetProperty("real").EnumerateArray().Select(x => (Id: x[0].GetInt32(), Seq: Canonical(x[1].GetString()!))).ToList();
        var port = SpadesFinalEdgeIds(R11.Reads(row), R11.Ks(row), R11.Libraries(row)).ToDictionary(e => Canonical(e.Seq), e => e.Id);
        bool same = real.Count == port.Count && real.All(r => port.ContainsKey(r.Seq));
        return (real.Select(r => r.Id).OrderBy(x => x).ToList(), port.Values.OrderBy(x => x).ToList(), same);
    }

    [Test]
    public void FinalEdgeIds_RealBinaryRows_EqualTheGfaSegmentIds()
    {
        var rows = R11.ResourceRows("spades_r20a_edgeids_real.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(35));
        int irregular = 0, multiK = 0;
        foreach (var row in rows)
        {
            var (real, port, same) = Ids(row);
            Assert.That(same, Is.True, $"row {row.GetProperty("id")}: the edge sequences equal the real graph");
            Assert.That(port, Is.EqualTo(real), $"row {row.GetProperty("id")} ({row.GetProperty("mode")}): the ids of the final edges");
            if (!real.SequenceEqual(Enumerable.Range(0, real.Count).Select(i => 3 + 2 * i))) irregular++;
            if (R11.Ks(row).Length > 1) multiK++;
        }

        Assert.That(irregular, Is.GreaterThanOrEqualTo(25), "corpus guard: rows whose real ids are not the compact 3, 5, 7, ...");
        Assert.That(multiK, Is.GreaterThanOrEqualTo(8), "corpus guard: several k");
    }

    [Test]
    public void GapCloserChain_IsMergedByOneMergePath_Row3132()
    {
        // seed 3132 `tangle` k = 25: the early gap closer adds one edge (ids 26, 27 of the map) and CompressAllVertices merges the three edges at once (CompressWithoutChecks walks the unique way
        // backwards and forwards: one MergePath, new pair 28, 29 = ids 31, 32); compressing vertex by vertex made two merges (ids 33, 34).
        var row = R11.ResourceRows("spades_r20a_edgeids_real.jsonl").First(r => r.GetProperty("id").GetInt32() == 3132);
        var (real, port, _) = Ids(row);
        Assert.That(real, Does.Contain(31).And.Not.Contain(33));
        Assert.That(port, Is.EqualTo(real));
    }

    private static readonly SpadesSimplificationOptions KmerIndexOptions = new() { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

    [Test]
    public void BloomFilterCounters_RealBinaryRows_EqualTheLog_AndRow3250DependsOnTheIds()
    {
        // The edge ids are hashed by the counting Bloom filter of the raw-pair filter (F1402): row 3250 (`short`, k = 21) has the real index size 62; the port with the ids of before F1403 counted 64.
        // Every row of the corpus: "Edge pairs" and the clustered library index size before the filter equal the real log.
        foreach (var row in R11.ResourceRows("spades_r20a_edgeids_real.jsonl"))
        {
            var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, KmerIndexOptions);
            var log = row.GetProperty("log");
            Assert.That(dist.PairInfo.Libraries[0].DistinctEdgePairs, Is.EqualTo(log.GetProperty("edge_pairs")[0].GetInt64()), $"row {row.GetProperty("id")}: Edge pairs");
            Assert.That(dist.Libraries[0].ClusteredIndexSizeBeforeFilter, Is.EqualTo(log.GetProperty("index_sizes")[0][0].GetInt32()), $"row {row.GetProperty("id")}: Start filtering; library index size");
            if (row.GetProperty("id").GetInt32() == 3250)
                Assert.That(dist.Libraries[0].ClusteredIndexSizeBeforeFilter, Is.EqualTo(62));
        }
    }
}
