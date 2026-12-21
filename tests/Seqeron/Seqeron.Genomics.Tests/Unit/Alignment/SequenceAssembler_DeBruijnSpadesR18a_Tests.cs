// ASSEMBLY-DBG-001 R18a (F1400-F1419) - SPAdes graph and PathExtend leftovers (real spades 3.15.5 as oracle).
//  F1400: CompressVertex of a path that contains a self-conjugate edge (ObservableGraph::CorrectMergePath) - the hairpin left by a read error is one self-conjugate edge, not three edges.
//  F1401/F1402: the raw-pair filter of pair_info_count.cpp (XXH3_64bits_withSeed of the edge ids, hll<24> estimate of "Edge pairs", counting Bloom filter of 2-bit cells).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R18a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (common/assembly_graph/core/observable_graph.hpp CorrectMergePath/MergePath/EdgesToDelete, graph_core.hpp CanCompressVertex, projects/spades/pair_info_count.cpp,
//         common/adt/{bf,hll}.hpp, ext/include/xxh/xxhash.h), read as text.
// Oracles: the real spades 3.15.5 binary (tools/review/oracles/B10/spades_mp_real.py: spades_r18a_graph_real.jsonl = rows 7 of seed 103 `multi`, 3 of seed 201 `long`, 11 of seed 202 `short`;
//          before_rr.fasta, contigs.fasta, scaffolds.fasta) and tools/review/oracles/B10/spades_hash_oracle.py (Python transcription of the hashing structures).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR18a_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<SpadesPairedLibrary> Libs(System.Text.Json.JsonElement row, bool dropMatePairs = false)
    {
        var libs = new List<SpadesPairedLibrary>();
        foreach (var l in row.GetProperty("libs").EnumerateArray())
        {
            bool hq = l.GetProperty("type").GetString() == "hqmp";
            if (hq && dropMatePairs) continue;
            var idx = l.GetProperty("idx").EnumerateArray().Select(j => j.GetInt32()).ToList();
            var pairs = Enumerable.Range(idx[0], idx[1] - idx[0]).Select(j => (2 * j, 2 * j + 1)).ToList();
            var orientation = l.GetProperty("orient").GetString() switch
            {
                "rf" => SpadesLibraryOrientation.ReverseForward,
                "ff" => SpadesLibraryOrientation.ForwardForward,
                "rr" => SpadesLibraryOrientation.ReverseReverse,
                _ => SpadesLibraryOrientation.ForwardReverse,
            };
            libs.Add(new SpadesPairedLibrary(l.GetProperty("insert").GetDouble(), l.GetProperty("sd").GetDouble(), orientation, pairs,
                hq ? SpadesLibraryType.HighQualityMatePairs : SpadesLibraryType.PairedEnd));
        }

        return libs;
    }

    private static readonly SpadesSimplificationOptions KmerIndexOptions = new() { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex };

    private static (SpadesDistanceEstimationResult Dist, SpadesPathExtendResult Result) Run(System.Text.Json.JsonElement row)
    {
        var dist = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), Libs(row), null, null, false, KmerIndexOptions);
        return (dist, ExtendSpadesPaths(dist));
    }

    // ------------------------------------------------------------------ F1400
    [Test]
    public void SelfConjugateHairpin_Row0_GraphEqualsRealBeforeRr_ContigsAndScaffoldsEqual()
    {
        // seed 103 `multi` row 7 (k = 21): a read error turns the inverted repeat GGGGACGTCGGATATTAATAACCGACGGGGCGCC into the palindrome ...CGTCGGTTATTAATAACCGACG...;
        // the three edges of the hairpin (15 + self-conjugate 1 + 15) are merged into one self-conjugate edge by CompressVertex (CorrectMergePath), which the equal-coverage edge remover then deletes.
        // Before F1400 the port kept the edges apart (4110 + 36 + 1511 + 22 + 22 + 22 against the real 5600).
        var row = R11.ResourceRows("spades_r18a_graph_real.jsonl")[0];
        Assert.That(row.GetProperty("source").GetString(), Does.StartWith("mp103"));
        var (dist, res) = Run(row);
        var beforeRr = CanonicalSorted(dist.PairInfo.Assembly.Contigs);
        Assert.That(beforeRr, Is.EqualTo(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!))), "before_rr.fasta");
        Assert.That(beforeRr.Select(x => x.Length).OrderBy(x => x), Is.EqualTo(new[] { 22, 22, 23, 23, 24, 300, 4545, 4612, 4916, 5141, 5398, 5600, 6001 }));
        Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))), "contigs.fasta");
        Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!))), "scaffolds.fasta");
    }

    // ------------------------------------------------------------------ F1401 / F1402
    [TestCase(1, "long201")]
    [TestCase(2, "short202")]
    public void BloomCollisionRows_GraphAndPathExtendEqualRealBinary(int index, string source)
    {
        // Seed 201 `long` row 3 and seed 202 `short` row 11: the real counting Bloom filter of DEFilter lets one raw edge pair (seen once or twice) pass `raw_filter_threshold`
        // (clustered index 68 / 62 against the exact counter's 66 / 60), which changes the PathExtend result; with the filter ported (edge id + 3 hashed by XXH3) the rows are equal.
        var row = R11.ResourceRows("spades_r18a_graph_real.jsonl")[index];
        Assert.That(row.GetProperty("source").GetString(), Does.StartWith(source));
        var (dist, res) = Run(row);
        Assert.That(CanonicalSorted(dist.PairInfo.Assembly.Contigs), Is.EqualTo(CanonicalSorted(row.GetProperty("beforeRr").EnumerateArray().Select(x => x.GetString()!))), "before_rr.fasta");
        Assert.That(CanonicalSorted(res.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!))), "contigs.fasta");
        Assert.That(CanonicalSorted(res.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(row.GetProperty("scaffolds").EnumerateArray().Select(x => x.GetString()!))), "scaffolds.fasta");
        var paired = dist.Libraries[0];
        Assert.That(paired.ClusteredIndexSizeBeforeFilter, Is.EqualTo(row.GetProperty("log").GetProperty("index_sizes")[0][0].GetInt32()), "Start filtering; library index size");
        Assert.That(dist.PairInfo.Libraries[0].DistinctEdgePairs, Is.EqualTo(row.GetProperty("log").GetProperty("edge_pairs")[0].GetInt64()), "Edge pairs");
    }

    [Test]
    public void ExactCounterWould_DropTheCollidingPair_SoTheBloomFilterMatters()
    {
        // the same row with the raw filter disabled differs from the real index size, and with the exact counter semantics (threshold 2, no collision) the index has 66 points: here
        // the filtered library of the Bloom port has the real 68; so removing the filter changes the clustered index of the row
        var row = R11.ResourceRows("spades_r18a_graph_real.jsonl")[1];
        var libs = Libs(row);
        var withFilter = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), libs, null, null, false, KmerIndexOptions);
        var noFilter = AssembleDeBruijnSpadesDistances(R11.Reads(row), R11.Ks(row), libs, null, null, false, KmerIndexOptions, new SpadesPairInfoOptions { RawFilterThreshold = 0 });
        Assert.That(noFilter.Libraries[0].ClusteredIndexSizeBeforeFilter, Is.Not.EqualTo(withFilter.Libraries[0].ClusteredIndexSizeBeforeFilter));
    }

    // ------------------------------------------------------------------ F1402
    [TestCase(0UL, 0UL, 14374147212387527897UL)]
    [TestCase(1UL, 0UL, 3439722301264460078UL)]
    [TestCase(3UL, 5UL, 11621144135046372020UL)]
    [TestCase(12345UL, 678UL, 1665204697022123296UL)]
    [TestCase(0xdeadbeefcafeUL, 0xffffffffUL, 9041344285008752347UL)]
    [TestCase(9223372036854775825UL, 1099511627779UL, 2771782490548777772UL)]
    public void Xxh3SeededEightBytes_EqualsTranscription(ulong value, ulong seed, ulong expected)
        => Assert.That(SpadesPairHashing.Xxh3Seeded(value, seed), Is.EqualTo(expected));

    [Test]
    public void CountingBloomFilterAndHll_EqualTranscription()
    {
        var pairs = Enumerable.Range(0, 120).Select(i => (First: 2 * (i % 17) + 1, Second: 2 * (i % 13) + 3 * (i / 17))).ToList();
        var filter = new SpadesPairHashing.CountingBloomFilter(12 * 40);
        foreach (var (a, b) in pairs) filter.Add(a, b);
        Assert.That(pairs.Take(20).Select(p => filter.Lookup(p.First, p.Second)), Is.EqualTo(new[] { 1, 1, 1, 1, 1, 1, 2, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2 }));
        var hll = new SpadesPairHashing.HyperLogLog();
        foreach (var (a, b) in pairs) hll.Add(SpadesPairHashing.EdgePairHash(a, b));
        Assert.That(hll.Cardinality(), Is.EqualTo(120.000429).Within(1e-6));
    }

    [Test]
    public void CountingBloomFilter_SaturatesAtThree_AndNeverUnderCounts()
    {
        var filter = new SpadesPairHashing.CountingBloomFilter(12 * 5);
        for (int i = 0; i < 10; i++) filter.Add(7, 9);
        Assert.That(filter.Lookup(7, 9), Is.EqualTo(3));
        filter.Add(5, 5);
        Assert.That(filter.Lookup(5, 5), Is.GreaterThanOrEqualTo(1));
        Assert.That(new SpadesPairHashing.CountingBloomFilter(0).Lookup(1, 2), Is.EqualTo(0));
    }
}
