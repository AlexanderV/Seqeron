// ASSEMBLY-DBG-001 R14 (F1160-F1189) - numbering of the initial SPAdes edges: SpadesEdgeIdOrder.KmerIndex.
// Sources (ablab/spades v3.15.5 assembler/src/common, read as text): utils/kmer_mph/{kmer_index,kmer_buckets,kmer_index_builder}.hpp, utils/ph_map/{perfect_hash_map_builder,kmer_maps}.hpp, sequence/rtseq.hpp,
//   assembly_graph/construction/debruijn_graph_constructor.hpp, assembly_graph/core/{graph_core,id_distributor}.hpp, ext/include/xxh/xxhash.h.
// Oracles: tools/review/oracles/B10/spades_edgeid_oracle.py (independent transcription; XXH3_64 vectors computed by the system libxxhash 0.8.2; `verify` compares the final GFA ids of the real
//   spades 3.15.5 with 2*i + 3), and real spades 3.15.5 `--only-assembler -s reads.fa -k ... -t 1` before_rr.fasta rows (tools/review/oracles/B10/spades_tipties_real_oracle.py, circular genomes).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R14); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesEdgeIdOrder_Tests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string Canon(string s) => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s);

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    [Test]
    public void Xxh3_64_MatchesLibxxhashVectors()
    {
        var rows = OracleData.ReadRows("xxh3_64_vectors.jsonl");
        Assert.That(rows, Has.Count.GreaterThan(100));
        foreach (var row in rows)
        {
            byte[] data = Convert.FromHexString(row.GetProperty("hex").GetString()!);
            ulong expected = ulong.Parse(row.GetProperty("xxh3_64").GetString()!);
            Assert.That(SpadesKmerIndexOrder.Xxh3_64(data), Is.EqualTo(expected), $"length {data.Length}");
        }
    }

    [Test]
    public void Xxh3_64_Rejects_UnsupportedLengths()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => SpadesKmerIndexOrder.Xxh3_64(new byte[3]));
        Assert.Throws<ArgumentOutOfRangeException>(() => SpadesKmerIndexOrder.Xxh3_64(new byte[129]));
    }

    [Test]
    public void Words_PackLowNucleotideInLowBits()
    {
        // nucleotide i in bits 2*(i%32) of word i/32; A=0 C=1 G=2 T=3 (RuntimeSeq::init)
        Assert.That(SpadesKmerIndexOrder.Words("ACGT"), Is.EqualTo(new ulong[] { 0b11_10_01_00 }));
        Assert.That(SpadesKmerIndexOrder.Words(new string('T', 33)), Is.EqualTo(new ulong[] { ulong.MaxValue, 3UL }));
    }

    [Test]
    public void Segment_IsMultiplyHighOfHash_AndSingleSegmentIsZero()
    {
        ulong[] w = SpadesKmerIndexOrder.Words("ACGTACGTACGTACGTACGTA");
        Assert.That(SpadesKmerIndexOrder.Segment(w, 1), Is.EqualTo(0));
        for (int s = 2; s <= 160; s += 7)
            Assert.That(SpadesKmerIndexOrder.Segment(w, s), Is.InRange(0, s - 1));
    }

    [Test]
    public void InitialEdges_MatchIndependentTranscription_Ids2iPlusOffset()
    {
        var rows = OracleData.ReadRows("spades_r14_edgeid_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(48));
        int totalEdges = 0;
        foreach (var row in rows)
        {
            int k = row.GetProperty("k").GetInt32(), segments = row.GetProperty("segments").GetInt32();
            var reads = Strings(row.GetProperty("reads"));
            var expected = Strings(row.GetProperty("edges"));
            var actual = SpadesInitialEdges(reads, k, segments);
            Assert.That(actual.Select(e => e.Seq).ToList(), Is.EqualTo(expected), $"k={k} segments={segments}");
            for (int i = 0; i < actual.Count; i++)
                Assert.That(actual[i].Id, Is.EqualTo(2 * i), $"id of edge {i}");
            totalEdges += actual.Count;
        }

        Assert.That(totalEdges, Is.GreaterThan(400));
    }

    [Test]
    public void InitialEdges_FirstEdgeOfPairIsLargerStrand()
    {
        foreach (var row in OracleData.ReadRows("spades_r14_edgeid_oracle.jsonl").Take(12))
        {
            var edges = SpadesInitialEdges(Strings(row.GetProperty("reads")), row.GetProperty("k").GetInt32(), row.GetProperty("segments").GetInt32());
            foreach (var (_, seq) in edges)
                Assert.That(string.CompareOrdinal(seq, Rc(seq)), Is.GreaterThanOrEqualTo(0));
        }
    }

    [Test]
    public void KmerIndexOrder_ReproducesRealSpadesContigs_TipTiesAndPerfectLoops()
    {
        var rows = OracleData.ReadRows("spades_r14_tipties_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(11));
        int sortedEqual = 0;
        foreach (var row in rows)
        {
            var reads = Strings(row.GetProperty("reads"));
            var ks = row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var real = Strings(row.GetProperty("contigs")).Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();
            string name = row.GetProperty("case").GetString()!;

            // F1220: the numbering of spades-core is the default (and the explicit KmerIndex mode gives the same contigs)
            var faithful = AssembleDeBruijnSpades(reads, ks, disableRepeatResolution: true).Contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();
            Assert.That(faithful, Is.EqualTo(real), $"case {name}");
            var explicitIndex = AssembleDeBruijnSpades(reads, ks, options: new SpadesSimplificationOptions { EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex }, disableRepeatResolution: true)
                .Contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();
            Assert.That(explicitIndex, Is.EqualTo(faithful), $"case {name}");

            var sorted = AssembleDeBruijnSpades(reads, ks, options: new SpadesSimplificationOptions { EdgeIdOrder = SpadesEdgeIdOrder.SortedSequence }, disableRepeatResolution: true)
                .Contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();
            if (sorted.SequenceEqual(real)) sortedEqual++;
        }

        // the earlier numbering (an explicit mode now) reproduces the real contigs only by chance on these rows (tip ties, perfect-loop rotation)
        Assert.That(sortedEqual, Is.LessThan(rows.Count));
    }

    [Test]
    public void Options_DefaultsAndValidation()
    {
        var o = new SpadesSimplificationOptions();
        Assert.That(o.EdgeIdOrder, Is.EqualTo(SpadesEdgeIdOrder.KmerIndex), "the published numbering is the default (F1220)");
        Assert.That(o.KmerIndexSegments, Is.EqualTo(10));
        var reads = new List<string> { "ACGTTGCAACGGTTAACCGGTTTAAACCCGGGTTTAC" };
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 11 }, options: o with { KmerIndexSegments = 0 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 129 }, options: o with { EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex }, disableRepeatResolution: true));
    }

    [Test]
    public void KmerIndexOrder_SegmentCountChangesIdsNotTheEdgeSet()
    {
        var row = OracleData.ReadRows("spades_r14_edgeid_oracle.jsonl").First();
        var reads = Strings(row.GetProperty("reads"));
        int k = row.GetProperty("k").GetInt32();
        var a = SpadesInitialEdges(reads, k, 10).Select(e => e.Seq).ToList();
        var b = SpadesInitialEdges(reads, k, 40).Select(e => e.Seq).ToList();
        Assert.That(a.Order(StringComparer.Ordinal), Is.EqualTo(b.Order(StringComparer.Ordinal)));
    }
}
