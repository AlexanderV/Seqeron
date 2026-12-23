// ASSEMBLY-STRINGGRAPH-001 R13 (F1070-F1072) — contig order, strand and numbering of `sga assemble` 0.10.15: the vertex table of Bigraph is
// google::sparse_hash_map<string, Vertex*, std::hash<string>> and every visitor, simplify(), sweepVertices(), renameVertices() and the FASTA writer follow its bucket order.
// Sources opened (as text): jts/sga v0.10.15 SGA/assemble.cpp (assemble(): load, containment rounds, simplify, trim x10, simplify, smooth x3, simplify, renameVertices("contig-"), SGFastaVisitor),
//   Bigraph/Bigraph.cpp (simplify, merge, renameVertices, sweepVertices, removeIslandVertex), Bigraph/Bigraph.h (SparseHashMap<VertexID, Vertex*, StringHasher>), Util/HashMap.h (StringHasher = std::hash<std::string>),
//   StringGraph/SGVisitors.cpp (SGFastaVisitor ">id len 0", SGTrimVisitor), sparsehash sparsehashtable.h / hashtable-common.h (find_position, resize_delta, move_from, maybe_shrink, erase, clear).
// Oracles: sga_hash_table_oracle.py (independent transcription of the table and of libstdc++ _Hash_bytes, checked on g++ 13 std::hash<string> constants) and sga_assemble_real_oracle.py (real sga 0.10.15:
//   input ASQG of `sga overlap` + the real -contigs.fa, -variants.fa, -graph.asqg).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaHashOrder_R13_Tests
{
    /// <summary>std::hash&lt;std::string&gt; of g++ 13 (libstdc++ _Hash_bytes, 64-bit) for ten keys incl. the empty string, a tail-only and an 8-byte-block key.</summary>
    [TestCase("", 6142509188972423790UL)]
    [TestCase("a", 4993892634952068459UL)]
    [TestCase("r0", 1504207210305086324UL)]
    [TestCase("read-12345", 14501979796396030982UL)]
    [TestCase("contig-0", 4613687239672785317UL)]
    [TestCase("contig-17", 2273525581360018967UL)]
    [TestCase("0123456789abcdef", 10613591747391057286UL)]
    [TestCase("0123456789abcdefg", 2203838674469644272UL)]
    [TestCase("HWI-ST1:12:3456/1", 1601895678649265931UL)]
    [TestCase("x", 13272411544345499535UL)]
    public void LibstdcxxStringHash_EqualsStdHashOfString(string key, ulong expected)
        => Assert.That(LibstdcxxStringHash(key), Is.EqualTo(expected));

    /// <summary>40 operation sequences (growth, tombstones, shrink on the next insert, clear + re-insert) against the Python transcription of sparsehashtable.h.</summary>
    [Test]
    public void HashTable_IterationOrder_EqualsIndependentTranscription_40Sequences()
    {
        int grown = 0, shrunk = 0;
        foreach (var row in OracleData.ReadRows("sga_hash_table_oracle.jsonl"))
        {
            var ops = row.GetProperty("ops").EnumerateArray().Select(o => (o[0].GetString()![0], o[1].GetString()!)).ToList();
            var (order, buckets) = ReplaySgaHashTable(ops);
            string name = row.GetProperty("name").GetString()!;
            Assert.That(order, Is.EqualTo(row.GetProperty("order").EnumerateArray().Select(x => x.GetString()!).ToList()), name);
            Assert.That(buckets, Is.EqualTo(row.GetProperty("buckets").GetInt32()), name);
            if (buckets > 32) grown++;
            if (ops.Count > 800 && buckets <= 64) shrunk++;
        }

        Assert.That(grown, Is.GreaterThan(20));
        Assert.That(shrunk, Is.GreaterThan(0), "the corpus must contain a table that shrank after erasures");
    }

    [Test]
    public void HashTable_ClearKeepsBucketCount_InsertAfterEraseReusesTombstone()
    {
        var ops = Enumerable.Range(0, 110).Select(i => ('i', "r" + i)).ToList();
        var (_, grown) = ReplaySgaHashTable(ops);
        Assert.That(grown, Is.EqualTo(256), "110 keys: 32 -> 64 -> 128 -> 256 at 80 % occupancy (thresholds 25, 51, 102 live buckets)");
        var (order, afterClear) = ReplaySgaHashTable(ops.Append(('c', "")).Append(('i', "contig-0")));
        Assert.That(afterClear, Is.EqualTo(256));
        Assert.That(order, Is.EqualTo(new[] { "contig-0" }));
        Assert.Throws<ArgumentException>(() => ReplaySgaHashTable([('x', "k")]));
    }

    /// <summary>Real sga 0.10.15: contigs.fa (order, strand, ids, header), variants.fa and graph.asqg are byte-equal on every case of the corpus (23 ASQGs from 60 generated assemblies: 7 with several contigs, 2 with bubbles, 1 fully trimmed).</summary>
    [Test]
    public void AssembleSgaAsqg_HashOrder_EqualsRealSgaAssemble_ByteForByte()
    {
        int cases = 0, multi = 0, withVariants = 0, empty = 0;
        foreach (var row in OracleData.ReadRows("sga_assemble_real_oracle.jsonl"))
        {
            string name = row.GetProperty("name").GetString()!;
            var got = AssembleSgaAsqg(row.GetProperty("asqg").GetString()!, minOverlap: row.GetProperty("minOverlap").GetInt32());
            Assert.That(got.ContigsFasta, Is.EqualTo(row.GetProperty("contigs").GetString()), name + " contigs");
            Assert.That(got.VariantsFasta, Is.EqualTo(row.GetProperty("variants").GetString()), name + " variants");
            Assert.That(got.GraphAsqg, Is.EqualTo(row.GetProperty("graph").GetString()), name + " graph");
            cases++;
            if (got.Contigs.Count > 1) multi++;
            if (got.VariantsFasta.Length > 0) withVariants++;
            if (got.Contigs.Count == 0) empty++;
        }

        Assert.That(cases, Is.EqualTo(23));
        Assert.That(multi, Is.GreaterThanOrEqualTo(7));
        Assert.That(withVariants, Is.GreaterThanOrEqualTo(2));
        Assert.That(empty, Is.GreaterThanOrEqualTo(1));
    }

    /// <summary>F2265: the DEFAULTS of ProcessSgaAsqg and of ProcessSgaStringGraph are those of <c>sga assemble</c>: same -graph.asqg, -variants.fa and contigs as the real program on every case.</summary>
    [Test]
    public void ProcessSga_Defaults_EqualRealSgaAssemble_OnEveryCase()
    {
        int cases = 0;
        foreach (var row in OracleData.ReadRows("sga_assemble_real_oracle.jsonl"))
        {
            string name = row.GetProperty("name").GetString()!, asqg = row.GetProperty("asqg").GetString()!;
            int m = row.GetProperty("minOverlap").GetInt32();
            var run = ProcessSgaAsqg(asqg, m);
            Assert.That(run.Asqg, Is.EqualTo(row.GetProperty("graph").GetString()), name + " graph");
            Assert.That(run.Graph.VariantsFasta, Is.EqualTo(row.GetProperty("variants").GetString()), name + " variants");

            var file = ParseAsqg(asqg, m);
            var graph = ProcessSgaStringGraph(file.Vertices, file.Overlaps, file.Options);
            var real = row.GetProperty("contigs").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            var expected = Enumerable.Range(0, real.Length / 2).Select(i => (Id: real[2 * i][1..].Split(' ')[0], Sequence: real[2 * i + 1]));
            Assert.That(graph.Vertices.Select(v => (v.Id, v.Sequence)), Is.EquivalentTo(expected), name + " contigs");
            cases++;
        }

        Assert.That(cases, Is.EqualTo(23));
        Assert.That(new SgaGraphOptions(), Is.EqualTo(SgaGraphOptions.GraphPrimitives with { ExactMode = true, Simplify = true, SmoothingRounds = 3, FullAssemble = true }));
    }

    /// <summary>Control: in ascending-id order (the earlier convention) the same graphs give the same contig sets but a different order or strand in at least a third of the multi-contig cases.</summary>
    [Test]
    public void AssembleSgaAsqg_IdOrder_DiffersFromRealSga_ButNotInContigSet()
    {
        int differs = 0, sameSet = 0, cases = 0;
        foreach (var row in OracleData.ReadRows("sga_assemble_real_oracle.jsonl"))
        {
            var sorted = AssembleSgaAsqg(row.GetProperty("asqg").GetString()!, minOverlap: row.GetProperty("minOverlap").GetInt32(), hashOrder: false);
            string real = row.GetProperty("contigs").GetString()!;
            cases++;
            if (sorted.ContigsFasta != real) differs++;
            var a = sorted.Contigs.Select(c => c.Sequence.Length).OrderBy(x => x).ToList();
            var b = real.Split('\n').Where(l => l.Length > 0 && l[0] != '>').Select(l => l.Length).OrderBy(x => x).ToList();
            if (a.SequenceEqual(b)) sameSet++;
        }

        Assert.That(differs, Is.GreaterThanOrEqualTo(cases / 3));
        Assert.That(sameSet, Is.EqualTo(cases));
    }

    [Test]
    public void AssembleSgaAsqg_RejectsNegativeRounds()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleSgaAsqg("HT\tVN:i:1\n", trimRounds: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleSgaAsqg("HT\tVN:i:1\n", smoothingRounds: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleSgaAsqg("HT\tVN:i:1\n", trimLength: -1));
    }
}
