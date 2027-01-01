// ASSEMBLY-DBG-001 / B10 R49: IDBA-UD output order and strand.
// Sources (loneknightpy/idba master, opened as text): container/hash_table.h, basic/kmer.h, basic/hash.h, graph/hash_graph.cpp/.h (AssembleFunc, InsertKmers*),
// graph/vertex_status.h, assembly/assembly_utility.cpp (BuildKmerFile, ReadKmerFile, IterateHashGraph), assembly/local_assembler.cpp, release/idba_ud.cpp.
// Oracle: real idba_ud 1.1.3 --num_threads 1 (tools/review/oracles/B10/idba_ud_order_real_oracle.py): contig.fa and every scaffold*.fa, compared as ordered lists.

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_IdbaOrder_R49_Tests
{
    private static string[] Strings(System.Text.Json.JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToArray();

    [Test]
    public void AssembleIdbaUd_ContigsAndScaffolds_EqualRealIdbaUd_OrderAndStrand()
    {
        var failed = new List<string>();
        int cases = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("idba_ud_order_real_oracle.jsonl"))
        {
            int Int(string name, int fallback) => c.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
            bool Flag(string name, bool fallback) => c.TryGetProperty(name, out var v) ? v.GetBoolean() : fallback;

            var reads = Strings(c.GetProperty("reads"));
            var ks = c.GetProperty("kSizes").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var align = new IdbaCorrectionOptions(c.TryGetProperty("similar", out var s) ? s.GetDouble() : 0.95, Int("maxMismatch", 3), Int("seedKmerSize", 30));
            var graph = new IdbaContigGraphOptions(Flag("bubble", true), Flag("coverage", true), Flag("localAssembly", true),
                Int("innerMinK", 10), Int("innerStep", 5), Flag("preCorrection", false));
            int minContig = Int("minContigLength", IdbaDefaultMinContigLength);
            var extra = c.TryGetProperty("extraLibraries", out var e)
                ? e.EnumerateArray().Select(l => (IReadOnlyList<string>)Strings(l)).ToList() : null;
            var longs = c.TryGetProperty("longReads", out var lr) ? Strings(lr) : null;

            var got = AssembleIdbaUd(reads, ks, minContig, Int("minSupport", 1), Int("minCount", 2), Flag("correctReads", true), align, graph,
                new IdbaScaffoldOptions(Int("minPairs", 3), minContig, align), extra, longs);

            var scaffolds = c.GetProperty("scaffolds").EnumerateArray().Select(Strings).ToList();
            bool same = got.Assembly.Contigs.SequenceEqual(Strings(c.GetProperty("contigs")))
                && got.Scaffolds!.Levels.Count == scaffolds.Count
                && scaffolds.Select((level, i) => got.Scaffolds.Levels[i].Scaffolds.SequenceEqual(level)).All(x => x);
            if (!same)
                failed.Add(c.GetProperty("name").GetString()!);
            cases++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(failed, Is.Empty, string.Join(", ", failed));
            Assert.That(cases, Is.EqualTo(94));
        });
    }

    /// <summary><c>ReadSequence(ShortSequence)</c> calls <c>TrimN</c>: trailing non-ACGT of a paired read is not assembled (it is not read as A).</summary>
    [Test]
    public void AssembleDeBruijnMultiK_ContigGraph_TrailingNonAcgtIsTrimmedAsShortSequenceDoes()
    {
        var c = SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("idba_ud_order_real_oracle.jsonl").First();
        var reads = Strings(c.GetProperty("reads"));
        var ks = c.GetProperty("kSizes").EnumerateArray().Select(x => x.GetInt32()).ToList();

        var plain = AssembleDeBruijnMultiK(reads, ks, contigGraph: new IdbaContigGraphOptions()).Contigs;
        var padded = AssembleDeBruijnMultiK(reads.Select(r => r + "NN").ToList(), ks, contigGraph: new IdbaContigGraphOptions()).Contigs;

        Assert.That(padded, Is.EqualTo(plain));
    }
}
