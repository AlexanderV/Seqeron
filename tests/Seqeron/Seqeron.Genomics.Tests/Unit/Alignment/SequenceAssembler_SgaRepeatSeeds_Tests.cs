// B10 p12: the seed de-duplication of OverlapAlgorithm::findOverlapBlocksInexact (std::sort + std::unique on the left BWT interval) against the REAL sga 0.10.15.
// Oracle: tools/review/oracles/B10/sga_tools_real_oracle.py {rmdupr|overlapr} 400 21 (short tandem repeats; frozen rows sga_repeat_seeds_real_oracle.jsonl,
// each of which the earlier stable sort got wrong).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaRepeatSeeds_Tests
{
    private static List<JsonElement> Rows(string cmd) =>
        OracleData.ReadRows("sga_repeat_seeds_real_oracle.jsonl").Where(r => r.GetProperty("cmd").GetString() == cmd).ToList();

    private static List<SgaRead> Reads(JsonElement row) =>
        row.GetProperty("reads").EnumerateArray().Select((x, i) => new SgaRead("r" + i, x.GetString()!)).ToList();

    private static List<SgaRead> Reads(params string[] sequences) => sequences.Select((s, i) => new SgaRead("x" + i, s)).ToList();

    // sga index -a sais reads.fa ; sga rmdup -e 0.1 reads.fa (0.10.15): the second read is matched 7 times, not 6.
    [Test]
    public void Rmdup_GcRepeatReproducer_EqualsRealSga()
    {
        var got = SequenceAssembler.SgaRmdup(Reads(
            "GGGTGCGCGCGCCCGCGCGCTCGCGCGCGCGCGCGCGCGCGCGCGCGCGC",
            "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGC",
            "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCTCACCC",
            "GGGTGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGCGGGCGCGCGCGG",
            "GCGCGCGCGCGCGCGCGCGCGCGCGCACCCGGAACCCAGGCCAAGTTAGT"), 0.1);
        Assert.That(got.Reads.Select(r => (r.Id, r.NumDuplicates)), Is.EqualTo(new[] { ("x0", 4), ("x4", 1) }));
        Assert.That(got.Duplicates.Select(r => (r.Id, r.NumDuplicates)), Is.EqualTo(new[] { ("x1", 7), ("x2", 4), ("x3", 5) }));
    }

    [Test]
    public void Rmdup_RepeatRichSets_EqualRealSga()
    {
        var rows = Rows("rmdupr");
        Assert.That(rows, Has.Count.EqualTo(12));
        foreach (var row in rows)
        {
            var got = SequenceAssembler.SgaRmdup(Reads(row), row.GetProperty("opts").GetProperty("e").GetDouble());
            Assert.That(got.Fasta, Is.EqualTo(row.GetProperty("out").GetString()));
            Assert.That(got.DuplicateFasta, Is.EqualTo(row.GetProperty("dups").GetString()));
        }
    }

    [Test]
    public void Overlap_RepeatRichSets_VertexAndEdgeRecordsEqualRealSga()
    {
        var rows = Rows("overlapr");
        Assert.That(rows, Has.Count.EqualTo(12));
        foreach (var row in rows)
        {
            var opts = row.GetProperty("opts");
            string asqg = SequenceAssembler.SgaOverlapAsqg(Reads(row), opts.GetProperty("m").GetInt32(), opts.GetProperty("e").GetDouble());
            var records = asqg.Split('\n').Where(l => l.StartsWith("VT", StringComparison.Ordinal) || l.StartsWith("ED", StringComparison.Ordinal));
            Assert.That(string.Concat(records.Select(l => l + "\n")), Is.EqualTo(row.GetProperty("out").GetString()));
        }
    }
}
