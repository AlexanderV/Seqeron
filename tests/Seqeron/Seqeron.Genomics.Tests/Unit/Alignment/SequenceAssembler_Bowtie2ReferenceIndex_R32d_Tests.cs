// ASSEMBLY-COVER-001 R32d (B15 R2-A6): Bowtie2ReferenceIndex builds the Bowtie 2 index once; every result equals the per-call static method (which is pinned to apt bowtie2 2.5.2).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2ReferenceIndex_R32d_Tests
{
    private static string Random(System.Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void AlignRead_EqualsTheStaticMethod_OnTheRealBowtie2Corpus_AlsoConcurrently()
    {
        foreach (var row in OracleData.ReadRows("bowtie2_short_ties_real_oracle.jsonl"))
        {
            var o = row.GetProperty("mode").GetString() == "local" ? ReadPlacementOptions.Local : ReadPlacementOptions.EndToEnd;
            string reference = row.GetProperty("ref").GetString()!;
            var reads = row.GetProperty("reads").EnumerateArray().Select(r => r[1].GetString()!).ToList();
            var quals = row.GetProperty("reads").EnumerateArray().Select(r => r[2].GetString()!).ToList();
            var names = row.GetProperty("reads").EnumerateArray().Select(r => r[0].GetString()!).ToList();
            var index = new Bowtie2ReferenceIndex(reference);
            var expected = reads.Select((r, i) => AlignRead(reference, r, o, true, quals[i], readName: names[i])).ToList();
            Assert.That(index.AlignReads(reads, o, true, quals, names), Is.EqualTo(expected), row.GetProperty("name").GetString());
            var parallel = new ReadAlignment?[reads.Count];
            Parallel.For(0, reads.Count, i => parallel[i] = index.AlignRead(reads[i], o, true, quals[i], readName: names[i]));
            Assert.That(parallel, Is.EqualTo(expected));
        }
    }

    [Test]
    public void MultiAndPairMethods_EqualTheStaticMethods_AndExhaustiveModeIsShared()
    {
        var rng = new System.Random(32);
        string reference = Random(rng, 3000);
        reference = string.Concat(reference, reference.AsSpan(100, 300));
        var index = new Bowtie2ReferenceIndex(reference);
        var k = ReadPlacementOptions.EndToEnd with { Heuristic = new Bowtie2SearchOptions { ReportAll = true } };
        for (int i = 0; i < 40; i++)
        {
            int at = rng.Next(0, 2500);
            string r1 = reference.Substring(at, 60);
            string r2 = ReverseStrand(reference.Substring(at + 150, 60));
            Assert.That(index.AlignReadMulti(r1, k, readName: "a" + i), Is.EqualTo(AlignReadMulti(reference, r1, k, readName: "a" + i)));
            Assert.That(index.AlignReadPair(r1, r2, ReadPlacementOptions.EndToEnd, name1: "p" + i, name2: "p" + i),
                Is.EqualTo(AlignReadPair(reference, r1, r2, ReadPlacementOptions.EndToEnd, name1: "p" + i, name2: "p" + i)));
            Assert.That(index.AlignReadPairMulti(r1, r2, k, name1: "p" + i, name2: "p" + i),
                Is.EqualTo(AlignReadPairMulti(reference, r1, r2, k, name1: "p" + i, name2: "p" + i)));
            Assert.That(index.AlignRead(r1, ReadPlacementOptions.Exhaustive), Is.EqualTo(AlignRead(reference, r1, ReadPlacementOptions.Exhaustive)));
        }

        Assert.That(index.Reference, Is.EqualTo(reference));
        Assert.Throws<ArgumentNullException>(() => new Bowtie2ReferenceIndex(null!));
        Assert.Throws<ArgumentException>(() => index.AlignReads(new[] { "ACGT" }, ReadPlacementOptions.EndToEnd, qualities: Array.Empty<string>()));
        Assert.Throws<ArgumentException>(() => index.AlignReadMulti("ACGT", ReadPlacementOptions.Exhaustive));
    }

    private static string ReverseStrand(string s)
        => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
}
