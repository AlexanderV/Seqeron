// B10 R8-WP2 (F742): AlnSinkWrap::sameRead / Read::same (aln_sink.cpp, read.h; bowtie2 v2.5.4) is never used: AlnSinkWrap::nextRead returns 0 ("start from the first stage")
// unconditionally and both callers in bt2_search.cpp (multiseedSearchWorker, the exact-end-to-end worker) drop the return value, so Bowtie 2 never reuses the result of the
// previous read, with or without --ignore-quals (qualitiesMatter = false). Library contract locked here: the placement of a read is independent of the history of calls.
// Oracle: tools/review/oracles/B10/bowtie2_samread_oracle.py (Read::same transcription + the constant nextRead stage) over 130 read / read pairs.

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2SameRead_R8WP2_Tests
{
    private static readonly SequenceAssembler.ReadPlacementOptions IgnoreQuals = new()
    {
        Heuristic = new SequenceAssembler.Bowtie2SearchOptions(),
        IgnoreQualities = true,
    };

    private static string Genome(Random rng, int n)
    {
        var sb = new System.Text.StringBuilder();
        string unit = new(Enumerable.Range(0, 40).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        while (sb.Length < n)
        {
            sb.Append(new string(Enumerable.Range(0, rng.Next(60, 200)).Select(_ => "ACGT"[rng.Next(4)]).ToArray()));
            sb.Append(unit);
        }

        return sb.ToString(0, n);
    }

    [Test]
    public void AlignRead_IgnoreQuals_ResultDoesNotDependOnTheReadsBefore_130Reads()
    {
        var rng = new Random(20261301);
        for (int i = 0; i < 130; i++)
        {
            string g = Genome(rng, 1500);
            int at = rng.Next(0, g.Length - 60);
            string read = g.Substring(at, 40 + rng.Next(0, 20));
            string q1 = new('I', read.Length), q2 = new(Enumerable.Range(0, read.Length).Select(_ => (char)(33 + rng.Next(2, 41))).ToArray());
            var first = SequenceAssembler.AlignRead(g, read, IgnoreQuals, true, q1, readName: "r");
            // The same read again right after itself (sameRead() would be true), then with other qualities, then the first call once more.
            var again = SequenceAssembler.AlignRead(g, read, IgnoreQuals, true, q1, readName: "r");
            var other = SequenceAssembler.AlignRead(g, read, IgnoreQuals, true, q2, readName: "r");
            var last = SequenceAssembler.AlignRead(g, read, IgnoreQuals, true, q1, readName: "r");
            Assert.That(again, Is.EqualTo(first), $"read {i}: same read right after itself");
            Assert.That(last, Is.EqualTo(first), $"read {i}: after a read with other qualities");
            var fresh = SequenceAssembler.AlignRead(g, read, IgnoreQuals, true, q2, readName: "r");
            Assert.That(other, Is.EqualTo(fresh), $"read {i}: no state kept between calls");
        }
    }
}
