// B10 p25: sga gapfill against the REAL sga 0.10.15 (apt 0.10.15-7build1).
// Oracle: tools/review/oracles/B10/sga_gapfill_real_oracle.py (frozen rows sga_gapfill_real_oracle.jsonl: output file, the seven printed counters, the std::out_of_range abort).

using System.Globalization;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaGapFill_Tests
{
    private static string Dna(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static List<string> Tile(string genome, int length = 100, int step = 4) =>
        Enumerable.Range(0, (genome.Length - length) / step + 1).Select(i => genome.Substring(i * step, length)).ToList();

    private static string Stats(SgaGapFillResult r) => string.Join(' ', new[]
    {
        r.GapsAttempted, r.GapsFilled, r.FailedNoAnchor, r.FailedNoPath, r.FailedSearchAborted, r.FailedWalk, r.FailedSize,
    }.Select(x => x.ToString(CultureInfo.InvariantCulture)));

    [Test]
    public void SgaGapFill_EqualsRealSga()
    {
        var rows = OracleData.ReadRows("sga_gapfill_real_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(60));
        var totals = new int[7];
        int aborts = 0;
        foreach (var row in rows)
        {
            var reads = row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var options = new SgaGapFillOptions { StartKmer = row.GetProperty("s").GetInt32(), EndKmer = row.GetProperty("e").GetInt32() };
            string scaffolds = row.GetProperty("scaffolds").GetString()!, expected = row.GetProperty("stats").GetString()!;
            if (expected == "ABORT")
            {
                aborts++;
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaGapFill(scaffolds, reads, options));
                continue;
            }

            var got = SequenceAssembler.SgaGapFill(scaffolds, reads, options);
            Assert.That(got.Output, Is.EqualTo(row.GetProperty("output").GetString()));
            Assert.That(Stats(got), Is.EqualTo(expected));
            totals = totals.Zip(expected.Split(' '), (a, b) => a + int.Parse(b, CultureInfo.InvariantCulture)).ToArray();
        }

        Assert.That(totals, Has.All.GreaterThan(0), "every counter of the program occurs in the corpus");
        Assert.That(aborts, Is.GreaterThan(0));
    }

    [Test]
    public void SgaGapFill_ClosesAGapWithTheSequenceOfTheReads()
    {
        string genome = Dna(1, 700);
        var got = SequenceAssembler.SgaGapFill(">s1 extra\n" + genome[..300] + new string('N', 60) + genome[350..] + "\n", Tile(genome));
        Assert.Multiple(() =>
        {
            Assert.That(got.Output, Is.EqualTo(">s1\n" + genome + "\n"));
            Assert.That(got.Records.Single(), Is.EqualTo(new SgaGapFillRecord("s1", genome, null)));
            Assert.That((got.GapsAttempted, got.GapsFilled), Is.EqualTo((1, 1)));
        });
    }

    [Test]
    public void SgaGapFill_KeepsAGapThatHasNoLeftAnchor_AndReadsFastq()
    {
        string genome = Dna(2, 400);
        string scaffold = "NNNNN" + genome[..200];
        var got = SequenceAssembler.SgaGapFill("@q\n" + scaffold + "\n+\n" + new string('I', scaffold.Length) + "\n", Tile(genome));
        Assert.Multiple(() =>
        {
            Assert.That(got.Output, Is.EqualTo("@q\n" + scaffold + "\n+\n" + new string('I', scaffold.Length) + "\n"));
            Assert.That((got.GapsAttempted, got.GapsFilled, got.FailedNoAnchor), Is.EqualTo((1, 0, 1)));
        });
    }

    [Test]
    public void SgaGapFill_StopsAtARecordWithoutSequence_AndDropsAnUnterminatedLine()
    {
        var reads = Tile(Dna(3, 200));
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.SgaGapFill(">a\n\n>b\nACGT\n", reads).Output, Is.Empty);
            Assert.That(SequenceAssembler.SgaGapFill(">a\nACGT\nAC", reads).Output, Is.EqualTo(">a\nACGT\n"));
        });
    }

    [Test]
    public void SgaGapFill_RejectsBadInput()
    {
        var reads = Tile(Dna(4, 200));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => SequenceAssembler.SgaGapFill(null!, reads));
            Assert.Throws<ArgumentNullException>(() => SequenceAssembler.SgaGapFill(">a\nACGT\n", null!));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaGapFill(">a\nACGT\n", ["ACGN"]));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaGapFill(">a\nACGT\n", reads, new SgaGapFillOptions { StartKmer = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaGapFill(">a\nACGT\n", reads, new SgaGapFillOptions { EndKmer = 0 }));
        });
    }
}
