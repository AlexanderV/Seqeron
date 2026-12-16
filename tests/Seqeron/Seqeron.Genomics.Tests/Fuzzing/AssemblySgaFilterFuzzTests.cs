using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for sga filter (ASSEMBLY-STRINGGRAPH-001 R10, F817): never throws on valid reads, partitions the input, is deterministic, is symmetric under reverse-complementing every read
/// (all checks count both strands) and, for the k-mer check alone, independent of the order of the reads.</summary>
[TestFixture]
public class AssemblySgaFilterFuzzTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static List<SgaFilterInput> RandomReads(Random rng)
    {
        string genome = new(Enumerable.Range(0, rng.Next(80, 260)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        int n = rng.Next(0, 45), rl = rng.Next(8, 90);
        var reads = new List<string>();
        for (int i = 0; i < n; i++)
        {
            int p = rng.Next(0, Math.Max(1, genome.Length - rl));
            string r = genome.Substring(p, Math.Min(rl, genome.Length - p));
            if (rng.Next(8) == 0) r = r.Remove(rng.Next(r.Length), 1) is { Length: > 0 } t ? t : r;
            if (rng.Next(3) == 0) r = Rc(r);
            if (rng.Next(12) == 0) r = new string("ACGT"[rng.Next(4)], r.Length);
            reads.Add(r);
        }

        return reads.Select((r, i) => new SgaFilterInput("r" + i, rng.Next(5) == 0 ? r.ToLowerInvariant() : r)).ToList();
    }

    [Test]
    public void RandomReadSets_PartitionTheInput_AreDeterministicAndStrandSymmetric()
    {
        var rng = new Random(20261215);
        for (int it = 0; it < 60; it++)
        {
            var reads = RandomReads(rng);
            var o = new SgaFilterOptions(rng.Next(5, 30), rng.Next(1, 4), rng.Next(8) != 0, rng.Next(4) == 0, rng.Next(5) != 0, rng.Next(4) == 0, rng.Next(3) == 0, rng.Next(3) == 0);
            SgaFilterResult a = null!;
            Assert.DoesNotThrow(() => a = SequenceAssembler.SgaFilterReads(reads, o), $"it {it}");
            var b = SequenceAssembler.SgaFilterReads(reads, o);
            Assert.That(b.PassFasta, Is.EqualTo(a.PassFasta), "deterministic");
            Assert.That(a.Kept + a.Discarded, Is.EqualTo(reads.Count));
            Assert.That(a.Kept, Is.EqualTo(a.Reads.Count(r => r.Passed)));
            Assert.That(a.FailedKmer + a.FailedDuplicate + a.FailedHomopolymer + a.FailedLowComplexity, Is.EqualTo(a.Discarded));
            Assert.That(a.PassFasta.Count(c => c == '>'), Is.EqualTo(a.Kept));
            Assert.That(a.DiscardFasta.Count(c => c == '>'), Is.EqualTo(a.Discarded));
            if (!o.CheckKmer) Assert.That(a.FailedKmer, Is.EqualTo(0));
            if (!o.CheckHomopolymer) Assert.That(a.FailedHomopolymer, Is.EqualTo(0));
            if (!o.CheckLowComplexity) Assert.That(a.FailedLowComplexity, Is.EqualTo(0));

            var flipped = SequenceAssembler.SgaFilterReads(reads.Select(r => new SgaFilterInput(r.Id, Rc(r.Sequence.ToUpperInvariant()))).ToList(), o);
            Assert.That(flipped.Reads.Select(r => r.Failure).ToArray(), Is.EqualTo(a.Reads.Select(r => r.Failure).ToArray()),
                $"it {it}: reverse-complementing every read leaves every verdict unchanged (all counts are strand-symmetric)");
        }
    }

    [Test]
    public void KmerCheckAlone_IsIndependentOfReadOrder()
    {
        var rng = new Random(77);
        for (int it = 0; it < 30; it++)
        {
            var reads = RandomReads(rng);
            var o = new SgaFilterOptions(rng.Next(5, 20), rng.Next(1, 4), true, rng.Next(2) == 0, CheckDuplicates: false);
            var a = SequenceAssembler.SgaFilterReads(reads, o).Reads.ToDictionary(r => r.Id, r => r.Passed);
            var shuffled = reads.OrderBy(_ => rng.Next()).ToList();
            var b = SequenceAssembler.SgaFilterReads(shuffled, o).Reads.ToDictionary(r => r.Id, r => r.Passed);
            Assert.That(b, Is.EquivalentTo(a), $"it {it}");
        }
    }
}
