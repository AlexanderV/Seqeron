using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The packed (k+1)-mer counter of the SPAdes graph construction (F4900): inputs of 2^16 windows and more are counted by parallel workers, so the small inputs of the other tests
/// do not reach that path. The public coverage histogram (<c>PHMCoverageFiller</c>: each distinct canonical (k+1)-mer counted twice at its coverage) is compared with a direct string count.
/// </summary>
[TestFixture]
[Category("Alignment")]
public class SequenceAssembler_SpadesKmerCounting_Tests
{
    private static string ReverseComplement(string s)
        => string.Create(s.Length, s, static (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
                span[i] = source[source.Length - 1 - i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' };
        });

    private static List<long> NaiveHistogram(IReadOnlyList<string> reads, int k)
    {
        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string read in reads)
            for (int i = 0; i + k + 1 <= read.Length; i++)
            {
                string window = read.Substring(i, k + 1), reverse = ReverseComplement(window);
                string canonical = string.CompareOrdinal(window, reverse) <= 0 ? window : reverse;
                // the reference reads every read and its reverse complement: a palindrome is met twice per occurrence
                counts[canonical] = counts.GetValueOrDefault(canonical) + (window == reverse ? 2 : 1);
            }

        var histogram = new List<long>();
        foreach (int c in counts.Values)
        {
            while (histogram.Count < c) histogram.Add(0);
            histogram[c - 1] += 2;
        }

        return histogram;
    }

    // k + 1 = 22, 32, 33, 56, 64, 65, 96, 128: one to four packed words, with and without a full last word
    [TestCase(21)]
    [TestCase(31)]
    [TestCase(32)]
    [TestCase(55)]
    [TestCase(63)]
    [TestCase(64)]
    [TestCase(95)]
    [TestCase(127)]
    public void SpadesKmerCoverageHistogram_ParallelSizedInput_EqualsDirectCount(int k)
    {
        var random = new Random(4900 + k);
        string Random(int n) => string.Create(n, random, static (span, r) =>
        {
            for (int i = 0; i < span.Length; i++) span[i] = "ACGT"[r.Next(4)];
        });
        string half = Random(100);
        string genome = Random(4000) + half + ReverseComplement(half) + new string('A', 200) + string.Concat(Enumerable.Repeat("AT", 150)) + Random(3000);
        var reads = new List<string>();
        for (int i = 0; i < 2500; i++)
        {
            string read = genome.Substring(random.Next(genome.Length - 200), 200);
            reads.Add(random.Next(2) == 0 ? read : ReverseComplement(read));
        }

        Assert.That(reads.Sum(r => r.Length - k), Is.GreaterThan(1 << 16), "the input must be large enough for the parallel path");
        Assert.That(SequenceAssembler.SpadesKmerCoverageHistogram(reads, k), Is.EqualTo(NaiveHistogram(reads, k)));
    }
}
