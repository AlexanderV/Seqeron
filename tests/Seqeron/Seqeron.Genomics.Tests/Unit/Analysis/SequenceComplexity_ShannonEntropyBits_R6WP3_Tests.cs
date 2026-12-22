// B04 reopened R6-WP3 (B04-R4): the nats -> bits Shannon conversion StatisticsHelper.ShannonIndex(counts) / ln 2 existed three
// times in the Analysis assembly (SequenceComplexity.ShannonEntropyBits, KmerAnalyzer.ShannonEntropyBits (B06),
// SequenceStatistics.CalculateShannonEntropy (B03)), each with its own Ln2 = Math.Log(2.0). It now has one host, the internal
// B04 kernel SequenceComplexity.ShannonEntropyBits, and the two copies are gone. Pure dedup: no observable value changes, so no
// test could fail first. These tests lock (a) bit identity of the kernel with the removed expression
// ShannonIndex(counts) / Math.Log(2.0) over 2000 random count tables, (b) the kernel's empty / all-zero table -> 0 convention,
// (c) the callers: AnalyzeKmers.Entropy == CalculateKmerEntropy bit for bit (B06 lock), AnalyzeKmers' empty-retained path still
// returns the all-zero record (Jellyfish prints zeros), SequenceStatistics.CalculateShannonEntropy bit-identical to the old
// expression and still 0 for empty / letter-free input.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class SequenceComplexity_ShannonEntropyBits_R6WP3_Tests
{
    private static long Bits(double x) => BitConverter.DoubleToInt64Bits(x);

    // The removed private copies, verbatim: ShannonIndex(counts) / Math.Log(2.0).
    private static double OldConversion(IReadOnlyList<int> counts) => StatisticsHelper.ShannonIndex(counts) / Math.Log(2.0);

    [Test]
    public void Kernel_IsBitIdenticalToShannonIndexOverLn2_On2000RandomTables()
    {
        var rng = new Random(20261222);
        int mismatches = 0;
        for (int t = 0; t < 2000; t++)
        {
            int len = rng.Next(1, 65);
            var counts = new int[len];
            int maxCount = rng.Next(4) switch { 0 => 3, 1 => 100, 2 => 10_000, _ => 1_000_000 };
            for (int i = 0; i < len; i++)
                counts[i] = rng.Next(5) == 0 ? 0 : rng.Next(0, maxCount + 1);
            if (counts.All(c => c == 0))
                counts[rng.Next(len)] = 1 + rng.Next(maxCount);

            if (Bits(SequenceComplexity.ShannonEntropyBits(counts)) != Bits(OldConversion(counts)))
                mismatches++;
        }

        Assert.That(mismatches, Is.Zero);
    }

    [Test]
    public void Kernel_EmptyOrAllZeroTable_IsZero_WhereShannonIndexRejects()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceComplexity.ShannonEntropyBits(Array.Empty<int>()), Is.EqualTo(0.0));
            Assert.That(SequenceComplexity.ShannonEntropyBits(new[] { 0, 0, 0 }), Is.EqualTo(0.0));
            Assert.Throws<ArgumentException>(() => StatisticsHelper.ShannonIndex(Array.Empty<int>()));
        });
    }

    [TestCase(new[] { 1, 1 }, 1.0)]
    [TestCase(new[] { 1, 1, 1, 1 }, 2.0)]
    [TestCase(new[] { 7 }, 0.0)]
    public void Kernel_SourcedValues(int[] counts, double expected)
        // Shannon (1948): H = -sum p log2 p; uniform over 2 / 4 symbols = 1 / 2 bits; a single symbol = 0.
        => Assert.That(SequenceComplexity.ShannonEntropyBits(counts), Is.EqualTo(expected).Within(1e-15));

    private static string RandomDna(Random rng, int length)
    {
        const string alphabet = "ACGTacgtN";
        var chars = new char[length];
        for (int i = 0; i < length; i++)
            chars[i] = alphabet[rng.Next(alphabet.Length)];
        return new string(chars);
    }

    [Test]
    public void AnalyzeKmers_Entropy_BitIdenticalToCalculateKmerEntropyAndOldConversion()
    {
        var rng = new Random(4242);
        for (int t = 0; t < 300; t++)
        {
            string seq = RandomDna(rng, rng.Next(8, 200));
            int k = rng.Next(1, 6);
            var stats = KmerAnalyzer.AnalyzeKmers(seq, k);
            var counts = KmerAnalyzer.CountKmers(seq, k).Values.ToArray();
            Assert.That(Bits(stats.Entropy), Is.EqualTo(Bits(KmerAnalyzer.CalculateKmerEntropy(seq, k))), $"{seq} k={k}");
            Assert.That(Bits(stats.Entropy), Is.EqualTo(Bits(OldConversion(counts))), $"{seq} k={k}");
        }
    }

    [Test]
    public void AnalyzeKmers_FilteredEntropy_BitIdenticalToOldConversionOfRetainedTable()
    {
        var rng = new Random(777);
        for (int t = 0; t < 300; t++)
        {
            string seq = RandomDna(rng, rng.Next(20, 300));
            int k = rng.Next(1, 4);
            int lower = rng.Next(0, 4), upper = lower + rng.Next(0, 20);
            var retained = KmerAnalyzer.CountKmers(seq, k).Values.Where(c => c >= lower && c <= upper).ToArray();
            var stats = KmerAnalyzer.AnalyzeKmers(seq, k, lower, upper);
            if (retained.Length == 0)
                Assert.That(stats.Entropy, Is.EqualTo(0.0));
            else
                Assert.That(Bits(stats.Entropy), Is.EqualTo(Bits(OldConversion(retained))), $"{seq} k={k} [{lower},{upper}]");
        }
    }

    [Test]
    public void AnalyzeKmers_EmptyRetained_StillAllZeroRecord_AndBoundsStillRejected()
    {
        // Jellyfish stats prints zeros when nothing is retained (B06 contract, unchanged).
        var zero = new KmerStatistics(0, 0, 0, 0, 0, 0);
        Assert.Multiple(() =>
        {
            Assert.That(KmerAnalyzer.AnalyzeKmers("ACGTACGT", 2, lowerCount: 50), Is.EqualTo(zero), "lower above every count");
            Assert.That(KmerAnalyzer.AnalyzeKmers("ACGTACGT", 2, 5, 1), Is.EqualTo(zero), "upper < lower");
            Assert.That(KmerAnalyzer.AnalyzeKmers("", 3), Is.EqualTo(zero), "empty sequence");
            Assert.That(KmerAnalyzer.AnalyzeKmers("AC", 5), Is.EqualTo(zero), "k > length");
            Assert.That(KmerAnalyzer.AnalyzeKmers("ACGT", 2, lowerCount: 50).SingletonKmers, Is.Zero);
            Assert.Throws<ArgumentOutOfRangeException>(() => KmerAnalyzer.AnalyzeKmers("ACGT", 2, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => KmerAnalyzer.AnalyzeKmers("ACGT", 2, 0, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => KmerAnalyzer.AnalyzeKmers("ACGT", 0));
        });
    }

    [Test]
    public void SequenceStatistics_CalculateShannonEntropy_BitIdenticalToOldConversion()
    {
        var rng = new Random(9001);
        const string alphabet = "ACDEFGHIKLMNPQRSTVWYacgtu*-1 ";
        for (int t = 0; t < 300; t++)
        {
            var chars = new char[rng.Next(1, 120)];
            for (int i = 0; i < chars.Length; i++)
                chars[i] = alphabet[rng.Next(alphabet.Length)];
            string seq = new(chars);

            // The removed body: letter counts of the upper-cased sequence in first-seen order, ShannonIndex / Math.Log(2.0).
            var counts = new Dictionary<char, int>();
            foreach (char ch in seq.ToUpperInvariant())
                if (char.IsLetter(ch))
                    counts[ch] = counts.GetValueOrDefault(ch) + 1;
            double expected = counts.Count == 0 ? 0 : OldConversion(counts.Values.ToArray());

            Assert.That(Bits(SequenceStatistics.CalculateShannonEntropy(seq)), Is.EqualTo(Bits(expected)), seq);
        }
    }

    [Test]
    public void SequenceStatistics_CalculateShannonEntropy_EmptyAndLetterFree_StillZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceStatistics.CalculateShannonEntropy(""), Is.EqualTo(0.0));
            Assert.That(SequenceStatistics.CalculateShannonEntropy(null!), Is.EqualTo(0.0));
            Assert.That(SequenceStatistics.CalculateShannonEntropy("123-*"), Is.EqualTo(0.0));
            Assert.That(SequenceStatistics.CalculateShannonEntropy("ACGT"), Is.EqualTo(2.0).Within(1e-15));
        });
    }
}
