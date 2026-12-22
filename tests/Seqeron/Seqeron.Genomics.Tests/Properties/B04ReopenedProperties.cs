using FsCheck;
using FsCheck.Fluent;
using Seqeron.Genomics.Tests.Metamorphic;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier property tests for the B04 reopened round (docs/Validation/review-2026-09/B04.md F66, F68, F71):
/// <list type="bullet">
/// <item>F71 (B04 for B06): <see cref="KmerAnalyzer.CountKmersParallel"/>, <see cref="KmerAnalyzer.CountSpacedWords(string, string)"/>,
/// <see cref="KmerAnalyzer.FindClumps"/> and <see cref="KmerAnalyzer.FindKmerPositions"/> fold sequence text by ASCII rules
/// only, like <see cref="KmerAnalyzer.CountKmers(string, int)"/> (F66, KmerAnalyzer.CountKmersCore). On random input
/// containing U+0130, U+0131, U+017F, U+212A they agree with brute-force oracles over the ASCII-folded text
/// (<see cref="SequenceCase.ToUpperAscii(string)"/>), and the parallel counter equals the sequential one, including on an
/// input above 2 × 65 536 windows (the parallel chunking threshold region).</item>
/// <item>F68: <c>SequenceComplexity.ShannonEntropyBits</c> is the one nats → bits host; it is bit-identical to
/// <see cref="StatisticsHelper.ShannonIndex"/> / ln 2 on random tables, and its two foreign callers stay bit-identical:
/// <see cref="KmerAnalyzer.AnalyzeKmers(string, int)"/>.Entropy == <see cref="KmerAnalyzer.CalculateKmerEntropy"/>, and
/// <see cref="SequenceStatistics.CalculateShannonEntropy"/> == the kernel over its documented letter table
/// (B03 contract: <c>ToUpperInvariant</c> + <c>char.IsLetter</c>, kept on purpose by B03 F45).</item>
/// </list>
/// Expected values come from brute-force definitions (Rosalind BA1E clumps, CLRS string matching, spaced-seed word
/// extraction) and from <see cref="StatisticsHelper.ShannonIndex"/>, never from the code under test.
///
/// Test Units: KMER-COUNT-001, KMER-FREQ-001, KMER-FIND-001, SEQ-COMPLEX-KMER-001, SEQ-ENTROPY-001.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Complexity")]
public class B04ReopenedProperties
{
    private static readonly Gen<int> Seeds = Gen.Choose(0, int.MaxValue - 1);

    private static long Bits(double d) => BitConverter.DoubleToInt64Bits(d);

    private static string Canon(Dictionary<string, int> d) =>
        string.Join(",", d.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Key + "=" + kv.Value));

    private static Dictionary<string, int> BruteCount(string s, int k)
    {
        string u = SequenceCase.ToUpperAscii(s);
        var d = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i + k <= u.Length; i++)
            d[u.Substring(i, k)] = d.GetValueOrDefault(u.Substring(i, k)) + 1;
        return d;
    }

    /// <summary>F66/F71: CountKmers and CountKmersParallel equal the brute-force tally of the ASCII-folded text.</summary>
    [FsCheck.NUnit.Property(MaxTest = 120)]
    public Property CountKmers_AndParallel_EqualAsciiFoldedTally_OnNonAsciiInput()
    {
        var gen = from seed in Seeds from n in Gen.Choose(0, 400) from k in Gen.Choose(1, 6) select (seed, n, k);
        return Prop.ForAll(gen.ToArbitrary(), t =>
        {
            string s = B04ReopenedMetamorphicTests.Mixed(new Random(t.seed), t.n);
            string oracle = Canon(BruteCount(s, t.k));
            bool ok = Canon(KmerAnalyzer.CountKmers(s, t.k)) == oracle
                      && Canon(KmerAnalyzer.CountKmersParallel(s, t.k)) == oracle
                      && Canon(KmerAnalyzer.CountKmersParallel(s, t.k, default, 2)) == oracle;
            return ok.Label($"k={t.k} s={s}");
        });
    }

    /// <summary>
    /// F71 regression lock on a long input: more than 2 × 65 536 windows, so the parallel path splits the text into
    /// several chunks; with non-ASCII letters at random positions it must equal the sequential count exactly and keep
    /// every non-ASCII k-mer as its own key (no 'S' / 'I' / 'i' / 'k' alias).
    /// </summary>
    [Test]
    [CancelAfter(120_000)]
    public void CountKmersParallel_EqualsCountKmers_OnLongNonAsciiInput()
    {
        var rng = new Random(71);
        string s = B04ReopenedMetamorphicTests.Mixed(rng, 2 * 65_536 + 9_000);
        foreach (int k in new[] { 1, 3, 7 })
        {
            var seq = KmerAnalyzer.CountKmers(s, k);
            var par = KmerAnalyzer.CountKmersParallel(s, k);
            var par4 = KmerAnalyzer.CountKmersParallel(s, k, default, 4);
            Assert.Multiple(() =>
            {
                Assert.That(s.Length - k + 1, Is.GreaterThan(2 * 65_536));
                Assert.That(Canon(par), Is.EqualTo(Canon(seq)), $"k={k}");
                Assert.That(Canon(par4), Is.EqualTo(Canon(seq)), $"k={k}");
                Assert.That(Canon(seq), Is.EqualTo(Canon(BruteCount(s, k))), $"k={k}");
                Assert.That(seq.Keys.Any(key => key.Any(c => B04ReopenedMetamorphicTests.NonAscii.Contains(c))), Is.True);
            });
        }
    }

    /// <summary>F71: CountSpacedWords equals the brute-force spaced-word tally of the ASCII-folded text (and CountKmers for an all-'1' pattern).</summary>
    [FsCheck.NUnit.Property(MaxTest = 150)]
    public Property CountSpacedWords_EqualsBruteForce_OnNonAsciiInput()
    {
        var gen = from seed in Seeds from n in Gen.Choose(0, 200) select (seed, n);
        return Prop.ForAll(gen.ToArbitrary(), t =>
        {
            var rng = new Random(t.seed);
            string s = B04ReopenedMetamorphicTests.Mixed(rng, t.n);
            int span = rng.Next(1, 7);
            var pat = new char[span];
            for (int i = 0; i < span; i++) pat[i] = i == 0 || i == span - 1 || rng.Next(2) == 0 ? '1' : '0';
            string pattern = new(pat);
            string u = SequenceCase.ToUpperAscii(s);
            var oracle = new Dictionary<string, int>(StringComparer.Ordinal);
            for (int i = 0; i + span <= u.Length; i++)
            {
                string word = new(Enumerable.Range(0, span).Where(j => pattern[j] == '1').Select(j => u[i + j]).ToArray());
                oracle[word] = oracle.GetValueOrDefault(word) + 1;
            }
            bool ok = Canon(KmerAnalyzer.CountSpacedWords(s, pattern)) == Canon(oracle)
                      && Canon(KmerAnalyzer.CountSpacedWords(s, new string('1', span))) == Canon(KmerAnalyzer.CountKmers(s, span));
            return ok.Label($"pattern={pattern} s={s}");
        });
    }

    /// <summary>F71: FindClumps equals the Rosalind BA1E definition evaluated window by window with CountKmers.</summary>
    [FsCheck.NUnit.Property(MaxTest = 120)]
    public Property FindClumps_EqualsWindowDefinition_OnNonAsciiInput()
    {
        var gen = from seed in Seeds from n in Gen.Choose(0, 160) select (seed, n);
        return Prop.ForAll(gen.ToArbitrary(), t =>
        {
            var rng = new Random(t.seed);
            string s = B04ReopenedMetamorphicTests.Mixed(rng, t.n);
            int k = rng.Next(1, 5), L = rng.Next(k, 40), minOcc = rng.Next(2, 5);
            var oracle = new SortedSet<string>(StringComparer.Ordinal);
            for (int i = 0; i + L <= s.Length; i++)
                foreach (var kv in KmerAnalyzer.CountKmers(s.Substring(i, L), k))
                    if (kv.Value >= minOcc) oracle.Add(kv.Key);
            var got = new SortedSet<string>(KmerAnalyzer.FindClumps(s, k, L, minOcc), StringComparer.Ordinal);
            var windows = KmerAnalyzer.FindClumpWindows(s, k, L, minOcc);
            bool ok = got.SetEquals(oracle)
                      && new SortedSet<string>(windows.Select(c => c.Kmer), StringComparer.Ordinal).SetEquals(oracle);
            return ok.Label($"k={k} L={L} t={minOcc} s={s}");
        });
    }

    /// <summary>F71: FindKmerPositions equals naive ordinal matching on the ASCII-folded text, and its hit count equals CountKmers.</summary>
    [FsCheck.NUnit.Property(MaxTest = 150)]
    public Property FindKmerPositions_EqualsNaiveMatching_OnNonAsciiInput()
    {
        var gen = from seed in Seeds from n in Gen.Choose(1, 200) select (seed, n);
        return Prop.ForAll(gen.ToArbitrary(), t =>
        {
            var rng = new Random(t.seed);
            string s = B04ReopenedMetamorphicTests.Mixed(rng, t.n);
            int k = rng.Next(1, Math.Min(6, s.Length) + 1);
            int at = rng.Next(0, s.Length - k + 1);
            string kmer = rng.Next(3) == 0
                ? B04ReopenedMetamorphicTests.Mixed(rng, k)
                : new string(s.Substring(at, k).Select(c => rng.Next(2) == 0 ? SequenceCase.ToLowerAscii(c) : c).ToArray());
            string u = SequenceCase.ToUpperAscii(s), q = SequenceCase.ToUpperAscii(kmer);
            var oracle = Enumerable.Range(0, u.Length - k + 1).Where(i => string.CompareOrdinal(u, i, q, 0, k) == 0).ToList();
            var got = KmerAnalyzer.FindKmerPositions(s, kmer).ToList();
            bool ok = got.SequenceEqual(oracle) && KmerAnalyzer.CountKmers(s, k).GetValueOrDefault(q) == got.Count;
            return ok.Label($"kmer={kmer} s={s}");
        });
    }

    /// <summary>F68: the single host is bit-identical to ShannonIndex / ln 2 on random positive tables; empty / all-zero → 0.</summary>
    [FsCheck.NUnit.Property(MaxTest = 500)]
    public Property ShannonEntropyBits_BitIdenticalToShannonIndexOverLn2()
    {
        var gen = from seed in Seeds from len in Gen.Choose(0, 40) select (seed, len);
        return Prop.ForAll(gen.ToArbitrary(), t =>
        {
            var rng = new Random(t.seed);
            int max = rng.Next(4) switch { 0 => 2, 1 => 50, 2 => 10_000, _ => int.MaxValue / 64 };
            int[] counts = Enumerable.Range(0, t.len).Select(_ => rng.Next(5) == 0 ? 0 : rng.Next(0, max)).ToArray();
            double got = SequenceComplexity.ShannonEntropyBits(counts);
            bool ok = counts.Sum(c => (long)c) == 0
                ? got == 0.0
                : Bits(got) == Bits(StatisticsHelper.ShannonIndex(counts) / Math.Log(2.0));
            return ok.Label($"counts=[{string.Join(",", counts)}]");
        });
    }

    /// <summary>F68: AnalyzeKmers.Entropy and SequenceStatistics.CalculateShannonEntropy stay bit-identical through the host, on non-ASCII input too.</summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property EntropyCallers_BitIdenticalThroughSingleHost_OnNonAsciiInput()
    {
        var gen = from seed in Seeds from n in Gen.Choose(1, 300) select (seed, n);
        return Prop.ForAll(gen.ToArbitrary(), t =>
        {
            var rng = new Random(t.seed);
            string s = B04ReopenedMetamorphicTests.Mixed(rng, t.n);
            int k = rng.Next(1, Math.Min(8, s.Length) + 1);
            var stats = KmerAnalyzer.AnalyzeKmers(s, k);
            double kmerEntropy = KmerAnalyzer.CalculateKmerEntropy(s, k);
            double viaHost = SequenceComplexity.ShannonEntropyBits(BruteCount(s, k).Values.ToArray());

            // B03 contract (documented, kept on purpose): general letter alphabet, ToUpperInvariant + char.IsLetter.
            var letters = s.ToUpperInvariant().Where(char.IsLetter).GroupBy(c => c).Select(g => g.Count()).ToArray();
            double statsEntropy = SequenceStatistics.CalculateShannonEntropy(s);
            double statsOracle = letters.Length == 0 ? 0 : StatisticsHelper.ShannonIndex(letters) / Math.Log(2.0);

            bool ok = Bits(stats.Entropy) == Bits(kmerEntropy)
                      && Math.Abs(kmerEntropy - viaHost) <= 1e-12
                      && Bits(statsEntropy) == Bits(statsOracle);
            return ok.Label($"k={k} s={s} analyze={stats.Entropy:R} kmer={kmerEntropy:R} host={viaHost:R} stats={statsEntropy:R}/{statsOracle:R}");
        });
    }
}
