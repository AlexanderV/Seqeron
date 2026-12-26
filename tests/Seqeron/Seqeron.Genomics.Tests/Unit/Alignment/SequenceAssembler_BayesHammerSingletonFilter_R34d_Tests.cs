// ASSEMBLY-DBG-001 R34d (F3600; F3307) - count_filter_singletons of BayesHammer (spades.py --meta / --large-genome) is the counting quotient filter of spades-hammer.
// Sources (ablab/spades v3.15.5, read as text): projects/hammer/kmer_data.cpp, common/adt/{cqf,hll}.hpp, ext/src/gqf/gqf.c.
// Oracle: the apt spades 3.15.5 (`spades.py --large-genome|--meta --only-error-correction -t 1`): tools/review/oracles/B10/spades_hammer_filter_real.py
// -> TestData/Assembly/spades_r34d_hammer_filter_real.jsonl.gz (rows with `overfilled` are high-coverage inputs that over-fill the filter).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BayesHammerSingletonFilter_R34d_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_r34d_hammer_filter_real.jsonl").ToArray();

    private static BayesHammerResult Run(JsonElement row, BayesHammerSingletonFilter filter)
    {
        var recs = row.GetProperty("recs").EnumerateArray().Select(x => x.EnumerateArray().Select(m => (S: m[0].GetString()!, Q: (string?)m[1].GetString()!)).ToArray()).ToList();
        var library = row.GetProperty("paired").GetBoolean()
            ? new BayesHammerLibrary(recs.Select(x => x[0].S).ToList(), recs.Select(x => x[0].Q).ToList(), recs.Select(x => x[1].S).ToList(), recs.Select(x => x[1].Q).ToList())
            : new BayesHammerLibrary(Array.Empty<string>(), null, Array.Empty<string>(), null, recs.Select(x => x[0].S).ToList(), recs.Select(x => x[0].Q).ToList());
        return CorrectReadsBayesHammerLibraries(new[] { library },
            new BayesHammerOptions { QualityOffset = 33, FilterSingletons = true, SingletonFilter = filter })[0];
    }

    private static string[] Real(JsonElement row, params string[] names)
        => names.SelectMany(n => row.GetProperty("out").GetProperty(n).EnumerateArray()).Select(x => x[0].GetString() + " " + x[1].GetString()).ToArray();

    private static string[] Records(IReadOnlyList<string> reads, IReadOnlyList<string> qualities) => reads.Zip(qualities, (s, q) => s + " " + q).ToArray();

    private static bool SameAsReal(JsonElement row, BayesHammerResult result)
        => Records(result.PaddedLeftReads, result.PaddedLeftQualities).SequenceEqual(Real(row, "left"))
           && Records(result.PaddedRightReads, result.PaddedRightQualities).SequenceEqual(Real(row, "right"))
           && Records(result.PaddedSingleReads, result.PaddedSingleQualities).SequenceEqual(Real(row, "single", "unpaired"));

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("id").GetInt32()).Select(i => new TestCaseData(i).SetName($"RealSingletonFilter_{i}"));

    [TestCaseSource(nameof(Cases))]
    public void DefaultFilter_EqualsRealHammer_ReadsAndIndexedKmers(int id)
    {
        var row = Rows.Single(r => r.GetProperty("id").GetInt32() == id);
        var result = Run(row, BayesHammerSingletonFilter.CountingQuotientFilter);
        Assert.Multiple(() =>
        {
            Assert.That(result.Statistics.IndexedKmers, Is.EqualTo(row.GetProperty("out").GetProperty("kmers").GetInt32()), "k-mers of the index (spades.log)");
            Assert.That(SameAsReal(row, result), Is.True, "corrected/*.cor.fastq");
        });
    }

    [Test]
    public void ExactFilter_IsTheOptInOldMode_AndDiffersFromRealHammer()
    {
        int kmerCount = 0, reads = 0;
        foreach (var row in Rows)
        {
            var result = Run(row, BayesHammerSingletonFilter.Exact);
            if (result.Statistics.IndexedKmers != row.GetProperty("out").GetProperty("kmers").GetInt32()) kmerCount++;
            if (!SameAsReal(row, result)) reads++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(kmerCount, Is.EqualTo(Rows.Length));
            Assert.That(reads, Is.GreaterThan(0));
            Assert.That(new BayesHammerOptions().SingletonFilter, Is.EqualTo(BayesHammerSingletonFilter.CountingQuotientFilter));
        });
    }

    [Test]
    public void CountingQuotientFilter_AtLowLoad_CountsEveryFingerprintExactly()
    {
        var random = new Random(3600);
        var filter = new SpadesCountingQuotientFilter(14);
        var expected = new Dictionary<ulong, ulong>();
        // 14 quotient bits + 8 remainder bits; counts 1..600 use every counter encoding (1, 2, 3, extended, carried digits), remainders 0 and 255 included
        foreach (ulong key in Enumerable.Range(0, 300).Select(_ => (ulong)random.NextInt64(1 << 22)).Concat(new ulong[] { 0, 255, 256, 511, (1 << 22) - 1 }).Distinct())
            expected[key] = (ulong)(random.Next(10) == 0 ? random.Next(4, 601) : random.Next(1, 5));
        var additions = expected.SelectMany(p => Enumerable.Repeat(p.Key, (int)p.Value)).OrderBy(_ => random.Next()).ToList();
        foreach (ulong key in additions) filter.Add(key);

        Assert.Multiple(() =>
        {
            foreach (var (key, count) in expected) Assert.That(filter.Count(key), Is.EqualTo(count), $"key {key}");
            Assert.That(filter.Count(expected.Keys.First() | (1UL << 40)), Is.EqualTo(expected.Values.First()), "only the low qbits + 8 bits are the fingerprint");
            for (ulong key = 1000; key < 1200; key++)
                if (!expected.ContainsKey(key)) Assert.That(filter.Count(key), Is.Zero, $"absent key {key}");
        });
    }
}
