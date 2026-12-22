// ASSEMBLY-KMER / KmerAnalyzer R17-WP5 (A23-9) - real jellyfish 2.3.1 and KMC 3.2.4 (distro packages) k-mer tables.
// Corpus: TestData/Assembly/kmer_counters_real_oracle.jsonl.gz written by tools/review/oracles/B10/kmer_counters_real_oracle.py
//         (150 multi-read inputs, k 1..31, canonical / forward, N / IUPAC / U / '-' / lower case, reads shorter than k, count bounds).
// Evidence: docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md (R17-WP5 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-CORRECT-001.md

using System.Text.Json;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class KmerAnalyzer_RealCounters_Tests
{
    [Test]
    public void CountKmers_AcgtOnly_EqualsRealJellyfishAndKmcTables()
    {
        var rows = OracleData.ReadRows("kmer_counters_real_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(150));
        int kmers = 0;
        foreach (var c in rows)
        {
            int k = c.GetProperty("k").GetInt32();
            bool canonical = c.GetProperty("canonical").GetBoolean();
            int lower = c.GetProperty("lower").GetInt32();
            long upper = c.GetProperty("upper").GetInt64();
            var options = new KmerCountingOptions(Canonical: canonical, AcgtOnly: true);
            var total = new Dictionary<string, int>();
            foreach (var read in c.GetProperty("reads").EnumerateArray())
                foreach (var (kmer, n) in KmerAnalyzer.CountKmers(read.GetString()!, k, options))
                    total[kmer] = total.GetValueOrDefault(kmer) + n;
            // jellyfish -L/-U and kmc -ci/-cx are the same inclusive count bounds
            var mine = total.Where(p => p.Value >= lower && p.Value <= upper).OrderBy(p => p.Key, StringComparer.Ordinal).ToList();
            foreach (var tool in new[] { "jellyfish", "kmc" })
            {
                var real = c.GetProperty(tool).EnumerateObject().OrderBy(p => p.Name, StringComparer.Ordinal).ToList();
                Assert.That(mine.Select(p => p.Key), Is.EqualTo(real.Select(p => p.Name)), $"{tool} k={k} canonical={canonical} bounds {lower}..{upper}");
                Assert.That(mine.Select(p => p.Value), Is.EqualTo(real.Select(p => p.Value.GetInt32())), $"{tool} k={k} canonical={canonical}");
            }

            kmers += mine.Count;
        }

        Assert.That(kmers, Is.GreaterThan(5000));
    }
}
