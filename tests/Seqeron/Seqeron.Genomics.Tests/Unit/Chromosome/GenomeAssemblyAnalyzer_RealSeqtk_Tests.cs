// ASSEMBLY-GAPS-001 / ASSEMBLY-STATS-001 R17-WP5 (A23-9) - real seqtk 1.4-r122 (distro package) `gap -l L` and `comp`.
// Corpus: TestData/Assembly/seqtk_real_oracle.jsonl.gz written by tools/review/oracles/B10/seqtk_real_oracle.py (150 multi-record FASTA inputs).
// Evidence: docs/Evidence/ASSEMBLY-GAPS-001-Evidence.md (R17-WP5 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-GAPS-001.md

using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_RealSeqtk_Tests
{
    [Test]
    public void FindGaps_EqualsRealSeqtkGap_AtMinLengths1To10()
    {
        var rows = OracleData.ReadRows("seqtk_real_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(150));
        int compared = 0;
        foreach (var c in rows)
        {
            var records = c.GetProperty("records").EnumerateArray().Select(r => (r.GetProperty("id").GetString()!, r.GetProperty("seq").GetString()!)).ToList();
            foreach (var l in c.GetProperty("gaps").EnumerateObject())
            {
                // seqtk prints 0-based half-open BED; GapInfo is 0-based with an inclusive End
                var mine = GenomeAssemblyAnalyzer.FindGaps(records, int.Parse(l.Name)).Select(g => (g.SequenceId, g.Start, g.End + 1)).ToList();
                var real = l.Value.EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetInt32(), r[2].GetInt32())).ToList();
                Assert.That(mine, Is.EqualTo(real), $"-l {l.Name}: {c}");
                compared += real.Count;
            }
        }

        Assert.That(compared, Is.GreaterThan(1500));
    }

    [Test]
    public void CalculateStatistics_GcContentAndGapTotals_EqualRealSeqtkCompAndGap()
    {
        foreach (var c in OracleData.ReadRows("seqtk_real_oracle.jsonl"))
        {
            var records = c.GetProperty("records").EnumerateArray().Select(r => (r.GetProperty("id").GetString()!, r.GetProperty("seq").GetString()!)).ToList();
            var stats = GenomeAssemblyAnalyzer.CalculateStatistics(records);
            long length = 0, a = 0, cc = 0, g = 0, t = 0;
            foreach (var p in c.GetProperty("comp").EnumerateObject())
            {
                var v = p.Value.EnumerateArray().Select(x => x.GetInt64()).ToArray();
                length += v[0]; a += v[1]; cc += v[2]; g += v[3]; t += v[4];
            }

            var gaps = c.GetProperty("gaps").GetProperty("1").EnumerateArray().ToList();
            long acgt = a + cc + g + t;
            Assert.That(stats.TotalLength, Is.EqualTo(length), "length");
            Assert.That(stats.GcContent, Is.EqualTo(acgt == 0 ? 0 : (cc + g) / (double)acgt).Within(1e-12), $"GC: {c}");
            Assert.That(stats.TotalGaps, Is.EqualTo(gaps.Count), "gap runs");
            Assert.That(stats.TotalGapLength, Is.EqualTo(gaps.Sum(r => r[2].GetInt64() - r[1].GetInt64())), "gap bases");
            Assert.That(stats.TotalLength - stats.TotalGapLength, Is.EqualTo(acgt), "non-gap bases = seqtk comp A+C+G+T");
        }
    }
}
