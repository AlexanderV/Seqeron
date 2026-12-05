// ASSEMBLY-STRINGGRAPH-001 — fuzz: the FM-index overlap step never throws on valid reads, is deterministic, and every reported overlap is a real
// suffix/prefix overlap within the error rate; the exact search equals the suffix-array path on arbitrary (also repetitive, 2-letter) read sets.
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Fuzzing;

[TestFixture]
public class AssemblyFmIndexFuzzTests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    [Test]
    public void FindOverlapsFmIndex_RandomReadSets_NeverThrow_Deterministic_ValidOverlaps()
    {
        var rng = new Random(20_261_207);
        for (int t = 0; t < 400; t++)
        {
            string alphabet = rng.Next(3) == 0 ? "AC" : "ACGT";
            string g = new(Enumerable.Range(0, rng.Next(10, 120)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            var reads = new List<string>();
            for (int i = 0, count = rng.Next(0, 25); i < count; i++)
            {
                int len = rng.Next(1, Math.Min(g.Length, 40) + 1);
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                if (rng.Next(4) == 0) r = r.ToLowerInvariant();
                reads.Add(rng.Next(2) == 0 ? r : Rc(r.ToUpperInvariant()));
            }

            int minOverlap = rng.Next(2, 14);
            double e = rng.Next(3) == 0 ? new[] { 0.05, 0.1, 0.2 }[rng.Next(3)] : 0.0;
            var options = new FmOverlapOptions
            {
                IrreducibleOnly = false, BothStrands = rng.Next(5) != 0,
                SeedLength = rng.Next(4) == 0 ? rng.Next(1, 10) : 0, MaxSeeds = rng.Next(6) == 0 ? rng.Next(1, 30) : -1,
            };
            var r1 = FindOverlapsFmIndex(reads, minOverlap, e, options);
            var r2 = FindOverlapsFmIndex(reads, minOverlap, e, options);
            Assert.That(r1.Overlaps, Is.EqualTo(r2.Overlaps));
            Assert.That(r1.ContainedReads, Is.EqualTo(r2.ContainedReads));
            int strands = options.BothStrands ? 2 : 1;
            var oriented = reads.SelectMany(r => options.BothStrands ? new[] { r.ToUpperInvariant(), Rc(r.ToUpperInvariant()) } : new[] { r.ToUpperInvariant() }).ToList();
            foreach (var o in r1.Overlaps)
            {
                Assert.That(o.ReadIndex1 / strands, Is.Not.EqualTo(o.ReadIndex2 / strands));
                Assert.That(o.OverlapLength, Is.InRange(minOverlap, Math.Min(oriented[o.ReadIndex1].Length, oriented[o.ReadIndex2].Length) - 1));
                string a = oriented[o.ReadIndex1], b = oriented[o.ReadIndex2];
                int mm = 0;
                for (int i = 0; i < o.OverlapLength; i++)
                {
                    if (a[a.Length - o.OverlapLength + i] != b[i]) mm++;
                }

                Assert.That((double)mm / o.OverlapLength, Is.LessThanOrEqualTo(e + 1e-6));
            }
        }
    }

    [Test]
    public void ExactOverlaps_ArbitraryReadSets_EqualSuffixArray_WhenSubstringFree()
    {
        var rng = new Random(20_261_208);
        for (int t = 0; t < 300; t++)
        {
            string alphabet = rng.Next(2) == 0 ? "AC" : "ACGT";
            string g = new(Enumerable.Range(0, rng.Next(10, 100)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            var all = new List<string>();
            for (int i = 0, count = rng.Next(1, 20); i < count; i++)
            {
                int len = rng.Next(2, Math.Min(g.Length, 30) + 1);
                all.Add(g.Substring(rng.Next(0, g.Length - len + 1), len));
            }

            var info = RemoveContainedReads(all, all.Select(Rc).ToArray(), new ResolvedOverlapParameters(1, 1.0));
            var reads = info.NodeIndex.Select(i => all[i]).ToList();
            int minOverlap = rng.Next(2, 8);
            var oriented = reads.SelectMany(r => new[] { r, Rc(r) }).ToList();
            var expected = FindAllOverlaps(oriented, minOverlap, 1.0).Where(o => o.ReadIndex1 / 2 != o.ReadIndex2 / 2).ToList();
            Assert.That(FindOverlapsFmIndex(reads, minOverlap).Overlaps, Is.EqualTo(expected), string.Join(",", reads));
        }
    }
}
