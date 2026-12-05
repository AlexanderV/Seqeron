using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-COMPARE-001 QUAST analysis (<see cref="GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments"/>):
/// random alignment sets never throw and satisfy QUAST invariants (aligned blocks sum to the aligned assembly bases,
/// ≤ contig bases, genome fraction ≤ 100, N50 ≤ largest block, extensive count = classes).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyQuastMisassemblyFuzzTests
{
    [Test]
    public void RandomAlignments_SatisfyInvariants()
    {
        var rng = new Random(2027);
        for (int trial = 0; trial < 1500; trial++)
        {
            int nRef = rng.Next(1, 4);
            var refs = Enumerable.Range(0, nRef).Select(i => ($"r{i}", new string('A', rng.Next(500, 9000)))).ToList();
            var contigs = Enumerable.Range(0, rng.Next(1, 5)).Select(i => ($"c{i}", new string(
                Enumerable.Range(0, rng.Next(200, 5000)).Select(_ => rng.NextDouble() < 0.02 ? 'N' : 'A').ToArray()))).ToList();
            var aligns = new List<GenomeAssemblyAnalyzer.ReferenceAlignment>();
            foreach (var (cid, cseq) in contigs)
            {
                for (int k = rng.Next(0, 6); k > 0; k--)
                {
                    var (rid, rseq) = refs[rng.Next(refs.Count)];
                    int len = rng.Next(1, Math.Min(rseq.Length, cseq.Length) + 1);
                    int s1 = rng.Next(1, rseq.Length - len + 2), s2 = rng.Next(1, cseq.Length - len + 2);
                    bool fwd = rng.Next(4) != 0;
                    aligns.Add(new(rid, cid, s1, s1 + len - 1, fwd ? s2 : s2 + len - 1, fwd ? s2 + len - 1 : s2,
                        rng.Next(3) == 0 ? 90 + rng.NextDouble() * 10 : 100));
                }
            }
            var options = new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = rng.Next(2) == 0, StrictNA = rng.Next(4) == 0 };
            var r = GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments(refs, contigs, aligns, options);

            Assert.That(r.AlignedBlockLengths.Sum(l => (long)l), Is.EqualTo(r.AlignedAssemblyBases), $"trial {trial}");
            Assert.That(r.GenomeFraction, Is.InRange(0.0, 100.0 + 1e-9));
            Assert.That(r.AlignedReferenceBases, Is.LessThanOrEqualTo(r.GenomeSize));
            Assert.That(r.ExtensiveMisassemblies, Is.EqualTo(r.Relocations + r.Translocations + r.Inversions));
            Assert.That(r.MisassembledContigs, Is.LessThanOrEqualTo(contigs.Count));
            Assert.That(r.AlignedBlockLengths, Is.Ordered.Descending);
            if (r.AlignedBlockLengths.Count > 0)
            {
                Assert.That(r.NA50, Is.LessThanOrEqualTo(r.AlignedBlockLengths[0]));
                Assert.That(r.NGA50, Is.LessThanOrEqualTo(r.AlignedBlockLengths[0]));
                Assert.That(r.LA50, Is.LessThanOrEqualTo(r.AlignedBlockLengths.Count));
            }
        }
    }
}
