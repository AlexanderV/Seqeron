using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the QUAST <c>--ambiguity-usage</c> option (R2-WP5): random alignment sets never throw for any usage and
/// satisfy the usage relations (same ambiguous-contig count; extra bases ≤ 0 for none, 0 for one, ≥ 0 for all; reference
/// coverage of all ≥ one; unambiguous inputs are usage independent).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyQuastAmbiguityFuzzTests
{
    private static string Key(ReferenceMisassemblyReport r) =>
        $"{r.ExtensiveMisassemblies}|{r.LocalMisassemblies}|{r.UnalignedContigs}|{r.UnalignedBases}|{r.AlignedAssemblyBases}|{r.AlignedReferenceBases}|{r.DuplicationRatio}|{string.Join(',', r.AlignedBlockLengths)}";

    [Test]
    public void RandomAlignments_UsageRelationsHold()
    {
        var rng = new Random(4242);
        for (int trial = 0; trial < 800; trial++)
        {
            var refs = Enumerable.Range(0, rng.Next(1, 3)).Select(i => ($"r{i}", new string('A', rng.Next(2000, 9000)))).ToList();
            var contigs = Enumerable.Range(0, rng.Next(1, 4)).Select(i => ($"c{i}", new string('A', rng.Next(600, 4000)))).ToList();
            var aligns = new List<ReferenceAlignment>();
            foreach (var (cid, cseq) in contigs)
            {
                bool tops = rng.Next(3) == 0;
                for (int k = rng.Next(1, tops ? 4 : 8); k > 0; k--)
                {
                    var (rid, rseq) = refs[rng.Next(refs.Count)];
                    int len = tops ? cseq.Length : rng.Next(65, Math.Min(rseq.Length, cseq.Length) + 1);
                    int s1 = rng.Next(1, rseq.Length - len + 2), s2 = tops ? 1 : rng.Next(1, cseq.Length - len + 2);
                    bool fwd = rng.Next(5) != 0;
                    aligns.Add(new(rid, cid, s1, s1 + len - 1, fwd ? s2 : s2 + len - 1, fwd ? s2 + len - 1 : s2, rng.Next(3) == 0 ? 96.0 : 100));
                }
            }
            ReferenceMisassemblyReport Go(QuastAmbiguityUsage u) =>
                AnalyzeReferenceAlignments(refs, contigs, aligns, new QuastOptions { CircularReference = false, AmbiguityUsage = u });
            var none = Go(QuastAmbiguityUsage.None);
            var one = Go(QuastAmbiguityUsage.One);
            var all = Go(QuastAmbiguityUsage.All);
            string ctx = $"trial {trial}";
            Assert.That(one.AmbiguousExtraBases, Is.EqualTo(0), ctx);
            Assert.That(none.AmbiguousExtraBases, Is.LessThanOrEqualTo(0), ctx);
            Assert.That(all.AmbiguousExtraBases, Is.GreaterThanOrEqualTo(0), ctx);
            Assert.That((none.AmbiguousContigs, all.AmbiguousContigs), Is.EqualTo((one.AmbiguousContigs, one.AmbiguousContigs)), ctx);
            Assert.That(all.AlignedReferenceBases, Is.GreaterThanOrEqualTo(one.AlignedReferenceBases), ctx);
            Assert.That(none.AlignedAssemblyBases, Is.LessThanOrEqualTo(one.AlignedAssemblyBases), ctx);
            Assert.That(all.AlignedBlockLengths.Sum(l => (long)l), Is.EqualTo(all.AlignedAssemblyBases), ctx);
            if (one.AmbiguousContigs == 0)
                Assert.That((Key(none), Key(all)), Is.EqualTo((Key(one), Key(one))), ctx);
        }
    }
}
