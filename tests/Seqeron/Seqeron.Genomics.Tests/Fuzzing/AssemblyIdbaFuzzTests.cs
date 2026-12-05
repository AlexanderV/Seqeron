using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R4-WP9a (IDBA-UD hash-graph edges, HashAligner + CorrectReads): random reads/contigs/option
/// values never throw (except documented argument errors); the corrector preserves read and contig lengths and the alphabet,
/// its counters equal the number of changed bases, the result is deterministic; the multi-k assembly with every option
/// combination is deterministic, ACGT-only, respects the minimum length and its contigs of a single size equal the first iteration.
/// </summary>
[TestFixture]
public class AssemblyIdbaFuzzTests
{
    private static string Rand(Random rng, int n, string alphabet = "ACGT") => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static int Diff(string a, string b) => a.Zip(b).Count(p => p.First != p.Second);

    [Test]
    public void CorrectReadsIdba_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261206);
        for (int it = 0; it < 150; it++)
        {
            var contigs = Enumerable.Range(0, rng.Next(0, 4)).Select(_ => Rand(rng, rng.Next(0, 300), "ACGTN")).ToList();
            string basis = contigs.Count > 0 ? contigs[0].Replace('N', 'A') : Rand(rng, 100);
            var reads = Enumerable.Range(0, rng.Next(0, 80)).Select(_ =>
            {
                if (rng.Next(4) == 0 || basis.Length < 30)
                    return Rand(rng, rng.Next(0, 70), "ACGTNx");
                int len = rng.Next(20, Math.Min(70, basis.Length) + 1);
                string r = basis.Substring(rng.Next(0, basis.Length - len + 1), len);
                if (rng.Next(3) == 0)
                    r = r.Remove(rng.Next(r.Length), 1).Insert(rng.Next(r.Length), "ACGT"[rng.Next(4)].ToString());
                return rng.Next(2) == 0 ? new string(r.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray()) : r;
            }).ToList();
            var opts = new IdbaCorrectionOptions(0.5 + rng.NextDouble() / 2, rng.Next(0, 6), rng.Next(1, 31), rng.Next(1, 6));
            int minContig = rng.Next(0, 150);
            IdbaCorrectionResult got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.CorrectReadsIdba(reads, contigs, minContig, opts));
            Assert.That(got.Reads, Has.Count.EqualTo(reads.Count));
            Assert.That(got.Contigs, Has.Count.EqualTo(contigs.Count));
            for (int i = 0; i < reads.Count; i++)
            {
                Assert.That(got.Reads[i].Length, Is.EqualTo(reads[i].Length));
                Assert.That(got.Reads[i].All(c => "ACGT".Contains(c)));
            }

            for (int i = 0; i < contigs.Count; i++)
                Assert.That(got.Contigs[i].Length, Is.EqualTo(contigs[i].Length));

            // every changed read base is counted once (reads are compared on the folded input)
            int changed = 0;
            for (int i = 0; i < reads.Count; i++)
            {
                string folded = new(reads[i].Select(c => "ACGT".Contains(c) ? c : 'A').ToArray());
                changed += Diff(folded, got.Reads[i]);
            }

            Assert.That(changed, Is.EqualTo(got.CorrectedBases));
            Assert.That(got.CorrectedReads, Is.LessThanOrEqualTo(got.AlignedReads));
            Assert.That(got.AlignedReads, Is.LessThanOrEqualTo(reads.Count));
            var again = SequenceAssembler.CorrectReadsIdba(reads, contigs, minContig, opts);
            Assert.That(again.Reads, Is.EqualTo(got.Reads));
            Assert.That(again.Contigs, Is.EqualTo(got.Contigs));
        }
    }

    [Test]
    public void MultiK_IdbaOptionCombinations_HoldInvariants()
    {
        var rng = new Random(20261207);
        for (int it = 0; it < 150; it++)
        {
            string g = Rand(rng, rng.Next(80, 260));
            var reads = Enumerable.Range(0, rng.Next(0, 60)).Select(_ =>
            {
                int len = rng.Next(0, 60);
                len = Math.Min(len, g.Length);
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                if (rng.Next(8) == 0) r = r.Replace('A', 'N');
                return r;
            }).ToList();
            var ks = new List<int> { rng.Next(2, 14) };
            for (int i = rng.Next(0, 3); i > 0; i--) ks.Add(ks[^1] + rng.Next(1, 8));
            int minLen = rng.Next(0, 60), support = rng.Next(1, 3), minCount = rng.Next(1, 4);
            bool dbl = rng.Next(4) != 0, edges = rng.Next(2) == 0, correct = rng.Next(2) == 0, firstHash = rng.Next(2) == 0;
            var opts = rng.Next(2) == 0 ? null : new IdbaCorrectionOptions(0.8, rng.Next(0, 4), rng.Next(2, 25));
            SequenceAssembler.AssemblyResult got = default;
            Assert.DoesNotThrow(() => got = SequenceAssembler.AssembleDeBruijnMultiK(
                reads, ks, minLen, support, dbl, true, true, 0, edges, correct, opts, firstHash, minCount));
            Assert.That(got.Contigs.All(c => c.Length >= minLen));
            Assert.That(got.Contigs.All(c => c.All(ch => "ACGT".Contains(ch))));
            Assert.That(got.AssembledReads, Is.InRange(0, reads.Count));
            Assert.That(SequenceAssembler.AssembleDeBruijnMultiK(
                reads, ks, minLen, support, dbl, true, true, 0, edges, correct, opts, firstHash, minCount).Contigs, Is.EqualTo(got.Contigs));
            if (ks.Count == 1 && !firstHash)
            {
                var plain = SequenceAssembler.AssembleDeBruijn(reads, new SequenceAssembler.AssemblyParameters(KmerSize: ks[0], MinContigLength: minLen), dbl, arcsFromReadAdjacencyOnly: false);
                Assert.That(got.Contigs, Is.EqualTo(plain.Contigs));
            }
        }
    }
}
