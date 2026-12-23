namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-SCAFFOLD-001 / ASSEMBLY-DBG-001 R1-WP27b: random contigs, pairs, k series and options never throw
/// (except documented argument errors); read-pair links reference valid contigs with weight ≥ k; multi-k results are
/// deterministic and their contigs respect the minimum length; the result for k series of length 1 equals AssembleDeBruijn.
/// </summary>
[TestFixture]
public class AssemblyReadPairsMultiKFuzzTests
{
    private static string Rand(Random rng, int n, string alphabet = "ACGT") => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    [Test]
    public void ReadPairLinks_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261204);
        for (int it = 0; it < 120; it++)
        {
            var contigs = Enumerable.Range(0, rng.Next(1, 4)).Select(_ => Rand(rng, rng.Next(30, 160), "ACGTN")).ToList();
            var pairs = Enumerable.Range(0, rng.Next(0, 25))
                .Select(_ => (Rand(rng, rng.Next(0, 30), "ACGTNx"), Rand(rng, rng.Next(0, 30)))).ToList();
            int k = rng.Next(1, 4);
            bool unique = rng.Next(2) == 0;
            // F2260: the default is the SSPACE mapping (always -m 1); uniqueOnly = false exists in the generic placement mode only.
            var placement = unique && rng.Next(2) == 0 ? null : SequenceAssembler.ReadPlacementOptions.EndToEnd;
            IReadOnlyList<SequenceAssembler.ScaffoldLink> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.BuildScaffoldLinksFromPairs(
                contigs, pairs, 100, 10, k, orientation: (SequenceAssembler.LibraryOrientation)rng.Next(4), uniqueOnly: unique, placement: placement));
            foreach (var l in got)
            {
                Assert.That(l.Contig1, Is.InRange(0, contigs.Count - 1));
                Assert.That(l.Contig2, Is.InRange(0, contigs.Count - 1));
                Assert.That(l.Contig1, Is.Not.EqualTo(l.Contig2));
                Assert.That(l.Weight, Is.GreaterThanOrEqualTo(k));
            }

            var again = SequenceAssembler.BuildScaffoldLinksFromPairs(
                contigs, pairs, 100, 10, k, orientation: SequenceAssembler.LibraryOrientation.FR, uniqueOnly: unique, placement: placement);
            Assert.That(again, Is.EqualTo(SequenceAssembler.BuildScaffoldLinksFromPairs(
                contigs, pairs, 100, 10, k, orientation: SequenceAssembler.LibraryOrientation.FR, uniqueOnly: unique, placement: placement)));
        }
    }

    [Test]
    public void MultiK_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261205);
        for (int it = 0; it < 150; it++)
        {
            string g = Rand(rng, rng.Next(40, 160));
            var reads = Enumerable.Range(0, rng.Next(0, 30)).Select(_ =>
            {
                int len = rng.Next(0, 45);
                string r = g.Substring(rng.Next(0, g.Length - Math.Min(len, g.Length) + 1), Math.Min(len, g.Length));
                return rng.Next(10) == 0 ? r.Replace('A', 'N') : r;
            }).ToList();
            var ks = new List<int> { rng.Next(2, 10) };
            for (int i = rng.Next(0, 3); i > 0; i--) ks.Add(ks[^1] + rng.Next(1, 6));
            int minLen = rng.Next(0, 30), support = rng.Next(1, 3);
            bool dbl = rng.Next(2) == 0;
            SequenceAssembler.AssemblyResult got = default;
            Assert.DoesNotThrow(() => got = SequenceAssembler.AssembleDeBruijnMultiK(reads, ks, minLen, support, dbl));
            Assert.That(got.Contigs.All(c => c.Length >= minLen));
            Assert.That(got.Contigs.All(c => c.All(ch => "ACGT".Contains(ch))));
            Assert.That(got.AssembledReads, Is.InRange(0, reads.Count));
            Assert.That(SequenceAssembler.AssembleDeBruijnMultiK(reads, ks, minLen, support, dbl).Contigs, Is.EqualTo(got.Contigs));
            if (ks.Count == 1)
            {
                var plain = SequenceAssembler.AssembleDeBruijn(reads, new SequenceAssembler.AssemblyParameters(KmerSize: ks[0], MinContigLength: minLen), dbl, arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
                Assert.That(got.Contigs, Is.EqualTo(plain.Contigs));
                Assert.That((got.TotalReads, got.AssembledReads, got.TotalLength), Is.EqualTo((plain.TotalReads, plain.AssembledReads, plain.TotalLength)));
            }
        }
    }
}
