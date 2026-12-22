namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R1-WP31: random reads/pairs never throw and reads; results are deterministic, bounded by the total read bases and the minimum-length filter only removes contigs.</summary>
[TestFixture]
public class AssemblyPebbleFuzzTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGTN"[rng.Next(5)]).ToArray());

    [Test]
    public void ResolveRepeats_RandomInputs_AreDeterministicAndBounded()
    {
        var rng = new Random(20261205);
        for (int it = 0; it < 40; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(2, 30)).Select(_ => Rand(rng, rng.Next(0, 60))).ToList();
            var pairs = Enumerable.Range(0, rng.Next(0, 8)).Select(_ => (rng.Next(reads.Count), (rng.Next(reads.Count - 1) + 1))).Select(p => (p.Item1, (p.Item1 + p.Item2) % reads.Count)).ToList();
            int k = rng.Next(3, 12) | 1;
            IReadOnlyList<string> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, 150, 20, 5, minContigLength: rng.Next(0, 20)));
            int min = 0;
            var all = SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, 150, 20, 5, minContigLength: min);
            Assert.That(all, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, 150, 20, 5, minContigLength: min)));
            Assert.That(got.All(c => all.Contains(c)), Is.True);
            int total = reads.Sum(r => r.Length);
            foreach (string c in got)
                Assert.That(c.Count(ch => ch != 'N'), Is.LessThanOrEqualTo(total));
        }
    }

    [Test]
    public void ResolveRepeatsWithLibraries_RandomLibrariesAndOptions_AreDeterministicAndBounded()
    {
        var rng = new Random(20261206);
        for (int it = 0; it < 40; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(2, 30)).Select(_ => Rand(rng, rng.Next(0, 60))).ToList();
            var libs = new List<PebbleLibrary>();
            for (int l = 0; l < rng.Next(0, 3); l++)
            {
                var pairs = Enumerable.Range(0, rng.Next(0, 8)).Select(_ => rng.Next(reads.Count)).Select(a => (a, (a + 1 + rng.Next(reads.Count - 1)) % reads.Count)).ToList();
                libs.Add(new PebbleLibrary(pairs, rng.Next(50, 600), rng.Next(5, 60), rng.Next(2) == 0, rng.Next(2) == 0 ? ReadPairOrientation.SameStrand : ReadPairOrientation.ForwardReverse));
            }

            int k = rng.Next(3, 12) | 1;
            bool single = rng.Next(2) == 0, jumps = rng.Next(2) == 0, clean = rng.Next(3) == 0;
            double cutoff = rng.Next(3);
            IReadOnlyList<string> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, k, 5, 5, 0.1, 0, single, jumps, clean, cutoff));
            Assert.That(got, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, k, 5, 5, 0.1, 0, single, jumps, clean, cutoff)));
            int total = reads.Sum(r => r.Length);
            foreach (string c in got)
                Assert.That(c.Count(ch => ch != 'N'), Is.LessThanOrEqualTo(total));
        }
    }

    [Test]
    public void ResolveRepeatsWithLibraries_EstimatedInsertAndAutoCoverage_NeverThrow_AndAreDeterministic()
    {
        // R4-WP13: libraries without an insert length (estimated each round), -exp_cov auto, correctGraphLocally on and off
        var rng = new Random(20261207);
        for (int it = 0; it < 40; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(2, 30)).Select(_ => Rand(rng, rng.Next(0, 80))).ToList();
            var libs = new List<PebbleLibrary>();
            for (int l = 0; l < rng.Next(0, 3); l++)
            {
                var pairs = Enumerable.Range(0, rng.Next(0, 8)).Select(_ => rng.Next(reads.Count)).Select(a => (a, (a + 1 + rng.Next(reads.Count - 1)) % reads.Count)).ToList();
                libs.Add(new PebbleLibrary(pairs, rng.Next(2) == 0 ? null : rng.Next(50, 600), rng.Next(2) == 0 ? null : rng.Next(5, 60), rng.Next(2) == 0));
            }

            int k = rng.Next(3, 12) | 1;
            double? cov = rng.Next(2) == 0 ? null : 5;
            bool local = rng.Next(2) == 0;
            IReadOnlyList<string> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, k, cov, localCorrection: local));
            Assert.That(got, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, k, cov, localCorrection: local)));
            int total = reads.Sum(r => r.Length);
            foreach (string c in got)
                Assert.That(c.Count(ch => ch != 'N'), Is.LessThanOrEqualTo(total));
        }
    }

    [Test]
    public void ResolveRepeatsWithLibraries_VelvetNodeGraph_RandomLibrariesAndOptions_NeverThrow_AreDeterministic_AndWellFormed()
    {
        // R9-WP1 (F760-F769): the node-graph Pebble on random reads (N, empty and short reads, repeated read ids across pairs), cleaning, cut-offs, estimated libraries
        var rng = new Random(20261301);
        for (int it = 0; it < 60; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(2, 40)).Select(_ => Rand(rng, rng.Next(0, 90))).ToList();
            var libs = new List<PebbleLibrary>();
            for (int l = 0; l < rng.Next(0, 3); l++)
            {
                var pairs = Enumerable.Range(0, rng.Next(0, 10)).Select(_ => rng.Next(reads.Count)).Select(a => (a, (a + 1 + rng.Next(reads.Count - 1)) % reads.Count)).ToList();
                libs.Add(new PebbleLibrary(pairs, rng.Next(3) == 0 ? null : rng.Next(50, 600), rng.Next(3) == 0 ? null : rng.Next(5, 60), rng.Next(2) == 0,
                    rng.Next(2) == 0 ? ReadPairOrientation.SameStrand : ReadPairOrientation.ForwardReverse));
            }

            int k = rng.Next(3, 12) | 1;
            double? cov = rng.Next(3) == 0 ? null : rng.Next(1, 8);
            bool clean = rng.Next(3) == 0, local = rng.Next(2) == 0, auto = rng.Next(4) == 0;
            double cutoff = rng.Next(3);
            int minLength = rng.Next(0, 3) == 0 ? rng.Next(0, 40) : 0;
            IReadOnlyList<string> got = null!;
            Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, k, cov, 5, 0.1, minLength, true, rng.Next(2) == 0, clean, cutoff, local,
                velvetGraph: true, autoCoverageCutoff: auto), $"iteration {it}");
            foreach (string c in got)
            {
                Assert.That(c.All(ch => ch is 'A' or 'C' or 'G' or 'T' or 'N'), Is.True);
                Assert.That(c.Length, Is.GreaterThanOrEqualTo(Math.Min(minLength, 2 * k - 1)));
            }

            Assert.That(got, Is.Ordered.Descending.By(nameof(string.Length)));
        }
    }

    [Test]
    public void ResolveRepeatsWithLibraries_VelvetNodeGraph_IsDeterministic_AndEvenKIsDecrementedByVelveth()
    {
        var rng = new Random(20261302);
        var reads = Enumerable.Range(0, 24).Select(_ => Rand(rng, 40).Replace('N', 'C')).ToList();
        var libs = new List<PebbleLibrary> { new(new[] { (0, 1), (2, 3), (4, 5) }, 150, 15) };
        var first = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 7, 3, velvetGraph: true);
        Assert.That(SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 7, 3, velvetGraph: true), Is.EqualTo(first));
        Assert.That(SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 8, 3), Is.EqualTo(first), "velveth uses k - 1 for an even k (run.c; default since R21a)");
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 8, 3, velvethHashLength: false, velvetGraph: true));
    }
}
