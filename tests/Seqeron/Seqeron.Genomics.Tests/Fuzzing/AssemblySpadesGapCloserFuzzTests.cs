using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R9-WP3 (SPAdes GapCloser): random paired libraries over coverage-hole genomes plus junk (N, empty and short reads, odd read counts,
/// random orientations, explicit pairs, random <c>gap_closer</c> parameters) never throw except the documented argument errors,
/// contigs are ACGT-only, canonical, sorted, the result is deterministic and a disabled gap closer equals the run without a library.
/// </summary>
[TestFixture]
public class AssemblySpadesGapCloserFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void AssembleDeBruijnSpades_RandomPairedLibraries_HoldInvariants()
    {
        var rng = new Random(20261215);
        int verified = 0, closedSomewhere = 0;
        for (int it = 0; it < 120; it++)
        {
            int rl = rng.Next(0, 4) == 0 ? rng.Next(5, 40) : rng.Next(36, 52);
            int segLen = rng.Next(80, 180);
            int overlap = rng.Next(3, 15);
            string genome = new(Enumerable.Range(0, 2 * segLen - overlap).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var segments = new[] { (0, segLen), (segLen - overlap, genome.Length) };
            var reads = new List<string>();
            void AddPair(int s, int t)
            {
                if (t - s < rl || s < 0 || t > genome.Length) return;
                string m1 = genome.Substring(s, rl), m2 = Rc(genome.Substring(t - rl, rl));
                if (rng.Next(2) == 0) (m1, m2) = (m2, m1);
                if (rng.Next(25) == 0) m1 = m1.Remove(rng.Next(m1.Length), 1).Insert(rng.Next(m1.Length), "ACGTN"[rng.Next(5)].ToString());
                reads.Add(m1);
                reads.Add(m2);
            }

            foreach (var (a, b) in segments)
                for (int s = a; s + 90 <= b; s += rng.Next(2, 9)) AddPair(s, s + 90);
            for (int i = rng.Next(0, 6); i > 0; i--)
                AddPair(rng.Next(Math.Max(0, segLen - rl - 20), Math.Max(1, segLen - rl)), segLen - overlap + rl + rng.Next(0, 20));
            for (int i = rng.Next(0, 6); i > 0; i--) reads.Add(new string(Enumerable.Range(0, rng.Next(0, 70)).Select(_ => "ACGTN"[rng.Next(5)]).ToArray()));
            if (rng.Next(3) == 0) reads.Add("");
            if (rng.Next(4) == 0 && reads.Count > 2) reads.RemoveAt(rng.Next(reads.Count));       // an odd number of reads: the last one has no mate

            var ks = new List<int>();
            int k = 11 + 2 * rng.Next(0, 4);
            for (int j = rng.Next(1, 3); j > 0 && k < 40; j--, k += 2 * rng.Next(1, 4)) ks.Add(k);
            var gc = new SpadesGapCloserOptions
            {
                Enabled = rng.Next(8) != 0,
                MinimalIntersection = rng.Next(12) == 0 ? ks[0] : rng.Next(0, ks[0]),
                WeightThreshold = rng.Next(0, 5) * 1.0,
                MaxDistToTip = rng.Next(0, 4) == 0 ? rng.Next(0, 30) : 5000,
                AvoidRcConnections = rng.Next(4) != 0,
                BeforeRawSimplify = rng.Next(2) == 0,
                BeforeSimplify = false,
                AfterSimplify = rng.Next(3) != 0,
            };
            if (!gc.BeforeRawSimplify && rng.Next(2) == 0) gc = gc with { BeforeSimplify = true };
            var options = new SpadesSimplificationOptions
            {
                GapCloser = gc,
                CorrectMismatches = rng.Next(3) == 0,
                ParallelBulgeRemover = rng.Next(3) != 0,
                EarlyTipClipper = false,
            };
            var orientation = (SpadesLibraryOrientation)rng.Next(0, 4);
            IReadOnlyList<(int, int)>? pairs = null;
            if (rng.Next(4) == 0 && reads.Count > 1)
                pairs = Enumerable.Range(0, rng.Next(0, reads.Count)).Select(_ => (rng.Next(reads.Count), rng.Next(reads.Count))).ToList();
            if (pairs == null && reads.Count % 2 != 0)        // consecutive mates of an odd number of reads are rejected (spades.py): list them, the last read is unpaired
                pairs = Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList();
            var library = new SpadesPairedLibrary(50 + rng.Next(0, 200), rng.Next(0, 30), orientation, pairs);
            double? bound = rng.Next(0, 3) == 0 ? null : rng.Next(0, 3) * 1.0;
            double? mean = rng.Next(0, 3) == 0 ? null : rng.Next(0, 2) * 20.0;
            bool careful = rng.Next(6) == 0;

            SequenceAssembler.AssemblyResult got = default;
            if (SpadesFuzzAbort.NoKmers(reads, ks, options, new[] { library }))
            {
                Assert.That(() => SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, 0, options, library),
                    NUnit.Framework.Throws.ArgumentException.With.Message.Contains("No kmers were extracted from reads"), $"iteration {it}");
                continue;
            }

            if (SpadesFuzzAbort.Expected(reads, ks, bound, mean, options, libraries: new[] { library }))
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, 0, options, library));
                (bound, mean) = (bound ?? 0, mean ?? 0);        // F3900: the other invariants with the coverage model replaced
            }

            // F5801: a minimal intersection not below k closes no gap (the VERIFY of the reference is compiled out), it does not throw
            try
            {
                got = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, 0, options, library);
            }
            catch (ArgumentException e) when (e.Message.Contains("No kmers were extracted") && SpadesFuzzAbort.NoReadKmerAtSomeK(reads, ks, options, new[] { library }))
            {
                continue;        // P38: a later k without a read (k + 1)-mer and no contig long enough
            }

            verified++;
            var again = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, 0, options, library);
            Assert.That(again.Contigs, Is.EqualTo(got.Contigs), $"iteration {it}");
            Assert.That(got.TotalReads, Is.EqualTo(reads.Count));
            Assert.That(got.Contigs.All(c => c.All(ch => "ACGT".Contains(ch))), $"iteration {it}");
            Assert.That(got.Contigs.All(c => string.CompareOrdinal(c, Rc(c)) <= 0), $"iteration {it}");
            Assert.That(got.Contigs, Is.Ordered.Using<string>(StringComparer.Ordinal));
            Assert.That(got.TotalLength, Is.EqualTo(got.Contigs.Sum(c => (long)c.Length)));
            Assert.That(got.N50, Is.LessThanOrEqualTo(got.LongestContig));
            var disabled = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, 0, options with { GapCloser = gc with { Enabled = false } }, library);
            var plain = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, 0, options, null);
            Assert.That(disabled.Contigs, Is.EqualTo(plain.Contigs), $"iteration {it}: gap_closer_enable false = no paired library");
            if (!got.Contigs.SequenceEqual(plain.Contigs)) closedSomewhere++;
        }

        Assert.That(verified, Is.GreaterThanOrEqualTo(90));
        Assert.That(closedSomewhere, Is.GreaterThanOrEqualTo(5), "the generator reaches the gap closer");
    }

    [Test]
    public void AssembleDeBruijnSpades_RandomExplicitPairsOutOfRange_AreRejected()
    {
        var rng = new Random(77);
        for (int it = 0; it < 40; it++)
        {
            var reads = Enumerable.Range(0, rng.Next(0, 12)).Select(_ => new string(Enumerable.Range(0, 30).Select(_ => "ACGT"[rng.Next(4)]).ToArray())).ToList();
            var pairs = Enumerable.Range(0, rng.Next(1, 4)).Select(_ => (rng.Next(-2, reads.Count + 2), rng.Next(-2, reads.Count + 2))).ToList();
            var lib = new SpadesPairedLibrary(100, 5, SpadesLibraryOrientation.ForwardReverse, pairs);
            bool bad = pairs.Any(p => p.Item1 < 0 || p.Item2 < 0 || p.Item1 >= reads.Count || p.Item2 >= reads.Count);
            if (bad)
                Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { 13 }, 0.0, 0.0, false, 0, null, lib));
            else
                Assert.DoesNotThrow(() => SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { 13 }, 0.0, 0.0, false, 0, null, lib));
        }
    }
}
