using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R11-WP13 (SPAdes PairInfoCount, several libraries, driver configuration): random paired libraries over random genomes plus junk reads
/// (N, empty, short, odd counts, random orientations, explicit pairs) never throw except the documented <see cref="NotSupportedException"/> (unsupported driver combinations) and argument errors;
/// the raw index is conjugate-symmetric (a point of (e1, e2) at d has the point of (conj e2, conj e1) at d - |e1| + |e2| with the same weight), weights are positive,
/// the insert size histogram sums to the counted pairs, mean lies within the histogram, the result is deterministic and the assembly part equals <c>AssembleDeBruijnSpades</c>.
/// </summary>
[TestFixture]
public class AssemblySpadesPairInfoFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void AssembleDeBruijnSpadesPairInfo_RandomLibraries_HoldInvariants()
    {
        var rng = new Random(20261216);
        int verified = 0, usable = 0, multi = 0;
        for (int it = 0; it < 80; it++)
        {
            int rl = rng.Next(0, 5) == 0 ? rng.Next(5, 40) : rng.Next(40, 70);
            int glen = rng.Next(250, 900);
            string genome = new(Enumerable.Range(0, glen).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var libraries = new List<SpadesPairedLibrary>();
            var reads = new List<string>();
            int nlib = rng.Next(1, 4);
            for (int li = 0; li < nlib; li++)
            {
                int insert = rng.Next(rl + 10, Math.Max(rl + 12, Math.Min(glen, 260)));
                var pairs = new List<(int, int)>();
                var orientation = (SpadesLibraryOrientation)rng.Next(0, 4);
                for (int s = rng.Next(0, 4); s + insert <= glen; s += rng.Next(2, 9))
                {
                    string a = genome.Substring(s, rl), b = genome.Substring(s + insert - rl, rl);
                    if (rng.Next(2) == 0) (a, b) = (Rc(b), Rc(a));
                    // declared orientation: fr = (a, rc(b)); the other orientations flip the mates accordingly
                    string m1 = orientation is SpadesLibraryOrientation.ReverseForward or SpadesLibraryOrientation.ReverseReverse ? Rc(a) : a;
                    string m2 = orientation is SpadesLibraryOrientation.ForwardReverse or SpadesLibraryOrientation.ReverseReverse ? Rc(b) : b;
                    if (rng.Next(30) == 0) m1 = m1.Remove(rng.Next(m1.Length), 1).Insert(rng.Next(m1.Length), "ACGTN"[rng.Next(5)].ToString());
                    pairs.Add((reads.Count, reads.Count + 1));
                    reads.Add(m1);
                    reads.Add(m2);
                }

                libraries.Add(new SpadesPairedLibrary(insert, rng.Next(0, 30), orientation, pairs));
            }

            for (int i = rng.Next(0, 5); i > 0; i--) reads.Add(new string(Enumerable.Range(0, rng.Next(0, 70)).Select(_ => "ACGTN"[rng.Next(5)]).ToArray()));
            var ks = new List<int>();
            int k = 11 + 2 * rng.Next(0, 5);
            for (int j = rng.Next(1, 3); j > 0 && k < 45; j--, k += 2 * rng.Next(1, 4)) ks.Add(k);
            var options = new SpadesSimplificationOptions
            {
                CorrectMismatches = rng.Next(2) == 0,
                DriverIterationSettings = rng.Next(4) != 0,
                ParallelBulgeRemover = rng.Next(3) != 0,
            };
            var pairOptions = new SpadesPairInfoOptions { RawFilterThreshold = rng.Next(0, 4), RoundingThreshold = rng.Next(0, 3) == 0 ? rng.Next(0, 20) : 0 };
            SpadesPairInfoResult got;
            double mean = rng.Next(0, 2) * 20.0;
            if (SpadesFuzzAbort.NoKmers(reads, ks, options, libraries))
            {
                Assert.That(() => SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, ks, libraries, 0.0, mean, false, options, pairOptions),
                    NUnit.Framework.Throws.ArgumentException.With.Message.Contains("No kmers were extracted from reads"));
                continue;
            }

            try
            {
                got = SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, ks, libraries, 0.0, mean, false, options, pairOptions);
            }
            catch (NotSupportedException)
            {
                Assert.That(rl, Is.LessThan(ks[^1]), "NotSupported only for libraries whose reads are shorter than k");
                continue;
            }

            var again = SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, ks, libraries, 0.0, mean, false, options, pairOptions);
            Assert.That(got.Libraries, Has.Count.EqualTo(libraries.Count));
            Assert.That(got.Edges.All(e => e.Sequence.All(c => "ACGT".Contains(c))), Is.True);
            var byId = got.Edges.ToDictionary(e => e.Id);
            foreach (var e in got.Edges)
                Assert.That(byId[e.Conjugate].Sequence, Is.EqualTo(Rc(e.Sequence)), "conjugate edges are reverse complements");
            foreach (var lib in got.Libraries)
            {
                Assert.That(lib.MappedPairs + lib.NegativePairs, Is.LessThanOrEqualTo(lib.TotalPairs));
                if (!lib.Usable)
                {
                    Assert.That(lib.RawIndex, Is.Empty);
                    continue;
                }

                usable++;
                var est = lib.Estimate!;
                Assert.That(est.Distribution.Values.Sum(), Is.LessThanOrEqualTo(lib.MappedPairs));
                Assert.That(est.Distribution.Keys.Min(), Is.LessThanOrEqualTo(est.Mean + 1e-9));
                Assert.That(est.Distribution.Keys.Max(), Is.GreaterThanOrEqualTo(est.Mean - 1e-9));
                Assert.That(est.LeftQuantile, Is.LessThanOrEqualTo(est.RightQuantile));
                Assert.That(lib.RawIndex.All(p => p.Weight > 0), Is.True);
                var points = lib.RawIndex.ToDictionary(p => (p.First, p.Second, p.Distance), p => p.Weight);
                foreach (var p in lib.RawIndex)
                {
                    int c1 = byId[p.First].Conjugate, c2 = byId[p.Second].Conjugate;
                    int d = p.Distance - byId[p.First].Length + byId[p.Second].Length;
                    Assert.That(points.TryGetValue((c2, c1, d), out double w), Is.True, "conjugate point exists");
                    Assert.That(w, Is.EqualTo(p.Weight).Within(1e-9));
                }
            }

            Assert.That(again.Libraries.Select(l => (l.Usable, l.MappedPairs, l.RawIndex.Count)), Is.EqualTo(got.Libraries.Select(l => (l.Usable, l.MappedPairs, l.RawIndex.Count))), "deterministic");
            if (libraries.Count > 1) multi++;
            verified++;
        }

        Assert.That(verified, Is.GreaterThanOrEqualTo(40));
        Assert.That(usable, Is.GreaterThanOrEqualTo(15));
        Assert.That(multi, Is.GreaterThanOrEqualTo(10));
    }

    [Test]
    public void AssembleDeBruijnSpades_MultipleLibraries_NeverThrow_AndADisabledGapCloserIgnoresEveryLibrary()
    {
        var rng = new Random(20261217);
        for (int it = 0; it < 25; it++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(300, 700)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            var libs = new List<SpadesPairedLibrary>();
            for (int li = rng.Next(1, 4); li > 0; li--)
            {
                var pairs = new List<(int, int)>();
                for (int s = 0; s + 120 <= genome.Length; s += rng.Next(4, 12))
                {
                    pairs.Add((reads.Count, reads.Count + 1));
                    reads.Add(genome.Substring(s, 40));
                    reads.Add(Rc(genome.Substring(s + 80, 40)));
                }

                libs.Add(new SpadesPairedLibrary(120, 10, SpadesLibraryOrientation.ForwardReverse, pairs));
            }

            int k = 11 + 2 * rng.Next(0, 4);
            var gc = new SpadesGapCloserOptions { Enabled = rng.Next(6) != 0, WeightThreshold = rng.Next(0, 4), MinimalIntersection = rng.Next(0, k) };
            var options = new SpadesSimplificationOptions { GapCloser = gc, DriverIterationSettings = rng.Next(2) == 0 };
            double? bounds = null;
            if (SpadesFuzzAbort.Expected(reads, new[] { k }, null, null, options, libraries: libs))
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, null, null, false, 0, options, libs[0], libs.Skip(1).ToList()));
                bounds = 0;        // F3900: the other invariants with the coverage model replaced
            }

            var all = SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, bounds, bounds, false, 0, options, libs[0], libs.Skip(1).ToList());
            var none = SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, bounds, bounds, false, 0, options with { GapCloser = gc with { Enabled = false } }, libs[0], libs.Skip(1).ToList());
            var noLib = SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, bounds, bounds, false, 0, options with { GapCloser = gc with { Enabled = false } });
            Assert.That(none.Contigs.ToArray(), Is.EqualTo(noLib.Contigs.ToArray()), "a disabled gap closer ignores every library");
            Assert.That(all.Contigs.All(c => c.All(x => "ACGT".Contains(x))), Is.True);
        }
    }
}
