namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the Velvet remainder (ASSEMBLY-DBG-001, R10-WP16..17, F950-F959): long reads on Velvet's node graph (passage markers, Rock Band, Pebble hooks),
/// <c>-coverage_mask</c> and the <c>velveth</c> hash length. Random genomes with repeats, short / long / paired reads with substitution errors, N and lower-case symbols,
/// degenerate shapes (a read shorter than k, an empty long-read set, a long read equal to a short one). Contract: never throws an undocumented exception, never hangs,
/// is deterministic, every contig is made of ACGTN (lower case only with a mask, N only over gaps), the strand-canonical form holds, and the mask never changes the
/// upper-cased text.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyVelvetRemainderFuzzTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Mutate(Random rng, string s, double rate) =>
        new(s.Select(c => rng.NextDouble() < rate ? "ACGTNacgt"[rng.Next(9)] : c).ToArray());

    private static (List<string> Shorts, List<string> Longs) Case(Random rng)
    {
        string genome = Rand(rng, rng.Next(200, 1500));
        if (rng.Next(2) == 0 && genome.Length > 400)
        {
            int len = rng.Next(40, 120), a = rng.Next(0, genome.Length / 2 - len), b = rng.Next(genome.Length / 2, genome.Length - len);
            genome = string.Concat(genome.AsSpan(0, b), genome.AsSpan(a, len), genome.AsSpan(b + len));
        }

        int shortLength = rng.Next(10, 80), longLength = rng.Next(100, 600);
        var shorts = new List<string>();
        for (int i = 0, n = rng.Next(0, 160); i < n && genome.Length >= shortLength; i++)
        {
            int p = rng.Next(0, genome.Length - shortLength + 1);
            string r = genome.Substring(p, shortLength);
            shorts.Add(Mutate(rng, rng.Next(2) == 0 ? r : DnaSequence.GetReverseComplementString(r), rng.Next(3) == 0 ? 0.02 : 0));
        }

        var longs = new List<string>();
        for (int i = 0, n = rng.Next(0, 12); i < n && genome.Length >= longLength; i++)
        {
            int p = rng.Next(0, genome.Length - longLength + 1);
            longs.Add(Mutate(rng, genome.Substring(p, longLength), rng.Next(4) == 0 ? 0.005 : 0));
        }

        if (rng.Next(8) == 0)
            shorts.Add(string.Empty);
        if (rng.Next(8) == 0 && longs.Count > 0)
            shorts.Add(longs[0]);
        return (shorts, longs);
    }

    private static void CheckContigs(IEnumerable<string> contigs, bool mask)
    {
        foreach (string c in contigs)
            Assert.That(c, Does.Match(mask ? "^[ACGTNacgt]*$" : "^[ACGTN]*$"));
    }

    [Test]
    [Repeat(3)]
    public void LongReads_NodeGraph_NeverThrows_IsDeterministic_AndContigsAreWellFormed()
    {
        for (int seed = 0; seed < 25; seed++)
        {
            var rng = new Random(seed * 7919 + TestContext.CurrentContext.CurrentRepeatCount);
            var (shorts, longs) = Case(rng);
            int k = new[] { 15, 17, 19, 21, 25, 31 }[rng.Next(6)];
            int mult = rng.Next(1, 4);
            double? exp = rng.Next(3) == 0 ? rng.Next(2, 30) : null;
            double lcut = rng.Next(3) == 0 ? rng.Next(0, 3) : -1;
            bool auto = rng.Next(2) == 0;
            IReadOnlyList<string>? first = null;
            for (int run = 0; run < 2; run++)
            {
                IReadOnlyList<string> got = null!;
                Assert.DoesNotThrow(() => got = SequenceAssembler.ResolveRepeatsWithLongReads(shorts, longs, k, exp, mult, 0, lcut, 0, true, true, auto), $"seed {seed}");
                CheckContigs(got, false);
                if (first == null)
                    first = got;
                else
                    Assert.That(got, Is.EqualTo(first), $"deterministic, seed {seed}");
            }
        }
    }

    [Test]
    [Repeat(3)]
    public void LongReadsWithPairsAndMask_NeverThrow_AndMaskOnlyChangesCase()
    {
        for (int seed = 0; seed < 20; seed++)
        {
            var rng = new Random(seed * 104729 + 17 + TestContext.CurrentContext.CurrentRepeatCount);
            var (shorts, longs) = Case(rng);
            if (shorts.Count % 2 == 1)
                shorts.RemoveAt(shorts.Count - 1);
            var libs = shorts.Count >= 4 && rng.Next(3) > 0
                ? new List<PebbleLibrary> { new(Enumerable.Range(0, shorts.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), rng.Next(150, 500), null) }
                : new List<PebbleLibrary>();
            int k = new[] { 15, 19, 21, 25 }[rng.Next(4)];
            int mask = rng.Next(1, 4);
            IReadOnlyList<string> upper = null!, lower = null!;
            Assert.DoesNotThrow(() => upper = SequenceAssembler.ResolveRepeatsWithLibraries(shorts, libs, k, null, cleanGraph: true, autoCoverageCutoff: true, longReads: longs), $"seed {seed}");
            Assert.DoesNotThrow(() => lower = SequenceAssembler.ResolveRepeatsWithLibraries(shorts, libs, k, null, cleanGraph: true, autoCoverageCutoff: true, coverageMask: mask, longReads: longs), $"seed {seed}");
            CheckContigs(upper, false);
            CheckContigs(lower, true);
            Assert.That(lower.Select(c => c.ToUpperInvariant()).OrderBy(c => c, StringComparer.Ordinal), Is.EqualTo(upper.OrderBy(c => c, StringComparer.Ordinal)), $"the mask only changes the case, seed {seed}");
        }
    }

    [Test]
    public void VelvethHashLength_IsIdempotent_OddAndInRange()
    {
        for (int k = 1; k < 200; k++)
        {
            int h = SequenceAssembler.VelvethHashLength(k);
            Assert.That(h % 2, Is.EqualTo(1));
            Assert.That(h, Is.LessThanOrEqualTo(SequenceAssembler.VelvetMaxKmerLength));
            Assert.That(h, Is.LessThanOrEqualTo(k));
            Assert.That(SequenceAssembler.VelvethHashLength(h), Is.EqualTo(h));
        }
    }

    [Test]
    public void EvenK_WithHashLength_EqualsTheNextLowerOddK_AndNeverThrows()
    {
        var rng = new Random(2026);
        for (int i = 0; i < 20; i++)
        {
            var (shorts, _) = Case(rng);
            int k = 2 * rng.Next(5, 15);
            var even = SequenceAssembler.AssembleDeBruijn(shorts, new SequenceAssembler.AssemblyParameters(KmerSize: k), true, velvethHashLength: true);
            var odd = SequenceAssembler.AssembleDeBruijn(shorts, new SequenceAssembler.AssemblyParameters(KmerSize: k - 1), true);
            Assert.That(even.Contigs, Is.EqualTo(odd.Contigs), $"k={k}");
        }
    }
}
