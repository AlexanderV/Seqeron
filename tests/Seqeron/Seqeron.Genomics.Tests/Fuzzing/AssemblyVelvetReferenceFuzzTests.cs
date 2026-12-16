namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for Velvet's <c>-reference</c>, <c>-longPaired</c>, <c>-max_coverage</c> and <c>-conserveLong</c> (ASSEMBLY-DBG-001, R13, F1040-F1069). Random genomes with repeats, references that are
/// exact / diverged / partial / reverse-complemented / palindromic / shorter than k / carry N runs, poly-A stretches, short reads with substitution errors, N and lower-case symbols, optional long
/// reads and long pairs. Contract: never throws an undocumented exception, never hangs, is deterministic, every contig is made of ACGTN (lower case only with a coverage mask, N only over gaps), the
/// strand-canonical form holds, an empty reference list is no reference, and the mask never changes the upper-cased text.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyVelvetReferenceFuzzTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string ReverseComplement(string s) =>
        string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }));

    private static string Mutate(Random rng, string s, double rate) =>
        new(s.Select(c => rng.NextDouble() < rate ? "ACGTNacgt"[rng.Next(9)] : c).ToArray());

    private static string Reference(Random rng, string genome)
    {
        switch (rng.Next(8))
        {
            case 0: return genome;
            case 1: return DnaSequence.GetReverseComplementString(genome);
            case 2: return Mutate(rng, genome, 0.03);
            case 3: return genome.Substring(rng.Next(0, genome.Length / 4), genome.Length / 2);
            case 4:
                string half = genome[..(genome.Length / 2)];
                return half + DnaSequence.GetReverseComplementString(half);
            case 5:
                var chars = genome.ToCharArray();
                int at = rng.Next(0, Math.Max(1, genome.Length - 20));
                for (int i = at; i < Math.Min(genome.Length, at + rng.Next(1, 15)); i++)
                    chars[i] = 'N';
                return new string(chars);
            case 6: return new string('A', rng.Next(5, 30)) + genome[..(genome.Length / 2)] + new string('T', rng.Next(5, 30));
            default: return genome[..Math.Min(genome.Length, rng.Next(3, 14))];
        }
    }

    private sealed record Case(List<string> Reads, List<string> Longs, List<string> References, List<(int, int)> LongPairs);

    private static Case MakeCase(Random rng)
    {
        string genome = Rand(rng, rng.Next(200, 1400));
        if (rng.Next(2) == 0 && genome.Length > 400)
        {
            int len = rng.Next(40, 120), a = rng.Next(0, genome.Length / 2 - len), b = rng.Next(genome.Length / 2, genome.Length - len);
            genome = string.Concat(genome.AsSpan(0, b), genome.AsSpan(a, len), genome.AsSpan(b + len));
        }

        int shortLength = rng.Next(20, 70), longLength = rng.Next(150, 500);
        var reads = new List<string>();
        for (int i = 0, n = rng.Next(0, 200); i < n && genome.Length >= shortLength; i++)
        {
            int p = rng.Next(0, genome.Length - shortLength + 1);
            string r = genome.Substring(p, shortLength);
            if (rng.Next(12) == 0)
                r = new string('A', rng.Next(5, 25)) + r;
            reads.Add(Mutate(rng, rng.Next(2) == 0 ? r : DnaSequence.GetReverseComplementString(r), rng.Next(3) == 0 ? 0.02 : 0));
        }

        var longs = new List<string>();
        var pairs = new List<(int, int)>();
        if (rng.Next(2) == 0)
        {
            for (int i = 0, n = rng.Next(0, 12); i < n && genome.Length >= longLength; i++)
            {
                int p = rng.Next(0, genome.Length - longLength + 1);
                longs.Add(Mutate(rng, genome.Substring(p, longLength), rng.Next(4) == 0 ? 0.005 : 0));
            }

            if (rng.Next(2) == 0)
                for (int i = 0; i + 1 < longs.Count; i += 2)
                    pairs.Add((i, i + 1));
        }

        var refs = new List<string>();
        for (int i = 0, n = rng.Next(0, 4); i < n; i++)
            refs.Add(Reference(rng, genome));
        if (rng.Next(10) == 0)
            refs.Add(string.Empty);
        return new Case(reads, longs, refs, pairs);
    }

    private static void CheckContigs(IEnumerable<string> contigs, bool mask)
    {
        foreach (string c in contigs)
            Assert.That(c, Does.Match(mask ? "^[ACGTNacgt]*$" : "^[ACGTN]*$"));
    }

    private static IReadOnlyList<string> Run(Case c, int k, bool conserve, double? maxCoverage, int mask, bool auto, double? exp, bool withRefs = true)
    {
        var longLibrary = c.LongPairs.Count > 0 ? new PebbleLongReadLibrary(c.LongPairs, null, null) : null;
        return SequenceAssembler.ResolveRepeatsWithLibraries(c.Reads, [], k, exp, cleanGraph: true, autoCoverageCutoff: auto, coverageMask: mask,
            longReads: c.Longs.Count > 0 ? c.Longs : null, references: withRefs && c.References.Count > 0 ? c.References : null,
            longReadLibrary: longLibrary, maxCoverage: maxCoverage, conserveLong: conserve);
    }

    [Test]
    [Repeat(3)]
    public void References_NodeGraph_NeverThrows_IsDeterministic_AndContigsAreWellFormed()
    {
        for (int seed = 0; seed < 25; seed++)
        {
            var rng = new Random(seed * 6271 + TestContext.CurrentContext.CurrentRepeatCount);
            var c = MakeCase(rng);
            int k = new[] { 13, 15, 17, 19, 21, 25, 31 }[rng.Next(7)];
            bool conserve = rng.Next(4) == 0;
            double? maxCov = rng.Next(4) == 0 ? rng.Next(0, 40) : null;
            int mask = rng.Next(3);
            bool auto = rng.Next(2) == 0;
            double? exp = rng.Next(3) == 0 ? rng.Next(2, 30) : null;
            IReadOnlyList<string>? first = null;
            for (int run = 0; run < 2; run++)
            {
                IReadOnlyList<string> got = null!;
                Assert.DoesNotThrow(() => got = Run(c, k, conserve, maxCov, mask, auto, exp), $"seed {seed} k {k}");
                CheckContigs(got, mask > 0);
                foreach (string contig in got)
                {
                    string upper = contig.ToUpperInvariant();
                    Assert.That(string.CompareOrdinal(upper, ReverseComplement(upper)), Is.LessThanOrEqualTo(0), "strand-canonical");
                }
                if (first == null)
                    first = got;
                else
                    Assert.That(got, Is.EqualTo(first), $"deterministic, seed {seed}");
            }
        }
    }

    [Test]
    [Repeat(3)]
    public void CoverageMask_NeverChangesTheUpperCaseText_WithReferences()
    {
        for (int seed = 0; seed < 15; seed++)
        {
            var rng = new Random(seed * 104729 + TestContext.CurrentContext.CurrentRepeatCount);
            var c = MakeCase(rng);
            int k = new[] { 15, 17, 21 }[rng.Next(3)];
            var plain = Run(c, k, false, null, 0, true, null);
            var masked = Run(c, k, false, null, rng.Next(1, 4), true, null);
            Assert.That(masked.Select(x => x.ToUpperInvariant()).OrderBy(x => x, StringComparer.Ordinal),
                Is.EqualTo(plain.Select(x => x.ToUpperInvariant()).OrderBy(x => x, StringComparer.Ordinal)), $"seed {seed}");
        }
    }

    [Test]
    [Repeat(3)]
    public void EmptyReferenceList_IsNoReference()
    {
        for (int seed = 0; seed < 12; seed++)
        {
            var rng = new Random(seed * 31337 + TestContext.CurrentContext.CurrentRepeatCount);
            var c = MakeCase(rng);
            int k = new[] { 15, 21, 25 }[rng.Next(3)];
            var none = Run(c, k, false, null, 0, true, null, withRefs: false);
            var empty = SequenceAssembler.ResolveRepeatsWithLibraries(c.Reads, [], k, null, cleanGraph: true, autoCoverageCutoff: true,
                longReads: c.Longs.Count > 0 ? c.Longs : null, references: [],
                longReadLibrary: c.LongPairs.Count > 0 ? new PebbleLongReadLibrary(c.LongPairs, null, null) : null);
            Assert.That(empty, Is.EqualTo(none), $"seed {seed}");
        }
    }

    [Test]
    public void DegenerateInputs_DoNotThrow()
    {
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLibraries([], [], 15, null, references: ["ACGTACGTACGTACGTACGTAC"]));
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLibraries(["ACGTTGCAAGCTTGCAAGGCTTAG"], [], 15, null, references: [""]));
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLibraries(["ACGTTGCAAGCTTGCAAGGCTTAG"], [], 15, null, references: ["ACG", "NNNNNNNNNNNNNNNNNNNNNNN"]));
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLibraries(["AAAAAAAAAAAAAAAAAAAAAAAAAAAA"], [], 15, null, references: ["AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"], cleanGraph: true));
    }
}
