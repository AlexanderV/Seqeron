// ASSEMBLY-STRINGGRAPH-001 — fuzz: random (also repetitive, noisy, both-strand, gapped) read sets never throw, are deterministic,
// and every unitig of an error-free read set occurs in the genome (either strand).
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Fuzzing;

[TestFixture]
public class AssemblyStringGraphFuzzTests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    [Test]
    public void AssembleStringGraph_RandomReadSets_NeverThrow_Deterministic_WellFormed()
    {
        var rng = new Random(20_261_203);
        for (int t = 0; t < 400; t++)
        {
            string alphabet = rng.Next(3) == 0 ? "AC" : "ACGT";
            string g = new(Enumerable.Range(0, rng.Next(20, 150)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            var reads = new List<string>();
            int count = rng.Next(0, 30);
            for (int i = 0; i < count; i++)
            {
                int len = rng.Next(1, Math.Min(g.Length, 45) + 1);
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                if (rng.Next(5) == 0) { var a = r.ToCharArray(); a[rng.Next(a.Length)] = 'N'; r = new string(a); }
                if (rng.Next(2) == 0) r = Rc(r);
                reads.Add(r);
            }

            var p = new AssemblyParameters(rng.Next(1, 15), new[] { 1.0, 0.9, 0.0 }[rng.Next(3)], 31, rng.Next(0, 3));
            bool rc = rng.Next(2) == 0, gapped = rng.Next(6) == 0;
            var opt = new StringGraphOptions { Fuzz = rng.Next(0, 12), MinTipLength = rng.Next(0, 80), MaxBubbleDivergence = rng.NextDouble() * 0.3 };
            var r1 = AssembleStringGraph(reads, p, rc, gapped, null, opt);
            var r2 = AssembleStringGraph(reads, p, rc, gapped, null, opt);
            Assert.Multiple(() =>
            {
                Assert.That(r1.Contigs, Is.EqualTo(r2.Contigs));
                Assert.That(r1.TotalReads, Is.EqualTo(reads.Count));
                Assert.That(r1.AssembledReads, Is.InRange(0, reads.Count));
                Assert.That(r1.Contigs.Sum(c => (long)c.Length), Is.EqualTo(r1.TotalLength));
            });
        }
    }

    [Test]
    public void AssembleStringGraph_ErrorFreeReads_EveryUnitigOccursInTheGenome()
    {
        var rng = new Random(77);
        for (int t = 0; t < 200; t++)
        {
            string g = new(Enumerable.Range(0, rng.Next(60, 220)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int i = 0; i < rng.Next(5, 40); i++)
            {
                int len = rng.Next(20, 41);
                if (len > g.Length) len = g.Length;
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                reads.Add(rng.Next(2) == 0 ? Rc(r) : r);
            }

            var res = AssembleStringGraph(reads, new AssemblyParameters(12, 1.0, 31, 1));
            foreach (string c in res.Contigs)
                Assert.That(g.Contains(c) || Rc(g).Contains(c), Is.True, $"trial {t}: {c}");
        }
    }
}
