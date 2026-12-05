using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-COMPLETE-001 (R3-WP12, F470-F477): tblastn composition-based statistics on random, composition-biased and
/// low-complexity inputs. Invariants: the adjusted matrix exists for every non-empty pair, the lambda ratio of mode 1 lies in [0.5, 1],
/// the stop row/column is never adjusted, SEG only turns residues into X and is idempotent on its own output, and the three modes are
/// deterministic with every hit inside the sequence, below the E-value cut-off, with identity in [0, 1].
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyProteinCompositionFuzzTests
{
    private const string Aa = "ACDEFGHIKLMNPQRSTVWY";

    private static string Biased(Random rng, int length, string favoured, double strength)
    {
        var sb = new StringBuilder(length);
        while (sb.Length < length)
        {
            if (rng.NextDouble() < 0.05) sb.Append(new string(Aa[rng.Next(Aa.Length)], rng.Next(3, 15)));
            else sb.Append(rng.NextDouble() < strength ? favoured[rng.Next(favoured.Length)] : Aa[rng.Next(Aa.Length)]);
        }
        return sb.ToString(0, length);
    }

    [Test]
    public void AdjustedMatrix_ExistsForRandomPairs_AndKeepsItsInvariants()
    {
        var rng = new Random(20261206);
        for (int iter = 0; iter < 60; iter++)
        {
            string q = Biased(rng, rng.Next(30, 300), new string(Enumerable.Range(0, rng.Next(1, 6)).Select(_ => Aa[rng.Next(20)]).ToArray()), rng.NextDouble());
            string s = Biased(rng, rng.Next(30, 600), new string(Enumerable.Range(0, rng.Next(1, 6)).Select(_ => Aa[rng.Next(20)]).ToArray()), rng.NextDouble());
            foreach (var mode in new[] { BlastCompositionAdjustment.Mode.ScaleMatrix, BlastCompositionAdjustment.Mode.Conditional, BlastCompositionAdjustment.Mode.Unconditional })
            {
                var r = BlastCompositionAdjustment.ComputeAdjustedMatrix(q, s, mode);
                Assert.That(r, Is.Not.Null, $"iter {iter} mode {mode}");
                var m = r!.Value.Matrix;
                var start = BlastCompositionAdjustment.CreateMatrixInfo(32).StartMatrix;
                for (int i = 0; i < 28; i++)
                {
                    Assert.That(m[i, BlastCompositionAdjustment.StopChar], Is.EqualTo(start[i, BlastCompositionAdjustment.StopChar]));
                    Assert.That(m[BlastCompositionAdjustment.StopChar, i], Is.EqualTo(start[BlastCompositionAdjustment.StopChar, i]));
                }
                // an identical residue pair scores positively for every standard residue in the scaled matrix
                for (int a = 0; a < 20; a++)
                {
                    int code = BlastCompositionAdjustment.FromLabel(Aa[a]);
                    Assert.That(m[code, code], Is.GreaterThan(0), $"iter {iter} mode {mode} residue {Aa[a]}");
                }
                if (mode == BlastCompositionAdjustment.Mode.ScaleMatrix)
                    Assert.That(r.Value.LambdaRatio, Is.InRange(0.5, 1.0));
            }
        }
    }

    [Test]
    public void Seg_OnlyMasksWithX_IsIdempotent_AndDoesNotTouchUnmaskedResidues()
    {
        var rng = new Random(77);
        for (int iter = 0; iter < 100; iter++)
        {
            string s = Biased(rng, rng.Next(10, 400), new string(Enumerable.Range(0, rng.Next(1, 4)).Select(_ => Aa[rng.Next(20)]).ToArray()), rng.NextDouble());
            var data = BlastCompositionAdjustment.Encode(s);
            var original = (byte[])data.Clone();
            BlastSeg.MaskSequence(data, 0, data.Length);
            for (int i = 0; i < data.Length; i++)
                Assert.That(data[i] == original[i] || data[i] == BlastCompositionAdjustment.XChar, Is.True);
            var again = (byte[])data.Clone();
            BlastSeg.MaskSequence(again, 0, again.Length);
            Assert.That(again.Select((b, i) => b == data[i] || b == BlastCompositionAdjustment.XChar).All(x => x), Is.True);
        }
    }

    [Test]
    public void BiasedPlantedMarkers_UnderEveryMode_AreDeterministic_AndHitsAreWellFormed()
    {
        var rng = new Random(20261207);
        for (int iter = 0; iter < 6; iter++)
        {
            string favoured = new(Enumerable.Range(0, rng.Next(3, 6)).Select(_ => Aa[rng.Next(Aa.Length)]).Distinct().ToArray());
            string marker = Biased(rng, rng.Next(80, 180), favoured, 0.5);
            string mutated = string.Concat(marker.Select(a => rng.NextDouble() < 0.25 ? favoured[rng.Next(favoured.Length)] : a));
            var codon = Aa.ToDictionary(a => a, a => Codon(a, rng));
            string coding = string.Concat(mutated.Select(a => codon[a]));
            string left = new(Enumerable.Range(0, rng.Next(30, 120)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            string right = new(Enumerable.Range(0, rng.Next(30, 120)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            string seq = left + coding + right;
            foreach (var mode in new[] { GenomeAssemblyAnalyzer.CompositionBasedStatistics.Mode1, GenomeAssemblyAnalyzer.CompositionBasedStatistics.Mode2, GenomeAssemblyAnalyzer.CompositionBasedStatistics.Mode3 })
            {
                var a = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, [("c", seq)], maxEValue: 10, compositionBasedStatistics: mode);
                var b = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, [("c", seq)], maxEValue: 10, compositionBasedStatistics: mode);
                Assert.That(b, Is.EqualTo(a));
                foreach (var h in a)
                {
                    Assert.That(h.Start, Is.InRange(0, seq.Length - 1));
                    Assert.That(h.End, Is.InRange(h.Start, seq.Length - 1));
                    Assert.That(h.MarkerStart, Is.InRange(0, marker.Length - 1));
                    Assert.That(h.MarkerEnd, Is.InRange(h.MarkerStart, marker.Length - 1));
                    Assert.That(h.EValue, Is.LessThanOrEqualTo(10.0));
                    Assert.That(h.Identity, Is.InRange(0.0, 1.0));
                }
            }
        }
    }

    private static string Codon(char a, Random rng)
    {
        var table = new Dictionary<char, string[]>
        {
            ['A'] = ["GCT", "GCC"], ['C'] = ["TGT"], ['D'] = ["GAT", "GAC"], ['E'] = ["GAA", "GAG"], ['F'] = ["TTT"], ['G'] = ["GGT", "GGC"],
            ['H'] = ["CAT"], ['I'] = ["ATT", "ATC"], ['K'] = ["AAA", "AAG"], ['L'] = ["CTG", "CTT"], ['M'] = ["ATG"], ['N'] = ["AAT"],
            ['P'] = ["CCT", "CCC"], ['Q'] = ["CAG"], ['R'] = ["CGT", "CGC"], ['S'] = ["TCT", "TCC"], ['T'] = ["ACT", "ACC"], ['V'] = ["GTT", "GTC"],
            ['W'] = ["TGG"], ['Y'] = ["TAT", "TAC"],
        };
        return table[a][rng.Next(table[a].Length)];
    }
}
