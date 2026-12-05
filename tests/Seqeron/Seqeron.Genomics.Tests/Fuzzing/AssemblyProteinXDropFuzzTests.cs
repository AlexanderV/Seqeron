using System.Text;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-COMPLETE-001 (R3-WP11, F460-F462): the default (BLAST+ X-drop) protein marker search on composition-biased
/// and tandem-repeat markers - the inputs on which the interval-tree endpoint semantics and the constant cut-off subject length matter.
/// Invariants: determinism, default = explicit BlastXDrop, every hit within the sequence and below the E-value cut-off, no duplicated hit,
/// and an exact planted copy is always the best hit with identity 1 (the cut-off never removes a strong HSP).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyProteinXDropFuzzTests
{
    private const string Aa = "ACDEFGHIKLMNPQRSTVWY";
    private static readonly Dictionary<char, string[]> Codons = new()
    {
        ['A'] = ["GCT", "GCC", "GCA", "GCG"], ['C'] = ["TGT", "TGC"], ['D'] = ["GAT", "GAC"], ['E'] = ["GAA", "GAG"],
        ['F'] = ["TTT", "TTC"], ['G'] = ["GGT", "GGC", "GGA", "GGG"], ['H'] = ["CAT", "CAC"], ['I'] = ["ATT", "ATC", "ATA"],
        ['K'] = ["AAA", "AAG"], ['L'] = ["CTT", "CTC", "CTA", "CTG", "TTA", "TTG"], ['M'] = ["ATG"], ['N'] = ["AAT", "AAC"],
        ['P'] = ["CCT", "CCC", "CCA", "CCG"], ['Q'] = ["CAA", "CAG"], ['R'] = ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
        ['S'] = ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], ['T'] = ["ACT", "ACC", "ACA", "ACG"], ['V'] = ["GTT", "GTC", "GTA", "GTG"],
        ['W'] = ["TGG"], ['Y'] = ["TAT", "TAC"],
    };

    private static string RandomDna(Random rng, int length)
    {
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++) sb.Append("ACGT"[rng.Next(4)]);
        return sb.ToString();
    }

    private static string BiasedProtein(Random rng, int length, string favoured, double strength)
    {
        var sb = new StringBuilder(length);
        while (sb.Length < length)
        {
            if (rng.NextDouble() < 0.04) sb.Append(new string(favoured[rng.Next(favoured.Length)], rng.Next(4, 12)));
            else sb.Append(rng.NextDouble() < strength ? favoured[rng.Next(favoured.Length)] : Aa[rng.Next(Aa.Length)]);
        }
        return sb.ToString(0, length);
    }

    private static string BackTranslate(Random rng, string protein)
        => string.Concat(protein.Select(a => Codons[a][rng.Next(Codons[a].Length)]));

    [Test]
    public void BiasedMarkers_PlantedExactCopy_IsTheBestHit_AndAllHitsAreWellFormed()
    {
        var rng = new Random(20261205);
        for (int iter = 0; iter < 20; iter++)
        {
            string favoured = new(Enumerable.Range(0, rng.Next(3, 6)).Select(_ => Aa[rng.Next(Aa.Length)]).Distinct().ToArray());
            string marker = BiasedProtein(rng, rng.Next(80, 200), favoured, 0.5);
            string coding = BackTranslate(rng, marker);
            bool reverse = rng.Next(2) == 1;
            string left = RandomDna(rng, rng.Next(30, 200)), right = RandomDna(rng, rng.Next(30, 200));
            string decoy = BackTranslate(rng, BiasedProtein(rng, rng.Next(60, 160), favoured, 0.5));
            string insert = reverse ? DnaSequence.GetReverseComplementString(coding) : coding;
            var assembly = new List<(string, string)> { ("c1", left + insert + right), ("c2", RandomDna(rng, 40) + decoy + RandomDna(rng, 40)) };
            foreach (bool sum in new[] { true, false })
            {
                var hits = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, assembly, maxEValue: 10, sumStatistics: sum);
                var again = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, assembly, maxEValue: 10, sumStatistics: sum,
                    extension: GenomeAssemblyAnalyzer.ProteinExtension.BlastXDrop);
                Assert.That(again, Is.EqualTo(hits), $"iter {iter}: default = explicit BlastXDrop, deterministic");
                var top = hits.OrderByDescending(h => h.BitScore).First();
                Assert.Multiple(() =>
                {
                    Assert.That(top.SequenceId, Is.EqualTo("c1"), $"iter {iter}");
                    Assert.That((top.Start, top.End), Is.EqualTo((left.Length, left.Length + coding.Length - 1)), $"iter {iter}");
                    Assert.That(top.Identity, Is.EqualTo(1.0), $"iter {iter}");
                    foreach (var h in hits)
                    {
                        var len = assembly.First(a => a.Item1 == h.SequenceId).Item2.Length;
                        Assert.That(h.EValue, Is.LessThanOrEqualTo(10).And.GreaterThanOrEqualTo(0), $"iter {iter}");
                        Assert.That(h.Start, Is.InRange(0, len - 1), $"iter {iter}");
                        Assert.That(h.End, Is.InRange(h.Start, len - 1), $"iter {iter}");
                        Assert.That(h.MarkerStart, Is.InRange(0, marker.Length - 1), $"iter {iter}");
                        Assert.That(h.MarkerEnd, Is.InRange(h.MarkerStart, marker.Length - 1), $"iter {iter}");
                        Assert.That(h.LinkedHsps, Is.GreaterThanOrEqualTo(1), $"iter {iter}");
                    }
                    Assert.That(hits.Select(h => (h.SequenceId, h.Strand, h.Start, h.End, h.MarkerStart, h.MarkerEnd)).Distinct().Count(),
                        Is.EqualTo(hits.Count), $"iter {iter}: no duplicated HSP");
                });
            }
        }
    }

    [Test]
    public void TandemRepeatMarkers_PlantedCopy_IsFoundWithIdentityOne_OnEitherStrand()
    {
        // tandem repeats are the case where several ungapped HSPs on neighbouring diagonals compete (F461: tree endpoint rule)
        var rng = new Random(20261206);
        for (int iter = 0; iter < 15; iter++)
        {
            string unit = new(Enumerable.Range(0, rng.Next(12, 30)).Select(_ => Aa[rng.Next(Aa.Length)]).ToArray());
            int copies = rng.Next(3, 6);
            string marker = string.Concat(Enumerable.Repeat(unit, copies));
            string coding = BackTranslate(rng, marker);
            bool reverse = rng.Next(2) == 1;
            string left = RandomDna(rng, rng.Next(30, 150)), right = RandomDna(rng, rng.Next(30, 150));
            string insert = reverse ? DnaSequence.GetReverseComplementString(coding) : coding;
            var hits = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, [("c1", left + insert + right)], maxEValue: 10);
            var top = hits.OrderByDescending(h => h.BitScore).First();
            Assert.Multiple(() =>
            {
                Assert.That(top.Strand, Is.EqualTo(reverse ? '-' : '+'), $"iter {iter}");
                Assert.That((top.Start, top.End), Is.EqualTo((left.Length, left.Length + coding.Length - 1)), $"iter {iter}");
                Assert.That(top.Identity, Is.EqualTo(1.0), $"iter {iter}");
                Assert.That(hits.All(h => h.EValue <= 10), Is.True, $"iter {iter}");
            });
        }
    }
}
