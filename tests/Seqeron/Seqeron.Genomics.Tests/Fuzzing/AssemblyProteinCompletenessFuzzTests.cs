using System.Text;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-COMPLETE-001 (A11-2): planted exact back-translated protein markers have a known tblastn-style
/// class (single copy; duplicated with a second copy on another contig; absent = missing) and exact coordinates on
/// either strand. The same hit geometry and scores agreed with NCBI BLAST+ tblastn (oracle jsonl, 120 cases; Evidence).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyProteinCompletenessFuzzTests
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

    private static string RandomProtein(Random rng, int length)
        => new(Enumerable.Range(0, length).Select(_ => Aa[rng.Next(Aa.Length)]).ToArray());

    private static string BackTranslate(Random rng, string protein)
        => string.Concat(protein.Select(a => Codons[a][rng.Next(Codons[a].Length)]));

    [Test]
    public void FindProteinMarkerHits_BlastXDrop_PlantedExactCopies_HaveExactGeometry_AndEveryHitPassesThePreliminaryEValueCutoff()
    {
        var rng = new Random(20261204);
        for (int iter = 0; iter < 25; iter++)
        {
            string marker = RandomProtein(rng, rng.Next(60, 160));
            string coding = BackTranslate(rng, marker);
            bool reverse = rng.Next(2) == 1;
            string left = RandomDna(rng, rng.Next(20, 300)), right = RandomDna(rng, rng.Next(20, 300));
            string insert = reverse ? DnaSequence.GetReverseComplementString(coding) : coding;
            var hits = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, [("c1", left + insert + right)], maxEValue: 10,
                extension: GenomeAssemblyAnalyzer.ProteinExtension.BlastXDrop);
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

    [Test]
    public void FindProteinMarkerHits_PlantedExactCopies_AreFoundWithExactGeometry()
    {
        var rng = new Random(20260604);
        for (int iter = 0; iter < 40; iter++)
        {
            string marker = RandomProtein(rng, rng.Next(40, 160));
            string coding = BackTranslate(rng, marker);
            bool reverse = rng.Next(2) == 1;
            string left = RandomDna(rng, rng.Next(20, 300)), right = RandomDna(rng, rng.Next(20, 300));
            string insert = reverse ? DnaSequence.GetReverseComplementString(coding) : coding;
            var hits = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, [("c1", left + insert + right)]);
            var top = hits.OrderByDescending(h => h.BitScore).First();
            Assert.Multiple(() =>
            {
                Assert.That(top.Strand, Is.EqualTo(reverse ? '-' : '+'), $"iter {iter}");
                Assert.That((top.Start, top.End), Is.EqualTo((left.Length, left.Length + coding.Length - 1)), $"iter {iter}");
                Assert.That((top.MarkerStart, top.MarkerEnd), Is.EqualTo((0, marker.Length - 1)), $"iter {iter}");
                Assert.That(top.Identity, Is.EqualTo(1.0), $"iter {iter}");
            });
        }
    }

    [Test]
    public void AssessProteinCompleteness_PlantedCopies_HaveTheirConstructedBuscoClass()
    {
        var rng = new Random(20260605);
        for (int iter = 0; iter < 15; iter++)
        {
            string single = RandomProtein(rng, 80), dup = RandomProtein(rng, 80), absent = RandomProtein(rng, 80);
            var assembly = new List<(string, string)>
            {
                ("c1", RandomDna(rng, 100) + BackTranslate(rng, single) + RandomDna(rng, 100) + BackTranslate(rng, dup) + RandomDna(rng, 100)),
                ("c2", RandomDna(rng, 100) + DnaSequence.GetReverseComplementString(BackTranslate(rng, dup)) + RandomDna(rng, 100)),
            };
            var r = GenomeAssemblyAnalyzer.AssessProteinCompleteness(assembly, [("s", single), ("d", dup), ("a", absent)]);
            Assert.That((r.CompleteSingleCopy, r.CompleteDuplicated, r.Fragmented, r.Missing), Is.EqualTo((1, 1, 0, 1)), $"iter {iter}");
        }
    }

    [Test]
    public void FindProteinMarkerHits_BlastXDrop_PlantedCopies_AreFoundWithExactGeometry_AndHitsAreWellFormed()
    {
        var rng = new Random(20261204);
        for (int iter = 0; iter < 40; iter++)
        {
            string marker = RandomProtein(rng, rng.Next(40, 160));
            string coding = BackTranslate(rng, marker);
            bool reverse = rng.Next(2) == 1;
            string left = RandomDna(rng, rng.Next(20, 300)), right = RandomDna(rng, rng.Next(20, 300));
            string insert = reverse ? DnaSequence.GetReverseComplementString(coding) : coding;
            string contig = left + insert + right;
            var hits = GenomeAssemblyAnalyzer.FindProteinMarkerHits(marker, [("c1", contig)], maxEValue: 10,
                extension: GenomeAssemblyAnalyzer.ProteinExtension.BlastXDrop);
            var top = hits.OrderByDescending(h => h.BitScore).First();
            Assert.Multiple(() =>
            {
                Assert.That(top.Strand, Is.EqualTo(reverse ? '-' : '+'), $"iter {iter}");
                Assert.That((top.Start, top.End), Is.EqualTo((left.Length, left.Length + coding.Length - 1)), $"iter {iter}");
                Assert.That((top.MarkerStart, top.MarkerEnd), Is.EqualTo((0, marker.Length - 1)), $"iter {iter}");
                foreach (var h in hits)
                {
                    Assert.That(h.Start, Is.InRange(0, contig.Length - 1));
                    Assert.That(h.End, Is.InRange(h.Start, contig.Length - 1));
                    Assert.That(h.MarkerStart, Is.InRange(0, h.MarkerEnd));
                    Assert.That(h.MarkerEnd, Is.LessThan(marker.Length));
                    Assert.That(h.EValue, Is.GreaterThanOrEqualTo(0).And.LessThanOrEqualTo(10));
                    Assert.That(h.Identity, Is.InRange(0.0, 1.0));
                }
            });
        }
    }
}
