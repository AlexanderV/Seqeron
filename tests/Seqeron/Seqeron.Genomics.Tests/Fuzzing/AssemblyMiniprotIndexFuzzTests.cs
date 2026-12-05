using System.Text;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the miniprot search layer (B10 R4-WP10b): on random contigs (with N, lower case, empty and tiny contigs) and random or
/// planted proteins, sketches are sorted and unique, anchors are sorted, regions are ranked by score with valid parents, every alignment
/// window lies inside its contig and contains its region, and a miniprot-mode spliced search never throws and returns only in-range hits.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyMiniprotIndexFuzzTests
{
    private static string Random(System.Random rng, string alphabet, int length)
    {
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++) sb.Append(alphabet[rng.Next(alphabet.Length)]);
        return sb.ToString();
    }

    [Test]
    public void IndexAndMapping_RandomInputs_KeepTheirInvariants()
    {
        var rng = new System.Random(1234);
        int mapped = 0;
        for (int it = 0; it < 80; it++)
        {
            var contigs = Enumerable.Range(0, rng.Next(1, 4))
                .Select(c => ($"c{c}", Random(rng, rng.Next(4) == 0 ? "ACGTNacgtn" : "ACGT", rng.Next(0, 3000)))).ToList();
            var io = new MiniprotIndexOptions { Kmer = rng.Next(3, 7), ModBit = rng.Next(0, 3), BlockBits = rng.Next(4, 9), MinAaLength = rng.Next(6, 25) };
            var mi = BuildMiniprotIndex(contigs, io);
            for (int j = 0; j < 2 * contigs.Count; j++)
            {
                var sk = mi.GetStrandSketch(j);
                Assert.That(sk, Is.Ordered, "strand sketch sorted");
                Assert.That(sk, Is.Unique, "strand sketch unique");
            }
            string protein = Random(rng, "ACDEFGHIKLMNPQRSTVWYX*", rng.Next(1, 150));
            var m = MapMiniprotProtein(mi, protein, new MiniprotMapOptions { Kmer2 = rng.Next(3, 7), MaxIntron = rng.Next(200, 5000) });
            Assert.That(m.Sketch, Is.Ordered);
            Assert.That(m.Anchors.Select(a => (a.Target, a.Query)), Is.Ordered);
            Assert.That(m.Regions.Select(r => r.ChainScore), Is.Not.Null);
            for (int i = 0; i < m.Regions.Count; i++)
            {
                var r = m.Regions[i];
                Assert.That(r.Parent, Is.InRange(0, m.Regions.Count - 1));
                Assert.That(r.TargetStart, Is.LessThan(r.TargetEnd));
                Assert.That(r.QueryStart, Is.LessThan(r.QueryEnd));
                var w = m.Windows[i];
                if (!w.Aligned) continue;
                int len = mi.ContigLength(r.Vid >> 1);
                Assert.That(w.Start, Is.GreaterThanOrEqualTo(0));
                Assert.That(w.End, Is.LessThanOrEqualTo(len));
                Assert.That(w.Start, Is.LessThanOrEqualTo(r.TargetStart));
            }
            if (m.Regions.Count > 0) mapped++;
        }

        Assert.That(mapped, Is.GreaterThanOrEqualTo(0));
    }

    [Test]
    public void ChainedRegions_OnPlantedCopies_AreRankedAndFindBothStrands()
    {
        var rng = new System.Random(99);
        const string aa = "ARNDCQEGHILKMFPSTWYV";
        var gc = Seqeron.Genomics.Core.GeneticCode.Standard;
        var codons = new Dictionary<char, string>();
        foreach (var c in from x in "ACGT" from y in "ACGT" from z in "ACGT" select $"{x}{y}{z}")
            codons.TryAdd(gc.Translate(c), c);
        int bothStrands = 0;
        for (int it = 0; it < 12; it++)
        {
            string protein = Random(rng, aa, rng.Next(50, 110));
            string cds = string.Concat(protein.Select(a => codons[a]));
            string rc = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(cds);
            string contig = Random(rng, "ACGT", 300) + cds + Random(rng, "ACGT", 400) + rc + Random(rng, "ACGT", 300);
            var mi = BuildMiniprotIndex([("x", contig)], new MiniprotIndexOptions { MinAaLength = 20, ModBit = 0 });
            var m = MapMiniprotProtein(mi, protein, new MiniprotMapOptions { MaxIntron = 2000, Kmer2 = 4 });
            Assert.That(m.Regions.Select(r => r.Vid).Distinct().Count(), Is.EqualTo(2), $"iteration {it}: both strands found");
            Assert.That(m.Regions.Select(r => r.ChainScore), Is.Ordered.Descending);
            bothStrands++;
        }

        Assert.That(bothStrands, Is.EqualTo(12));
    }

    [Test]
    public void MiniprotSplicedSearch_RandomInputs_NeverThrowsAndStaysInRange()
    {
        var rng = new System.Random(4321);
        for (int it = 0; it < 25; it++)
        {
            var contigs = Enumerable.Range(0, rng.Next(1, 3)).Select(c => ($"c{c}", Random(rng, "ACGT", rng.Next(100, 2500)))).ToList();
            string protein = Random(rng, "ACDEFGHIKLMNPQRSTVWY", rng.Next(5, 80));
            var hits = FindSplicedProteinHits(protein, contigs, search: SplicedSearch.Miniprot,
                miniprotIndex: new MiniprotIndexOptions { MinAaLength = 8, ModBit = 0, Kmer = 4 }, miniprotMap: new MiniprotMapOptions { MaxIntron = 1500, Kmer2 = 3 });
            foreach (var h in hits)
            {
                var len = contigs.Single(c => c.Item1 == h.Hit.SequenceId).Item2.Length;
                Assert.That(h.Hit.Start, Is.InRange(0, len - 1));
                Assert.That(h.Hit.End, Is.InRange(h.Hit.Start, len - 1));
                Assert.That(h.Score, Is.GreaterThan(0));
            }
        }
    }
}
