using System.Text;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the miniprot stop accounting of the spliced protein alignment (R3-WP6b): on random proteins and random DNA
/// (with N, planted stop codons and planted terminal stops) the per-exon stop counts sum to <c>n_stop</c>, <c>dist_stop</c> is -1 or a
/// non-negative nucleotide distance to a real in-frame stop codon that nothing earlier in frame precedes, and the terminal stop is
/// reported exactly when <c>qe == qlen</c> and <c>dist_stop == 0</c> (miniprot <c>mp_write_gff</c>).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblySplicedStopAccountingFuzzTests
{
    private const string Amino = "ACDEFGHIKLMNPQRSTVWY";

    private static string Random(System.Random rng, string alphabet, int length)
    {
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++) sb.Append(alphabet[rng.Next(alphabet.Length)]);
        return sb.ToString();
    }

    private static bool IsStop(string window, int j) =>
        j + 2 < window.Length && window.Substring(j, 3).All(c => "ACGT".Contains(c)) && GeneticCode.Standard.Translate(window.Substring(j, 3)) == '*';

    [Test]
    public void AlignProteinToWindow_RandomWindows_StopFieldsAreConsistent()
    {
        var rng = new System.Random(20261205);
        string[] stops = { "TAA", "TAG", "TGA" };
        for (int iter = 0; iter < 80; iter++)
        {
            string protein = Random(rng, Amino, rng.Next(10, 30));
            var sb = new StringBuilder(Random(rng, "ACGTN", rng.Next(20, 80)));
            // a protein-like stretch: random sense DNA, with planted in-frame stops and a stop after it
            for (int k = 0; k < protein.Length; k++)
                sb.Append(rng.Next(6) == 0 ? stops[rng.Next(3)] : Random(rng, "ACGT", 3));
            sb.Append(stops[rng.Next(3)]).Append(Random(rng, "ACGTN", rng.Next(0, 60)));
            string dna = sb.ToString();
            var a = AlignProteinToWindow(protein, dna, DefaultSplicedMinIntron);
            if (a is null)
                continue;
            Assert.That(a.StopCodons, Is.GreaterThanOrEqualTo(0));
            Assert.That(a.ExonStopCodons, Has.Count.EqualTo(a.Exons.Count));
            Assert.That(a.ExonStopCodons!.Sum(), Is.EqualTo(a.StopCodons));
            Assert.That(a.DistStop, Is.GreaterThanOrEqualTo(-1));
            if (a.DistStop >= 0)
            {
                int ve = a.NucEnd + 1;
                Assert.That(IsStop(dna, ve + a.DistStop), Is.True, "dist_stop points at an in-frame stop");
                for (int j = ve; j < ve + a.DistStop; j += 3)
                    Assert.That(IsStop(dna, j), Is.False, "the closest stop");
            }
            else
            {
                for (int j = a.NucEnd + 1; j + 2 < dna.Length; j += 3)
                    Assert.That(IsStop(dna, j), Is.False);
            }
            Assert.That(a.HasTerminalStop, Is.EqualTo(a.ResidueEnd + 1 == protein.Length && a.DistStop == 0));
        }
    }

    [Test]
    public void FindSplicedProteinHits_RandomAssemblies_TerminalStopIsAStopCodonRightAfterTheLastExon()
    {
        var rng = new System.Random(99);
        for (int iter = 0; iter < 12; iter++)
        {
            string protein = Random(rng, Amino, rng.Next(30, 60));
            string contig = Random(rng, "ACGT", rng.Next(300, 1200));
            var hits = FindSplicedProteinHits(protein, [("a", contig)]);
            foreach (var h in hits)
            {
                Assert.That(h.StopCodons, Is.EqualTo(h.ExonStopCodons!.Sum()));
                if (h.TerminalStop is not { } stop)
                    continue;
                Assert.That(stop.End - stop.Start, Is.EqualTo(2));
                string codon = h.Hit.Strand == '+'
                    ? contig.Substring(stop.Start, 3)
                    : DnaSequence.GetReverseComplementString(contig.Substring(stop.Start, 3));
                Assert.That(codon, Is.AnyOf("TAA", "TAG", "TGA"));
                Assert.That(h.DistStop, Is.EqualTo(0));
            }
        }
    }
}
