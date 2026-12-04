using System.Text;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-COMPLETE-001 (R1-WP23): the spliced alignment of random proteins to random DNA windows keeps its
/// structural invariants (positive score, ordered in-range exons, consistent residue ranges, introns at least the minimum),
/// and the GenomeScope fit of random Poisson-mixture spectra never throws and returns finite non-negative estimates.
/// The numerical agreement with the Python oracles is in GenomeAssemblyAnalyzer_SplicedProtein_Tests /
/// GenomeAssemblyAnalyzer_GenomeScope_Tests.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblySplicedProteinGenomeScopeFuzzTests
{
    private const string Amino = "ACDEFGHIKLMNPQRSTVWY";

    private static string RandomString(Random rng, string alphabet, int length)
    {
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++) sb.Append(alphabet[rng.Next(alphabet.Length)]);
        return sb.ToString();
    }

    [Test]
    public void AlignProteinToWindow_RandomInputs_KeepInvariants()
    {
        var rng = new Random(20261204);
        for (int iter = 0; iter < 60; iter++)
        {
            string protein = RandomString(rng, Amino, rng.Next(10, 40));
            string dna = RandomString(rng, "ACGTN", rng.Next(50, 400));
            var a = AlignProteinToWindow(protein, dna, DefaultSplicedMinIntron);
            if (a is null)
                continue;
            Assert.That(a.Score, Is.GreaterThan(0));
            Assert.That(a.Exons, Is.Not.Empty);
            Assert.That(a.NucStart, Is.InRange(0, dna.Length - 1));
            Assert.That(a.NucEnd, Is.InRange(a.NucStart, dna.Length - 1));
            Assert.That(a.ResidueStart, Is.InRange(0, protein.Length - 1));
            Assert.That(a.ResidueEnd, Is.InRange(a.ResidueStart, protein.Length - 1));
            int prevEnd = -1;
            foreach (var e in a.Exons)
            {
                Assert.That(e.NucStart, Is.LessThanOrEqualTo(e.NucEnd));
                Assert.That(e.NucStart, Is.GreaterThan(prevEnd));
                Assert.That(e.ResStart, Is.InRange(0, protein.Length - 1));
                prevEnd = e.NucEnd;
            }
            Assert.That(a.Introns.Count, Is.EqualTo(a.Exons.Count - 1));
            foreach (var i in a.Introns)
                Assert.That(i.End - i.Start + 1, Is.GreaterThanOrEqualTo(DefaultSplicedMinIntron));
            Assert.That(a.Identities, Is.LessThanOrEqualTo(protein.Length));
        }
    }

    [Test]
    public void FindSplicedProteinHits_RandomAssemblies_NeverThrow_AndStayInRange()
    {
        var rng = new Random(77);
        for (int iter = 0; iter < 15; iter++)
        {
            string protein = RandomString(rng, Amino, rng.Next(30, 60));
            var asm = new[] { ("a", RandomString(rng, "ACGT", rng.Next(300, 1500))), ("b", RandomString(rng, "acgtn", 200)) };
            var hits = FindSplicedProteinHits(protein, asm);
            foreach (var h in hits)
            {
                var len = asm.First(x => x.Item1 == h.Hit.SequenceId).Item2.Length;
                Assert.That(h.Hit.Start, Is.InRange(0, len - 1));
                Assert.That(h.Hit.End, Is.InRange(h.Hit.Start, len - 1));
                Assert.That(h.Hit.Coverage, Is.InRange(0.0, 1.0));
                Assert.That(h.Hit.Identity, Is.InRange(0.0, 1.0));
            }
        }
    }

    [Test]
    public void FitGenomeScopeModel_RandomSpectra_NeverThrow_AndAreFinite()
    {
        var rng = new Random(4242);
        for (int iter = 0; iter < 6; iter++)
        {
            double cov = 10 + rng.Next(30);
            double len = 1e5 * (1 + rng.Next(10));
            var hist = new List<(int, long)>();
            for (int x = 1; x <= 150; x++)
            {
                double mean = len * (Math.Exp(-0.5 * Math.Pow((x - cov) / (0.2 * cov + 1), 2)) + 0.3 * Math.Exp(-0.5 * Math.Pow((x - 2 * cov) / (0.3 * cov + 1), 2))
                    + 3 * Math.Exp(-0.9 * (x - 1)));
                hist.Add((x, Math.Max(0L, (long)(mean * (0.8 + 0.4 * rng.NextDouble())))));
            }
            hist.Add((151, 5));
            int ploidy = 1 + rng.Next(3);
            var fit = FitGenomeScopeModel(hist, 21, ploidy);
            if (fit is null)
                continue;
            Assert.That(double.IsFinite(fit.GenomeSize) && fit.GenomeSize > 0, Is.True);
            Assert.That(fit.ErrorRate, Is.InRange(0.0, 1.0));
            Assert.That(fit.Heterozygosity, Is.InRange(0.0, 1.0));
            Assert.That(fit.RepeatLength, Is.GreaterThanOrEqualTo(0));
        }
    }
}
