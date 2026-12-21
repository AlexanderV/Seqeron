using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests of the BUSCO protein mode (ASSEMBLY-COMPLETE-001, R16-WP9): random proteomes keep the counting invariants for both releases.</summary>
[TestFixture]
public class BuscoProteinsFuzzTests
{
    private static List<GenomeAssemblyAnalyzer.BuscoProfile> TwoProfiles()
    {
        using var st = typeof(Plan7ProfileHmm).Assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        var hmm = Plan7ProfileHmm.Parse(new StreamReader(st).ReadToEnd());
        return [new("a", hmm, new(15, 48, 4)), new("b", hmm, new(15, 30, 2))];
    }

    [Test]
    public void AssessProfileProteinCompleteness_RandomProteomes_CountsConsistent_ForBothReleases()
    {
        var profiles = TwoProfiles();
        var rng = new Random(1609);
        const string alphabet = "ACDEFGHIKLMNPQRSTVWYXBZJUO*acdefghiklmnpqrstvwy";
        for (int t = 0; t < 16; t++)
        {
            var proteins = Enumerable.Range(0, rng.Next(0, 6))
                .Select(i => ($"p{i}", new string(Enumerable.Range(0, rng.Next(1, 120)).Select(_ => alphabet[rng.Next(t % 2 == 0 ? 20 : alphabet.Length)]).ToArray())))
                .ToList();
            foreach (var release in new[] { GenomeAssemblyAnalyzer.BuscoRelease.Busco5, GenomeAssemblyAnalyzer.BuscoRelease.Busco6 })
            {
                var rep = GenomeAssemblyAnalyzer.AssessProfileProteinCompleteness(proteins, profiles, GenomeAssemblyAnalyzer.BuscoDatasetVersion.Odb10, release);
                var r = rep.Summary;
                Assert.That(r.CompleteSingleCopy + r.CompleteDuplicated + r.Fragmented + r.Missing, Is.EqualTo(2));
                Assert.That(r.Complete, Is.EqualTo(r.CompleteSingleCopy + r.CompleteDuplicated));
                Assert.That(rep.Calls.Count, Is.EqualTo(2));
                Assert.That(rep.Calls.All(c => c.Class == GenomeAssemblyAnalyzer.BuscoProfileClass.Missing || c.GeneIds.All(g => proteins.Any(p => p.Item1 == g))));
            }
        }
    }

    [Test]
    public void Busco5_RandomCoordinateIds_NeverCrash_AndKeepAtMostTheInput()
    {
        var rng = new Random(1610);
        var cut = new Dictionary<string, GenomeAssemblyAnalyzer.BuscoProfileCutoff> { ["p"] = new(10.0, 100.0, 10.0) };
        for (int t = 0; t < 200; t++)
        {
            var rows = Enumerable.Range(0, rng.Next(0, 8)).Select(i =>
            {
                int a = rng.Next(0, 500), b = a + rng.Next(0, 300);
                string id = rng.Next(12) == 0 ? $"x{i}" : $"{"cd"[rng.Next(2)]}:{a}-{b}{(rng.Next(4) == 0 ? "_" + i : "")}";
                return new GenomeAssemblyAnalyzer.HmmerDomainRow(id, 100, 100, rng.Next(0, 200) / 2.0, 1, rng.Next(1, 100), 1, 100);
            }).DistinctBy(r => r.TargetName).ToList();
            var rep = GenomeAssemblyAnalyzer.ClassifyProfileDomainRows([("p", rows)], cut, ["p"], true, GenomeAssemblyAnalyzer.BuscoDatasetVersion.Odb10, GenomeAssemblyAnalyzer.BuscoRelease.Busco5);
            Assert.That(rep.Calls[0].GeneIds.Count, Is.LessThanOrEqualTo(rows.Count));
            Assert.That(rep.Summary.TotalGenes, Is.EqualTo(1));
        }
    }
}
