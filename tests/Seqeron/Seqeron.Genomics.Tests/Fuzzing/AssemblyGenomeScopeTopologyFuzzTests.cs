using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-COMPLETE-001 R2-WP7 (A19-19): every (ploidy, topology) mixture is finite, non-negative and mass-conserving for random rates; invalid combinations throw ArgumentOutOfRange.</summary>
[TestFixture]
public class AssemblyGenomeScopeTopologyFuzzTests
{
    [Test]
    public void MixtureCoefficients_RandomRatesAndTopologies_AreFiniteNonNegativeAndConserveMass()
    {
        int[] maxTop = { 1, 1, 1, 2, 5, 16 };
        var rng = new Random(20261210);
        for (int it = 0; it < 600; it++)
        {
            int p = rng.Next(1, 7), t = rng.Next(0, maxTop[p - 1] + 1);
            int nr = t == 0 ? new[] { 0, 1, 2, 4, 6, 10 }[p - 1] : p - 1;
            var r = Enumerable.Range(0, nr).Select(_ => rng.NextDouble() * 0.04).ToArray();
            double d = rng.NextDouble();
            int k = rng.Next(1, 60);
            var a = GenomeAssemblyAnalyzer.GenomeScopeMixtureCoefficients(p, t, r, k, d);
            Assert.That(a, Is.Not.Null);
            Assert.That(a!.All(v => double.IsFinite(v) && v >= -1e-15), Is.True, $"p {p} t {t}");
            Assert.That(a.Select((v, j) => (j + 1) * v).Sum(), Is.EqualTo(p * (1 + d)).Within(1e-9));
        }
    }

    [Test]
    public void MixtureCoefficients_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.GenomeScopeMixtureCoefficients(7, 0, Array.Empty<double>(), 21, 0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.GenomeScopeMixtureCoefficients(2, 2, new[] { 0.01 }, 21, 0.1));
        Assert.Throws<ArgumentException>(() => GenomeAssemblyAnalyzer.GenomeScopeMixtureCoefficients(4, 1, new[] { 0.01 }, 21, 0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAssemblyAnalyzer.GenomeScopeMixtureCoefficients(2, 0, new[] { 0.01 }, 0, 0.1));
    }
}
