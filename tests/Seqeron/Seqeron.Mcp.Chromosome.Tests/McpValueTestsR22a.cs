using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R16-WP19 (C3): value tests (expected numbers from independent oracles) for <c>compare_assemblies_minhash</c> and
/// <c>genomescope_mixture_coefficients</c>. Oracle: tools/review/oracles/B10/mcp_value_oracle_r22a.py (mmh3 Mash bottom-s sketch +
/// CommandDistance merge from minhash_assembly_oracle.py; genomescope_models.py P2T1/P2T1U/P3T1/P4T1 transcribed from GenomeScope 2.0
/// model_functions.R).
/// </summary>
[TestFixture]
public class McpValueTestsR22a
{
    private static string Lcg(long seed, int n)
    {
        long x = seed;
        var chars = new char[n];
        for (int i = 0; i < n; i++)
        {
            x = (x * 1103515245L + 12345L) & 0x7FFFFFFFL;
            chars[i] = "ACGT"[(int)((x >> 16) & 3)];
        }
        return new string(chars);
    }

    private static (string A, string B) Pair()
    {
        string a = Lcg(21, 600);
        var bl = a.ToCharArray();
        for (int i = 0; i < bl.Length; i += 40)
            bl[i] = bl[i] != 'C' ? 'C' : 'G';
        return (a, new string(bl) + Lcg(22, 100));
    }

    [TestCase(15, 100, 600L, 700L, 100, 100, 47, 100, 0.47, 0.029809186967248835)]
    [TestCase(11, 50, 600L, 700L, 50, 50, 24, 50, 0.48, 0.039351280208752615)]
    public void CompareAssembliesMinHash_MatchesMmh3MashOracle(int k, int s, long len1, long len2, int n1, int n2, int shared, int denom,
        double jaccard, double distance)
    {
        var (a, b) = Pair();
        var r = ChromosomeTools.CompareAssembliesMinHash([new("a", a)], [new("b", b)], kmerSize: k, sketchSize: s);
        Assert.Multiple(() =>
        {
            Assert.That((r.Length1, r.Length2, r.SketchHashes1, r.SketchHashes2, r.SharedHashes, r.Denominator),
                Is.EqualTo((len1, len2, n1, n2, shared, denom)));
            Assert.That(r.JaccardEstimate, Is.EqualTo(jaccard).Within(1e-12));
            Assert.That(r.MashDistance, Is.EqualTo(distance).Within(1e-12));
        });
    }

    private static void AssertCoefficients(MixtureCoefficientsResult r, double[] expected)
    {
        Assert.That(r.IsZeroModel, Is.False);
        Assert.That(r.Coefficients, Has.Count.EqualTo(expected.Length));
        for (int j = 0; j < expected.Length; j++)
            Assert.That(r.Coefficients[j], Is.EqualTo(expected[j]).Within(1e-12), $"alpha_{j + 1}");
    }

    [Test]
    public void GenomeScopeMixtureCoefficients_MatchModelFunctionsR()
    {
        // predict2_1 (r1 = 0.01, k = 21, d = 0.1) and its _unique variant; predict3_1; predict4_1 (model_functions.R).
        AssertCoefficients(ChromosomeTools.GenomeScopeMixtureCoefficients(2, 1, [0.01], 21, 0.1),
            [0.38054426355748316, 0.7323754298122953, 0.03081372952942296, 0.06556592205741436]);
        AssertCoefficients(ChromosomeTools.GenomeScopeMixtureCoefficients(2, 1, [0.01], 21, 0.1, uniquePart: true),
            [0.34248983720173487, 0.7287550813991326]);
        AssertCoefficients(ChromosomeTools.GenomeScopeMixtureCoefficients(3, 1, [0.01, 0.02], 21, 0.1),
            [1.2112598114571764, 0.1260516740443938, 0.4834988259762728, 0.03808186193279913, 0.013374300013142977, 0.02782356912138438]);
        AssertCoefficients(ChromosomeTools.GenomeScopeMixtureCoefficients(4, 1, [0.005, 0.01, 0.02], 21, 0.15),
            [1.8406696421638085, 0.12568986122606682, 0.05926126776475636, 0.41028440295001467, 0.05114833796979017, 0.018439661336231462,
             0.0077017113776812725, 0.033592197847452716]);
    }
}
