using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>Random data shared by the B16 population-genetics heavy tests.</summary>
internal static class B16Data
{
    /// <summary>Phased haplotypes copied from a few founders with mutation noise, so that long shared stretches exist.</summary>
    public static List<string> Haplotypes(Random rng, int chromosomes, int markers, double noise = 0.08)
    {
        var founders = Enumerable.Range(0, 3)
            .Select(_ => Enumerable.Range(0, markers).Select(_ => rng.Next(2)).ToArray()).ToList();
        return Enumerable.Range(0, chromosomes).Select(_ =>
        {
            var founder = founders[rng.Next(founders.Count)];
            return new string(founder.Select(a => (rng.NextDouble() < noise ? 1 - a : a) == 1 ? '1' : '0').ToArray());
        }).ToList();
    }

    /// <summary>Makes column <paramref name="core"/> polymorphic with at least a quarter of each allele.</summary>
    public static List<string> Balance(List<string> haplotypes, int core) =>
        haplotypes.Select((h, i) => h[..core] + (i % 3 == 0 ? '1' : i % 3 == 1 ? '0' : h[core]) + h[(core + 1)..]).ToList();

    public static int[] Positions(Random rng, int markers)
    {
        int position = 0;
        return Enumerable.Range(0, markers).Select(_ => position += rng.Next(1, 3000)).ToArray();
    }

    /// <summary>locus → population → individual → (allele, allele).</summary>
    public static List<List<List<(int, int)>>> Genotypes(Random rng, int loci, int populations, int alleles) =>
        Enumerable.Range(0, loci).Select(_ => Enumerable.Range(0, populations).Select(_ =>
        {
            double skew = 0.3 + rng.NextDouble() * 2;
            int favoured = rng.Next(alleles);
            int Draw() => rng.NextDouble() * (1 + skew) < 1 ? rng.Next(alleles) : favoured;
            return Enumerable.Range(0, rng.Next(2, 12)).Select(_ => (Draw(), Draw())).ToList();
        }).ToList()).ToList();

    public static void SameWithNaN(double actual, double expected, double tolerance, string what) =>
        Assert.That(double.IsNaN(expected) ? double.IsNaN(actual) : Math.Abs(actual - expected) <= tolerance, Is.True,
            $"{what}: {actual} vs {expected}");
}

/// <summary>
/// Properties of the B16 additions to <c>PopulationGeneticsAnalyzer</c> (B16.md F24, F29-F31, F54-F63, F70, F72).
/// Invariants are identities of the definitions: variance-component algebra of F-statistics, Nei's D_ST = H_T − H_S,
/// the binomial log-likelihood of Alexander et al. (2009, Eq. 2), EHH as a probability that can only fall when the
/// window grows.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("PopulationGenetics")]
public class PopulationGeneticsB16Properties
{
    [Test]
    public void WeirCockerham_FStatisticsSatisfyWrightsIdentity([Range(1, 40)] int seed)
    {
        var rng = new Random(seed);
        var result = CalculateWeirCockerham(B16Data.Genotypes(rng, 4, rng.Next(2, 5), rng.Next(2, 5)));

        foreach (var (fst, fit, fis, a, b, c) in result.Loci.Where(l => l.Analysed)
                     .Select(l => (l.Fst, l.Fit, l.Fis, l.A, l.B, l.C))
                     .Append((result.Fst, result.Fit, result.Fis, result.A, result.B, result.C)))
        {
            if (double.IsNaN(fst + fit + fis))
                continue;
            Assert.Multiple(() =>
            {
                // theta = a/(a+b+c), F = 1 − c/(a+b+c), f = 1 − c/(b+c), hence (1 − F) = (1 − f)(1 − theta).
                Assert.That(1 - fit, Is.EqualTo((1 - fis) * (1 - fst)).Within(1e-9));
                Assert.That(fst * (a + b + c), Is.EqualTo(a).Within(1e-9));
                Assert.That(c, Is.GreaterThanOrEqualTo(-1e-12), "c is half the observed heterozygosity");
            });
        }
    }

    [Test]
    public void NeiGst_SatisfiesItsDefiningIdentities([Range(1, 40)] int seed)
    {
        var rng = new Random(seed);
        int populations = rng.Next(2, 5);
        var loci = B16Data.Genotypes(rng, 3, populations, rng.Next(2, 5));

        foreach (var estimator in new[] { GeneDiversityEstimator.NeiChesser1983, GeneDiversityEstimator.AlleleSampling })
        {
            foreach (var s in CalculateNeiGst(loci, estimator).Loci)
            {
                B16Data.SameWithNaN(s.Dst, s.Ht - s.Hs, 1e-12, "Dst");
                B16Data.SameWithNaN(s.Dstp, s.Dst * populations / (populations - 1), 1e-12, "Dstp");
                B16Data.SameWithNaN(s.Htp, s.Hs + s.Dstp, 1e-12, "Htp");
                if (s.Ht > 1e-12)
                    B16Data.SameWithNaN(s.Gst * s.Ht, s.Dst, 1e-9, "Gst");
                Assert.That(double.IsInfinity(s.GstHedrick) || double.IsInfinity(s.DJost), Is.False);
            }
        }
    }

    [Test]
    public void FixedAlternativeAlleles_GiveCompleteDifferentiation([Values(2, 3, 5)] int individuals)
    {
        var loci = new List<List<List<(int, int)>>>
        {
            new() { Enumerable.Repeat((0, 0), individuals).ToList(), Enumerable.Repeat((1, 1), individuals).ToList() },
        };

        var wc = CalculateWeirCockerham(loci);
        var nei = CalculateNeiGst(loci).Overall;

        Assert.Multiple(() =>
        {
            Assert.That(wc.Fst, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(wc.Fit, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(nei.Hs, Is.EqualTo(0.0).Within(1e-12));
            Assert.That(nei.Gst, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(nei.DJost, Is.EqualTo(1.0).Within(1e-12));
        });
    }

    [Test]
    public void MultiallelicExactTest_WithTwoAlleles_EqualsBiallelicAndXLinkedExactTests([Range(1, 40)] int seed)
    {
        var rng = new Random(seed);
        int aa = rng.Next(0, 20), ab = rng.Next(0, 20), bb = rng.Next(0, 20);
        int maleA = rng.Next(0, 15), maleB = rng.Next(0, 15);
        int[][] table = [[aa], [ab, bb]];

        var autosomal = TestHardyWeinbergMultiallelic("v", table);
        var biallelic = TestHardyWeinberg("v", aa, ab, bb, method: HardyWeinbergMethod.Exact);
        var xMulti = TestHardyWeinbergMultiallelic("v", table, [maleA, maleB]);
        var xBi = TestHardyWeinbergXLinked("v", maleA, maleB, aa, ab, bb);
        var xSwapped = TestHardyWeinbergXLinked("v", maleB, maleA, bb, ab, aa);

        Assert.Multiple(() =>
        {
            Assert.That(autosomal.PValue, Is.EqualTo(biallelic.PValue).Within(1e-9));
            Assert.That(xMulti.PValue, Is.EqualTo(xBi.PValue).Within(1e-9));
            Assert.That(xSwapped.PValue, Is.EqualTo(xBi.PValue).Within(1e-9), "allele labels are arbitrary");
            Assert.That(xBi.PValue, Is.InRange(0.0, 1.0));
            Assert.That(autosomal.MidPValue, Is.InRange(0.0, autosomal.PValue));
        });
    }

    [Test]
    public void EhhDecay_IsOneAtTheCore_AndNeverRisesAwayFromIt([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        int markers = rng.Next(3, 25), core = rng.Next(markers);
        var haplotypes = B16Data.Balance(B16Data.Haplotypes(rng, rng.Next(6, 20), markers), core);
        // Missing calls under scikit-allel's rule (sharing continues): pairs can still only break.
        haplotypes = haplotypes.Select(h => new string(h.Select((c, i) => i != core && rng.NextDouble() < 0.1 ? '.' : c).ToArray())).ToList();

        foreach (char allele in "01")
        {
            var curve = CalculateEhhDecay(haplotypes, core, allele);
            Assert.That(curve[core], Is.EqualTo(1.0));
            for (int i = core + 1; i < markers; i++)
                Assert.That(curve[i], Is.InRange(0.0, curve[i - 1]));
            for (int i = core - 1; i >= 0; i--)
                Assert.That(curve[i], Is.InRange(0.0, curve[i + 1]));
        }
    }

    [Test]
    public void StandardizedScores_HaveMeanZeroAndUnitVarianceInEachBin([Range(1, 20)] int seed)
    {
        var rng = new Random(seed);
        var scores = Enumerable.Range(0, 200)
            .Select(_ => (rng.Next(10) == 0 ? double.NaN : rng.NextDouble() * 4 - 2, rng.NextDouble())).ToList();

        var standardized = StandardizeIHS(scores, binCount: 5);

        foreach (var bin in Enumerable.Range(0, scores.Count).Where(i => !double.IsNaN(scores[i].Item1))
                     .GroupBy(i => Math.Min((int)(scores[i].Item2 * 5), 4)).Where(g => g.Count() > 1))
        {
            var z = bin.Select(i => standardized[i]).ToList();
            Assert.That(z.Average(), Is.EqualTo(0).Within(1e-9));
            Assert.That(z.Sum(v => v * v) / (z.Count - 1), Is.EqualTo(1).Within(1e-9));
        }

        var windows = ScanForSelection(standardized, windowSize: 17).ToList();
        Assert.That(windows.Sum(w => w.SnpCount), Is.EqualTo(standardized.Count(v => !double.IsNaN(v))));
        Assert.That(windows.Select(w => w.ProportionExtreme), Is.All.InRange(0.0, 1.0));
    }

    private static List<(string, IReadOnlyList<int>)> Admixed(Random rng, int individuals, int snps)
    {
        var frequencies = Enumerable.Range(0, snps).Select(_ => rng.Next(2) == 0 ? 0.08 : 0.92).ToArray();
        return Enumerable.Range(0, individuals).Select(i =>
        {
            bool flip = i % 2 == 1;
            IReadOnlyList<int> genotypes = frequencies.Select(f =>
            {
                double p = flip ? 1 - f : f;
                return rng.NextDouble() < 0.03 ? -1 : (rng.NextDouble() < p ? 1 : 0) + (rng.NextDouble() < p ? 1 : 0);
            }).ToArray();
            return ($"i{i}", genotypes);
        }).ToList();
    }

    [Test]
    public void UnsupervisedAncestry_ReturnsSimplexRows_AndTheLikelihoodOfItsOwnParameters([Range(1, 8)] int seed)
    {
        var rng = new Random(seed);
        var data = Admixed(rng, 12, 40);
        int k = rng.Next(1, 4);
        var options = new UnsupervisedAncestryOptions { Seed = seed, Tolerance = 1e-8 };

        var model = EstimateAncestryUnsupervised(data, k, options);

        double logLikelihood = 0;
        for (int i = 0; i < data.Count; i++)
        {
            var q = model.Populations.Select(p => model.Individuals[i].Proportions[p.PopulationId]).ToArray();
            Assert.That(q.Sum(), Is.EqualTo(1.0).Within(1e-9));
            Assert.That(q, Is.All.InRange(0.0, 1.0));
            for (int j = 0; j < 40; j++)
            {
                int g = data[i].Item2[j];
                if (g < 0)
                    continue;
                double p = 0;
                for (int c = 0; c < k; c++)
                    p += q[c] * model.Populations[c].AlleleFrequencies[j];
                logLikelihood += g * Math.Log(p) + (2 - g) * Math.Log(1 - p);
            }
        }

        Assert.That(model.LogLikelihood, Is.EqualTo(logLikelihood).Within(1e-6));
        Assert.That(model.Objective, Is.EqualTo(model.LogLikelihood), "no penalty");
        var again = EstimateAncestryUnsupervised(data, k, options);
        Assert.That(again.LogLikelihood, Is.EqualTo(model.LogLikelihood));

        if (k == 1)
        {
            // The one-population maximum likelihood estimate is the observed allele frequency (within the bounds).
            for (int j = 0; j < 40; j++)
            {
                var observed = data.Select(d => d.Item2[j]).Where(g => g >= 0).ToList();
                Assert.That(model.Populations[0].AlleleFrequencies[j],
                    Is.EqualTo(Math.Clamp(observed.Average() / 2, 1e-5, 1 - 1e-5)).Within(1e-4));
            }
        }
    }

    [Test]
    public void SupervisedAncestry_KeepsReferenceIndividualsFixed_AndCrossValidationPrefersTheRealStructure()
    {
        var rng = new Random(11);
        var data = Admixed(rng, 24, 60);
        var labels = data.Select((_, i) => i < 8 ? (i % 2 == 0 ? "A" : "B") : null).ToList();

        var supervised = EstimateAncestrySupervised(data, labels);
        for (int i = 0; i < 8; i++)
            Assert.That(supervised.Individuals[i].Proportions[labels[i]!], Is.EqualTo(1 - 1e-5).Within(1e-12));
        for (int i = 8; i < data.Count; i++)
            Assert.That(supervised.Individuals[i].Proportions[i % 2 == 0 ? "A" : "B"], Is.GreaterThan(0.5),
                "majority ancestry from the population it was drawn from");

        // Two populations with allele frequencies 0.08 / 0.92: K = 2 predicts held-out genotypes far better than K = 1.
        var one = CrossValidateAncestry(data, 1);
        var two = CrossValidateAncestry(data, 2);
        Assert.That(two.Error, Is.InRange(0.0, one.Error * 0.75));
        Assert.That(two.Error, Is.InRange(two.FoldErrors.Min(), two.FoldErrors.Max()));
    }

    [Test]
    public void HaplotypeBlocks_AreOrderedDisjointWithinSpan_AndOfValidFrequencies([Range(1, 25)] int seed)
    {
        var rng = new Random(seed);
        var variants = BlockData(rng, out _);
        var options = new HaplotypeBlockOptions { MaxSpan = 60_000 };

        var blocks = FindHaplotypeBlocks(variants, options).ToList();

        for (int b = 0; b < blocks.Count; b++)
        {
            Assert.That(blocks[b].Variants, Has.Count.GreaterThanOrEqualTo(2));
            Assert.That(blocks[b].End - blocks[b].Start, Is.InRange(0, 60_000));
            if (b > 0)
                Assert.That(blocks[b].Start, Is.GreaterThan(blocks[b - 1].End));
            Assert.That(blocks[b].Haplotypes.Select(h => h.Frequency), Is.All.InRange(0.01 - 1e-12, 1.0 + 1e-12));
            Assert.That(blocks[b].Haplotypes.Sum(h => h.Frequency), Is.LessThanOrEqualTo(1 + 1e-6));
        }
    }

    /// <summary>Genotypes built from paired haplotypes whose founders change every few markers (recombination hotspots).</summary>
    internal static List<(string VariantId, int Position, IReadOnlyList<int> Genotypes)> BlockData(Random rng, out int individuals)
    {
        const int markers = 16;
        individuals = 60;
        var chromosomes = new int[120][];
        for (int c = 0; c < chromosomes.Length; c++)
            chromosomes[c] = new int[markers];
        for (int start = 0; start < markers; start += 4)
        {
            var founders = Enumerable.Range(0, 3).Select(_ => Enumerable.Range(0, 4).Select(_ => rng.Next(2)).ToArray()).ToArray();
            foreach (var chromosome in chromosomes)
            {
                var founder = founders[rng.Next(3)];
                for (int m = 0; m < 4; m++)
                    chromosome[start + m] = rng.NextDouble() < 0.005 ? 1 - founder[m] : founder[m];
            }
        }

        int n = individuals;
        return Enumerable.Range(0, markers).Select(m => (
            $"v{m}", 1000 + 4000 * m,
            (IReadOnlyList<int>)Enumerable.Range(0, n).Select(i => chromosomes[2 * i][m] + chromosomes[2 * i + 1][m]).ToArray()))
            .ToList();
    }

    [Test]
    public void RunsOfHomozygosity_SatisfyTheDocumentedThresholds([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        var genotypes = B16Data.Positions(rng, 300).Select(p => (
            Position: p / 8,
            Genotype: rng.NextDouble() < 0.04 ? 1 : rng.NextDouble() < 0.03 ? -1 : 2 * rng.Next(2)))
            .DistinctBy(g => g.Position).ToList();

        var runs = FindROH(genotypes, minSnps: 20, minLength: 1000, maxHeterozygotes: 1, maxGap: 350, windowSnps: 20).ToList();
        var consecutive = FindROHConsecutive(genotypes, minSnps: 10, minLength: 500, maxHeterozygotes: 1, maxGap: 350).ToList();

        foreach (var (list, minSnps, minLength) in new[] { (runs, 20, 1000), (consecutive, 10, 500) })
        {
            int previousEnd = -1;
            foreach (var (start, end, count) in list)
            {
                var inside = genotypes.Where(g => g.Position >= start && g.Position <= end).ToList();
                Assert.Multiple(() =>
                {
                    Assert.That(start, Is.GreaterThan(previousEnd));
                    Assert.That(inside, Has.Count.EqualTo(count));
                    Assert.That(count, Is.GreaterThanOrEqualTo(minSnps));
                    Assert.That(end - start, Is.GreaterThanOrEqualTo(minLength - 1));
                    Assert.That(inside.Count(g => g.Genotype == 1), Is.LessThanOrEqualTo(1));
                });
                previousEnd = end;
            }
        }
    }
}
