using Seqeron.Genomics.Tests.Properties;
using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;
using Data = Seqeron.Genomics.Tests.Properties.B16Data;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic relations of the B16 population-genetics additions: statistics must not depend on the order of
/// chromosomes, individuals or populations, on allele labels, on the reading direction of the chromosome; the
/// polarised haplotype statistics change sign when the core alleles or the two populations are exchanged.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class PopulationGeneticsB16MetamorphicTests
{
    private const int Markers = 15, Core = 7;

    private static (List<string> Haplotypes, int[] Positions) Panel(int seed, int chromosomes = 24)
    {
        var rng = new Random(seed);
        return (Data.Balance(Data.Haplotypes(rng, chromosomes, Markers), Core), Data.Positions(rng, Markers));
    }

    private static List<string> FlipCore(List<string> haplotypes) =>
        haplotypes.Select(h => h[..Core] + (h[Core] == '1' ? '0' : '1') + h[(Core + 1)..]).ToList();

    private static List<string> Reverse(List<string> haplotypes) =>
        haplotypes.Select(h => new string(h.Reverse().ToArray())).ToList();

    private static int[] Mirror(int[] positions) => positions.Select(p => positions[^1] + positions[0] - p).Reverse().ToArray();

    private static List<string> Shuffled(List<string> items, int seed)
    {
        var array = items.ToArray();
        new Random(seed).Shuffle(array);
        return array.ToList();
    }

    [Test]
    public void IhsNslAndIhh12_UnderCoreFlipMirrorAndChromosomeOrder([Range(1, 30)] int seed)
    {
        var (haplotypes, positions) = Panel(seed);
        var options = new IhsOptions { IncludeEdges = true };
        var ihs = CalculateIHS(haplotypes, positions, Core, options);
        var nsl = CalculateNsl(haplotypes, Core);
        var ihh12 = CalculateIhh12(haplotypes, positions, Core, options);
        var selscanOptions = new NslOptions { Convention = NslConvention.Selscan, IncludeEdges = true };
        var selscan = CalculateNsl(haplotypes, positions, Core, selscanOptions);

        var variants = new (string Name, List<string> Haps, int[] Pos, int Core, int Sign)[]
        {
            ("core alleles flipped", FlipCore(haplotypes), positions, Core, -1),
            ("mirrored chromosome", Reverse(haplotypes), Mirror(positions), Markers - 1 - Core, 1),
            ("chromosomes shuffled", Shuffled(haplotypes, seed), positions, Core, 1),
            ("positions shifted", haplotypes, positions.Select(p => p + 100_000).ToArray(), Core, 1),
        };

        foreach (var v in variants)
        {
            Data.SameWithNaN(CalculateIHS(v.Haps, v.Pos, v.Core, options).UnstandardizedIHS, v.Sign * ihs.UnstandardizedIHS, 1e-9, "iHS " + v.Name);
            Data.SameWithNaN(CalculateNsl(v.Haps, v.Core).UnstandardizedNsl, v.Sign * nsl.UnstandardizedNsl, 1e-9, "nSL " + v.Name);
            Data.SameWithNaN(CalculateNsl(v.Haps, v.Pos, v.Core, selscanOptions).UnstandardizedNsl, v.Sign * selscan.UnstandardizedNsl, 1e-9, "selscan nSL " + v.Name);
            Data.SameWithNaN(CalculateIhh12(v.Haps, v.Pos, v.Core, options).Ihh12, ihh12.Ihh12, 1e-9, "iHH12 " + v.Name);
        }
    }

    [Test]
    public void IhhScalesWithTheMap_AndIhsDoesNot([Range(1, 20)] int seed)
    {
        var (haplotypes, positions) = Panel(seed);
        var options = new IhsOptions { IncludeEdges = true, GapScale = null, MaxGap = null };

        var one = CalculateIHS(haplotypes, positions, Core, options);
        var three = CalculateIHS(haplotypes, positions.Select(p => 3 * p).ToArray(), Core, options);

        Data.SameWithNaN(three.IhhAncestral, 3 * one.IhhAncestral, 1e-6, "iHH ancestral");
        Data.SameWithNaN(three.IhhDerived, 3 * one.IhhDerived, 1e-6, "iHH derived");
        Data.SameWithNaN(three.UnstandardizedIHS, one.UnstandardizedIHS, 1e-9, "iHS");
    }

    [Test]
    public void UnphasedIhs_IsAntisymmetricInTheAlleles_AndIgnoresOrderAndDirection([Range(1, 30)] int seed)
    {
        var (haplotypes, positions) = Panel(seed, 48);
        var genotypes = Enumerable.Range(0, 24)
            .Select(i => new string(Enumerable.Range(0, Markers)
                .Select(m => (char)('0' + (haplotypes[2 * i][m] - '0') + (haplotypes[2 * i + 1][m] - '0'))).ToArray()))
            .ToList();
        var options = new UnphasedIhsOptions { IncludeEdges = true };
        var result = CalculateUnphasedIHS(genotypes, positions, Core, options);

        var swapped = genotypes.Select(g => new string(g.Select(c => (char)('0' + '2' - c)).ToArray())).ToList();
        var flipped = CalculateUnphasedIHS(swapped, positions, Core, options);
        Data.SameWithNaN(flipped.IhhDerived, result.IhhAncestral, 1e-9, "iHH2 <-> iHH0");
        // score = s2 if s2 > s0, else −s0: exchanging the classes negates it unless s2 = s0.
        double s2 = Math.Log(result.IhhDerived / result.CihhDerived), s0 = Math.Log(result.IhhAncestral / result.CihhAncestral);
        if (Math.Abs(s2 - s0) > 1e-9)
            Data.SameWithNaN(flipped.Score, -result.Score, 1e-9, "score");

        Data.SameWithNaN(CalculateUnphasedIHS(Reverse(genotypes), Mirror(positions), Markers - 1 - Core, options).Score, result.Score, 1e-9, "mirror");
        Data.SameWithNaN(CalculateUnphasedIHS(Shuffled(genotypes, seed), positions, Core, options).Score, result.Score, 1e-9, "order");
    }

    [Test]
    public void CrossPopulationScans_AreAntisymmetric_AndZeroForIdenticalPopulations([Range(1, 20)] int seed)
    {
        var (first, positions) = Panel(seed);
        var second = Panel(seed + 1000, 18).Haplotypes;

        foreach (var method in new[] { XpEhhMethod.ScikitAllel, XpEhhMethod.Selscan })
        {
            var options = new XpEhhOptions { Method = method, IncludeEdges = true };
            var forward = ScanXpEhh(first, second, positions, options);
            var backward = ScanXpEhh(second, first, positions, options);
            var self = ScanXpEhh(first, Shuffled(first, seed), positions, options);
            for (int i = 0; i < Markers; i++)
            {
                Data.SameWithNaN(backward[i], -forward[i], 1e-9, $"{method} {i}");
                Assert.That(double.IsNaN(self[i]) || Math.Abs(self[i]) <= 1e-9, Is.True, $"{method} self {self[i]}");
            }
        }

        var rehhOptions = new RehhScanOptions { DiscardIntegrationAtBorder = false };
        var scan1 = ScanRehh(first, positions, rehhOptions);
        var scan2 = ScanRehh(second, positions, rehhOptions);
        foreach (var statistic in new[] { RehhCrossPopulationStatistic.Rsb, RehhCrossPopulationStatistic.XpEhh })
        {
            var forward = CompareRehhPopulations(scan1, scan2, statistic);
            var backward = CompareRehhPopulations(scan2, scan1, statistic);
            for (int i = 0; i < forward.Count; i++)
            {
                Data.SameWithNaN(backward[i].Unstandardized, -forward[i].Unstandardized, 1e-9, "log ratio");
                Data.SameWithNaN(backward[i].Score, -forward[i].Score, 1e-7, "score");
                Data.SameWithNaN(backward[i].PValue, forward[i].PValue, 1e-7, "p");
            }

            Assert.That(CompareRehhPopulations(scan1, scan1, statistic).Select(r => r.Unstandardized),
                Is.All.EqualTo(0.0).Or.NaN);
        }
    }

    [Test]
    public void RehhScan_IgnoresChromosomeOrder_IndividualOrderAndDirection([Range(1, 20)] int seed)
    {
        var (haplotypes, positions) = Panel(seed);
        var rng = new Random(seed);
        var individuals = Enumerable.Range(0, haplotypes.Count / 2).OrderBy(_ => rng.Next())
            .SelectMany(i => new[] { haplotypes[2 * i + 1], haplotypes[2 * i] }).ToList();

        foreach (var (options, other) in new[]
                 {
                     (new RehhScanOptions { DiscardIntegrationAtBorder = false }, Shuffled(haplotypes, seed)),
                     (new RehhScanOptions { DiscardIntegrationAtBorder = false, Phased = false }, individuals),
                 })
        {
            var expected = ScanRehh(haplotypes, positions, options);
            var reordered = ScanRehh(other, positions, options);
            var mirrored = ScanRehh(Reverse(haplotypes), Mirror(positions), options);
            for (int i = 0; i < Markers; i++)
            {
                foreach (var actual in new[] { reordered[i], mirrored[Markers - 1 - i] })
                {
                    Data.SameWithNaN(actual.IhhFirst, expected[i].IhhFirst, 1e-6, "iHH first");
                    Data.SameWithNaN(actual.IhhSecond, expected[i].IhhSecond, 1e-6, "iHH second");
                    Data.SameWithNaN(actual.Ies, expected[i].Ies, 1e-6, "iES");
                    Data.SameWithNaN(actual.Ines, expected[i].Ines, 1e-6, "inES");
                }
            }
        }
    }

    [Test]
    public void FStatisticsAndHwe_IgnorePopulationOrderAndAlleleLabels([Range(1, 30)] int seed)
    {
        var rng = new Random(seed);
        var loci = Data.Genotypes(rng, 3, 3, 3);
        int[] labels = [2, 0, 1];
        var moved = loci.Select(l => Enumerable.Reverse(l)
            .Select(p => p.Select(g => (labels[g.Item2], labels[g.Item1])).Reverse().ToList()).ToList()).ToList();

        var (wc, wcMoved) = (CalculateWeirCockerham(loci), CalculateWeirCockerham(moved));
        Data.SameWithNaN(wcMoved.Fst, wc.Fst, 1e-9, "theta");
        Data.SameWithNaN(wcMoved.Fit, wc.Fit, 1e-9, "F");
        Data.SameWithNaN(wcMoved.Fis, wc.Fis, 1e-9, "f");

        var (nei, neiMoved) = (CalculateNeiGst(loci).Overall, CalculateNeiGst(moved).Overall);
        Data.SameWithNaN(neiMoved.Gst, nei.Gst, 1e-9, "Gst");
        Data.SameWithNaN(neiMoved.GstHedrick, nei.GstHedrick, 1e-9, "G'st");
        Data.SameWithNaN(neiMoved.DJost, nei.DJost, 1e-9, "D");

        // Three alleles: relabelling permutes the lower-triangular genotype table.
        var counts = new int[3, 3];
        foreach (var (a, b) in loci[0].SelectMany(p => p))
            counts[Math.Max(a, b), Math.Min(a, b)]++;
        int[][] Table(int[] map)
        {
            var table = new[] { new int[1], new int[2], new int[3] };
            for (int i = 0; i < 3; i++)
                for (int j = 0; j <= i; j++)
                    table[Math.Max(map[i], map[j])][Math.Min(map[i], map[j])] += counts[i, j];
            return table;
        }

        var exact = TestHardyWeinbergMultiallelic("v", Table([0, 1, 2]));
        var relabelled = TestHardyWeinbergMultiallelic("v", Table(labels));
        Assert.That(relabelled.PValue, Is.EqualTo(exact.PValue).Within(1e-9));

        // Monte Carlo estimates the same probability (Guo & Thompson 1992): 5 binomial standard errors.
        const int permutations = 20_000;
        var simulated = TestHardyWeinbergMultiallelic("v", Table([0, 1, 2]),
            method: MultiallelicHweMethod.MonteCarlo, permutations: permutations, seed: seed);
        double se = Math.Sqrt(exact.PValue * (1 - exact.PValue) / permutations);
        Assert.That(simulated.PValue, Is.EqualTo(exact.PValue).Within(5 * se + 2.0 / permutations));
    }

    [Test]
    public void HaplotypeBlocks_IgnoreNonFounders_AndAnXChromosomeWithoutMalesIsAutosomal([Range(1, 25)] int seed)
    {
        var rng = new Random(seed);
        var variants = PopulationGeneticsB16Properties.BlockData(rng, out int n);
        static IEnumerable<string> Describe(IEnumerable<HaplotypeBlock> blocks) => blocks.Select(b =>
            $"{string.Join(",", b.Variants)} {string.Join(";", b.Haplotypes.Select(h => $"{h.Haplotype}:{h.Frequency:F9}"))}");
        var expected = Describe(FindHaplotypeBlocks(variants)).ToList();

        var extended = variants.Select(v => (v.VariantId, v.Position,
            (IReadOnlyList<int>)v.Genotypes.Concat(Enumerable.Range(0, 10).Select(_ => rng.Next(-1, 3))).ToArray())).ToList();
        var founders = new HaplotypeBlockOptions { Founders = Enumerable.Range(0, n + 10).Select(i => i < n).ToArray() };
        Assert.That(Describe(FindHaplotypeBlocks(extended, founders)), Is.EqualTo(expected));

        var females = new HaplotypeBlockOptions { ChromosomeX = true, Males = new bool[n] };
        Assert.That(Describe(FindHaplotypeBlocks(variants, females)), Is.EqualTo(expected));
    }

    [Test]
    public void ProjectionAncestry_HaploidLikelihoodIsHalfOfDiploid_SoProportionsAreUnchanged([Range(1, 20)] int seed)
    {
        var rng = new Random(seed);
        var panels = Enumerable.Range(0, 3).Select(k =>
            ($"P{k}", (IReadOnlyList<double>)Enumerable.Range(0, 80).Select(_ => 0.05 + 0.9 * rng.NextDouble()).ToArray())).ToList();
        var individuals = Enumerable.Range(0, 5).Select(i =>
            ($"i{i}", (IReadOnlyList<int>)Enumerable.Range(0, 80).Select(_ => 2 * rng.Next(2)).ToArray())).ToList();

        var diploid = EstimateAncestry(individuals, panels, tolerance: 1e-9).ToList();
        var haploid = EstimateAncestry(individuals, panels, tolerance: 0.5e-9, haploidy: new AncestryHaploidy("*")).ToList();

        for (int i = 0; i < individuals.Count; i++)
            foreach (var (population, q) in diploid[i].Proportions)
                Assert.That(haploid[i].Proportions[population], Is.EqualTo(q).Within(1e-5));
    }

    [Test]
    public void RunsOfHomozygosity_DoNotDependOnWhichHomozygoteIsCalled([Range(1, 20)] int seed)
    {
        var rng = new Random(seed);
        var genotypes = Enumerable.Range(0, 250)
            .Select(i => (Position: 100 * i, Genotype: rng.NextDouble() < 0.05 ? 1 : rng.NextDouble() < 0.03 ? -1 : 2 * rng.Next(2)))
            .ToList();
        var swapped = genotypes.Select(g => (g.Position, g.Genotype is 0 or 2 ? 2 - g.Genotype : g.Genotype)).ToList();

        Assert.That(FindROH(swapped, 20, 1000, windowSnps: 20), Is.EqualTo(FindROH(genotypes, 20, 1000, windowSnps: 20)));
        Assert.That(FindROHConsecutive(swapped, 10, 500, 1), Is.EqualTo(FindROHConsecutive(genotypes, 10, 500, 1)));

        // Window method without --homozyg-het and with at least 2·window − 1 SNPs has no reading direction.
        var mirrored = genotypes.Select(g => (24_900 - g.Position, g.Genotype)).ToList();
        var expected = FindROH(genotypes, 20, 1000, windowSnps: 20)
            .Select(r => (24_900 - r.End, 24_900 - r.Start, r.SnpCount)).Reverse();
        Assert.That(FindROH(mirrored, 20, 1000, windowSnps: 20), Is.EqualTo(expected));
    }
}
