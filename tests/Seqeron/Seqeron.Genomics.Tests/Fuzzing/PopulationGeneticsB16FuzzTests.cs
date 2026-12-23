using Seqeron.Genomics.Tests.Properties;
using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzzing of the B16 population-genetics additions with degenerate and hostile input (empty panels, monomorphic
/// cores, missing calls, invalid symbols and options): results are in range or NaN, and failures are the documented
/// argument exceptions.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("PopulationGenetics")]
public class PopulationGeneticsB16FuzzTests
{
    private static void DocumentedOnly(Action action)
    {
        try
        {
            action();
        }
        catch (ArgumentException)
        {
        }
    }

    private static void FiniteOrNaN(params double[] values) =>
        Assert.That(values.Where(double.IsInfinity), Is.Empty);

    [Test]
    public void HaplotypeScans_OnRandomHostilePanels_ReturnFiniteOrNaN([Range(1, 150)] int seed)
    {
        var rng = new Random(seed);
        int markers = rng.Next(1, 8), chromosomes = rng.Next(0, 9);
        string alphabet = rng.Next(3) switch { 0 => "01", 1 => "01.?", _ => "012.x" };
        List<string> Panel(string symbols) => Enumerable.Range(0, chromosomes).Select(_ =>
            new string(Enumerable.Range(0, markers).Select(_ => symbols[rng.Next(symbols.Length)]).ToArray())).ToList();
        var haplotypes = Panel(alphabet);
        var other = Panel(alphabet);
        var genotypes = Panel(rng.Next(5) == 0 ? "012." : "012");
        var positions = B16Data.Positions(rng, markers);
        int core = rng.Next(markers);
        var options = new IhsOptions
        {
            IncludeEdges = rng.Next(2) == 0,
            MinMaf = 0,
            MissingData = (MissingAlleleHandling)rng.Next(2),
            MaxGap = rng.Next(3) == 0 ? 500 : 200_000,
        };

        DocumentedOnly(() =>
        {
            var ihs = CalculateIHS(haplotypes, positions, core, options);
            FiniteOrNaN(ihs.UnstandardizedIHS, ihs.IhhAncestral, ihs.IhhDerived);
        });
        DocumentedOnly(() => FiniteOrNaN(CalculateNsl(haplotypes, core, new NslOptions { MinMaf = 0 }).UnstandardizedNsl));
        DocumentedOnly(() => FiniteOrNaN(CalculateNsl(haplotypes, positions, core,
            new NslOptions { Convention = NslConvention.Selscan, MinMaf = 0, IncludeEdges = options.IncludeEdges }).UnstandardizedNsl));
        DocumentedOnly(() => FiniteOrNaN(CalculateIhh12(haplotypes, positions, core, options).Ihh12));
        DocumentedOnly(() => FiniteOrNaN(CalculateUnphasedIHS(genotypes, positions, core,
            new UnphasedIhsOptions { MinMaf = 0, IncludeEdges = options.IncludeEdges }).Score));
        DocumentedOnly(() => FiniteOrNaN(ScanXpEhh(haplotypes, other, positions,
            new XpEhhOptions { Method = (XpEhhMethod)rng.Next(2), IncludeEdges = options.IncludeEdges }).ToArray()));
        DocumentedOnly(() =>
        {
            var scan = ScanRehh(haplotypes, positions,
                new RehhScanOptions { Phased = rng.Next(2) == 0, Polarized = rng.Next(2) == 0, DiscardIntegrationAtBorder = rng.Next(2) == 0 });
            foreach (var row in scan)
                FiniteOrNaN(row.IhhFirst, row.IhhSecond, row.Ies, row.Ines);
            FiniteOrNaN(StandardizeRehhIhs(scan).ToArray());
            FiniteOrNaN(CompareRehhPopulations(scan, scan).Select(r => r.Score).ToArray());
        });
        DocumentedOnly(() => Assert.That(
            CalculateEhhDecay(haplotypes, core, '1', (MissingAlleleHandling)rng.Next(2)).Where(v => !double.IsNaN(v)),
            Is.All.InRange(0.0, 1.0)));
    }

    [Test]
    public void GenotypeStatistics_OnRandomSparseInput_ReturnValidValuesOrNaN([Range(1, 100)] int seed)
    {
        var rng = new Random(seed);
        // Empty populations, empty loci and missing alleles included.
        var loci = Enumerable.Range(0, rng.Next(0, 3)).Select(_ => Enumerable.Range(0, rng.Next(0, 4)).Select(_ =>
            Enumerable.Range(0, rng.Next(0, 4)).Select(_ => (rng.Next(-1, 3), rng.Next(-1, 3))).ToList()).ToList()).ToList();
        int[][] table = Enumerable.Range(0, rng.Next(0, 4))
            .Select(i => Enumerable.Range(0, i + 1).Select(_ => rng.Next(0, 4)).ToArray()).ToArray();

        DocumentedOnly(() => FiniteOrNaN(CalculateWeirCockerham(loci).Fst));
        DocumentedOnly(() =>
        {
            foreach (var estimator in new[] { GeneDiversityEstimator.NeiChesser1983, GeneDiversityEstimator.AlleleSampling })
            {
                var overall = CalculateNeiGst(loci, estimator).Overall;
                FiniteOrNaN(overall.Gst, overall.GstPrime, overall.GstHedrick, overall.DJost, overall.Fis);
            }
        });
        DocumentedOnly(() =>
        {
            var males = rng.Next(2) == 0 ? null : table.Select(_ => rng.Next(0, 4)).ToArray();
            var result = TestHardyWeinbergMultiallelic("v", table, males, method: (MultiallelicHweMethod)rng.Next(2), permutations: 200);
            Assert.That(result.PValue, Is.InRange(0.0, 1.0));
        });
    }

    [Test]
    public void HaplotypeBlocksAndAncestry_OnRandomSmallInput_DoNotFail([Range(1, 100)] int seed)
    {
        var rng = new Random(seed);
        int individuals = rng.Next(0, 6), snps = rng.Next(0, 6);
        var rows = Enumerable.Range(0, individuals).Select(i =>
            ($"i{i}", (IReadOnlyList<int>)Enumerable.Range(0, snps).Select(_ => rng.Next(-1, 3)).ToArray())).ToList();
        var variants = Enumerable.Range(0, snps).Select(j =>
            ($"v{j}", 100 * j, (IReadOnlyList<int>)rows.Select(r => r.Item2[j]).ToArray())).ToList();
        var males = Enumerable.Range(0, individuals).Select(_ => rng.Next(2) == 0).ToArray();

        DocumentedOnly(() => _ = FindHaplotypeBlocks(variants, new HaplotypeBlockOptions
        {
            MinMaf = 0,
            ChromosomeX = rng.Next(2) == 0,
            Males = males,
            Founders = rng.Next(2) == 0 ? null : males,
        }).ToList());
        DocumentedOnly(() =>
        {
            var model = EstimateAncestryUnsupervised(rows, rng.Next(1, 4), new UnsupervisedAncestryOptions { MaxIterations = 30 });
            Assert.That(model.Individuals.SelectMany(i => i.Proportions.Values), Is.All.InRange(0.0, 1.0));
        });
        DocumentedOnly(() => FiniteOrNaN(CrossValidateAncestry(rows, 2, rng.Next(2, 4),
            new UnsupervisedAncestryOptions { MaxIterations = 20 }).Error));
        DocumentedOnly(() => _ = EstimateAncestrySupervised(rows,
            rows.Select(_ => rng.Next(3) == 0 ? null : rng.Next(2) == 0 ? "A" : "B").ToList(),
            new UnsupervisedAncestryOptions { MaxIterations = 20 }));
    }

    [Test]
    public void InvalidAncestryAndScanArguments_AreRejected()
    {
        var rows = new List<(string, IReadOnlyList<int>)> { ("a", new[] { 0, 2 }), ("b", new[] { 2, 0 }) };
        string[] haplotypes = ["01", "10"];
        int[] positions = [1, 2];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => EstimateAncestryUnsupervised(rows, 0));
            Assert.Throws<ArgumentException>(() => EstimateAncestrySupervised(rows, ["A"]));
            Assert.Throws<ArgumentOutOfRangeException>(() => CalculateNsl(haplotypes, 2));
            Assert.Throws<ArgumentException>(() => CalculateUnphasedIHS(["0x"], positions, 0));
            Assert.Throws<ArgumentException>(() => ScanRehh(["01"], positions, new RehhScanOptions { Phased = false }));
            Assert.Throws<ArgumentException>(() => ScanXpEhh(["0"], haplotypes, positions));
        });
    }
}
