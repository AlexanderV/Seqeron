namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Tests for PopulationGeneticsAnalyzer linkage disequilibrium methods.
/// Test Unit: POP-LD-001
/// Evidence: docs/Evidence/POP-LD-001.md
/// Reference values: PLINK v1.90b7.2 (--r2, --r2 dprime, --ld, --blocks), haplo.stats 1.9.5.1 (haplo.em).
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_LinkageDisequilibrium_Tests
{
    /// <summary>
    /// 60 individuals × 11 variants (allele counts, '.' = missing). s0–s4 and s5–s7 are two haplotype
    /// segments, s8 is rare (MAF 1/120), s9–s10 are two variants of a third segment.
    /// </summary>
    private static readonly (int Position, string Genotypes)[] Fixture =
    [
        (1000, "2201101012012121122222222211001120102212.1222211201112122212"),
        (3000, "002112121021010110000000001122110212001001000011021110100010"),
        (5000, "110000001100201011200012110000012000000011121211200000111211"),
        (7000, "112112122121211121200012111122122212001012121222221110211221"),
        (9000, "11.00000110020101120001211000001200000001112121.200000111211"),
        (40000, "001100020110011020101011001111210001002.111110001001.2000020"),
        (43000, "100111100111201100010110011101011211010110001202021110011102"),
        (46000, "001100021110011020101011001111210001002101111000100102000020"),
        (48000, "100000000000000000000000000000000010000000000000000000000000"),
        (90000, "011012111112110111221100111102201021101111220212101212111022"),
        (95000, "011012112112110111221100111102201021101121220212101212111022"),
    ];

    private static readonly (int Position, string Genotypes)[] Seed1155 =
    [
        (11179, "100002110000210111200110111010121101221100102"),
        (21477, "222221122.22012121022122121222101222.11122121"),
        (25084, "122221212222221212222212212212222122212222221"),
        (34428, "122.212122222212122222122.2212222121212222221"),
        (37993, "2212222221122112222222222222112.2222221222222"),
        (48045, "12122011211200001102211221020110112.00012212."),
        (61136, "000000000000000000000000000000000001000000000"),
        (65708, "101001010110011010000010010021000101011000001"),
        (67364, "221222222112.11222222222222211222222221222.22"),
        (78332, ".00001110000001010.00010010010000101010010001"),
        (85534, "211211122112011121022122121210101222010112121"),
        (86520, "101000010110012000000010010021000101011010000"),
    ];

    private static int[] Dosages(string genotypes) => genotypes.Select(c => c == '.' ? -1 : c - '0').ToArray();

    private static LdInput[] FixtureVariants() =>
        Fixture.Select((v, i) => new LdInput($"s{i}", v.Position, Dosages(v.Genotypes))).ToArray();

    private readonly record struct LdInput(string Id, int Position, int[] Genotypes);

    private static List<PopulationGeneticsAnalyzer.HaplotypeBlock> Blocks(
        IEnumerable<LdInput> variants, PopulationGeneticsAnalyzer.HaplotypeBlockOptions? options = null) =>
        PopulationGeneticsAnalyzer
            .FindHaplotypeBlocks(variants.Select(v => (v.Id, v.Position, (IReadOnlyList<int>)v.Genotypes)), options)
            .ToList();

    private static PopulationGeneticsAnalyzer.LinkageDisequilibrium Ld(int[] first, int[] second) =>
        PopulationGeneticsAnalyzer.CalculateLD("V1", "V2", first.Zip(second, (a, b) => (a, b)), 1000);

    /// <summary>Six genotypes 0,0,1,1,2,2 repeated <paramref name="times"/> times.</summary>
    private static int[] Balanced(int times) =>
        Enumerable.Range(0, times).SelectMany(_ => new[] { 0, 0, 1, 1, 2, 2 }).ToArray();

    private static LdInput[] Identical(int count, int times, params int[] positions) =>
        Enumerable.Range(0, count).Select(i => new LdInput($"V{i + 1}", positions[i], Balanced(times))).ToArray();

    #region CalculateLD

    /// <summary>
    /// Pairs of the fixture. RSquared = PLINK --r2; DPrime and HaplotypeRSquared = PLINK --r2 dprime / --ld;
    /// |D| = PLINK --r2 d (the sign follows the counted alleles). Missing calls are deleted pairwise.
    /// </summary>
    [TestCase(0, 1, -0.224074, 1.0, 1.0, 1.0)]
    [TestCase(0, 5, -0.0360861, 0.183912, 0.0422102, 0.0276443)]
    [TestCase(5, 7, 0.201995, 0.958746, 0.924211, 0.919195)]
    public void CalculateLD_UnphasedGenotypes_MatchesPlink(
        int i, int j, double d, double dPrime, double rSquared, double haplotypeRSquared)
    {
        var ld = Ld(Dosages(Fixture[i].Genotypes), Dosages(Fixture[j].Genotypes));

        Assert.Multiple(() =>
        {
            Assert.That(ld.D, Is.EqualTo(d).Within(1e-6));
            Assert.That(ld.DPrime, Is.EqualTo(dPrime).Within(1e-6));
            Assert.That(ld.RSquared, Is.EqualTo(rSquared).Within(1e-6));
            Assert.That(ld.HaplotypeRSquared, Is.EqualTo(haplotypeRSquared).Within(1e-6));
        });
    }

    /// <summary>
    /// Genotypes 0,0,1,1,2,2 at both loci: the heterozygotes are phased by maximum likelihood, so only
    /// haplotypes 00 and 11 exist: D = 0.25, D′ = 1, r² = 1 (PLINK --ld). The composite covariance / 2
    /// (1/3) exceeds D_max = 0.25 and is not D.
    /// </summary>
    [Test]
    public void CalculateLD_PerfectLd_DIsTheHaplotypeValue()
    {
        var ld = Ld(Balanced(1), Balanced(1));

        Assert.Multiple(() =>
        {
            Assert.That(ld.D, Is.EqualTo(0.25).Within(1e-12));
            Assert.That(ld.DPrime, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(ld.RSquared, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(ld.HaplotypeRSquared, Is.EqualTo(1.0).Within(1e-12));
        });
    }

    /// <summary>Balanced 3×3 design: independent loci.</summary>
    [Test]
    public void CalculateLD_IndependentLoci_AllStatisticsZero()
    {
        var ld = Ld([0, 0, 0, 1, 1, 1, 2, 2, 2], [0, 1, 2, 0, 1, 2, 0, 1, 2]);

        Assert.Multiple(() =>
        {
            Assert.That(ld.D, Is.EqualTo(0.0).Within(1e-12));
            Assert.That(ld.DPrime, Is.EqualTo(0.0).Within(1e-12));
            Assert.That(ld.RSquared, Is.EqualTo(0.0).Within(1e-12));
            Assert.That(ld.HaplotypeRSquared, Is.EqualTo(0.0).Within(1e-12));
        });
    }

    /// <summary>A monomorphic locus leaves every statistic undefined (scikit-allel: nan; PLINK --ld refuses).</summary>
    [TestCase(new[] { 0, 0, 0, 0 }, new[] { 0, 1, 2, 0 })]
    [TestCase(new[] { 1, 0, 2, 1 }, new[] { 2, 2, 2, 2 })]
    [TestCase(new[] { 1 }, new[] { 0 })]
    [TestCase(new int[0], new int[0])]
    [TestCase(new[] { -1, 1 }, new[] { 1, -1 })]
    public void CalculateLD_NoVariationOrNoData_IsUndefined(int[] first, int[] second)
    {
        var ld = Ld(first, second);

        Assert.Multiple(() =>
        {
            Assert.That(ld.D, Is.NaN);
            Assert.That(ld.DPrime, Is.NaN);
            Assert.That(ld.RSquared, Is.NaN);
            Assert.That(ld.HaplotypeRSquared, Is.NaN);
        });
    }

    /// <summary>
    /// Only double heterozygotes: the genotype correlation is undefined (no genotype variance), while the
    /// likelihood has two equal maxima with complete LD. PLINK --r2 dprime d: r² = 1, D′ = 1, D = −0.25.
    /// </summary>
    [Test]
    public void CalculateLD_OnlyDoubleHeterozygotes_PhasedSolutionIsCompleteLd()
    {
        var ld = Ld([1, 1, 1, 1], [1, 1, 1, 1]);

        Assert.Multiple(() =>
        {
            Assert.That(ld.RSquared, Is.NaN);
            Assert.That(ld.D, Is.EqualTo(-0.25).Within(1e-12));
            Assert.That(ld.DPrime, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(ld.HaplotypeRSquared, Is.EqualTo(1.0).Within(1e-12));
        });
    }

    /// <summary>Negative calls remove the individual from the pair.</summary>
    [Test]
    public void CalculateLD_MissingCalls_PairwiseDeletion()
    {
        var withMissing = Ld([0, 0, 1, 1, -1, 2, 2, 1, 0], [0, 1, 1, -1, 2, 2, 2, 0, 0]);
        var complete = Ld([0, 0, 1, 2, 2, 1, 0], [0, 1, 1, 2, 2, 0, 0]);

        Assert.That(withMissing, Is.EqualTo(complete));
    }

    [Test]
    public void CalculateLD_GenotypeAboveTwo_Throws() =>
        Assert.That(() => Ld([0, 3], [0, 1]), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());

    [Test]
    public void CalculateLD_PreservesVariantIdsAndDistance()
    {
        var ld = PopulationGeneticsAnalyzer.CalculateLD("Variant1", "Variant2", [(0, 0), (1, 1)], 5000);

        Assert.Multiple(() =>
        {
            Assert.That(ld.Variant1, Is.EqualTo("Variant1"));
            Assert.That(ld.Variant2, Is.EqualTo("Variant2"));
            Assert.That(ld.Distance, Is.EqualTo(5000));
        });
    }

    #endregion

    #region FindHaplotypeBlocks

    /// <summary>
    /// PLINK --blocks (defaults) calls s0–s4, s5–s7 and s9–s10 (the rare s8 is skipped); haplotype
    /// frequencies of the first two blocks from haplo.stats::haplo.em, those ≥ 0.01.
    /// </summary>
    [Test]
    public void FindHaplotypeBlocks_Fixture_MatchesPlinkBlocksAndHaploEm()
    {
        var blocks = Blocks(FixtureVariants().Reverse());

        Assert.That(blocks.Select(b => string.Join(" ", b.Variants)),
            Is.EqualTo(new[] { "s0 s1 s2 s3 s4", "s5 s6 s7", "s9 s10" }));
        Assert.Multiple(() =>
        {
            Assert.That((blocks[0].Start, blocks[0].End), Is.EqualTo((1000, 9000)));
            Assert.That(blocks[0].Haplotypes.Select(h => h.Haplotype), Is.EqualTo(new[] { "10000", "01010", "10111" }));
            Assert.That(blocks[0].Haplotypes.Select(h => h.Frequency),
                Is.EqualTo(new[] { 0.35, 0.3333333, 0.3166667 }).Within(1e-6));
            Assert.That(blocks[1].Haplotypes.Select(h => h.Haplotype), Is.EqualTo(new[] { "010", "000", "101" }));
            Assert.That(blocks[1].Haplotypes.Select(h => h.Frequency),
                Is.EqualTo(new[] { 0.3583333, 0.3330596, 0.291363 }).Within(1e-6));
        });
    }

    /// <summary>
    /// 12 variants of 45 founders (simulation seed 1155 of the PLINK cross-check) in which the pair s2/s4 has the genotype table
    /// [[0,0,0],[0,2,9],[0,6,27]]: its likelihood cubic has two roots, x = 0 (D' = 1) and the maximum x = h/2 (D = 0 to rounding).
    /// PLINK 1.90b7.2 <c>--blocks no-pheno-req</c> calls the single block s2 s3 s4 s5 s7 s8 s9; the orientation of the D' grid
    /// (and with it this pair's confidence bounds, (0, 42) against (3, 96)) depends on the rounding of D, which follows
    /// <c>em_phase_hethet</c> of plink_ld.c.
    /// </summary>
    [Test]
    public void FindHaplotypeBlocks_CubicWithTwoRoots_MatchesPlink()
    {
        var variants = Seed1155.Select((v, i) => new LdInput($"s{i}", v.Position, Dosages(v.Genotypes)));
        Assert.That(Blocks(variants).Select(b => string.Join(" ", b.Variants)), Is.EqualTo(new[] { "s2 s3 s4 s5 s7 s8 s9" }));
    }

    [Test]
    public void FindHaplotypeBlocks_FewerThanTwoVariants_ReturnsNoBlocks()
    {
        Assert.That(Blocks(Identical(1, 10, 100)), Is.Empty);
        Assert.That(Blocks([]), Is.Empty);
    }

    /// <summary>
    /// Identical genotypes have r² = 1 at any sample size, but with 6 individuals the D′ confidence interval
    /// is too wide for strong LD; with 18 it is not (PLINK --blocks).
    /// </summary>
    [Test]
    public void FindHaplotypeBlocks_UsesConfidenceBounds_NotPointEstimates()
    {
        Assert.That(Blocks(Identical(2, 1, 100, 200)), Is.Empty);

        var block = Blocks(Identical(2, 3, 100, 200)).Single();
        Assert.Multiple(() =>
        {
            Assert.That(block.Variants, Is.EqualTo(new[] { "V1", "V2" }));
            Assert.That(block.Haplotypes.Select(h => h.Haplotype), Is.EqualTo(new[] { "00", "11" }));
            Assert.That(block.Haplotypes.Select(h => h.Frequency), Is.EqualTo(new[] { 0.5, 0.5 }).Within(1e-9));
        });
    }

    /// <summary>2-variant blocks span at most 20 kb and 3-variant blocks at most 30 kb (PLINK --blocks).</summary>
    [TestCase(new[] { 1000, 21000 }, "V1 V2")]
    [TestCase(new[] { 1000, 21001 }, "")]
    [TestCase(new[] { 1000, 2000, 31000 }, "V1 V2 V3")]
    [TestCase(new[] { 1000, 2000, 31001 }, "V1 V2")]
    [TestCase(new[] { 1000, 2000, 3000, 100000 }, "V1 V2 V3 V4")]
    public void FindHaplotypeBlocks_SmallBlockSpanLimits(int[] positions, string expected)
    {
        var blocks = Blocks(Identical(positions.Length, 10, positions));

        Assert.That(string.Join("|", blocks.Select(b => string.Join(" ", b.Variants))), Is.EqualTo(expected));
    }

    [Test]
    public void FindHaplotypeBlocks_UnlinkedVariant_SeparatesBlocks()
    {
        int[] a = Enumerable.Range(0, 10).SelectMany(_ => new[] { 0, 0, 0, 1, 1, 1, 2, 2, 2 }).ToArray();
        int[] b = Enumerable.Range(0, 30).SelectMany(_ => new[] { 0, 1, 2 }).ToArray();
        var blocks = Blocks(
        [
            new LdInput("V1", 100, a), new LdInput("V2", 200, a), new LdInput("V3", 300, b),
            new LdInput("V4", 400, a), new LdInput("V5", 500, a),
        ]);

        Assert.That(blocks.Select(x => string.Join(" ", x.Variants)), Is.EqualTo(new[] { "V1 V2", "V4 V5" }));
    }

    [Test]
    public void FindHaplotypeBlocks_MaxSpanAndMinMafOptions()
    {
        var narrow = Blocks(FixtureVariants(), new() { MaxSpan = 4000 });
        var highMaf = Blocks(Identical(2, 10, 100, 200), new() { MinMaf = 0.5 });
        var tooHighMaf = Blocks(FixtureVariants().Skip(8).Take(1), new() { MinMaf = 0.05 });

        Assert.Multiple(() =>
        {
            Assert.That(narrow.All(b => b.End - b.Start <= 4000), Is.True);
            Assert.That(highMaf, Has.Count.EqualTo(1), "MAF 0.5 is not below the threshold");
            Assert.That(tooHighMaf, Is.Empty);
        });
    }

    /// <summary>
    /// 30 identical variants: too many compatible haplotype pairs (2^30) to enumerate, so loci are inserted
    /// one at a time; only the two haplotypes carried by the data remain.
    /// </summary>
    [Test]
    public void FindHaplotypeBlocks_LongBlock_HaplotypesByProgressiveInsertion()
    {
        var variants = Identical(30, 5, Enumerable.Range(1, 30).Select(i => i * 100).ToArray());

        var block = Blocks(variants).Single();

        Assert.Multiple(() =>
        {
            Assert.That(block.Variants, Has.Count.EqualTo(30));
            Assert.That(block.Haplotypes.Select(h => h.Haplotype),
                Is.EqualTo(new[] { new string('0', 30), new string('1', 30) }));
            Assert.That(block.Haplotypes.Select(h => h.Frequency), Is.EqualTo(new[] { 0.5, 0.5 }).Within(1e-9));
        });
    }

    [Test]
    public void FindHaplotypeBlocks_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => Blocks([new LdInput("a", 1, [0, 1]), new LdInput("b", 2, [0])]),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Blocks([new LdInput("a", 1, [0, 3])]), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => Blocks([], new() { MinMaf = 0.6 }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion

    #region Haplotype blocks: founders and chromosome X (PLINK 1.90b7.2 --blocks no-pheno-req)

    private static LdInput[] Dosages(int[] positions, params string[] rows) => rows
        .Select((row, i) => new LdInput($"s{i}", positions[i], row.Select(c => c == '.' ? -1 : c - '0').ToArray()))
        .ToArray();

    private static bool[] Flags(string flags) => flags.Select(c => c == '1').ToArray();

    private static string[] Members(IEnumerable<PopulationGeneticsAnalyzer.HaplotypeBlock> blocks) =>
        blocks.Select(b => string.Join('|', b.Variants)).ToArray();

    // Nine variants of chromosome 23 (rows), 37 individuals; PLINK .blocks.det with founders and male sexes.
    private static readonly string[] ChromosomeXRows =
    [
        "0102202.01001002120110000.20001221011", "2120020221221220102112222202221001111",
        "2120020221221220102212222202121001111", "0101202001001002120010000020101221112",
        "00022020.110100212.110001020101221112", "0000000000000010000000.00000..000000.",
        "0102.02001001002120.12000.20101201112", "0000000000100000001000000000000000000",
        "2120220221201222222111222222121021120"
    ];

    private static readonly int[] ChromosomeXPositions =
        [9950, 20909, 26096, 32747, 46142, 51797, 54116, 68729, 78435];

    private const string ChromosomeXFounders = "1111111011101111111100111011111011111";
    private const string ChromosomeXMales = "1000111000110111010001101110010110000";

    [Test]
    public void FindHaplotypeBlocks_ChromosomeXWithNonFounders_MatchesPlink()
    {
        var variants = Dosages(ChromosomeXPositions, ChromosomeXRows);
        var founders = Flags(ChromosomeXFounders);
        var males = Flags(ChromosomeXMales);

        var x = Blocks(variants, new() { Founders = founders, ChromosomeX = true, Males = males });
        var everyone = Blocks(variants, new() { ChromosomeX = true, Males = males });
        var diploid = Blocks(variants, new() { Founders = founders });

        Assert.Multiple(() =>
        {
            Assert.That(Members(x), Is.EqualTo(new[] { "s0|s1" }), "founders, hemizygous males");
            Assert.That(Members(everyone), Is.EqualTo(new[] { "s0|s1", "s2|s3|s4|s6" }), "PLINK with every sample a founder");
            Assert.That(Members(diploid), Is.EqualTo(new[] { "s0|s1", "s2|s3|s4|s6" }), "PLINK with the same data on an autosome");
        });
    }

    [Test]
    public void FindHaplotypeBlocks_AutosomeNonFounders_AreIgnored_MatchesPlink()
    {
        var variants = Dosages(
            [8117, 16056, 19610, 20778, 25760, 32039, 40087],
            "122221121121221222122122212", "201011212112002020121111112", "12222112112122122212212.212",
            "100001.01101001000100100010", "12212112112122122212212221.", "00000.000000000.000000.0000",
            "112121111121111220021112112");

        var founders = Blocks(variants, new() { Founders = Flags("101011110011001101001111101") });

        Assert.Multiple(() =>
        {
            Assert.That(Members(founders), Is.EqualTo(new[] { "s2|s3|s4" }));
            Assert.That(Members(Blocks(variants)), Is.EqualTo(new[] { "s0|s1|s2|s3|s4" }));
        });
    }

    // PLINK --ld s0 s1 on chrX: haplotypes "11" 0.5, "00" 0.473684, "10" 0.026316, "01" 0 (males counted once).
    [Test]
    public void FindHaplotypeBlocks_ChromosomeX_HemizygoteHaplotypesMatchPlinkLd()
    {
        static string Triple(string s) => s + s + s;
        var variants = Dosages(
            [100, 200], Triple("2222220000001111220022"), Triple("2222220000001111220020"));
        var males = Flags(Triple("0000000000000000111111"));

        var block = Blocks(variants, new() { ChromosomeX = true, Males = males }).Single();
        var frequencies = block.Haplotypes.ToDictionary(h => h.Haplotype, h => h.Frequency);

        Assert.Multiple(() =>
        {
            Assert.That(block.Variants, Is.EqualTo(new[] { "s0", "s1" }));
            Assert.That(frequencies["11"], Is.EqualTo(0.5).Within(5e-7));
            Assert.That(frequencies["00"], Is.EqualTo(0.473684).Within(5e-7));
            Assert.That(frequencies["10"], Is.EqualTo(0.026316).Within(5e-7));
        });
    }

    [Test]
    public void FindHaplotypeBlocks_SampleFlagsOfWrongLength_Throw()
    {
        var variants = Dosages([100, 200], "0120", "0120");

        Assert.Multiple(() =>
        {
            Assert.That(() => Blocks(variants, new() { Founders = [true] }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Blocks(variants, new() { ChromosomeX = true }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Blocks(variants, new() { ChromosomeX = true, Males = [true] }),
                NUnit.Framework.Throws.ArgumentException);
        });
    }

    #endregion
}
