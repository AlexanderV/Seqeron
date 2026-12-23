namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Tests for Hardy-Weinberg Equilibrium testing.
/// Test Unit: POP-HW-001
/// </summary>
/// <remarks>
/// Evidence Sources:
/// - Wikipedia: Hardy-Weinberg principle (https://en.wikipedia.org/wiki/Hardy-Weinberg_principle)
/// - Ford (1971): Ecological Genetics - Scarlet tiger moth dataset
/// - Hardy (1908), Weinberg (1908): Original formulation
/// </remarks>
[TestFixture]
public class PopulationGeneticsAnalyzer_HardyWeinberg_Tests
{
    private const double Tolerance = 0.01;
    private const double ChiSquareCriticalValue_Alpha05_Df1 = 3.841;

    #region Published Dataset Tests (Evidence-Based)

    /// <summary>
    /// HW-M01: Ford's Scarlet Tiger Moth data from Wikipedia.
    /// Source: Ford (1971) Ecological Genetics, cited in Wikipedia HWE article.
    /// Observed: AA=1469, Aa=138, aa=5, n=1612
    /// Expected χ² ≈ 0.83, population IS in HWE.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_FordsMothData_IsInEquilibrium()
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "FORD_MOTH",
            observedAA: 1469,
            observedAa: 138,
            observedaa: 5);

        Assert.Multiple(() =>
        {
            // Verify chi-square: exact = 0.8309 (Wikipedia rounds to 0.83)
            Assert.That(result.ChiSquare, Is.EqualTo(0.8309).Within(0.01),
                "Chi-square should be approximately 0.8309 for Ford's data");

            // Verify equilibrium decision
            Assert.That(result.InEquilibrium, Is.True,
                "Ford's moth data should be in Hardy-Weinberg equilibrium");

            // Verify expected counts (Wikipedia: E_AA≈1467.4, E_Aa≈141.2, E_aa≈3.4)
            Assert.That(result.ExpectedAA, Is.EqualTo(1467.40).Within(0.1),
                "Expected AA count should be approximately 1467.40");
            Assert.That(result.ExpectedAa, Is.EqualTo(141.21).Within(0.1),
                "Expected Aa count should be approximately 141.21");
            Assert.That(result.Expectedaa, Is.EqualTo(3.40).Within(0.1),
                "Expected aa count should be approximately 3.40");

            // P-value should be > 0.05 (well above threshold)
            Assert.That(result.PValue, Is.GreaterThan(0.05),
                "P-value should exceed 0.05 significance level");
        });
    }

    /// <summary>
    /// HW-M02: Perfect Hardy-Weinberg equilibrium with p=0.5.
    /// When observed genotype counts exactly match expected frequencies.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_PerfectEquilibrium_ChiSquareNearZero()
    {
        // For p=0.5, n=100: E(AA)=25, E(Aa)=50, E(aa)=25
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "PERFECT_HWE",
            observedAA: 25,
            observedAa: 50,
            observedaa: 25);

        Assert.Multiple(() =>
        {
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance),
                "Chi-square should be zero for perfect HWE");
            Assert.That(result.InEquilibrium, Is.True,
                "Perfect HWE should report equilibrium");
            Assert.That(result.ExpectedAA, Is.EqualTo(25).Within(Tolerance));
            Assert.That(result.ExpectedAa, Is.EqualTo(50).Within(Tolerance));
            Assert.That(result.Expectedaa, Is.EqualTo(25).Within(Tolerance));
        });
    }

    #endregion

    #region Deviation Detection Tests

    /// <summary>
    /// HW-M03: Excess heterozygotes pattern.
    /// Source: Wikipedia - deviation from HWE example.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_ExcessHeterozygotes_DeviatesFromEquilibrium()
    {
        // Observed: AA=10, Aa=80, aa=10, n=100, p=0.5
        // Expected: AA=25, Aa=50, aa=25
        // χ² = (10-25)²/25 + (80-50)²/50 + (10-25)²/25 = 9 + 18 + 9 = 36
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "EXCESS_HET",
            observedAA: 10,
            observedAa: 80,
            observedaa: 10);

        Assert.Multiple(() =>
        {
            Assert.That(result.ChiSquare, Is.EqualTo(36.0).Within(0.01),
                "Chi-square should be exactly 36: (10-25)²/25 + (80-50)²/50 + (10-25)²/25 = 9+18+9");
            Assert.That(result.ChiSquare, Is.GreaterThan(ChiSquareCriticalValue_Alpha05_Df1),
                "Chi-square should exceed critical value for excess heterozygotes");
            Assert.That(result.InEquilibrium, Is.False,
                "Excess heterozygotes should deviate from HWE");
            Assert.That(result.PValue, Is.LessThan(0.05),
                "P-value should be less than 0.05");
        });
    }

    /// <summary>
    /// HW-M04: All heterozygotes - extreme deviation.
    /// This is biologically implausible under random mating.
    /// p = (0 + 100) / 200 = 0.5, q = 0.5
    /// E(AA) = 25, E(Aa) = 50, E(aa) = 25
    /// χ² = (0-25)²/25 + (100-50)²/50 + (0-25)²/25 = 25 + 50 + 25 = 100
    /// </summary>
    [Test]
    public void TestHardyWeinberg_AllHeterozygotes_SignificantDeviation()
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "ALL_HET",
            observedAA: 0,
            observedAa: 100,
            observedaa: 0);

        Assert.Multiple(() =>
        {
            Assert.That(result.ChiSquare, Is.EqualTo(100.0).Within(0.01),
                "Chi-square should be exactly 100 for all-heterozygote case");
            Assert.That(result.InEquilibrium, Is.False,
                "All heterozygotes cannot be in HWE");
            Assert.That(result.PValue, Is.LessThan(0.05),
                "P-value should be far below 0.05");
            Assert.That(result.ExpectedAA, Is.EqualTo(25.0).Within(Tolerance),
                "E(AA) = 0.5² × 100 = 25");
            Assert.That(result.ExpectedAa, Is.EqualTo(50.0).Within(Tolerance),
                "E(Aa) = 2×0.5×0.5 × 100 = 50");
            Assert.That(result.Expectedaa, Is.EqualTo(25.0).Within(Tolerance),
                "E(aa) = 0.5² × 100 = 25");
        });
    }

    /// <summary>
    /// HW-M05: Deficit of heterozygotes - inbreeding pattern.
    /// p = (2×45 + 10) / 200 = 0.5, q = 0.5
    /// E(AA) = 25, E(Aa) = 50, E(aa) = 25
    /// χ² = (45-25)²/25 + (10-50)²/50 + (45-25)²/25 = 16 + 32 + 16 = 64
    /// </summary>
    [Test]
    public void TestHardyWeinberg_DeficitHeterozygotes_InbreedingPattern()
    {
        // p = 0.5, Expected: AA=25, Aa=50, aa=25
        // Observed: AA=45, Aa=10, aa=45 (excess homozygotes)
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "DEFICIT_HET",
            observedAA: 45,
            observedAa: 10,
            observedaa: 45);

        Assert.Multiple(() =>
        {
            Assert.That(result.ChiSquare, Is.EqualTo(64.0).Within(0.01),
                "Chi-square should be exactly 64 for deficit heterozygotes");
            Assert.That(result.InEquilibrium, Is.False,
                "Inbreeding pattern should deviate from HWE");
            Assert.That(result.PValue, Is.LessThan(0.05),
                "P-value should be far below 0.05");
            Assert.That(result.ExpectedAA, Is.EqualTo(25.0).Within(Tolerance),
                "E(AA) = 0.5² × 100 = 25");
            Assert.That(result.ExpectedAa, Is.EqualTo(50.0).Within(Tolerance),
                "E(Aa) = 2×0.5×0.5 × 100 = 50");
            Assert.That(result.Expectedaa, Is.EqualTo(25.0).Within(Tolerance),
                "E(aa) = 0.5² × 100 = 25");
        });
    }

    #endregion

    #region Expected Count Verification Tests

    /// <summary>
    /// HW-M06: Fixed major allele (all AA).
    /// p = 1.0, q = 0.0
    /// </summary>
    [Test]
    public void TestHardyWeinberg_FixedMajorAllele_ExpectedCountsCorrect()
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "FIXED_MAJOR",
            observedAA: 100,
            observedAa: 0,
            observedaa: 0);

        Assert.Multiple(() =>
        {
            // p = 1.0: Expected = (100, 0, 0)
            Assert.That(result.ExpectedAA, Is.EqualTo(100).Within(Tolerance),
                "E(AA) should be 100 when p=1.0");
            Assert.That(result.ExpectedAa, Is.EqualTo(0).Within(Tolerance),
                "E(Aa) should be 0 when p=1.0");
            Assert.That(result.Expectedaa, Is.EqualTo(0).Within(Tolerance),
                "E(aa) should be 0 when p=1.0");
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance),
                "Chi-square should be 0 when observed equals expected");
            Assert.That(result.InEquilibrium, Is.True,
                "Fixed allele should be in equilibrium");
        });
    }

    /// <summary>
    /// HW-M07: Fixed minor allele (all aa).
    /// p = 0.0, q = 1.0
    /// </summary>
    [Test]
    public void TestHardyWeinberg_FixedMinorAllele_ExpectedCountsCorrect()
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "FIXED_MINOR",
            observedAA: 0,
            observedAa: 0,
            observedaa: 100);

        Assert.Multiple(() =>
        {
            Assert.That(result.ExpectedAA, Is.EqualTo(0).Within(Tolerance));
            Assert.That(result.ExpectedAa, Is.EqualTo(0).Within(Tolerance));
            Assert.That(result.Expectedaa, Is.EqualTo(100).Within(Tolerance));
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance));
            Assert.That(result.InEquilibrium, Is.True);
        });
    }

    /// <summary>
    /// HW-M08: Verify expected counts follow HWE formulas.
    /// Using p=0.6 (from genotype counts 36, 48, 16).
    /// </summary>
    [Test]
    public void TestHardyWeinberg_VerifyExpectedCountFormulas()
    {
        // Observed: AA=36, Aa=48, aa=16, n=100
        // p = (2*36 + 48) / 200 = 120/200 = 0.6
        // q = 0.4
        // E(AA) = 0.36 * 100 = 36
        // E(Aa) = 0.48 * 100 = 48
        // E(aa) = 0.16 * 100 = 16
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "P60_Q40",
            observedAA: 36,
            observedAa: 48,
            observedaa: 16);

        const double p = 0.6;
        const double q = 0.4;
        const int n = 100;

        Assert.Multiple(() =>
        {
            Assert.That(result.ExpectedAA, Is.EqualTo(p * p * n).Within(Tolerance),
                "E(AA) should equal p² × n");
            Assert.That(result.ExpectedAa, Is.EqualTo(2 * p * q * n).Within(Tolerance),
                "E(Aa) should equal 2pq × n");
            Assert.That(result.Expectedaa, Is.EqualTo(q * q * n).Within(Tolerance),
                "E(aa) should equal q² × n");
        });
    }

    #endregion

    #region Edge Case Tests

    /// <summary>
    /// HW-M09: Zero samples edge case.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_ZeroSamples_ReturnsEquilibrium()
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "ZERO_SAMPLES",
            observedAA: 0,
            observedAa: 0,
            observedaa: 0);

        Assert.Multiple(() =>
        {
            Assert.That(result.InEquilibrium, Is.True,
                "Zero samples should return equilibrium (no evidence against)");
            Assert.That(result.PValue, Is.EqualTo(1),
                "P-value should be 1 for zero samples");
            Assert.That(result.ChiSquare, Is.EqualTo(0),
                "Chi-square should be 0 for zero samples");
        });
    }

    /// <summary>
    /// HW-M10: Single sample - minimum valid input.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_SingleSample_ReturnsValidResult()
    {
        // AA=1, Aa=0, aa=0 → p=1.0, q=0.0
        // E(AA)=1, E(Aa)=0, E(aa)=0; Observed=Expected → χ²=0, PValue=1
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "SINGLE",
            observedAA: 1,
            observedAa: 0,
            observedaa: 0);

        Assert.Multiple(() =>
        {
            Assert.That(result.ObservedAA, Is.EqualTo(1));
            Assert.That(result.ExpectedAA, Is.EqualTo(1).Within(Tolerance));
            Assert.That(result.ExpectedAa, Is.EqualTo(0).Within(Tolerance));
            Assert.That(result.Expectedaa, Is.EqualTo(0).Within(Tolerance));
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance),
                "Chi-square should be 0 when observed equals expected");
            Assert.That(result.PValue, Is.EqualTo(1).Within(Tolerance),
                "P-value should be 1 when χ²=0");
            Assert.That(result.InEquilibrium, Is.True,
                "Single monomorphic sample should be in equilibrium");
        });
    }

    /// <summary>
    /// HW-M11: VariantId is preserved in result.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_VariantIdPreserved()
    {
        const string testId = "rs12345";

        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: testId,
            observedAA: 50,
            observedAa: 40,
            observedaa: 10);

        Assert.That(result.VariantId, Is.EqualTo(testId),
            "VariantId should be preserved in result");
    }

    #endregion

    #region Invariant Tests

    /// <summary>
    /// HW-M12: Chi-square is always non-negative.
    /// </summary>
    [TestCase(10, 80, 10)]
    [TestCase(25, 50, 25)]
    [TestCase(100, 0, 0)]
    [TestCase(0, 100, 0)]
    [TestCase(45, 10, 45)]
    [TestCase(1, 1, 1)]
    public void TestHardyWeinberg_ChiSquareNonNegative(int observedAA, int observedAa, int observedaa)
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg("INV_TEST", observedAA, observedAa, observedaa);

        Assert.That(result.ChiSquare, Is.GreaterThanOrEqualTo(0),
            "Chi-square must always be non-negative");
    }

    /// <summary>
    /// HW-M13: P-value is in valid probability range [0, 1].
    /// </summary>
    [TestCase(10, 80, 10)]
    [TestCase(25, 50, 25)]
    [TestCase(100, 0, 0)]
    [TestCase(0, 100, 0)]
    [TestCase(45, 10, 45)]
    public void TestHardyWeinberg_PValueInValidRange(int observedAA, int observedAa, int observedaa)
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg("PVAL_TEST", observedAA, observedAa, observedaa);

        Assert.That(result.PValue, Is.InRange(0, 1),
            "P-value must be in [0, 1]");
    }

    /// <summary>
    /// HW-M14: InEquilibrium is consistent with PValue and significance level.
    /// </summary>
    [TestCase(25, 50, 25, 0.05)]   // Perfect HWE: p=1.0, InEquilibrium=true
    [TestCase(10, 80, 10, 0.05)]   // Excess heterozygotes: p≈0, InEquilibrium=false
    [TestCase(10, 80, 10, 0.001)]  // Even stricter α, still fails
    [TestCase(46, 49, 5, 0.05)]    // Borderline: p≈0.075, InEquilibrium=true
    [TestCase(46, 49, 5, 0.10)]    // Borderline: p≈0.075, InEquilibrium=false
    public void TestHardyWeinberg_EquilibriumConsistentWithPValue(
        int observedAA, int observedAa, int observedaa, double significance)
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "CONSIST_TEST", observedAA, observedAa, observedaa, significance);

        // Invariant: InEquilibrium should be true iff PValue >= significance
        bool expectedFromPValue = result.PValue >= significance;
        Assert.That(result.InEquilibrium, Is.EqualTo(expectedFromPValue),
            $"InEquilibrium should equal (PValue >= significance). PValue={result.PValue}, sig={significance}");
    }

    /// <summary>
    /// HW-M15: Expected counts sum to total sample size.
    /// </summary>
    [TestCase(36, 48, 16)]
    [TestCase(100, 100, 100)]
    [TestCase(1, 2, 3)]
    public void TestHardyWeinberg_ExpectedCountsSumToN(int observedAA, int observedAa, int observedaa)
    {
        int n = observedAA + observedAa + observedaa;
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg("SUM_TEST", observedAA, observedAa, observedaa);

        double expectedSum = result.ExpectedAA + result.ExpectedAa + result.Expectedaa;
        Assert.That(expectedSum, Is.EqualTo(n).Within(Tolerance),
            "Expected counts must sum to total sample size");
    }

    #endregion

    #region Significance Level Tests

    /// <summary>
    /// HW-M16: Custom significance level is respected.
    /// Uses borderline data (46,49,5) where χ²≈3.17, p-value≈0.075.
    /// At α=0.01: p-value (0.075) ≥ 0.01 → InEquilibrium = true
    /// At α=0.10: p-value (0.075) < 0.10 → InEquilibrium = false
    /// </summary>
    [Test]
    public void TestHardyWeinberg_CustomSignificanceLevel()
    {
        var resultAt01 = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "SIG_TEST", 46, 49, 5, significanceLevel: 0.01);
        var resultAt10 = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "SIG_TEST", 46, 49, 5, significanceLevel: 0.10);

        Assert.Multiple(() =>
        {
            // P-value should be identical for same data regardless of significance level
            Assert.That(resultAt01.PValue, Is.EqualTo(resultAt10.PValue).Within(Tolerance),
                "P-value should be same regardless of significance level");

            // P-value should be between 0.01 and 0.10 (verified from χ²≈3.17)
            Assert.That(resultAt01.PValue, Is.GreaterThan(0.01).And.LessThan(0.10),
                "P-value must fall between the two significance levels for this test to be meaningful");

            // At α=0.01: fail to reject H₀
            Assert.That(resultAt01.InEquilibrium, Is.True,
                "At α=0.01, borderline case should be in equilibrium");

            // At α=0.10: reject H₀
            Assert.That(resultAt10.InEquilibrium, Is.False,
                "At α=0.10, borderline case should NOT be in equilibrium");
        });
    }

    /// <summary>
    /// HW-M17: Default significance level is 0.05.
    /// Uses borderline data (46,49,5) where p-value≈0.075, which is >0.05.
    /// Both default and explicit α=0.05 should yield InEquilibrium=true.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_DefaultSignificanceIs005()
    {
        // p-value ≈ 0.075 for this data → InEquilibrium=true at α=0.05
        var resultDefault = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "DEFAULT_SIG", 46, 49, 5);
        var resultExplicit = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "EXPLICIT_SIG", 46, 49, 5, significanceLevel: 0.05);

        Assert.Multiple(() =>
        {
            Assert.That(resultDefault.InEquilibrium, Is.EqualTo(resultExplicit.InEquilibrium),
                "Default significance should be 0.05");
            Assert.That(resultDefault.ChiSquare, Is.EqualTo(resultExplicit.ChiSquare).Within(Tolerance),
                "Chi-square should be identical");
            Assert.That(resultDefault.PValue, Is.EqualTo(resultExplicit.PValue).Within(Tolerance),
                "P-value should be identical");

            // Verify this is a non-trivial case: p-value is between 0.05 and 0.10
            Assert.That(resultDefault.PValue, Is.GreaterThan(0.05).And.LessThan(0.10),
                "Test data should produce a p-value between 0.05 and 0.10 to be meaningful");
            Assert.That(resultDefault.InEquilibrium, Is.True,
                "With default α=0.05 and p-value>0.05, should be in equilibrium");
        });
    }

    #endregion

    #region SHOULD Tests

    /// <summary>
    /// HW-S01: Large sample size for numerical stability.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_LargeSample_NumericallyStable()
    {
        // n = 10000, perfect HWE with p = 0.5
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "LARGE_SAMPLE",
            observedAA: 2500,
            observedAa: 5000,
            observedaa: 2500);

        Assert.Multiple(() =>
        {
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance));
            Assert.That(result.InEquilibrium, Is.True);
            Assert.That(double.IsFinite(result.PValue), Is.True,
                "P-value should be finite for large samples");
        });
    }

    /// <summary>
    /// HW-S02: Various allele frequencies — data chosen such that observed = expected.
    /// All are perfect HWE: genotype counts exactly equal p², 2pq, q² × n.
    /// </summary>
    [TestCase(81, 18, 1, 0.9)]   // p = 0.9: E=(81,18,1) = Observed
    [TestCase(49, 42, 9, 0.7)]   // p = 0.7: E=(49,42,9) = Observed
    [TestCase(9, 42, 49, 0.3)]   // p = 0.3: E=(9,42,49) = Observed
    [TestCase(1, 18, 81, 0.1)]   // p = 0.1: E=(1,18,81) = Observed
    public void TestHardyWeinberg_VariousAlleleFrequencies_CorrectExpected(
        int observedAA, int observedAa, int observedaa, double expectedP)
    {
        int n = observedAA + observedAa + observedaa;
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg("FREQ_TEST", observedAA, observedAa, observedaa);

        double q = 1 - expectedP;
        Assert.Multiple(() =>
        {
            Assert.That(result.ExpectedAA, Is.EqualTo(expectedP * expectedP * n).Within(Tolerance),
                $"E(AA) should equal {expectedP}² × {n}");
            Assert.That(result.ExpectedAa, Is.EqualTo(2 * expectedP * q * n).Within(Tolerance),
                $"E(Aa) should equal 2×{expectedP}×{q}×{n}");
            Assert.That(result.Expectedaa, Is.EqualTo(q * q * n).Within(Tolerance),
                $"E(aa) should equal {q}² × {n}");

            // These are perfect HWE cases (observed = expected), so χ² should be 0
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance),
                "Chi-square should be 0 when observed counts exactly match HWE expectations");
            Assert.That(result.InEquilibrium, Is.True,
                "Perfect HWE data should report equilibrium");
        });
    }

    /// <summary>
    /// HW-S03: Borderline significance - decision boundary testing.
    /// Data: AA=46, Aa=49, aa=5, n=100, p=0.705
    /// χ² ≈ 3.17, p-value ≈ 0.075
    /// At α=0.05: p-value (0.075) ≥ 0.05 → InEquilibrium = true
    /// At α=0.10: p-value (0.075) &lt; 0.10 → InEquilibrium = false
    /// Source: Computed from HWE formulas per Wikipedia.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_BorderlineSignificance_DecisionDependsOnAlpha()
    {
        // χ² ≈ 3.17, p-value ≈ 0.075 — between α=0.05 and α=0.10
        var resultAt05 = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "BORDERLINE",
            observedAA: 46,
            observedAa: 49,
            observedaa: 5,
            significanceLevel: 0.05);

        var resultAt10 = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "BORDERLINE",
            observedAA: 46,
            observedAa: 49,
            observedaa: 5,
            significanceLevel: 0.10);

        Assert.Multiple(() =>
        {
            // Chi-square should be between critical values for α=0.10 (2.706) and α=0.05 (3.841)
            Assert.That(resultAt05.ChiSquare, Is.GreaterThan(2.706).And.LessThan(3.841),
                "Chi-square should be between α=0.10 and α=0.05 critical values");

            // Same p-value regardless of significance level
            Assert.That(resultAt05.PValue, Is.EqualTo(resultAt10.PValue).Within(Tolerance),
                "P-value should be identical for same data");

            // P-value should be between 0.05 and 0.10
            Assert.That(resultAt05.PValue, Is.GreaterThan(0.05).And.LessThan(0.10),
                "P-value should fall between the two significance levels");

            // At α=0.05: fail to reject H₀ (in equilibrium)
            Assert.That(resultAt05.InEquilibrium, Is.True,
                "At α=0.05, borderline case should be in equilibrium");

            // At α=0.10: reject H₀ (not in equilibrium)
            Assert.That(resultAt10.InEquilibrium, Is.False,
                "At α=0.10, borderline case should NOT be in equilibrium");
        });
    }

    #endregion

    #region COULD Tests

    /// <summary>
    /// HW-C01: Symmetric genotypes produce the same χ² and p-value.
    /// Swapping AA↔aa relabels alleles (A↔a) but does not change the HWE test.
    /// This follows from the symmetry of p²+2pq+q² under p↔q.
    /// </summary>
    [TestCase(70, 25, 5)]
    [TestCase(10, 80, 10)]
    [TestCase(40, 45, 15)]
    public void TestHardyWeinberg_SymmetricGenotypes_SameChiSquareAndPValue(
        int observedAA, int observedAa, int observedaa)
    {
        var original = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "SYM_ORIG", observedAA, observedAa, observedaa);
        var swapped = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "SYM_SWAP", observedaa, observedAa, observedAA);

        Assert.Multiple(() =>
        {
            Assert.That(swapped.ChiSquare, Is.EqualTo(original.ChiSquare).Within(Tolerance),
                "Chi-square should be identical when AA and aa are swapped");
            Assert.That(swapped.PValue, Is.EqualTo(original.PValue).Within(Tolerance),
                "P-value should be identical when AA and aa are swapped");
            Assert.That(swapped.InEquilibrium, Is.EqualTo(original.InEquilibrium),
                "Equilibrium decision should be identical when AA and aa are swapped");

            // Expected counts should be swapped: E(AA)↔E(aa), E(Aa) unchanged
            Assert.That(swapped.ExpectedAA, Is.EqualTo(original.Expectedaa).Within(Tolerance),
                "Swapped E(AA) should equal original E(aa)");
            Assert.That(swapped.Expectedaa, Is.EqualTo(original.ExpectedAA).Within(Tolerance),
                "Swapped E(aa) should equal original E(AA)");
            Assert.That(swapped.ExpectedAa, Is.EqualTo(original.ExpectedAa).Within(Tolerance),
                "E(Aa) should be unchanged under allele relabeling");
        });
    }

    /// <summary>
    /// HW-C02: Extreme frequency (p=0.99) with large n.
    /// Rare variants should be handled correctly without numerical issues.
    /// n=10000, p=0.99: E(AA)=9801, E(Aa)=198, E(aa)=1.
    /// Observed = Expected → χ²=0.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_ExtremeFrequency_RareVariantStable()
    {
        // p = (2*9801 + 198) / 20000 = 19800/20000 = 0.99
        // E(AA) = 0.99² × 10000 = 9801
        // E(Aa) = 2×0.99×0.01 × 10000 = 198
        // E(aa) = 0.01² × 10000 = 1
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            variantId: "RARE_VARIANT",
            observedAA: 9801,
            observedAa: 198,
            observedaa: 1);

        Assert.Multiple(() =>
        {
            Assert.That(result.ExpectedAA, Is.EqualTo(9801.0).Within(Tolerance),
                "E(AA) = 0.99² × 10000 = 9801");
            Assert.That(result.ExpectedAa, Is.EqualTo(198.0).Within(Tolerance),
                "E(Aa) = 2×0.99×0.01 × 10000 = 198");
            Assert.That(result.Expectedaa, Is.EqualTo(1.0).Within(Tolerance),
                "E(aa) = 0.01² × 10000 = 1");
            Assert.That(result.ChiSquare, Is.EqualTo(0).Within(Tolerance),
                "Chi-square should be 0 for perfect HWE");
            Assert.That(result.InEquilibrium, Is.True,
                "Perfect HWE should report equilibrium");
            Assert.That(double.IsFinite(result.PValue), Is.True,
                "P-value should be finite even with extreme allele frequency");
        });
    }

    #endregion

    #region P-value tail, exact test, input validation

    /// <summary>
    /// HW-M18: the χ²(1) upper tail is computed directly (not as 1 − CDF).
    /// Reference: scipy.stats.chi2.sf(x, 1), SciPy 1.18.1 (x = 100 gives 1.5e-23, not 0).
    /// </summary>
    [TestCase(1469, 138, 5, 0.3619984934750926)]
    [TestCase(46, 49, 5, 0.07503308464166027)]
    [TestCase(10, 80, 10, 1.9731752900753933e-09)]
    [TestCase(57, 14, 50, 3.014593522131853e-17)]
    [TestCase(0, 100, 0, 1.5239706048320995e-23)]
    public void TestHardyWeinberg_ChiSquarePValue_MatchesScipySurvivalFunction(int aa, int ab, int bb, double expected)
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg("v", aa, ab, bb);

        Assert.That(result.PValue, Is.EqualTo(expected).Within(expected * 1e-10));
    }

    /// <summary>
    /// HW-M19/M20: exact and mid-p values (Wigginton et al. 2005).
    /// Reference: PLINK 1.9 <c>--hardy</c> / <c>--hardy midp</c> (same digits to the 4 it prints) and an exact
    /// rational-arithmetic enumeration in Python (values below). (3,2,1) and (2,4,0) have two tied most
    /// probable configurations, so mid-p subtracts half of both.
    /// </summary>
    [TestCase(1469, 138, 5, 0.38251866746268326, 0.3181306516737047)]
    [TestCase(10, 80, 10, 2.1122455998432185e-09, 1.4511896882790715e-09)]
    [TestCase(0, 100, 0, 1.51139082730558e-29, 8.114066226818625e-30)]
    [TestCase(57, 14, 50, 5.562047311095335e-19, 3.0108546124527274e-19)]
    [TestCase(46, 49, 5, 0.09570899752040483, 0.07387909984970976)]
    [TestCase(3, 4, 0, 1.0, 0.7202797202797203)]
    [TestCase(3, 2, 1, 1.0, 0.5151515151515151)]
    [TestCase(2, 4, 0, 1.0, 0.5151515151515151)]
    [TestCase(0, 1, 0, 1.0, 0.5)]
    [TestCase(100, 0, 0, 1.0, 0.5)]
    [TestCase(0, 0, 0, 1.0, 0.5)]
    public void TestHardyWeinberg_ExactAndMidP_MatchPlinkAndRationalEnumeration(
        int aa, int ab, int bb, double exact, double midP)
    {
        var e = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "v", aa, ab, bb, method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact);
        var m = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "v", aa, ab, bb, method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.ExactMidP);
        var swapped = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "v", bb, ab, aa, method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact);
        var chi = PopulationGeneticsAnalyzer.TestHardyWeinberg("v", aa, ab, bb);

        Assert.Multiple(() =>
        {
            Assert.That(e.PValue, Is.EqualTo(exact).Within(exact * 1e-10));
            Assert.That(m.PValue, Is.EqualTo(midP).Within(midP * 1e-10));
            Assert.That(swapped.PValue, Is.EqualTo(e.PValue), "allele labels do not matter");
            Assert.That(e.ChiSquare, Is.EqualTo(chi.ChiSquare), "the statistic does not depend on the method");
            Assert.That(e.InEquilibrium, Is.EqualTo(exact >= 0.05));
        });
    }

    /// <summary>
    /// HW-M21: large samples (no factorials, no overflow). Reference: PLINK 1.9 (4 significant digits).
    /// </summary>
    [TestCase(250000, 500000, 250000, 1.0, 5e-4)]
    [TestCase(1000000, 3, 2, 2.625e-11, 2e-14)]
    [TestCase(10, 3, 999999, 1.132e-51, 1e-54)]
    [TestCase(400000, 200000, 100000, 0.0, 0.0)]
    public void TestHardyWeinberg_Exact_LargeSample_MatchesPlink(int aa, int ab, int bb, double expected, double tolerance)
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg(
            "v", aa, ab, bb, method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact);

        Assert.That(result.PValue, Is.EqualTo(expected).Within(tolerance));
    }

    /// <summary>
    /// HW-M22: negative counts are rejected (as in Wigginton et al.'s SNPHWE code), as are a
    /// significance level outside [0, 1] and an undefined method.
    /// </summary>
    [Test]
    public void TestHardyWeinberg_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinberg("v", -1, 2, 3));
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 1, -2, 3));
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 1, 2, -3));
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 1, 2, 3, double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 1, 2, 3, 1.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinberg(
                    "v", 1, 2, 3, method: (PopulationGeneticsAnalyzer.HardyWeinbergMethod)7));
        });
    }

    /// <summary>
    /// HW-S04: genotype counts whose sum exceeds <see cref="int.MaxValue"/> do not overflow (exact 1:2:1 proportions).
    /// </summary>
    [Test]
    public void TestHardyWeinberg_SampleSizeAboveInt32_DoesNotOverflow()
    {
        var result = PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 1_000_000_000, 2_000_000_000, 1_000_000_000);

        Assert.Multiple(() =>
        {
            Assert.That(result.ExpectedAa, Is.EqualTo(2e9));
            Assert.That(result.ChiSquare, Is.EqualTo(0));
            Assert.That(result.PValue, Is.EqualTo(1));
        });
    }

    #endregion

    #region X-chromosome test (Graffelman & Weir 2016)

    // Oracle: CRAN HardyWeinberg 1.7.9 HWExact(x.linked=TRUE) (selome and midp) and
    // HWChisq(x.linked=TRUE, cc=0), x = c(A, B, AA, AB, BB).
    [TestCase(399, 205, 230, 314, 97, 0.04912510254933879, 0.04905842852647893, 5.97700871375037, 0.05036270505584301)]
    [TestCase(10, 0, 0, 0, 30, 2.5207678232969033e-12, 1.2603839116484517e-12, 70.83333333333334, 4.1565891464466607e-16)]
    [TestCase(200, 100, 200, 100, 50, 8.494167956332308e-08, 8.467362233421133e-08, 32.21574344023323, 1.0102763737946323e-07)]
    [TestCase(510, 490, 260, 480, 260, 0.3864246653594572, 0.38612405483564993, 1.870378597859806, 0.3925115564808116)]
    [TestCase(30, 970, 5, 90, 905, 0.00666610842221156, 0.006579120910154547, 10.199807318215383, 0.006097333959814533)]
    public void TestHardyWeinbergXLinked_MatchesRHardyWeinberg(
        int mA, int mB, int aa, int ab, int bb, double exact, double midp, double chiSquare, double chiSquareP)
    {
        var e = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", mA, mB, aa, ab, bb);
        var m = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", mA, mB, aa, ab, bb,
            method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.ExactMidP);
        var c = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", mA, mB, aa, ab, bb,
            method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.ChiSquare);

        Assert.Multiple(() =>
        {
            Assert.That(e.PValue, Is.EqualTo(exact).Within(1e-9 * exact));
            Assert.That(m.PValue, Is.EqualTo(midp).Within(1e-9 * midp));
            Assert.That(c.ChiSquare, Is.EqualTo(chiSquare).Within(1e-9 * chiSquare));
            Assert.That(c.PValue, Is.EqualTo(chiSquareP).Within(1e-9 * chiSquareP));
            Assert.That(e.InEquilibrium, Is.EqualTo(exact >= 0.05));
        });
    }

    // Independent check: enumeration of every (male A count, female heterozygotes) table with exact
    // rational probabilities (BigInteger), for all data sets with 4 males and 5 females.
    [Test]
    public void TestHardyWeinbergXLinked_MatchesFullEnumeration()
    {
        static System.Numerics.BigInteger F(int k) =>
            Enumerable.Range(1, k).Aggregate(System.Numerics.BigInteger.One, (a, b) => a * b);

        const int males = 4, females = 5;
        for (int mA = 0; mA <= males; mA++)
        for (int aa = 0; aa <= females; aa++)
        for (int ab = 0; ab <= females - aa; ab++)
        {
            int bb = females - aa - ab;
            int nA = mA + 2 * aa + ab, nB = males + 2 * females - nA;

            // Weights 2^h / (mA! mB! fAA! h! fBB!) scaled to integers.
            var scale = F(males) * F(males) * F(females) * F(females) * F(females);
            var weights = new List<(int M, int H, System.Numerics.BigInteger W)>();
            for (int m = 0; m <= Math.Min(males, nA); m++)
                for (int h = 0; h <= females; h++)
                {
                    int rest = nA - m - h;
                    if (rest < 0 || rest % 2 != 0 || rest / 2 + h > females)
                        continue;
                    int homA = rest / 2, homB = females - homA - h;
                    weights.Add((m, h, scale * System.Numerics.BigInteger.Pow(2, h)
                                       / (F(m) * F(males - m) * F(homA) * F(h) * F(homB))));
                }

            var observed = weights.Single(w => w.M == mA && w.H == ab).W;
            var total = weights.Aggregate(System.Numerics.BigInteger.Zero, (s, w) => s + w.W);
            var tail = weights.Where(w => w.W <= observed).Aggregate(System.Numerics.BigInteger.Zero, (s, w) => s + w.W);
            double expected = (double)tail / (double)total;

            var actual = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", mA, males - mA, aa, ab, bb);

            Assert.That(nB, Is.GreaterThanOrEqualTo(0));
            Assert.That(actual.PValue, Is.EqualTo(expected).Within(1e-12), $"{mA},{aa},{ab},{bb}");
        }
    }

    [Test]
    public void TestHardyWeinbergXLinked_FemalesOnly_EqualsAutosomalExactTest()
    {
        var x = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", 0, 0, 10, 80, 10);
        var autosomal = PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 10, 80, 10,
            method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact);
        var chi = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", 0, 0, 10, 80, 10,
            method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.ChiSquare);

        Assert.Multiple(() =>
        {
            Assert.That(x.PValue, Is.EqualTo(autosomal.PValue).Within(1e-9 * autosomal.PValue));
            Assert.That(x.MaleAlleleFrequency, Is.NaN);
            Assert.That(x.FemaleAlleleFrequency, Is.EqualTo(0.5));
            Assert.That(chi.PValue,
                Is.EqualTo(PopulationGeneticsAnalyzer.TestHardyWeinberg("v", 10, 80, 10).PValue).Within(1e-20));
        });
    }

    [Test]
    public void TestHardyWeinbergXLinked_NoDataAndInvalidInput()
    {
        var empty = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", 0, 0, 0, 0, 0);

        Assert.Multiple(() =>
        {
            Assert.That(empty.PValue, Is.EqualTo(1));
            Assert.That(empty.ChiSquare, Is.EqualTo(0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", -1, 0, 0, 0, 0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", 0, 0, 0, 0, -1));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("x", 1, 1, 1, 1, 1, 2));
        });
    }

    #endregion

    #region Multi-allelic exact test (Louis & Dempster 1987; Guo & Thompson 1992)

    private static IReadOnlyList<int>[] Table(params int[][] rows) => rows;

    // Oracles: independent enumeration of all genotype tables with exact rational probabilities
    // (Python fractions) and, for three alleles, CRAN HardyWeinberg 1.7.9 HWTriExact
    // (autosomal 0.84308106730425214, with males 0.72066854996404583).
    [Test]
    public void TestHardyWeinbergMultiallelic_MatchesExactEnumerationAndR()
    {
        var tri = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
            "m", Table([20], [31, 15], [26, 28, 12]));
        var four = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
            "m", Table([3], [4, 2], [2, 3, 1], [1, 0, 2, 1]));
        var xTri = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
            "x", Table([5], [6, 3], [2, 4, 2]), [7, 5, 3]);
        var xSmall = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
            "x", Table([1], [3, 0], [0, 1, 2]), [2, 1, 0]);

        Assert.Multiple(() =>
        {
            Assert.That(tri.PValue, Is.EqualTo(0.84308106730425214).Within(1e-12));
            Assert.That(tri.MidPValue, Is.EqualTo(0.8416929087892276).Within(1e-12));
            Assert.That(tri.SampleProbability, Is.EqualTo(0.0027763170300350044).Within(1e-14));
            Assert.That(tri.Evaluations, Is.EqualTo(43690));
            Assert.That(tri.ChiSquare, Is.EqualTo(0.7321075331257679).Within(1e-12));
            Assert.That(tri.ChiSquarePValue, Is.EqualTo(0.8656271937520034).Within(1e-12)); // scipy chi2.sf
            Assert.That(tri.DegreesOfFreedom, Is.EqualTo(3));
            Assert.That(tri.AlleleCounts, Is.EqualTo(new long[] { 97, 89, 78 }));
            Assert.That(four.PValue, Is.EqualTo(0.4991827565693833).Within(1e-12));
            Assert.That(four.Evaluations, Is.EqualTo(2871));
            Assert.That(four.DegreesOfFreedom, Is.EqualTo(6));
            Assert.That(xTri.PValue, Is.EqualTo(0.72066854996404583).Within(1e-12));
            Assert.That((xTri.Females, xTri.Males, xTri.DegreesOfFreedom), Is.EqualTo((22L, 15L, 5)));
            Assert.That(xSmall.PValue, Is.EqualTo(0.17729329494035376).Within(1e-12));
            Assert.That(xSmall.Evaluations, Is.EqualTo(150));
        });
    }

    [TestCase(10, 80, 10)]
    [TestCase(46, 49, 5)]
    [TestCase(3, 2, 1)]
    public void TestHardyWeinbergMultiallelic_TwoAlleles_EqualsBiallelicTests(int aa, int ab, int bb)
    {
        var multi = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([aa], [ab, bb]));
        var exact = PopulationGeneticsAnalyzer.TestHardyWeinberg("v", aa, ab, bb,
            method: PopulationGeneticsAnalyzer.HardyWeinbergMethod.Exact);
        var x = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([aa], [ab, bb]), [7, 4]);
        var xBiallelic = PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked("v", 7, 4, aa, ab, bb);

        Assert.Multiple(() =>
        {
            Assert.That(multi.PValue, Is.EqualTo(exact.PValue).Within(1e-9 * exact.PValue));
            Assert.That(multi.ChiSquare, Is.EqualTo(exact.ChiSquare).Within(1e-9));
            Assert.That(x.PValue, Is.EqualTo(xBiallelic.PValue).Within(1e-9 * xBiallelic.PValue));
            Assert.That(x.ChiSquare, Is.EqualTo(xBiallelic.ChiSquare).Within(1e-9));
        });
    }

    [Test]
    public void TestHardyWeinbergMultiallelic_MonteCarlo_ConvergesToExactAndIsReproducible()
    {
        var table = Table([3], [4, 2], [2, 3, 1], [1, 0, 2, 1]);
        var first = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", table,
            method: PopulationGeneticsAnalyzer.MultiallelicHweMethod.MonteCarlo, permutations: 50_000, seed: 7);
        var second = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", table,
            method: PopulationGeneticsAnalyzer.MultiallelicHweMethod.MonteCarlo, permutations: 50_000, seed: 7);

        Assert.Multiple(() =>
        {
            Assert.That(first.PValue, Is.EqualTo(second.PValue));
            Assert.That(first.PValue, Is.EqualTo(0.4991827565693833).Within(4 * first.StandardError));
            Assert.That(first.StandardError, Is.EqualTo(Math.Sqrt(first.PValue * (1 - first.PValue) / 50_000)));
            Assert.That(first.Evaluations, Is.EqualTo(50_000));
        });
    }

    [Test]
    public void TestHardyWeinbergMultiallelic_DegenerateAndInvalidInput()
    {
        var monomorphic = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([12], [0, 0]));
        var empty = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table());

        Assert.Multiple(() =>
        {
            Assert.That(monomorphic.PValue, Is.EqualTo(1));
            Assert.That(monomorphic.DegreesOfFreedom, Is.EqualTo(0));
            Assert.That(empty.PValue, Is.EqualTo(1));
            Assert.Throws<ArgumentException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([1], [1])));
            Assert.Throws<ArgumentException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([1]), [1, 2]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([-1])));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([1]), [-1]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("m", Table([int.MaxValue])));
            Assert.Throws<InvalidOperationException>(
                () => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
                    "m", Table([20], [31, 15], [26, 28, 12]), maxTables: 100));
        });
    }

    #endregion

    #region Multi-allelic work bounds

    // k alleles, each seen once: k/2 individuals heterozygous for alleles (2i, 2i+1).
    private static int[][] DistinctHeterozygotes(int k)
    {
        var table = new int[k][];
        for (int i = 0; i < k; i++)
        {
            table[i] = new int[i + 1];
            if (i % 2 == 1)
                table[i][i - 1] = 1;
        }

        return table;
    }

    [Test]
    public void Multiallelic_Exact_TwoThousandAlleles_ReportsTableLimitInsteadOfStackOverflow()
    {
        // The enumeration is about k²/2 = 2e6 levels deep before the first table.
        var error = Assert.Throws<InvalidOperationException>(() =>
            PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("v", DistinctHeterozygotes(2000), maxTables: 100));
        Assert.That(error!.Message, Does.Contain("more than 100 genotype tables"));
    }

    [Test]
    public void Multiallelic_MonteCarlo_TwoThousandAndMoreAlleles_ReturnsResult()
    {
        // k <= 2048 uses a dense pair table, k > 2048 a dictionary; all alleles single copies, so every
        // pairing has the same probability as the observed one and p = 1.
        foreach (int k in new[] { 2000, 2100 })
        {
            var result = PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic("v", DistinctHeterozygotes(k),
                method: PopulationGeneticsAnalyzer.MultiallelicHweMethod.MonteCarlo, permutations: 20);
            Assert.That(result.PValue, Is.GreaterThan(0).And.LessThanOrEqualTo(1), $"k = {k}");
        }
    }

    [Test]
    public void Multiallelic_WorkBudgets_AreEnforced()
    {
        // N = 10,000, two alleles: 100,000 × (20,000 + 2) > 1e9; 49,995 permutations are the maximum.
        int[][] large = [[2_500], [5_000, 2_500]];
        var error = Assert.Throws<ArgumentException>(() => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
            "v", large, method: PopulationGeneticsAnalyzer.MultiallelicHweMethod.MonteCarlo));
        Assert.That(error!.Message, Does.Contain("at most 49995 permutations"));

        int[][] small = [[1], [2, 1]];
        Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic(
            "v", small, maxTables: PopulationGeneticsAnalyzer.MaxMultiallelicExactTables + 1));
    }

    #endregion
}
