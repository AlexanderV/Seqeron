namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Tests for POP-DIV-001: Diversity Statistics
/// Covers: CalculateNucleotideDiversity, CalculateWattersonTheta, 
///         CalculateTajimasD, CalculateDiversityStatistics
/// </summary>
/// <remarks>
/// Evidence: Wikipedia (Nucleotide diversity, Watterson estimator, Tajima's D),
///           Nei & Li (1979), Watterson (1975), Tajima (1989)
/// </remarks>
[TestFixture]
public class PopulationGeneticsAnalyzer_Diversity_Tests
{
    #region CalculateNucleotideDiversity Tests

    [Test]
    [Description("ND-M01: Identical sequences should have π = 0")]
    public void CalculateNucleotideDiversity_IdenticalSequences_ReturnsZero()
    {
        // Arrange - all sequences identical (no polymorphism)
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGT".ToList(),
            "ACGT".ToList(),
            "ACGT".ToList()
        };

        // Act
        double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);

        // Assert
        Assert.That(pi, Is.EqualTo(0));
    }

    [Test]
    [Description("ND-M02: Two sequences differing at all positions should have π = 1.0")]
    public void CalculateNucleotideDiversity_AllDifferent_ReturnsOne()
    {
        // Arrange - two sequences that differ at every position
        var sequences = new List<IReadOnlyList<char>>
        {
            "AAAA".ToList(),
            "TTTT".ToList()
        };

        // Act
        double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);

        // Assert - 4 differences / (1 comparison × 4 positions) = 1.0
        Assert.That(pi, Is.EqualTo(1.0));
    }

    [Test]
    [Description("ND-M03: Single sequence → π is undefined (NaN)")]
    public void CalculateNucleotideDiversity_SingleSequence_ReturnsNaN()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGT".ToList()
        };

        // Act
        double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);

        // Assert
        Assert.That(pi, Is.NaN);
    }

    [Test]
    [Description("ND-M05: Empty input → π is undefined (NaN)")]
    public void CalculateNucleotideDiversity_EmptyInput_ReturnsNaN()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>();

        // Act
        double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);

        // Assert
        Assert.That(pi, Is.NaN);
    }

    [Test]
    [Description("ND-M06: Nucleotide diversity is always non-negative")]
    public void CalculateNucleotideDiversity_VariousInputs_AlwaysNonNegative()
    {
        // Arrange - various test cases
        var testCases = new List<List<IReadOnlyList<char>>>
        {
            new() { "ACGT".ToList(), "ACGT".ToList() },
            new() { "AAAA".ToList(), "TTTT".ToList() },
            new() { "ACGT".ToList(), "ACGA".ToList(), "ACTT".ToList() },
            new() { "A".ToList(), "A".ToList() }
        };

        // Act & Assert
        foreach (var sequences in testCases)
        {
            double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);
            Assert.That(pi, Is.GreaterThanOrEqualTo(0),
                $"π should be ≥ 0 for input with {sequences.Count} sequences");
        }
    }

    [Test]
    [Description("ND-M04: Wikipedia Tajima's D example dataset → k̂ = 2.0, π = 0.1")]
    public void CalculateNucleotideDiversity_WikipediaExample_CalculatesCorrectly()
    {
        // Arrange - Wikipedia Tajima's D example: 5 sequences, length 20
        // Source: https://en.wikipedia.org/wiki/Tajima%27s_D#Example
        // Person Y: 00000000000000000000
        // Person A: 00100000000010000010
        // Person B: 00000000000010000010
        // Person C: 00000010000000000010
        // Person D: 00000010000010000010
        // Using '0'/'1' characters to represent alleles
        var sequences = new List<IReadOnlyList<char>>
        {
            "00000000000000000000".ToList(), // Y
            "00100000000010000010".ToList(), // A
            "00000000000010000010".ToList(), // B
            "00000010000000000010".ToList(), // C
            "00000010000010000010".ToList(), // D
        };

        // Act
        double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);

        // Assert
        // Pairwise differences (from Wikipedia):
        //   Y-A:3, Y-B:2, Y-C:2, Y-D:3, A-B:1, A-C:3, A-D:2, B-C:2, B-D:1, C-D:1
        //   Total = 20, Comparisons = C(5,2) = 10, k̂ = 20/10 = 2.0
        //   π = k̂ / L = 2.0 / 20 = 0.1
        Assert.That(pi, Is.EqualTo(0.1).Within(0.0001));
    }

    [Test]
    [Description("ND-S01: Partial polymorphism with 3+ sequences")]
    public void CalculateNucleotideDiversity_PartialPolymorphism_CalculatesCorrectly()
    {
        // Arrange - 3 sequences with some differences
        // Seq1: ACGT, Seq2: ACGA (1 diff), Seq3: ACGT (0 diff from Seq1, 1 from Seq2)
        // Pairwise: (1,2)=1, (1,3)=0, (2,3)=1 → total=2
        // π = 2 / (3 × 4) = 2/12 = 0.1667
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGT".ToList(),
            "ACGA".ToList(),
            "ACGT".ToList()
        };

        // Act
        double pi = PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences);

        // Assert
        Assert.That(pi, Is.EqualTo(2.0 / 12.0).Within(0.0001));
    }

    #endregion

    #region CalculateWattersonTheta Tests

    [Test]
    [Description("WT-M01: Wikipedia example - S=10, n=10, L=1000 → θ ≈ 0.00353")]
    public void CalculateWattersonTheta_WikipediaExample_CalculatesCorrectly()
    {
        // Arrange
        // a₁ = 1 + 1/2 + 1/3 + ... + 1/9 ≈ 2.8289...
        // θ = 10 / (2.8289 × 1000) ≈ 0.00353
        int segregatingSites = 10;
        int sampleSize = 10;
        int sequenceLength = 1000;

        // Act
        double theta = PopulationGeneticsAnalyzer.CalculateWattersonTheta(
            segregatingSites, sampleSize, sequenceLength);

        // Assert
        Assert.That(theta, Is.EqualTo(0.00353).Within(0.0005));
    }

    [Test]
    [Description("WT-M02: Zero segregating sites returns θ = 0")]
    public void CalculateWattersonTheta_ZeroSegregatingSites_ReturnsZero()
    {
        // Arrange
        int segregatingSites = 0;
        int sampleSize = 10;
        int sequenceLength = 1000;

        // Act
        double theta = PopulationGeneticsAnalyzer.CalculateWattersonTheta(
            segregatingSites, sampleSize, sequenceLength);

        // Assert
        Assert.That(theta, Is.EqualTo(0));
    }

    [Test]
    [Description("WT-M03: Sample size < 2 → θ is undefined (NaN)")]
    public void CalculateWattersonTheta_SampleSizeLessThanTwo_ReturnsNaN()
    {
        // Arrange & Act
        double theta1 = PopulationGeneticsAnalyzer.CalculateWattersonTheta(5, 1, 100);
        double theta0 = PopulationGeneticsAnalyzer.CalculateWattersonTheta(5, 0, 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(theta1, Is.NaN, "n=1");
            Assert.That(theta0, Is.NaN, "n=0");
        });
    }

    [Test]
    [Description("WT-M04: L = 0 → per-site θ undefined (NaN); negative arguments are invalid")]
    public void CalculateWattersonTheta_InvalidSequenceLength_NaNOrThrows()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PopulationGeneticsAnalyzer.CalculateWattersonTheta(5, 10, 0), Is.NaN);
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.CalculateWattersonTheta(5, 10, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.CalculateWattersonTheta(-1, 10, 5));
        });
    }

    [Test]
    [Description("WT-M05: Minimum valid sample size n=2 → θ = S / L")]
    public void CalculateWattersonTheta_MinimumSampleSize_CalculatesCorrectly()
    {
        // Arrange - for n=2, a₁ = 1
        // θ = S / (1 × L) = S / L
        int segregatingSites = 5;
        int sampleSize = 2;
        int sequenceLength = 100;

        // Act
        double theta = PopulationGeneticsAnalyzer.CalculateWattersonTheta(
            segregatingSites, sampleSize, sequenceLength);

        // Assert
        Assert.That(theta, Is.EqualTo(5.0 / 100.0).Within(0.0001));
    }

    [Test]
    [Description("WT-M06: Watterson's theta is always non-negative")]
    public void CalculateWattersonTheta_VariousInputs_AlwaysNonNegative()
    {
        // Arrange - various valid inputs
        var testCases = new[] { (5, 10, 100), (0, 5, 50), (10, 2, 200), (1, 3, 10) };

        // Act & Assert
        foreach (var (s, n, l) in testCases)
        {
            double theta = PopulationGeneticsAnalyzer.CalculateWattersonTheta(s, n, l);
            Assert.That(theta, Is.GreaterThanOrEqualTo(0),
                $"θ should be ≥ 0 for S={s}, n={n}, L={l}");
        }
    }

    [Test]
    [Description("WT-S01: Various sample sizes verify harmonic number calculation")]
    public void CalculateWattersonTheta_VariousSampleSizes_HarmonicNumberCorrect()
    {
        // Arrange - S=10, L=100, varying n
        // Expected a₁ values: n=3→1.5, n=5→2.083, n=10→2.829
        int s = 10;
        int l = 100;

        // Act
        double theta3 = PopulationGeneticsAnalyzer.CalculateWattersonTheta(s, 3, l);
        double theta5 = PopulationGeneticsAnalyzer.CalculateWattersonTheta(s, 5, l);
        double theta10 = PopulationGeneticsAnalyzer.CalculateWattersonTheta(s, 10, l);

        // Assert — exact values from formula θ = S/(a₁×L):
        // a₁(3)  = 1 + 1/2 = 3/2          → θ = 10/(1.5×100)   = 0.06667
        // a₁(5)  = 1 + 1/2 + 1/3 + 1/4 = 25/12 → θ = 10/(2.08333×100) = 0.048
        // a₁(10) = Σ(1/i, i=1..9) ≈ 2.82897      → θ = 10/(2.82897×100) ≈ 0.03535
        Assert.Multiple(() =>
        {
            Assert.That(theta3, Is.EqualTo(10.0 / (1.5 * 100)).Within(0.0001), "a₁(3) = 1.5");
            Assert.That(theta5, Is.EqualTo(10.0 / (25.0 / 12.0 * 100)).Within(0.0001), "a₁(5) = 25/12");
            Assert.That(theta10, Is.EqualTo(0.03535).Within(0.0005), "a₁(10) ≈ 2.82897");
            Assert.That(theta3, Is.GreaterThan(theta5), "θ decreases as n increases");
            Assert.That(theta5, Is.GreaterThan(theta10), "θ decreases as n increases");
        });
    }

    #endregion

    #region CalculateTajimasD Tests

    [Test]
    [Description("TD-M01: When k\u0302 \u2248 S/a\u2081 (neutral evolution), D \u2248 0")]
    public void CalculateTajimasD_NeutralEvolution_NearZero()
    {
        // Arrange - when average pairwise differences match Watterson estimate
        // For n=50, a\u2081 \u2248 4.499, S=100 \u2192 S/a\u2081 \u2248 22.23
        // Set k\u0302 = S/a\u2081 to simulate neutral evolution
        double a1 = 0;
        for (int i = 1; i < 50; i++) a1 += 1.0 / i;
        double kHat = 100.0 / a1; // k\u0302 = S/a\u2081 (neutral expectation)
        int segregatingSites = 100;
        int sampleSize = 50;

        // Act
        double d = PopulationGeneticsAnalyzer.CalculateTajimasD(
            kHat, segregatingSites, sampleSize);

        // Assert - D should be exactly 0 when k\u0302 = S/a\u2081
        Assert.That(d, Is.EqualTo(0).Within(0.001));
    }

    [Test]
    [Description("TD-M02: When k\u0302 << S/a\u2081 (positive selection/expansion), D < 0")]
    public void CalculateTajimasD_PositiveSelection_Negative()
    {
        // Arrange - excess of rare variants (k\u0302 << S/a\u2081)
        // For n=50, a\u2081 \u2248 4.499, S=100 \u2192 S/a\u2081 \u2248 22.23
        // Set k\u0302 much lower than S/a\u2081
        double kHat = 5.0; // much less than S/a\u2081 \u2248 22.23
        int segregatingSites = 100;
        int sampleSize = 50;

        // Act
        double d = PopulationGeneticsAnalyzer.CalculateTajimasD(
            kHat, segregatingSites, sampleSize);

        // Assert
        Assert.That(d, Is.LessThan(0));
    }

    [Test]
    [Description("TD-M03: When k\u0302 >> S/a\u2081 (balancing selection), D > 0")]
    public void CalculateTajimasD_BalancingSelection_Positive()
    {
        // Arrange - deficit of rare variants (k\u0302 >> S/a\u2081)
        // For n=50, a\u2081 \u2248 4.499, S=50 \u2192 S/a\u2081 \u2248 11.11
        // Set k\u0302 much higher than S/a\u2081
        double kHat = 40.0; // much more than S/a\u2081 \u2248 11.11
        int segregatingSites = 50;
        int sampleSize = 50;

        // Act
        double d = PopulationGeneticsAnalyzer.CalculateTajimasD(
            kHat, segregatingSites, sampleSize);

        // Assert
        Assert.That(d, Is.GreaterThan(0));
    }

    [Test]
    [Description("TD-M04: No segregating site → D is 0/0, undefined (pegas tajima.test NaN)")]
    public void CalculateTajimasD_NoSegregatingSites_ReturnsNaN()
    {
        Assert.That(PopulationGeneticsAnalyzer.CalculateTajimasD(0, 0, 50), Is.NaN);
    }

    [Test]
    [Description("TD-M05: n < 4 → e1 = e2 = 0, D undefined (pegas tajima.test NaN)")]
    public void CalculateTajimasD_SampleSizeLessThanFour_ReturnsNaN()
    {
        Assert.Multiple(() =>
        {
            foreach (int n in new[] { 0, 1, 2, 3 })
                Assert.That(PopulationGeneticsAnalyzer.CalculateTajimasD(5.0, 10, n), Is.NaN, $"n={n}");
        });
    }

    [Test]
    [Description("TD-M06: Smallest sample with a defined D is n = 4 (value from scikit-allel / pegas formula)")]
    public void CalculateTajimasD_MinimumValidSampleSize_CalculatesValue()
    {
        // n=4, S=1, k̂ = 2/3 (a 2:2 split of one site): D = 1.632993161855...
        double d = PopulationGeneticsAnalyzer.CalculateTajimasD(2.0 / 3.0, 1, 4);

        Assert.That(d, Is.EqualTo(1.6329931618554525).Within(1e-9));
    }

    [TestCase(20000.0, 100000, 50, -0.382004750791059, 0.7024578407747617, 0.7443975284127804)]
    [TestCase(30.0, 100, 20000, 5.306948062491206, 1.1147592418223726e-07, 2.047453610520833e-05)]
    [TestCase(30.0, 100, 50000, 5.835550941415079, 5.361311277262835e-09, 5.205407208830337e-06)]
    [Description("Large S and n (n² and 9n(n−1) overflow Int32) against scipy norm/beta")]
    public void TestTajimasD_LargeSamples_MatchScipy(
        double kHat, int s, int n, double d, double pNormal, double pBeta)
    {
        var test = PopulationGeneticsAnalyzer.TestTajimasD(kHat, s, n);

        Assert.Multiple(() =>
        {
            Assert.That(test.D, Is.EqualTo(d).Within(1e-9));
            Assert.That(test.PValueNormal, Is.EqualTo(pNormal).Within(1e-7).Percent);
            Assert.That(test.PValueBeta, Is.EqualTo(pBeta).Within(1e-7).Percent);
        });
    }

    [Test]
    [Description("TD-C01: Wikipedia Tajima's D example data — D per Tajima (1989) eq. 38, exact numerical verification")]
    public void CalculateTajimasD_WikipediaExample_ExactValue()
    {
        // Source: https://en.wikipedia.org/wiki/Tajima%27s_D#Example
        // n=5, S=4, k̂=2.0
        //
        // a₁ = 1 + 1/2 + 1/3 + 1/4 = 25/12 ≈ 2.08333
        // a₂ = 1 + 1/4 + 1/9 + 1/16 = 205/144 ≈ 1.42361
        // S/a₁ = 4/2.08333 ≈ 1.92
        // d = k̂ − S/a₁ = 2.0 − 1.92 = 0.08
        //
        // b₁ = 6/12 = 0.5
        // b₂ = 66/180 ≈ 0.36667
        // c₁ = 0.5 − 1/2.08333 = 0.02
        // c₂ = 0.36667 − 7/10.41667 + 1.42361/4.34028 ≈ 0.02267
        // e₁ = 0.02/2.08333 ≈ 0.009600
        // e₂ = 0.02267/5.76389 ≈ 0.003933
        //
        // Var = e₁·S + e₂·S·(S−1) = 0.0384 + 0.04720 ≈ 0.08560
        // D = 0.08 / √0.08560 ≈ 0.2734  (computed with Tajima 1989, Genetics 123:585, eq. 38;
        //  the Wikipedia example stops at d = 0.08 and does not state D)
        double kHat = 2.0;
        int segregatingSites = 4;
        int sampleSize = 5;

        double d = PopulationGeneticsAnalyzer.CalculateTajimasD(kHat, segregatingSites, sampleSize);

        Assert.That(d, Is.EqualTo(0.273).Within(0.005),
            "Wikipedia example data: D (Tajima 1989 eq. 38) should be approximately 0.273");
    }

    [Test]
    [Description("TD-C02: Full end-to-end: Wikipedia sequences → CalculateDiversityStatistics → correct D")]
    public void CalculateDiversityStatistics_WikipediaExample_CorrectTajimasD()
    {
        // Source: https://en.wikipedia.org/wiki/Tajima%27s_D#Example
        // Same dataset as TD-C01 and ND-M04
        var sequences = new List<IReadOnlyList<char>>
        {
            "00000000000000000000".ToList(), // Y
            "00100000000010000010".ToList(), // A
            "00000000000010000010".ToList(), // B
            "00000010000000000010".ToList(), // C
            "00000010000010000010".ToList(), // D
        };

        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        Assert.Multiple(() =>
        {
            Assert.That(stats.SampleSize, Is.EqualTo(5));
            Assert.That(stats.SegregratingSites, Is.EqualTo(4), "S = 4 (positions 3,7,13,19)");
            Assert.That(stats.NucleotideDiversity, Is.EqualTo(0.1).Within(0.001), "π = 2.0/20 = 0.1");
            Assert.That(stats.WattersonTheta, Is.EqualTo(0.096).Within(0.001), "θ_W = 4/(2.083×20) ≈ 0.096");
            Assert.That(stats.TajimasD, Is.EqualTo(0.273).Within(0.005), "D ≈ 0.273 = d/sqrt(e1·S+e2·S(S−1)) per Tajima (1989) eq. 38 on the Wikipedia dataset (Wikipedia stops at d = 0.08)");
        });
    }

    #endregion

    #region CalculateDiversityStatistics Tests

    [Test]
    [Description("DS-M01: Returns all metrics with exact values")]
    public void CalculateDiversityStatistics_ReturnsAllMetrics()
    {
        // Arrange - 3 sequences, length 8
        // Seq1: ACGTACGT
        // Seq2: ACGTATGT (pos 5: C→T)
        // Seq3: ACGTACGA (pos 7: T→A)
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGTACGT".ToList(),
            "ACGTATGT".ToList(),
            "ACGTACGA".ToList()
        };

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert — all values hand-computed from theory:
        // S = 2 (positions 5, 7)
        // Pairwise diffs: (1,2)=1, (1,3)=1, (2,3)=2, total=4, C(3,2)=3
        // k̂ = 4/3, π = 4/(3×8) = 1/6
        // a₁(3) = 1 + 1/2 = 3/2, θ_W = 2/(1.5×8) = 1/6
        // n = 3 → Tajima's D undefined
        // H_exp = (4/9 + 4/9)/8 = 1/9, unbiased = 3/2 × 1/9 = 1/6 = π
        Assert.Multiple(() =>
        {
            Assert.That(stats.SampleSize, Is.EqualTo(3));
            Assert.That(stats.SegregratingSites, Is.EqualTo(2), "S = 2 (positions 5, 7)");
            Assert.That(stats.NucleotideDiversity, Is.EqualTo(1.0 / 6.0).Within(0.0001), "π = 4/(3×8) = 1/6");
            Assert.That(stats.WattersonTheta, Is.EqualTo(1.0 / 6.0).Within(0.0001), "θ_W = 2/(1.5×8) = 1/6");
            Assert.That(stats.TajimasD, Is.NaN, "n = 3");
            Assert.That(stats.HeterozygosityObserved, Is.NaN, "not observable from haplotypes");
            Assert.That(stats.HeterozygosityExpectedUnbiased, Is.EqualTo(1.0 / 6.0).Within(0.0001), "n/(n-1) × H_exp");
            Assert.That(stats.AnalyzedSites, Is.EqualTo(8));
            Assert.That(stats.HeterozygosityExpected, Is.EqualTo(1.0 / 9.0).Within(0.0001), "H_exp = (8/9)/8 = 1/9");
        });
    }

    [Test]
    [Description("DS-M02: Single sequence → statistics undefined (NaN)")]
    public void CalculateDiversityStatistics_SingleSequence_ReturnsNaN()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGT".ToList()
        };

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(stats.NucleotideDiversity, Is.NaN);
            Assert.That(stats.WattersonTheta, Is.NaN);
            Assert.That(stats.TajimasD, Is.NaN);
            Assert.That(stats.SegregratingSites, Is.EqualTo(0));
            Assert.That(stats.SampleSize, Is.EqualTo(1));
        });
    }

    [Test]
    [Description("DS-M03: Empty input → statistics undefined (NaN)")]
    public void CalculateDiversityStatistics_EmptyInput_ReturnsNaN()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>();

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(stats.NucleotideDiversity, Is.NaN);
            Assert.That(stats.WattersonTheta, Is.NaN);
            Assert.That(stats.TajimasD, Is.NaN);
            Assert.That(stats.SegregratingSites, Is.EqualTo(0));
            Assert.That(stats.SampleSize, Is.EqualTo(0));
        });
    }

    [Test]
    [Description("DS-M04: SampleSize matches input count")]
    public void CalculateDiversityStatistics_SampleSizeMatchesInputCount()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGT".ToList(),
            "ACGA".ToList(),
            "TCGT".ToList(),
            "ACGT".ToList(),
            "ACCT".ToList()
        };

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert
        Assert.That(stats.SampleSize, Is.EqualTo(5));
    }

    [Test]
    [Description("DS-M05: Segregating sites counted correctly")]
    public void CalculateDiversityStatistics_SegregatingSitesCountedCorrectly()
    {
        // Arrange - positions 0 and 3 are polymorphic
        // Pos 0: A,T (2 alleles), Pos 1-2: same, Pos 3: T,A (2 alleles)
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGT".ToList(),
            "TCGA".ToList()
        };

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert - positions 0, 3 differ
        Assert.That(stats.SegregratingSites, Is.EqualTo(2));
    }

    [Test]
    [Description("DS-S01: Heterozygosity values are in valid range [0,1]")]
    public void CalculateDiversityStatistics_HeterozygosityInValidRange()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGTACGT".ToList(),
            "TCGATCGA".ToList(),
            "GCTAGCTA".ToList(),
            "CGATCGAT".ToList()
        };

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(stats.HeterozygosityExpectedUnbiased, Is.InRange(0, 1));
            Assert.That(stats.HeterozygosityExpected, Is.InRange(0, 1));
        });
    }

    [Test]
    [Description("DS-S02: Identical sequences have zero segregating sites")]
    public void CalculateDiversityStatistics_IdenticalSequences_ZeroSegregatingSites()
    {
        // Arrange
        var sequences = new List<IReadOnlyList<char>>
        {
            "ACGTACGT".ToList(),
            "ACGTACGT".ToList(),
            "ACGTACGT".ToList()
        };

        // Act
        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(stats.SegregratingSites, Is.EqualTo(0));
            Assert.That(stats.NucleotideDiversity, Is.EqualTo(0));
            Assert.That(stats.WattersonTheta, Is.EqualTo(0));
        });
    }

    // Alignment with gap, N and R columns plus lower case. Expected values: pegas 1.4 / ape 5.7.1
    // (nuc.div complete deletion; theta.s and tajima.test on the complete columns).
    private static readonly string[] MissingDataAlignment =
    {
        "ACGTACGTAC-TACGTNCGA",
        "ACGTATGTACGTACGTACGA",
        "ACGAACGTACGTARGTACGT",
        "acgtacgtacgtacgtacct",
        "ACGTACGAACGTACG-ACGT",
        "ACCTACGTACGTACGTACGT"
    };

    [Test]
    [Description("Gaps, N, ambiguity codes and case: complete deletion, as pegas/ape")]
    public void CalculateDiversityStatistics_MissingData_MatchesPegas()
    {
        var sequences = MissingDataAlignment.Select(x => (IReadOnlyList<char>)x.ToCharArray()).ToList();

        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);
        var test = PopulationGeneticsAnalyzer.TestTajimasD(
            stats.NucleotideDiversity * stats.AnalyzedSites, stats.SegregratingSites, stats.SampleSize);

        Assert.Multiple(() =>
        {
            Assert.That(stats.AnalyzedSites, Is.EqualTo(16));
            Assert.That(stats.SegregratingSites, Is.EqualTo(6));
            Assert.That(stats.NucleotideDiversity, Is.EqualTo(0.1375).Within(1e-12));
            Assert.That(stats.WattersonTheta, Is.EqualTo(0.1642335766423358).Within(1e-12));
            Assert.That(stats.TajimasD, Is.EqualTo(-0.9316883434551638).Within(1e-9));
            Assert.That(stats.HeterozygosityExpected, Is.EqualTo(0.1145833333333333).Within(1e-12));
            Assert.That(PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences),
                Is.EqualTo(0.1375).Within(1e-12));
            Assert.That(test.PValueNormal, Is.EqualTo(0.3514976122769298).Within(1e-9));
            Assert.That(test.PValueBeta, Is.EqualTo(0.4538913370918238).Within(1e-9));
        });
    }

    [Test]
    [Description("Case and U/T do not create polymorphism")]
    public void CalculateNucleotideDiversity_CaseAndUracil_AreSameState()
    {
        var sequences = new List<IReadOnlyList<char>> { "acgu".ToList(), "ACGT".ToList() };

        Assert.That(PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(sequences), Is.EqualTo(0));
    }

    [Test]
    [Description("No complete column → every per-site statistic is undefined")]
    public void CalculateDiversityStatistics_NoCompleteColumn_ReturnsNaN()
    {
        var sequences = new List<IReadOnlyList<char>> { "A-".ToList(), "-A".ToList() };

        var stats = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(sequences);

        Assert.Multiple(() =>
        {
            Assert.That(stats.AnalyzedSites, Is.EqualTo(0));
            Assert.That(stats.NucleotideDiversity, Is.NaN);
            Assert.That(stats.WattersonTheta, Is.NaN);
            Assert.That(stats.TajimasD, Is.NaN);
        });
    }

    [Test]
    [Description("Unequal lengths are not an alignment")]
    public void CalculateDiversityStatistics_UnequalLengths_Throws()
    {
        var longer = new List<IReadOnlyList<char>> { "ACGT".ToList(), "ACGTAAAA".ToList() };
        var shorter = new List<IReadOnlyList<char>> { "ACGT".ToList(), "AC".ToList() };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => PopulationGeneticsAnalyzer.CalculateDiversityStatistics(longer));
            Assert.Throws<ArgumentException>(() => PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(shorter));
        });
    }

    [Test]
    [Description("Observed heterozygosity from genotypes: scikit-allel heterozygosity_observed = 2/5")]
    public void CalculateObservedHeterozygosity_Genotypes_MatchesScikitAllel()
    {
        var calls = new IReadOnlyList<int>[]
        {
            new[] { 0, 0 }, new[] { 0, 1 }, new[] { 1, 1 }, new[] { 1, 2 }, new[] { 0, 0 },
            new[] { -1, -1 }, new[] { 0, -1 }
        };

        Assert.Multiple(() =>
        {
            Assert.That(PopulationGeneticsAnalyzer.CalculateObservedHeterozygosity(calls),
                Is.EqualTo(0.4).Within(1e-12));
            Assert.That(PopulationGeneticsAnalyzer.CalculateObservedHeterozygosity(
                Array.Empty<IReadOnlyList<int>>()), Is.NaN);
        });
    }

    #endregion

    #region Available-case missing data (pixy)

    private static List<IReadOnlyList<char>> Alignment(params string[] rows) =>
        rows.Select(r => (IReadOnlyList<char>)r.ToCharArray()).ToList();

    // Oracle: pixy 2.2.6 calc_pi / calc_watterson_theta / calc_tajima_d (github.com/ksamuk/pixy, MIT)
    // on the same genotypes as haploid calls; scikit-allel 1.3.13 mean_pairwise_difference for the
    // per-site means.
    [Test]
    public void CalculateDiversityStatistics_AvailableCase_MatchesPixy()
    {
        var data = Alignment("ACGTACGTAC", "ACGTACGTAC", "ACGAACNTAC", "ATGAACGTNC", "ATNAAGGTNC", "NTGAAGGTNN");

        var s = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(
            data, PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase);

        Assert.Multiple(() =>
        {
            Assert.That(s.NucleotideDiversity, Is.EqualTo(0.211864406779661).Within(1e-14));
            Assert.That(s.WattersonTheta, Is.EqualTo(0.13138686131386862).Within(1e-14));
            Assert.That(s.TajimasD, Is.EqualTo(1.5412763306915866).Within(1e-12));
            Assert.That(s.SumOfPairwiseDifferences, Is.EqualTo(1.6666666666666665).Within(1e-14));
            Assert.That((s.DifferingComparisons, s.TotalComparisons, s.MissingComparisons),
                Is.EqualTo((25L, 118L, 32L)));
            Assert.That((s.SegregratingSites, s.MutationCount, s.AnalyzedSites, s.SampleSize),
                Is.EqualTo((3, 3L, 10, 6)));
            Assert.That(s.HeterozygosityExpected, Is.EqualTo(0.1388888888888889).Within(1e-14));
            Assert.That(s.HeterozygosityExpectedUnbiased, Is.EqualTo(0.16666666666666666).Within(1e-14));
            Assert.That(s.HeterozygosityObserved, Is.NaN);
            Assert.That(PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(
                data, PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase),
                Is.EqualTo(0.211864406779661).Within(1e-14));
        });
    }

    // Multiallelic site (3 mutations, 1 segregating site), an all-missing column (dropped from L,
    // counted in the missing comparisons) and a column with one observation. pixy 2.2.6.
    [Test]
    public void CalculateDiversityStatistics_AvailableCase_MultiallelicAndEmptyColumns_MatchesPixy()
    {
        var data = Alignment("AAAAN", "ACNNN", "AGNNN", "ATNNN", "AANNN", "AANNN");

        var s = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(
            data, PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase);

        Assert.Multiple(() =>
        {
            Assert.That(s.NucleotideDiversity, Is.EqualTo(0.4).Within(1e-14));
            Assert.That(s.WattersonTheta, Is.EqualTo(0.3284671532846716).Within(1e-14));
            Assert.That(s.TajimasD, Is.EqualTo(-2.843050678999062).Within(1e-12));
            Assert.That((s.DifferingComparisons, s.TotalComparisons, s.MissingComparisons),
                Is.EqualTo((12L, 30L, 45L)));
            Assert.That((s.SegregratingSites, s.MutationCount, s.AnalyzedSites), Is.EqualTo((1, 3L, 4)));
        });
    }

    [Test]
    public void CalculateDiversityStatistics_AvailableCase_NoMissingData_EqualsCompleteDeletion()
    {
        var data = Alignment("ACGTACGTAA", "ACGTATGTAA", "ACGTACGAAA", "TCGTACGAAC", "ACGTACGTAC");

        var complete = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(data);
        var available = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(
            data, PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase);

        Assert.Multiple(() =>
        {
            Assert.That(available.NucleotideDiversity, Is.EqualTo(complete.NucleotideDiversity).Within(1e-14));
            Assert.That(available.WattersonTheta, Is.EqualTo(complete.WattersonTheta).Within(1e-14));
            Assert.That(available.TajimasD, Is.EqualTo(complete.TajimasD).Within(1e-12));
            Assert.That(available.MissingComparisons, Is.Zero);
        });
    }

    // Tajima's variance constants vanish for n = 2, 3, so a mean sample size below 4 gives no D.
    [Test]
    public void CalculateDiversityStatistics_AvailableCase_UndefinedValues()
    {
        var threeObserved = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(
            Alignment("A", "C", "A", "N", "N"), PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase);
        var noPairs = PopulationGeneticsAnalyzer.CalculateDiversityStatistics(
            Alignment("AN", "NC"), PopulationGeneticsAnalyzer.MissingDataHandling.AvailableCase);

        Assert.Multiple(() =>
        {
            Assert.That(threeObserved.NucleotideDiversity, Is.EqualTo(2.0 / 3).Within(1e-14));
            Assert.That(threeObserved.TajimasD, Is.NaN);
            Assert.That(noPairs.NucleotideDiversity, Is.NaN);
            Assert.That(noPairs.WattersonTheta, Is.NaN);
            Assert.Throws<ArgumentOutOfRangeException>(() => PopulationGeneticsAnalyzer.CalculateNucleotideDiversity(
                Alignment("A", "C"), (PopulationGeneticsAnalyzer.MissingDataHandling)7));
        });
    }

    #endregion
}
