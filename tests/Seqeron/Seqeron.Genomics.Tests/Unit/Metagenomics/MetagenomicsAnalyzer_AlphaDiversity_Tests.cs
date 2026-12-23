namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Tests for MetagenomicsAnalyzer.CalculateAlphaDiversity (META-ALPHA-001).
/// 
/// Evidence Sources:
/// - Wikipedia (Diversity Index, Alpha Diversity, Species Richness, Species Evenness)
/// - Shannon (1948): Shannon entropy formula
/// - Simpson (1949): Simpson concentration index
/// - Hill (1973): Unified diversity notation
/// - Chao (1984): Chao1 estimator
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_AlphaDiversity_Tests
{
    // Mathematical constants for test assertions
    private const double Ln2 = 0.6931471805599453;  // ln(2)
    private const double Ln4 = 1.3862943611198906;  // ln(4)
    private const double Tolerance = 1e-10;

    #region Empty and Null Input Tests

    /// <summary>
    /// M1: Empty abundances should return all metrics = 0.
    /// Evidence: Standard robustness — no data implies no diversity.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_EmptyAbundances_ReturnsAllZeros()
    {
        var abundances = new Dictionary<string, double>();

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(0), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(0), "ShannonIndex");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0), "SimpsonIndex");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(0), "InverseSimpson");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(0), "PielouEvenness");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(0), "Chao1Estimate");
        });
    }

    /// <summary>
    /// M2: Null abundances should return all metrics = 0.
    /// Evidence: Standard robustness — null safety.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_NullAbundances_ReturnsAllZeros()
    {
        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(null!);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(0), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(0), "ShannonIndex");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0), "SimpsonIndex");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(0), "InverseSimpson");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(0), "PielouEvenness");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(0), "Chao1Estimate");
        });
    }

    #endregion

    #region Single Species Tests

    /// <summary>
    /// M3-M7: Single species returns:
    /// - Shannon = 0 (no uncertainty: −1·ln(1) = 0)
    /// - Simpson = 1.0 (complete dominance: 1² = 1)
    /// - InverseSimpson = 1.0 (1/1 = 1)
    /// - Pielou = 0 (undefined when S=1, convention returns 0)
    /// - ObservedSpecies = 1
    /// 
    /// Evidence: Shannon (1948), Simpson (1949), Hill (1973)
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_SingleSpecies_ReturnsCorrectMetrics()
    {
        var abundances = new Dictionary<string, double>
        {
            { "OnlySpecies", 1.0 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(1), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(0).Within(Tolerance), "Shannon = −1·ln(1) = 0");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(1.0).Within(Tolerance), "Simpson = 1² = 1");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(1.0).Within(Tolerance), "InverseSimpson = 1/1");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(0).Within(Tolerance), "Pielou undefined for S=1");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(1), "Chao1 = ObservedSpecies");
        });
    }

    #endregion

    #region Even Distribution Tests

    /// <summary>
    /// M8-M10: Two equal species (0.5, 0.5) returns:
    /// - Shannon = ln(2) ≈ 0.693 (−2×(0.5×ln(0.5)) = ln(2))
    /// - Simpson = 0.5 (0.5² + 0.5² = 0.5)
    /// - InverseSimpson = 2.0 (1/0.5)
    /// - Pielou = 1.0 (perfect evenness: ln(2)/ln(2) = 1)
    /// 
    /// Evidence: Shannon (1948), Simpson (1949)
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_TwoEqualSpecies_ReturnsCorrectMetrics()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Species1", 0.5 },
            { "Species2", 0.5 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(2), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(Ln2).Within(Tolerance), "Shannon = ln(2)");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0.5).Within(Tolerance), "Simpson = 2×0.5² = 0.5");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(2.0).Within(Tolerance), "InverseSimpson = 1/0.5 = 2");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(1.0).Within(Tolerance), "Pielou = ln(2)/ln(2) = 1");
        });
    }

    /// <summary>
    /// M11-M13: Four equal species (0.25 each) returns:
    /// - Shannon = ln(4) ≈ 1.386
    /// - Simpson = 0.25 (4×0.25² = 0.25)
    /// - InverseSimpson = 4.0 (equals species count for even distribution)
    /// - Pielou = 1.0 (perfect evenness)
    /// 
    /// Evidence: Shannon (1948), Simpson (1949), Hill (1973)
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_FourEqualSpecies_ReturnsCorrectMetrics()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Species1", 0.25 },
            { "Species2", 0.25 },
            { "Species3", 0.25 },
            { "Species4", 0.25 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(4), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(Ln4).Within(Tolerance), "Shannon = ln(4)");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0.25).Within(Tolerance), "Simpson = 4×0.25² = 0.25");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(4.0).Within(Tolerance), "InverseSimpson = S for even dist");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(1.0).Within(Tolerance), "Pielou = 1.0 for even dist");
        });
    }

    /// <summary>
    /// S4: InverseSimpson equals species count for perfectly even distribution.
    /// Evidence: Hill (1973) — effective number of species.
    /// </summary>
    [TestCase(2)]
    [TestCase(5)]
    [TestCase(10)]
    [TestCase(100)]
    public void CalculateAlphaDiversity_EvenDistribution_InverseSimpsonEqualsSpeciesCount(int speciesCount)
    {
        var abundances = new Dictionary<string, double>();
        double proportion = 1.0 / speciesCount;
        for (int i = 0; i < speciesCount; i++)
        {
            abundances[$"Species{i}"] = proportion;
        }

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(speciesCount), "ObservedSpecies");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(speciesCount).Within(1e-6),
                $"InverseSimpson should equal {speciesCount} for even distribution");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(1.0).Within(1e-6), "Pielou = 1.0 for even dist");
        });
    }

    #endregion

    #region Uneven Distribution Tests

    /// <summary>
    /// S1: Highly uneven distribution produces low Shannon, high Simpson.
    /// Evidence: Diversity theory — dominance reduces diversity.
    /// H = -(0.99·ln(0.99) + 0.01·ln(0.01)) ≈ 0.056
    /// λ = 0.99² + 0.01² ≈ 0.9802
    /// J = H/ln(2) ≈ 0.081
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_HighlyUneven_LowDiversityHighDominance()
    {
        var abundances = new Dictionary<string, double>
        {
            { "DominantSpecies", 0.99 },
            { "RareSpecies", 0.01 }
        };

        double expectedShannon = -(0.99 * Math.Log(0.99) + 0.01 * Math.Log(0.01));
        double expectedSimpson = 0.99 * 0.99 + 0.01 * 0.01;
        double expectedInvSimpson = 1.0 / expectedSimpson;
        double expectedPielou = expectedShannon / Math.Log(2);

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(2), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(expectedShannon).Within(1e-10), "Shannon");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(expectedSimpson).Within(1e-10), "Simpson");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(expectedInvSimpson).Within(1e-10), "InverseSimpson");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(expectedPielou).Within(1e-10), "Pielou");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(2.0).Within(1e-10), "Chao1 = S_obs for proportional data");
        });
    }

    /// <summary>
    /// Uneven distribution (0.9, 0.05, 0.05) produces predictable values.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_UnevenThreeSpecies_CalculatesCorrectly()
    {
        var abundances = new Dictionary<string, double>
        {
            { "DominantSpecies", 0.9 },
            { "RareSpecies1", 0.05 },
            { "RareSpecies2", 0.05 }
        };

        // Expected: H = −(0.9×ln(0.9) + 2×0.05×ln(0.05))
        double expectedShannon = -(0.9 * Math.Log(0.9) + 0.05 * Math.Log(0.05) + 0.05 * Math.Log(0.05));
        double expectedSimpson = 0.9 * 0.9 + 0.05 * 0.05 + 0.05 * 0.05;
        double expectedPielou = expectedShannon / Math.Log(3);

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(3), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(expectedShannon).Within(1e-6), "Shannon");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(expectedSimpson).Within(1e-6), "Simpson");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(expectedPielou).Within(1e-6), "Pielou");
        });
    }

    #endregion

    #region Edge Case Tests

    /// <summary>
    /// M14: Zero abundances are filtered out (ln(0) is undefined).
    /// Evidence: Implementation requirement — zero abundance means absent species.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_ZeroAbundances_FilteredOut()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Present1", 0.5 },
            { "Absent", 0.0 },
            { "Present2", 0.5 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(2), "Zero abundance species not counted");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(Ln2).Within(Tolerance), "Shannon as if 2 equal species");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0.5).Within(Tolerance), "Simpson as if 2 equal species");
        });
    }

    /// <summary>
    /// M14: All zero abundances behave like empty input.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_AllZeroAbundances_ReturnsZeros()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Species1", 0.0 },
            { "Species2", 0.0 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(0), "No species with positive abundance");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(0), "Shannon = 0");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0), "Simpson = 0");
        });
    }

    /// <summary>
    /// M15: Unnormalized abundances are normalized before calculation.
    /// Evidence: Implementation — abundances may not sum to 1.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_UnnormalizedAbundances_Normalized()
    {
        // Abundances sum to 2.0, not 1.0
        var abundances = new Dictionary<string, double>
        {
            { "Species1", 1.0 },
            { "Species2", 1.0 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        // After normalization: (0.5, 0.5) → same as two equal species
        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(2), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(Ln2).Within(Tolerance), "Shannon = ln(2) after normalization");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(0.5).Within(Tolerance), "Simpson = 0.5 after normalization");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(1.0).Within(Tolerance), "Pielou = 1.0 after normalization");
        });
    }

    /// <summary>
    /// C1: Large taxon count handled correctly (scalability).
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_LargeTaxonCount_HandledCorrectly()
    {
        const int taxonCount = 10000;
        var abundances = new Dictionary<string, double>();
        double proportion = 1.0 / taxonCount;
        for (int i = 0; i < taxonCount; i++)
        {
            abundances[$"Taxon{i}"] = proportion;
        }

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        double expectedShannon = Math.Log(taxonCount);
        double expectedSimpson = 1.0 / taxonCount;

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(taxonCount), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(expectedShannon).Within(1e-6), "Shannon = ln(S)");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(expectedSimpson).Within(1e-9), "Simpson = 1/S");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(taxonCount).Within(0.001), "InverseSimpson = S");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(1.0).Within(1e-6), "Pielou = 1.0");
        });
    }

    /// <summary>
    /// C2: Numerical stability with very small abundances.
    /// H = -(0.999999·ln(0.999999) + 0.000001·ln(0.000001))
    /// λ = 0.999999² + 0.000001²
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_VerySmallAbundances_NumericallyStable()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Dominant", 0.999999 },
            { "VeryRare", 0.000001 }
        };

        double expectedShannon = -(0.999999 * Math.Log(0.999999) + 0.000001 * Math.Log(0.000001));
        double expectedSimpson = 0.999999 * 0.999999 + 0.000001 * 0.000001;
        double expectedInvSimpson = 1.0 / expectedSimpson;
        double expectedPielou = expectedShannon / Math.Log(2);

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(2), "ObservedSpecies");
            Assert.That(diversity.ShannonIndex, Is.EqualTo(expectedShannon).Within(1e-10), "Shannon");
            Assert.That(diversity.SimpsonIndex, Is.EqualTo(expectedSimpson).Within(1e-10), "Simpson");
            Assert.That(diversity.InverseSimpson, Is.EqualTo(expectedInvSimpson).Within(1e-10), "InverseSimpson");
            Assert.That(diversity.PielouEvenness, Is.EqualTo(expectedPielou).Within(1e-10), "Pielou");
            Assert.That(double.IsFinite(diversity.ShannonIndex), Is.True, "Shannon is finite");
            Assert.That(double.IsFinite(diversity.SimpsonIndex), Is.True, "Simpson is finite");
        });
    }

    /// <summary>
    /// M19: Chao1 with count data containing singletons and doubletons.
    /// Evidence: Chao (1984) — S_Chao1 = S_obs + f1²/(2·f2).
    /// Data: {50, 30, 1, 1, 2} → S_obs=5, f1=2, f2=1 → Chao1 = 5 + 4/2 = 7.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_CountDataWithSingletons_Chao1ExceedsObserved()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Dominant1", 50 },
            { "Dominant2", 30 },
            { "Singleton1", 1 },
            { "Singleton2", 1 },
            { "Doubleton1", 2 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(5), "ObservedSpecies");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(7.0).Within(1e-10),
                "Chao1 = 5 + 2²/(2·1) = 7");
            Assert.That(diversity.Chao1Estimate, Is.GreaterThan(diversity.ObservedSpecies),
                "Chao1 > ObservedSpecies when singletons present");
        });
    }

    /// <summary>
    /// M19: Chao1 bias-corrected form when f2 = 0.
    /// Evidence: bias-corrected Chao1 (Chao 1987; EstimateS; scikit-bio chao1) — S_obs + f1·(f1−1)/(2(f2+1)) = S_obs + f1·(f1−1)/2 when f2=0.
    /// Data: {100, 1, 1, 1} → S_obs=4, f1=3, f2=0 → Chao1 = 4 + 3·2/2 = 7.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_CountDataNoDoubletons_Chao1BiasCorrected()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Dominant", 100 },
            { "Singleton1", 1 },
            { "Singleton2", 1 },
            { "Singleton3", 1 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(4), "ObservedSpecies");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(7.0).Within(1e-10),
                "Chao1 = 4 + 3·2/2 = 7 (bias-corrected)");
        });
    }

    /// <summary>
    /// M19: Chao1 equals ObservedSpecies when no singletons (f1=0).
    /// Evidence: Chao (1984) — when f1=0, correction term is 0.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_CountDataNoSingletons_Chao1EqualsObserved()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Species1", 50 },
            { "Species2", 30 },
            { "Species3", 20 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(diversity.ObservedSpecies, Is.EqualTo(3), "ObservedSpecies");
            Assert.That(diversity.Chao1Estimate, Is.EqualTo(3.0).Within(1e-10),
                "Chao1 = S_obs when f1 = 0");
        });
    }

    /// <summary>
    /// M19: Chao1 for proportional data returns ObservedSpecies.
    /// Evidence: Chao (1984) formula requires integer counts;
    /// fractional abundances have no meaningful singletons/doubletons.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_ProportionalData_Chao1EqualsObserved()
    {
        var abundances = new Dictionary<string, double>
        {
            { "Species1", 0.5 },
            { "Species2", 0.3 },
            { "Species3", 0.2 }
        };

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.That(diversity.Chao1Estimate, Is.EqualTo(3.0).Within(1e-10),
            "Chao1 = S_obs for proportional data");
    }

    /// <summary>
    /// M23: Chao1 with f1 &gt; 46340 singletons must not overflow Int32 (f1² &gt; 2³¹−1).
    /// Reference: scikit-bio 0.7.4 <c>chao1([1]*50000 + [2]*3 + [10], bias_corrected=False)</c>
    /// = 50004 + 50000²/(2·3) = 416716670.6666667; and with f2 = 0,
    /// <c>chao1([1]*50000 + [10], bias_corrected=False)</c> = 50001 + 50000·49999/2 = 1250025001.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_ManySingletons_Chao1DoesNotOverflow()
    {
        var withDoubletons = new Dictionary<string, double>();
        for (int i = 0; i < 50000; i++) withDoubletons[$"s{i}"] = 1;
        for (int i = 0; i < 3; i++) withDoubletons[$"d{i}"] = 2;
        withDoubletons["big"] = 10;

        var noDoubletons = new Dictionary<string, double>();
        for (int i = 0; i < 50000; i++) noDoubletons[$"s{i}"] = 1;
        noDoubletons["big"] = 10;

        var a = MetagenomicsAnalyzer.CalculateAlphaDiversity(withDoubletons);
        var b = MetagenomicsAnalyzer.CalculateAlphaDiversity(noDoubletons);

        Assert.Multiple(() =>
        {
            Assert.That(a.Chao1Estimate, Is.EqualTo(416716670.6666667).Within(1e-6), "f2 > 0 branch");
            Assert.That(b.Chao1Estimate, Is.EqualTo(1250025001.0).Within(1e-6), "f2 = 0 branch");
        });
    }

    /// <summary>
    /// M24: full metric vector cross-checked against scikit-bio 0.7.4 on counts {5,3,2,1,1,1,4}:
    /// shannon (base e) = 1.7582428597165525, dominance = 0.19723183391003463,
    /// inv_simpson = 5.070175438596491, pielou_e = 0.9035580910917864, sobs = 7,
    /// chao1(bias_corrected=False) = 7 + 3²/(2·1) = 11.5.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_CountVector_MatchesScikitBio()
    {
        var counts = new[] { 5.0, 3, 2, 1, 1, 1, 4 };
        var abundances = counts.Select((c, i) => (c, i)).ToDictionary(t => $"t{t.i}", t => t.c);

        var d = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            Assert.That(d.ShannonIndex, Is.EqualTo(1.7582428597165525).Within(1e-12));
            Assert.That(d.SimpsonIndex, Is.EqualTo(0.19723183391003463).Within(1e-12));
            Assert.That(d.InverseSimpson, Is.EqualTo(5.070175438596491).Within(1e-12));
            Assert.That(d.PielouEvenness, Is.EqualTo(0.9035580910917864).Within(1e-12));
            Assert.That(d.ObservedSpecies, Is.EqualTo(7));
            Assert.That(d.Chao1Estimate, Is.EqualTo(11.5).Within(1e-12));
        });
    }

    #endregion

    #region Invariant Tests

    /// <summary>
    /// M16-M19: All results satisfy theoretical bounds.
    /// Evidence: Shannon ≥ 0, Simpson ∈ [0,1], Pielou ∈ [0,1], Chao1 ≥ S.
    /// </summary>
    [TestCase(0.5, 0.5)]
    [TestCase(0.9, 0.1)]
    [TestCase(0.25, 0.25, 0.25, 0.25)]
    [TestCase(0.7, 0.2, 0.1)]
    [TestCase(0.99, 0.01)]
    [TestCase(1.0)]
    public void CalculateAlphaDiversity_VariousDistributions_SatisfyTheoreticalBounds(params double[] proportions)
    {
        var abundances = new Dictionary<string, double>();
        for (int i = 0; i < proportions.Length; i++)
        {
            abundances[$"Species{i}"] = proportions[i];
        }

        var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

        Assert.Multiple(() =>
        {
            // M16: Shannon ≥ 0
            Assert.That(diversity.ShannonIndex, Is.GreaterThanOrEqualTo(0), "Shannon ≥ 0");

            // M17: Simpson ∈ [0, 1]
            Assert.That(diversity.SimpsonIndex, Is.InRange(0, 1), "Simpson ∈ [0, 1]");

            // M18: Pielou ∈ [0, 1] (for S > 1) or = 0 (for S ≤ 1)
            Assert.That(diversity.PielouEvenness, Is.InRange(0, 1), "Pielou ∈ [0, 1]");

            // M19: Chao1 ≥ ObservedSpecies
            Assert.That(diversity.Chao1Estimate, Is.GreaterThanOrEqualTo(diversity.ObservedSpecies),
                "Chao1 ≥ ObservedSpecies");

            // InverseSimpson ≥ 1 when Simpson > 0
            if (diversity.SimpsonIndex > 0)
            {
                Assert.That(diversity.InverseSimpson, Is.GreaterThanOrEqualTo(1), "InverseSimpson ≥ 1");
            }

            // All values finite
            Assert.That(double.IsFinite(diversity.ShannonIndex), Is.True, "Shannon finite");
            Assert.That(double.IsFinite(diversity.SimpsonIndex), Is.True, "Simpson finite");
            Assert.That(double.IsFinite(diversity.InverseSimpson), Is.True, "InverseSimpson finite");
            Assert.That(double.IsFinite(diversity.PielouEvenness), Is.True, "Pielou finite");
        });
    }

    /// <summary>
    /// S2: Shannon increases with increasing richness for even distribution.
    /// Evidence: Shannon theory — more species = more uncertainty.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_EvenDistribution_ShannonIncreasesWithRichness()
    {
        double previousShannon = 0;

        foreach (int speciesCount in new[] { 1, 2, 4, 8, 16 })
        {
            var abundances = new Dictionary<string, double>();
            double proportion = 1.0 / speciesCount;
            for (int i = 0; i < speciesCount; i++)
            {
                abundances[$"Species{i}"] = proportion;
            }

            var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

            if (speciesCount > 1)
            {
                Assert.That(diversity.ShannonIndex, Is.GreaterThan(previousShannon),
                    $"Shannon for S={speciesCount} should exceed S={speciesCount / 2}");
            }

            previousShannon = diversity.ShannonIndex;
        }
    }

    /// <summary>
    /// S3: Simpson decreases with increasing richness for even distribution.
    /// Evidence: Simpson theory — more species = less dominance.
    /// </summary>
    [Test]
    public void CalculateAlphaDiversity_EvenDistribution_SimpsonDecreasesWithRichness()
    {
        double previousSimpson = 1.0;

        foreach (int speciesCount in new[] { 1, 2, 4, 8, 16 })
        {
            var abundances = new Dictionary<string, double>();
            double proportion = 1.0 / speciesCount;
            for (int i = 0; i < speciesCount; i++)
            {
                abundances[$"Species{i}"] = proportion;
            }

            var diversity = MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances);

            if (speciesCount > 1)
            {
                Assert.That(diversity.SimpsonIndex, Is.LessThan(previousSimpson),
                    $"Simpson for S={speciesCount} should be less than S={speciesCount / 2}");
            }

            previousSimpson = diversity.SimpsonIndex;
        }
    }

    #endregion

    #region A1-18: bias-corrected Chao1, input validation, trace abundances

    // scikit-bio 0.7.4 alpha.chao1(counts, bias_corrected=True / False);
    // tools/review/oracles/B17/chao1_oracle.py.
    [TestCase(new double[] { 1, 1, 2, 5 }, 4.5, 6.0)]
    [TestCase(new double[] { 1, 1, 2, 2, 2, 7 }, 6.25, 6.666666666666667)]
    [TestCase(new double[] { 1, 1, 1, 1, 2 }, 8.0, 13.0)]
    [TestCase(new double[] { 1, 1, 1 }, 6.0, 6.0)]
    [TestCase(new double[] { 5, 3, 0 }, 2.0, 2.0)]
    public void CalculateAlphaDiversity_Chao1Variants_MatchScikitBio(double[] counts, double corrected, double classic)
    {
        var abundances = counts.Select((v, i) => (i, v)).ToDictionary(p => "t" + p.i, p => p.v);

        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances, biasCorrectedChao1: true).Chao1Estimate,
                Is.EqualTo(corrected).Within(1e-12));
            Assert.That(MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances).Chao1Estimate,
                Is.EqualTo(classic).Within(1e-12));
        });
    }

    [TestCase(-1.0)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void CalculateAlphaDiversity_InvalidAbundance_ThrowsLikeBeta(double value)
    {
        var abundances = new Dictionary<string, double> { ["a"] = 3, ["b"] = value };

        Assert.Throws<System.ArgumentOutOfRangeException>(
            () => MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances));
    }

    // A trace value is an observed taxon (scikit-bio sobs: counts != 0) but not an integer count, so the
    // vector is not count data: no singleton / doubleton correction.
    [Test]
    public void CalculateAlphaDiversity_TraceAbundance_IsObservedButNotACount()
    {
        var d = MetagenomicsAnalyzer.CalculateAlphaDiversity(
            new Dictionary<string, double> { ["a"] = 1e-12, ["b"] = 1, ["c"] = 1 });

        Assert.Multiple(() =>
        {
            Assert.That(d.ObservedSpecies, Is.EqualTo(3));
            Assert.That(d.Chao1Estimate, Is.EqualTo(3.0));
        });
    }

    #endregion
}
