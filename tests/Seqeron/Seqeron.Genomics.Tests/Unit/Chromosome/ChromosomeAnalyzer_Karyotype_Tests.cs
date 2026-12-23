namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for ChromosomeAnalyzer karyotype analysis methods.
/// Test Unit: CHROM-KARYO-001
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_Karyotype_Tests
{
    #region AnalyzeKaryotype Tests

    [Test]
    [Description("Normal diploid karyotype with autosome pairs and sex chromosomes")]
    public void AnalyzeKaryotype_WithNormalDiploidSet_ReturnsCorrectCounts()
    {
        // Arrange - diploid set with 2 autosome pairs + XY sex chromosomes
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 248956422, false),
            ("chr1_2", 248956422, false),
            ("chr2_1", 242193529, false),
            ("chr2_2", 242193529, false),
            ("chrX", 156040895, true),
            ("chrY", 57227415, true)
        };

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.TotalChromosomes, Is.EqualTo(6));
            Assert.That(result.AutosomeCount, Is.EqualTo(4));
            Assert.That(result.SexChromosomes.Count, Is.EqualTo(2));
            Assert.That(result.HasAneuploidy, Is.False);
            Assert.That(result.Abnormalities, Is.Empty);
            Assert.That(result.PloidyLevel, Is.EqualTo(2));
        });
    }

    [Test]
    [Description("Trisomy (3 copies of a chromosome) is detected as aneuploidy")]
    public void AnalyzeKaryotype_WithTrisomy_DetectsAneuploidy()
    {
        // Arrange - Trisomy 21 (Down syndrome scenario)
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr21_1", 46709983, false),
            ("chr21_2", 46709983, false),
            ("chr21_3", 46709983, false) // Extra copy = Trisomy
        };

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.TotalChromosomes, Is.EqualTo(3));
            Assert.That(result.AutosomeCount, Is.EqualTo(3));
            Assert.That(result.Abnormalities.Count, Is.EqualTo(1));
            Assert.That(result.Abnormalities[0], Is.EqualTo("Trisomy chr21"));
        });
    }

    [Test]
    [Description("Monosomy (1 copy of a chromosome) is detected as aneuploidy")]
    public void AnalyzeKaryotype_WithMonosomy_DetectsAneuploidy()
    {
        // Arrange - Monosomy (only one copy when diploid expected)
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 248956422, false) // Only one copy = Monosomy
        };

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.TotalChromosomes, Is.EqualTo(1));
            Assert.That(result.AutosomeCount, Is.EqualTo(1));
            Assert.That(result.Abnormalities.Count, Is.EqualTo(1));
            Assert.That(result.Abnormalities[0], Is.EqualTo("Monosomy chr1"));
        });
    }

    [Test]
    [Description("Empty input returns empty karyotype with no aneuploidy")]
    public void AnalyzeKaryotype_EmptyInput_ReturnsEmptyKaryotype()
    {
        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(
            Enumerable.Empty<(string, long, bool)>());

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.TotalChromosomes, Is.EqualTo(0));
            Assert.That(result.AutosomeCount, Is.EqualTo(0));
            Assert.That(result.SexChromosomes, Is.Empty);
            Assert.That(result.HasAneuploidy, Is.False);
            Assert.That(result.Abnormalities, Is.Empty);
            Assert.That(result.TotalGenomeSize, Is.EqualTo(0));
        });
    }

    [Test]
    [Description("Sex chromosomes are correctly separated from autosomes")]
    public void AnalyzeKaryotype_CorrectlySeparatesSexChromosomes()
    {
        // Arrange
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 248956422, false),
            ("chr1_2", 248956422, false),
            ("chrX", 156040895, true),
            ("chrY", 57227415, true)
        };

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.SexChromosomes, Contains.Item("chrX"));
            Assert.That(result.SexChromosomes, Contains.Item("chrY"));
            Assert.That(result.AutosomeCount, Is.EqualTo(2));
        });
    }

    [Test]
    [Description("Total genome size is sum of all chromosome lengths")]
    public void AnalyzeKaryotype_CalculatesTotalGenomeSizeCorrectly()
    {
        // Arrange
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false),
            ("chr2_1", 50000, false),
            ("chr2_2", 50000, false)
        };
        long expectedTotalSize = 300000;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.That(result.TotalGenomeSize, Is.EqualTo(expectedTotalSize));
    }

    [Test]
    [Description("Mean chromosome length is calculated correctly")]
    public void AnalyzeKaryotype_CalculatesMeanLengthCorrectly()
    {
        // Arrange
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false),
            ("chr2_1", 200000, false),
            ("chr2_2", 200000, false)
        };
        double expectedMean = 150000.0;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.That(result.MeanChromosomeLength, Is.EqualTo(expectedMean));
    }

    [Test]
    [Description("Custom ploidy level (e.g., tetraploid) works correctly")]
    public void AnalyzeKaryotype_WithTetraploidExpectation_DetectsCorrectly()
    {
        // Arrange - 4 copies of each chromosome (tetraploid)
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false),
            ("chr1_3", 100000, false),
            ("chr1_4", 100000, false)
        };

        // Act - expect tetraploid (4 copies)
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes, expectedPloidyLevel: 4);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.False);
            Assert.That(result.PloidyLevel, Is.EqualTo(4));
            Assert.That(result.TotalChromosomes, Is.EqualTo(4));
            Assert.That(result.AutosomeCount, Is.EqualTo(4));
            Assert.That(result.Abnormalities, Is.Empty);
        });
    }

    [Test]
    [Description("Multiple chromosome groups with mixed aneuploidy")]
    public void AnalyzeKaryotype_WithMultipleAneuploidies_DetectsAll()
    {
        // Arrange - Trisomy chr21, Monosomy chr22
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr21_1", 46709983, false),
            ("chr21_2", 46709983, false),
            ("chr21_3", 46709983, false), // Trisomy
            ("chr22_1", 50818468, false)  // Monosomy
        };

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.Abnormalities.Count, Is.EqualTo(2));
            Assert.That(result.Abnormalities, Has.Some.Contains("Trisomy"));
            Assert.That(result.Abnormalities, Has.Some.Contains("Monosomy"));
        });
    }

    [Test]
    [Description("Tetrasomy (4 copies) uses correct ISCN nomenclature per Wikipedia Aneuploidy")]
    public void AnalyzeKaryotype_WithTetrasomy_UsesCorrectTerm()
    {
        // Arrange - 4 copies of chr18 in a diploid organism = Tetrasomy
        // Source: Wikipedia Aneuploidy Terminology table ("4/5: Tetrasomy/Pentasomy")
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr18_1", 80373285, false),
            ("chr18_2", 80373285, false),
            ("chr18_3", 80373285, false),
            ("chr18_4", 80373285, false)
        };

        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.Abnormalities, Has.Some.Contains("Tetrasomy"));
            Assert.That(result.Abnormalities, Has.None.Contains("Trisomy"),
                "4 copies must be Tetrasomy, not Trisomy");
        });
    }

    [Test]
    [Description("Pentasomy (5 copies) uses correct ISCN nomenclature per Wikipedia Aneuploidy")]
    public void AnalyzeKaryotype_WithPentasomy_UsesCorrectTerm()
    {
        // Arrange - 5 copies of chrX = Pentasomy (e.g., XXXXX documented in humans)
        // Source: Wikipedia Aneuploidy ("sex chromosome tetrasomy and pentasomy have been reported")
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr21_1", 46709983, false),
            ("chr21_2", 46709983, false),
            ("chr21_3", 46709983, false),
            ("chr21_4", 46709983, false),
            ("chr21_5", 46709983, false)
        };

        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.Abnormalities, Has.Some.Contains("Pentasomy"));
            Assert.That(result.Abnormalities, Has.None.Contains("Trisomy"),
                "5 copies must be Pentasomy, not Trisomy");
        });
    }

    [Test]
    [Description("In tetraploid context, 3 copies is Trisomy (absolute count), not Monosomy")]
    public void AnalyzeKaryotype_TetraploidWithMissing_UsesAbsoluteTerminology()
    {
        // Arrange - In a tetraploid organism (expected=4), having 3 copies of chr1
        // Source: Wikipedia Aneuploidy terminology is based on absolute copy count
        // 3 copies = Trisomy regardless of expected ploidy
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false),
            ("chr1_3", 100000, false) // 3 copies in tetraploid = Trisomy
        };

        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes, expectedPloidyLevel: 4);

        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.Abnormalities, Has.Some.Contains("Trisomy"),
                "3 copies must be called Trisomy even when expected ploidy is 4");
            Assert.That(result.Abnormalities, Has.None.Contains("Monosomy"),
                "Term should reflect absolute count (3=Trisomy), not relative deficit");
        });
    }

    [Test]
    [Description("Disomy (2 copies) uses correct ISCN nomenclature in non-diploid context")]
    public void AnalyzeKaryotype_WithDisomyInTetraploid_UsesCorrectTerm()
    {
        // Arrange - 2 copies of chr1 in a tetraploid organism = Disomy
        // Per Wikipedia Aneuploidy: 2 copies = Disomy (normal for diploid, aneuploidy for tetraploid)
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false)
        };

        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes, expectedPloidyLevel: 4);

        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.Abnormalities.Count, Is.EqualTo(1));
            Assert.That(result.Abnormalities[0], Is.EqualTo("Disomy chr1"));
        });
    }

    [Test]
    [Description("Invariant: TotalChromosomes = AutosomeCount + SexChromosomes.Count")]
    public void AnalyzeKaryotype_Invariant_TotalEqualsAutosomesPlusSexChromosomes()
    {
        // Arrange
        var chromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 248956422, false),
            ("chr1_2", 248956422, false),
            ("chr2_1", 242193529, false),
            ("chr2_2", 242193529, false),
            ("chr3_1", 198295559, false),
            ("chr3_2", 198295559, false),
            ("chrX", 156040895, true),
            ("chrY", 57227415, true)
        };

        // Act
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes);

        // Assert - Invariant check
        Assert.That(result.TotalChromosomes,
            Is.EqualTo(result.AutosomeCount + result.SexChromosomes.Count),
            "TotalChromosomes must equal AutosomeCount + SexChromosomes.Count");
    }

    [Test]
    [Description("Invariant: HasAneuploidy correlates with non-empty Abnormalities")]
    public void AnalyzeKaryotype_Invariant_AneuploidyCorrelatesWithAbnormalities()
    {
        // Arrange - Normal karyotype
        var normalChromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false)
        };

        // Arrange - Abnormal karyotype
        var abnormalChromosomes = new List<(string Name, long Length, bool IsSexChromosome)>
        {
            ("chr1_1", 100000, false),
            ("chr1_2", 100000, false),
            ("chr1_3", 100000, false) // Trisomy
        };

        // Act
        var normalResult = ChromosomeAnalyzer.AnalyzeKaryotype(normalChromosomes);
        var abnormalResult = ChromosomeAnalyzer.AnalyzeKaryotype(abnormalChromosomes);

        // Assert
        Assert.Multiple(() =>
        {
            // Normal: no aneuploidy, empty abnormalities
            Assert.That(normalResult.HasAneuploidy, Is.False);
            Assert.That(normalResult.Abnormalities, Is.Empty);

            // Abnormal: has aneuploidy, non-empty abnormalities
            Assert.That(abnormalResult.HasAneuploidy, Is.True);
            Assert.That(abnormalResult.Abnormalities, Is.Not.Empty);
        });
    }

    #endregion

    #region DetectPloidy Tests

    [Test]
    [Description("Diploid depth (ratio = 1.0) returns ploidy 2 with perfect confidence")]
    public void DetectPloidy_WithDiploidDepth_ReturnsPloidy2()
    {
        // Arrange - Uniform depth at expected diploid level
        // ratio = 1.0, ratio×2 = 2.0, ploidy = round(2.0) = 2
        // frac = |2.0 − 2| = 0, confidence = 1.0 − 0 = 1.0
        var depths = Enumerable.Repeat(1.0, 100);

        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(2));
            Assert.That(confidence, Is.EqualTo(1.0));
        });
    }

    [Test]
    [Description("Tetraploid depth (ratio = 2.0) returns ploidy 4 with perfect confidence")]
    public void DetectPloidy_WithTetraploidDepth_ReturnsPloidy4()
    {
        // Arrange - Depth at 2x expected diploid level
        // ratio = 2.0, ratio×2 = 4.0, ploidy = round(4.0) = 4
        // frac = |4.0 − 4| = 0, confidence = 1.0 − 0 = 1.0
        var depths = Enumerable.Repeat(2.0, 100);

        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(4));
            Assert.That(confidence, Is.EqualTo(1.0));
        });
    }

    [Test]
    [Description("Haploid depth (ratio = 0.5) returns ploidy 1 with perfect confidence")]
    public void DetectPloidy_WithHaploidDepth_ReturnsPloidy1()
    {
        // Arrange - Depth at 0.5x expected diploid level
        // ratio = 0.5, ratio×2 = 1.0, ploidy = round(1.0) = 1
        // frac = |1.0 − 1| = 0, confidence = 1.0 − 0 = 1.0
        var depths = Enumerable.Repeat(0.5, 100);

        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(1));
            Assert.That(confidence, Is.EqualTo(1.0));
        });
    }

    [Test]
    [Description("Triploid depth (ratio = 1.5) returns ploidy 3 with perfect confidence")]
    public void DetectPloidy_WithTriploidDepth_ReturnsPloidy3()
    {
        // Arrange - Depth at 1.5x expected diploid level
        // ratio = 1.5, ratio×2 = 3.0, ploidy = round(3.0) = 3
        // frac = |3.0 − 3| = 0, confidence = 1.0 − 0 = 1.0
        var depths = Enumerable.Repeat(1.5, 100);

        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(3));
            Assert.That(confidence, Is.EqualTo(1.0));
        });
    }

    [Test]
    [Description("Empty input returns default diploid with zero confidence")]
    public void DetectPloidy_EmptyInput_ReturnsDefault()
    {
        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(
            Enumerable.Empty<double>());

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(2), "Default ploidy should be diploid (2)");
            Assert.That(confidence, Is.EqualTo(0), "Confidence should be 0 for empty input");
        });
    }

    [Test]
    [Description("High ploidy values are clamped to maximum of 8")]
    public void DetectPloidy_ExtremeHighDepth_ClampedToMax()
    {
        // Arrange - Very high depth (would suggest ploidy > 8)
        var depths = Enumerable.Repeat(10.0, 100); // 10x depth = would be 20-ploid

        // Act
        // ratio = 10.0, ratio×2 = 20.0, raw ploidy = 20 → clamped to 8
        // frac = |20.0 − 8| = 12.0, confidence = max(0, 1.0 − 24.0) = 0
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(8), "Ploidy should be clamped to 8");
            Assert.That(confidence, Is.EqualTo(0), "Extreme depth gives zero confidence");
        });
    }

    [Test]
    [Description("Very low ploidy values are clamped to minimum of 1")]
    public void DetectPloidy_ExtremeLowDepth_ClampedToMin()
    {
        // Arrange - Very low depth
        var depths = Enumerable.Repeat(0.1, 100);

        // Act
        // ratio = 0.1, ratio×2 = 0.2, raw ploidy = 0 → clamped to 1
        // frac = |0.2 − 1| = 0.8, confidence = max(0, 1.0 − 1.6) = 0
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(1), "Ploidy should be clamped to 1");
            Assert.That(confidence, Is.EqualTo(0), "Extreme depth gives zero confidence");
        });
    }

    [Test]
    [Description("Ratio between ploidy levels produces lower confidence than clean ratio")]
    public void DetectPloidy_WithBetweenPloidyRatio_ReducedConfidence()
    {
        // Arrange - Depth at 1.2× (between diploid 1.0× and triploid 1.5×)
        // ratio = 1.2, ratio×2 = 2.4, ploidy = round(2.4) = 2
        // frac = |2.4 − 2| = 0.4, confidence = 1.0 − 0.4×2 = 0.2
        var betweenDepths = Enumerable.Repeat(1.2, 100);

        // Clean diploid for comparison (confidence = 1.0)
        var cleanDepths = Enumerable.Repeat(1.0, 100);

        // Act
        var (betweenPloidy, betweenConfidence) = ChromosomeAnalyzer.DetectPloidy(betweenDepths);
        var (cleanPloidy, cleanConfidence) = ChromosomeAnalyzer.DetectPloidy(cleanDepths);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(betweenPloidy, Is.EqualTo(2), "Still classified as diploid");
            Assert.That(betweenConfidence, Is.EqualTo(0.2).Within(1e-10),
                "Between-ploidy ratio gives low confidence");
            Assert.That(cleanConfidence, Is.EqualTo(1.0), "Clean ratio gives perfect confidence");
            Assert.That(betweenConfidence, Is.LessThan(cleanConfidence),
                "Between-ploidy confidence < clean confidence");
        });
    }

    [Test]
    [Description("Invariant: PloidyLevel is always in range [1, 8]")]
    [TestCase(0.1)]
    [TestCase(0.5)]
    [TestCase(1.0)]
    [TestCase(2.0)]
    [TestCase(4.0)]
    [TestCase(10.0)]
    public void DetectPloidy_Invariant_PloidyAlwaysInValidRange(double depthValue)
    {
        // Arrange
        var depths = Enumerable.Repeat(depthValue, 100);

        // Act
        var (ploidy, _) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.That(ploidy, Is.InRange(1, 8));
    }

    [Test]
    [Description("Invariant: Confidence is always in range [0, 1]")]
    [TestCase(0.1)]
    [TestCase(0.5)]
    [TestCase(1.0)]
    [TestCase(1.25)]
    [TestCase(2.0)]
    public void DetectPloidy_Invariant_ConfidenceAlwaysInValidRange(double depthValue)
    {
        // Arrange
        var depths = Enumerable.Repeat(depthValue, 100);

        // Act
        var (_, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert
        Assert.That(confidence, Is.InRange(0, 1));
    }

    [Test]
    [Description("Single value input works correctly")]
    public void DetectPloidy_SingleValue_WorksCorrectly()
    {
        // Arrange
        var depths = new[] { 1.0 };

        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths);

        // Assert — single value median = 1.0, ratio = 1.0 → ploidy 2, confidence 1.0
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(2));
            Assert.That(confidence, Is.EqualTo(1.0));
        });
    }

    [Test]
    [Description("Custom expected diploid depth works correctly")]
    public void DetectPloidy_WithCustomExpectedDepth_WorksCorrectly()
    {
        // Arrange - Depths at 60x when expecting 30x for diploid
        var depths = Enumerable.Repeat(60.0, 100);
        double expectedDiploidDepth = 30.0;

        // Act
        var (ploidy, confidence) = ChromosomeAnalyzer.DetectPloidy(depths, expectedDiploidDepth);

        // Assert — ratio = 60/30 = 2.0, ratio×2 = 4.0, ploidy = 4, confidence = 1.0
        Assert.Multiple(() =>
        {
            Assert.That(ploidy, Is.EqualTo(4));
            Assert.That(confidence, Is.EqualTo(1.0));
        });
    }

    #endregion

    #region B19 review: sex-chromosome aneuploidy, copy-suffix parsing, validation

    private static List<(string Name, long Length, bool IsSexChromosome)> WithDisomicAutosome(params string[] sexChromosomes)
    {
        var list = new List<(string Name, long Length, bool IsSexChromosome)> { ("chr1_1", 100, false), ("chr1_2", 100, false) };
        list.AddRange(sexChromosomes.Select(n => (n, 50L, true)));
        return list;
    }

    // Sex-chromosome aneuploidies are named by the total number of sex chromosomes: 45,X (monosomy); "the three
    // trisomies 47,XXX; 47,XXY; and 47,XYY" (PMC10491423); 48,XXYY tetrasomy; 49,XXXXY pentasomy. 46,XX / 46,XY are euploid.
    [TestCase("chrX", "Monosomy chrX")]
    [TestCase("chrX_1,chrX_2,chrX_3", "Trisomy chrX")]
    [TestCase("chrX_1,chrX_2,chrY", "Trisomy sex chromosomes (chrX, chrX, chrY)")]
    [TestCase("chrY_1,chrX,chrY_2", "Trisomy sex chromosomes (chrX, chrY, chrY)")]
    [TestCase("chrX_1,chrX_2,chrY_1,chrY_2", "Tetrasomy sex chromosomes (chrX, chrX, chrY, chrY)")]
    [TestCase("chrX_1,chrX_2,chrX_3,chrX_4,chrY", "Pentasomy sex chromosomes (chrX, chrX, chrX, chrX, chrY)")]
    public void AnalyzeKaryotype_SexChromosomeAneuploidy_IsReported(string sexChromosomes, string expected)
    {
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome(sexChromosomes.Split(',')));

        Assert.Multiple(() =>
        {
            Assert.That(result.HasAneuploidy, Is.True);
            Assert.That(result.Abnormalities, Is.EqualTo(new[] { expected }));
        });
    }

    // The total of 2 is normal, the composition is not: "46, YY embryos are presumed to be non-viable" (PMC9784364); a conceptus
    // has the X of the egg (in birds the Z of the sperm).
    [TestCase("chrY_1,chrY_2", 2, "Nullisomy chrX")]
    [TestCase("Y_1,Y_2", 2, "Nullisomy X")]
    [TestCase("chry_1,chry_2", 2, "Nullisomy chrx")]
    [TestCase("chrW_1,chrW_2", 2, "Nullisomy chrZ")]
    [TestCase("chrY", 2, "Monosomy chrY;Nullisomy chrX")]
    [TestCase("chrY_1,chrY_2,chrY_3", 3, "Nullisomy chrX")]
    [TestCase("chrX,chrY_1,chrY_2", 3, "")]
    [TestCase("chrY", 1, "")]
    [TestCase("chrY1,chrY2", 2, "")]
    public void AnalyzeKaryotype_SexChromosomeComposition_IsChecked(string sexChromosomes, int ploidy, string expected)
    {
        var chromosomes = Enumerable.Range(1, ploidy).Select(i => ($"chr1_{i}", 100L, false))
            .Concat(sexChromosomes.Split(',').Select(n => (n, 50L, true)));

        var result = ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes, ploidy);

        Assert.Multiple(() =>
        {
            Assert.That(string.Join(";", result.Abnormalities), Is.EqualTo(expected));
            Assert.That(result.HasAneuploidy, Is.EqualTo(expected.Length > 0));
        });
    }

    [TestCase("chrX,chrY")]
    [TestCase("chrX_1,chrX_2")]
    [TestCase("chrZ,chrW")]
    public void AnalyzeKaryotype_EuploidSexChromosomes_NoAneuploidy(string sexChromosomes)
    {
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome(sexChromosomes.Split(',')));

        Assert.That(result.Abnormalities, Is.Empty);
    }

    // RefSeq accessions are "two letters, underscore, 6+ digits" (NLM); the digits identify the molecule and are
    // not a copy index. Before: both chromosomes collapsed into one group "NC", a false disomy.
    [Test]
    public void AnalyzeKaryotype_VersionlessRefSeqAccessions_AreDistinctChromosomes()
    {
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(new[]
        {
            ("NC_000001", 100L, false), ("NC_000002", 100L, false)
        });

        Assert.That(result.Abnormalities, Is.EqualTo(new[] { "Monosomy NC_000001", "Monosomy NC_000002" }));
    }

    // A copy suffix is "_" + decimal digits: signs and blanks are part of the name.
    [Test]
    public void AnalyzeKaryotype_SignedOrPaddedSuffix_IsNotACopySuffix()
    {
        var result = ChromosomeAnalyzer.AnalyzeKaryotype(new[]
        {
            ("scaf_-1", 100L, false), ("scaf_ 2", 100L, false)
        });

        Assert.That(result.Abnormalities, Is.EqualTo(new[] { "Monosomy scaf_-1", "Monosomy scaf_ 2" }));
    }

    [TestCase(0)]
    [TestCase(-2)]
    public void AnalyzeKaryotype_NonPositivePloidy_Throws(int ploidy)
        => Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome(), ploidy));

    // A NaN depth used to sort first and shift the median: {1, 1, 2, 2, NaN} gave median 1 (ploidy 2, confidence 1);
    // {2, 2, NaN, NaN, NaN} gave ploidy 1 with confidence NaN. Negative depth is impossible.
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(-0.5)]
    public void DetectPloidy_InvalidDepth_Throws(double bad)
        => Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.DetectPloidy(new[] { 1.0, 1.0, 2.0, 2.0, bad }));

    [TestCase(0.0)]
    [TestCase(-1.0)]
    [TestCase(double.NaN)]
    public void DetectPloidy_InvalidExpectedDepth_Throws(double expected)
        => Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.DetectPloidy(new[] { 1.0 }, expected));

    // Reference: numpy.median / numpy.round (tools/review/oracles/B19/karyo_ploidy_oracle.py).
    [TestCase(new[] { 2.0, 1.0, 2.0, 1.0 }, 3, 1.0)]
    [TestCase(new[] { 1.2, 0.9, 3.1, 1.3 }, 2, 0.0)]
    [TestCase(new[] { 1.25 }, 2, 0.0)]
    [TestCase(new[] { 1.75 }, 4, 0.0)]
    public void DetectPloidy_MatchesNumpyMedianAndRound(double[] depths, int ploidy, double confidence)
    {
        var result = ChromosomeAnalyzer.DetectPloidy(depths);
        Assert.Multiple(() =>
        {
            Assert.That(result.PloidyLevel, Is.EqualTo(ploidy));
            Assert.That(result.Confidence, Is.EqualTo(confidence).Within(1e-12));
        });
    }

    [Test]
    public void DetectPloidy_MaxPloidy_RaisesTheClamp()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.DetectPloidy(new[] { 6.0 }), Is.EqualTo((8, 0.0)));
            Assert.That(ChromosomeAnalyzer.DetectPloidy(new[] { 6.0 }, maxPloidy: 12), Is.EqualTo((12, 1.0)));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.DetectPloidy(new[] { 6.0 }, maxPloidy: 0));
        });
    }

    [Test]
    public void AnalyzeKaryotype_ExpectedAutosomes_MissingOneIsNullisomy()
    {
        var chromosomes = WithDisomicAutosome("chrX", "chrY");

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes, expectedAutosomes: new[] { "chr1", "chr2" }).Abnormalities,
                Is.EqualTo(new[] { "Nullisomy chr2" }));
            Assert.That(ChromosomeAnalyzer.AnalyzeKaryotype(chromosomes, expectedAutosomes: new[] { "chr1" }).HasAneuploidy, Is.False);
        });
    }

    [Test]
    public void AnalyzeKaryotype_ExpectedSexChromosomeCount_OverridesPloidy()
    {
        Assert.Multiple(() =>
        {
            // X0 sex determination: a single X is euploid.
            Assert.That(ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome("X"), expectedSexChromosomeCount: 1).HasAneuploidy, Is.False);
            // Not assessed without sex chromosomes unless the caller states an expectation.
            Assert.That(ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome()).HasAneuploidy, Is.False);
            Assert.That(ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome(), expectedSexChromosomeCount: 2).Abnormalities,
                Is.EqualTo(new[] { "Nullisomy sex chromosomes" }));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                ChromosomeAnalyzer.AnalyzeKaryotype(WithDisomicAutosome(), expectedSexChromosomeCount: -1));
        });
    }

    private static double[] Bins(params (double Depth, int Count)[] runs)
        => runs.SelectMany(r => Enumerable.Repeat(r.Depth, r.Count)).ToArray();

    // Reference: Ginkgo scripts/process.R SoS block, numpy transcription in tools/review/oracles/B19/karyo_ploidy_oracle.py.
    private static IEnumerable<TestCaseData> GinkgoCases()
    {
        var aneuploidDiploid = Bins((1.0, 60), (1.5, 20), (0.5, 20));
        yield return new TestCaseData(aneuploidDiploid, null, 2.0, 0.0, Bins((2, 60), (3, 20), (1, 20))).SetName("Ginkgo_DiploidWithAneuploidy");
        yield return new TestCaseData(aneuploidDiploid, 4.1, 4.0, 0.0, Bins((4, 60), (6, 20), (2, 20))).SetName("Ginkgo_PriorSelectsTetraploid");
        yield return new TestCaseData(Bins((30, 50), (20, 30), (40, 15), (10, 5)), null, 2.75, 0.0, Bins((3, 50), (2, 30), (4, 15), (1, 5))).SetName("Ginkgo_NearTriploid");
        yield return new TestCaseData(Bins((4, 70), (3, 20), (5, 10)), null, 3.9, 0.0, Bins((4, 70), (3, 20), (5, 10))).SetName("Ginkgo_NearTetraploid");
        yield return new TestCaseData(Bins((2.02, 40), (2.95, 25), (1.04, 10), (4.1, 15)), null, 2.5, 0.21333579955109663, Bins((2, 40), (3, 25), (1, 10), (4, 15))).SetName("Ginkgo_Noisy");
        yield return new TestCaseData(Bins((7, 10)), null, 2.0, 0.0, Bins((2, 10))).SetName("Ginkgo_FlatProfile_LowestInteger");
        yield return new TestCaseData(Bins((7, 10)), 4.0, 4.0, 0.0, Bins((4, 10))).SetName("Ginkgo_FlatProfile_Prior");
    }

    [TestCaseSource(nameof(GinkgoCases))]
    public void EstimatePloidyFromSegmentedDepth_MatchesGinkgo(double[] depths, double? prior, double ploidy, double sos, double[] copies)
    {
        var result = ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(depths, priorPloidy: prior);
        Assert.Multiple(() =>
        {
            Assert.That(result.Ploidy, Is.EqualTo(ploidy).Within(1e-12));
            Assert.That(result.SumOfSquares, Is.EqualTo(sos).Within(1e-12));
            Assert.That(result.CopyNumbers, Is.EqualTo(copies.Select(c => (int)c)));
        });
    }

    [Test]
    public void EstimatePloidyFromSegmentedDepth_InvalidInput_Throws()
    {
        var ok = new[] { 1.0, 1.5 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(null!));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(Array.Empty<double>()));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(new[] { 0.0, 0.0 }));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(new[] { 1.0, double.NaN }));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(ok, priorPloidy: 9));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(ok, minPloidy: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(ok, maxPloidy: 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth(ok, step: 0));
        });
    }

    #endregion
}
