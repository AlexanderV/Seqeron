using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for ChromosomeAnalyzer aneuploidy detection methods.
/// Test Unit: CHROM-ANEU-001
/// 
/// Evidence: Wikipedia (Aneuploidy, Copy Number Variation), Griffiths et al. (2000)
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_Aneuploidy_Tests
{
    private const double MedianDepth = 30.0;
    private const int DefaultBinSize = 1_000_000;

    #region DetectAneuploidy - Core Functionality

    [Test]
    [Description("Normal diploid depth returns copy number 2")]
    public void DetectAneuploidy_NormalDepth_ReturnsCopyNumber2()
    {
        // Arrange: depth = median (ratio = 1.0) → CN = 2
        var depthData = Enumerable.Range(0, 100)
            .Select(i => ("chr1", i * DefaultBinSize, MedianDepth));

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results, Is.Not.Empty);
            Assert.That(results.All(r => r.CopyNumber == 2), Is.True,
                "All bins should have copy number 2 for normal depth");
            Assert.That(results[0].LogRatio, Is.EqualTo(0.0).Within(1e-10),
                "log2(1.0) = 0.0");
            Assert.That(results[0].UnroundedCopyNumber, Is.EqualTo(2.0).Within(1e-10),
                "The depth is an exact multiple of one copy");
        });
    }

    [Test]
    [Description("Trisomy detection: 1.5× depth → copy number 3 (Wikipedia: Down syndrome chr21)")]
    public void DetectAneuploidy_Trisomy_ReturnsCopyNumber3()
    {
        // Arrange: depth = 1.5× median → CN = 3
        var depthData = Enumerable.Range(0, 100)
            .Select(i => ("chr21", i * DefaultBinSize, MedianDepth * 1.5));

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results, Is.Not.Empty);
            Assert.That(results.All(r => r.CopyNumber == 3), Is.True,
                "1.5× depth should yield copy number 3 (trisomy)");
            Assert.That(results[0].LogRatio, Is.EqualTo(Math.Log2(1.5)).Within(1e-10),
                "log2(1.5) ≈ 0.585");
            Assert.That(results[0].UnroundedCopyNumber, Is.EqualTo(3.0).Within(1e-10),
                "The depth is an exact multiple of one copy");
        });
    }

    [Test]
    [Description("Monosomy detection: 0.5× depth → copy number 1 (Wikipedia: Turner syndrome)")]
    public void DetectAneuploidy_Monosomy_ReturnsCopyNumber1()
    {
        // Arrange: depth = 0.5× median → CN = 1
        var depthData = Enumerable.Range(0, 100)
            .Select(i => ("chrX", i * DefaultBinSize, MedianDepth * 0.5));

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results, Is.Not.Empty);
            Assert.That(results.All(r => r.CopyNumber == 1), Is.True,
                "0.5× depth should yield copy number 1 (monosomy)");
            Assert.That(results[0].LogRatio, Is.EqualTo(-1.0).Within(1e-10),
                "log2(0.5) = -1.0");
            Assert.That(results[0].UnroundedCopyNumber, Is.EqualTo(1.0).Within(1e-10),
                "The depth is an exact multiple of one copy");
        });
    }

    [Test]
    [Description("Nullisomy detection: 0× depth → copy number 0 (Wikipedia)")]
    public void DetectAneuploidy_Nullisomy_ReturnsCopyNumber0()
    {
        // Arrange: depth = 0 → CN = 0
        var depthData = Enumerable.Range(0, 10)
            .Select(i => ("chr1", i * DefaultBinSize, 0.0));

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results, Is.Not.Empty);
            Assert.That(results.All(r => r.CopyNumber == 0), Is.True,
                "Zero depth should yield copy number 0 (nullisomy)");
            Assert.That(results[0].LogRatio, Is.EqualTo(double.NegativeInfinity),
                "log2(0) = -∞");
            Assert.That(results[0].UnroundedCopyNumber, Is.EqualTo(0.0).Within(1e-10),
                "The depth is an exact multiple of one copy");
        });
    }

    [Test]
    [Description("Tetrasomy detection: 2× depth → copy number 4 (Wikipedia)")]
    public void DetectAneuploidy_Tetrasomy_ReturnsCopyNumber4()
    {
        // Arrange: depth = 2× median → CN = 4
        var depthData = Enumerable.Range(0, 50)
            .Select(i => ("chr1", i * DefaultBinSize, MedianDepth * 2.0));

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results, Is.Not.Empty);
            Assert.That(results.All(r => r.CopyNumber == 4), Is.True,
                "2× depth should yield copy number 4 (tetrasomy)");
            Assert.That(results[0].LogRatio, Is.EqualTo(1.0).Within(1e-10),
                "log2(2.0) = 1.0");
            Assert.That(results[0].UnroundedCopyNumber, Is.EqualTo(4.0).Within(1e-10),
                "The depth is an exact multiple of one copy");
        });
    }

    #endregion

    #region DetectAneuploidy - Edge Cases

    [Test]
    [Description("Empty input returns empty result")]
    public void DetectAneuploidy_EmptyInput_ReturnsEmpty()
    {
        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            Enumerable.Empty<(string, int, double)>(), MedianDepth).ToList();

        // Assert
        Assert.That(results, Is.Empty);
    }

    [Test]
    [Description("Zero median depth returns empty to prevent division by zero")]
    public void DetectAneuploidy_ZeroMedianDepth_ReturnsEmpty()
    {
        // Arrange
        var depthData = new[] { ("chr1", 0, 30.0) };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: 0.0).ToList();

        // Assert
        Assert.That(results, Is.Empty);
    }

    [Test]
    [Description("Negative median depth returns empty")]
    public void DetectAneuploidy_NegativeMedianDepth_ReturnsEmpty()
    {
        // Arrange
        var depthData = new[] { ("chr1", 0, 30.0) };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: -10.0).ToList();

        // Assert
        Assert.That(results, Is.Empty);
    }

    [Test]
    [Description("Copy number clamped to maximum of 10")]
    public void DetectAneuploidy_VeryHighDepth_CopyNumberClampedTo10()
    {
        // Arrange: depth = 10× median would give CN = 20, but should clamp to 10
        var depthData = new[] { ("chr1", 0, MedianDepth * 10.0) };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth).ToList();

        // Assert
        Assert.That(results.Single().CopyNumber, Is.EqualTo(10),
            "Copy number should be clamped to 10");
    }

    [Test]
    [Description("Copy number minimum is 0")]
    public void DetectAneuploidy_VeryLowDepth_CopyNumberMinimumIsZero()
    {
        // Arrange: very low but non-zero depth
        var depthData = new[] { ("chr1", 0, MedianDepth * 0.01) };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth).ToList();

        // Assert
        Assert.That(results.Single().CopyNumber, Is.EqualTo(0),
            "Depth ratio 0.01 \u2192 round(0.02) = 0");
    }

    #endregion

    #region DetectAneuploidy - Grouping and Binning

    [Test]
    [Description("Multiple chromosomes are grouped correctly")]
    public void DetectAneuploidy_MultipleChromosomes_GroupsCorrectly()
    {
        // Arrange: chr1 normal, chr21 trisomy
        var depthData = new List<(string, int, double)>();
        for (int i = 0; i < 10; i++)
        {
            depthData.Add(("chr1", i * DefaultBinSize, MedianDepth));      // Normal
            depthData.Add(("chr21", i * DefaultBinSize, MedianDepth * 1.5)); // Trisomy
        }

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        var chr1Results = results.Where(r => r.Chromosome == "chr1").ToList();
        var chr21Results = results.Where(r => r.Chromosome == "chr21").ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(chr1Results.All(r => r.CopyNumber == 2), Is.True,
                "chr1 should have CN=2");
            Assert.That(chr21Results.All(r => r.CopyNumber == 3), Is.True,
                "chr21 should have CN=3");
        });
    }

    [Test]
    [Description("Binning aggregates multiple depth values by averaging")]
    public void DetectAneuploidy_BinAggregation_AveragesDepth()
    {
        // Arrange: Multiple points in same bin with varying depth, average = median
        var depthData = new[]
        {
            ("chr1", 100, 20.0),   // Same bin (position / binSize = 0)
            ("chr1", 200, 40.0),   // Same bin
            ("chr1", 300, 30.0)    // Same bin - average = 30 = median
        };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.That(results.Count, Is.EqualTo(1), "Should produce single bin");
        Assert.That(results.Single().CopyNumber, Is.EqualTo(2),
            "Average depth of 30 should yield CN=2");
    }

    [Test]
    [Description("Single data point works correctly")]
    public void DetectAneuploidy_SingleDataPoint_WorksCorrectly()
    {
        // Arrange
        var depthData = new[] { ("chr1", 0, MedianDepth) };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth).ToList();

        // Assert
        Assert.That(results.Count, Is.EqualTo(1));
        Assert.That(results.Single().CopyNumber, Is.EqualTo(2));
    }

    [Test]
    [Description("Larger bin size aggregates more data points, producing fewer output bins")]
    public void DetectAneuploidy_LargeBinSize_ReducesOutput()
    {
        // Arrange: 10 data points at standard 1 Mb spacing
        var depthData = Enumerable.Range(0, 10)
            .Select(i => ("chr1", i * DefaultBinSize, MedianDepth));

        // Act: Compare output counts with different bin sizes
        var smallBinResults = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, MedianDepth, binSize: DefaultBinSize).ToList();
        var largeBinResults = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, MedianDepth, binSize: 5 * DefaultBinSize).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(smallBinResults, Has.Count.EqualTo(10),
                "1 Mb bins → 10 output bins");
            Assert.That(largeBinResults, Has.Count.EqualTo(2),
                "5 Mb bins → 2 output bins");
        });
    }

    #endregion

    #region DetectAneuploidy - Output Invariants

    [Test]
    [Description("The unrounded copy number equals the call for exact copy-number ratios")]
    public void DetectAneuploidy_UnroundedCopyNumber_EqualsCallForExactRatios()
    {
        // Arrange: All depth values are exact CN boundaries
        var depthData = new[]
        {
            ("chr1", 0, 0.0),           // Nullisomy
            ("chr1", 1000000, 15.0),    // Monosomy
            ("chr1", 2000000, 30.0),    // Normal
            ("chr1", 3000000, 45.0),    // Trisomy
            ("chr1", 4000000, 60.0)     // Tetrasomy
        };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            foreach (var r in results)
            {
                Assert.That(r.UnroundedCopyNumber, Is.EqualTo(r.CopyNumber).Within(1e-10));
            }
        });
    }

    [Test]
    [Description("Start is always less than End for each bin")]
    public void DetectAneuploidy_OutputPositions_StartLessThanEnd()
    {
        // Arrange
        var depthData = Enumerable.Range(0, 10)
            .Select(i => ("chr1", i * DefaultBinSize, MedianDepth));

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert
        Assert.That(results.All(r => r.Start < r.End), Is.True,
            "Start should be less than End for all bins");
    }

    [Test]
    [Description("LogRatio matches formula log2(depth/medianDepth)")]
    public void DetectAneuploidy_LogRatio_MatchesFormula()
    {
        // Arrange: Known depth ratios with exact log2 values
        var depthData = new[]
        {
            ("chr1", 0 * DefaultBinSize, MedianDepth * 0.5),  // log2(0.5) = -1.0
            ("chr1", 1 * DefaultBinSize, MedianDepth * 1.0),  // log2(1.0) =  0.0
            ("chr1", 2 * DefaultBinSize, MedianDepth * 2.0),  // log2(2.0) = +1.0
        };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert: Verify logRatio = log2(depth / medianDepth)
        Assert.Multiple(() =>
        {
            Assert.That(results[0].LogRatio, Is.EqualTo(-1.0).Within(1e-10),
                "log2(0.5) should be -1.0");
            Assert.That(results[1].LogRatio, Is.EqualTo(0.0).Within(1e-10),
                "log2(1.0) should be 0.0");
            Assert.That(results[2].LogRatio, Is.EqualTo(1.0).Within(1e-10),
                "log2(2.0) should be +1.0");
        });
    }

    [Test]
    [Description("Output bins are ordered by position within each chromosome")]
    public void DetectAneuploidy_OutputOrdered_ByPosition()
    {
        // Arrange: Data in reverse order
        var depthData = new[]
        {
            ("chr1", 4 * DefaultBinSize, MedianDepth),
            ("chr1", 1 * DefaultBinSize, MedianDepth),
            ("chr1", 3 * DefaultBinSize, MedianDepth),
            ("chr1", 0 * DefaultBinSize, MedianDepth),
            ("chr1", 2 * DefaultBinSize, MedianDepth),
        };

        // Act
        var results = ChromosomeAnalyzer.DetectAneuploidy(
            depthData, medianDepth: MedianDepth, binSize: DefaultBinSize).ToList();

        // Assert: Bins should be ordered by Start position
        var starts = results.Select(r => r.Start).ToList();
        Assert.That(starts, Is.Ordered,
            "Output bins should be ordered by position");
    }

    #endregion

    #region IdentifyWholeChromosomeAneuploidy - Classifications

    [Test]
    [Description("Trisomy classification for CN=3 chromosome (Wikipedia: Down syndrome)")]
    public void IdentifyWholeChromosomeAneuploidy_Trisomy_IdentifiesTrisomy()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 3, LogRatio: 0.58, UnroundedCopyNumber: 3));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].Chromosome, Is.EqualTo("chr21"));
            Assert.That(results[0].CopyNumber, Is.EqualTo(3));
            Assert.That(results[0].Type, Is.EqualTo("Trisomy"));
        });
    }

    [Test]
    [Description("Monosomy classification for CN=1 chromosome (Wikipedia: Turner syndrome)")]
    public void IdentifyWholeChromosomeAneuploidy_Monosomy_IdentifiesMonosomy()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chrX", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 1, LogRatio: -1.0, UnroundedCopyNumber: 1));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].Chromosome, Is.EqualTo("chrX"));
            Assert.That(results[0].CopyNumber, Is.EqualTo(1));
            Assert.That(results[0].Type, Is.EqualTo("Monosomy"));
        });
    }

    [Test]
    [Description("Nullisomy classification for CN=0 chromosome")]
    public void IdentifyWholeChromosomeAneuploidy_Nullisomy_IdentifiesNullisomy()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chr1", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 0, LogRatio: double.NegativeInfinity, UnroundedCopyNumber: 0));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].CopyNumber, Is.EqualTo(0));
            Assert.That(results[0].Type, Is.EqualTo("Nullisomy"));
        });
    }

    [Test]
    [Description("Tetrasomy classification for CN=4 chromosome")]
    public void IdentifyWholeChromosomeAneuploidy_Tetrasomy_IdentifiesTetrasomy()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chr1", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 4, LogRatio: 1.0, UnroundedCopyNumber: 4));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].CopyNumber, Is.EqualTo(4));
            Assert.That(results[0].Type, Is.EqualTo("Tetrasomy"));
        });
    }

    [Test]
    [Description("Normal chromosome (CN=2) is not flagged as aneuploidy")]
    public void IdentifyWholeChromosomeAneuploidy_Normal_ReturnsEmpty()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chr1", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 2, LogRatio: 0.0, UnroundedCopyNumber: 2));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.That(results, Is.Empty,
            "Chromosome with CN=2 should not be identified as aneuploid");
    }

    [Test]
    [Description("Pentasomy classification for CN=5 chromosome (Wikipedia: Tetrasomy and pentasomy)")]
    public void IdentifyWholeChromosomeAneuploidy_Pentasomy_IdentifiesPentasomy()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chr1", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 5, LogRatio: 1.32, UnroundedCopyNumber: 5));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].CopyNumber, Is.EqualTo(5));
            Assert.That(results[0].Type, Is.EqualTo("Pentasomy"));
        });
    }

    [Test]
    [Description("Copy numbers above 5 use the class-wide term 'Polysomy (N copies)'")]
    public void IdentifyWholeChromosomeAneuploidy_HighCopyNumber_FormatsCorrectly()
    {
        // Arrange
        var states = Enumerable.Range(0, 100)
            .Select(i => new ChromosomeAnalyzer.CopyNumberState(
                "chr1", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 7, LogRatio: 1.8, UnroundedCopyNumber: 7));

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].CopyNumber, Is.EqualTo(7));
            Assert.That(results[0].Type, Is.EqualTo("Polysomy (7 copies)"));
        });
    }

    #endregion

    #region IdentifyWholeChromosomeAneuploidy - Threshold Behavior

    [Test]
    [Description("Mixed copy number below threshold does not trigger aneuploidy")]
    public void IdentifyWholeChromosomeAneuploidy_MixedCN_BelowThreshold_ReturnsEmpty()
    {
        // Arrange: 70% CN=3, 30% CN=2 (below 80% threshold)
        var states = new List<ChromosomeAnalyzer.CopyNumberState>();
        for (int i = 0; i < 70; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 3, LogRatio: 0.58, UnroundedCopyNumber: 3));
        }
        for (int i = 70; i < 100; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 2, LogRatio: 0.0, UnroundedCopyNumber: 2));
        }

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.That(results, Is.Empty,
            "Should not identify aneuploidy when dominant CN is below minFraction threshold");
    }

    [Test]
    [Description("Mixed copy number at threshold triggers aneuploidy")]
    public void IdentifyWholeChromosomeAneuploidy_MixedCN_AtThreshold_IdentifiesAneuploidy()
    {
        // Arrange: 80% CN=3, 20% CN=2 (exactly at threshold)
        var states = new List<ChromosomeAnalyzer.CopyNumberState>();
        for (int i = 0; i < 80; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 3, LogRatio: 0.58, UnroundedCopyNumber: 3));
        }
        for (int i = 80; i < 100; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 2, LogRatio: 0.0, UnroundedCopyNumber: 2));
        }

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.That(results.Count, Is.EqualTo(1),
            "Should identify aneuploidy when dominant CN is at or above minFraction threshold");
        Assert.That(results[0].Type, Is.EqualTo("Trisomy"));
    }

    [Test]
    [Description("Custom minFraction parameter works correctly")]
    public void IdentifyWholeChromosomeAneuploidy_CustomMinFraction_Works()
    {
        // Arrange: 60% CN=3, 40% CN=2
        var states = new List<ChromosomeAnalyzer.CopyNumberState>();
        for (int i = 0; i < 60; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 3, LogRatio: 0.58, UnroundedCopyNumber: 3));
        }
        for (int i = 60; i < 100; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 2, LogRatio: 0.0, UnroundedCopyNumber: 2));
        }

        // Act: With minFraction = 0.5, 60% should pass
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(
            states, minFraction: 0.5).ToList();

        // Assert
        Assert.That(results.Count, Is.EqualTo(1),
            "Should identify aneuploidy with custom minFraction = 0.5");
    }

    [Test]
    [Description("Multiple chromosomes are handled independently")]
    public void IdentifyWholeChromosomeAneuploidy_MultipleChromosomes_IndependentClassification()
    {
        // Arrange: chr21 trisomy, chr1 normal
        var states = new List<ChromosomeAnalyzer.CopyNumberState>();
        for (int i = 0; i < 100; i++)
        {
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr21", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 3, LogRatio: 0.58, UnroundedCopyNumber: 3));
            states.Add(new ChromosomeAnalyzer.CopyNumberState(
                "chr1", i * DefaultBinSize, (i + 1) * DefaultBinSize - 1,
                CopyNumber: 2, LogRatio: 0.0, UnroundedCopyNumber: 2));
        }

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(results.Count, Is.EqualTo(1));
            Assert.That(results[0].Chromosome, Is.EqualTo("chr21"));
            Assert.That(results.Any(r => r.Chromosome == "chr1"), Is.False);
        });
    }

    #endregion

    #region IdentifyWholeChromosomeAneuploidy - Edge Cases

    [Test]
    [Description("Empty input returns empty result")]
    public void IdentifyWholeChromosomeAneuploidy_EmptyInput_ReturnsEmpty()
    {
        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(
            Enumerable.Empty<ChromosomeAnalyzer.CopyNumberState>()).ToList();

        // Assert
        Assert.That(results, Is.Empty);
    }

    [Test]
    [Description("Single bin is classified correctly")]
    public void IdentifyWholeChromosomeAneuploidy_SingleBin_ClassifiedCorrectly()
    {
        // Arrange
        var states = new[]
        {
            new ChromosomeAnalyzer.CopyNumberState(
                "chr21", 0, DefaultBinSize - 1,
                CopyNumber: 3, LogRatio: 0.58, UnroundedCopyNumber: 3)
        };

        // Act
        var results = ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states).ToList();

        // Assert
        Assert.That(results.Count, Is.EqualTo(1));
        Assert.That(results[0].Type, Is.EqualTo("Trisomy"));
    }

    #endregion

    #region DetectAneuploidy - CNVkit reference values (tools/review/oracles/B19/aneu_cnvkit_oracle.py, CNVkit 0.9.14)

    private static ChromosomeAnalyzer.CopyNumberState CallOne(
        double depth, string chromosome = "chr1", int ploidy = 2, double purity = 1.0,
        IReadOnlyDictionary<string, int>? expected = null, int maxCopyNumber = 10)
        => ChromosomeAnalyzer.DetectAneuploidy(
            [(chromosome, 0, depth)], MedianDepth, DefaultBinSize, ploidy, purity, expected, maxCopyNumber).Single();

    private static readonly Dictionary<string, int> Male = new() { ["chrX"] = 1, ["chrY"] = 1 };

    [TestCase(0, 0)]
    [TestCase(0.3, 0)]
    [TestCase(7.4, 0)]
    [TestCase(7.5, 0)]      // n = 0.5: half to even
    [TestCase(7.6, 1)]
    [TestCase(22.5, 2)]     // n = 1.5
    [TestCase(37.5, 2)]     // n = 2.5
    [TestCase(37.6, 3)]
    [TestCase(52.5, 4)]     // n = 3.5
    [TestCase(67.5, 4)]     // n = 4.5
    [TestCase(105, 7)]
    [TestCase(150, 10)]
    [TestCase(300, 20)]
    public void DetectAneuploidy_PureSample_MatchesCnvkitClonalCall(double depth, int expectedCopyNumber)
        => Assert.That(CallOne(depth, maxCopyNumber: 100).CopyNumber, Is.EqualTo(expectedCopyNumber));

    [TestCase(10, 1)]
    [TestCase(20, 2)]
    [TestCase(30, 3)]
    [TestCase(40, 4)]
    [TestCase(50, 5)]
    public void DetectAneuploidy_TriploidBaseline_MatchesCnvkit(double depth, int expectedCopyNumber)
    {
        var state = CallOne(depth, ploidy: 3);

        Assert.Multiple(() =>
        {
            Assert.That(state.CopyNumber, Is.EqualTo(expectedCopyNumber));
            Assert.That(state.UnroundedCopyNumber, Is.EqualTo(expectedCopyNumber).Within(1e-12), "depth is exactly the called multiple of the baseline");
        });
    }

    [TestCase("chr1", 30, 2)]
    [TestCase("chr2", 33, 3)]     // n = 2.667
    [TestCase("chr3", 27, 1)]     // n = 1.333
    [TestCase("chr4", 36, 3)]     // n = 3.333
    [TestCase("chr5", 10, 0)]     // below the normal-cell floor: clamped to 0
    [TestCase("chrX", 15, 1)]
    [TestCase("chrX", 19.5, 2)]
    [TestCase("chrY", 15, 1)]
    [TestCase("chrY", 10.5, 0)]
    public void DetectAneuploidy_Purity30Male_MatchesCnvkit(string chromosome, double depth, int expectedCopyNumber)
        => Assert.That(CallOne(depth, chromosome, purity: 0.3, expected: Male).CopyNumber, Is.EqualTo(expectedCopyNumber));

    [Test]
    [Description("30 % trisomic cells: ratio 0.7 + 0.3·1.5 = 1.15 reads as disomy unless the mosaic fraction is given")]
    public void DetectAneuploidy_MosaicTrisomy_NeedsPurity()
    {
        var naive = CallOne(34.5);
        var corrected = CallOne(34.5, purity: 0.3);

        Assert.Multiple(() =>
        {
            Assert.That(naive.CopyNumber, Is.EqualTo(2));
            Assert.That(naive.UnroundedCopyNumber, Is.EqualTo(2.3).Within(1e-12));
            Assert.That(corrected.CopyNumber, Is.EqualTo(3));
            Assert.That(corrected.UnroundedCopyNumber, Is.EqualTo(3.0).Within(1e-12));
        });
    }

    [Test]
    public void DetectAneuploidy_MaxCopyNumber_CapsTheCall()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CallOne(300).CopyNumber, Is.EqualTo(10), "default cap");
            Assert.That(CallOne(300, maxCopyNumber: 4).CopyNumber, Is.EqualTo(4));
            Assert.That(CallOne(300, maxCopyNumber: 20).CopyNumber, Is.EqualTo(20));
        });
    }

    #endregion

    #region DetectAneuploidy - Validation

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(-1.0)]
    [Description("An impossible depth is rejected; it used to become a confident-looking nullisomy")]
    public void DetectAneuploidy_InvalidDepth_Throws(double depth)
        => Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy([("chr1", 0, 30.0), ("chr1", 1, depth)], MedianDepth),
            Throws.ArgumentException.With.Property("ParamName").EqualTo("depthData"));

    [Test]
    [Description("Position -1 / binSize truncates to 0, so a negative position used to join the first bin")]
    public void DetectAneuploidy_NegativePosition_Throws()
        => Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy([("chr1", -1, 30.0)], MedianDepth),
            Throws.ArgumentException.With.Property("ParamName").EqualTo("depthData"));

    [Test]
    public void DetectAneuploidy_InvalidParameters_ThrowEagerly()
    {
        (string, int, double)[] data = [("chr1", 0, 30.0)];
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(null!, MedianDepth), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, double.NaN), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, double.PositiveInfinity), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth, binSize: 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth, binSize: -5), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth, ploidy: 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth, purity: 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth, purity: 1.1), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth, maxCopyNumber: 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(data, MedianDepth,
                expectedCopyNumbers: new Dictionary<string, int> { ["chrX"] = -1 }), Throws.ArgumentException);
        });
    }

    [Test]
    [Description("The last bin of the int coordinate range ends at int.MaxValue; its end used to overflow to a negative number")]
    public void DetectAneuploidy_LastBinOfIntRange_EndDoesNotOverflow()
    {
        var state = ChromosomeAnalyzer.DetectAneuploidy([("chr1", 2_147_000_001, 30.0)], MedianDepth).Single();

        Assert.Multiple(() =>
        {
            Assert.That(state.Start, Is.EqualTo(2_147_000_000));
            Assert.That(state.End, Is.EqualTo(int.MaxValue));
        });
    }

    #endregion

    #region IdentifyWholeChromosomeAneuploidy - Expected copies, ties, validation

    private static ChromosomeAnalyzer.CopyNumberState[] Bins(string chromosome, params int[] copyNumbers)
        => copyNumbers.Select((cn, i) => new ChromosomeAnalyzer.CopyNumberState(
            chromosome, i * DefaultBinSize, (i + 1) * DefaultBinSize - 1, cn, 0, 1)).ToArray();

    [Test]
    [Description("46,XY is euploid; 47,XXY gains an X; 45,X loses the Y")]
    public void IdentifyWholeChromosomeAneuploidy_ExpectedCopyNumbers_JudgeSexChromosomes()
    {
        ChromosomeAnalyzer.CopyNumberState[] normalMale = [.. Bins("chr1", 2, 2), .. Bins("chrX", 1, 1), .. Bins("chrY", 1, 1)];
        ChromosomeAnalyzer.CopyNumberState[] klinefelter = [.. Bins("chr1", 2, 2), .. Bins("chrX", 2, 2), .. Bins("chrY", 1, 1)];
        ChromosomeAnalyzer.CopyNumberState[] normalFemale = [.. Bins("chrX", 2, 2), .. Bins("chrY", 0, 0)];
        var female = new Dictionary<string, int> { ["chrY"] = 0 };

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(normalMale, expectedCopyNumbers: Male), Is.Empty);
            Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(klinefelter, expectedCopyNumbers: Male),
                Is.EqualTo(new[] { ("chrX", 2, "Disomy") }));
            Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(normalFemale, expectedCopyNumbers: female), Is.Empty);
            Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(Bins("chrX", 1, 1), expectedCopyNumbers: female),
                Is.EqualTo(new[] { ("chrX", 1, "Monosomy") }));
        });
    }

    [Test]
    public void IdentifyWholeChromosomeAneuploidy_ExpectedPloidyLevel_IsTheNormalState()
    {
        ChromosomeAnalyzer.CopyNumberState[] states = [.. Bins("chr1", 3, 3), .. Bins("chr2", 2, 2), .. Bins("chr3", 4, 4)];

        Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states, expectedPloidyLevel: 3),
            Is.EqualTo(new[] { ("chr2", 2, "Disomy"), ("chr3", 4, "Tetrasomy") }));
    }

    [Test]
    [Description("Half the bins at 2 and half at 3: no dominant state. The call used to depend on which came first")]
    public void IdentifyWholeChromosomeAneuploidy_TiedCopyNumbers_ReportNothingInAnyOrder()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(Bins("chr1", 3, 3, 2, 2), 0.5), Is.Empty);
            Assert.That(ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(Bins("chr1", 2, 2, 3, 3), 0.5), Is.Empty);
        });
    }

    [Test]
    public void IdentifyWholeChromosomeAneuploidy_InvalidArguments_ThrowEagerly()
    {
        var states = Bins("chr1", 3);
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(null!), Throws.ArgumentNullException);
            foreach (double fraction in new[] { 0, -0.1, 1.01, double.NaN })
                Assert.That(() => ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states, fraction),
                    Throws.InstanceOf<ArgumentOutOfRangeException>(), $"minFraction {fraction}");
            Assert.That(() => ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states, expectedPloidyLevel: 0),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(Bins("chr1", -1)), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy(states,
                expectedCopyNumbers: new Dictionary<string, int> { ["chr1"] = -1 }), Throws.ArgumentException);
        });
    }

    #endregion

    #region GC correction

    // Input and expected values: tools/review/oracles/B19/aneu_gc_oracle.R (R stats::lowess). chr1 has 2 copies (200 bins),
    // chr2 3 (60), chr3 1 (40); depth depends on GC as exp(-30 (gc - 0.43)^2).
    private static readonly int[] TrueCopies =
        [.. Enumerable.Repeat(2, 200), .. Enumerable.Repeat(3, 60), .. Enumerable.Repeat(1, 40)];

    private static (List<(string, int, double)> Depth, Dictionary<string, IReadOnlyList<double>> Gc) GcBiasedGenome()
    {
        var depth = new List<(string, int, double)>();
        var gc = new Dictionary<string, IReadOnlyList<double>>
        {
            ["chr1"] = new List<double>(), ["chr2"] = new List<double>(), ["chr3"] = new List<double>()
        };
        for (int i = 0; i < TrueCopies.Length; i++)
        {
            string chromosome = i < 200 ? "chr1" : i < 260 ? "chr2" : "chr3";
            var fractions = (List<double>)gc[chromosome];
            double fraction = 0.35 + 0.2 * (i * 37 % 101) / 100;
            double value = i == 150
                ? 0
                : 15 * TrueCopies[i] * Math.Exp(-30 * Math.Pow(fraction - 0.43, 2)) * (1 + 0.04 * Math.Sin(i * 1.7));
            depth.Add((chromosome, fractions.Count * 1000, value));
            fractions.Add(fraction);
        }

        return (depth, gc);
    }

    [TestCase(0.3, new[] { -0.131993693504, -0.137216710669, -0.119258767292, 0.560134013665, 0.578506441274, -1.016960746245, -1.137117597154 })]
    [TestCase(0.05, new[] { -0.112452673593, -0.145460157735, -0.109592119218, 0.569800661740, 0.587597246024, -1.020826530822, -1.146531647029 })]
    public void DetectAneuploidy_GcCorrection_EqualsRLowess(double span, double[] expected)
    {
        var (depth, gc) = GcBiasedGenome();

        var states = ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000, binGcContent: gc, gcSpan: span).ToList();

        Assert.Multiple(() =>
        {
            int[] bins = [0, 7, 99, 200, 230, 260, 299];
            for (int k = 0; k < bins.Length; k++)
                Assert.That(states[bins[k]].LogRatio, Is.EqualTo(expected[k]).Within(1e-9), $"bin {bins[k]}");
            Assert.That(states[150].CopyNumber, Is.Zero, "a bin without reads stays empty");
            Assert.That(states.Where((s, i) => s.CopyNumber == TrueCopies[i]).Count(), Is.EqualTo(299));
        });
    }

    [Test]
    public void DetectAneuploidy_WithoutGcContent_IsNotCorrected()
    {
        var (depth, _) = GcBiasedGenome();

        var states = ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000).ToList();

        Assert.That(states.Where((s, i) => s.CopyNumber == TrueCopies[i]).Count(), Is.EqualTo(260));
    }

    [Test]
    public void DetectAneuploidy_BinWithoutGcContent_KeepsItsDepth()
    {
        var (depth, gc) = GcBiasedGenome();
        ((List<double>)gc["chr3"])[5] = double.NaN;

        var plain = ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000).ToList();
        var corrected = ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000, binGcContent: gc).ToList();

        Assert.That(corrected[265], Is.EqualTo(plain[265]));
        Assert.That(corrected[264].LogRatio, Is.Not.EqualTo(plain[264].LogRatio));
    }

    [Test]
    public void DetectAneuploidy_InvalidGcInput_Throws()
    {
        var (depth, gc) = GcBiasedGenome();
        var missing = new Dictionary<string, IReadOnlyList<double>>(gc) { ["chr3"] = new[] { 0.4 } };
        var percent = new Dictionary<string, IReadOnlyList<double>>(gc) { ["chr3"] = Enumerable.Repeat(40.0, 40).ToArray() };
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000, binGcContent: missing), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000, binGcContent: percent), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000, binGcContent: gc, gcSpan: 0.03), Throws.ArgumentException,
                "9 bins per fit");
            foreach (double span in new[] { 0, 1.1, double.NaN })
                Assert.That(() => ChromosomeAnalyzer.DetectAneuploidy(depth, MedianDepth, 1000, gcSpan: span), Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }

    [Test]
    public void CalculateBinGcContent_CountsBasesOfEachBin()
    {
        var gc = ChromosomeAnalyzer.CalculateBinGcContent("GCATggccNNNNNGNNAC", 4);

        Assert.That(gc, Is.EqualTo(new[] { 0.5, 1.0, double.NaN, 1.0, 0.5 }));
        Assert.That(ChromosomeAnalyzer.CalculateBinGcContent(""), Is.Empty);
        Assert.That(() => ChromosomeAnalyzer.CalculateBinGcContent(null!), Throws.ArgumentNullException);
        Assert.That(() => ChromosomeAnalyzer.CalculateBinGcContent("A", 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
    }

    #endregion
}
