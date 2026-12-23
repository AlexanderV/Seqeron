using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for CHROM-SYNT-001: Synteny Analysis
/// Covers FindSyntenyBlocks and DetectRearrangements methods.
/// </summary>
/// <remarks>
/// Sources:
/// - Wikipedia (Synteny): https://en.wikipedia.org/wiki/Synteny
/// - Wikipedia (Comparative genomics): https://en.wikipedia.org/wiki/Comparative_genomics
/// - Wikipedia (Chromosomal rearrangement): https://en.wikipedia.org/wiki/Chromosomal_rearrangement
/// - Wang et al. (2012) MCScanX, Nucleic Acids Res. 40(7):e49
/// - Goel et al. (2019) SyRI, Genome Biology 20:277
/// </remarks>
[TestFixture]
public class ChromosomeAnalyzer_Synteny_Tests
{
    #region FindSyntenyBlocks - MUST Tests

    /// <summary>
    /// M1: Core functionality - detect forward collinear blocks.
    /// Source: Wikipedia (Synteny) - collinearity definition
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_CollinearForward_ReturnsBlockWithPlusStrand()
    {
        // Arrange: 4 genes in same order in both genomes (forward collinearity)
        var orthologPairs = CreateForwardCollinearPairs();

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert: single block with exact properties
        // Hand-calculated: 4 collinear forward genes → 1 block, strand '+'
        // Coordinates span first.Start1=1000 to last.End1=8000
        Assert.Multiple(() =>
        {
            Assert.That(blocks, Has.Count.EqualTo(1), "4 collinear genes should form exactly 1 block");
            Assert.That(blocks[0].Strand, Is.EqualTo('+'), "Forward collinearity → '+' strand");
            Assert.That(blocks[0].GeneCount, Is.EqualTo(4), "All 4 genes should be in the block");
            Assert.That(blocks[0].Species1Chromosome, Is.EqualTo("chr1"));
            Assert.That(blocks[0].Species2Chromosome, Is.EqualTo("chrA"));
            Assert.That(blocks[0].Species1Start, Is.EqualTo(1000), "Block starts at first gene");
            Assert.That(blocks[0].Species1End, Is.EqualTo(8000), "Block ends at last gene");
            Assert.That(blocks[0].Species2Start, Is.EqualTo(1000), "Target starts at first gene");
            Assert.That(blocks[0].Species2End, Is.EqualTo(8000), "Target ends at last gene");
        });
    }

    /// <summary>
    /// M2: Core functionality - detect inverted (reverse) collinear blocks.
    /// Source: Wikipedia (Synteny) - inverted synteny blocks
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_CollinearReverse_ReturnsBlockWithMinusStrand()
    {
        // Arrange: genes in reverse order in target genome
        var orthologPairs = CreateReverseCollinearPairs();

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert: single block with exact properties
        // Hand-calculated: 4 genes with decreasing species2 positions → strand '-'
        // Species2: Min(8000,2000)=2000, Max(9000,3000)=9000
        Assert.Multiple(() =>
        {
            Assert.That(blocks, Has.Count.EqualTo(1), "4 reverse-collinear genes → exactly 1 block");
            Assert.That(blocks[0].Strand, Is.EqualTo('-'), "Reverse collinearity → '-' strand");
            Assert.That(blocks[0].GeneCount, Is.EqualTo(4), "All 4 genes should be in the block");
            Assert.That(blocks[0].Species1Start, Is.EqualTo(1000));
            Assert.That(blocks[0].Species1End, Is.EqualTo(8000));
            Assert.That(blocks[0].Species2Start, Is.EqualTo(2000), "Min of first/last species2 start");
            Assert.That(blocks[0].Species2End, Is.EqualTo(9000), "Max of first/last species2 end");
        });
    }

    /// <summary>
    /// M3: minGenes threshold enforcement.
    /// Source: Definition - blocks require minimum gene count
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_TooFewGenes_ReturnsEmpty()
    {
        // Arrange: only 1 gene (below minGenes=3)
        var orthologPairs = new List<(string, int, int, string, string, int, int, string)>
        {
            ("chr1", 1000, 2000, "gene1", "chrA", 1000, 2000, "geneA"),
        };

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3).ToList();

        // Assert
        Assert.That(blocks, Is.Empty, "Should return empty when genes < minGenes");
    }

    /// <summary>
    /// M4: Edge case - empty input returns empty.
    /// Source: Implementation
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_EmptyInput_ReturnsEmpty()
    {
        // Arrange
        var orthologPairs = new List<(string, int, int, string, string, int, int, string)>();

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3).ToList();

        // Assert
        Assert.That(blocks, Is.Empty, "Empty input should return empty result");
    }

    /// <summary>
    /// M5: Boundary - exactly minGenes should return a block.
    /// Source: Definition
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_ExactlyMinGenes_ReturnsBlock()
    {
        // Arrange: exactly 3 genes with minGenes=3
        var orthologPairs = new List<(string, int, int, string, string, int, int, string)>
        {
            ("chr1", 1000, 2000, "gene1", "chrA", 1000, 2000, "geneA"),
            ("chr1", 3000, 4000, "gene2", "chrA", 3000, 4000, "geneB"),
            ("chr1", 5000, 6000, "gene3", "chrA", 5000, 6000, "geneC"),
        };

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert: hand-calculated: exactly minGenes forward-collinear genes → 1 block
        Assert.Multiple(() =>
        {
            Assert.That(blocks, Has.Count.EqualTo(1), "Exactly minGenes should form 1 block");
            Assert.That(blocks[0].GeneCount, Is.EqualTo(3), "GeneCount should equal minGenes");
            Assert.That(blocks[0].Strand, Is.EqualTo('+'), "Forward collinearity");
            Assert.That(blocks[0].Species1Start, Is.EqualTo(1000));
            Assert.That(blocks[0].Species1End, Is.EqualTo(6000));
        });
    }

    /// <summary>
    /// M6: Multiple chromosome pairs produce separate blocks.
    /// Source: Definition - blocks are grouped by chromosome pairs
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_MultipleChromosomePairs_SeparateBlocks()
    {
        // Arrange: genes on two different chromosome pairs
        var orthologPairs = new List<(string, int, int, string, string, int, int, string)>
        {
            // First pair: chr1 -> chrA
            ("chr1", 1000, 2000, "gene1", "chrA", 1000, 2000, "geneA"),
            ("chr1", 3000, 4000, "gene2", "chrA", 3000, 4000, "geneB"),
            ("chr1", 5000, 6000, "gene3", "chrA", 5000, 6000, "geneC"),
            // Second pair: chr2 -> chrB
            ("chr2", 1000, 2000, "gene4", "chrB", 1000, 2000, "geneD"),
            ("chr2", 3000, 4000, "gene5", "chrB", 3000, 4000, "geneE"),
            ("chr2", 5000, 6000, "gene6", "chrB", 5000, 6000, "geneF"),
        };

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert: hand-calculated: 2 chromosome pairs → 2 separate blocks, 3 genes each
        Assert.Multiple(() =>
        {
            Assert.That(blocks, Has.Count.EqualTo(2), "2 chromosome pairs → 2 blocks");
            var block1 = blocks.First(b => b.Species1Chromosome == "chr1");
            var block2 = blocks.First(b => b.Species1Chromosome == "chr2");
            Assert.That(block1.Species2Chromosome, Is.EqualTo("chrA"));
            Assert.That(block1.GeneCount, Is.EqualTo(3));
            Assert.That(block1.Species1Start, Is.EqualTo(1000));
            Assert.That(block1.Species1End, Is.EqualTo(6000));
            Assert.That(block2.Species2Chromosome, Is.EqualTo("chrB"));
            Assert.That(block2.GeneCount, Is.EqualTo(3));
            Assert.That(block2.Species1Start, Is.EqualTo(1000));
            Assert.That(block2.Species1End, Is.EqualTo(6000));
        });
    }

    /// <summary>
    /// M16: maxGap parameter splits blocks when gap exceeds threshold.
    /// Source: MCScanX (Wang et al. 2012) - gap tolerance in synteny detection
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_GapExceedsMaxGap_SplitsIntoSeparateBlocks()
    {
        // Arrange: 6 collinear genes, 3 close + 3MB gap + 3 close
        var orthologPairs = new List<(string, int, int, string, string, int, int, string)>
        {
            ("chr1", 1000, 2000, "gene1", "chrA", 1000, 2000, "geneA"),
            ("chr1", 3000, 4000, "gene2", "chrA", 3000, 4000, "geneB"),
            ("chr1", 5000, 6000, "gene3", "chrA", 5000, 6000, "geneC"),
            // Gap: 3000000 - 6000 = 2994000 bp > maxGap=2 (2MB)
            ("chr1", 3000000, 4000000, "gene4", "chrA", 3000000, 4000000, "geneD"),
            ("chr1", 5000000, 6000000, "gene5", "chrA", 5000000, 6000000, "geneE"),
            ("chr1", 7000000, 8000000, "gene6", "chrA", 7000000, 8000000, "geneF"),
        };

        // Act: maxGap=2 means 2MB threshold; gap between genes 3-4 is ~3MB -> split
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 2).ToList();

        // Assert: hand-calculated: 2 blocks of 3 genes each
        // Block 1: genes 1-3, chr1:1000-6000 -> chrA:1000-6000
        // Block 2: genes 4-6, chr1:3000000-8000000 -> chrA:3000000-8000000
        Assert.Multiple(() =>
        {
            Assert.That(blocks, Has.Count.EqualTo(2), "Gap > maxGap should split into 2 blocks");
            Assert.That(blocks[0].GeneCount, Is.EqualTo(3));
            Assert.That(blocks[0].Species1Start, Is.EqualTo(1000));
            Assert.That(blocks[0].Species1End, Is.EqualTo(6000));
            Assert.That(blocks[1].GeneCount, Is.EqualTo(3));
            Assert.That(blocks[1].Species1Start, Is.EqualTo(3000000));
            Assert.That(blocks[1].Species1End, Is.EqualTo(8000000));
        });
    }

    #endregion

    #region DetectRearrangements - MUST Tests

    /// <summary>
    /// M9: Core functionality - detect inversions.
    /// Source: Wikipedia (Chromosomal rearrangement) - inversion definition
    /// </summary>
    [Test]
    public void DetectRearrangements_Inversion_DetectsInversion()
    {
        // Arrange: adjacent blocks with strand change (same target chromosome)
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 60000, 100000, "chrA", 60000, 100000, '-', 8, 0.93)
        };

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert: the event is the inverted segment, as in SyRI (Goel et al. 2019), not the gap before it
        Assert.Multiple(() =>
        {
            Assert.That(rearrangements, Has.Count.EqualTo(1), "Exactly 1 inversion");
            Assert.That(rearrangements[0].Type, Is.EqualTo("Inversion"));
            Assert.That(rearrangements[0].Chromosome1, Is.EqualTo("chr1"));
            Assert.That(rearrangements[0].Position1, Is.EqualTo(60000));
            Assert.That(rearrangements[0].Position2, Is.EqualTo(100000));
            Assert.That(rearrangements[0].Size, Is.EqualTo(40000));
        });
    }

    /// <summary>
    /// M10: Core functionality - detect translocations.
    /// Source: Wikipedia (Chromosomal rearrangement) - translocation definition
    /// </summary>
    [Test]
    public void DetectRearrangements_Translocation_DetectsTranslocation()
    {
        // Arrange: adjacent blocks mapping to different chromosomes
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 60000, 100000, "chrB", 1000, 40000, '+', 8, 0.93)
        };

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert: chrA covers more of chr1, so it is the homologue and the segment on chrB has moved
        Assert.Multiple(() =>
        {
            Assert.That(rearrangements, Has.Count.EqualTo(1), "Exactly 1 translocation");
            Assert.That(rearrangements[0].Type, Is.EqualTo("Translocation"));
            Assert.That(rearrangements[0].Chromosome1, Is.EqualTo("chr1"));
            Assert.That(rearrangements[0].Position1, Is.EqualTo(60000));
            Assert.That(rearrangements[0].Chromosome2, Is.EqualTo("chrB"));
            Assert.That(rearrangements[0].Position2, Is.EqualTo(1000));
            Assert.That(rearrangements[0].Size, Is.EqualTo(40000), "Length of the moved segment");
        });
    }

    /// <summary>
    /// M11: Edge case - empty input returns empty.
    /// Source: Implementation
    /// </summary>
    [Test]
    public void DetectRearrangements_EmptyInput_ReturnsEmpty()
    {
        // Arrange
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>();

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        Assert.That(rearrangements, Is.Empty, "Empty input should return empty result");
    }

    /// <summary>
    /// M12: Edge case - single block has no adjacent pairs.
    /// Source: Definition
    /// </summary>
    [Test]
    public void DetectRearrangements_SingleBlock_ReturnsEmpty()
    {
        // Arrange
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95)
        };

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        Assert.That(rearrangements, Is.Empty,
            "Single block has no adjacent pairs for comparison");
    }

    /// <summary>
    /// M13: Collinear genome with no rearrangements.
    /// Source: Definition
    /// </summary>
    [Test]
    public void DetectRearrangements_NoRearrangements_ReturnsEmpty()
    {
        // Arrange: perfectly collinear blocks (same chromosome, same strand)
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 60000, 100000, "chrA", 60000, 100000, '+', 8, 0.93),
            new("chr1", 110000, 150000, "chrA", 110000, 150000, '+', 6, 0.91)
        };

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        Assert.That(rearrangements, Is.Empty,
            "Perfectly collinear blocks should produce no rearrangements");
    }

    #endregion

    #region SHOULD Tests - Invariants

    /// <summary>
    /// S1: Strand invariant - must be '+' or '-'.
    /// Source: Definition
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_StrandIsValidChar()
    {
        // Arrange
        var orthologPairs = CreateForwardCollinearPairs();

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert
        Assert.That(blocks.All(b => b.Strand == '+' || b.Strand == '-'), Is.True,
            "All blocks must have strand '+' or '-'");
    }

    /// <summary>
    /// S2: SequenceIdentity is NaN when not computable from coordinate-only input.
    /// Source: MCScanX (Wang et al. 2012) - identity requires BLAST alignment data
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_SequenceIdentityIsNaN()
    {
        // Arrange
        var orthologPairs = CreateForwardCollinearPairs();

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert: Identity not computable from coordinate data alone (no sequences provided)
        Assert.That(blocks.All(b => double.IsNaN(b.SequenceIdentity)), Is.True,
            "SequenceIdentity should be NaN when not computable from coordinate-only input");
    }

    /// <summary>
    /// S3: Coordinates invariant - Start <= End.
    /// Source: Definition
    /// </summary>
    [Test]
    public void FindSyntenyBlocks_CoordinatesValid()
    {
        // Arrange
        var orthologPairs = CreateForwardCollinearPairs();

        // Act
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(
            orthologPairs, minGenes: 3, maxGap: 10).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(blocks.All(b => b.Species1Start <= b.Species1End), Is.True,
                "Species1Start must be <= Species1End");
            Assert.That(blocks.All(b => b.Species2Start <= b.Species2End), Is.True,
                "Species2Start must be <= Species2End");
        });
    }

    /// <summary>
    /// S4: Rearrangement Type invariant - recognized values only.
    /// Source: Definition
    /// </summary>
    [Test]
    public void DetectRearrangements_TypeIsRecognizedValue()
    {
        // Arrange: create blocks that will produce rearrangements
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 60000, 100000, "chrA", 60000, 100000, '-', 8, 0.93),
            new("chr1", 110000, 150000, "chrB", 1000, 40000, '+', 6, 0.91)
        };

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        var validTypes = new[] { "Inversion", "Translocation", "Deletion", "Insertion", "Duplication" };
        Assert.That(rearrangements.All(r => validTypes.Contains(r.Type)), Is.True,
            "All rearrangement types must be recognized values");
    }

    /// <summary>
    /// S5: Position1 invariant - always set for rearrangements.
    /// Source: Definition
    /// </summary>
    [Test]
    public void DetectRearrangements_Position1AlwaysSet()
    {
        // Arrange
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 60000, 100000, "chrB", 1000, 40000, '+', 8, 0.93)
        };

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        Assert.That(rearrangements.All(r => r.Position1 > 0), Is.True,
            "Position1 must be set for all rearrangements");
    }

    /// <summary>
    /// M14: Core functionality - detect deletions.
    /// Source: Wikipedia (Chromosomal rearrangement) - deletion = segment is removed
    /// </summary>
    [Test]
    public void DetectRearrangements_Deletion_DetectsDeletion()
    {
        // Arrange: adjacent blocks on same chromosome pair, same strand,
        // with asymmetric gap (large gap in species 1, small gap in species 2)
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 150000, 200000, "chrA", 55000, 100000, '+', 8, 0.93)
        };
        // Hand-calculated:
        // gap1 = 150000 - 50000 = 100000
        // gap2 = 55000 - 50000 = 5000 (strand='+')
        // gap1 > gap2*2: 100000 > 10000 → true → Deletion
        // Size = gap1 - gap2 = 100000 - 5000 = 95000

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(rearrangements, Has.Count.EqualTo(1), "Exactly 1 deletion");
            Assert.That(rearrangements[0].Type, Is.EqualTo("Deletion"));
            Assert.That(rearrangements[0].Chromosome1, Is.EqualTo("chr1"));
            Assert.That(rearrangements[0].Position1, Is.EqualTo(50000));
            Assert.That(rearrangements[0].Position2, Is.EqualTo(150000));
            Assert.That(rearrangements[0].Size, Is.EqualTo(95000),
                "Deletion size = gap1 - gap2 = 100000 - 5000");
        });
    }

    /// <summary>
    /// M15: Core functionality - detect duplications.
    /// Source: Wikipedia (Chromosomal rearrangement) - duplication = segment is copied
    /// </summary>
    [Test]
    public void DetectRearrangements_Duplication_DetectsDuplication()
    {
        // Arrange: overlapping species 1 coordinates mapping to different species 2 locations
        var blocks = new List<ChromosomeAnalyzer.SyntenyBlock>
        {
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 20000, 70000, "chrA", 200000, 250000, '+', 8, 0.93)
        };
        // Hand-calculated:
        // Overlap in species 1: max(1000,20000)=20000 to min(50000,70000)=50000
        // Different species 2 locations → Duplication
        // Size = 50000 - 20000 = 30000

        // Act
        var rearrangements = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(rearrangements, Has.Count.EqualTo(1), "Exactly 1 duplication");
            Assert.That(rearrangements[0].Type, Is.EqualTo("Duplication"));
            Assert.That(rearrangements[0].Chromosome1, Is.EqualTo("chr1"));
            Assert.That(rearrangements[0].Position1, Is.EqualTo(20000), "Overlap start");
            Assert.That(rearrangements[0].Chromosome2, Is.EqualTo("chrA"));
            Assert.That(rearrangements[0].Position2, Is.EqualTo(200000), "Target block start");
            Assert.That(rearrangements[0].Size, Is.EqualTo(30000),
                "Duplication size = overlap extent = 50000 - 20000");
        });
    }

    #endregion

    #region FindSyntenyBlocks - gene order

    [TestCase(new[] { 1, 2, 5, 3, 4 }, "+4[0-4500>1000-4500]", TestName = "FindSyntenyBlocks_SingleOutlier_DoesNotBreakBlock")]
    [TestCase(new[] { 1, 2, 3, 9, 8, 7, 10, 11, 12 }, "+3[0-2500>1000-3500] -3[3000-5500>7000-9500] +3[6000-8500>10000-12500]",
        TestName = "FindSyntenyBlocks_InvertedSegment_CutsForwardChain")]
    [TestCase(new[] { 0, 1, 2, 9, 10, 11, 3, 4, 5, 6 }, "+3[0-2500>0-2500] +3[3000-5500>9000-11500] +4[6000-9500>3000-6500]",
        TestName = "FindSyntenyBlocks_MovedSegment_CutsForwardChain")]
    public void FindSyntenyBlocks_GeneOrder_MatchesOracle(int[] order, string expected)
    {
        // tools/review/oracles/B19/synt_mcscanx_oracle.py
        var blocks = ChromosomeAnalyzer.FindSyntenyBlocks(order.Select((y, x) => Pair(x, y)));

        Assert.That(string.Join(" ", blocks.Select(Show)), Is.EqualTo(expected));
    }

    [TestCase(1)]
    [TestCase(-1)]
    public void FindSyntenyBlocks_OverlappingGenes_KeepTheirOrder(int direction)
    {
        // Genes of 1500 bp every 1000 bp.
        var pairs = Enumerable.Range(0, 4).Select(i =>
        {
            int start2 = 10000 + direction * i * 1000;
            return ("1", i * 1000, i * 1000 + 1500, $"g{i}", "A", start2, start2 + 1500, $"h{i}");
        });

        var block = ChromosomeAnalyzer.FindSyntenyBlocks(pairs).Single();

        Assert.That((block.Strand, block.GeneCount), Is.EqualTo((direction > 0 ? '+' : '-', 4)));
    }

    [Test]
    public void FindSyntenyBlocks_InvertedLongGenes_GapExcludesGeneLength()
    {
        // 900 kb genes, 200 kb apart: within 1 Mb in both orientations.
        var pairs = Enumerable.Range(0, 3).Select(i =>
            ("1", i * 1_100_000, i * 1_100_000 + 900_000, $"g{i}", "A", (9 - i) * 1_100_000, (9 - i) * 1_100_000 + 900_000, $"h{i}"));

        Assert.That(ChromosomeAnalyzer.FindSyntenyBlocks(pairs, maxGap: 1).Single().GeneCount, Is.EqualTo(3));
    }

    [Test]
    public void FindSyntenyBlocks_NestedGene_BlockCoversLongestGene()
    {
        var pairs = new[]
        {
            ("1", 0, 500, "a", "A", 0, 500, "a"), ("1", 1000, 9000, "b", "A", 1000, 9000, "b"), ("1", 2000, 3000, "c", "A", 2000, 3000, "c"),
        };

        var block = ChromosomeAnalyzer.FindSyntenyBlocks(pairs).Single();

        Assert.That((block.Species1End, block.Species2End), Is.EqualTo((9000, 9000)));
    }

    [Test]
    public void FindSyntenyBlocks_MaxGapBeyondIntRange_DoesNotOverflow()
    {
        var pairs = Enumerable.Range(0, 3).Select(i => Pair(i * 500_000, i * 500_000));

        Assert.That(ChromosomeAnalyzer.FindSyntenyBlocks(pairs, maxGap: 3000).Count(), Is.EqualTo(1));
    }

    [Test]
    public void FindSyntenyBlocks_InvalidArguments_ThrowEagerly()
    {
        var pairs = new[] { Pair(0, 0) };
        var reversed = new[] { ("1", 5, 4, "a", "A", 1, 2, "b") };

        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.FindSyntenyBlocks(null!), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.FindSyntenyBlocks(pairs, minGenes: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.FindSyntenyBlocks(pairs, maxGap: -1), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.FindSyntenyBlocks(reversed), Throws.ArgumentException);
        });
    }

    #endregion

    #region FindCollinearBlocks - MCScanX

    // Matches between two chromosomes of 61 genes: a forward and an inverted segment, two matches of one gene, noise.
    private static readonly (int X, int Y)[] McScanXMatches =
    [
        .. Enumerable.Range(1, 8).Select(i => (i, i + 10)), (4, 16), (5, 40), (9, 60),
        .. Enumerable.Range(0, 9).Select(i => (20 + i, 50 - 2 * i)), (33, 3), (35, 5),
    ];

    private static IEnumerable<(string, int, string)> AllGenes(string chromosome, string prefix, int count = 61) =>
        Enumerable.Range(0, count).Select(i => (chromosome, i * 1000, $"{prefix}{i}"));

    [Test]
    public void FindCollinearBlocks_DefaultOptions_MatchMcScanX()
    {
        // MCScanX -b 2: score 432 E 7.8e-15 plus, score 431 E 1.2e-11 minus, 9 pairs each; more digits from
        // tools/review/oracles/B19/synt_mcscanx_oracle.py
        var blocks = ChromosomeAnalyzer.FindCollinearBlocks(
            McScanXMatches.Select(m => Pair(m.X, m.Y)), AllGenes("1", "g"), AllGenes("A", "h"));

        Assert.Multiple(() =>
        {
            Assert.That(blocks.Select(b => (b.Block.Strand, b.Score)), Is.EqualTo(new[] { ('+', 432.0), ('-', 431.0) }));
            Assert.That(blocks[0].EValue, Is.EqualTo(7.789548423786851e-15).Within(1e-9).Percent);
            Assert.That(blocks[1].EValue, Is.EqualTo(1.1524977422729261e-11).Within(1e-9).Percent);
            Assert.That(string.Join(" ", blocks[0].GenePairs.Select(g => g.Gene1 + g.Gene2)),
                Is.EqualTo("g1h11 g2h12 g3h13 g4h14 g5h15 g6h16 g7h17 g8h18 g27h36"));
            Assert.That(string.Join(" ", blocks[1].GenePairs.Select(g => g.Gene1 + g.Gene2)),
                Is.EqualTo("g9h60 g20h50 g21h48 g22h46 g23h44 g24h42 g25h40 g26h38 g28h34"));
        });
    }

    [TestCase(5, 0.003662109374999998, false)]
    [TestCase(7, 4.630688072617694e-06, true)]
    public void FindCollinearBlocks_EvenlySpacedGenes_FilteredByEValue(int genes, double eValue, bool passes)
    {
        // E = 2 · n!/(n-1)^(2(n-1)), cutoff 1e-5.
        var pairs = Enumerable.Range(0, genes).Select(i => Pair(i, i)).ToList();

        var all = ChromosomeAnalyzer.FindCollinearBlocks(pairs, options: new CollinearityChainer.Options(MaxEValue: double.PositiveInfinity));

        Assert.That(all.Single().EValue, Is.EqualTo(eValue).Within(1e-9).Percent);
        Assert.That(ChromosomeAnalyzer.FindCollinearBlocks(pairs), Has.Count.EqualTo(passes ? 1 : 0));
    }

    // E = 2 · P(N, m) · Π (l1·l2)/(L1·L2) (Wang et al. 2006): one anchor leaves 2 · P(1, 1) = 2.
    [TestCase(1e-5, 0)]
    [TestCase(2.0, 0)]
    [TestCase(2.1, 3)]
    [TestCase(double.PositiveInfinity, 3)]
    public void FindCollinearBlocks_SingleAnchors_HaveEValueTwo(double maxEValue, int expected)
    {
        // Far apart on alternating chromosomes, so that no two pairs chain.
        var pairs = new[] { Pair(0, 0), Pair(100, 200), Pair(200, 100) };
        var options = new CollinearityChainer.Options(MatchSize: 1, MaxGaps: 0, MaxEValue: maxEValue);

        var blocks = ChromosomeAnalyzer.FindCollinearBlocks(pairs, AllGenes("1", "g", 300), AllGenes("A", "h", 300), options);

        Assert.That(blocks.Select(b => b.EValue), Is.EqualTo(Enumerable.Repeat(2.0, expected)).Within(1e-12));
    }

    [Test]
    public void FindChains_AnchorsWithoutExtent_HaveAnEValue()
    {
        // Three genes that start at the same position of the first chromosome: only the second one gives ratios.
        var anchors = Enumerable.Range(0, 3).Select(i => new CollinearityChainer.Anchor(i, i, 50, 60 + i, 100 * i, 100 * i + 9)).ToList();

        var chain = CollinearityChainer.FindChains(anchors, new(MatchSize: 3, MaxEValue: 100))[0];

        Assert.That(chain.EValue, Is.EqualTo(2 * 6 * 0.25).Within(1e-9)); // 2 · 3! · (100/200)²
    }

    [Test]
    public void FindCollinearBlocks_InterveningGenes_CountAsGaps()
    {
        // Ten pairs with 26 genes between two halves: above the MCScanX limit of 25.
        var pairs = Enumerable.Range(0, 20).Select(i => Pair(i < 10 ? i : i + 26, i < 10 ? i : i + 26)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.FindCollinearBlocks(pairs).Select(b => b.GenePairs.Count), Is.EqualTo(new[] { 20 }));
            Assert.That(ChromosomeAnalyzer.FindCollinearBlocks(pairs, AllGenes("1", "g"), AllGenes("A", "h")).Select(b => b.GenePairs.Count),
                Is.EqualTo(new[] { 10, 10 }));
        });
    }

    [Test]
    public void FindCollinearBlocks_InvalidArguments_Throw()
    {
        var pairs = new[] { Pair(0, 0) };
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.FindCollinearBlocks(null!), Throws.ArgumentNullException);
            Assert.That(ChromosomeAnalyzer.FindCollinearBlocks([]), Is.Empty);
            foreach (var options in new CollinearityChainer.Options[]
                     {
                         new(MatchScore: 0), new(MatchSize: 0), new(GapPenalty: 1), new(MaxGaps: -1), new(MaxEValue: double.NaN),
                         new(MaxEValue: -1), new(OverlapWindow: -1), new(MaxDistance: -1),
                     })
                Assert.That(() => ChromosomeAnalyzer.FindCollinearBlocks(pairs, options: options), Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion

    #region DetectRearrangements - SyRI model

    // Expected events: tools/review/oracles/B19/synt_rearrangement_oracle.py (seeds 8, 10, 13)
    [TestCase("2 2027 8626 1 2371 8970 + 0.98;1 1517 5956 1 11364 15803 + 0.98;1 6748 9839 1 17265 20356 + 1;1 8939 16100 1 19656 26817 + 1;"
        + "2 17249 26290 1 29644 38685 + 0.95;1 17742 33086 1 37985 53329 - 0.98;2 12028 15262 2 1264 4498 + 1;2 17249 26290 2 6664 15705 + 0.95;"
        + "2 27960 40681 2 15005 27726 + 0.95;2 39781 48546 2 28627 37392 + 1",
        "Duplication 1 8939 1 19656 900;Inversion 1 17742 . 33086 15344;Translocation 2 2027 1 2371 6599;Duplication 2 17249 1 29644 9041;"
        + "Deletion 2 25590 . 28660 700;Duplication 2 39781 2 28627 900")]
    [TestCase("1 1756 20998 1 980 20222 + 0.98;1 21843 38241 1 22735 39133 + 0.95;1 45024 56064 1 39150 50190 - 1;1 37341 42891 1 53916 59466 - 0.95;"
        + "2 1479 15554 2 1287 15362 + 0.95;2 1479 15554 2 17208 31283 + 0.98",
        "Insertion 1 20998 1 20222 1668;Inversion 1 37341 . 56064 18723;Duplication 2 1479 2 1287 14075")]
    [TestCase("1 1190 7575 A 829 7214 + 1;1 6675 11797 A 8674 13796 + 0.98;1 10897 17336 A 13096 19535 + 0.98;1 16436 23745 A 21157 28466 + 0.95;"
        + "1 26796 41238 A 30477 44919 + 0.95;1 40338 41110 A 45885 46657 + 0.95;2 28647 44897 B 1762 18012 + 0.95;2 18478 27189 B 21919 30630 + 0.98;"
        + "2 347 15427 B 33575 48655 - 1",
        "Duplication 1 6675 A 8674 900;Duplication 1 10897 A 13096 900;Duplication 1 16436 A 21157 900;Duplication 1 40338 A 45885 772;"
        + "Translocation 2 347 B 33575 15080;Translocation 2 18478 B 21919 8711")]
    public void DetectRearrangements_RearrangedGenomes_MatchOracle(string blocks, string expected)
    {
        var input = blocks.Split(';').Select(line => line.Split(' ')).Select(f => new ChromosomeAnalyzer.SyntenyBlock(
            f[0], int.Parse(f[1]), int.Parse(f[2]), f[3], int.Parse(f[4]), int.Parse(f[5]), f[6][0], 5,
            double.Parse(f[7], System.Globalization.CultureInfo.InvariantCulture)));

        Assert.That(ShowEvents(ChromosomeAnalyzer.DetectRearrangements(input)), Is.EqualTo(expected));
    }

    // Genome 1: 40 genes in order; genome 2 by construction. The events are known, whatever the algorithm.
    [TestCase("0-39", "", TestName = "FindAndDetect_SameOrder_NoEvents")]
    [TestCase("39-0", "", TestName = "FindAndDetect_ReversedAssembly_NoEvents")]
    [TestCase("0-14 24-15 25-39", "Inversion 1 150000 . 245000 95000", TestName = "FindAndDetect_Inversion_OneEventForTheSegment")]
    [TestCase("0-9 20-29 10-19 30-39", "Translocation 1 200000 A 100000 95000", TestName = "FindAndDetect_MovedSegment_OneTranslocation")]
    public void FindAndDetect_ConstructedGenome_ReportsConstructedEvent(string genome2, string expected)
    {
        Assert.That(ShowEvents(ChromosomeAnalyzer.DetectRearrangements(
            ChromosomeAnalyzer.FindSyntenyBlocks(Constructed(genome2, "A"), minGenes: 3))), Is.EqualTo(expected));
    }

    [TestCase(1, "Deletion 1 5605000 . 8000000 2000000")]
    [TestCase(3, "", Description = "The deletion is shorter than maxGap and stays inside one block.")]
    public void FindAndDetect_MissingGenes_DeletionWhenLongerThanMaxGap(int maxGap, string expected)
    {
        // Genes of 5 kb every 400 kb; genome 2 lacks genes 15-19.
        var pairs = Enumerable.Range(0, 40).Where(i => i is < 15 or >= 20).Select((gene, i) =>
            ("1", gene * 400_000, gene * 400_000 + 5000, $"g{gene}", "A", i * 400_000, i * 400_000 + 5000, $"h{i}"));

        Assert.That(ShowEvents(ChromosomeAnalyzer.DetectRearrangements(
            ChromosomeAnalyzer.FindSyntenyBlocks(pairs, maxGap: maxGap))), Is.EqualTo(expected));
    }

    [Test]
    public void DetectRearrangements_ExtraSequenceInSpecies2_IsInsertion()
    {
        var events = ChromosomeAnalyzer.DetectRearrangements(
        [
            new("chr1", 1000, 50000, "chrA", 1000, 50000, '+', 10, 0.95),
            new("chr1", 55000, 100000, "chrA", 150000, 200000, '+', 8, 0.93),
        ]);

        Assert.That(ShowEvents(events), Is.EqualTo("Insertion chr1 50000 chrA 50000 95000"));
    }

    [Test]
    public void DetectRearrangements_InvalidBlocks_ThrowEagerly()
    {
        ChromosomeAnalyzer.SyntenyBlock valid = new("1", 0, 100, "A", 0, 100, '+', 3, double.NaN);
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.DetectRearrangements(null!), Throws.ArgumentNullException);
            foreach (var bad in new[]
                     {
                         valid with { Species1End = -1 }, valid with { Species2End = -1 }, valid with { Strand = '.' },
                         valid with { SequenceIdentity = -0.1 }, valid with { SequenceIdentity = double.PositiveInfinity },
                     })
                Assert.That(() => ChromosomeAnalyzer.DetectRearrangements([bad]), Throws.ArgumentException);
        });
    }

    #endregion

    #region Helper Methods

    private static (string, int, int, string, string, int, int, string) Pair(int x, int y) =>
        ("1", x * 1000, x * 1000 + 500, $"g{x}", "A", y * 1000, y * 1000 + 500, $"h{y}");

    private static string Show(ChromosomeAnalyzer.SyntenyBlock b) =>
        $"{b.Strand}{b.GeneCount}[{b.Species1Start}-{b.Species1End}>{b.Species2Start}-{b.Species2End}]";

    private static string ShowEvents(IEnumerable<ChromosomeAnalyzer.ChromosomalRearrangement> events) =>
        string.Join(";", events.Select(e => $"{e.Type} {e.Chromosome1} {e.Position1} {e.Chromosome2 ?? "."} {e.Position2} {e.Size}"));

    // Genes of 5 kb every 10 kb. "0-9 14-10" lists the genes of genome 1 in the order of genome 2.
    private static IEnumerable<(string, int, int, string, string, int, int, string)> Constructed(string genome2, string chromosome2) =>
        genome2.Split(' ')
            .Select(range => range.Split('-').Select(int.Parse).ToArray())
            .SelectMany(r => r[0] <= r[1] ? Enumerable.Range(r[0], r[1] - r[0] + 1) : Enumerable.Range(r[1], r[0] - r[1] + 1).Reverse())
            .Select((gene, i) => ("1", gene * 10000, gene * 10000 + 5000, $"g{gene}", chromosome2, i * 10000, i * 10000 + 5000, $"h{i}"));

    private static List<(string, int, int, string, string, int, int, string)> CreateForwardCollinearPairs()
    {
        return new List<(string, int, int, string, string, int, int, string)>
        {
            ("chr1", 1000, 2000, "gene1", "chrA", 1000, 2000, "geneA"),
            ("chr1", 3000, 4000, "gene2", "chrA", 3000, 4000, "geneB"),
            ("chr1", 5000, 6000, "gene3", "chrA", 5000, 6000, "geneC"),
            ("chr1", 7000, 8000, "gene4", "chrA", 7000, 8000, "geneD"),
        };
    }

    private static List<(string, int, int, string, string, int, int, string)> CreateReverseCollinearPairs()
    {
        return new List<(string, int, int, string, string, int, int, string)>
        {
            ("chr1", 1000, 2000, "gene1", "chrA", 8000, 9000, "geneA"),
            ("chr1", 3000, 4000, "gene2", "chrA", 6000, 7000, "geneB"),
            ("chr1", 5000, 6000, "gene3", "chrA", 4000, 5000, "geneC"),
            ("chr1", 7000, 8000, "gene4", "chrA", 2000, 3000, "geneD"),
        };
    }

    #endregion
}
