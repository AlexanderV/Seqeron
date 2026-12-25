using System.Text.RegularExpressions;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for CHROM-SYNT-001: Synteny Analysis
/// Covers FindSyntenyBlocks, FindCollinearBlocks (also within one genome), AlignCollinearBlocks, FindTandemPairs and
/// DetectRearrangements.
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
        // Size = both ends included = 50000 - 20000 + 1 = 30001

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
            Assert.That(rearrangements[0].Size, Is.EqualTo(30001),
                "Duplication size = shared bases = 50000 - 20000 + 1");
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

    #region Collinear blocks within one genome - MCScanX

    // Expected values: MCScanX -b 1 on this genome (synt_mcscanx_oracle.py reads the same files).
    private static readonly List<(string Chromosome, int Start, string Gene)> OneGenome =
    [
        .. Enumerable.Range(0, 70).Select(i => ("at1", i * 1000, $"a{i:00}")),
        .. Enumerable.Range(0, 40).Select(i => ("at2", i * 1000, $"b{i:00}")),
    ];

    private static readonly List<(string Gene1, string Gene2)> Homologues =
    [
        .. Enumerable.Range(0, 10).Where(i => i != 5).Select(i => ($"a{i:00}", $"a{i + 30:00}")),
        .. Enumerable.Range(2, 10).Select(i => ($"b{i + 8:00}", $"a{i:00}")),
        .. Enumerable.Range(44, 10).Select(i => ($"a{i:00}", $"a{109 - i:00}")),       // inverted copy beside the original
        .. Enumerable.Range(15, 12).Select(i => ($"a{i + 1:00}", $"a{i:00}")),         // tandem array
        ("a69", "a69"),
    ];

    private static IReadOnlyList<ChromosomeAnalyzer.CollinearBlock> WithinGenome()
    {
        var position = OneGenome.ToDictionary(g => g.Gene);
        return ChromosomeAnalyzer.FindCollinearBlocksWithinGenome(Homologues.Select(h => (position[h.Gene1], position[h.Gene2]))
            .Select(h => (h.Item1.Chromosome, h.Item1.Start, h.Item1.Start + 500, h.Item1.Gene,
                h.Item2.Chromosome, h.Item2.Start, h.Item2.Start + 500, h.Item2.Gene)), OneGenome);
    }

    [Test]
    public void FindCollinearBlocksWithinGenome_CopiesAndTandemArray_MatchMcScanX()
    {
        var blocks = WithinGenome();

        Assert.That(blocks.Select(b => $"{b.Block.Species1Chromosome}&{b.Block.Species2Chromosome} {b.Block.Strand} {b.Score} "
                + $"{b.GenePairs.Count} {b.GenePairs[0].Gene1}{b.GenePairs[0].Gene2} {b.GenePairs[^1].Gene1}{b.GenePairs[^1].Gene2}"),
            Is.EqualTo(new[] { "at1&at1 + 449 9 a00a30 a09a39", "at1&at1 - 500 10 a44a65 a53a56", "at1&at2 + 500 10 a02b10 a11b19" }));
        Assert.That(blocks[0].EValue, Is.EqualTo(1.6e-9).Within(0.05e-9));
        Assert.That(blocks[1].EValue, Is.EqualTo(4.8e-11).Within(0.05e-11));
    }

    [Test]
    public void FindCollinearBlocksWithinGenome_RepeatedAndSwappedPairs_CountOnce()
    {
        var pairs = Enumerable.Range(0, 10).Select(i => ("1", i * 1000, i * 1000 + 500, $"g{i}", "2", i * 1000, i * 1000 + 500, $"h{i}")).ToList();
        var both = pairs.Concat(pairs.Select(p => (p.Item5, p.Item6, p.Item7, p.Item8, p.Item1, p.Item2, p.Item3, p.Item4)));

        var block = ChromosomeAnalyzer.FindCollinearBlocksWithinGenome(both).Single();

        Assert.That((block.Score, block.GenePairs.Count, block.Block.Species1Chromosome), Is.EqualTo((500, 10, "1")));
    }

    [Test]
    public void AlignCollinearBlocks_WithinGenome_MatchesMcScanX()
    {
        var rows = ChromosomeAnalyzer.AlignCollinearBlocks(WithinGenome(), OneGenome).ToDictionary(
            r => r.Gene, r => $"{r.Depth} {string.Join(",", r.Columns.Select(c => c is null ? "" : c.Value.Partner ?? "|"))}");

        var expected = OneGenome.ToDictionary(g => g.Gene, _ => "0 ");
        for (int i = 0; i < 10; i++)
        {
            expected[$"a{i:00}"] = i == 5 ? "2 |,b13" : i < 2 ? $"1 a{i + 30:00}" : $"2 a{i + 30:00},b{i + 8:00}";
            expected[$"a{i + 30:00}"] = i == 5 ? "1 |" : $"1 a{i:00}";
            expected[$"a{i + 44:00}"] = $"1 a{65 - i:00}";
            expected[$"a{i + 56:00}"] = $"1 a{53 - i:00}";
            expected[$"b{i + 10:00}"] = $"1 a{i + 2:00}";
        }

        expected["a10"] = "1 ,b18";
        expected["a11"] = "1 ,b19";
        Assert.That(rows, Is.EquivalentTo(expected));
    }

    [Test]
    public void FindTandemPairs_NeighbouringHomologues_MatchMcScanX()
    {
        Assert.That(ChromosomeAnalyzer.FindTandemPairs(Homologues, OneGenome),
            Is.EqualTo(Enumerable.Range(15, 12).Select(i => ($"a{i + 1:00}", $"a{i:00}"))));
        Assert.That(ChromosomeAnalyzer.FindTandemPairs([("a69", "b00")], OneGenome), Is.Empty, "last and first gene of two chromosomes");
    }

    // Genes a and b share a start; block 0 begins at b, block 1 at a. MCScanX (msa.cc orders by start only) writes block 1
    // over block 0 at b, c, d and shows depth 1 there; here both blocks keep a column.
    [Test]
    public void AlignCollinearBlocks_GenesSharingAStart_KeepsEveryBlock()
    {
        (string, int, string)[] genes =
        [
            ("aa0", 10, "a"), ("aa0", 10, "b"), ("aa0", 20, "c"), ("aa0", 30, "d"), ("aa0", 40, "e"),
            ("bb1", 100, "x1"), ("bb1", 200, "x2"), ("bb1", 300, "x3"),
            ("bb2", 100, "y1"), ("bb2", 200, "y2"), ("bb2", 300, "y3"),
        ];
        ChromosomeAnalyzer.CollinearBlock[] blocks =
        [
            new(default!, 150, 0.75, [("b", "x1"), ("c", "x2"), ("d", "x3")]),
            new(default!, 148, 0.67, [("a", "y1"), ("d", "y2"), ("e", "y3")]),
        ];

        var rows = ChromosomeAnalyzer.AlignCollinearBlocks(blocks, genes).Select(
            r => $"{r.Gene} {r.Depth} {string.Join(",", r.Columns.Select(c => c is null ? "" : c.Value.Partner ?? "|"))}");

        Assert.That(rows.Take(5), Is.EqualTo(new[] { "a 1 y1", "b 2 |,x1", "c 2 |,x2", "d 2 y2,x3", "e 1 y3" }));
    }

    // MCScanX keeps one match per pair of genes, so the .tandem file names each pair once.
    [Test]
    public void FindTandemPairs_PairInBothOrientations_IsReportedOnce()
    {
        Assert.That(ChromosomeAnalyzer.FindTandemPairs([("a01", "a00"), ("a00", "a01"), ("a01", "a00")], OneGenome),
            Is.EqualTo(new[] { ("a01", "a00") }));
    }

    [Test]
    public void WithinGenomeMethods_InvalidArguments_Throw()
    {
        var blocks = WithinGenome();
        Assert.Multiple(() =>
        {
            Assert.That(() => ChromosomeAnalyzer.FindCollinearBlocksWithinGenome(null!), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.FindCollinearBlocksWithinGenome([("1", 5, 4, "a", "1", 7, 9, "b")]), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.AlignCollinearBlocks(null!, OneGenome), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.AlignCollinearBlocks(blocks, null!), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.AlignCollinearBlocks(blocks, OneGenome.Skip(1)), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.AlignCollinearBlocks(blocks, OneGenome.Append(OneGenome[0])), Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.FindTandemPairs(null!, OneGenome), Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.FindTandemPairs([("a00", "x")], OneGenome), Throws.ArgumentException);
        });
    }

    #endregion

    #region DetectRearrangements - SyRI model

    // Expected events: tools/review/oracles/B19/synt_rearrangement_oracle.py (seeds 8, 10, 13)
    [TestCase("2 2027 8626 1 2371 8970 + 0.98;1 1517 5956 1 11364 15803 + 0.98;1 6748 9839 1 17265 20356 + 1;1 8939 16100 1 19656 26817 + 1;"
        + "2 17249 26290 1 29644 38685 + 0.95;1 17742 33086 1 37985 53329 - 0.98;2 12028 15262 2 1264 4498 + 1;2 17249 26290 2 6664 15705 + 0.95;"
        + "2 27960 40681 2 15005 27726 + 0.95;2 39781 48546 2 28627 37392 + 1",
        "Duplication 1 8939 1 19656 901;Inversion 1 17742 . 33086 15344;Translocation 2 2027 1 2371 6599;Duplication 2 17249 1 29644 9041;"
        + "Deletion 2 25589 . 28661 701;Duplication 2 39781 2 28627 901")]
    [TestCase("1 1756 20998 1 980 20222 + 0.98;1 21843 38241 1 22735 39133 + 0.95;1 45024 56064 1 39150 50190 - 1;1 37341 42891 1 53916 59466 - 0.95;"
        + "2 1479 15554 2 1287 15362 + 0.95;2 1479 15554 2 17208 31283 + 0.98",
        "Insertion 1 20998 1 20222 1668;Inversion 1 37341 . 56064 18723;Duplication 2 1479 2 1287 14075")]
    [TestCase("1 1190 7575 A 829 7214 + 1;1 6675 11797 A 8674 13796 + 0.98;1 10897 17336 A 13096 19535 + 0.98;1 16436 23745 A 21157 28466 + 0.95;"
        + "1 26796 41238 A 30477 44919 + 0.95;1 40338 41110 A 45885 46657 + 0.95;2 28647 44897 B 1762 18012 + 0.95;2 18478 27189 B 21919 30630 + 0.98;"
        + "2 347 15427 B 33575 48655 - 1",
        "Duplication 1 6675 A 8674 901;Duplication 1 10897 A 13096 901;Duplication 1 16436 A 21157 901;Duplication 1 40338 A 45885 772;"
        + "Translocation 2 347 B 33575 15080;Translocation 2 18478 B 21919 8711")]
    public void DetectRearrangements_RearrangedGenomes_MatchOracle(string blocks, string expected)
    {
        Assert.That(ShowEvents(ChromosomeAnalyzer.DetectRearrangements(ParseBlocks(blocks))), Is.EqualTo(expected));
    }

    // Moved and copied segments in several blocks that compete for the same places; SyRI's own rule for distances.
    // Expected events: synt_rearrangement_oracle.py (copies 2, 4, 6)
    [TestCase("1 0 4853 1 0 4853 + 1.0;1 6354 21185 1 6244 21075 + 1.0;1 23956 35199 1 26124 37367 + 1.0;"
        + "2 58307 58870 2 4708 5271 + 0.95;2 58818 59683 2 5532 6397 + 0.95;2 60627 61563 2 7341 8277 + 0.95;"
        + "2 58307 63387 2 60477 65557 + 1.0;2 64642 68515 2 66388 70261 + 0.95;1 47712 51196 2 48142 51626 - 1.0;"
        + "1 51734 56739 2 41741 46746 - 0.95;1 47712 48012 1 13914 14214 + 0.95;1 49309 51427 1 14331 16449 + 1.0;"
        + "1 51828 52151 1 16780 17103 + 1.0",
        "DivergedRegion 1 4853 1 4853 1500;DivergedRegion 1 21185 1 21075 2770;Duplication 1 47712 1 13914 4439;"
        + "Translocation 1 47712 2 41741 9027;DivergedRegion 1 51196 2 46746 537;Duplication 2 58307 2 4708 3256;"
        + "DivergedRegion 2 63387 2 65557 1254")]
    [TestCase("1 0 10734 1 0 10734 + 1.0;1 15704 31682 1 12425 28403 + 1.0;1 39528 45480 1 30943 36895 + 1.0;"
        + "2 37929 44431 2 48810 55312 + 0.95;2 45367 48393 2 55721 58747 + 1.0;2 48866 56751 2 58829 66714 + 0.95;"
        + "2 36265 39175 1 15284 18194 - 0.95;2 39606 40985 1 13917 15296 - 0.95;2 37929 40589 1 29088 31748 + 0.95",
        "DivergedRegion 1 10734 1 10734 4969;Duplication 2 36265 1 13917 4720;Duplication 2 37929 1 29088 2660;"
        + "DivergedRegion 2 44431 2 55312 935;DivergedRegion 2 48393 2 58747 472")]
    [TestCase("1 0 5640 1 0 5640 + 1.0;1 13587 17793 1 9927 14133 + 1.0;1 17801 36210 1 16519 34928 + 1.0;"
        + "2 12348 12740 1 38047 38439 - 1.0;2 14075 14871 1 36051 36847 - 0.95;2 15976 16914 1 34802 35740 - 1.0;"
        + "1 55666 56941 2 15674 16949 + 1.0;1 58086 58834 2 18206 18954 + 1.0;1 59511 60167 2 19844 20500 + 1.0;"
        + "1 35743 41063 2 27325 32645 - 0.95;1 41555 42755 2 25966 27166 - 1.0",
        "DivergedRegion 1 5640 1 5640 7946;DivergedRegion 1 17793 1 14133 7;Translocation 1 35743 2 25966 7012;"
        + "DivergedRegion 1 41063 2 27166 491;Translocation 1 55666 2 15674 4501;DivergedRegion 1 56941 2 16949 1144;"
        + "DivergedRegion 1 58834 2 18954 676;Translocation 2 12348 1 38047 392;Translocation 2 14075 1 34802 2839;"
        + "DivergedRegion 2 14871 1 35740 1104")]
    public void DetectRearrangements_CompetingSegments_MatchOracle(string blocks, string expected)
    {
        var events = ChromosomeAnalyzer.DetectRearrangements(ParseBlocks(blocks), double.PositiveInfinity, reportDivergedRegions: true);

        Assert.That(ShowEvents(events), Is.EqualTo(expected));
    }

    [Test]
    public void DetectRearrangements_PublishedSyriResult_IsReproduced()
    {
        // Rows of SyRI: 0-2 region 1, 5-7 region 2, 8 name, 9 parent, 10 type, 11 copy status.
        var rows = ReadResource("Syri.plotsr_col_ler_chr5.tsv").Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Where(line => line[0] != '#').Select(line => line.Split('\t')).ToList();
        var parents = new Dictionary<string, string>
        {
            ["INV"] = "Inversion", ["TRANS"] = "Translocation", ["INVTR"] = "Inverted translocation",
            ["DUP"] = "Duplication", ["INVDP"] = "Inverted duplication",
        };
        var expected = rows.Where(r => parents.ContainsKey(r[10])).Select(r => parents[r[10]]
            + r[11] switch { "copygain" => " (copy gained in species 2)", "copyloss" => " (copy lost in species 2)", _ => "" }
            + $" {r[0]}:{r[1]}-{r[2]} {r[5]}:{Math.Min(int.Parse(r[6]), int.Parse(r[7]))}-{Math.Max(int.Parse(r[6]), int.Parse(r[7]))}");

        var blocks = rows.Where(r => r[10].EndsWith("AL")).Select(r => new ChromosomeAnalyzer.SyntenyBlock(
            r[0], int.Parse(r[1]), int.Parse(r[2]), r[5], Math.Min(int.Parse(r[6]), int.Parse(r[7])),
            Math.Max(int.Parse(r[6]), int.Parse(r[7])), r[10].StartsWith("INV") ? '-' : '+', 1, double.NaN));
        var events = ChromosomeAnalyzer.DetectRearrangements(blocks, double.PositiveInfinity, reportDivergedRegions: true).ToList();
        var moved = events
            .Where(e => e.Type is "Inversion" or "Translocation" || (e.Type == "Duplication" && !e.Description!.StartsWith("Tandem")))
            .Select(e => Regex.Replace(e.Description!, @"^(.*?):? (?:of )?(\S+:\d+-\d+) (?:at |\()(\S+:\d+-\d+)\)?$", "$1 $2 $3"));

        // The excerpt lacks the segments shared with other chromosomes, so there are diverged regions that SyRI does not have.
        var diverged = events.Where(e => e.Type == "DivergedRegion").Select(e => (e.Position1 + 1, e.Position1 + e.Size));
        var copyNumber = events.Where(e => e.Type is "Duplication" or "Deletion")
            .Select(e => (e.Position1, e.Type == "Deletion" ? e.Position2 : e.Position1 + e.Size - 1));
        Assert.Multiple(() =>
        {
            Assert.That(expected.Count(), Is.EqualTo(39));
            Assert.That(moved, Is.EquivalentTo(expected));
            Assert.That(rows.Where(r => r[10] == "HDR").Select(r => (int.Parse(r[1]), (int?)int.Parse(r[2]))), Is.SubsetOf(diverged));
            Assert.That(rows.Where(r => r[10] is "CPG" or "CPL" or "TDM").Select(r => (int.Parse(r[1]), (int?)int.Parse(r[2]))),
                Is.SubsetOf(copyNumber));
        });
    }

    // Two blocks of 10 kb that moved together, 5 kb apart in both genomes; 21 kb apart is more gap than sequence.
    [TestCase(5_000, 500_000, "Translocation 2 10000 1 300000 25000")]
    [TestCase(5_000, 5_001, "Translocation 2 10000 1 300000 25000")]
    [TestCase(5_000, 5_000, "Translocation 2 10000 1 300000 10000;Translocation 2 25000 1 315000 10000")]
    [TestCase(21_000, 500_000, "Translocation 2 10000 1 300000 10000;Translocation 2 41000 1 331000 10000")]
    public void DetectRearrangements_NeighbouringMovedBlocks_AreMergedWhenNear(int distance, int maxMergeDistance, string expected)
    {
        int next = 10_000 + distance;
        var events = ChromosomeAnalyzer.DetectRearrangements(
        [
            new("1", 0, 200_000, "1", 0, 200_000, '+', 1, double.NaN),
            new("2", 10_000, 20_000, "1", 300_000, 310_000, '+', 1, double.NaN),
            new("2", 10_000 + next, 20_000 + next, "1", 300_000 + next, 310_000 + next, '+', 1, double.NaN),
        ], maxMergeDistance: maxMergeDistance);

        Assert.That(ShowEvents(events), Is.EqualTo(expected));
    }

    [TestCase('+')]
    [TestCase('-')]
    public void DetectRearrangements_ManyMovedBlocks_AreOneTranslocation(char strand)
    {
        // 100 blocks of 1 kb, 100 bp apart.
        var moved = Enumerable.Range(0, 100).Select(i => new ChromosomeAnalyzer.SyntenyBlock("2", i * 1100, i * 1100 + 1000, "1",
            300_000 + (strand == '+' ? i : 99 - i) * 1100, 301_000 + (strand == '+' ? i : 99 - i) * 1100, strand, 1, double.NaN));

        var events = ChromosomeAnalyzer.DetectRearrangements([new("1", 0, 200_000, "1", 0, 200_000, '+', 1, double.NaN), .. moved]);

        Assert.That(ShowEvents(events), Is.EqualTo("Translocation 2 0 1 300000 109900"));
    }

    [Test]
    public void DetectRearrangements_OverlappingCandidates_SetWithMostSequenceWins()
    {
        // Copies of chromosome 1. The outer two are more than 80 % inside the middle one (10000 bp), so it excludes them; together
        // they cover 8600-21400 = 12800 bp, more than 1000 bp more.
        var events = ChromosomeAnalyzer.DetectRearrangements(OverlappingCopies(0));

        Assert.That(ShowEvents(events), Is.EqualTo("Duplication 2 8600 1 10000 7100;Duplication 2 14300 1 50000 7100"));
    }

    [Test]
    public void DetectRearrangements_ManyOverlappingCandidates_ValidAndIndependentOfInputOrder()
    {
        // 20 linked groups of three: sampled instead of searched exhaustively.
        var blocks = Enumerable.Range(0, 20).SelectMany(OverlappingCopies).Distinct().ToList();

        var events = ChromosomeAnalyzer.DetectRearrangements(blocks).ToList();

        Assert.That(ChromosomeAnalyzer.DetectRearrangements(Enumerable.Reverse(blocks)), Is.EqualTo(events));
        Assert.That(events, Has.Count.GreaterThanOrEqualTo(20).And.All.Property("Type").EqualTo("Duplication"));
        foreach (var e in events)
        {
            Assert.That(events.Where(o => o != e).Max(o =>
                    Math.Min(o.Position1 + o.Size!.Value, e.Position1 + e.Size!.Value) - Math.Max(o.Position1, e.Position1)),
                Is.LessThanOrEqualTo(0.8 * e.Size!.Value), $"{e.Position1} has a region of its own");
        }
    }

    // 300 and 100 bases between the blocks in genome 1 and 2, or the other way round; 0 in the last cases.
    [TestCase(300, 100, 2.0, false, "Deletion 1 1000 . 1301 200")]
    [TestCase(300, 100, 3.0, false, "")]
    [TestCase(300, 100, 3.0, true, "DivergedRegion 1 1000 1 1000 300")]
    [TestCase(300, 100, 2.99, true, "Deletion 1 1000 . 1301 200")]
    [TestCase(100, 300, 2.0, true, "Insertion 1 1000 1 1000 200")]
    [TestCase(100, 300, double.PositiveInfinity, true, "DivergedRegion 1 1000 1 1000 100")]
    [TestCase(300, 0, double.PositiveInfinity, true, "Deletion 1 1000 . 1301 300")]
    [TestCase(0, 300, double.PositiveInfinity, true, "Insertion 1 1000 1 1000 300")]
    [TestCase(0, 0, 1.0, true, "")]
    public void DetectRearrangements_DistancesBetweenBlocks_FollowRatio(int bases1, int bases2, double ratio, bool diverged, string expected)
    {
        var events = ChromosomeAnalyzer.DetectRearrangements(
        [
            new("1", 0, 1000, "1", 0, 1000, '+', 1, double.NaN),
            new("1", 1001 + bases1, 3000 + bases1, "1", 1001 + bases2, 3000 + bases2, '+', 1, double.NaN),
        ], ratio, diverged);

        Assert.That(ShowEvents(events), Is.EqualTo(expected));
    }

    [Test]
    public void DetectRearrangements_InvalidOptions_ThrowEagerly()
    {
        Assert.Multiple(() =>
        {
            foreach (double ratio in new[] { 0.99, -1, double.NaN })
                Assert.That(() => ChromosomeAnalyzer.DetectRearrangements([], ratio), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.DetectRearrangements([], maxMergeDistance: -1), Throws.TypeOf<ArgumentOutOfRangeException>());
        });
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

    // "chr1 start1 end1 chr2 start2 end2 strand identity;..."
    private static IEnumerable<ChromosomeAnalyzer.SyntenyBlock> ParseBlocks(string blocks) =>
        blocks.Split(';').Select(line => line.Split(' ')).Select(f => new ChromosomeAnalyzer.SyntenyBlock(
            f[0], int.Parse(f[1]), int.Parse(f[2]), f[3], int.Parse(f[4]), int.Parse(f[5]), f[6][0], 5,
            double.Parse(f[7], System.Globalization.CultureInfo.InvariantCulture)));

    private static List<ChromosomeAnalyzer.SyntenyBlock> OverlappingCopies(int group)
    {
        int shift = group * 12000;
        return
        [
            new("1", 0, 1_000_000, "1", 0, 1_000_000, '+', 1, double.NaN),
            new("2", 8_600 + shift, 15_700 + shift, "1", 10_000, 17_100, '+', 1, double.NaN),
            new("2", 10_000 + shift, 20_000 + shift, "1", 90_000, 100_000, '+', 1, double.NaN),
            new("2", 14_300 + shift, 21_400 + shift, "1", 50_000, 57_100, '+', 1, double.NaN),
        ];
    }

    private static string ReadResource(string name)
    {
        using var stream = typeof(ChromosomeAnalyzer_Synteny_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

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
