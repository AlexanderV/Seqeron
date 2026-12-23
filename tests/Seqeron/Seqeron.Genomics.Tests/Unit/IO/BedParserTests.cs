namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Tests for the BED format parser.
/// </summary>
[TestFixture]
public class BedParserTests
{
    #region Test Data

    private const string SimpleBed3 = @"chr1	100	200
chr1	300	400
chr2	500	600";

    private const string SimpleBed6 = @"chr1	100	200	feature1	500	+
chr1	300	400	feature2	800	-
chr2	500	600	feature3	300	.";

    private const string SimpleBed12 = @"chr1	1000	5000	gene1	900	+	1100	4900	255,0,0	3	100,200,300	0,1000,3700";

    private const string BedWithHeaders = @"track name=test
browser position chr1:1-1000
chr1	100	200	feature1
chr1	300	400	feature2";

    #endregion

    #region Basic Parsing Tests

    [Test]
    public void Parse_BED3_ReturnsCorrectRecords()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();

        Assert.That(records, Has.Count.EqualTo(3));
        Assert.That(records[0].Chrom, Is.EqualTo("chr1"));
        Assert.That(records[0].ChromStart, Is.EqualTo(100));
        Assert.That(records[0].ChromEnd, Is.EqualTo(200));
    }

    [Test]
    public void Parse_BED6_ReturnsCorrectRecords()
    {
        var records = BedParser.Parse(SimpleBed6).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(3));

            Assert.That(records[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(records[0].ChromStart, Is.EqualTo(100));
            Assert.That(records[0].ChromEnd, Is.EqualTo(200));
            Assert.That(records[0].Name, Is.EqualTo("feature1"));
            Assert.That(records[0].Score, Is.EqualTo(500));
            Assert.That(records[0].Strand, Is.EqualTo('+'), "'+' is valid strand per UCSC FAQ");

            Assert.That(records[1].Name, Is.EqualTo("feature2"));
            Assert.That(records[1].Score, Is.EqualTo(800));
            Assert.That(records[1].Strand, Is.EqualTo('-'), "'-' is valid strand per UCSC FAQ");

            Assert.That(records[2].Chrom, Is.EqualTo("chr2"));
            Assert.That(records[2].Name, Is.EqualTo("feature3"));
            Assert.That(records[2].Score, Is.EqualTo(300));
            Assert.That(records[2].Strand, Is.EqualTo('.'), "'.' means no strand per UCSC FAQ");
        });
    }

    [Test]
    public void Parse_BED12_ReturnsCorrectRecords()
    {
        var records = BedParser.Parse(SimpleBed12).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(records[0].ChromStart, Is.EqualTo(1000));
            Assert.That(records[0].ChromEnd, Is.EqualTo(5000));
            Assert.That(records[0].Name, Is.EqualTo("gene1"));
            Assert.That(records[0].Score, Is.EqualTo(900));
            Assert.That(records[0].Strand, Is.EqualTo('+'));
            Assert.That(records[0].BlockCount, Is.EqualTo(3));
            Assert.That(records[0].BlockSizes, Is.EqualTo(new[] { 100, 200, 300 }));
            Assert.That(records[0].BlockStarts, Is.EqualTo(new[] { 0, 1000, 3700 }));
        });
    }

    [Test]
    public void Parse_EmptyContent_ReturnsEmpty()
    {
        var records = BedParser.Parse("").ToList();
        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_NullContent_ReturnsEmpty()
    {
        var records = BedParser.Parse((string)null!).ToList();
        Assert.That(records, Is.Empty);
    }

    /// <summary>
    /// Evidence: Whitespace-only input should produce no records.
    /// </summary>
    [Test]
    public void Parse_WhitespaceOnly_ReturnsEmpty()
    {
        var records = BedParser.Parse("   \t  \n  \n  ").ToList();
        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_SkipsTrackAndBrowserLines()
    {
        var records = BedParser.Parse(BedWithHeaders).ToList();
        Assert.That(records, Has.Count.EqualTo(2));
    }

    [Test]
    public void Parse_SkipsComments()
    {
        const string bed = @"# This is a comment
chr1	100	200";

        var records = BedParser.Parse(bed).ToList();
        Assert.That(records, Has.Count.EqualTo(1));
    }

    #endregion

    #region Record Property Tests

    [Test]
    public void BedRecord_Length_CalculatedCorrectly()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();

        Assert.That(records[0].Length, Is.EqualTo(100)); // 200 - 100
        Assert.That(records[2].Length, Is.EqualTo(100)); // 600 - 500
    }

    [Test]
    public void BedRecord_HasBlocks_TrueForBED12()
    {
        var records = BedParser.Parse(SimpleBed12).ToList();
        Assert.That(records[0].HasBlocks, Is.True);
    }

    [Test]
    public void BedRecord_HasBlocks_FalseForBED6()
    {
        var records = BedParser.Parse(SimpleBed6).ToList();
        Assert.That(records[0].HasBlocks, Is.False);
    }

    [Test]
    public void Parse_Score_ClampedTo1000()
    {
        const string bed = "chr1\t100\t200\tname\t1500\t+";
        var records = BedParser.Parse(bed).ToList();

        Assert.That(records[0].Score, Is.EqualTo(1000));
    }

    #endregion

    #region Filtering Tests

    [Test]
    public void FilterByChrom_ReturnsMatchingChromosome()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();
        var chr1 = BedParser.FilterByChrom(records, "chr1").ToList();

        Assert.That(chr1, Has.Count.EqualTo(2));
        Assert.That(chr1.All(r => r.Chrom == "chr1"), Is.True);
    }

    /// <summary>
    /// Chromosome names are exact identifiers: bedtools 2.31.1 `intersect -a chr1:0-10 -b CHR1:5-8` reports nothing,
    /// and the BEDv1 sort order is `LC_ALL=C sort -k1,1` (B20 F15).
    /// </summary>
    [Test]
    public void FilterByChrom_IsCaseSensitive()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();

        Assert.That(BedParser.FilterByChrom(records, "CHR1").ToList(), Is.Empty);
        Assert.That(BedParser.FilterByChrom(records, "chr1").ToList(), Has.Count.EqualTo(2));
    }

    [Test]
    public void FilterByRegion_ReturnsOverlapping()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();
        var inRegion = BedParser.FilterByRegion(records, "chr1", 150, 350).ToList();

        Assert.That(inRegion, Has.Count.EqualTo(2)); // Both chr1 records overlap
    }

    [Test]
    public void FilterByStrand_ReturnsMatchingStrand()
    {
        var records = BedParser.Parse(SimpleBed6).ToList();
        var plusStrand = BedParser.FilterByStrand(records, '+').ToList();

        Assert.That(plusStrand, Has.Count.EqualTo(1));
        Assert.That(plusStrand[0].Name, Is.EqualTo("feature1"));
    }

    /// <summary>
    /// Evidence: Invalid strand character should match no records.
    /// </summary>
    [Test]
    public void FilterByStrand_InvalidStrand_NoMatch()
    {
        var records = BedParser.Parse(SimpleBed6).ToList();
        var result = BedParser.FilterByStrand(records, 'x').ToList();

        Assert.That(result, Is.Empty);
    }

    [Test]
    public void FilterByLength_FiltersCorrectly()
    {
        const string bed = @"chr1	100	150	short
chr1	100	300	long";

        var records = BedParser.Parse(bed).ToList();
        var filtered = BedParser.FilterByLength(records, minLength: 100).ToList();

        Assert.That(filtered, Has.Count.EqualTo(1));
        Assert.That(filtered[0].Name, Is.EqualTo("long"));
    }

    [Test]
    public void FilterByScore_FiltersCorrectly()
    {
        var records = BedParser.Parse(SimpleBed6).ToList();
        var highScore = BedParser.FilterByScore(records, minScore: 400).ToList();

        Assert.That(highScore, Has.Count.EqualTo(2));
    }

    #endregion

    #region Interval Operations Tests

    [Test]
    public void ToIntervals_ConvertsCorrectly()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();
        var intervals = BedParser.ToIntervals(records).ToList();

        Assert.That(intervals, Has.Count.EqualTo(3));
        Assert.That(intervals[0].Start, Is.EqualTo(100));
        Assert.That(intervals[0].End, Is.EqualTo(200));
    }

    [Test]
    public void GenomicInterval_Overlaps_DetectsOverlap()
    {
        var i1 = new BedParser.GenomicInterval("chr1", 100, 200);
        var i2 = new BedParser.GenomicInterval("chr1", 150, 250);
        var i3 = new BedParser.GenomicInterval("chr1", 300, 400);

        Assert.That(i1.Overlaps(i2), Is.True);
        Assert.That(i1.Overlaps(i3), Is.False);
    }

    [Test]
    public void GenomicInterval_Overlaps_DifferentChroms_False()
    {
        var i1 = new BedParser.GenomicInterval("chr1", 100, 200);
        var i2 = new BedParser.GenomicInterval("chr2", 100, 200);

        Assert.That(i1.Overlaps(i2), Is.False);
    }

    [Test]
    public void GenomicInterval_Intersect_ReturnsIntersection()
    {
        var i1 = new BedParser.GenomicInterval("chr1", 100, 200);
        var i2 = new BedParser.GenomicInterval("chr1", 150, 250);

        var intersection = i1.Intersect(i2);

        Assert.That(intersection, Is.Not.Null);
        Assert.That(intersection!.Value.Start, Is.EqualTo(150));
        Assert.That(intersection.Value.End, Is.EqualTo(200));
    }

    [Test]
    public void MergeOverlapping_MergesCorrectly()
    {
        const string bed = @"chr1	100	200
chr1	150	250
chr1	400	500";

        var records = BedParser.Parse(bed).ToList();
        var merged = BedParser.MergeOverlapping(records).ToList();

        Assert.That(merged, Has.Count.EqualTo(2));
        Assert.That(merged[0].ChromStart, Is.EqualTo(100));
        Assert.That(merged[0].ChromEnd, Is.EqualTo(250)); // Merged
    }

    /// <summary>
    /// Evidence: BEDTools merge — adjacent (touching) intervals are merged.
    /// Per implementation: next.ChromStart &lt;= current.ChromEnd merges touching boundaries.
    /// </summary>
    [Test]
    public void MergeOverlapping_AdjacentIntervals_Merged()
    {
        // [100,200) and [200,300) are adjacent — should merge to [100,300)
        const string bed = @"chr1	100	200
chr1	200	300";

        var records = BedParser.Parse(bed).ToList();
        var merged = BedParser.MergeOverlapping(records).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(merged, Has.Count.EqualTo(1), "Adjacent intervals should merge");
            Assert.That(merged[0].ChromStart, Is.EqualTo(100));
            Assert.That(merged[0].ChromEnd, Is.EqualTo(300));
        });
    }

    /// <summary>
    /// Evidence: BEDTools merge — only same-chromosome intervals are merged.
    /// </summary>
    [Test]
    public void MergeOverlapping_DifferentChromosomes_NotMerged()
    {
        const string bed = @"chr1	100	200
chr2	100	200";

        var records = BedParser.Parse(bed).ToList();
        var merged = BedParser.MergeOverlapping(records).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(merged, Has.Count.EqualTo(2), "Different chromosomes should not merge");
            Assert.That(merged[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(merged[1].Chrom, Is.EqualTo("chr2"));
        });
    }

    [Test]
    public void Intersect_ReturnsIntersections()
    {
        const string bedA = @"chr1	100	300";
        const string bedB = @"chr1	200	400";

        var a = BedParser.Parse(bedA).ToList();
        var b = BedParser.Parse(bedB).ToList();

        var intersections = BedParser.Intersect(a, b).ToList();

        Assert.That(intersections, Has.Count.EqualTo(1));
        Assert.That(intersections[0].ChromStart, Is.EqualTo(200));
        Assert.That(intersections[0].ChromEnd, Is.EqualTo(300));
    }

    /// <summary>
    /// Evidence: BEDTools intersect — no overlap returns empty.
    /// </summary>
    [Test]
    public void Intersect_NoOverlap_ReturnsEmpty()
    {
        const string bedA = @"chr1	100	200";
        const string bedB = @"chr1	300	400";

        var a = BedParser.Parse(bedA).ToList();
        var b = BedParser.Parse(bedB).ToList();

        var intersections = BedParser.Intersect(a, b).ToList();

        Assert.That(intersections, Is.Empty);
    }

    [Test]
    public void Subtract_RemovesOverlapping()
    {
        const string bedA = @"chr1	100	300";
        const string bedB = @"chr1	150	200";

        var a = BedParser.Parse(bedA).ToList();
        var b = BedParser.Parse(bedB).ToList();

        var result = BedParser.Subtract(a, b).ToList();

        Assert.That(result, Has.Count.EqualTo(2));
        Assert.That(result[0].ChromEnd, Is.EqualTo(150));
        Assert.That(result[1].ChromStart, Is.EqualTo(200));
    }

    [Test]
    public void ExpandIntervals_ExpandsCorrectly()
    {
        const string bed = "chr1\t100\t200\tname\t0\t+";

        var records = BedParser.Parse(bed).ToList();
        var expanded = BedParser.ExpandIntervals(records, upstream: 50, downstream: 100).ToList();

        Assert.That(expanded[0].ChromStart, Is.EqualTo(50)); // 100 - 50
        Assert.That(expanded[0].ChromEnd, Is.EqualTo(300)); // 200 + 100
    }

    [Test]
    public void ExpandIntervals_MinusStrand_ExpandsCorrectly()
    {
        const string bed = "chr1\t100\t200\tname\t0\t-";

        var records = BedParser.Parse(bed).ToList();
        var expanded = BedParser.ExpandIntervals(records, upstream: 50, downstream: 100).ToList();

        // For minus strand, upstream is at the end
        Assert.That(expanded[0].ChromStart, Is.EqualTo(0)); // 100 - 100, clamped to 0
        Assert.That(expanded[0].ChromEnd, Is.EqualTo(250)); // 200 + 50
    }

    #endregion

    #region Block Operations Tests

    [Test]
    public void GetTotalBlockLength_CalculatesCorrectly()
    {
        var records = BedParser.Parse(SimpleBed12).ToList();
        var totalLength = BedParser.GetTotalBlockLength(records[0]);

        Assert.That(totalLength, Is.EqualTo(600)); // 100 + 200 + 300
    }

    [Test]
    public void GetIntrons_ReturnsIntronRegions()
    {
        // SimpleBed12: blocks at 0,1000,3700 sizes 100,200,300 from chromStart 1000
        // Intron 1: end of block 0 (1100) to start of block 1 (2000)
        // Intron 2: end of block 1 (2200) to start of block 2 (4700)
        var records = BedParser.Parse(SimpleBed12).ToList();
        var introns = BedParser.GetIntrons(records[0]).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(introns, Has.Count.EqualTo(2));
            Assert.That(introns[0].ChromStart, Is.EqualTo(1100), "Intron 1 start");
            Assert.That(introns[0].ChromEnd, Is.EqualTo(2000), "Intron 1 end");
            Assert.That(introns[1].ChromStart, Is.EqualTo(2200), "Intron 2 start");
            Assert.That(introns[1].ChromEnd, Is.EqualTo(4700), "Intron 2 end");
        });
    }

    #endregion

    #region Statistics Tests

    [Test]
    public void CalculateStatistics_ReturnsCorrectStats()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();
        var stats = BedParser.CalculateStatistics(records);

        Assert.That(stats.RecordCount, Is.EqualTo(3));
        Assert.That(stats.TotalBases, Is.EqualTo(300)); // 3 x 100
        Assert.That(stats.MinLength, Is.EqualTo(100));
        Assert.That(stats.MaxLength, Is.EqualTo(100));
    }

    [Test]
    public void CalculateStatistics_ChromosomeCounts_Correct()
    {
        var records = BedParser.Parse(SimpleBed3).ToList();
        var stats = BedParser.CalculateStatistics(records);

        Assert.That(stats.ChromosomeCounts["chr1"], Is.EqualTo(2));
        Assert.That(stats.ChromosomeCounts["chr2"], Is.EqualTo(1));
    }

    [Test]
    public void CalculateStatistics_Empty_ReturnsZeros()
    {
        var stats = BedParser.CalculateStatistics(Array.Empty<BedParser.BedRecord>());

        Assert.That(stats.RecordCount, Is.EqualTo(0));
        Assert.That(stats.TotalBases, Is.EqualTo(0));
    }

    #endregion

    #region Writing Tests

    [Test]
    public void WriteToStream_BED6_ValidOutput()
    {
        var records = BedParser.Parse(SimpleBed6).ToList();
        using var writer = new StringWriter();

        BedParser.WriteToStream(writer, records, BedParser.BedFormat.BED6);
        var lines = writer.ToString().Split(new[] { '\r', '\n' }, StringSplitOptions.RemoveEmptyEntries);

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Length.EqualTo(3));
            Assert.That(lines[0], Is.EqualTo("chr1\t100\t200\tfeature1\t500\t+"));
            Assert.That(lines[1], Is.EqualTo("chr1\t300\t400\tfeature2\t800\t-"));
            Assert.That(lines[2], Is.EqualTo("chr2\t500\t600\tfeature3\t300\t."));
        });
    }

    [Test]
    public void WriteAndRead_Roundtrip_PreservesData()
    {
        var original = BedParser.Parse(SimpleBed6).ToList();
        using var writer = new StringWriter();

        BedParser.WriteToStream(writer, original, BedParser.BedFormat.BED6);
        var output = writer.ToString();

        var parsed = BedParser.Parse(output).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(parsed.Count, Is.EqualTo(original.Count));
            for (int i = 0; i < original.Count; i++)
            {
                Assert.That(parsed[i].Chrom, Is.EqualTo(original[i].Chrom), $"Record {i} Chrom");
                Assert.That(parsed[i].ChromStart, Is.EqualTo(original[i].ChromStart), $"Record {i} ChromStart");
                Assert.That(parsed[i].ChromEnd, Is.EqualTo(original[i].ChromEnd), $"Record {i} ChromEnd");
                Assert.That(parsed[i].Name, Is.EqualTo(original[i].Name), $"Record {i} Name");
                Assert.That(parsed[i].Score, Is.EqualTo(original[i].Score), $"Record {i} Score");
                Assert.That(parsed[i].Strand, Is.EqualTo(original[i].Strand), $"Record {i} Strand");
            }
        });
    }

    #endregion

    #region Utility Tests

    [Test]
    public void Sort_SortsByPosition()
    {
        const string bed = @"chr2	100	200
chr1	300	400
chr1	100	200";

        var records = BedParser.Parse(bed).ToList();
        var sorted = BedParser.Sort(records).ToList();

        Assert.That(sorted[0].Chrom, Is.EqualTo("chr1"));
        Assert.That(sorted[0].ChromStart, Is.EqualTo(100));
        Assert.That(sorted[1].Chrom, Is.EqualTo("chr1"));
        Assert.That(sorted[1].ChromStart, Is.EqualTo(300));
        Assert.That(sorted[2].Chrom, Is.EqualTo("chr2"));
    }

    [Test]
    public void CalculateCoverage_ReturnsDepthPerPosition()
    {
        const string bed = @"chr1	100	200
chr1	150	250";

        var records = BedParser.Parse(bed).ToList();
        var coverage = BedParser.CalculateCoverage(records, "chr1", 100, 250).ToList();

        // [100,150): depth 1, [150,200): depth 2, [200,250): depth 1
        Assert.Multiple(() =>
        {
            Assert.That(coverage, Has.Count.EqualTo(3));
            Assert.That(coverage[0], Is.EqualTo((100, 1)), "Single-coverage region");
            Assert.That(coverage[1], Is.EqualTo((150, 2)), "Overlap region depth 2");
            Assert.That(coverage[2], Is.EqualTo((200, 1)), "Single-coverage region after overlap");
        });
    }

    [Test]
    public void ExtractSequence_ReturnsCorrectSequence()
    {
        var record = new BedParser.BedRecord("chr1", 4, 8);
        var reference = "ACGTACGTACGT";

        var sequence = BedParser.ExtractSequence(record, reference);

        Assert.That(sequence, Is.EqualTo("ACGT"));
    }

    [Test]
    public void ExtractSequence_MinusStrand_ReturnsReverseComplement()
    {
        // Use non-palindromic sequence: RC(AACG) = CGTT
        // Reverse: GCAA → Complement: CGTT
        var record = new BedParser.BedRecord("chr1", 0, 4, null, null, '-');
        var reference = "AACG";

        var sequence = BedParser.ExtractSequence(record, reference);

        Assert.That(sequence, Is.EqualTo("CGTT"));
    }

    #endregion

    #region Edge Cases

    [Test]
    public void Parse_SpaceSeparated_ParsesCorrectly()
    {
        const string bed = "chr1 100 200";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(records[0].ChromStart, Is.EqualTo(100));
            Assert.That(records[0].ChromEnd, Is.EqualTo(200));
        });
    }

    [Test]
    public void Parse_InvalidCoordinates_Skips()
    {
        const string bed = @"chr1	abc	200
chr1	100	200";

        var records = BedParser.Parse(bed).ToList();
        Assert.That(records, Has.Count.EqualTo(1));
    }

    [Test]
    public void Parse_TooFewColumns_Skips()
    {
        const string bed = @"chr1	100
chr1	100	200";

        var records = BedParser.Parse(bed).ToList();
        Assert.That(records, Has.Count.EqualTo(1));
    }

    /// <summary>
    /// Evidence: UCSC FAQ - chromStart and chromEnd define valid intervals.
    /// chromStart > chromEnd is not valid BED data.
    /// </summary>
    [Test]
    public void Parse_ChromStartGreaterThanChromEnd_SkipsLine()
    {
        const string bed = "chr1\t200\t100\tinvalid\nchr1\t100\t200\tvalid";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1), "Invalid line should be skipped");
            Assert.That(records[0].Name, Is.EqualTo("valid"));
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ + Wikipedia - "number of fields per line must be consistent
    /// throughout any single set of data in an annotation track".
    /// Wikipedia: "Each row of a file must have the same number of columns."
    /// </summary>
    [Test]
    public void Parse_MixedColumnCounts_OnlyConsistentColumnsAccepted()
    {
        // First data line is BED6 (6 columns), so BED3 lines are skipped
        const string bed = "chr1\t100\t200\tname1\t500\t+\nchr2\t300\t400\nchr3\t500\t600\tname3\t700\t-";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(2), "Only BED6 lines should be accepted");
            Assert.That(records[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(records[1].Chrom, Is.EqualTo("chr3"));
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "A score between 0 and 1000".
    /// Negative scores should be clamped to 0.
    /// </summary>
    [Test]
    public void Parse_Score_NegativeValue_ClampedToZero()
    {
        const string bed = "chr1\t100\t200\tname\t-50\t+";
        var records = BedParser.Parse(bed).ToList();

        Assert.That(records[0].Score, Is.EqualTo(0), "Negative score clamped to 0 per UCSC spec");
    }

    #endregion

    #region File I/O Tests

    [Test]
    public void ParseFile_NonexistentFile_Throws()
    {
        // B20 F75: a missing file is an error (Biopython / pysam raise), not an empty result.
        Assert.Throws<FileNotFoundException>(() => BedParser.ParseFile("nonexistent.bed").ToList());
    }

    [Test]
    public void ParseFile_ValidFile_ParsesRecords()
    {
        var tempFile = Path.GetTempFileName();
        try
        {
            File.WriteAllText(tempFile, SimpleBed6);
            var records = BedParser.ParseFile(tempFile).ToList();

            Assert.That(records, Has.Count.EqualTo(3));
        }
        finally
        {
            File.Delete(tempFile);
        }
    }

    #endregion

    #region Coordinate System Tests (Evidence: UCSC FAQ, Wikipedia)

    /// <summary>
    /// Evidence: UCSC FAQ - "The first base in a chromosome is numbered 0"
    /// </summary>
    [Test]
    public void Coordinate_ZeroBased_FirstBaseIsZero()
    {
        // BED coordinates are 0-based: first base is position 0
        const string bed = "chr1\t0\t1\tfirst_base";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].ChromStart, Is.EqualTo(0), "First position should be 0");
            Assert.That(records[0].ChromEnd, Is.EqualTo(1), "End position for single base at 0 should be 1");
            Assert.That(records[0].Length, Is.EqualTo(1), "Single base should have length 1");
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "chromEnd base is not included in the display"
    /// Wikipedia - "chromEnd is non-inclusive"
    /// </summary>
    [Test]
    public void Coordinate_EndIsNonInclusive_LengthCorrect()
    {
        // The first 100 bases: chr1:1-100 in browser = chromStart=0, chromEnd=100
        const string bed = "chr1\t0\t100\tfirst_100_bases";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records[0].ChromStart, Is.EqualTo(0));
            Assert.That(records[0].ChromEnd, Is.EqualTo(100));
            Assert.That(records[0].Length, Is.EqualTo(100), "Length = chromEnd - chromStart");
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "chromStart=0, chromEnd=0 to represent an insertion before the first nucleotide"
    /// </summary>
    [Test]
    public void Coordinate_ZeroLength_ValidForInsertions()
    {
        // Zero-length features represent insertion points
        const string bed = "chr1\t5\t5\tinsertion_point";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].ChromStart, Is.EqualTo(5));
            Assert.That(records[0].ChromEnd, Is.EqualTo(5));
            Assert.That(records[0].Length, Is.EqualTo(0), "Insertion point has zero length");
        });
    }

    /// <summary>
    /// Evidence: Wikipedia - "chr1:1-100 in browser = chromStart=0, chromEnd=100"
    /// </summary>
    [Test]
    public void Coordinate_BrowserToZeroBased_ConversionCorrect()
    {
        // Browser position chr7:127471196-127495720 corresponds to
        // chromStart=127471195 (0-based), chromEnd=127495720
        const string bed = "chr7\t127471195\t127495720\tfeature";
        var records = BedParser.Parse(bed).ToList();

        // Length should be exactly the browser range
        Assert.That(records[0].Length, Is.EqualTo(127495720 - 127471195));
    }

    #endregion

    #region BED12 Block Validation Tests (Evidence: UCSC FAQ)

    /// <summary>
    /// Evidence: UCSC FAQ - "the first blockStart value must be 0"
    /// </summary>
    [Test]
    public void Parse_BED12_FirstBlockStartIsZero()
    {
        // Valid BED12 with first blockStart = 0
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200,300\t0,1000,3700";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].BlockStarts, Is.Not.Null);
            Assert.That(records[0].BlockStarts![0], Is.EqualTo(0), "First blockStart must be 0");
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "number of items in this list should correspond to blockCount"
    /// </summary>
    [Test]
    public void Parse_BED12_BlockCountMatchesArrayLengths()
    {
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200,300\t0,1000,3700";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records[0].BlockCount, Is.EqualTo(3));
            Assert.That(records[0].BlockSizes, Has.Length.EqualTo(3), "BlockSizes length must match BlockCount");
            Assert.That(records[0].BlockStarts, Has.Length.EqualTo(3), "BlockStarts length must match BlockCount");
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "final blockStart position plus the final blockSize value must equal chromEnd"
    /// (relative to chromStart, so equals chromEnd - chromStart = Length)
    /// </summary>
    [Test]
    public void Parse_BED12_FinalBlockReachesEnd()
    {
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200,300\t0,1000,3700";
        var records = BedParser.Parse(bed).ToList();
        var record = records[0];

        // Feature length
        long featureLength = record.ChromEnd - record.ChromStart; // 4000

        // Last block: starts at 3700 (relative), size 300
        long lastBlockStart = record.BlockStarts![record.BlockCount!.Value - 1];
        long lastBlockSize = record.BlockSizes![record.BlockCount!.Value - 1];

        Assert.That(lastBlockStart + lastBlockSize, Is.EqualTo(featureLength),
            "Final blockStart + final blockSize must equal feature length");
    }

    /// <summary>
    /// Verify exon coordinates are calculated correctly from blocks.
    /// Evidence: UCSC FAQ - "blockStart positions should be calculated relative to chromStart"
    /// </summary>
    [Test]
    public void Parse_BED12_ExonAbsoluteCoordinatesCorrect()
    {
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200,300\t0,1000,3700";
        var records = BedParser.Parse(bed).ToList();
        var record = records[0];

        // Exon 1: chromStart + blockStarts[0] = 1000 + 0 = 1000
        //         end = 1000 + 0 + 100 = 1100
        // Exon 2: 1000 + 1000 = 2000, end = 2000 + 200 = 2200
        // Exon 3: 1000 + 3700 = 4700, end = 4700 + 300 = 5000

        var exons = BedParser.ExpandBlocks(record).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(exons, Has.Count.EqualTo(3));
            Assert.That(exons[0].ChromStart, Is.EqualTo(1000));
            Assert.That(exons[0].ChromEnd, Is.EqualTo(1100));
            Assert.That(exons[1].ChromStart, Is.EqualTo(2000));
            Assert.That(exons[1].ChromEnd, Is.EqualTo(2200));
            Assert.That(exons[2].ChromStart, Is.EqualTo(4700));
            Assert.That(exons[2].ChromEnd, Is.EqualTo(5000));
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "the first blockStart value must be 0"
    /// Invalid BED12 lines where first blockStart != 0 must be rejected.
    /// </summary>
    [Test]
    public void Parse_BED12_InvalidFirstBlockStart_SkipsLine()
    {
        // First blockStart is 100 instead of 0 — invalid per UCSC spec
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200,300\t100,1000,3700";
        var records = BedParser.Parse(bed).ToList();

        Assert.That(records, Is.Empty, "Line with first blockStart != 0 should be rejected");
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "number of items in this list should correspond to blockCount"
    /// Invalid BED12 lines where blockCount mismatches array lengths must be rejected.
    /// </summary>
    [Test]
    public void Parse_BED12_BlockCountMismatch_SkipsLine()
    {
        // blockCount=3 but only 2 items in blockSizes/blockStarts
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200\t0,1000";
        var records = BedParser.Parse(bed).ToList();

        Assert.That(records, Is.Empty, "Line with mismatched blockCount should be rejected");
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "final blockStart position plus the final blockSize value must equal chromEnd"
    /// (relative to chromStart). Lines where final block doesn't reach chromEnd must be rejected.
    /// </summary>
    [Test]
    public void Parse_BED12_FinalBlockDoesNotReachEnd_SkipsLine()
    {
        // Final block: starts at 3700, size 200 → 3900 != 4000 (chromEnd - chromStart)
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t100,200,200\t0,1000,3700";
        var records = BedParser.Parse(bed).ToList();

        Assert.That(records, Is.Empty, "Line where final block doesn't reach chromEnd should be rejected");
    }

    /// <summary>
    /// Evidence: UCSC FAQ - "Blocks may not overlap"
    /// Lines with overlapping blocks must be rejected.
    /// </summary>
    [Test]
    public void Parse_BED12_OverlappingBlocks_SkipsLine()
    {
        // Block 1: start=0, size=500 → ends at 500
        // Block 2: start=400, size=100 → starts at 400 < 500 — overlap!
        // Block 3: start=3700, size=300 → ends at 4000 = featureLength
        const string bed = "chr1\t1000\t5000\tgene1\t900\t+\t1100\t4900\t0\t3\t500,100,300\t0,400,3700";
        var records = BedParser.Parse(bed).ToList();

        Assert.That(records, Is.Empty, "Line with overlapping blocks should be rejected");
    }

    /// <summary>
    /// Evidence: UCSC FAQ example data - validates that valid UCSC BED12 lines are accepted.
    /// Data: "chr22 1000 5000 cloneA 960 + 1000 5000 0 2 567,488, 0,3512"
    /// </summary>
    [Test]
    public void Parse_UcscExampleBed12_CloneA_ValidAndAccepted()
    {
        // Exact data from UCSC FAQ BED12 example
        const string bed = "chr22\t1000\t5000\tcloneA\t960\t+\t1000\t5000\t0\t2\t567,488\t0,3512";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].Chrom, Is.EqualTo("chr22"));
            Assert.That(records[0].ChromStart, Is.EqualTo(1000));
            Assert.That(records[0].ChromEnd, Is.EqualTo(5000));
            Assert.That(records[0].Name, Is.EqualTo("cloneA"));
            Assert.That(records[0].Score, Is.EqualTo(960));
            Assert.That(records[0].Strand, Is.EqualTo('+'));
            Assert.That(records[0].BlockCount, Is.EqualTo(2));
            Assert.That(records[0].BlockSizes, Is.EqualTo(new[] { 567, 488 }));
            Assert.That(records[0].BlockStarts, Is.EqualTo(new[] { 0, 3512 }));
            // Verify block constraints: 3512 + 488 = 4000 = 5000 - 1000
            Assert.That(records[0].BlockStarts![1] + records[0].BlockSizes![1],
                Is.EqualTo(records[0].Length), "Final block must reach feature end");
        });
    }

    /// <summary>
    /// Evidence: UCSC FAQ example data - second example line.
    /// Data: "chr22 2000 6000 cloneB 900 - 2000 6000 0 2 433,399, 0,3601"
    /// </summary>
    [Test]
    public void Parse_UcscExampleBed12_CloneB_ValidAndAccepted()
    {
        const string bed = "chr22\t2000\t6000\tcloneB\t900\t-\t2000\t6000\t0\t2\t433,399\t0,3601";
        var records = BedParser.Parse(bed).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            Assert.That(records[0].Name, Is.EqualTo("cloneB"));
            Assert.That(records[0].Strand, Is.EqualTo('-'));
            Assert.That(records[0].BlockCount, Is.EqualTo(2));
            // Verify: 3601 + 399 = 4000 = 6000 - 2000
            Assert.That(records[0].BlockStarts![1] + records[0].BlockSizes![1],
                Is.EqualTo(records[0].Length));
        });
    }

    #endregion

    #region GenomicInterval Tests

    [Test]
    public void GenomicInterval_Length_CalculatedCorrectly()
    {
        var interval = new BedParser.GenomicInterval("chr1", 100, 200);
        Assert.That(interval.Length, Is.EqualTo(100));
    }

    [Test]
    public void GenomicInterval_Union_ReturnsUnion()
    {
        var i1 = new BedParser.GenomicInterval("chr1", 100, 200);
        var i2 = new BedParser.GenomicInterval("chr1", 150, 300);

        var union = i1.Union(i2);

        Assert.Multiple(() =>
        {
            Assert.That(union.Start, Is.EqualTo(100));
            Assert.That(union.End, Is.EqualTo(300));
        });
    }

    [Test]
    public void GenomicInterval_Intersect_NonOverlapping_ReturnsNull()
    {
        var i1 = new BedParser.GenomicInterval("chr1", 100, 200);
        var i2 = new BedParser.GenomicInterval("chr1", 300, 400);

        var intersection = i1.Intersect(i2);

        Assert.That(intersection, Is.Null);
    }

    #endregion

    #region Expand Intervals Tests

    [Test]
    public void ExpandIntervals_ZeroExpansion_Unchanged()
    {
        const string bed = "chr1\t100\t200\tname\t0\t+";
        var records = BedParser.Parse(bed).ToList();

        var expanded = BedParser.ExpandIntervals(records, upstream: 0, downstream: 0).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(expanded[0].ChromStart, Is.EqualTo(100));
            Assert.That(expanded[0].ChromEnd, Is.EqualTo(200));
        });
    }

    [Test]
    public void ExpandIntervals_UpstreamExpansion_ClampsToZero()
    {
        const string bed = "chr1\t50\t100\tname\t0\t+";
        var records = BedParser.Parse(bed).ToList();

        // Expand upstream by 100 from position 50 would go to -50, should clamp to 0
        var expanded = BedParser.ExpandIntervals(records, upstream: 100, downstream: 0).ToList();

        Assert.That(expanded[0].ChromStart, Is.EqualTo(0), "ChromStart should clamp to 0");
    }

    #endregion

    #region Reference Data Validation Tests - UCSC Genome Browser

    /// <summary>
    /// UCSC BED12 gene structure format validation.
    /// Source: UCSC Genome Browser Table Browser output format
    /// 
    /// Example based on RefSeq gene NM_001005484 (OR4F5) from UCSC:
    /// - 3 exons with specific block sizes and starts
    /// - thickStart/thickEnd define coding region
    /// </summary>
    [Test]
    public void Parse_UcscBed12_GeneStructure_ParsedCorrectly()
    {
        // Simplified representation of a 3-exon gene structure (based on UCSC format)
        // Gene from position 1000-5000 with CDS from 1100-4900, 3 exons
        const string ucscBed12 = "chr1\t1000\t5000\tTestGene\t900\t+\t1100\t4900\t0,0,255\t3\t100,200,300\t0,1500,3700";

        var records = BedParser.Parse(ucscBed12).ToList();
        var gene = records[0];

        Assert.Multiple(() =>
        {
            // Basic coordinates
            Assert.That(gene.ChromStart, Is.EqualTo(1000), "Gene start");
            Assert.That(gene.ChromEnd, Is.EqualTo(5000), "Gene end");
            Assert.That(gene.Length, Is.EqualTo(4000), "Gene span");

            // Thick region (CDS)
            Assert.That(gene.ThickStart, Is.EqualTo(1100), "CDS start");
            Assert.That(gene.ThickEnd, Is.EqualTo(4900), "CDS end");

            // Block structure
            Assert.That(gene.BlockCount, Is.EqualTo(3), "Number of exons");
            Assert.That(gene.BlockSizes, Is.EqualTo(new[] { 100, 200, 300 }), "Exon sizes");
            Assert.That(gene.BlockStarts, Is.EqualTo(new[] { 0, 1500, 3700 }), "Exon starts (relative)");

            // Verify exon positions are relative to chromStart (UCSC specification)
            // Exon 1: 1000 + 0 = 1000 to 1000 + 100 = 1100
            // Exon 2: 1000 + 1500 = 2500 to 2500 + 200 = 2700
            // Exon 3: 1000 + 3700 = 4700 to 4700 + 300 = 5000
        });
    }

    /// <summary>
    /// Validates ENCODE ChIP-seq peak format (narrowPeak).
    /// Source: ENCODE Project - narrowPeak format specification
    /// https://genome.ucsc.edu/FAQ/FAQformat.html#format12
    /// 
    /// narrowPeak is BED6+4 format used for ChIP-seq peaks.
    /// </summary>
    [Test]
    public void Parse_EncodeNarrowPeakStyle_BasicBed6Parsed()
    {
        // narrowPeak example: ENCODE CTCF binding site
        // Based on ENCODE specification (BED6 portion)
        const string encodePeak = @"chr1	9356548	9356648	CTCF_peak1	500	.
chr1	9358722	9358822	CTCF_peak2	750	.
chr7	55086714	55086814	CTCF_peak3	900	+";

        var peaks = BedParser.Parse(encodePeak).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(peaks, Has.Count.EqualTo(3), "Should parse 3 peaks");

            // First peak
            Assert.That(peaks[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(peaks[0].ChromStart, Is.EqualTo(9356548));
            Assert.That(peaks[0].ChromEnd, Is.EqualTo(9356648));
            Assert.That(peaks[0].Length, Is.EqualTo(100), "Typical ChIP-seq peak width");
            Assert.That(peaks[0].Score, Is.EqualTo(500));

            // Score ordering reflects signal intensity
            Assert.That(peaks[2].Score, Is.GreaterThan(peaks[0].Score!),
                "Higher score indicates stronger signal");
        });
    }

    /// <summary>
    /// Validates proper handling of the UCSC hg38 coordinate system.
    /// Source: UCSC hg38 assembly - chromosome 1 is 248,956,422 bp
    /// </summary>
    [Test]
    public void Parse_Hg38Coordinates_LargeCoordinatesHandled()
    {
        // Real coordinates from hg38 telomere regions
        // Source: UCSC Genome Browser hg38 assembly
        const string hg38Telomeres = @"chr1	0	10000	chr1_5prime_telomere	0	+
chr1	248946422	248956422	chr1_3prime_telomere	0	-";

        var records = BedParser.Parse(hg38Telomeres).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records[0].ChromStart, Is.EqualTo(0), "5' telomere starts at 0");
            Assert.That(records[0].ChromEnd, Is.EqualTo(10000));

            Assert.That(records[1].ChromStart, Is.EqualTo(248946422),
                "3' telomere near chr1 end (hg38 chr1 = 248,956,422 bp)");
            Assert.That(records[1].ChromEnd, Is.EqualTo(248956422));
            Assert.That(records[1].Length, Is.EqualTo(10000), "Telomere length");
        });
    }

    #endregion

    #region Mutation-Killing Tests — Subtract Non-Overlap Check

    /// <summary>
    /// Kills survived ||→&amp;&amp; mutation on BedParser.Subtract line 387:
    /// <c>if (b.ChromEnd &lt;= start || b.ChromStart &gt;= end)</c>
    /// After B1 splits A into fragments, B2 overlaps only one fragment.
    /// The other fragment should be preserved via the || non-overlap check.
    /// With &amp;&amp;: b.ChromEnd &lt;= start &amp;&amp; b.ChromStart &gt;= end is always false
    /// (would require b to end before AND start after the fragment simultaneously),
    /// so ALL fragments enter the else branch, causing incorrect subtraction.
    /// </summary>
    [Test]
    public void Subtract_FragmentNotOverlappingWithSecondB_PreservedCorrectly()
    {
        // A = [100, 400]
        // B1 = [150, 200] → splits A into [100, 150] + [200, 400]
        // B2 = [350, 500] → overlaps fragment [200, 400] but NOT [100, 150]
        // Fragment [100, 150]: b2.ChromStart(350) >= end(150) → true → || true → keep
        // With &&: false → incorrectly enters subtraction → corrupts fragment
        const string bedA = "chr1\t100\t400";
        const string bedB = "chr1\t150\t200\nchr1\t350\t500";

        var a = BedParser.Parse(bedA);
        var b = BedParser.Parse(bedB);
        var result = BedParser.Subtract(a, b).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result, Has.Count.EqualTo(2), "Should have two remaining fragments");
            Assert.That(result[0].ChromStart, Is.EqualTo(100), "Left fragment start preserved");
            Assert.That(result[0].ChromEnd, Is.EqualTo(150),
                "Left fragment end must be 150 (kills ||→&& — with && it would be corrupted to 350)");
            Assert.That(result[1].ChromStart, Is.EqualTo(200), "Right fragment start");
            Assert.That(result[1].ChromEnd, Is.EqualTo(350), "Right fragment trimmed at B2 start");
        });
    }

    /// <summary>
    /// Symmetric test: fragment to the RIGHT of B2 should be preserved.
    /// After B1 splits A, B2 overlaps only the second fragment.
    /// First fragment survives via b.ChromEnd &lt;= start (first clause of ||).
    /// </summary>
    [Test]
    public void Subtract_LaterFragmentNotOverlappingWithEarlierB_PreservedCorrectly()
    {
        // A = [100, 500]
        // B1 = [120, 180] → splits A into [100, 120] + [180, 500]
        // B2 = [200, 300] → does NOT overlap [100, 120], overlaps [180, 500]
        // Fragment [100, 120]: b2.ChromEnd(300) <= start(100)? No.
        //   b2.ChromStart(200) >= end(120)? Yes → || true → keep fragment
        // With &&: false → enters else → corrupts fragment from [100,120] to [100,200]
        const string bedA = "chr1\t100\t500";
        const string bedB = "chr1\t120\t180\nchr1\t200\t300";

        var a = BedParser.Parse(bedA);
        var b = BedParser.Parse(bedB);
        var result = BedParser.Subtract(a, b).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result, Has.Count.EqualTo(3), "Should have three remaining fragments");
            Assert.That(result[0].ChromStart, Is.EqualTo(100), "First fragment start preserved");
            Assert.That(result[0].ChromEnd, Is.EqualTo(120),
                "First fragment end must be 120 (kills ||→&& — with && it would be corrupted to 200)");
            Assert.That(result[1].ChromStart, Is.EqualTo(180), "Second fragment start");
            Assert.That(result[1].ChromEnd, Is.EqualTo(200), "Second fragment trimmed at B2 start");
            Assert.That(result[2].ChromStart, Is.EqualTo(300), "Third fragment start");
            Assert.That(result[2].ChromEnd, Is.EqualTo(500), "Third fragment end");
        });
    }

    #endregion

    #region Writer: no byte-order mark

    [Test]
    public void WriteToFile_NoByteOrderMark_FirstByteIsChromName()
    {
        // Oracle: pysam 0.24.1 (htslib tabix BED reader) fails to decode the contig of a BOM-prefixed first line (0xEF).
        string path = Path.Combine(Path.GetTempPath(), $"bed-nobom-{Guid.NewGuid():N}.bed");
        try
        {
            BedParser.WriteToFile(path, BedParser.Parse(SimpleBed3), BedParser.BedFormat.BED3);
            var bytes = File.ReadAllBytes(path);
            Assert.That(bytes.Take(3), Is.Not.EqualTo(new byte[] { 0xEF, 0xBB, 0xBF }));
            Assert.That(System.Text.Encoding.ASCII.GetString(bytes, 0, 4), Is.EqualTo("chr1"));
        }
        finally { File.Delete(path); }
    }

    #endregion
}
