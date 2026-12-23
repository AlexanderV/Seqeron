using System.IO;
using FluentAssertions;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.BedParser;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// PARSE-BED-001 (B20 F12-F20): BED behaviour locked to the GA4GH BEDv1 specification (hts-specs BEDv1.tex),
/// the UCSC BED FAQ, UCSC kent <c>loadAndValidateBed</c> (run as <c>bedToBigBed</c> -type=bedN, binary from
/// hgdownload.soe.ucsc.edu) and bedtools 2.31.1. Every expected value below is the output of one of those tools
/// on the same input (commands in docs/Evidence/PARSE-BED-001-Evidence.md, "B20 oracle runs").
/// </summary>
[TestFixture]
[Category("IO")]
public class BedParserSpecConformanceTests
{
    private static (string Chrom, long Start, long End)[] Coords(IEnumerable<BedRecord> records) =>
        records.Select(r => (r.Chrom, r.ChromStart, r.ChromEnd)).ToArray();

    // ── F12: coordinates are unsigned integers ────────────────────────────────────────────

    [TestCase("chr1\t-5\t10")]   // bedToBigBed: "Unsigned integer may not begin with minus sign (-) in field 2"
    [TestCase("chr1\t+5\t10")]   // bedToBigBed: "Expecting number field 2 ... got +5"
    [TestCase("chr1\t5\t-10")]
    public void Parse_SignedCoordinate_IsRejected(string line)
    {
        Parse(line).Should().BeEmpty();
    }

    // ── F13: explicit BedFormat = number of BED fields (BEDn+m) ───────────────────────────

    private const string NarrowPeak = "chr1\t9356\t9456\t.\t0\t.\t182\t5.0945\t-1\t50";

    [Test]
    public void Parse_Bed6Format_ReadsNarrowPeakAsBed6Plus4()
    {
        // bedToBigBed -type=bed6+4 accepts this line; -type=bed10 / bed8 reject it (field 8 "5.0945").
        var rec = Parse(NarrowPeak, BedFormat.BED6).Single();

        rec.Should().Be(new BedRecord("chr1", 9356, 9456, ".", 0, '.'));
        rec.ThickStart.Should().BeNull();
        rec.ItemRgb.Should().BeNull();
    }

    [Test]
    public void Parse_AutoFormat_RejectsNarrowPeakColumnsAsBedFields()
    {
        // Auto reads 10 fields as BED9 + custom; thickStart 182 lies outside [9356, 9456] (bedToBigBed: thickStart out of range).
        Parse(NarrowPeak).Should().BeEmpty();
    }

    [Test]
    public void Parse_Bed3Format_IgnoresFieldsAfterTheThird()
    {
        // bedToBigBed -type=bed3+3 accepts "chr1 10 20 x 5000 q": fields 4-6 are custom, not name/score/strand.
        var rec = Parse("chr1\t10\t20\tx\t5000\tq", BedFormat.BED3).Single();
        rec.Should().Be(new BedRecord("chr1", 10, 20));
    }

    [Test]
    public void Parse_LineWithFewerFieldsThanFormat_IsSkipped()
    {
        // bedToBigBed -type=bed6: "Expecting 6 words ... got 3".
        Parse("chr1\t0\t10", BedFormat.BED6).Should().BeEmpty();
    }

    // ── F14: field validation (BEDv1 table 1, kent loadAndValidateBed) ────────────────────

    [TestCase("chr1\t0\t10\tn\t5\tx", Description = "strand x: Expecting + or - or . in strand")]
    [TestCase("chr1\t0\t10\tn\t5\t++", Description = "strand ++")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t150\t120", Description = "thickStart after thickEnd")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t50\t150", Description = "thickStart out of range")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t250", Description = "thickEnd out of range")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t256,0,0", Description = "itemRgb component > 255")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t255,0", Description = "itemRgb with two values")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\tred", Description = "itemRgb not a number")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t-5,90\t0,10", Description = "negative block size")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t10,,90\t0,10", Description = "empty list element")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t10,abc\t0,10", Description = "non-numeric block size")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t0\t0\t0", Description = "blockCount 0")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\tx\t10,90\t0,10", Description = "blockCount not a number")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t10,0\t0,100", Description = "block start at chromEnd")]
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t1\t100\t+0", Description = "signed block start")]
    public void Parse_LineRejectedByUcscValidator_IsSkipped(string line)
    {
        Parse(line).Should().BeEmpty();
    }

    [TestCase("chr1\t100\t200\tn\t0\t+\t0\t0")]                                   // thick 0/0 = no CDS (kent)
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0")]                            // itemRgb 0 (BEDv1)
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t255,0,0,")]                     // trailing comma
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t16711680\t1\t100\t0")]          // packed colour (kent)
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t1,2,3,4\t1\t100\t0")]           // r,g,b,a (kent)
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t10,90,\t0,10,")]          // trailing list commas
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t50,50\t0,50")]            // book-ended blocks
    [TestCase("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t3\t10,0,90\t0,10,10")]       // zero-size block
    public void Parse_LineAcceptedByUcscValidator_IsParsed(string line)
    {
        Parse(line).Should().ContainSingle();
    }

    [Test]
    public void Parse_Bed12TrailingCommas_BlockArraysExact()
    {
        var rec = Parse("chr1\t100\t200\tn\t0\t+\t100\t200\t0\t2\t10,90,\t0,10,").Single();
        rec.BlockCount.Should().Be(2);
        rec.BlockSizes.Should().Equal(10, 90);
        rec.BlockStarts.Should().Equal(0, 10);
    }

    // ── F15: chromosome names are exact; sort = LC_ALL=C sort -k1,1 -k2,2n -k3,3n ────────

    [Test]
    public void Sort_UsesCLocaleOrdinalOrder()
    {
        var records = Parse("chra\t5\t6\nchr_\t1\t2\nchrA\t3\t4\nchr10\t1\t2\nchr2\t1\t2\nchr1\t7\t9\nchr1\t7\t8");

        // LC_ALL=C sort -k1,1 -k2,2n -k3,3n (bedtools sort gives the same chromosome order).
        Coords(Sort(records)).Should().Equal(
            ("chr1", 7, 8), ("chr1", 7, 9), ("chr10", 1, 2), ("chr2", 1, 2),
            ("chrA", 3, 4), ("chr_", 1, 2), ("chra", 5, 6));
    }

    [Test]
    public void MergeOverlapping_ChromosomeNamesDifferingInCase_AreDifferentChromosomes()
    {
        var records = Parse("chr1\t0\t10\nChr1\t5\t20\nchr1\t15\t30");

        // bedtools sort | bedtools merge: Chr1 5 20 / chr1 0 10 / chr1 15 30.
        Coords(MergeOverlapping(records)).Should().Equal(("Chr1", 5, 20), ("chr1", 0, 10), ("chr1", 15, 30));
    }

    [Test]
    public void Intersect_ChromosomeNamesDifferingInCase_DoNotOverlap()
    {
        // bedtools intersect -a "chr1 0 10" -b "CHR1 5 8": no output.
        Intersect(Parse("chr1\t0\t10"), Parse("CHR1\t5\t8")).Should().BeEmpty();
    }

    [Test]
    public void CalculateStatistics_CountsChromosomesByExactName()
    {
        var stats = CalculateStatistics(Parse("chr1\t0\t10\nChr1\t5\t20\nchr1\t15\t30"));
        stats.ChromosomeCounts.Should().BeEquivalentTo(new Dictionary<string, int> { ["chr1"] = 2, ["Chr1"] = 1 });
    }

    // ── F16: merge = bedtools merge (BED3 output, -d, -s) ─────────────────────────────────

    [Test]
    public void MergeOverlapping_Bed12Input_OutputsBed3Intervals()
    {
        const string bed =
            "chr1\t100\t200\tg1\t900\t+\t110\t190\t255,0,0\t2\t20,30\t0,70\n" +
            "chr1\t150\t300\tg2\t500\t-\t150\t300\t0\t1\t150\t0";

        // bedtools merge: chr1 100 300.
        var merged = MergeOverlapping(Parse(bed)).Single();
        merged.Should().Be(new BedRecord("chr1", 100, 300));
        merged.HasBlocks.Should().BeFalse();
    }

    private const string ThreeIntervals = "chr1\t0\t10\nchr1\t10\t20\nchr1\t25\t30";

    [TestCase(-1, new[] { 0, 10, 10, 20, 25, 30 })]   // bedtools merge -d -1
    [TestCase(0, new[] { 0, 20, 25, 30 })]            // default
    [TestCase(4, new[] { 0, 20, 25, 30 })]            // -d 4
    [TestCase(5, new[] { 0, 30 })]                    // -d 5
    public void MergeOverlapping_MaxDistance_MatchesBedtools(int d, int[] expected)
    {
        var merged = MergeOverlapping(Parse(ThreeIntervals), d).SelectMany(r => new[] { (int)r.ChromStart, (int)r.ChromEnd });
        merged.Should().Equal(expected);
    }

    private const string Stranded =
        "chr1\t0\t10\ta\t0\t+\nchr1\t5\t20\tb\t0\t-\nchr1\t8\t30\tc\t0\t+\nchr1\t25\t40\td\t0\t-\nchr1\t31\t35\te\t0\t+";

    [Test]
    public void MergeOverlapping_StrandSpecific_MatchesBedtoolsMergeS()
    {
        // bedtools merge -s -c 6 -o distinct.
        MergeOverlapping(Parse(Stranded), 0, strandSpecific: true)
            .Select(r => (r.ChromStart, r.ChromEnd, r.Strand)).Should().Equal(
                (0, 30, (char?)'+'), (5, 20, '-'), (25, 40, '-'), (31, 35, '+'));
    }

    [Test]
    public void MergeOverlapping_StrandSpecificWithDistance_MatchesBedtools()
    {
        // bedtools merge -s -d 2 -c 6 -o distinct.
        MergeOverlapping(Parse(Stranded), 2, strandSpecific: true)
            .Select(r => (r.ChromStart, r.ChromEnd, r.Strand)).Should().Equal(
                (0, 35, (char?)'+'), (5, 20, '-'), (25, 40, '-'));
    }

    [Test]
    public void MergeOverlapping_StrandSpecific_LeavesOutUnstrandedRecords()
    {
        // bedtools merge -s -c 6 -o distinct on two '.' records and one '+': only "chr1 8 30 +".
        var merged = MergeOverlapping(Parse("chr1\t0\t10\ta\t0\t.\nchr1\t5\t20\tb\t0\t.\nchr1\t8\t30\tc\t0\t+"), 0, true);
        merged.Select(r => (r.ChromStart, r.ChromEnd, r.Strand)).Should().Equal((8, 30, (char?)'+'));
    }

    // ── F17: field separator [ \t]+ ────────────────────────────────────────────────────────

    [Test]
    public void Parse_MixedTabAndSpaceSeparators_ReadsAllFields()
    {
        // bedToBigBed -type=bed6 accepts "chr1<TAB>0<TAB>10 n 0 +".
        Parse("chr1\t0\t10 n 0 +").Single().Should().Be(new BedRecord("chr1", 0, 10, "n", 0, '+'));
    }

    [Test]
    public void Parse_SingleTabSeparated_NameMayContainSpaces()
    {
        // BEDv1: name must not contain whitespace "unless the only field separator is a single tab".
        Parse("chr1\t0\t10\tmy gene\t0\t+").Single().Name.Should().Be("my gene");
    }

    // ── F18: intersect reports A's fields; -s ────────────────────────────────────────────

    private const string IntersectA = "chr1\t0\t10\ta\t5\t+\nchr1\t20\t30\tb\t6\t-\nchr1\t40\t50\tc\t7\t.";
    private const string IntersectB = "chr1\t5\t25\tx\t1\t-\nchr1\t28\t29\tw\t2\t+\nchr1\t45\t48\tz\t3\t.";

    [Test]
    public void Intersect_Default_MatchesBedtoolsIntersect()
    {
        Intersect(Parse(IntersectA), Parse(IntersectB)).Should().Equal(
            new BedRecord("chr1", 5, 10, "a", 5, '+'),
            new BedRecord("chr1", 20, 25, "b", 6, '-'),
            new BedRecord("chr1", 28, 29, "b", 6, '-'),
            new BedRecord("chr1", 45, 48, "c", 7, '.'));
    }

    [Test]
    public void Intersect_SameStrand_MatchesBedtoolsIntersectS()
    {
        Intersect(Parse(IntersectA), Parse(IntersectB), sameStrand: true).Should().Equal(
            new BedRecord("chr1", 20, 25, "b", 6, '-'));
    }

    // ── F19: getfasta -s semantics ─────────────────────────────────────────────────────────

    [Test]
    public void ExtractSequence_MinusStrand_IupacAndSoftMaskedLikeBedtoolsGetfasta()
    {
        const string reference = "ACGTacgtNNRYacgT";

        // bedtools getfasta -s; Biopython Seq("GTacgtNNRYac").reverse_complement() gives the same.
        ExtractSequence(new BedRecord("chr1", 2, 14, Strand: '-'), reference).Should().Be("gtRYNNacgtAC");
        ExtractSequence(new BedRecord("chr1", 2, 14, Strand: '+'), reference).Should().Be("GTacgtNNRYac");
    }

    // ── F20: WriteToStream(Auto) ────────────────────────────────────────────────────────────

    private static string Write(IEnumerable<BedRecord> records, BedFormat format)
    {
        using var sw = new StringWriter();
        WriteToStream(sw, records, format);
        return sw.ToString();
    }

    [Test]
    public void WriteToStream_Auto_UsesOneLayoutWideEnoughForEveryRecord()
    {
        var records = new[]
        {
            Parse("chr1\t100\t200\tg1\t900\t+\t110\t190\t255,0,0\t2\t20,30\t0,70").Single(),
            new BedRecord("chr2", 0, 50),
        };

        Write(records, BedFormat.Auto).Should().Be(
            "chr1\t100\t200\tg1\t900\t+\t110\t190\t255,0,0\t2\t20,30\t0,70\n" +
            "chr2\t0\t50\t.\t0\t.\t0\t50\t0,0,0\t1\t50\t0\n");
    }

    [Test]
    public void WriteToStream_Auto_Bed9RecordsKeepItemRgb()
    {
        var rec = Parse("chr7\t127471196\t127472363\tPos1\t0\t+\t127471196\t127472363\t255,0,0").Single();
        Write(new[] { rec }, BedFormat.Auto).Should().Be(
            "chr7\t127471196\t127472363\tPos1\t0\t+\t127471196\t127472363\t255,0,0\n");
    }

    [Test]
    public void WriteToStream_Auto_Bed6RoundTrips()
    {
        var records = Parse("chr1\t100\t200\tf1\t500\t+\nchr1\t300\t400\tf2\t800\t-").ToList();
        Parse(Write(records, BedFormat.Auto)).Should().Equal(records);
    }

    // ── SequenceIO.ParseBed / ToBed delegate to BedParser (no second BED parser) ──────────

    [Test]
    public void SequenceIOParseBed_UsesCanonicalLineValidation_PerLineWidth()
    {
        var entries = SequenceIO.ParseBedString("chr1\t-5\t10\nchr1 5 10 n 0 +\nchr2\t0\t3\n").ToList();

        entries.Should().Equal(
            new SequenceIO.BedEntry("chr1", 5, 10, "n", 0, '+'),
            new SequenceIO.BedEntry("chr2", 0, 3));
    }

    [Test]
    public void SequenceIOToBed_WritesCanonicalLines()
    {
        var text = SequenceIO.ToBed(new[]
        {
            new SequenceIO.BedEntry("chr1", 100, 200, "gene1", null, '+', 110, null, null),
            new SequenceIO.BedEntry("chr1", 300, 400),
        });

        text.Should().Be("chr1\t100\t200\tgene1\t0\t+\t110\t200" + Environment.NewLine +
                         "chr1\t300\t400" + Environment.NewLine);
    }

    // ── Stage B cross-checks (unchanged behaviour, now oracle-locked) ──────────────────────

    [Test]
    public void Subtract_MatchesBedtoolsSubtract()
    {
        Subtract(Parse(IntersectA), Parse(IntersectB)).Should().Equal(
            new BedRecord("chr1", 0, 5, "a", 5, '+'),
            new BedRecord("chr1", 25, 28, "b", 6, '-'),
            new BedRecord("chr1", 29, 30, "b", 6, '-'),
            new BedRecord("chr1", 40, 45, "c", 7, '.'),
            new BedRecord("chr1", 48, 50, "c", 7, '.'));
    }

    [Test]
    public void ExpandIntervals_MatchesBedtoolsSlopStrandAware()
    {
        // bedtools slop -s -l 50 -r 5 (genome chr1 1000000).
        var records = Parse("chr1\t100\t200\ta\t0\t+\nchr1\t100\t200\tb\t0\t-\nchr1\t10\t20\tc\t0\t+");
        Coords(ExpandIntervals(records, upstream: 50, downstream: 5)).Should().Equal(
            ("chr1", 50, 205), ("chr1", 95, 250), ("chr1", 0, 25));
    }
}
