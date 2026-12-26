// SV-BREAKPOINT-001 — soft-clip extraction, side-aware junction clustering, DELLY split-read breakpoints,
// junction assembly and microhomology.
// Sources: SAMv1 (CIGAR operations; cross-checked with pysam 0.24.1); Hart et al. (2013) SoftSearch (clip
// orientation); dellytools/delly 2.8.5 shortpe.h / junction.h / cluster.h. The DELLY expectations below are the
// output of those C++ functions, compiled unchanged, for the same records (0-based POS there; 1-based here).

using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class StructuralVariantAnalyzer_SplitReads_Tests
{
    private static SequenceIO.SamRecord Sam(string name, int flag, string chrom, int pos, int mapq, string cigar) =>
        new(name, flag, chrom, pos, mapq, cigar, "*", "*");

    private static string Bases(int n) => string.Concat(Enumerable.Range(0, n).Select(i => "ACGT"[i * 7 % 4]));

    #region FindSplitReads (SAM CIGAR semantics)

    // pysam: POS 100, "50=1X49M30S" -> reference_end (0-based, exclusive) 199, query_alignment_end 100.
    [Test]
    public void FindSplitReads_SequenceMatchOperators_ClipIsRightAndJunctionAfterAlignment()
    {
        string seq = new string('A', 100) + new string('G', 30);

        var split = FindSplitReads(new[] { ("r", "chr1", 100, "50=1X49M30S", seq) }).Single();

        Assert.Multiple(() =>
        {
            Assert.That(split.ClipSide, Is.EqualTo(ClipSide.Right));
            Assert.That(split.SupplementaryPosition, Is.EqualTo(200));
            Assert.That(split.ClippedSequence, Is.EqualTo(new string('G', 30)));
        });
    }

    // Hard-clipped bases are not in SEQ (SAMv1); a leading H keeps the following S a left clip.
    [Test]
    public void FindSplitReads_LeadingHardClip_SoftClipIsLeft()
    {
        string seq = new string('C', 25) + new string('A', 50);

        var split = FindSplitReads(new[] { ("r", "chr1", 100, "10H25S50M5H", seq) }).Single();

        Assert.Multiple(() =>
        {
            Assert.That(split.ClipSide, Is.EqualTo(ClipSide.Left));
            Assert.That(split.SupplementaryPosition, Is.EqualTo(100));
            Assert.That(split.ClippedSequence, Is.EqualTo(new string('C', 25)));
        });
    }

    [Test]
    public void FindSplitReads_BothEndsClipped_YieldsTwoJunctions()
    {
        var splits = FindSplitReads(new[] { ("r", "chr1", 100, "30S40M2D10M25S", Bases(105)) }).ToList();

        Assert.That(splits.Select(s => (s.ClipSide, s.SupplementaryPosition, s.ClipLength)),
            Is.EqualTo(new[] { (ClipSide.Left, 100, 30), (ClipSide.Right, 152, 25) }));
    }

    [Test]
    public void FindSplitReads_AbsentSequence_ReportsClipWithoutBases()
    {
        var split = FindSplitReads(new[] { ("r", "chr1", 100, "50M30S", "*") }).Single();

        Assert.That((split.ClipLength, split.ClippedSequence), Is.EqualTo((30, "")));
    }

    [Test]
    public void FindSplitReads_UnmappedCigar_YieldsNothing() =>
        Assert.That(FindSplitReads(new[] { ("r", "chr1", 100, "*", "ACGT") }), Is.Empty);

    [TestCase("30S70", 100)]       // missing operation
    [TestCase("M30S", 30)]         // missing length
    [TestCase("30S70Q", 100)]      // unknown operation
    [TestCase("10M30S10M", 50)]    // soft clip inside the alignment
    [TestCase("30S70M", 90)]       // SEQ shorter than the CIGAR query length
    public void FindSplitReads_InvalidRecord_Throws(string cigar, int length) =>
        Assert.Throws<ArgumentException>(() => FindSplitReads(new[] { ("r", "chr1", 100, cigar, Bases(length)) }).ToList());

    [Test]
    public void FindSplitReads_Null_ThrowsEagerly() =>
        Assert.Throws<ArgumentNullException>(() => FindSplitReads(null!));

    #endregion

    #region Side-aware clustering

    private static SplitRead Read(int junction, ClipSide side, string clipped = "ACGT") =>
        new("r", "chr1", junction - 50, junction, clipped.Length, clipped) { ClipSide = side };

    // SoftSearch: reads are combined only when the clip orientation agrees; ClipCrop L-/R-breakpoints.
    [Test]
    public void FindBreakpoints_OppositeClipSides_AreNotCombined()
    {
        var reads = new[]
        {
            Read(1000, ClipSide.Right), Read(1000, ClipSide.Right),
            Read(1002, ClipSide.Left), Read(1002, ClipSide.Left),
        };

        var breakpoints = FindBreakpoints(reads).ToList();

        Assert.That(breakpoints.Select(b => (b.Position1, b.Strand1, b.SupportingReads)),
            Is.EqualTo(new[] { (1002, '-', 2), (1000, '+', 2) }));
        Assert.That(FindBreakpoints(new[] { Read(1000, ClipSide.Right), Read(1000, ClipSide.Left) }), Is.Empty);
    }

    [Test]
    public void ClusterSplitReads_IsFindBreakpointsWithItsDefaults()
    {
        var reads = new[] { Read(1000, ClipSide.Right), Read(1009, ClipSide.Right), Read(5000, ClipSide.Left) };

        Assert.That(ClusterSplitReads(reads), Is.EqualTo(FindBreakpoints(reads)));
        Assert.That(ClusterSplitReads(reads), Is.Empty); // 9 bases apart, default tolerance 5
        Assert.That(ClusterSplitReads(reads, 10), Is.EqualTo(FindBreakpoints(reads, 10, 2)));
        Assert.That(ClusterSplitReads(reads, 10).Single().Position1, Is.EqualTo(1005)); // mean 1004.5, half up
        Assert.Throws<ArgumentNullException>(() => ClusterSplitReads(null!));
    }

    [Test]
    public void RefineBreakpoint_BestSupportedClusterWins()
    {
        var reads = new[]
        {
            Read(100, ClipSide.Right), Read(100, ClipSide.Right),
            Read(200, ClipSide.Right), Read(201, ClipSide.Right), Read(202, ClipSide.Right),
        };

        Assert.That(RefineBreakpoint("chr1", 0, 300, reads), Is.EqualTo(201));
    }

    #endregion

    #region FindSplitReadBreakpoints (DELLY)

    private static (string, int, char, string, int, char, int, double, SVType?) Call(Breakpoint b) =>
        (b.Chromosome1, b.Position1, b.Strand1, b.Chromosome2, b.Position2, b.Strand2, b.SupportingReads, b.Quality, b.Type);

    [Test]
    public void SplitReadBreakpoints_Deletion()
    {
        var calls = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c1", 9900, 60, "100M50S"), Sam("r1", 2048, "c1", 15000, 60, "100H50M"),
            Sam("r2", 0, "c1", 9910, 40, "90M60S"), Sam("r2", 2048, "c1", 15000, 40, "90H60M"),
        });

        Assert.That(calls.Select(Call), Is.EqualTo(new[]
        {
            ("c1", 9999, '+', "c1", 14999, '-', 2, 50.0, (SVType?)SVType.Deletion)
        }));
    }

    [Test]
    public void SplitReadBreakpoints_TandemDuplication()
    {
        var calls = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c1", 14950, 60, "50M100S"), Sam("r1", 2048, "c1", 10000, 60, "50H100M"),
            Sam("r2", 0, "c1", 14940, 60, "60M90S"), Sam("r2", 2048, "c1", 10000, 60, "60H90M"),
        });

        Assert.That(calls.Select(Call), Is.EqualTo(new[]
        {
            ("c1", 9999, '-', "c1", 14999, '+', 2, 60.0, (SVType?)SVType.Duplication)
        }));
    }

    [Test]
    public void SplitReadBreakpoints_Inversion_BothOrientations()
    {
        var threeToThree = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c1", 9930, 60, "70M80S"), Sam("r1", 2064, "c1", 19920, 60, "80M70H"),
            Sam("r2", 0, "c1", 9940, 60, "60M90S"), Sam("r2", 2064, "c1", 19910, 60, "90M60H"),
        });
        var fiveToFive = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c1", 10000, 60, "70S80M"), Sam("r1", 2064, "c1", 20000, 60, "80H70M"),
            Sam("r2", 0, "c1", 10000, 60, "60S90M"), Sam("r2", 2064, "c1", 20000, 60, "90H60M"),
        });

        Assert.Multiple(() =>
        {
            Assert.That(threeToThree.Select(Call), Is.EqualTo(new[]
            {
                ("c1", 9999, '+', "c1", 19999, '+', 2, 60.0, (SVType?)SVType.Inversion)
            }));
            Assert.That(fiveToFive.Select(Call), Is.EqualTo(new[]
            {
                ("c1", 9999, '-', "c1", 19999, '-', 2, 60.0, (SVType?)SVType.Inversion)
            }));
        });
    }

    [Test]
    public void SplitReadBreakpoints_Translocation_ListsLaterChromosomeFirst()
    {
        var records = new[]
        {
            Sam("r1", 0, "c1", 4930, 60, "70M80S"), Sam("r1", 2048, "c3", 8000, 30, "70H80M"),
            Sam("r2", 0, "c1", 4940, 60, "60M90S"), Sam("r2", 2048, "c3", 8000, 30, "60H90M"),
        };

        Assert.That(FindSplitReadBreakpoints(records).Select(Call), Is.EqualTo(new[]
        {
            ("c3", 7999, '-', "c1", 4999, '+', 2, 45.0, (SVType?)SVType.Translocation)
        }));

        // With the header order c3 < c1 the same junction is reported from the other side.
        var reordered = FindSplitReadBreakpoints(records, chromosomeOrder: new[] { "c3", "c1" }).Single();
        Assert.That((reordered.Chromosome1, reordered.Position1, reordered.Strand1, reordered.Chromosome2, reordered.Position2),
            Is.EqualTo(("c1", 4999, '+', "c3", 7999)));
    }

    [Test]
    public void SplitReadBreakpoints_CigarInsertionAndDeletion()
    {
        var insertion = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c2", 9940, 60, "60M40I50M"), Sam("r2", 0, "c2", 9930, 60, "70M40I40M"),
        });
        var deletion = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c1", 9950, 60, "50M3000D100M"), Sam("r2", 16, "c1", 9900, 37, "100M3000D50M"),
        });

        Assert.Multiple(() =>
        {
            var ins = insertion.Single();
            Assert.That((ins.Type, ins.Position1, ins.Position2, ins.SupportingReads, ins.InsertionLength),
                Is.EqualTo(((SVType?)SVType.Insertion, 9999, 9999, 2, (int?)40)));
            var del = deletion.Single();
            Assert.That((del.Type, del.Position1, del.Position2, del.SupportingReads, del.Quality),
                Is.EqualTo(((SVType?)SVType.Deletion, 9999, 12999, 2, 48.0)));
        });
    }

    // Both mates of one template count as a single support.
    [Test]
    public void SplitReadBreakpoints_MatesOfOneTemplate_CountOnce()
    {
        var calls = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 64, "c1", 9900, 60, "100M50S"), Sam("r1", 2112, "c1", 15000, 60, "100H50M"),
            Sam("r1", 128, "c1", 9910, 60, "90M60S"), Sam("r1", 2176, "c1", 15000, 60, "90H60M"),
        });

        Assert.That(calls, Is.Empty);
    }

    [Test]
    public void SplitReadBreakpoints_CliquePositionsAreAveraged()
    {
        var call = FindSplitReadBreakpoints(new[]
        {
            Sam("r1", 0, "c1", 9900, 60, "100M50S"), Sam("r1", 2048, "c1", 15000, 60, "100H50M"),
            Sam("r2", 0, "c1", 9903, 60, "100M50S"), Sam("r2", 2048, "c1", 15006, 60, "100H50M"),
            Sam("r3", 0, "c1", 9906, 60, "100M50S"), Sam("r3", 2048, "c1", 15101, 60, "100H50M"),
        }).Single();

        Assert.That((call.Position1, call.Position2, call.SupportingReads), Is.EqualTo((10002, 15034, 3)));
    }

    [Test]
    public void SplitReadBreakpoints_Filters()
    {
        SequenceIO.SamRecord[] Pair(string name, int flagBits, int mapq, string primary, string supplementary) =>
            new[] { Sam(name, flagBits, "c1", 9900, mapq, primary), Sam(name, 2048 | flagBits, "c1", 15000, mapq, supplementary) };

        var good = Pair("a", 0, 60, "100M50S", "100H50M");
        Assert.Multiple(() =>
        {
            Assert.That(FindSplitReadBreakpoints(good), Is.Empty, "one template is below the minimum of 2");
            Assert.That(FindSplitReadBreakpoints(good, minSupport: 1), Is.Empty, "values below 2 act as 2 (DELLY)");
            Assert.That(FindSplitReadBreakpoints(good.Concat(Pair("b", 1024, 60, "100M50S", "100H50M"))), Is.Empty, "duplicate");
            Assert.That(FindSplitReadBreakpoints(good.Concat(Pair("b", 0, 0, "100M50S", "100H50M"))), Is.Empty, "MAPQ 0");
            Assert.That(FindSplitReadBreakpoints(good.Concat(Pair("b", 0, 60, "100M20S", "100H20M"))), Is.Empty, "clip <= 25");
            Assert.That(FindSplitReadBreakpoints(good.Concat(Pair("b", 0, 60, "100M50S", "100H50M"))), Has.Count.EqualTo(1));
        });
    }

    [Test]
    public void SplitReadBreakpoints_InvalidArguments()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FindSplitReadBreakpoints(null!));
            Assert.Throws<ArgumentException>(() => FindSplitReadBreakpoints(new[] { Sam("r", 0, "c1", 1, 60, "10M5Z") }));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                FindSplitReadBreakpoints(Array.Empty<SequenceIO.SamRecord>(), minClipLength: -1));
            Assert.That(FindSplitReadBreakpoints(Array.Empty<SequenceIO.SamRecord>()), Is.Empty);
        });
    }

    #endregion

    #region Assembly and microhomology

    private static SplitRead Clip(string clipped) => Read(1000, ClipSide.Right, clipped);

    [Test]
    public void AssembleBreakpointSequence_OverlappingFragments_AreJoinedAtMinOverlap()
    {
        var reads = new[] { Clip("ACGTTGCAAGGC"), Clip("AGGCTTAACGGATC") };

        Assert.Multiple(() =>
        {
            Assert.That(AssembleBreakpointSequence(reads, minOverlap: 4), Is.EqualTo("ACGTTGCAAGGCTTAACGGATC"));
            Assert.That(AssembleBreakpointSequence(reads, minOverlap: 5), Is.EqualTo("AGGCTTAACGGATC"));
        });
    }

    [Test]
    public void AssembleBreakpointSequence_SequencingError_IsOutvoted()
    {
        var reads = new[] { Clip("ACGTACGTTAGC"), Clip("ACGTACCTTAGC"), Clip("ACGTACGTTAGC") };

        Assert.That(AssembleBreakpointSequence(reads), Is.EqualTo("ACGTACGTTAGC"));
    }

    [Test]
    public void AssembleBreakpointSequence_InvalidOrEmptyInput()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AssembleBreakpointSequence(new[] { Clip("") }), Is.Null);
            Assert.Throws<ArgumentNullException>(() => AssembleBreakpointSequence(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => AssembleBreakpointSequence(new[] { Clip("ACGT") }, 0));
        });
    }

    [TestCase("TTACGACG", "ACGACGTT", 20, 6, "ACGACG")]
    [TestCase("TTACGACG", "ACGACGTT", 5, 3, "ACG")]   // longest overlap not exceeding maxLength
    [TestCase("acgt", "GTTT", 20, 2, "GT")]
    [TestCase("ACGT", "ACGT", 0, 0, "")]
    public void FindMicrohomology_LongestSuffixPrefixOverlap(string left, string right, int maxLength, int length, string sequence) =>
        Assert.That(FindMicrohomology(left, right, maxLength), Is.EqualTo((length, sequence)));

    #endregion
}
