// MCP-GAP-001 - the five canonical StructuralVariantAnalyzer entry points as MCP tools
// (gap item 25): detect_svs, classify_sv, detect_cnv, find_breakpoints, refine_breakpoint.
// Evidence: docs/Evidence/MCP-GAP-001-Evidence.md (S11, S12, S16; datasets "read-pair signatures",
//   "read-depth windows", "split-read junctions"; DEC-3, DEC-4; ASSUMPTION A-2)
// TestSpec: tests/TestSpecs/MCP-GAP-001.md M4-M22, S1-S4; INV-12..INV-19
// Source: BreakDancer distribution README (reference-implementation documentation) -
//   https://raw.githubusercontent.com/genome/breakdancer/master/README
//   "-c INT cutoff in unit of standard deviation [3]"; "the upper and the lower separation threshold
//   would be: mean + 3 std and mean - 3 std respectively"; "-r INT minimum number of read pairs required
//   to establish a connection [2]"; "-y INT output score filter [40]"; SV types "DEL (deletions), INS
//   (insertion), INV (inversion), ITX (intra-chromosomal translocation), CTX (inter-chromosomal
//   translocation), and Unknown"; "The -q specifies the MAQ mapping quality threshold".
//   Primary paper Chen K. et al. 2009, Nature Methods 6:677-681, DOI:10.1038/nmeth.1363 - NOT OPENED
//   (publisher wall, PMC blocked for this session; Evidence L-5). No value below depends on it.
// Source: CNVkit cnvlib/call.py, _log2_ratio_to_absolute_pure -
//   https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py
//   ".. math :: n = r*2^v"; "ncopies = ref_copies * 2**log2_ratio" (DOI:10.1371/journal.pcbi.1004873).
// Source (carried, rank 1 opened by the earlier units): docs/Evidence/SV-DETECT-001-Evidence.md
//   (DELLY / SVXplorer orientation -> SV type), SV-CNV-001-Evidence.md (Yoon et al. 2009, read depth
//   proportional to copy number, fixed-size windows), SV-BREAKPOINT-001-Evidence.md (ClipCrop
//   "clustered within 5-base differences"; SoftSearch "at least x soft-clipped reads beginning at
//   position y"; left- and right-clipped reads are never combined).
//
// Every expected value is a verbatim rule of one of those sources or the hand computation written out in
// the Evidence datasets; none was obtained by running the C# code. Library throughout M4-M10: mean
// insert 400, sd 50, c = 3 => separation thresholds [250, 550] (400 - 3*50 = 250, 400 + 3*50 = 550).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.Reflection;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// Binding tests of the five canonical SV / CNV / breakpoint entry points. The algorithms themselves are
/// tested by SV-DETECT-001, SV-CNV-001 and SV-BREAKPOINT-001; what is tested here is that the tool
/// reproduces the published rules through the binding and derives nothing of its own.
/// </summary>
[TestFixture]
public sealed class StructuralVariantEntryPointToolsTests
{
    private const int MeanInsert = 400;
    private const int InsertSd = 50;
    private const double CutoffSd = 3.0;

    // BreakDancer README: "mean + 3 std and mean - 3 std respectively".
    private const int UpperThreshold = MeanInsert + (int)(CutoffSd * InsertSd); // 550
    private const int LowerThreshold = MeanInsert - (int)(CutoffSd * InsertSd); // 250

    private static ReadPairSignatureDto Pair(
        string readId, char strand1, char strand2, int insertSize, string chr2 = "chr1") =>
        new(readId, "chr1", 1000, strand1, chr2, 1000 + Math.Abs(insertSize), strand2, insertSize, true);

    private static ReadPairSignatureDto Swap(ReadPairSignatureDto p) =>
        new(p.ReadId, p.Chromosome2, p.Position2, p.Strand2,
            p.Chromosome1, p.Position1, p.Strand1, p.InsertSize, p.IsDiscordant);

    private static string Classify(ReadPairSignatureDto pair, bool matePairLibrary = false) =>
        AnnotationTools.ClassifySv(pair, MeanInsert, InsertSd, CutoffSd, matePairLibrary).SvType;

    #region classify_sv

    // M4 - FR with a span above the upper separation threshold is a deletion
    // (BreakDancer ARP_LARGE_INSERT; DELLY/SVXplorer FR-large => deletion).
    [Test]
    public void M4_FrPairAboveTheUpperThreshold_IsDeletion()
    {
        Assert.That(Classify(Pair("fr-large", '+', '-', 5000)),
            Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.Deletion)),
            $"BreakDancer README: a span above mean + c*sd = {UpperThreshold} is the deletion signature " +
            "(SV-DETECT-001: DELLY/SVXplorer FR-large => deletion)");
    }

    // M5 - FR with a span below the lower separation threshold is an insertion (BreakDancer ARP_SMALL_INSERT).
    [Test]
    public void M5_FrPairBelowTheLowerThreshold_IsInsertion()
    {
        Assert.That(Classify(Pair("fr-small", '+', '-', 100)),
            Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.Insertion)),
            $"BreakDancer README: a span below mean - c*sd = {LowerThreshold} is the insertion signature");
    }

    // M6 - same-strand mates (FF and RR) are an inversion (BreakDancer ARP_FF / ARP_RR).
    [Test]
    public void M6_SameStrandMates_AreInversion()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Classify(Pair("ff", '+', '+', MeanInsert)),
                Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.Inversion)),
                "SV-DETECT-001 (DELLY/SVXplorer): FF is the inversion signature");
            Assert.That(Classify(Pair("rr", '-', '-', MeanInsert)),
                Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.Inversion)),
                "SV-DETECT-001 (DELLY/SVXplorer): RR is the inversion signature");
        });
    }

    // M7 - RF (everted) is a tandem duplication, NOT a proper pair: for a short-insert forward-reverse
    // library the leftmost mate on '-' is discordant (Evidence corner case 18, SV-DETECT-001 item 1).
    [Test]
    public void M7_EvertedPair_IsDuplication_NotConcordant()
    {
        Assert.That(Classify(Pair("rf", '-', '+', MeanInsert)),
            Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.Duplication)),
            "RF is discordant for a forward-reverse library and is the basic tandem-duplication signature " +
            "(BreakDancer ARP_RF; DELLY, LUMPY, Manta) - treating it as a proper pair is the classic error");
    }

    // M8 - mates on different chromosomes are a translocation (BreakDancer ITX / CTX, ARP_CTX).
    [Test]
    public void M8_MatesOnDifferentChromosomes_AreTranslocation()
    {
        Assert.That(Classify(Pair("ctx", '+', '-', MeanInsert, chr2: "chr2")),
            Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.Translocation)),
            "BreakDancer README column 7 vocabulary: ITX / CTX for intra- and inter-chromosomal translocations");
    }

    // M9 - FR inside the separation thresholds is concordant: the member's documented fall-through, not a
    // deletion and not an insertion (BreakDancer: only spans outside mean +- c*sd are anomalous).
    [Test]
    public void M9_ConcordantFrPairWithinThresholds_FallsThroughToComplexRearrangement()
    {
        Assert.That(Classify(Pair("fr-ok", '+', '-', MeanInsert)),
            Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.ComplexRearrangement)),
            $"a span inside [{LowerThreshold}, {UpperThreshold}] is concordant (BreakDancer README, -c): the " +
            "member reports the concordant fall-through, never a deletion or an insertion");
    }

    // M10 - INV-12: classify_sv does not depend on which mate is listed first (the member's documented
    // contract, which the read-pair signature definition implies).
    [Test]
    public void M10_MateOrderIsIrrelevant()
    {
        ReadPairSignatureDto[] pairs =
        {
            Pair("fr-large", '+', '-', 5000),
            Pair("fr-small", '+', '-', 100),
            Pair("ff", '+', '+', MeanInsert),
            Pair("rr", '-', '-', MeanInsert),
            Pair("rf", '-', '+', MeanInsert),
            Pair("ctx", '+', '-', MeanInsert, chr2: "chr2"),
            Pair("fr-ok", '+', '-', MeanInsert),
        };

        Assert.Multiple(() =>
        {
            foreach (var pair in pairs)
            {
                Assert.That(Classify(Swap(pair)), Is.EqualTo(Classify(pair)),
                    $"INV-12 ({pair.ReadId}): \"The result does not depend on which mate is listed first.\"");
            }
        });
    }

    // S2 - a mate-pair (outward-facing) library inverts the orientation rule: the RF pair of M7 is the
    // concordant case there, not a duplication (BreakDancer's mate-pair path; the member's parameter).
    [Test]
    public void S2_MatePairLibrary_TreatsEvertedPairAsConcordant()
    {
        Assert.That(Classify(Pair("rf", '-', '+', MeanInsert), matePairLibrary: true),
            Is.EqualTo(nameof(StructuralVariantAnalyzer.SVType.ComplexRearrangement)),
            "for an outward-facing library the leftmost mate is expected on '-', so RF is the concordant " +
            "orientation and the span inside the thresholds falls through to the concordant case");
    }

    #endregion

    #region detect_svs

    // A junction supported by `copies` read pairs whose two anchor regions are long enough to survive the
    // BreakDancer minimum-region filter (-s, "minimum length of a region").
    private static List<ReadPairInputDto> DeletionJunction(int copies, int spacing = 3)
    {
        var pairs = new List<ReadPairInputDto>();
        for (int i = 0; i < copies; i++)
        {
            pairs.Add(new ReadPairInputDto(
                $"del-{i}", "chr1", 1000 + (i * spacing), '+', "chr1", 6000 + (i * spacing), '-', 5000));
        }

        return pairs;
    }

    // M11 - minimum support: a junction with one supporting pair is not reported at minSupport = 2
    // (BreakDancer README "-r INT minimum number of read pairs required to establish a connection [2]").
    [Test]
    public void M11_JunctionBelowMinimumSupport_IsNotReported()
    {
        var result = AnnotationTools.DetectSvs(
            DeletionJunction(1), MeanInsert, InsertSd, CutoffSd, clusterDistance: 500,
            minSupport: 2, minScore: -1, readLength: 0, coveredReferenceLength: 3_000_000);

        Assert.That(result.Variants, Is.Empty,
            "BreakDancer -r: a connection needs at least 2 read pairs, so a single pair is no call");
    }

    // M12 / INV-15 - the output score filter is monotone: raising minScore never adds a variant, and the
    // top of the scale is unreachable (BreakDancer README "-y INT output score filter"; the published
    // examples cap the confidence score at 99).
    [Test]
    public void M12_ScoreFilterIsMonotone_AndTheCapIsUnreachable()
    {
        var pairs = DeletionJunction(6);

        var permissive = Variants(minScore: -1);
        var atMemberDefault = Variants(minScore: MemberDefault<int>(nameof(StructuralVariantAnalyzer.DetectSVs), "minScore"));
        var aboveTheCap = Variants(minScore: 99);

        Assert.Multiple(() =>
        {
            Assert.That(permissive, Is.Not.Empty,
                "the junction has 6 supporting pairs over a 3 Mb background, so a permissive filter reports it");
            Assert.That(permissive, Is.SupersetOf(atMemberDefault),
                "INV-15: raising the score filter never adds a variant");
            Assert.That(atMemberDefault, Is.SupersetOf(aboveTheCap),
                "INV-15: raising the score filter never adds a variant");
            Assert.That(aboveTheCap, Is.Empty,
                "BreakDancer's published examples cap the confidence score at 99, so no call survives a " +
                "filter at the cap (calls with Q <= minScore are not reported)");
        });

        List<string> Variants(int minScore) => AnnotationTools.DetectSvs(
                pairs, MeanInsert, InsertSd, CutoffSd, clusterDistance: 500,
                minSupport: 2, minScore: minScore, readLength: 0, coveredReferenceLength: 3_000_000)
            .Variants.Select(v => v.Id).ToList();
    }

    // M13 / INV-14 - every reported type belongs to the declared SVType vocabulary and is never an
    // undefined value (BreakDancer README column 7: DEL / INS / INV / ITX / CTX / Unknown).
    [Test]
    public void M13_ReportedTypesBelongToTheDeclaredVocabulary()
    {
        var mixture = new List<ReadPairInputDto>();
        mixture.AddRange(DeletionJunction(4));
        for (int i = 0; i < 4; i++)
        {
            mixture.Add(new ReadPairInputDto($"inv-{i}", "chr1", 20000 + (i * 3), '+', "chr1", 25000 + (i * 3), '+', MeanInsert));
            mixture.Add(new ReadPairInputDto($"dup-{i}", "chr1", 40000 + (i * 3), '-', "chr1", 45000 + (i * 3), '+', MeanInsert));
            mixture.Add(new ReadPairInputDto($"ctx-{i}", "chr1", 60000 + (i * 3), '+', "chr2", 10000 + (i * 3), '-', MeanInsert));
            mixture.Add(new ReadPairInputDto($"ok-{i}", "chr1", 80000 + (i * 3), '+', "chr1", 80400 + (i * 3), '-', MeanInsert));
        }

        var result = AnnotationTools.DetectSvs(
            mixture, MeanInsert, InsertSd, CutoffSd, clusterDistance: 500,
            minSupport: 2, minScore: -1, readLength: 0, coveredReferenceLength: 3_000_000);

        string[] vocabulary = Enum.GetNames<StructuralVariantAnalyzer.SVType>();
        Assert.Multiple(() =>
        {
            foreach (var variant in result.Variants)
            {
                Assert.That(vocabulary, Does.Contain(variant.Type),
                    $"INV-14: '{variant.Type}' is not one of the declared SV types ({string.Join(", ", vocabulary)})");
            }
        });
    }

    // M14 - the tool's declared defaults are the member's own constants, not numbers copied into the
    // binding (Evidence L-4: the BreakDancer README states -y 40 while the member documents 30; this test
    // pins the BINDING to the member, and the separate tests above assert the rules a source decides).
    [Test]
    public void M14_ToolDefaultsEqualTheMemberDefaults_AndMinScoreStatesTheValueInForce()
    {
        var tool = typeof(AnnotationTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.Name == nameof(AnnotationTools.DetectSvs));

        Assert.Multiple(() =>
        {
            foreach (string parameter in new[] { "cutoffSd", "minSupport", "minScore", "minRegionLength" })
            {
                object? toolDefault = tool.GetParameters().Single(p => p.Name == parameter).DefaultValue;
                object? memberDefault = MemberDefault<object>(nameof(StructuralVariantAnalyzer.DetectSVs), parameter);
                Assert.That(toolDefault, Is.EqualTo(memberDefault),
                    $"the tool's default for '{parameter}' must be the member's own default, so a change in " +
                    "the validated library is never shadowed by the binding (Evidence L-4)");
            }

            var minScore = tool.GetParameters().Single(p => p.Name == "minScore");
            string description = minScore.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()!.Description;
            Assert.That(description, Does.Contain(minScore.DefaultValue!.ToString()!),
                "the minScore description must state the value in force, because the BreakDancer README " +
                "(-y 40) and the member (30) disagree and the discrepancy is open question Q-3, not a silent choice");
        });
    }

    // S1 - an insertion larger than the fragment insert size leaves no span signature at all, so there is
    // no call (SV-DETECT-001, Medvedev et al. 2009). The point of the test is the pitfall: the absence of
    // a call is NOT evidence of the absence of the variant.
    [Test]
    public void S1_InsertionLargerThanTheFragment_HasNoSpanSignature()
    {
        // Every pair is concordant: an insertion longer than the library fragment removes both mates from
        // the sequenced fragment, so no pair spans the junction with an anomalous insert size.
        var pairs = Enumerable.Range(0, 8)
            .Select(i => new ReadPairInputDto($"ok-{i}", "chr1", 1000 + (i * 3), '+', "chr1", 1400 + (i * 3), '-', MeanInsert))
            .ToList();

        var result = AnnotationTools.DetectSvs(
            pairs, MeanInsert, InsertSd, CutoffSd, clusterDistance: 500,
            minSupport: 2, minScore: -1, readLength: 0, coveredReferenceLength: 3_000_000);

        Assert.That(result.Variants, Is.Empty,
            "paired-end span evidence cannot see an insertion larger than the fragment (Medvedev et al. " +
            "2009 via SV-DETECT-001). The absence of a call here is NOT evidence of the absence of an " +
            "insertion - split reads or assembly are needed for that event class");
    }

    // S3 - an empty read-pair set is an empty result, not an exception.
    [Test]
    public void S3_EmptyReadPairSet_IsAnEmptyResult()
    {
        var result = AnnotationTools.DetectSvs(Array.Empty<ReadPairInputDto>());

        Assert.That(result.Variants, Is.Empty, "no reads, no calls");
    }

    // S4 - mapping quality is the CALLER's filter, not the tool's: BreakDancer applies -q 35 before this
    // step, and the member takes no mapping quality, so the tool must say so instead of appearing to filter.
    [Test]
    public void S4_MappingQualityIsNotAnInput_AndTheDescriptionSaysSo()
    {
        var tool = typeof(AnnotationTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.Name == nameof(AnnotationTools.DetectSvs));
        string description = tool.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()!.Description;

        Assert.Multiple(() =>
        {
            Assert.That(tool.GetParameters().Select(p => p.Name),
                Has.No.Member("minMappingQuality").And.No.Member("mappingQuality"),
                "the member takes no mapping quality (BreakDancer README: \"The -q specifies the MAQ " +
                "mapping quality threshold and can be used to skip reads that are not confidently mapped\")");
            Assert.That(description, Does.Contain("mapping quality").IgnoreCase,
                "the description must state that the caller filters reads by mapping quality, so the tool " +
                "does not appear to do the filtering");
        });
    }

    #endregion

    #region detect_cnv

    // Evidence dataset "read-depth windows": reference (diploid baseline) depth 100, window size 4.
    private const double ReferenceDepth = 100;
    private const int CnvWindow = 4;

    private static int[] DepthTrack(params int[] perWindowDepth) =>
        perWindowDepth.SelectMany(d => Enumerable.Repeat(d, CnvWindow)).ToArray();

    // M15 - the four published copy-number levels: CNVkit "n = r*2^v", so for a diploid anchor
    // CN = round(2 * 2^log2). Hand check: round(2*2^-1) = 1; round(2*2^0.585) = round(3.0) = 3;
    // round(2*2^1) = 4; round(2*2^0) = 2.
    [Test]
    public void M15_FourCopyNumberLevels_FollowTheCnvkitFormula()
    {
        var result = AnnotationTools.DetectCnv(
            DepthTrack(100, 50, 150, 200), depthHandle: null, windowSize: CnvWindow,
            referenceDepth: ReferenceDepth, chromosome: "chr1");

        var segments = result.Segments;
        Assert.That(segments, Has.Count.EqualTo(4), "four full windows, none of them zero-depth");
        Assert.Multiple(() =>
        {
            double[] expectedLog2 = { 0.0, -1.0, 0.5849625007211562, 1.0 };
            int[] expectedCopyNumber = { 2, 1, 3, 4 };
            for (int w = 0; w < 4; w++)
            {
                Assert.That(segments[w].LogRatio, Is.EqualTo(expectedLog2[w]).Within(1e-12),
                    $"window {w}: log2(mean/reference) (CNVkit n = r*2^v, exact double arithmetic)");
                Assert.That(segments[w].CopyNumber, Is.EqualTo(expectedCopyNumber[w]),
                    $"window {w}: CN = round(2 * 2^log2) (CNVkit _log2_ratio_to_absolute_pure)");
                Assert.That(segments[w].Chromosome, Is.EqualTo("chr1"), "the contig label is echoed");
            }

            Assert.That(result.ReferenceDepthUsed, Is.EqualTo(ReferenceDepth).Within(1e-9),
                "the log2 anchor the call used is reported to the caller");
            Assert.That(result.WindowsEvaluated, Is.EqualTo(4), "16 positions / window 4 = 4 full windows");
            Assert.That(result.WindowsNoCall, Is.Zero, "no window has zero depth");
        });
    }

    // M16 - a zero-depth window has log2(0) = -inf and is a no-call, not copy number 0 (CNVkit treats
    // unusable signal as a no-call; Evidence corner case 19).
    [Test]
    public void M16_ZeroDepthWindow_IsANoCallNotCopyNumberZero()
    {
        var result = AnnotationTools.DetectCnv(
            DepthTrack(100, 0), depthHandle: null, windowSize: CnvWindow, referenceDepth: ReferenceDepth);

        Assert.Multiple(() =>
        {
            Assert.That(result.Segments, Has.Count.EqualTo(1),
                "log2(0) is undefined, so the zero-depth window is not reported at all");
            Assert.That(result.Segments[0].Start, Is.Zero, "the reported segment is the first window");
            Assert.That(result.WindowsEvaluated, Is.EqualTo(2), "two full windows were evaluated");
            Assert.That(result.WindowsNoCall, Is.EqualTo(1), "the zero-depth window is counted as a no-call");
            Assert.That(result.Segments.Select(s => s.CopyNumber), Has.No.Member(0),
                "a no-call is never reported as copy number 0 (Evidence corner case 19)");
        });
    }

    // M17 / INV-16 - a trailing partial window is dropped: floor(len / w) windows (Yoon et al. 2009 count
    // reads in fixed-size windows, so every reported window has exactly w positions).
    [Test]
    public void M17_TrailingPartialWindowIsDropped()
    {
        var result = AnnotationTools.DetectCnv(
            Enumerable.Repeat(100, 10).ToArray(), depthHandle: null,
            windowSize: CnvWindow, referenceDepth: ReferenceDepth);

        Assert.Multiple(() =>
        {
            Assert.That(result.WindowsEvaluated, Is.EqualTo(2), "floor(10 / 4) = 2 full windows");
            Assert.That(result.Segments, Has.Count.EqualTo(2), "the trailing 2 positions are not a window");
            Assert.That(result.Segments[^1].End, Is.EqualTo(7),
                "the last reported window is [4, 7]; positions 8 and 9 are dropped");
        });
    }

    // M18 / INV-17 - scale invariance: log2(k*d / k*r) = log2(d/r), so multiplying every depth AND the
    // reference by the same positive k leaves every copy-number call unchanged (an algebraic consequence
    // of CNVkit's n = r*2^v).
    [Test]
    public void M18_ScalingDepthAndReferenceByTheSameFactor_LeavesTheCallsUnchanged()
    {
        const int k = 7;
        var plain = AnnotationTools.DetectCnv(
            DepthTrack(100, 50, 150, 200), depthHandle: null, windowSize: CnvWindow, referenceDepth: ReferenceDepth);
        var scaled = AnnotationTools.DetectCnv(
            DepthTrack(100 * k, 50 * k, 150 * k, 200 * k), depthHandle: null,
            windowSize: CnvWindow, referenceDepth: ReferenceDepth * k);

        Assert.Multiple(() =>
        {
            Assert.That(scaled.Segments.Select(s => s.CopyNumber),
                Is.EqualTo(plain.Segments.Select(s => s.CopyNumber)),
                "INV-17: log2(k*d / k*r) = log2(d/r)");
            for (int w = 0; w < plain.Segments.Count; w++)
            {
                Assert.That(scaled.Segments[w].LogRatio, Is.EqualTo(plain.Segments[w].LogRatio).Within(1e-12),
                    $"window {w}: the log2 ratio is scale invariant");
            }
        });
    }

    #endregion

    #region find_breakpoints / refine_breakpoint

    private static SplitReadDto Junction(string readId, int position, string clipSide, string chromosome = "chr1") =>
        new(readId, chromosome, position - 20, position, 20, "ACGTACGTACGTACGTACGT") { ClipSide = clipSide };

    // M19 - junctions within the ClipCrop tolerance are one breakpoint, reported at the rounded mean of
    // the member junctions with the supporting-read count as its quality (SoftSearch support).
    [Test]
    public void M19_JunctionsWithinTheTolerance_AreOneBreakpoint()
    {
        var result = AnnotationTools.FindBreakpoints(
            new[] { Junction("a", 1000, "Right"), Junction("b", 1002, "Right"), Junction("c", 1004, "Right") },
            clusterTolerance: 5, minSupport: 2);

        Assert.That(result.Breakpoints, Has.Count.EqualTo(1),
            "ClipCrop: clipped breakpoints are \"clustered within 5-base differences\"");
        Assert.Multiple(() =>
        {
            Assert.That(result.Breakpoints[0].Position1, Is.EqualTo(1002),
                "the coordinate is the rounded mean of the member junctions: (1000 + 1002 + 1004) / 3 = 1002");
            Assert.That(result.Breakpoints[0].SupportingReads, Is.EqualTo(3), "three clipped reads support it");
            Assert.That(result.Breakpoints[0].Quality, Is.EqualTo(3.0),
                "quality is the number of supporting reads (no probability model is defined for clip counts)");
        });
    }

    // M20 - a gap beyond the tolerance splits the cluster (ClipCrop 5-base window). The second cluster's
    // mean is the half-integer 1100.5; ASSUMPTION A-2 of the TestSpec: no source fixes the tie, so the
    // test pins Math.Round's banker's rounding with the reason stated.
    [Test]
    public void M20_GapBeyondTheTolerance_SplitsTheCluster()
    {
        var result = AnnotationTools.FindBreakpoints(
            new[]
            {
                Junction("a", 1000, "Right"), Junction("b", 1002, "Right"),
                Junction("c", 1100, "Right"), Junction("d", 1101, "Right"),
            },
            clusterTolerance: 5, minSupport: 2);

        Assert.That(result.Breakpoints, Has.Count.EqualTo(2),
            "1002 -> 1100 is a 98-base gap, far beyond the 5-base ClipCrop window");
        Assert.Multiple(() =>
        {
            Assert.That(result.Breakpoints[0].Position1, Is.EqualTo(1001),
                "(1000 + 1002) / 2 = 1001");
            Assert.That(result.Breakpoints[1].Position1, Is.EqualTo(1100),
                "ASSUMPTION A-2: the mean of {1100, 1101} is the half-integer 1100.5 and no source fixes " +
                "the summary statistic's tie (the member's own remark says \"the sources fix the junction " +
                "and the window, not the summary statistic\"); Math.Round's banker's rounding gives 1100");
        });
    }

    // M21 / INV-18 - left- and right-clipped reads are never combined (SoftSearch: reads are "combined if
    // the left/right orientation is in the same direction"; ClipCrop L-/R-breakpoints), so two reads 1 base
    // apart on opposite sides are two clusters of one read each and neither meets minSupport = 2.
    [Test]
    public void M21_OppositeClipSides_AreNeverCombined()
    {
        var result = AnnotationTools.FindBreakpoints(
            new[] { Junction("left", 1000, "Left"), Junction("right", 1001, "Right") },
            clusterTolerance: 5, minSupport: 2);

        Assert.That(result.Breakpoints, Is.Empty,
            "SoftSearch / ClipCrop: a left clip and a right clip support different breakpoints and are " +
            "never averaged together, so neither side reaches the minimum support of 2");
    }

    // M22 / INV-19 - refine_breakpoint returns a position inside the region, or null when no split read
    // supports it; it never returns a position outside the region.
    [Test]
    public void M22_RefineBreakpoint_PicksInsideTheRegionOrReturnsNull()
    {
        var reads = new[]
        {
            Junction("a", 1000, "Right"), Junction("b", 1002, "Right"),
            Junction("c", 1100, "Right"), Junction("d", 1101, "Right"),
        };

        var inside = AnnotationTools.RefineBreakpoint("chr1", 990, 1010, reads, clusterTolerance: 5);
        var outside = AnnotationTools.RefineBreakpoint("chr1", 2000, 2010, reads, clusterTolerance: 5);

        Assert.Multiple(() =>
        {
            Assert.That(inside.Position, Is.EqualTo(1001),
                "only the junctions 1000 and 1002 lie in [990, 1010]; they are equally frequent, so the " +
                "refined junction is their rounded mean (SoftSearch: the breakpoint is where clipped reads " +
                "accumulate)");
            Assert.That(inside.Position, Is.InRange(990, 1010), "INV-19: never a position outside the region");
            Assert.That(outside.Position, Is.Null,
                "INV-19: no split read supports [2000, 2010], so the result is null, not a position");
        });
    }

    #endregion

    #region Binding and schema (M51, M53, M54, M56 for this server's five tools)

    private static readonly string[] GapToolNames =
        { "detect_svs", "classify_sv", "detect_cnv", "find_breakpoints", "refine_breakpoint" };

    private static MethodInfo ToolMethod(string toolName) =>
        typeof(AnnotationTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()?.Name == toolName);

    // M51 - the gold-standard binding shape of docs/mcp/MCP_STATUS.md: explicit Name, non-empty Title,
    // ReadOnly = true (MCP ToolAnnotations readOnlyHint defaults to false, so it must be stated), a
    // non-empty [Description] on the tool and on every parameter.
    [TestCaseSource(nameof(GapToolNames))]
    public void M51_ToolSchemaIsGoldStandard(string toolName)
    {
        var method = ToolMethod(toolName);
        var attribute = method.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()!;

        Assert.Multiple(() =>
        {
            Assert.That(attribute.Name, Is.EqualTo(toolName), "explicit tool name");
            Assert.That(attribute.Title, Is.Not.Null.And.Not.Empty, "non-empty Title");
            Assert.That(attribute.ReadOnly, Is.True,
                "none of the thirteen tools of MCP-GAP-001 writes anything (Evidence DEC-5b)");
            Assert.That(method.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()?.Description,
                Is.Not.Null.And.Not.Empty, "non-empty tool description");
            foreach (var parameter in method.GetParameters())
            {
                Assert.That(parameter.GetCustomAttribute<System.ComponentModel.DescriptionAttribute>()?.Description,
                    Is.Not.Null.And.Not.Empty, $"{toolName}.{parameter.Name} must carry a [Description]");
            }
        });
    }

    // M53 / INV-3 - pure delegation: the tool's result equals a direct call to the delegate member on the
    // same input, field for field, unreordered and unrounded.
    [Test]
    public void M53_ResultsEqualADirectCallToTheDelegateMember()
    {
        var pairs = DeletionJunction(6);
        var reads = new[] { Junction("a", 1000, "Right"), Junction("b", 1002, "Right") };

        var toolSvs = AnnotationTools.DetectSvs(
            pairs, MeanInsert, InsertSd, CutoffSd, clusterDistance: 500, minSupport: 2, minScore: -1,
            readLength: 0, coveredReferenceLength: 3_000_000).Variants;
        var memberSvs = StructuralVariantAnalyzer.DetectSVs(
            pairs.Select(p => (p.ReadId, p.Chr1, p.Pos1, p.Strand1, p.Chr2, p.Pos2, p.Strand2, p.InsertSize)),
            MeanInsert, InsertSd, CutoffSd, 500, 2, -1, 0, 3_000_000).ToList();

        var toolCnv = AnnotationTools.DetectCnv(
            DepthTrack(100, 50, 150, 200), depthHandle: null, windowSize: CnvWindow,
            referenceDepth: ReferenceDepth).Segments;
        var memberCnv = StructuralVariantAnalyzer.DetectCNV(
            DepthTrack(100, 50, 150, 200), CnvWindow, ReferenceDepth).ToList();

        var toolBreakpoints = AnnotationTools.FindBreakpoints(reads, 5, 2).Breakpoints;
        var memberBreakpoints = StructuralVariantAnalyzer.FindBreakpoints(
            reads.Select(r => new StructuralVariantAnalyzer.SplitRead(
                r.ReadId, r.Chromosome, r.PrimaryPosition, r.SupplementaryPosition, r.ClipLength, r.ClippedSequence)
            { ClipSide = Enum.Parse<StructuralVariantAnalyzer.ClipSide>(r.ClipSide) }), 5, 2).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(toolSvs.Select(v => (v.Id, v.Chromosome, v.Start, v.End, v.Type, v.Length, v.Quality, v.SupportingReads)),
                Is.EqualTo(memberSvs.Select(v => (v.Id, v.Chromosome, v.Start, v.End, v.Type.ToString(), v.Length, v.Quality, v.SupportingReads))),
                "INV-3: detect_svs re-derives nothing");
            Assert.That(toolCnv.Select(s => (s.Chromosome, s.Start, s.End, s.LogRatio, s.CopyNumber, s.ProbeCount)),
                Is.EqualTo(memberCnv.Select(s => (s.Chromosome, s.Start, s.End, s.LogRatio, s.CopyNumber, s.ProbeCount))),
                "INV-3: detect_cnv re-derives nothing (the three reporting fields are checked separately)");
            Assert.That(toolBreakpoints.Select(b => (b.Chromosome1, b.Position1, b.Strand1, b.SupportingReads, b.Quality)),
                Is.EqualTo(memberBreakpoints.Select(b => (b.Chromosome1, b.Position1, b.Strand1, b.SupportingReads, b.Quality))),
                "INV-3: find_breakpoints re-derives nothing");
            Assert.That(AnnotationTools.ClassifySv(Pair("rf", '-', '+', MeanInsert), MeanInsert, InsertSd, CutoffSd).SvType,
                Is.EqualTo(StructuralVariantAnalyzer.ClassifySV(
                    new StructuralVariantAnalyzer.ReadPairSignature("rf", "chr1", 1000, '-', "chr1", 1400, '+', MeanInsert, true),
                    MeanInsert, InsertSd, CutoffSd).ToString()),
                "INV-3: classify_sv echoes the member's enum name");
        });
    }

    // M54 / INV-4 - a null required argument is refused before the delegate is entered, and an
    // out-of-range numeric argument is an ArgumentOutOfRangeException.
    [Test]
    public void M54_NullAndOutOfRangeArgumentsAreRefusedBeforeDelegation()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => AnnotationTools.DetectSvs(null!), Throws.ArgumentNullException);
            Assert.That(() => AnnotationTools.ClassifySv(null!), Throws.ArgumentNullException);
            Assert.That(() => AnnotationTools.FindBreakpoints(null!), Throws.ArgumentNullException);
            Assert.That(() => AnnotationTools.RefineBreakpoint("chr1", 0, 10, null!), Throws.ArgumentNullException);
            Assert.That(() => AnnotationTools.DetectCnv(null, null), Throws.ArgumentException,
                "neither the inline depth track nor a workspace handle was given");
            Assert.That(() => AnnotationTools.DetectCnv(new[] { 1, 2, 3, 4 }, null, windowSize: 0),
                Throws.InstanceOf<ArgumentOutOfRangeException>(), "a window size must be positive");
            Assert.That(() => AnnotationTools.DetectCnv(new[] { 1, 2, 3, 4 }, null, referenceDepth: -1),
                Throws.InstanceOf<ArgumentOutOfRangeException>(), "a reference depth must be positive");
        });
    }

    // S14 / Evidence DEC-10 - the depth track may be passed as a workspace handle (MCP-WORKSPACE-001)
    // instead of inline, with the same result on the same numbers; a handle outside the root is refused.
    // S15 - the inline form is capped and the cap is stated with the handle alternative.
    [Test]
    [NonParallelizable]
    public void S14_S15_WorkspaceHandleFormMatchesTheInlineForm_AndTheInlineCapIsStated()
    {
        string root = Path.Combine(TestContext.CurrentContext.TestDirectory, "mcp-gap-001-annotation-workspace");
        Directory.CreateDirectory(root);
        string previous = Environment.GetEnvironmentVariable("SEQERON_WORKSPACE_ROOT") ?? "";
        try
        {
            var track = DepthTrack(100, 50, 150, 200);
            File.WriteAllText(Path.Combine(root, "depth.txt"), string.Join('\n', track));
            Environment.SetEnvironmentVariable("SEQERON_WORKSPACE_ROOT", root);

            var viaHandle = AnnotationTools.DetectCnv(
                null, "depth.txt", windowSize: CnvWindow, referenceDepth: ReferenceDepth);
            var inline = AnnotationTools.DetectCnv(
                track, null, windowSize: CnvWindow, referenceDepth: ReferenceDepth);

            Assert.Multiple(() =>
            {
                Assert.That(viaHandle.Segments.Select(s => s.CopyNumber),
                    Is.EqualTo(inline.Segments.Select(s => s.CopyNumber)),
                    "the handle form reads the same numbers, so it makes the same calls");
                Assert.That(() => AnnotationTools.DetectCnv(null, "../escape.txt"), Throws.ArgumentException,
                    "a handle outside the root is refused by the workspace helper (path containment)");

                var thrown = Assert.Throws<ArgumentException>(() => AnnotationTools.DetectCnv(
                    new int[AnnotationTools.MaxInlineDepthPositions + 1], null))!;
                Assert.That(thrown.Message, Does.Contain(AnnotationTools.MaxInlineDepthPositions.ToString()),
                    "the message names the cap");
                Assert.That(thrown.Message, Does.Contain("handle").IgnoreCase,
                    "the message names the workspace-handle alternative (Evidence DEC-10)");
            });
        }
        finally
        {
            Environment.SetEnvironmentVariable("SEQERON_WORKSPACE_ROOT", previous.Length == 0 ? null : previous);
            Directory.Delete(root, recursive: true);
        }
    }

    // M56 / INV-27 - nothing a result carries is an absolute file-system path or an identity.
    [Test]
    public void M56_NoResultFieldLeaksAPathOrAnIdentity()
    {
        var cnv = AnnotationTools.DetectCnv(
            DepthTrack(100, 50), depthHandle: null, windowSize: CnvWindow, referenceDepth: ReferenceDepth);
        var breakpoints = AnnotationTools.FindBreakpoints(
            new[] { Junction("a", 1000, "Right"), Junction("b", 1002, "Right") }, 5, 2);

        string serialized = string.Join(
            "|",
            cnv.Segments.Select(s => s.Chromosome).Concat(breakpoints.Breakpoints.Select(b => b.Chromosome1)));

        Assert.Multiple(() =>
        {
            Assert.That(serialized, Does.Not.Contain("/home/"), "INV-27: no absolute path in a result");
            Assert.That(serialized, Does.Not.Contain("@"), "INV-27: no e-mail-shaped string in a result");
        });
    }

    #endregion

    /// <summary>The default value the delegate member itself declares for a parameter (Evidence L-4: the
    /// binding must not shadow the validated library's own constant).</summary>
    private static T MemberDefault<T>(string memberName, string parameterName)
    {
        var overloads = typeof(StructuralVariantAnalyzer)
            .GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Where(m => m.Name == memberName && m.GetParameters().Any(p => p.Name == parameterName));
        var parameter = overloads
            .SelectMany(m => m.GetParameters())
            .First(p => p.Name == parameterName);
        return (T)parameter.DefaultValue!;
    }
}

/// <summary>
/// M52 / INV-28 for the five SV entry-point tools: <c>docs/mcp/tools/annotation/&lt;tool&gt;.md</c> and
/// <c>.mcp.json</c> exist and agree with the binding.
/// </summary>
[TestFixture]
public sealed class StructuralVariantEntryPointToolDocsTests : Seqeron.Mcp.Tests.Contracts.GapToolDocsContractTestsBase
{
    protected override Type ToolsType => typeof(AnnotationTools);

    protected override string DocsFolder => "annotation";

    protected override string[] DocumentedGapTools { get; } =
        { "detect_svs", "classify_sv", "detect_cnv", "find_breakpoints", "refine_breakpoint" };
}
