using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;
using SVType = Seqeron.Genomics.Annotation.StructuralVariantAnalyzer.SVType;
using StructuralVariant = Seqeron.Genomics.Annotation.StructuralVariantAnalyzer.StructuralVariant;
using ReadPairSignature = Seqeron.Genomics.Annotation.StructuralVariantAnalyzer.ReadPairSignature;
using SplitRead = Seqeron.Genomics.Annotation.StructuralVariantAnalyzer.SplitRead;
using CopyNumberSegment = Seqeron.Genomics.Annotation.StructuralVariantAnalyzer.CopyNumberSegment;

using ConsequenceType = Seqeron.Genomics.Annotation.VariantAnnotator.ConsequenceType;

namespace Seqeron.Genomics.Tests.Mutation;

/// <summary>
/// SV-DETECT/BREAKPOINT/CNV-001 mutation killers: exact-value / boundary tests for the deterministic
/// SV helpers the canonical fixtures only smoke-tested — PEM signature classification (Medvedev 2009),
/// SAM CIGAR soft-clip parsing + aligned-length, reciprocal-overlap merging, quality/support filtering,
/// read-depth CNV calling from segments, gene/exon annotation + impact, VAF genotyping, and breakpoint
/// microhomology.
/// </summary>
[TestFixture]
public class StructuralVariantAnalyzerMutationTests
{
    private const double Tol = 1e-9;

    #region ClassifySV — PEM signatures (Medvedev et al. 2009)

    private static ReadPairSignature Pair(string chr1, string chr2, char s1, char s2, int insertSize)
        => new("r", chr1, 1000, s1, chr2, 2000, s2, insertSize, true);

    [Test]
    public void ClassifySV_InterchromosomalIsTranslocation()
        => Assert.That(ClassifySV(Pair("chr1", "chr2", '+', '-', 400)), Is.EqualTo(SVType.Translocation));

    [Test]
    public void ClassifySV_SameStrandIsInversion()
        => Assert.That(ClassifySV(Pair("chr1", "chr1", '+', '+', 400)), Is.EqualTo(SVType.Inversion));

    [Test]
    public void ClassifySV_ReverseForwardIsDuplication()
        => Assert.That(ClassifySV(Pair("chr1", "chr1", '-', '+', 400)), Is.EqualTo(SVType.Duplication));

    // FR mates (concordant orientation), default bounds = 400 ± 3·50 = [250, 550].
    [TestCase(600, SVType.Deletion)]              // span > upper ⇒ deletion
    [TestCase(200, SVType.Insertion)]             // span < lower ⇒ insertion
    [TestCase(551, SVType.Deletion)]              // just above upper
    [TestCase(550, SVType.ComplexRearrangement)]  // == upper ⇒ NOT deletion (kills > → >=)
    [TestCase(250, SVType.ComplexRearrangement)]  // == lower ⇒ NOT insertion (kills < → <=)
    [TestCase(300, SVType.ComplexRearrangement)]  // inside ⇒ complex (kills upper→lower / cutoff/sd mutants)
    [TestCase(400, SVType.ComplexRearrangement)]  // inside (kills lower→expected+cutoff·sd)
    [TestCase(500, SVType.ComplexRearrangement)]  // inside (kills upper→cutoff/sd)
    public void ClassifySV_ForwardReverseSpanThresholds(int insertSize, SVType expected)
        => Assert.That(ClassifySV(Pair("chr1", "chr1", '+', '-', insertSize)), Is.EqualTo(expected));

    #endregion

    #region GenotypeSV — SVTyper bayes_gt (values computed with hall-lab/svtyper statistics.py)

    [TestCase(20, 1, 100, "0/0", 33.0)]
    [TestCase(1, 30, 31, "1/1", 69.0)]
    [TestCase(5, 5, 10, "0/1", 22.0)]
    [TestCase(7, 3, 10, "0/1", 41.0)]
    [TestCase(3, 7, 10, "0/1", 3.0)]
    [TestCase(8, 2, 10, "0/1", 29.0)]
    [TestCase(90, 10, 100, "0/0", 0.0)]   // near tie 0/0 vs 0/1
    [TestCase(10, 90, 100, "1/1", 159.0)]
    [TestCase(0, 200, 200, "1/1", 200.0)] // GQ capped at 200
    public void GenotypeSV_VafThresholds(int refReads, int altReads, int total, string gt, double q)
    {
        var sv = MakeSV("SV1", "chr1", 100, 200, SVType.Deletion, 100, 60, 5);
        var (genotype, quality) = GenotypeSV(sv, refReads, altReads, total);
        Assert.That(genotype, Is.EqualTo(gt));
        Assert.That(quality, Is.EqualTo(q).Within(Tol));
    }

    [Test]
    public void GenotypeSV_DuplicationUsesItsOwnAlleleModel()
    {
        var dup = MakeSV("SV1", "chr1", 100, 200, SVType.Duplication, 100, 60, 5);
        var (genotype, quality) = GenotypeSV(dup, 8, 2, 10);
        Assert.That(genotype, Is.EqualTo("0/1"));
        Assert.That(quality, Is.EqualTo(1));
    }

    [Test]
    public void GenotypeSV_NoReadsIsNoCall()
    {
        // SVTyper: "./." only without ref/alt evidence, whatever the depth.
        var sv = MakeSV("SV1", "chr1", 100, 200, SVType.Deletion, 100, 60, 5);
        var (genotype, quality) = GenotypeSV(sv, 0, 0, 10);
        Assert.That(genotype, Is.EqualTo("./."));
        Assert.That(quality, Is.EqualTo(0).Within(Tol));
        Assert.That(GenotypeSV(sv, 5, 5, 0).Genotype, Is.EqualTo("0/1"));
    }

    #endregion

    #region FilterSVs — inclusive quality/support/length boundaries

    [Test]
    public void FilterSVs_KeepsVariantsExactlyAtEachBoundary()
    {
        var svs = new[]
        {
            MakeSV("Q",   "chr1", 0, 100, SVType.Deletion, 100, 20, 5),           // quality == minQuality (20)
            MakeSV("S",   "chr1", 0, 100, SVType.Deletion, 100, 50, 2),           // support == minSupport (2)
            MakeSV("L",   "chr1", 0, 100, SVType.Deletion, 50, 50, 5),            // length == minLength (50)
            MakeSV("MAX", "chr1", 0, 100, SVType.Deletion, 100_000_000, 50, 5),   // length == maxLength
            MakeSV("LowQ","chr1", 0, 100, SVType.Deletion, 100, 19, 5),           // quality below min ⇒ dropped
        };
        var kept = FilterSVs(svs, minQuality: 20, minSupport: 2).Select(v => v.Id).ToList();
        Assert.That(kept, Is.EquivalentTo(new[] { "Q", "S", "L", "MAX" }));
    }

    #endregion

    #region FindSplitReads / CIGAR parsing

    [Test]
    public void FindSplitReads_LeftSoftClipUsesPrimaryPositionAndPrefixSequence()
    {
        string seq = new string('C', 30) + new string('A', 70);
        var sr = FindSplitReads(new[] { ("r1", "chr1", 100, "30S70M", seq) }).Single();
        Assert.That(sr.ClipLength, Is.EqualTo(30));
        Assert.That(sr.SupplementaryPosition, Is.EqualTo(100));          // left clip ⇒ supp = primary
        Assert.That(sr.ClippedSequence, Is.EqualTo(new string('C', 30))); // prefix (kills isLeft pos==0 mutant)
    }

    [Test]
    public void FindSplitReads_RightSoftClipUsesAlignedEndAndSuffixSequence()
    {
        string seq = new string('A', 70) + new string('G', 30);
        var sr = FindSplitReads(new[] { ("r2", "chr1", 100, "70M30S", seq) }).Single();
        Assert.That(sr.ClipLength, Is.EqualTo(30));
        Assert.That(sr.SupplementaryPosition, Is.EqualTo(170));          // 100 + aligned(70)
        Assert.That(sr.ClippedSequence, Is.EqualTo(new string('G', 30))); // suffix
    }

    [TestCase("50M10D30S", 160)] // aligned = 50 + 10 (D consumes reference)
    [TestCase("50M10N30S", 160)] // aligned = 50 + 10 (N consumes reference)
    public void FindSplitReads_DeletionAndSkipConsumeReferenceInAlignedLength(string cigar, int suppPos)
    {
        string seq = new string('A', 50) + new string('G', 30);
        var sr = FindSplitReads(new[] { ("r", "chr1", 100, cigar, seq) }).Single();
        Assert.That(sr.SupplementaryPosition, Is.EqualTo(suppPos));
    }

    [Test]
    public void FindSplitReads_ClipExactlyAtMinLengthIsReported()
    {
        string seq = new string('C', 20) + new string('A', 80);
        var reads = FindSplitReads(new[] { ("r", "chr1", 100, "20S80M", seq) }, minClipLength: 20).ToList();
        Assert.That(reads, Has.Count.EqualTo(1)); // 20 >= 20 (kills >= → >)
    }

    [Test]
    public void FindSplitReads_ClipBelowMinLengthIsDropped()
    {
        string seq = new string('C', 19) + new string('A', 81);
        Assert.That(FindSplitReads(new[] { ("r", "chr1", 100, "19S81M", seq) }, minClipLength: 20), Is.Empty);
    }

    #endregion

    #region MergeOverlappingSVs / reciprocal overlap

    [Test]
    public void MergeOverlappingSVs_MergesAtExactlyHalfReciprocalOverlap()
    {
        var a = MakeSV("A", "chr1", 100, 200, SVType.Deletion, 100, 60, 3, inserted: "AAA");
        var b = MakeSV("B", "chr1", 150, 249, SVType.Deletion, 100, 80, 4, inserted: "GGG");
        var a2 = a with { End = 199 };
        // closed intervals [100,199] and [150,249]: reciprocal overlap 50/100 = 0.5 == fraction ⇒ merge (kills >= → >).
        var merged = MergeOverlappingSVs(new[] { a2, b }, overlapFraction: 0.5).ToList();

        Assert.That(merged, Has.Count.EqualTo(1));
        Assert.That(merged[0].Start, Is.EqualTo(100));
        Assert.That(merged[0].End, Is.EqualTo(249));
        Assert.That(merged[0].Length, Is.EqualTo(150));            // closed union [100,249], sources are closed
        Assert.That(merged[0].SupportingReads, Is.EqualTo(7));     // 3 + 4
        Assert.That(merged[0].Quality, Is.EqualTo(80).Within(Tol)); // max(60,80)
        Assert.That(merged[0].InsertedSequence, Is.EqualTo("AAA")); // current ?? next (kills coalescing mutants)
    }

    [Test]
    public void MergeOverlappingSVs_DoesNotMergeBelowOverlapFraction()
    {
        var a = MakeSV("A", "chr1", 100, 200, SVType.Deletion, 100, 60, 3);
        var b = MakeSV("B", "chr1", 190, 290, SVType.Deletion, 100, 80, 4);
        // overlap = 10 / 100 = 0.1 < 0.5 ⇒ kept separate (kills overlapLen arithmetic mutants).
        Assert.That(MergeOverlappingSVs(new[] { a, b }, overlapFraction: 0.5).Count(), Is.EqualTo(2));
    }

    // A CNV call has closed coordinates (Length = End − Start + 1): merging it with itself keeps the length.
    [Test]
    public void MergeOverlappingSVs_CnvMergedWithItself_KeepsClosedLength()
    {
        var cnv = MakeSV("CNV1", "chr1", 100, 199, SVType.Deletion, 100, 5, 5);

        var merged = MergeOverlappingSVs(new[] { cnv, cnv }).Single();

        Assert.That((merged.Start, merged.End, merged.Length), Is.EqualTo((100, 199, 100)));
    }

    // SURVIVOR merge takes SVLEN from the median-start record; a paired-end size estimate is not the edge distance.
    [Test]
    public void MergeOverlappingSVs_PairedEndDeletions_KeepMedianRecordsSizeEstimate()
    {
        var calls = new[] { (100, 1000, 700), (120, 1010, 640), (140, 1020, 660) }
            .Select(c => MakeSV("D" + c.Item1, "chr1", c.Item1, c.Item2, SVType.Deletion, c.Item3, 60, 3)
                with { SizeEstimate = c.Item3 });

        var merged = MergeOverlappingSVs(calls).Single();

        Assert.That((merged.Start, merged.End, merged.Length, merged.SizeEstimate, merged.Id),
            Is.EqualTo((100, 1020, 640, (int?)640, "D100")));
    }

    [Test]
    public void MergeOverlappingSVs_Insertions_KeepMedianRecordsLength()
    {
        var merged = MergeOverlappingSVs(new[]
        {
            MakeSV("A", "chr1", 100, 110, SVType.Insertion, 300, 60, 3),
            MakeSV("B", "chr1", 100, 111, SVType.Insertion, 250, 60, 3),
            MakeSV("C", "chr1", 101, 111, SVType.Insertion, 200, 60, 3),
        }).Single();

        Assert.That(merged.Length, Is.EqualTo(250));
    }

    // One adjacency, breakends listed in either order (VCF 4.3 mate breakends).
    [Test]
    public void MergeOverlappingSVs_TranslocationBreakendOrderIsIgnored()
    {
        var ab = MakeSV("AB", "chr1", 1000, 5000, SVType.Translocation, 0, 60, 3) with { Chromosome2 = "chr2" };
        var ba = MakeSV("BA", "chr2", 5010, 1010, SVType.Translocation, 0, 80, 4) with { Chromosome2 = "chr1" };

        var merged = MergeOverlappingSVs(new[] { ab, ba }).Single();
        var reversedSeed = MergeOverlappingSVs(new[] { ba }).Single();

        Assert.Multiple(() =>
        {
            Assert.That((merged.Chromosome, merged.Start, merged.Chromosome2, merged.End),
                Is.EqualTo(("chr1", 1000, "chr2", 5000)));
            Assert.That((merged.SupportingReads, merged.Quality, merged.Length), Is.EqualTo((7, 80.0, 0)));
            Assert.That(reversedSeed, Is.EqualTo(ba)); // a single call is returned unchanged
        });
    }

    // bedtools: "-f must be in the range (0.0, 1.0]" (ContextIntersect.cpp).
    [TestCase(double.NaN)]
    [TestCase(0.0)]
    [TestCase(-0.1)]
    [TestCase(1.0001)]
    public void MergeOverlappingSVs_OverlapFractionOutsideRange_Throws(double fraction)
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => MergeOverlappingSVs(Array.Empty<StructuralVariant>(), overlapFraction: fraction));
    }

    [Test]
    public void MergeOverlappingSVs_FractionOne_MergesIdenticalOnly_NegativeDistanceThrows()
    {
        var a = MakeSV("A", "chr1", 100, 199, SVType.Deletion, 100, 60, 3);
        var b = MakeSV("B", "chr1", 100, 200, SVType.Deletion, 101, 60, 3);

        Assert.That(MergeOverlappingSVs(new[] { a, a }, overlapFraction: 1).Count(), Is.EqualTo(1));
        Assert.That(MergeOverlappingSVs(new[] { a, b }, overlapFraction: 1).Count(), Is.EqualTo(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => MergeOverlappingSVs(new[] { a }, maxBreakendDistance: -1));
    }

    #endregion

    #region IdentifyCNVs

    [Test]
    public void IdentifyCNVs_CallsLongNonDiploidSegmentsWithTypeLengthQuality()
    {
        var segments = new[]
        {
            Seg("chr1", 0, 20000, -1.0, 1),      // deletion, length 20001
            Seg("chr1", 0, 20000, 0.0, 2),       // diploid ⇒ skipped
            Seg("chr1", 5000, 25000, 0.585, 3),  // duplication, length 20001
            Seg("chr1", 5000, 12000, -1.0, 1),   // length 7001 < 10000 ⇒ skipped
        };
        var cnvs = IdentifyCNVs(segments, minLength: 10000).ToList();

        Assert.That(IdentifyCNVs(segments).Count(), Is.EqualTo(3)); // no size filter by default
        Assert.That(cnvs, Has.Count.EqualTo(2));
        var del = cnvs.Single(c => c.Type == SVType.Deletion);
        Assert.That(del.Length, Is.EqualTo(20001));        // closed interval End − Start + 1
        Assert.That(del.Quality, Is.EqualTo(del.SupportingReads)); // number of probes
        Assert.That(cnvs.Any(c => c.Type == SVType.Duplication), Is.True);
    }

    #endregion

    #region AnnotateSVs — gene/exon overlap + impact

    [Test]
    public void AnnotateSVs_FlagsAffectedExonsAndHighImpact()
    {
        var sv = MakeSV("SV1", "chr1", 150, 160, SVType.Deletion, 10, 60, 5);
        var genes = new (string, string, int, int, IReadOnlyList<(int, int)>)[]
        {
            ("g1", "chr1", 100, 200, new[] { (100, 120), (155, 165), (180, 200) }), // exon2 hit
            ("g2", "chr1", 300, 400, new[] { (300, 320) }),                          // no overlap
        };
        var ann = AnnotateSVs(new[] { sv }, genes).Single();

        Assert.That(ann.AffectedGenes, Is.EquivalentTo(new[] { "g1" }));      // g2 excluded (kills overlap boundary)
        Assert.That(ann.AffectedExons, Is.EquivalentTo(new[] { "g1:exon2" })); // 1-based index (kills i+1 → i-1)
        Assert.That(ann.FunctionalImpact, Is.EqualTo("HIGH"));                 // deletion hitting exon
        // 150-160 also removes the two intronic bases before exon2; VEP applies its splice predicates to sequence
        // variants only (Constants.pm variant_feature_class VariationFeature), so no splice term appears.
        Assert.That(ann.Consequences, Has.Member(ConsequenceType.FeatureTruncation)
            .And.No.Member(ConsequenceType.SpliceAcceptorVariant));
        Assert.That(ann.IsPathogenic, Is.False);                              // not assessed from overlap
    }

    [Test]
    public void AnnotateSVs_GeneOverlapWithoutExonIsModifierAndNotPathogenic()
    {
        var sv = MakeSV("SV2", "chr1", 150, 160, SVType.Deletion, 10, 60, 5);
        var genes = new (string, string, int, int, IReadOnlyList<(int, int)>)[]
        {
            ("g3", "chr1", 140, 400, new[] { (300, 320) }), // overlaps gene body, misses every exon
        };
        var ann = AnnotateSVs(new[] { sv }, genes).Single();
        Assert.That(ann.AffectedGenes, Is.EquivalentTo(new[] { "g3" }));
        Assert.That(ann.AffectedExons, Is.Empty);
        Assert.That(ann.FunctionalImpact, Is.EqualTo("MODIFIER"));
        Assert.That(ann.IsPathogenic, Is.False);
    }

    #endregion

    [TestCase(100, 500, SVType.Deletion, "HIGH", ConsequenceType.TranscriptAblation)]
    [TestCase(100, 500, SVType.Duplication, "HIGH", ConsequenceType.TranscriptAmplification)]
    [TestCase(215, 225, SVType.Duplication, "HIGH", ConsequenceType.FeatureElongation)]
    [TestCase(215, 225, SVType.Insertion, "HIGH", ConsequenceType.FeatureElongation)]
    [TestCase(215, 225, SVType.Inversion, "MODIFIER", ConsequenceType.NonCodingTranscriptExonVariant)]
    [TestCase(250, 260, SVType.Deletion, "MODIFIER", ConsequenceType.IntronVariant)]
    [TestCase(231, 232, SVType.Deletion, "MODIFIER", ConsequenceType.NonCodingTranscriptVariant)]
    [TestCase(298, 299, SVType.Deletion, "MODIFIER", ConsequenceType.NonCodingTranscriptVariant)]
    [TestCase(900, 999, SVType.Deletion, "MODIFIER", ConsequenceType.DownstreamGeneVariant)]
    [TestCase(150, 160, SVType.Deletion, "MODIFIER", ConsequenceType.UpstreamGeneVariant)]
    [TestCase(9000, 9100, SVType.Deletion, "MODIFIER", ConsequenceType.IntergenicVariant)]
    public void AnnotateSVs_AppliesVepConsequencePredicates(
        int start, int end, SVType type, string impact, ConsequenceType mostSevere)
    {
        var genes = new (string, string, int, int, IReadOnlyList<(int, int)>)[]
        {
            ("g", "chr1", 200, 400, new[] { (200, 230), (300, 400) }),
        };

        var ann = AnnotateSVs(new[] { MakeSV("S", "chr1", start, end, type, end - start, 60, 5) }, genes).Single();

        Assert.That(ann.FunctionalImpact, Is.EqualTo(impact));
        Assert.That(ann.Consequences[0], Is.EqualTo(mostSevere));
    }

    [Test]
    public void AnnotateSVs_TranslocationAnnotatesBothBreakends()
    {
        var genes = new (string, string, int, int, IReadOnlyList<(int, int)>)[]
        {
            ("a", "chr1", 100, 200, new[] { (100, 200) }),
            ("between", "chr1", 1000, 2000, new[] { (1000, 2000) }), // lies between the two coordinates
            ("b", "chr2", 4900, 5100, new[] { (4900, 5100) }),
        };
        var tra = MakeSV("T", "chr1", 150, 5000, SVType.Translocation, 0, 60, 5) with { Chromosome2 = "chr2" };

        var ann = AnnotateSVs(new[] { tra }, genes).Single();

        Assert.That(ann.AffectedGenes, Is.EqualTo(new[] { "a", "b" }));
        Assert.That(ann.FunctionalImpact, Is.EqualTo("HIGH"));
    }

    [Test]
    public void MergeOverlappingSVs_OtherTypeInBetweenDoesNotBlockMerging()
    {
        var merged = MergeOverlappingSVs(new[]
        {
            MakeSV("A", "chr1", 100, 1000, SVType.Deletion, 900, 60, 3),
            MakeSV("B", "chr1", 110, 1010, SVType.Duplication, 900, 60, 3),
            MakeSV("C", "chr1", 120, 1020, SVType.Deletion, 900, 60, 3),
        }).ToList();

        Assert.That(merged.Select(v => (v.Id, v.Start, v.End, v.SupportingReads)),
            Is.EqualTo(new[] { ("A", 100, 1020, 6), ("B", 110, 1010, 3) }));
    }

    [Test]
    public void MergeOverlappingSVs_RequiresReciprocalOverlap()
    {
        // The small call lies inside the large one (100 % of it, 1 % of the large one).
        var merged = MergeOverlappingSVs(new[]
        {
            MakeSV("big", "chr1", 0, 9999, SVType.Deletion, 9999, 60, 3),
            MakeSV("small", "chr1", 100, 199, SVType.Deletion, 99, 60, 3),
        });

        Assert.That(merged.Count(), Is.EqualTo(2));
    }

    [Test]
    public void MergeOverlappingSVs_TranslocationsByBreakendDistance()
    {
        StructuralVariant Tra(string id, int start, int end, string chr2) =>
            MakeSV(id, "chr1", start, end, SVType.Translocation, 0, 60, 3) with { Chromosome2 = chr2 };

        var merged = MergeOverlappingSVs(new[]
        {
            Tra("A", 1000, 90_000, "chr2"),
            Tra("B", 1500, 89_200, "chr2"),   // both breakends within 1000 bp
            Tra("C", 1600, 95_000, "chr2"),   // second breakend far away
            Tra("D", 1000, 90_000, "chr3"),   // other partner chromosome
        }).ToList();

        Assert.That(merged.Select(v => (v.Id, v.SupportingReads)),
            Is.EquivalentTo(new[] { ("A", 6), ("C", 3), ("D", 3) }));
    }

    [Test]
    public void FilterSVs_DoesNotApplyLengthBoundsToTranslocations()
    {
        var tra = MakeSV("T", "chr1", 10, 20, SVType.Translocation, 0, 60, 5) with { Chromosome2 = "chr2" };

        Assert.That(FilterSVs(new[] { tra }), Is.EqualTo(new[] { tra }));
    }

    #region FindMicrohomology + CreateBreakpoint quality

    [Test]
    public void FindMicrohomology_FindsSingleBaseHomology()
    {
        // Longest suffix of left == prefix of right is the single base "T" (kills len >= 1 → len > 1).
        var (length, seq) = FindMicrohomology("ACGT", "TGCA");
        Assert.That(length, Is.EqualTo(1));
        Assert.That(seq, Is.EqualTo("T"));
    }

    [Test]
    public void FindMicrohomology_EmptyFlankYieldsNone()
        => Assert.That(FindMicrohomology("", "ACGT"), Is.EqualTo((0, "")));

    [Test]
    public void FindBreakpoints_ClustersJunctionsWithMeanPositionAndQuality()
    {
        var reads = new[]
        {
            new SplitRead("r1", "chr1", 90, 1000, 25, "AAAA"),
            new SplitRead("r2", "chr1", 92, 1002, 25, "CCCC"),
        };
        var bp = FindBreakpoints(reads, clusterTolerance: 5, minSupport: 2).Single();
        Assert.That(bp.SupportingReads, Is.EqualTo(2));
        Assert.That(bp.Position1, Is.EqualTo(1001));                 // round(mean(1000,1002))
        Assert.That(bp.Quality, Is.EqualTo(2).Within(Tol));         // supporting reads (no sourced probability model)
    }

    #endregion

    private static StructuralVariant MakeSV(
        string id, string chr, int start, int end, SVType type, int length, double quality, int support,
        string? inserted = null)
        => new(id, chr, start, end, type, length, quality, support, inserted);

    private static CopyNumberSegment Seg(string chr, int start, int end, double logR, int cn)
        => new(chr, start, end, logR, cn, 0.5, 10);
}
