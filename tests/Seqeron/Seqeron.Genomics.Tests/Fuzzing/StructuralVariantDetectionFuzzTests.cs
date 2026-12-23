using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for paired-end-mapping structural-variant detection — SV-DETECT-001.
/// The unit under test is the find-discordant → cluster → classify pipeline in
/// src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs:
///   • <see cref="StructuralVariantAnalyzer.DetectSVs"/> — canonical entry point that
///     flags discordant read pairs, clusters nearby supporters and emits one
///     <see cref="StructuralVariantAnalyzer.StructuralVariant"/> per cluster meeting
///     the minimum read-pair support;
///   • <see cref="StructuralVariantAnalyzer.ClassifySV"/> — maps one read-pair PEM
///     signature to an <see cref="StructuralVariantAnalyzer.SVType"/>;
///   • <see cref="StructuralVariantAnalyzer.FindDiscordantPairs"/> — the μ ± c·σ span
///     cutoff and FR-orientation anomaly test (exercised via DetectSVs and directly).
///
/// SCOPE. This file is scoped strictly to SV-DETECT-001 — SV typing and calling from
/// paired-end *mapping signatures* (DEL/DUP/INV/INS/TRA, size, position). Split-read
/// breakpoint localization (SV-BREAKPOINT-001) and read-depth CNV calling
/// (SV-CNV-001) are SEPARATE units handled by their own fuzz fixtures and are not
/// exercised here.
///
/// ───────────────────────────────────────────────────────────────────────────
/// What fuzzing verifies
/// ───────────────────────────────────────────────────────────────────────────
/// Fuzzing feeds degenerate / boundary inputs to a unit and asserts that the code
/// NEVER fails in an undisciplined way: no hang, no nonsense output, no *unhandled*
/// runtime exception (e.g. an overflow on a MaxInt position/insert size, a Min/Max
/// over an empty cluster, a NaN/Infinity leaking into Quality/Length), and no silent
/// corruption of the support count or SV type. Every input must resolve to EITHER a
/// well-defined, theory-correct value OR a documented, intentional outcome
/// (ArgumentNullException for null readPairs). The headline boundaries for THIS unit
/// (checklist row 203: "identical genomes, overlapping SVs, empty") are:
///   • identical genomes → a donor with NO rearrangement maps as all-concordant FR
///     pairs inside μ ± c·σ ⇒ FindDiscordantPairs flags NONE ⇒ DetectSVs emits NO SV
///     (§2.2, §3.3, §6.1, INV-05);
///   • overlapping SVs → many discordant supporters within clusterDistance collapse to
///     ONE SV; supporters > clusterDistance apart split into separate SVs; the SV type
///     is the cluster representative's signature, support = cluster size (§4.1, INV-06);
///   • empty input → an empty, non-null result; no Min/Max-of-empty crash (§6.1);
///   • 0 / -1 / MaxInt positions & insert sizes → no overflow into a negative Length or
///     a mis-signed span comparison (Boundary Exploitation MaxInt; §2.2).
/// — docs/ADVANCED_TESTING_CHECKLIST.md §8 "Fuzzing".
///
/// ───────────────────────────────────────────────────────────────────────────
/// Unit: SV-DETECT-001 — SV detection from paired-end signatures (StructuralVar)
/// Checklist: docs/checklists/03_FUZZING.md, row 203.
/// Fuzz strategy exercised for THIS unit:
///   • BE = Boundary Exploitation — граничні значення: 0, -1, MaxInt, empty.
///     Targets (checklist row 203): "identical genomes, overlapping SVs, empty".
/// — docs/checklists/03_FUZZING.md §Description (strategy codes).
///
/// ───────────────────────────────────────────────────────────────────────────
/// The documented contract under test (SV_Detection.md)
/// (docs/algorithms/StructuralVar/SV_Detection.md)
/// ───────────────────────────────────────────────────────────────────────────
///   • discordant-by-span iff insert size strictly outside [μ−c·σ, μ+c·σ]; bounds are
///     inclusive ⇒ a span exactly on a bound is CONCORDANT      (§2.2, §6.1, INV-05)
///   • only FR (strand1 '+', strand2 '-') is concordant orientation; FF/RR and RF are
///     discordant                                               (§2.2 ¶ after table, §4.1[1])
///   • classification order (first match wins): chr1≠chr2 → Translocation; same-strand
///     → Inversion; RF ('-','+') → Duplication; FR & span>μ+c·σ → Deletion; FR &
///     span<μ−c·σ → Insertion; else → ComplexRearrangement      (§2.2, §4.2)
///   • inter-chromosomal precedence over orientation (ASM-02)   (§2.3, INV-01)
///   • DetectSVs emits an SV per cluster iff supporters ≥ minSupport (BreakDancer -r,
///     default 2)                                               (§3.1, §4.1[3], INV-06)
///   • BreakDancer call: Start/End = facing region edges, Length = |size estimate| (DEL/INS),
///     SupportingReads = pairs of the majority signature          (§3.2, §4)
///   • defaults: μ 400, σ 50, c 3, minSupport 2, score > 30, region length > 7  (§3.1)
///   • empty readPairs ⇒ empty result; null readPairs ⇒ ArgumentNullException (§3.3, §6.1)
///   • worked example: three FR pairs span 5000 (>550) same chr ⇒ ONE Deletion,
///     SupportingReads 3                                        (§7.1)
///
/// All randomness is LOCALLY seeded (new Random(seed)); no shared static Rng.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public sealed class StructuralVariantDetectionFuzzTests
{
    // Documented library/gate defaults (§3.1), mirrored locally so the test owns the
    // span bounds and the support gate independently of the source constants. With
    // μ=400, σ=50, c=3 the concordant span window is the inclusive [250, 550].
    private const int Mean = 400;            // expected insert size μ
    private const int Sd = 50;               // insert-size σ
    private const double Cutoff = 3.0;       // anomaly cutoff c (BreakDancer -c)
    private const int LowerBound = 250;      // μ − c·σ = 400 − 150
    private const int UpperBound = 550;      // μ + c·σ = 400 + 150
    private const int DefaultMinSupport = 2; // BreakDancer -r
    private const int DefaultClusterDistance = 500;

    // Builds a read-pair tuple in the documented field order
    // (ReadId, Chr1, Pos1, Strand1, Chr2, Pos2, Strand2, InsertSize) — §3.1.
    private static (string, string, int, char, string, int, char, int) Pair(
        string readId, string chr1, int pos1, char strand1,
        string chr2, int pos2, char strand2, int insertSize)
        => (readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize);

    // A concordant forward-reverse pair: same chromosome, '+'/'-', span IN [250,550].
    // This is what an *identical* (un-rearranged) donor genome maps as (§2.1, §2.2).
    private static (string, string, int, char, string, int, char, int) Concordant(
        string readId, string chrom, int pos, int span)
        => Pair(readId, chrom, pos, '+', chrom, pos + span, '-', span);

    // ── Well-formed-result assertion helper ──────────────────────────────────
    // Pins the documented structural invariants on EVERY accepted SV set, regardless
    // of input. This is what stops a fuzz test from rubber-stamping a green call:
    // support must equal a real cluster size ≥ the gate, Length/Quality must be finite
    // and non-negative, the type must be a defined enum member, and the SV count can
    // never exceed the input pair count (each pair joins at most one reported cluster).
    private static void AssertWellFormed(
        IReadOnlyList<StructuralVariant> svs, int inputPairCount, int minSupport)
    {
        svs.Count.Should().BeLessThanOrEqualTo(
            inputPairCount, "each pair joins at most one reported cluster (§4)");

        foreach (var sv in svs)
        {
            sv.SupportingReads.Should().BeGreaterThanOrEqualTo(
                minSupport, "every emitted SV passed the minimum-support gate (INV-06)");
            sv.SupportingReads.Should().BeGreaterThan(0, "a cluster has at least one member");

            sv.Length.Should().BeGreaterThanOrEqualTo(0, "Length is non-negative (§3.2)");
            Enum.IsDefined(sv.Type).Should().BeTrue("type is a defined SVType (§3.2)");

            double.IsNaN(sv.Quality).Should().BeFalse("quality is a finite score");
            double.IsInfinity(sv.Quality).Should().BeFalse("quality is a finite score");
        }
    }

    #region SV-DETECT-001 — Positive sanity (documented worked example)

    [Test]
    public void DetectSVs_DocumentedWorkedExample_OneDeletionSupportThree()
    {
        // Docs §7.1: three FR pairs on chr1, span 5000 > μ+c·σ = 550 ⇒ all three are
        // discordant deletion-signature pairs; their Position1 {1000,1010,1020} lie
        // within clusterDistance 500 ⇒ ONE cluster, classified Deletion (FR, span
        // larger). BreakDancer coordinates are the facing region edges: Start = last
        // left read 1020, End = first right read 6000; Length = mean span − μ = 4600.
        var pairs = new[]
        {
            Pair("r1", "chr1", 1000, '+', "chr1", 6000, '-', 5000),
            Pair("r2", "chr1", 1010, '+', "chr1", 6010, '-', 5000),
            Pair("r3", "chr1", 1020, '+', "chr1", 6020, '-', 5000),
        };

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff,
            clusterDistance: DefaultClusterDistance, minSupport: DefaultMinSupport).ToList();

        svs.Should().HaveCount(1, "three deletion-signature pairs within clusterDistance ⇒ one SV (§7.1)");
        svs[0].Type.Should().Be(SVType.Deletion, "same chr, FR, span 5000 > 550 ⇒ Deletion (§2.2)");
        svs[0].SupportingReads.Should().Be(3, "cluster size = 3 (§7.1, INV-06)");
        svs[0].Start.Should().Be(1020, "right edge of the left region (§3.2)");
        svs[0].End.Should().Be(6000, "left edge of the right region (§3.2)");
        svs[0].Length.Should().Be(4600, "size estimate 5000 − 400 (§3.2)");
        svs[0].Chromosome.Should().Be("chr1");
        AssertWellFormed(svs, inputPairCount: 3, minSupport: DefaultMinSupport);
    }

    [Test]
    public void ClassifySV_EachSignature_MapsToItsDocumentedType()
    {
        // Each PEM signature, hand-derived from §2.2 / §4.2, in classification order.
        // chr1 ≠ chr2 ⇒ Translocation (precedence over orientation, INV-01).
        ClassifySV(new ReadPairSignature("t", "chr1", 0, '+', "chr2", 0, '-', Mean, true),
            Mean, Sd, Cutoff).Should().Be(SVType.Translocation, "inter-chromosomal (§2.2, INV-01)");

        // Inter-chr AND same strand still ⇒ Translocation (ASM-02 precedence, M5).
        ClassifySV(new ReadPairSignature("t2", "chr1", 0, '+', "chr2", 0, '+', Mean, true),
            Mean, Sd, Cutoff).Should().Be(SVType.Translocation, "chr difference precedes orientation (ASM-02)");

        // Same chr, same strand (FF) ⇒ Inversion.
        ClassifySV(new ReadPairSignature("i", "chr1", 0, '+', "chr1", 0, '+', Mean, true),
            Mean, Sd, Cutoff).Should().Be(SVType.Inversion, "same-strand intra-chr ⇒ Inversion (§2.2)");

        // Same chr, RF (everted: '-','+') ⇒ Duplication.
        ClassifySV(new ReadPairSignature("d", "chr1", 0, '-', "chr1", 100, '+', Mean, true),
            Mean, Sd, Cutoff).Should().Be(SVType.Duplication, "RF everted ⇒ tandem Duplication (§2.2)");

        // Same chr, FR, span > 550 ⇒ Deletion.
        ClassifySV(new ReadPairSignature("del", "chr1", 0, '+', "chr1", 0, '-', 5000, true),
            Mean, Sd, Cutoff).Should().Be(SVType.Deletion, "FR span larger than insert ⇒ Deletion (§2.2)");

        // Same chr, FR, span < 250 ⇒ Insertion.
        ClassifySV(new ReadPairSignature("ins", "chr1", 0, '+', "chr1", 0, '-', 100, true),
            Mean, Sd, Cutoff).Should().Be(SVType.Insertion, "FR span smaller than insert ⇒ Insertion (§2.2)");
    }

    #endregion

    #region SV-DETECT-001 — BE boundary: identical genomes (no SVs called)

    [Test]
    public void FindDiscordantPairs_IdenticalGenome_AllConcordant_FlagsNone()
    {
        // "identical genomes" boundary: an un-rearranged donor maps as concordant FR
        // pairs whose span sits inside [250,550]. None is interchromosomal, none is
        // out-of-span, none is non-FR ⇒ FindDiscordantPairs flags ZERO (§2.2, INV-05).
        var rng = new Random(203_010);
        var pairs = Enumerable.Range(0, 50)
            .Select(i => Concordant($"c{i}", "chr1", pos: rng.Next(0, 100_000), span: rng.Next(LowerBound, UpperBound + 1)))
            .ToList();

        FindDiscordantPairs(pairs, Mean, Sd, Cutoff)
            .Should().BeEmpty("every pair is concordant FR within μ ± c·σ ⇒ no anomaly (§2.2, INV-05)");
    }

    [Test]
    public void DetectSVs_IdenticalGenome_CallsNoStructuralVariants()
    {
        // The same un-rearranged donor through the full pipeline ⇒ no discordant pairs
        // to cluster ⇒ NO SV emitted. This is the headline "identical genomes" case:
        // a variant caller must report nothing when the donor equals the reference
        // (§3.3 empty result of empty discordant set; §6.1).
        var pairs = Enumerable.Range(0, 30)
            .Select(i => Concordant($"c{i}", "chr1", pos: 1000 + i * 10, span: Mean))
            .ToList();

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff,
            clusterDistance: DefaultClusterDistance, minSupport: DefaultMinSupport).ToList();

        svs.Should().BeEmpty("an identical (un-rearranged) genome yields no discordant signatures ⇒ no SV");
        AssertWellFormed(svs, inputPairCount: pairs.Count, minSupport: DefaultMinSupport);
    }

    [Test]
    public void FindDiscordantPairs_SpanExactlyOnBounds_IsConcordant_OneBeyond_IsDiscordant()
    {
        // §6.1 / INV-05: the bound is inclusive — span exactly μ ± c·σ (250 or 550) is
        // concordant; one unit beyond (249 / 551) is discordant. This pins that an
        // identical-genome span sitting ON the boundary is NOT mis-flagged.
        FindDiscordantPairs(new[] { Concordant("lo", "chr1", 1000, LowerBound) }, Mean, Sd, Cutoff)
            .Should().BeEmpty("span = μ − c·σ = 250 is on the inclusive bound ⇒ concordant (INV-05)");
        FindDiscordantPairs(new[] { Concordant("hi", "chr1", 1000, UpperBound) }, Mean, Sd, Cutoff)
            .Should().BeEmpty("span = μ + c·σ = 550 is on the inclusive bound ⇒ concordant (INV-05)");

        FindDiscordantPairs(new[] { Concordant("below", "chr1", 1000, LowerBound - 1) }, Mean, Sd, Cutoff)
            .Should().ContainSingle("span 249 is strictly below the lower bound ⇒ discordant (INV-05)");
        FindDiscordantPairs(new[] { Concordant("above", "chr1", 1000, UpperBound + 1) }, Mean, Sd, Cutoff)
            .Should().ContainSingle("span 551 is strictly above the upper bound ⇒ discordant (INV-05)");
    }

    #endregion

    #region SV-DETECT-001 — BE boundary: overlapping SVs (clustering)

    [Test]
    public void DetectSVs_OverlappingDeletionSupporters_CollapseToOneSv()
    {
        // "overlapping SVs" boundary: several deletion-signature pairs whose breakpoints
        // overlap (all within clusterDistance 500) are evidence for ONE event, so they
        // collapse into a single Deletion with support = the count (§4.1 clustering,
        // INV-06). Independently computed: Pos1 {1000,1100,1200,1300} all ≤ 500 apart
        // pairwise-adjacent ⇒ one cluster of 4.
        var pairs = new[]
        {
            Pair("a", "chr1", 1000, '+', "chr1", 6000, '-', 5000),
            Pair("b", "chr1", 1100, '+', "chr1", 6100, '-', 5000),
            Pair("c", "chr1", 1200, '+', "chr1", 6200, '-', 5000),
            Pair("d", "chr1", 1300, '+', "chr1", 6300, '-', 5000),
        };

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff, clusterDistance: DefaultClusterDistance,
            minSupport: DefaultMinSupport, coveredReferenceLength: 1_000_000).ToList();

        svs.Should().HaveCount(1, "overlapping supporters within clusterDistance ⇒ one SV (§4.1)");
        svs[0].Type.Should().Be(SVType.Deletion);
        svs[0].SupportingReads.Should().Be(4, "all four overlapping pairs support one event (INV-06)");
        svs[0].Start.Should().Be(1300, "right edge of the left region (§3.2)");
        svs[0].End.Should().Be(6000, "left edge of the right region (§3.2)");
        AssertWellFormed(svs, inputPairCount: 4, minSupport: DefaultMinSupport);
    }

    [Test]
    public void DetectSVs_TwoDistantSvGroups_SplitIntoSeparateSvs()
    {
        // Two deletion-signature groups whose positions are FAR apart (gap ≫
        // clusterDistance) must NOT merge — they are two distinct events. Group A at
        // ~1000, group B at ~50000; the 49000 gap > 500 ⇒ two clusters, each support 2
        // (§4.1; the clustering split rule mirrors the breakpoint sibling).
        var pairs = new[]
        {
            Pair("a1", "chr1", 1000, '+', "chr1", 6000, '-', 5000),
            Pair("a2", "chr1", 1010, '+', "chr1", 6010, '-', 5000),
            Pair("b1", "chr1", 50000, '+', "chr1", 56000, '-', 6000),
            Pair("b2", "chr1", 50010, '+', "chr1", 56010, '-', 6000),
        };

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff,
            clusterDistance: DefaultClusterDistance, minSupport: DefaultMinSupport).ToList();

        svs.Should().HaveCount(2, "two groups beyond clusterDistance ⇒ two separate SVs (§4.1)");
        svs.Should().OnlyContain(sv => sv.Type == SVType.Deletion && sv.SupportingReads == 2);
        AssertWellFormed(svs, inputPairCount: 4, minSupport: DefaultMinSupport);
    }

    [Test]
    public void DetectSVs_OverlappingCluster_BelowMinSupport_EmitsNothing()
    {
        // A single overlapping pair (cluster size 1) is below the default minSupport 2
        // ⇒ NO SV, even though the pair is a valid deletion signature (INV-06 gate). The
        // support gate, not the signature, suppresses it.
        var pairs = new[] { Pair("solo", "chr1", 1000, '+', "chr1", 6000, '-', 5000) };

        DetectSVs(pairs, Mean, Sd, Cutoff, clusterDistance: DefaultClusterDistance, minSupport: DefaultMinSupport)
            .Should().BeEmpty("one deletion-signature pair is below minSupport 2 ⇒ no SV (INV-06)");

        // The same pair with minSupport relaxed to 1 IS reported — confirms the gate,
        // not the classification, was the cause. A single read makes a zero-length region,
        // so BreakDancer's -s minimum region length has to be lifted too.
        DetectSVs(pairs, Mean, Sd, Cutoff, clusterDistance: DefaultClusterDistance, minSupport: 1,
                minRegionLength: -1)
            .Should().ContainSingle().Which.Type.Should().Be(SVType.Deletion);
    }

    #endregion

    #region SV-DETECT-001 — BE boundary: empty / null input

    [Test]
    public void DetectSVs_EmptyInput_ReturnsEmptyNonNull()
    {
        // §6.1: no pairs to classify ⇒ empty result. The Min/Max-over-cluster hazard
        // must not surface — the empty-discordant short-circuit guards it.
        DetectSVs(Array.Empty<(string, string, int, char, string, int, char, int)>(),
                Mean, Sd, Cutoff, clusterDistance: DefaultClusterDistance, minSupport: DefaultMinSupport)
            .Should().NotBeNull().And.BeEmpty("empty readPairs ⇒ empty result (§6.1)");

        FindDiscordantPairs(Array.Empty<(string, string, int, char, string, int, char, int)>(), Mean, Sd, Cutoff)
            .Should().NotBeNull().And.BeEmpty("empty readPairs ⇒ no discordant pairs (§6.1)");
    }

    [Test]
    public void DetectSVs_NullInput_ThrowsArgumentNullException()
    {
        // §3.3: null readPairs ⇒ ArgumentNullException, thrown eagerly (the public
        // method validates before deferring to the iterator).
        Action detect = () => DetectSVs((IEnumerable<(string, string, int, char, string, int, char, int)>)null!, Mean, Sd, Cutoff);
        detect.Should().Throw<ArgumentNullException>();

        Action find = () => FindDiscordantPairs(null!, Mean, Sd, Cutoff).ToList();
        find.Should().Throw<ArgumentNullException>();
    }

    #endregion

    #region SV-DETECT-001 — BE boundary: extreme coordinates / insert sizes (0 / -1 / MaxInt)

    [Test]
    public void DetectSVs_ZeroAndNegativePositions_NoCrash_WellFormed()
    {
        // 0 / -1 positions (BE): coordinates at and below the origin must not break the
        // coordinate arithmetic. Two FR deletion-signature pairs at pos 0 and -10
        // (within clusterDistance) cluster into one Deletion with a non-negative Length.
        var pairs = new[]
        {
            Pair("z", "chr1", 0, '+', "chr1", 5000, '-', 5000),
            Pair("n", "chr1", -10, '+', "chr1", 4990, '-', 5000),
        };

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff,
            clusterDistance: DefaultClusterDistance, minSupport: DefaultMinSupport).ToList();

        svs.Should().HaveCount(1, "two overlapping deletion pairs near the origin ⇒ one SV");
        svs[0].Type.Should().Be(SVType.Deletion);
        svs[0].Start.Should().Be(0, "right edge of the left region (§3.2)");
        svs[0].End.Should().Be(4990, "left edge of the right region (§3.2)");
        AssertWellFormed(svs, inputPairCount: 2, minSupport: DefaultMinSupport);
    }

    [Test]
    public void ClassifySV_MaxIntInsertSize_ClassifiesAsDeletion_NoOverflow()
    {
        // MaxInt insert size (BE): an FR same-chr pair with span int.MaxValue is far
        // above the upper bound ⇒ Deletion. The span comparison is against a double
        // bound (no int overflow); assert the documented signature, not a throw (§2.2).
        var pair = new ReadPairSignature("big", "chr1", 0, '+', "chr1", 0, '-', int.MaxValue, true);
        ClassifySV(pair, Mean, Sd, Cutoff)
            .Should().Be(SVType.Deletion, "span int.MaxValue ≫ μ + c·σ ⇒ Deletion (§2.2)");
    }

    [Test]
    [CancelAfter(30_000)]
    public void DetectSVs_RandomizedBoundarySweep_NeverThrows_WellFormed()
    {
        // Randomized BE sweep. Each trial plants events far apart (1 Mb) whose call is known
        // independently — a cluster of k pairs, staggered by 10 bp, of one signature is reported
        // iff k ≥ minSupport (a lone mate is a zero-length region, discarded by -s 7) — among
        // concordant pairs, and adds isolated pairs with extreme coordinates and insert sizes,
        // which can never be called. The score filter is off (locked by the reference tests).
        var rng = new Random(203_777);
        SVType[] types = { SVType.Deletion, SVType.Insertion, SVType.Duplication, SVType.Inversion, SVType.Translocation };

        for (int trial = 0; trial < 2000; trial++)
        {
            int minSupport = rng.Next(1, 4);
            int clusterDistance = rng.Next(50, 800);
            var pairs = new List<(string, string, int, char, string, int, char, int)>();
            var expected = new List<(SVType Type, int Support)>();

            int events = rng.Next(0, 4);
            for (int e = 0; e < events; e++)
            {
                SVType type = types[rng.Next(types.Length)];
                int k = rng.Next(1, 5);
                for (int i = 0; i < k; i++)
                {
                    int p = (e + 1) * 1_000_000 + i * 10;
                    pairs.Add(type switch
                    {
                        SVType.Deletion => Pair($"e{e}_{i}", "chr1", p, '+', "chr1", p + 5000, '-', 5000),
                        SVType.Insertion => Pair($"e{e}_{i}", "chr1", p, '+', "chr1", p + 100, '-', 100),
                        SVType.Duplication => Pair($"e{e}_{i}", "chr1", p, '-', "chr1", p + 400, '+', 400),
                        SVType.Inversion => Pair($"e{e}_{i}", "chr1", p, '+', "chr1", p + 3000, '+', 3000),
                        _ => Pair($"e{e}_{i}", "chr1", p, '+', "chr9", p, '-', 0),
                    });
                }

                // A single read is reportable only if both mates fall into one region (mate distance
                // within the window), which then has a positive length of its own.
                bool oneRegionSingleton = k == 1
                    && ((type == SVType.Insertion && clusterDistance >= 100)
                        || (type == SVType.Duplication && clusterDistance >= 400));
                if (k >= minSupport && (k >= 2 || oneRegionSingleton))
                    expected.Add((type, k));
            }

            for (int i = rng.Next(0, 6); i > 0; i--)
                pairs.Add(Concordant($"c{i}", "chr2", rng.Next(0, 100_000), rng.Next(LowerBound, UpperBound + 1)));

            if (rng.Next(0, 2) == 0)
                pairs.Add(Pair("max", "chrX", int.MaxValue - 5, '+', "chrX", int.MaxValue, '-', int.MaxValue));
            if (rng.Next(0, 2) == 0)
                pairs.Add(Pair("min", "chrY", int.MinValue, '-', "chrY", -1, '-', int.MinValue));

            var shuffled = pairs.OrderBy(_ => rng.Next()).ToList();
            List<StructuralVariant> svs = null!;
            Action act = () => svs = DetectSVs(shuffled, Mean, Sd, Cutoff, clusterDistance: clusterDistance,
                minSupport: minSupport, minScore: -1).ToList();

            act.Should().NotThrow("trial {0}: extreme coordinates are valid input", trial);
            svs.Select(v => (v.Type, v.SupportingReads)).Should().BeEquivalentTo(expected, "trial {0}", trial);
            AssertWellFormed(svs, shuffled.Count, minSupport);
        }
    }

    #endregion
}
