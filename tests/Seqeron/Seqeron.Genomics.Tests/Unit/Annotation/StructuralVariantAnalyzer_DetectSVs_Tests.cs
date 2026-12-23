// SV-DETECT-001 — Structural Variant Detection (Paired-End Mapping signatures)
// Evidence: docs/Evidence/SV-DETECT-001-Evidence.md
// TestSpec: tests/TestSpecs/SV-DETECT-001.md
// Source: Medvedev P, Stanciu M, Brudno M (2009). Nat Methods 6(11s):S13-S20, doi:10.1038/nmeth.1374;
//         Chen K et al. (2009) BreakDancer, Nat Methods 6:677-681, doi:10.1038/nmeth.1363 (README -c/-r defaults);
//         FR proper-pair orientation (SAM FLAG 0x02 / BWA), cureffi.org.

using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class StructuralVariantAnalyzer_DetectSVs_Tests
{
    // Library parameters used throughout (Evidence dataset): mean 400, sd 50, cutoff c=3 => bounds [250, 550].
    private const int Mean = 400;
    private const int Sd = 50;
    private const double Cutoff = 3.0;

    private static ReadPairSignature Pair(
        string chr1, char strand1, string chr2, char strand2, int insertSize) =>
        new(
            ReadId: "r",
            Chromosome1: chr1,
            Position1: 1000,
            Strand1: strand1,
            Chromosome2: chr2,
            Position2: 1000 + insertSize,
            Strand2: strand2,
            InsertSize: insertSize,
            IsDiscordant: true);

    #region ClassifySV

    // M1 — Deletion: same chr, FR, span 5000 > mean + 3*sd (550). INV-03. Span larger than insert size (Medvedev 2009).
    [Test]
    public void ClassifySV_LargeSpanSameChr_ReturnsDeletion()
    {
        var pair = Pair("chr1", '+', "chr1", '-', insertSize: 5000);

        var type = ClassifySV(pair, Mean, Sd, Cutoff);

        Assert.That(type, Is.EqualTo(SVType.Deletion),
            "A mate pair spanning a deletion maps with distance greater than the insert size (Medvedev et al. 2009; BreakDancer DEL).");
    }

    // M2 — Insertion: same chr, FR, span 100 < mean - 3*sd (250). INV-04. Span smaller than insert size (Medvedev 2009).
    [Test]
    public void ClassifySV_SmallSpanSameChr_ReturnsInsertion()
    {
        var pair = Pair("chr1", '+', "chr1", '-', insertSize: 100);

        var type = ClassifySV(pair, Mean, Sd, Cutoff);

        Assert.That(type, Is.EqualTo(SVType.Insertion),
            "If the event is an insertion the mapped distance is smaller than the insert size (Medvedev et al. 2009; BreakDancer INS).");
    }

    // M3 — Inversion: same chr, same strand (FF), span within bounds. INV-02. Flipped orientation (Medvedev 2009; cureffi/BWA).
    [Test]
    public void ClassifySV_SameOrientationSameChr_ReturnsInversion()
    {
        var pair = Pair("chr1", '+', "chr1", '+', insertSize: Mean);

        var type = ClassifySV(pair, Mean, Sd, Cutoff);

        Assert.That(type, Is.EqualTo(SVType.Inversion),
            "An intra-chromosomal pair whose mates map to the same strand (FF/RR) is the basic inversion signature (Medvedev et al. 2009).");
    }

    // M4 — Translocation: mates on different chromosomes. INV-01. Linking signature across chromosomes (Medvedev 2009; CTX).
    [Test]
    public void ClassifySV_DifferentChromosomes_ReturnsTranslocation()
    {
        var pair = Pair("chr1", '+', "chr2", '-', insertSize: Mean);

        var type = ClassifySV(pair, Mean, Sd, Cutoff);

        Assert.That(type, Is.EqualTo(SVType.Translocation),
            "Mates mapping to different chromosomes form a linking/translocation signature (Medvedev et al. 2009; BreakDancer CTX).");
    }

    // M5 — Precedence: cross-chromosome AND same orientation must classify as Translocation, not Inversion (ASSUMPTION A1 / ASM-02).
    [Test]
    public void ClassifySV_DifferentChromosomesSameOrientation_ReturnsTranslocation()
    {
        var pair = Pair("chr1", '+', "chr2", '+', insertSize: Mean);

        var type = ClassifySV(pair, Mean, Sd, Cutoff);

        Assert.That(type, Is.EqualTo(SVType.Translocation),
            "Chromosome difference takes precedence over orientation: a cross-chromosome event is a translocation, not an inversion (ASM-02).");
    }

    // M9 — Duplication: same chr, RF (reverse-forward, outward-facing / everted) orientation.
    // Tandem-duplication signature per DELLY/LUMPY/Manta/SVXplorer (RF cluster ⇒ duplication).
    [Test]
    public void ClassifySV_RfEvertedOrientationSameChr_ReturnsDuplication()
    {
        var pair = Pair("chr1", '-', "chr1", '+', insertSize: Mean);

        var type = ClassifySV(pair, Mean, Sd, Cutoff);

        Assert.That(type, Is.EqualTo(SVType.Duplication),
            "An intra-chromosomal RF (everted, outward-facing) pair is the tandem-duplication signature: LUMPY/Manta/DELLY/SVXplorer all read an RF cluster as a duplication candidate, distinct from the FR deletion signature.");
    }

    #endregion

    #region FindDiscordantPairs (cutoff and orientation boundaries)

    private static (string, string, int, char, string, int, char, int) Tuple(
        string chr1, char strand1, string chr2, char strand2, int insertSize) =>
        ("r", chr1, 1000, strand1, chr2, 1000 + insertSize, strand2, insertSize);

    // M6 — Concordant FR pair (same chr, span 400 within [250,550]) is not flagged discordant. BreakDancer normal class; FR proper pair.
    [Test]
    public void FindDiscordantPairs_ConcordantFrPair_NotReturned()
    {
        var pairs = new[] { Tuple("chr1", '+', "chr1", '-', insertSize: Mean) };

        var result = FindDiscordantPairs(pairs, Mean, Sd, Cutoff).ToList();

        Assert.That(result, Is.Empty,
            "A same-chromosome FR pair with span inside mean +/- 3*sd is concordant and must not be flagged discordant (BreakDancer normal class).");
    }

    // S1 — Lower boundary inclusive: span exactly mean - 3*sd (250) is concordant (discordant iff strictly outside). INV-05.
    [Test]
    public void FindDiscordantPairs_SpanAtLowerBound_NotDiscordant()
    {
        var pairs = new[] { Tuple("chr1", '+', "chr1", '-', insertSize: Mean - (int)(Cutoff * Sd)) }; // 250

        var result = FindDiscordantPairs(pairs, Mean, Sd, Cutoff).ToList();

        Assert.That(result, Is.Empty,
            "Span exactly at the lower bound mean - c*sd (250) is inside the concordant range; a pair is discordant only when strictly outside (bounds = mean +/- c*std, BreakDancer).");
    }

    // S2 — Just below the lower bound (249) is discordant and classifies as Insertion. INV-04/INV-05.
    [Test]
    public void FindDiscordantPairs_SpanBelowLowerBound_IsDiscordant()
    {
        int span = Mean - (int)(Cutoff * Sd) - 1; // 249
        var pairs = new[] { Tuple("chr1", '+', "chr1", '-', insertSize: span) };

        var result = FindDiscordantPairs(pairs, Mean, Sd, Cutoff).ToList();

        Assert.That(result, Has.Count.EqualTo(1),
            "Span one unit below the lower bound (249 < 250) is outside mean +/- c*sd and must be flagged discordant (BreakDancer).");
        Assert.That(ClassifySV(result[0], Mean, Sd, Cutoff), Is.EqualTo(SVType.Insertion),
            "A smaller-than-expected span on the same chromosome is the insertion signature (Medvedev et al. 2009).");
    }

    // S3 — Upper boundary inclusive: span exactly mean + 3*sd (550) is concordant. INV-05.
    [Test]
    public void FindDiscordantPairs_SpanAtUpperBound_NotDiscordant()
    {
        var pairs = new[] { Tuple("chr1", '+', "chr1", '-', insertSize: Mean + (int)(Cutoff * Sd)) }; // 550

        var result = FindDiscordantPairs(pairs, Mean, Sd, Cutoff).ToList();

        Assert.That(result, Is.Empty,
            "Span exactly at the upper bound mean + c*sd (550) is inside the concordant range (inclusive bounds = mean +/- c*std, BreakDancer).");
    }

    // S4 — RF (outward-facing / everted) orientation is DISCORDANT and is the tandem-duplication
    // signature, even with an in-bounds span. Only FR (inward) is the proper short-insert orientation;
    // DELLY/LUMPY/Manta/SVXplorer all read an RF cluster as a duplication candidate. cureffi/BWA:
    // "RF, FF or RR … that's a problem." SAM proper-pair FLAG 0x02 is set only for FR.
    [Test]
    public void FindDiscordantPairs_RfOrientationWithinBounds_IsDiscordantDuplication()
    {
        var pairs = new[] { Tuple("chr1", '-', "chr1", '+', insertSize: Mean) };

        var result = FindDiscordantPairs(pairs, Mean, Sd, Cutoff).ToList();

        Assert.That(result, Has.Count.EqualTo(1),
            "An outward-facing RF pair is everted relative to the FR proper-pair orientation and must be flagged discordant (DELLY/LUMPY/Manta/SVXplorer treat an RF cluster as a duplication; cureffi/BWA: RF 'is a problem').");
        Assert.That(ClassifySV(result[0], Mean, Sd, Cutoff), Is.EqualTo(SVType.Duplication),
            "An RF (reverse-forward, everted) intra-chromosomal pair is the tandem-duplication signature (DELLY: 'paired-ends where the first and second read changed their relative order but kept the alignment strand'; SVXplorer: 'an RF cluster … as a tandem duplication').");
    }

    #endregion

    #region DetectSVs

    // M7 — Min-support gate (below): a single deletion-signature pair with minSupport=2 yields no SV. INV-06; BreakDancer -r default 2.
    [Test]
    public void DetectSVs_BelowMinSupport_EmitsNoSv()
    {
        var pairs = new[] { Tuple("chr1", '+', "chr1", '-', insertSize: 5000) };

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff, clusterDistance: 500, minSupport: 2).ToList();

        Assert.That(svs, Is.Empty,
            "A cluster with fewer than the minimum supporting read pairs (default 2) is not reported (BreakDancer -r).");
    }

    // M8 — Min-support gate (meets): three clustered deletion-signature pairs yield one Deletion with SupportingReads=3. INV-06.
    [Test]
    public void DetectSVs_MeetsMinSupport_EmitsOneDeletion()
    {
        // The supporters are staggered: BreakDancer needs an anchoring region longer than -s 7 bases.
        var pairs = new[] { 0, 10, 20 }
            .Select(o => ($"r{o}", "chr1", 1000 + o, '+', "chr1", 6000 + o, '-', 5000))
            .ToArray();

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff, clusterDistance: 500, minSupport: 2).ToList();

        Assert.That(svs, Has.Count.EqualTo(1),
            "Three nearby deletion-signature pairs cluster into one SV that meets the minimum support of 2 (BreakDancer -r).");
        Assert.Multiple(() =>
        {
            Assert.That(svs[0].Type, Is.EqualTo(SVType.Deletion),
                "A larger-than-expected span on the same chromosome is the deletion signature (Medvedev et al. 2009).");
            Assert.That(svs[0].SupportingReads, Is.EqualTo(3),
                "All three clustered pairs support the call, so SupportingReads must equal 3.");
        });
    }

    // C1 — Empty input yields empty output (defined trivial behavior).
    [Test]
    public void DetectSVs_EmptyInput_ReturnsEmpty()
    {
        var pairs = Array.Empty<(string, string, int, char, string, int, char, int)>();

        var svs = DetectSVs(pairs, Mean, Sd, Cutoff).ToList();

        Assert.That(svs, Is.Empty, "No read pairs means no structural variants can be detected.");
    }

    // C2 — Null input throws ArgumentNullException (input validation contract).
    [Test]
    public void DetectSVs_NullInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => DetectSVs(((IEnumerable<(string, string, int, char, string, int, char, int)>)null!), Mean, Sd, Cutoff).ToList(),
            "Null read-pair input violates the precondition and must throw ArgumentNullException.");
    }

    #endregion

    #region BreakDancerMax reference values

    // Oracle: BreakDancerMax compiled from genome/breakdancer master (unmodified algorithm sources) and run
    // on a BAM holding exactly these pairs (read length 100, mean 400, std 50, -q 35 with MAPQ 60).
    // Its positions are 1-based; the values below are its Pos1-1 / Pos2-1, Type, Size, Score, num_Reads.
    private static List<(string, string, int, char, string, int, char, int)> ReferenceScenario()
    {
        var pairs = new List<(string, string, int, char, string, int, char, int)>();
        void Add(string c1, int p1, char s1, string c2, int p2, char s2, int insert) =>
            pairs.Add(($"r{pairs.Count}", c1, p1, s1, c2, p2, s2, insert));

        for (int i = 0; i < 400; i++) Add("chr1", 100 * i, '+', "chr1", 100 * i + 300, '-', 400);       // concordant
        for (int i = 0; i < 5; i++) Add("chr1", 5000 + 12 * i, '+', "chr1", 9000 + 15 * i, '-', 4100 + 3 * i);
        for (int i = 0; i < 4; i++) Add("chr1", 12000 + 20 * i, '+', "chr1", 12050 + 20 * i, '-', 150);
        for (int i = 0; i < 3; i++) Add("chr1", 16000 + 30 * i, '+', "chr1", 18000 + 25 * i, '+', 2100 - 5 * i);
        for (int i = 0; i < 3; i++) Add("chr1", 22000 + 18 * i, '-', "chr1", 24000 + 22 * i, '+', 2100 + 4 * i);
        for (int i = 0; i < 4; i++) Add("chr1", 30000 + 25 * i, '+', "chr2", 7000 + 10 * i, '-', 0);
        Add("chr1", 33000, '+', "chr1", 36000, '-', 3100);                                            // one pair only
        Add("chr1", 38000, '+', "chr1", 38500, '-', 600);
        Add("chr1", 38040, '+', "chr1", 38540, '-', 600);
        return pairs;
    }

    private static readonly (string Chr1, int Pos1, string Chr2, int Pos2, SVType Type, int Size, int Score, int Reads)[] BreakDancerCalls =
    {
        ("chr1", 5143, "chr1", 9000, SVType.Deletion, 3706, 99, 5),
        ("chr1", 12095, "chr1", 12110, SVType.Insertion, -249, 99, 4),
        ("chr1", 16155, "chr1", 18145, SVType.Inversion, 1695, 85, 3),
        ("chr1", 22000, "chr1", 24139, SVType.Duplication, 1704, 90, 3),   // BreakDancer "ITX"
        ("chr1", 30075, "chr2", 7000, SVType.Translocation, -399, 99, 4),
        ("chr1", 38135, "chr1", 38500, SVType.Deletion, 200, 52, 2),
    };

    private static IEnumerable<(string, int, string, int, SVType, int, int, int)> Rows(IEnumerable<StructuralVariant> svs) =>
        svs.Select(v => (v.Chromosome, v.Start, v.Chromosome2 ?? v.Chromosome, v.End, v.Type,
            v.SizeEstimate!.Value, (int)v.Quality, v.SupportingReads));

    [Test]
    public void DetectSVs_ReferenceScenario_MatchesBreakDancerMax()
    {
        var svs = DetectSVs(ReferenceScenario(), Mean, Sd, Cutoff, readLength: 100).ToList();

        Assert.That(Rows(svs), Is.EqualTo(BreakDancerCalls.Select(c =>
            (c.Chr1, c.Pos1, c.Chr2, c.Pos2, c.Type, c.Size, c.Score, c.Reads))));
        Assert.Multiple(() =>
        {
            Assert.That(svs.Select(v => v.Id), Is.EqualTo(new[] { "SV1", "SV2", "SV3", "SV4", "SV5", "SV6" }));
            Assert.That(svs.Select(v => v.Length), Is.EqualTo(new[] { 3706, 249, 1990, 2139, 0, 200 }));
            Assert.That(svs[4].Chromosome2, Is.EqualTo("chr2"), "a translocation keeps its second chromosome");
            Assert.That(svs[0].Chromosome2, Is.Null);
        });
    }

    // Mates may be listed in either order (SAM read 1 / read 2 is arbitrary); signed TLEN is accepted.
    [Test]
    public void DetectSVs_SwappedMatesAndSignedInsertSize_GiveTheSameCalls()
    {
        var swapped = ReferenceScenario()
            .Select((p, i) => i % 2 == 0
                ? (p.Item1, p.Item5, p.Item6, p.Item7, p.Item2, p.Item3, p.Item4, -p.Item8)
                : p)
            .ToList();

        var svs = DetectSVs(swapped, Mean, Sd, Cutoff, readLength: 100).ToList();

        Assert.That(Rows(svs), Is.EquivalentTo(BreakDancerCalls.Select(c =>
            (c.Chr1, c.Pos1, c.Chr2, c.Pos2, c.Type, c.Size, c.Score, c.Reads))));
    }

    [Test]
    public void ClassifySV_ConcordantPairListedReverseMateFirst_IsNotADuplication()
    {
        var pair = new ReadPairSignature("r", "chr1", 1300, '-', "chr1", 1000, '+', -400, true);

        Assert.That(ClassifySV(pair, Mean, Sd, Cutoff), Is.EqualTo(SVType.ComplexRearrangement));
        Assert.That(FindDiscordantPairs(new[] { ("r", "chr1", 1300, '-', "chr1", 1000, '+', -400) }, Mean, Sd, Cutoff),
            Is.Empty);
    }

    // Mate-pair library: reverse-forward is the concordant orientation (DELLY: signatures are relative to the
    // library orientation).
    [Test]
    public void ClassifySV_MatePairLibrary_UsesOutwardOrientation()
    {
        var outward = new ReadPairSignature("r", "chr1", 1000, '-', "chr1", 6000, '+', 5000, true);
        var inward = new ReadPairSignature("r", "chr1", 1000, '+', "chr1", 4000, '-', 3000, true);

        Assert.That(ClassifySV(outward, 3000, 300, matePairLibrary: true), Is.EqualTo(SVType.Deletion));
        Assert.That(ClassifySV(inward, 3000, 300, matePairLibrary: true), Is.EqualTo(SVType.Duplication));
    }

    // Two libraries analysed jointly: splitting the support over two identical libraries leaves the calls in place.
    [Test]
    public void DetectSVs_TwoLibraries_PoolSupport()
    {
        var all = ReferenceScenario();
        var libraries = new[]
        {
            new PairedEndLibrary(all.Where((_, i) => i % 2 == 0).ToList(), Mean, Sd),
            new PairedEndLibrary(all.Where((_, i) => i % 2 == 1).ToList(), Mean, Sd),
        };

        var svs = DetectSVs(libraries, readLength: 100).ToList();

        Assert.That(svs.Select(v => (v.Start, v.Type, v.SupportingReads)),
            Is.EqualTo(BreakDancerCalls.Select(c => (c.Pos1, c.Type, c.Reads))));
    }

    #endregion
}
