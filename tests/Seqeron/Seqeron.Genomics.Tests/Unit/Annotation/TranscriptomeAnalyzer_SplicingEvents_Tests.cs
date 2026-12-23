// TRANS-SPLICE-001 — local alternative-splicing events, transcript-based PSI, differential splicing with replicates,
// PSI from reads, isoform usage. Reference values: the original SUPPA code (github.com/comprna/SUPPA, MIT licence), run by
// tools/review/oracles/B19/splice_suppa_oracle.py ("fixtures").

using System.Globalization;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class TranscriptomeAnalyzer_SplicingEvents_Tests
{
    private static TranscriptIsoform Iso(string id, double expression, char strand, params (int Start, int End)[] exons) =>
        new(id, "G", 0, exons.Length, expression, true, exons) { Strand = strand, SequenceName = "c" };

    private static TranscriptIsoform Iso(string id, params (int Start, int End)[] exons) => Iso(id, 1, '+', exons);

    private static TranscriptIsoform[] Fixture(char strand) =>
    [
        Iso("t1", 10, strand, (100, 200), (300, 400), (500, 600), (700, 800)),
        Iso("t2", 30, strand, (100, 200), (500, 600), (700, 800)),
        Iso("t3", 5, strand, (100, 200), (300, 400), (500, 640), (700, 800)),
        Iso("t4", 15, strand, (100, 200), (300, 400), (480, 600), (700, 800)),
        Iso("t5", 20, strand, (100, 200), (300, 600), (700, 800)),
        Iso("t6", 0, strand, (100, 200), (420, 450), (500, 600), (900, 950)),
        Iso("t7", 40, strand, (10, 50), (300, 400), (500, 600), (700, 800)),
    ];

    private static string[] Describe(IEnumerable<AlternativeSplicingEvent> events) => events
        .Select(e => string.Create(CultureInfo.InvariantCulture,
            $"{e.EventId} {string.Join(',', e.InclusionTranscripts)} {string.Join(',', e.ExclusionTranscripts)} {e.InclusionLevel:F10}"))
        .ToArray();

    #region Events

    [Test]
    public void Events_ForwardStrand_EqualSuppa()
    {
        Assert.That(Describe(FindAlternativeSplicingEvents(Fixture('+'))), Is.EquivalentTo(new[]
        {
            "G;A3:c:200-300:200-420:+ t5 t6 1.0000000000",
            "G;A3:c:200-300:200-500:+ t5 t2 0.4000000000",
            "G;A3:c:400-480:400-500:+ t4 t1,t3,t7 0.2142857143",
            "G;A5:c:640-700:600-700:+ t3 t1,t2,t4,t5,t7 0.0416666667",
            "G;AF:c:10:50-300:100:200-300:+ t7 t1,t3,t4,t5 0.4444444444",
            "G;AL:c:600-700:800:600-900:950:+ t1,t2,t4,t5,t7 t6 1.0000000000",
            "G;MX:c:200-300:400-500:200-420:450-500:+ t1,t3 t6 1.0000000000",
            "G;RI:c:300:400-480:600:+ t5 t4 0.5714285714",
            "G;RI:c:300:400-500:600:+ t5 t1,t7 0.2857142857",
            "G;SE:c:200-300:400-500:+ t1,t3 t2 0.3333333333",
            "G;SE:c:200-420:450-500:+ t6 t2 0.0000000000",
        }));
    }

    [Test]
    public void Events_ReverseStrand_SwapsSpliceSiteAndTerminalClasses()
    {
        Assert.That(FindAlternativeSplicingEvents(Fixture('-')).Select(e => e.EventId), Is.EquivalentTo(new[]
        {
            "G;A3:c:640-700:600-700:-", "G;A5:c:200-300:200-420:-", "G;A5:c:200-300:200-500:-", "G;A5:c:400-480:400-500:-",
            "G;AF:c:600-700:800:600-900:950:-", "G;AL:c:10:50-300:100:200-300:-", "G;MX:c:200-300:400-500:200-420:450-500:-",
            "G;RI:c:300:400-480:600:-", "G;RI:c:300:400-500:600:-", "G;SE:c:200-300:400-500:-", "G;SE:c:200-420:450-500:-",
        }));
    }

    [Test]
    public void Events_VariableBoundaries_EqualSuppa()
    {
        // suppa.py generateEvents -b V -t 20
        Assert.That(Describe(FindAlternativeSplicingEvents(Fixture('+'), SplicingBoundary.Variable, 20)), Is.EquivalentTo(new[]
        {
            "G;A3:c:300:420:+ t5 t6 1.0000000000",
            "G;A3:c:300:480:+ t5 t1,t2,t3,t4,t6,t7 0.1666666667",
            "G;A3:c:300:500:+ t5 t1,t2,t3,t4,t6,t7 0.1666666667",
            "G;A3:c:480:500:+ t4 t1,t2,t3,t6,t7 0.1500000000",
            "G;A5:c:600:400:+ t5 t1,t3,t4,t7 0.2222222222",
            "G;A5:c:600:450:+ t5 t6 1.0000000000",
            "G;A5:c:640:600:+ t3 t1,t2,t4,t5,t6,t7 0.0416666667",
            "G;AF:c:10:50-300:100:200-300:+ t7 t1,t3,t4,t5 0.4444444444",
            "G;AL:c:600-700:800:600-900:950:+ t1,t2,t4,t5,t7 t6 1.0000000000",
            "G;MX:c:200-300:400-500:200-420:450-500:+ t1,t3 t6 1.0000000000",
            "G;RI:c:400-480:+ t5 t1,t3,t4,t7 0.2222222222",
            "G;RI:c:400-500:+ t5 t1,t3,t4,t7 0.2222222222",
            "G;RI:c:450-500:+ t5 t6 1.0000000000",
            "G;SE:c:200-300:400-500:+ t1,t3 t2 0.3333333333",
            "G;SE:c:200-420:450-500:+ t6 t2 0.0000000000",
        }));
    }

    [Test]
    public void Events_VariableBoundaries_ZeroTolerance_NeedsNoSharedPartnerSite()
    {
        // Strict boundaries give no event: the exons next to the alternative donor differ.
        TranscriptIsoform[] isoforms = [Iso("a", (100, 200), (300, 400)), Iso("b", (100, 180), (350, 400))];
        Assert.That(FindAlternativeSplicingEvents(isoforms), Is.Empty);
        Assert.That(FindAlternativeSplicingEvents(isoforms, SplicingBoundary.Variable, 0).Select(e => (e.EventId, e.Start, e.End)),
            Is.EquivalentTo(new[] { ("G;A5:c:200:180:+", 100, 200), ("G;A3:c:300:350:+", 300, 400) }));
    }

    [TestCase(5, "a|c", "b|d", "g|h")]
    [TestCase(10, "a,b|c,d", "a,b,g|c,d,h", "b,g|d,h")]
    public void Events_VariableBoundaries_MergeDirectNeighboursOnly(int tolerance, string left200, string left205, string left212)
    {
        // Flanks 200/500, 205/508 and 212/508 of the skipped exon 300-400. At tolerance 10 the first and the last are
        // neighbours of the middle one but not of each other; SUPPA, merging in place, gives "a,b,g|c,d,h" for the last.
        TranscriptIsoform[] isoforms =
        [
            Iso("a", (100, 200), (300, 400), (500, 600)), Iso("b", (100, 205), (300, 400), (508, 600)),
            Iso("c", (100, 200), (500, 600)), Iso("d", (100, 205), (508, 600)),
            Iso("g", (100, 212), (300, 400), (508, 600)), Iso("h", (100, 212), (508, 600)),
        ];
        var forms = FindAlternativeSplicingEvents(isoforms, SplicingBoundary.Variable, tolerance)
            .Where(e => e.Type == SplicingEventType.SkippedExon)
            .Select(e => $"{string.Join(',', e.InclusionTranscripts)}|{string.Join(',', e.ExclusionTranscripts)}");
        Assert.That(forms, Is.EquivalentTo(new[] { left200, left205, left212 }));
    }

    [Test]
    public void Events_NegativeTolerance_Throws() =>
        Assert.Throws<ArgumentOutOfRangeException>(
            () => FindAlternativeSplicingEvents([], SplicingBoundary.Variable, -1).ToList());

    [Test]
    public void Events_TwoDifferencesInOnePair_AreBothReported()
    {
        // Skipped exon 300-400 and alternative donor of exon 500.
        var events = DetectAlternativeSplicing(
        [
            Iso("a", 3, '+', (100, 200), (300, 400), (500, 600), (700, 800)),
            Iso("b", 1, '+', (100, 200), (500, 640), (700, 800)),
        ]).ToList();

        Assert.That(events.Select(e => (e.EventType, e.Start, e.End, e.InclusionLevel)), Is.EqualTo(new[]
        {
            ("SkippedExon", 300, 400, 0.75), ("AlternativeFivePrimeSS", 500, 640, 0.25),
        }));
    }

    [Test]
    public void Events_SameEventInSeveralPairs_IsReportedOnce()
    {
        TranscriptIsoform[] isoforms =
        [
            Iso("a", (100, 200), (300, 400), (500, 600)),
            Iso("b", (90, 200), (300, 400), (500, 600)),
            Iso("c", (100, 200), (500, 600)),
        ];
        Assert.That(DetectAlternativeSplicing(isoforms).Count(), Is.EqualTo(1));
    }

    [Test]
    public void Events_TranscriptEndsAndMultiExonSkips_AreNoEvents()
    {
        // Other polyadenylation site in the last exon, other start site in the first, two exons skipped together.
        Assert.That(DetectAlternativeSplicing([Iso("a", (1, 100), (200, 300)), Iso("b", (1, 100), (200, 350))]), Is.Empty);
        Assert.That(DetectAlternativeSplicing([Iso("a", (1, 100), (200, 300)), Iso("b", (20, 100), (200, 300))]), Is.Empty);
        Assert.That(DetectAlternativeSplicing(
            [Iso("a", (1, 10), (20, 30), (40, 50), (60, 70)), Iso("b", (1, 10), (60, 70))]), Is.Empty);
    }

    [Test]
    public void Events_MutuallyExclusiveExons_NeedTheSameFlanks()
    {
        // The flanks 100/500 and 150/450 have the same sum, which is what SUPPA compares; the forms share no splice site.
        Assert.That(DetectAlternativeSplicing(
            [Iso("a", (1, 100), (200, 250), (500, 600)), Iso("b", (1, 150), (300, 350), (450, 600))]), Is.Empty);
    }

    [Test]
    public void Events_OtherStrandOrSequence_AreNotCompared()
    {
        var full = Iso("a", (100, 200), (300, 400), (500, 600));
        var skipped = Iso("b", (100, 200), (500, 600));
        Assert.That(DetectAlternativeSplicing([full, skipped]).Count(), Is.EqualTo(1));
        Assert.That(DetectAlternativeSplicing([full, skipped with { Strand = '-' }]), Is.Empty);
        Assert.That(DetectAlternativeSplicing([full, skipped with { SequenceName = "d" }]), Is.Empty);
    }

    [Test]
    public void Events_InvalidIsoforms_Throw()
    {
        var valid = Iso("a", (1, 100), (200, 300));
        Assert.Throws<ArgumentException>(() => DetectAlternativeSplicing([valid, valid with { Strand = 'x' }]).ToList());
        Assert.Throws<ArgumentException>(() => DetectAlternativeSplicing([valid, Iso("b", (100, 1))]).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(
            () => DetectAlternativeSplicing([valid, valid with { Expression = -1 }]).ToList());
    }

    [Test]
    public void EventPsi_PerSample()
    {
        var skippedExon = FindAlternativeSplicingEvents(Fixture('+')).Single(e => e.EventId.Contains("SE:c:200-300", StringComparison.Ordinal));
        Assert.That(CalculateEventPSI(skippedExon, new Dictionary<string, double> { ["t1"] = 2, ["t3"] = 4, ["t2"] = 2, ["t7"] = 9 }),
            Is.EqualTo((0.75, 8.0)));
        Assert.That(CalculateEventPSI(skippedExon, new Dictionary<string, double> { ["t1"] = 0, ["t3"] = 0, ["t2"] = 0 }),
            Is.EqualTo((double.NaN, 0.0)));
        Assert.That(CalculateEventPSI(skippedExon, new Dictionary<string, double> { ["t1"] = 2, ["t3"] = 4 }),
            Is.EqualTo((double.NaN, double.NaN)));
    }

    #endregion

    #region Differential splicing

    // PSI 1, PSI 2, TPM 1, TPM 2 (three replicates each), then SUPPA's dPSI, mean log10 TPM, p and BH-adjusted p
    // (window 9, cut-off 0.02).
    private static readonly double[][] SuppaDiff =
    [
        [0.562865, 0.581079, 0.558642, 0.602589, 0.656075, 0.57951, 342.737353, 427.959177, 416.72928, 396.288408, 322.133415, 385.757539, 0.045196000000000125, 2.579763227582018, 0.2222222222222222, 0.4444444444444444],
        [0.471188, 0.494227, 0.473429, 0.833943, 0.795059, 0.853015, 989.957067, 924.196923, 579.960162, 861.411893, 950.141736, 981.393161, 0.34772433333333325, 2.938270221186217, 0.0, 0.0],
        [0.384252, 0.40389, 0.62028, 0.10404, 0.193735, 0.299852, 0.869699, 0.955779, 0.999205, 0.989919, 0.764985, 0.992369, -0.270265, -0.03411552966101546, 0.0, 0.0],
        [0.709831, 0.605198, 0.968526, 0.798247, 0.528484, 0.703665, 0.260659, 0.223658, 0.266256, 0.229195, 0.265423, 0.309693, -0.08438633333333323, -0.5889947255362312, 0.4444444444444444, 0.5925925925925926],
        [0.59149, 0.514591, 0.550155, 0.572567, 0.636625, 0.651043, 27.354335, 30.406369, 40.567257, 23.929132, 32.490463, 34.957156, 0.06799966666666668, 1.4937308840934072, 0.2222222222222222, 0.4444444444444444],
        [0.761435, 0.766132, 0.836509, 0.759077, 0.76401, 0.790049, 587.898967, 578.970978, 481.976698, 600.885802, 551.142255, 760.468547, -0.016979999999999884, 2.7693537401893877, 1.0, 1.0],
        [0.115906, 0.175457, 0.130215, 0.155403, 0.07522, 0.145277, 228.160093, 212.857426, 300.904517, 267.121296, 330.464397, 501.016831, -0.015226000000000017, 2.468407117386714, 1.0, 1.0],
        [0.406445, 0.364249, 0.362388, 0.419648, 0.40814, 0.310212, 22.609259, 23.132837, 18.602553, 24.195426, 19.348298, 27.89951, 0.001639333333333326, 1.3506767322810198, 1.0, 1.0],
        [0.104376, 0.0, 0.044257, 0.132955, 0.0, 0.161672, 23.024159, 37.98195, 27.568228, 38.151366, 33.513676, 24.008222, 0.04866466666666666, 1.4782103404593467, 0.2222222222222222, 0.4444444444444444],
        [0.445107, 0.449468, 0.418288, 0.497598, 0.43482, 0.453625, 712.318385, 736.54449, 646.542692, 1073.412521, 809.459505, 1012.69319, 0.024393333333333322, 2.9124850032113563, 0.2222222222222222, 0.4444444444444444],
        [0.274756, 0.301169, 0.283355, 0.286857, 0.236714, 0.263292, 233.252444, 146.505528, 135.706036, 179.248852, 222.019285, 125.274201, -0.024138999999999966, 2.2273313506419834, 0.33333333333333337, 0.5000000000000001],
        [0.704566, 0.624959, 0.634919, 0.548449, 0.675159, 0.57081, 1.637667, 1.35013, 1.321322, 2.201105, 1.52262, 1.786377, -0.0566753333333333, 0.20713587669176464, 0.2777777777777778, 0.47619047619047616],
    ];

    private static List<(string, IReadOnlyList<double>, IReadOnlyList<double>, IReadOnlyList<double>, IReadOnlyList<double>)> DiffInput() =>
        SuppaDiff.Select((v, i) => ($"e{i}", (IReadOnlyList<double>)v[..3], (IReadOnlyList<double>)v[6..9],
            (IReadOnlyList<double>)v[3..6], (IReadOnlyList<double>)v[9..12])).ToList();

    [Test]
    public void DifferentialTest_EqualsSuppaDiffSplice()
    {
        var results = TestDifferentialSplicing(DiffInput(), minimumDeltaPsi: 0.02, window: 9);
        for (int i = 0; i < SuppaDiff.Length; i++)
        {
            Assert.That(new[] { results[i].DeltaPSI, results[i].MeanLog10Expression, results[i].PValue, results[i].AdjustedPValue },
                Is.EqualTo(SuppaDiff[i][12..]).Within(1e-13), results[i].EventId);
        }
    }

    [Test]
    public void DifferentialTest_UntestableEvents_AreNaNAndNotCounted()
    {
        var input = DiffInput();
        input.Add(("noExpression", [0.1, 0.2, 0.3], [1, 0, 1], [0.8, 0.8, 0.8], [1, 1, 1]));
        input.Add(("noPsi", [0.1, double.NaN, 0.3], [1, double.NaN, 1], [0.8, 0.8, 0.8], [1, 1, 1]));
        var results = TestDifferentialSplicing(input, 0.02, 9);

        Assert.That(results.Take(12), Is.EqualTo(TestDifferentialSplicing(DiffInput(), 0.02, 9)));
        Assert.That(results[12].DeltaPSI, Is.EqualTo(0.6).Within(1e-12));
        Assert.That(new[] { results[12].PValue, results[12].AdjustedPValue, results[13].DeltaPSI, results[13].PValue }, Is.All.NaN);
        Assert.That(TestDifferentialSplicing([("single", [0.1], [5], [0.9], [5])])[0].PValue, Is.NaN, "no replicate pair");
    }

    [Test]
    public void DifferentialTest_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => TestDifferentialSplicing([("e", [0.1, 0.2], [5], [0.9], [5])]));
        Assert.Throws<ArgumentException>(() => TestDifferentialSplicing([("e", [], [], [0.9], [5])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestDifferentialSplicing([("e", [1.1], [5], [0.9], [5])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestDifferentialSplicing([("e", [0.1], [-5], [0.9], [5])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestDifferentialSplicing(DiffInput(), window: 0));
    }

    [Test]
    public void DifferentialFilter_UnchangedOrUndefinedEvents_AreNotReported()
    {
        Assert.That(DetectDifferentialSplicing([("same", 1, 2, 0.5, 0.5), ("nan", 1, 2, 0.5, double.NaN)], 0), Is.Empty);
    }

    [Test]
    public void DifferentialFilter_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => DetectDifferentialSplicing([("percent", 1, 2, 30, 70)]).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => DetectDifferentialSplicing([], -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => DetectDifferentialSplicing([], double.NaN));
    }

    private static readonly (string, IReadOnlyList<double>, IReadOnlyList<double>)[] RankEvents =
    [
        ("up", [0.1, 0.15, 0.2, 0.12, 0.18, 0.11], [0.5, 0.45, 0.62, 0.4, 0.55, 0.58]),
        ("same", [0.5, 0.5, 0.5, 0.5, 0.5, 0.5], [0.5, 0.5, 0.5, 0.5, 0.5, 0.5]),
        ("ties", [0.2, 0.2, 0.3, 0.4, 0.4, 0.1], [0.3, 0.4, 0.5, 0.6, 0.6, 0.6]),
        ("missing", [0.1, double.NaN, 0.3, 0.2, 0.25, 0.35], [0.4, 0.6, 0.5, 0.45, 0.7, 0.3]),
        ("small", [0.31, 0.42, 0.28, 0.35, 0.4, 0.37], [0.36, 0.45, 0.25, 0.43, 0.41, 0.47]),
    ];

    private static IEnumerable<TestCaseData> RankCases()
    {
        // SUPPA2 diffSplice -m classical with scipy 1.18.1; rows: ΔPSI, p, adjusted p over the tested events.
        double nan = double.NaN;
        yield return new TestCaseData(false, false, 0.0,
            new[] { 0.3733333333333333, 0, 0.23333333333333334, nan, 0.040000000000000036 },
            new[] { 0.0021645021645021645, 1, 0.02248668250757252, nan, 0.24025974025974026 },
            new[] { 0.008658008658008658, 1, 0.04497336501514504, nan, 0.3203463203463203 });
        yield return new TestCaseData(true, false, 0.2,
            new[] { 0.3733333333333333, 0, 0.23333333333333334, 0.2516666666666666, 0.040000000000000036 },
            new[] { 0.03125, 1, 0.03125, 0.125, 0.125 },
            new[] { 0.078125, 1, 0.078125, 0.15625, 0.15625 });
        yield return new TestCaseData(false, true, 0.2,
            new[] { 0.39, 0, 0.3, 0.225, 0.06 },
            new[] { 0.0021645021645021645, 1, 0.02248668250757252, 0.017365464062047378, 0.24025974025974026 },
            new[] { 0.010822510822510822, 1, 0.03747780417928753, 0.03747780417928753, 0.3003246753246753 });
    }

    [TestCaseSource(nameof(RankCases))]
    public void RankTest_EqualsSuppaClassical(
        bool paired, bool median, double missing, double[] delta, double[] p, double[] adjusted)
    {
        var results = TestDifferentialSplicingByRank(RankEvents, paired, median, missing);
        Assert.Multiple(() =>
        {
            Assert.That(results.Select(r => r.EventId), Is.EqualTo(new[] { "up", "same", "ties", "missing", "small" }));
            Assert.That(results.Select(r => r.DeltaPSI), Is.EqualTo(delta).Within(1e-12));
            Assert.That(results.Select(r => r.PValue), Is.EqualTo(p).Within(1e-12));
            Assert.That(results.Select(r => r.AdjustedPValue), Is.EqualTo(adjusted).Within(1e-12));
        });
    }

    [Test]
    public void RankTest_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => TestDifferentialSplicingByRank([("e", [], [0.1])]));
        Assert.Throws<ArgumentException>(() => TestDifferentialSplicingByRank([("e", [0.1, 0.2], [0.1])], paired: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestDifferentialSplicingByRank([("e", [1.1], [0.1])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestDifferentialSplicingByRank([], maximumMissingFraction: 1.5));
        Assert.Throws<ArgumentNullException>(() => TestDifferentialSplicingByRank(null!));
    }

    #endregion

    #region PSI from reads

    [Test]
    public void SkippedExon_EffectiveLengths_GiveTheRmatsInclusionLevel()
    {
        // Two inclusion junctions against one: 80 and 40 reads come from equal amounts of the two forms.
        Assert.That(FindSkippedExonEvents([("G", 1, 2, 80.0, 40.0, 2.0, 1.0)]).Single().InclusionLevel, Is.EqualTo(0.5));
        Assert.That(FindSkippedExonEvents([("G", 1, 2, 80.0, 40.0)]).Single().InclusionLevel, Is.EqualTo(2.0 / 3).Within(1e-15));
    }

    [Test]
    public void Psi_InvalidCountsOrLengths_Throw()
    {
        // Formerly 120/(120 - 20) = 1.2.
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSkippedExonEvents([("G", 1, 2, 120.0, -20.0)]).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculatePSI(double.NaN, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculatePSI(double.PositiveInfinity, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculatePSI(1, 1, -5, 10));
    }

    #endregion

    #region Isoform usage

    [Test]
    public void IsoformUsage_InvalidExpression_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => FindDominantIsoforms([Iso("a", 10, '+'), Iso("b", -5, '+')]).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(
            () => DetectIsoformSwitching([(Iso("a"), 10, 5), (Iso("b"), double.NaN, 5)]).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => DetectIsoformSwitching([], -0.1));
    }

    [Test]
    public void IsoformUsage_UnexpressedGene_HasShareZeroAndNoSwitch()
    {
        Assert.That(FindDominantIsoforms([Iso("a", 0, '+'), Iso("b", 0, '+')]).Single().DominanceRatio, Is.Zero);
        Assert.That(DetectIsoformSwitching([(Iso("a"), 0, 5), (Iso("b"), 0, 5)]), Is.Empty);
    }

    [Test]
    public void IsoformSwitch_LargestFallAndRise()
    {
        // Fractions a 0.6 -> 0.1, b 0.3 -> 0.2, c 0.1 -> 0.7.
        var (_, down, up, score) = DetectIsoformSwitching([(Iso("a"), 60, 1), (Iso("b"), 30, 2), (Iso("c"), 10, 7)]).Single();
        Assert.That((down, up), Is.EqualTo(("a", "c")));
        Assert.That(score, Is.EqualTo(1.1).Within(1e-12));
    }

    /// <summary>Isoform expression in 3 + 3 replicates; E is not expressed in one of them.</summary>
    private static readonly (string Gene, double[][] Isoforms)[] Usage =
    [
        ("A", [[60, 50, 70, 20, 15, 25], [30, 40, 20, 25, 30, 20], [10, 10, 10, 55, 55, 55]]),
        ("B", [[8, 9, 10, 9, 8, 10], [2, 1, 2, 2, 2, 1]]),
        ("C", [[100, 110, 90, 120, 95, 105]]),
        ("D", [[5, 6, 4, 1, 2, 1], [1, 2, 1, 6, 5, 7]]),
        ("E", [[0, 1, 2, 3, 2, 1], [0, 2, 1, 1, 2, 3]]),
        ("H", [[9, 5, 1, 1, 2, 9], [1, 5, 9, 9, 8, 1]]),
        ("F", [[40, 42, 38, 41, 39, 44], [40, 36, 43, 38, 42, 41]]),
    ];

    private static IEnumerable<(TranscriptIsoform, IReadOnlyList<double>, IReadOnlyList<double>)> UsageData() =>
        Usage.SelectMany(g => g.Isoforms.Select((e, i) =>
            (new TranscriptIsoform($"{g.Gene}{i}", g.Gene, 0, 0, 0, true, []), (IReadOnlyList<double>)e[..3], (IReadOnlyList<double>)e[3..])));

    [Test]
    public void IsoformSwitch_WithReplicates_HasSuppaPValues()
    {
        // SUPPA2 diffSplice -m empirical on transcript usage (ioi).
        var switches = TestIsoformSwitching(UsageData());
        Assert.That(switches.Select(s => (s.GeneId, s.DecreasedTranscript, s.IncreasedTranscript)),
            Is.EqualTo(new[] { ("A", "A0", "A2"), ("D", "D0", "D1") }));
        Assert.Multiple(() =>
        {
            Assert.That(switches[0].DecreasedUsageChange, Is.EqualTo(-0.4).Within(1e-12));
            Assert.That(switches[0].IncreasedUsageChange, Is.EqualTo(0.45).Within(1e-12));
            Assert.That(switches[0].SwitchScore, Is.EqualTo(0.85).Within(1e-12));
            Assert.That(switches[1].IncreasedUsageChange, Is.EqualTo(0.6099206349206348).Within(1e-12));
            foreach (var s in switches)
            {
                Assert.That(s.DecreasedPValue, Is.EqualTo(0.041666666666666685).Within(1e-12));
                Assert.That(s.IncreasedPValue, Is.EqualTo(0.041666666666666685).Within(1e-12));
                Assert.That(s.DecreasedAdjustedPValue, Is.EqualTo(0.125).Within(1e-12));
                Assert.That(s.IncreasedAdjustedPValue, Is.EqualTo(0.125).Within(1e-12));
            }
        });
    }

    [Test]
    public void IsoformSwitch_WithReplicates_SelectsTheGenesOfDetectIsoformSwitching()
    {
        // One replicate per condition: the same genes and scores, but no replicate difference to test with.
        var single = UsageData().Select(d => (d.Item1, (IReadOnlyList<double>)[d.Item2[1]], (IReadOnlyList<double>)[d.Item3[1]])).ToList();
        var expected = DetectIsoformSwitching(single.Select(d => (d.Item1, d.Item2[0], d.Item3[0])), 0.1).ToList();
        var switches = TestIsoformSwitching(single, 0.1);
        Assert.That(expected, Is.Not.Empty);
        Assert.That(switches.Select(s => (s.GeneId, s.DecreasedTranscript, s.IncreasedTranscript)),
            Is.EqualTo(expected.Select(e => (e.GeneId, e.TranscriptId1, e.TranscriptId2))));
        Assert.That(switches.Select(s => s.SwitchScore), Is.EqualTo(expected.Select(e => e.SwitchScore)).Within(1e-12));
        Assert.That(switches.Select(s => s.DecreasedPValue), Is.All.NaN);
    }

    [Test]
    public void IsoformSwitch_InvalidReplicates_Throw()
    {
        Assert.Throws<ArgumentException>(() => TestIsoformSwitching([(Iso("a"), [1, 2], [1]), (Iso("b"), [1], [1])]));
        Assert.Throws<ArgumentException>(() => TestIsoformSwitching([(Iso("a"), [], [1])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestIsoformSwitching([(Iso("a"), [-1], [1])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => TestIsoformSwitching([], double.NaN));
    }

    #endregion
}
