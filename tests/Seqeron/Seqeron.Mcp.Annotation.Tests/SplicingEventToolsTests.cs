using System.Globalization;
using System.Text.Json;
using ModelContextProtocol;
using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// Tests for the splicing-event and isoform-usage tools. Expected values: SUPPA2 and an independent implementation of the model of
/// Shen et al. 2014, as in the unit tests of TranscriptomeAnalyzer (tools/review/oracles/B19).
/// </summary>
[TestFixture]
public class SplicingEventToolsTests
{
    private static AnnotatedIsoformInputDto Iso(string id, double expression, params (int Start, int End)[] exons) =>
        new(id, "G", exons.Select(e => new ExonRangeDto(e.Start, e.End)).ToList(), "+", "c", expression);

    private static readonly AnnotatedIsoformInputDto[] Isoforms =
    [
        Iso("t1", 10, (100, 200), (300, 400), (500, 600), (700, 800)),
        Iso("t2", 30, (100, 200), (500, 600), (700, 800)),
        Iso("t3", 5, (100, 200), (300, 400), (500, 640), (700, 800)),
        Iso("t4", 15, (100, 200), (300, 400), (480, 600), (700, 800)),
        Iso("t5", 20, (100, 200), (300, 600), (700, 800)),
        Iso("t6", 0, (100, 200), (420, 450), (500, 600), (900, 950)),
        Iso("t7", 40, (10, 50), (300, 400), (500, 600), (700, 800)),
    ];

    // PSI 1, PSI 2, TPM 1, TPM 2 (three replicates each), then the change in PSI, mean log10 TPM, p and adjusted p of SUPPA.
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

    private static List<SplicingReplicatesInputDto> DiffInput() =>
        SuppaDiff.Select((v, i) => new SplicingReplicatesInputDto($"e{i}", v[..3], v[6..9], v[3..6], v[9..12])).ToList();

    private static T RoundTrip<T>(T value) =>
        JsonSerializer.Deserialize<T>(JsonSerializer.Serialize(value, McpJsonUtilities.DefaultOptions), McpJsonUtilities.DefaultOptions)!;

    [Test]
    public void FindAlternativeSplicingEvents_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.FindAlternativeSplicingEvents(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindAlternativeSplicingEvents(Isoforms, "loose"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindAlternativeSplicingEvents([Isoforms[0], Isoforms[1] with { Strand = "" }]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindAlternativeSplicingEvents([Isoforms[0], Isoforms[1] with { Strand = "x" }]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FindAlternativeSplicingEvents(Isoforms, "Variable", -1));
    }

    [Test]
    public void FindAlternativeSplicingEvents_Binding_InvokesSuccessfully()
    {
        var events = AnnotationTools.FindAlternativeSplicingEvents(Isoforms).Events;

        Assert.That(events.Select(e => string.Create(CultureInfo.InvariantCulture,
                $"{e.EventId} {string.Join(',', e.InclusionTranscripts)} {string.Join(',', e.ExclusionTranscripts)} {e.InclusionLevel:F10}")),
            Is.EquivalentTo(new[]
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
        var skipped = events.Single(e => e.EventId == "G;SE:c:200-300:400-500:+");
        Assert.That((skipped.GeneId, skipped.EventType, skipped.Strand, skipped.Start, skipped.End), Is.EqualTo(("G", "SkippedExon", "+", 300, 400)));
        Assert.That(AnnotationTools.FindAlternativeSplicingEvents(Isoforms, "variable", 20).Events, Has.Count.EqualTo(15));
        Assert.That(AnnotationTools.FindAlternativeSplicingEvents(Isoforms.Select(i => i with { Strand = "-" }).ToList()).Events.Select(e => e.EventId),
            Does.Contain("G;A5:c:400-480:400-500:-"));
    }

    [Test]
    public void CalculateEventPsi_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CalculateEventPsi(null!, []));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CalculateEventPsi([], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.CalculateEventPsi([new("e", ["a"], ["b"])], [new() { ["a"] = -1, ["b"] = 1 }]));
    }

    [Test]
    public void CalculateEventPsi_Binding_InvokesSuccessfully()
    {
        var result = AnnotationTools.CalculateEventPsi([new("e", ["t1", "t3"], ["t2"])],
        [
            new() { ["t1"] = 2, ["t3"] = 4, ["t2"] = 2, ["t7"] = 9 }, new() { ["t1"] = 0, ["t3"] = 0, ["t2"] = 0 }, new() { ["t1"] = 2, ["t3"] = 4 },
        ]);

        Assert.That(RoundTrip(result).Events.Single().Psi, Is.EqualTo(new[] { 0.75, double.NaN, double.NaN }));
        Assert.That(RoundTrip(result).Events.Single().TotalExpression, Is.EqualTo(new[] { 8, 0, double.NaN }));
    }

    [Test]
    public void TestDifferentialSplicing_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.TestDifferentialSplicing(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.TestDifferentialSplicing([new("e", [0.1, 0.2], [5], [0.9], [5])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.TestDifferentialSplicing(DiffInput(), window: 0));
    }

    [Test]
    public void TestDifferentialSplicing_Binding_InvokesSuccessfully()
    {
        var input = DiffInput();
        input.Add(new("noPsi", [0.1, double.NaN, 0.3], [1, double.NaN, 1], [0.8, 0.8, 0.8], [1, 1, 1]));

        var results = AnnotationTools.TestDifferentialSplicing(input.ConvertAll(RoundTrip), 0.02, 9).Results;

        for (int i = 0; i < SuppaDiff.Length; i++)
            Assert.That(new[] { results[i].DeltaPsi, results[i].MeanLog10Expression, results[i].PValue, results[i].AdjustedPValue },
                Is.EqualTo(SuppaDiff[i][12..]).Within(1e-13), results[i].EventId);
        Assert.That(RoundTrip(results[^1]).PValue, Is.NaN);
    }

    [Test]
    public void TestDifferentialSplicingByRank_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.TestDifferentialSplicingByRank(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.TestDifferentialSplicingByRank([new("e", [0.1, 0.2], [0.1])], paired: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.TestDifferentialSplicingByRank([], maximumMissingFraction: 1.5));
    }

    [Test]
    public void TestDifferentialSplicingByRank_Binding_InvokesSuccessfully()
    {
        PsiReplicatesInputDto[] events =
        [
            new("up", [0.1, 0.15, 0.2, 0.12, 0.18, 0.11], [0.5, 0.45, 0.62, 0.4, 0.55, 0.58]),
            new("same", [0.5, 0.5, 0.5, 0.5, 0.5, 0.5], [0.5, 0.5, 0.5, 0.5, 0.5, 0.5]),
            new("ties", [0.2, 0.2, 0.3, 0.4, 0.4, 0.1], [0.3, 0.4, 0.5, 0.6, 0.6, 0.6]),
            new("missing", [0.1, double.NaN, 0.3, 0.2, 0.25, 0.35], [0.4, 0.6, 0.5, 0.45, 0.7, 0.3]),
            new("small", [0.31, 0.42, 0.28, 0.35, 0.4, 0.37], [0.36, 0.45, 0.25, 0.43, 0.41, 0.47]),
        ];

        var plain = AnnotationTools.TestDifferentialSplicingByRank(events).Results;
        var paired = AnnotationTools.TestDifferentialSplicingByRank(events, paired: true, maximumMissingFraction: 0.2).Results;
        var median = AnnotationTools.TestDifferentialSplicingByRank(events, useMedian: true, maximumMissingFraction: 0.2).Results;

        Assert.That(plain.Select(r => r.PValue),
            Is.EqualTo(new[] { 0.0021645021645021645, 1, 0.02248668250757252, double.NaN, 0.24025974025974026 }).Within(1e-12));
        Assert.That(plain[0].AdjustedPValue, Is.EqualTo(0.008658008658008658).Within(1e-12));
        Assert.That(paired.Select(r => r.PValue), Is.EqualTo(new[] { 0.03125, 1, 0.03125, 0.125, 0.125 }).Within(1e-12));
        Assert.That(median.Select(r => r.DeltaPsi), Is.EqualTo(new[] { 0.39, 0, 0.3, 0.225, 0.06 }).Within(1e-12));
    }

    [Test]
    public void TestDifferentialSplicingByLikelihoodRatio_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.TestDifferentialSplicingByLikelihoodRatio(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.TestDifferentialSplicingByLikelihoodRatio([], 1));
        Assert.Catch<ArgumentException>(() => AnnotationTools.TestDifferentialSplicingByLikelihoodRatio([new("e", [1, 2], [1], [1], [1])]));
    }

    [Test]
    public void TestDifferentialSplicingByLikelihoodRatio_Binding_InvokesSuccessfully()
    {
        SplicingReadCountsInputDto[] events =
        [
            new("clear", [15, 17, 28, 17, 17, 25], [20, 21, 26, 17, 18, 20], [8, 10, 6, 5, 7, 6], [34, 28, 33, 29, 36, 30], 207, 296),
        ];

        var unpaired = AnnotationTools.TestDifferentialSplicingByLikelihoodRatio(events).Results.Single();
        var paired = AnnotationTools.TestDifferentialSplicingByLikelihoodRatio(events, paired: true).Results.Single();

        Assert.That(unpaired.Psi1, Is.EqualTo(0.582426666).Within(1e-6));
        Assert.That(unpaired.Psi2, Is.EqualTo(0.240176194).Within(1e-6));
        Assert.That(unpaired.LikelihoodRatio, Is.EqualTo(17.500843704).Within(1e-5));
        Assert.That(unpaired.PValue, Is.EqualTo(2.87180214e-05).Within(1e-9));
        Assert.That(RoundTrip(unpaired).Correlation, Is.NaN);
        Assert.That(paired.PValue, Is.EqualTo(1.65775596e-04).Within(1e-8));
        Assert.That(AnnotationTools.TestDifferentialSplicingByLikelihoodRatio(events, 0.35).Results.Single().PValue, Is.EqualTo(1));
    }

    private static readonly List<IsoformReplicatesInputDto> Usage = new (string Gene, double[][] Isoforms)[]
    {
        ("A", [[60, 50, 70, 20, 15, 25], [30, 40, 20, 25, 30, 20], [10, 10, 10, 55, 55, 55]]),
        ("B", [[8, 9, 10, 9, 8, 10], [2, 1, 2, 2, 2, 1]]),
        ("C", [[100, 110, 90, 120, 95, 105]]),
        ("D", [[5, 6, 4, 1, 2, 1], [1, 2, 1, 6, 5, 7]]),
        ("E", [[0, 1, 2, 3, 2, 1], [0, 2, 1, 1, 2, 3]]),
        ("H", [[9, 5, 1, 1, 2, 9], [1, 5, 9, 9, 8, 1]]),
        ("F", [[40, 42, 38, 41, 39, 44], [40, 36, 43, 38, 42, 41]]),
    }.SelectMany(g => g.Isoforms.Select((e, i) => new IsoformReplicatesInputDto($"{g.Gene}{i}", g.Gene, e[..3], e[3..]))).ToList();

    [Test]
    public void TestIsoformSwitching_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.TestIsoformSwitching(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.TestIsoformSwitching([new("a", "G", [], [1])]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.TestIsoformSwitching(Usage, double.NaN));
    }

    [Test]
    public void TestIsoformSwitching_Binding_InvokesSuccessfully()
    {
        var switches = AnnotationTools.TestIsoformSwitching(Usage).Switches;

        Assert.That(switches.Select(s => (s.GeneId, s.DecreasedTranscript, s.IncreasedTranscript)), Is.EqualTo(new[] { ("A", "A0", "A2"), ("D", "D0", "D1") }));
        Assert.That(switches[0].DecreasedUsageChange, Is.EqualTo(-0.4).Within(1e-12));
        Assert.That(switches[0].IncreasedUsageChange, Is.EqualTo(0.45).Within(1e-12));
        Assert.That(switches[0].SwitchScore, Is.EqualTo(0.85).Within(1e-12));
        Assert.That(switches.Select(s => s.DecreasedPValue), Is.All.EqualTo(0.041666666666666685).Within(1e-12));
        Assert.That(switches.Select(s => s.IncreasedAdjustedPValue), Is.All.EqualTo(0.125).Within(1e-12));
    }
}
