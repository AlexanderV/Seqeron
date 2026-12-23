// MCP-GAP-001 - the standalone GC-content constraint evaluation as an MCP tool (gap item 62):
// evaluate_gc_content.
// Evidence: docs/Evidence/MCP-GAP-001-Evidence.md (S10; dataset "GC-content constraint evaluation";
//   corner cases 7-11; L-3)
// TestSpec: tests/TestSpecs/MCP-GAP-001.md M30-M38, S8, S13; INV-9, INV-10, INV-11
// Source: DnaChisel 3.2.16 builtin_specifications/EnforceGCContent.py -
//   https://raw.githubusercontent.com/Edinburgh-Genome-Foundry/DnaChisel/master/dnachisel/builtin_specifications/EnforceGCContent.py
//   "best_possible_score = 0"; "locations_span = 50"; evaluate(): "gc = gc_content(sequence,
//   window_size=self.window)"; "breaches = np.atleast_1d(np.maximum(0, self.mini - gc) +
//   np.maximum(0, gc - self.maxi))"; "score = -breaches.sum()"; "breaches_starts = wstart +
//   (breaches > 0).nonzero()[0]"; grouping "group_nearby_segments(segments,
//   max_start_spread=max(1, self.locations_span))" reported as "(group[0][0], group[-1][-1])".
// Source: DnaChisel 3.2.16 biotools/gc_content.py -
//   https://raw.githubusercontent.com/Edinburgh-Genome-Foundry/DnaChisel/master/dnachisel/biotools/gc_content.py
//   "arr_GCs = (arr == 71) | (arr == 67)  # 67=C, 71=G"; windowed form "a = cs[window_size-1:]",
//   so there are len - window + 1 values (the docstring's "len(sequence)-window_size" is wrong; the
//   CODE is authoritative). (Zulkower & Rosser 2020, Bioinformatics 36(15):4252-4255,
//   DOI:10.1093/bioinformatics/btaa558)
//
// Every expected number is the hand computation written out in the Evidence dataset from those verbatim
// lines; none was obtained by running the C# code. All MUST sequences are upper-case DNA, where the C#
// member and DnaChisel agree; the documented C# extension (lower case, RNA U, empty sequence) is asserted
// separately in S8, with the divergence named in the assertion message (Evidence L-3).
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using System.Reflection;
using NUnit.Framework;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

/// <summary>
/// Binding tests of <c>evaluate_gc_content</c>: the DnaChisel breach score, the breach window starts, the
/// location grouping, the <c>len - w + 1</c> window count and the refusal of an invalid window.
/// </summary>
[TestFixture]
public sealed class EvaluateGcContentToolTests
{
    private static (int Start, int End)[] Locations(EvaluateGcContentResult result) =>
        result.BreachLocations.Select(l => (l.Start, l.End)).ToArray();

    #region Global evaluation (window = null)

    // M30 - a sequence inside the bounds scores 0 (DnaChisel best_possible_score = 0).
    [Test]
    public void M30_GlobalEvaluationInsideTheBounds_ScoresZero()
    {
        var result = MolToolsTools.EvaluateGcContent("GCGCGCGC", 0.0, 1.0);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.Zero, "global GC = 8/8 = 1.0 is inside [0, 1]: no breach");
            Assert.That(result.BreachWindowStarts, Is.Empty, "no breaching window");
            Assert.That(result.BreachLocations, Is.Empty, "no breach segment");
            Assert.That(result.Passed, Is.True, "DnaChisel best_possible_score = 0, so score 0 passes");
        });
    }

    // M31 - below mini: breach = max(0, mini - gc) = 0.4 - 0.0, score = -0.4; with no window the breach
    // location is the whole sequence ([wstart, wend)).
    [Test]
    public void M31_GlobalEvaluationBelowMini_ScoresTheDeviation()
    {
        var result = MolToolsTools.EvaluateGcContent("AAAAAAAA", 0.4, 0.6);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.EqualTo(-0.4).Within(1e-12),
                "global GC = 0; breach = max(0, 0.4 - 0.0) + max(0, 0.0 - 0.6) = 0.4; score = -0.4");
            Assert.That(result.BreachWindowStarts, Is.EqualTo(new[] { 0 }), "the single global window starts at 0");
            Assert.That(Locations(result), Is.EqualTo(new[] { (0, 8) }),
                "with no window DnaChisel reports the breach as [wstart, wend) = the whole sequence");
            Assert.That(result.Passed, Is.False, "a negative score is a breach");
        });
    }

    // M32 - above maxi: breach = max(0, gc - maxi) = 1.0 - 0.6, score = -0.4.
    [Test]
    public void M32_GlobalEvaluationAboveMaxi_ScoresTheDeviation()
    {
        var result = MolToolsTools.EvaluateGcContent("GGGGGGGG", 0.4, 0.6);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.EqualTo(-0.4).Within(1e-12),
                "global GC = 1.0; breach = max(0, 1.0 - 0.6) = 0.4; score = -0.4");
            Assert.That(result.BreachWindowStarts, Is.EqualTo(new[] { 0 }), "the single global window");
            Assert.That(Locations(result), Is.EqualTo(new[] { (0, 8) }), "the whole sequence");
        });
    }

    // M33 - inside the bounds after mixing: GC = 4/8 = 0.5, inside [0.4, 0.6].
    [Test]
    public void M33_GlobalEvaluationInsideAfterMixing_ScoresZero()
    {
        var result = MolToolsTools.EvaluateGcContent("AAAAGGGG", 0.4, 0.6);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.Zero, "global GC = 4/8 = 0.5 is inside [0.4, 0.6]");
            Assert.That(result.Passed, Is.True, "no breach");
        });
    }

    #endregion

    #region Windowed evaluation

    // M34 / M36 - the same sequence breaches when evaluated in windows of 4. Derivation (restated from the
    // Evidence so it can be rechecked): the five windows [0,4)...[4,8) of AAAAGGGG have GC
    // 0.00, 0.25, 0.50, 0.75, 1.00; breaches max(0, 0.4-gc) + max(0, gc-0.6) are
    // 0.40, 0.15, 0.00, 0.15, 0.40; the sum is 1.10, so score = -1.1 and the breaching starts are
    // 0, 1, 3, 4. max_start_spread = max(1, 50) = 50 groups all four into one segment, reported as
    // (group[0][0], group[-1][-1]) = (0, 4 + 4) = (0, 8).
    [Test]
    public void M34_WindowedEvaluation_ScoresEveryBreachingWindow()
    {
        var result = MolToolsTools.EvaluateGcContent("AAAAGGGG", 0.4, 0.6, window: 4);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.EqualTo(-1.1).Within(1e-12),
                "0.40 + 0.15 + 0.00 + 0.15 + 0.40 = 1.10 (DnaChisel score = -breaches.sum())");
            Assert.That(result.BreachWindowStarts, Is.EqualTo(new[] { 0, 1, 3, 4 }),
                "windows [1,5) (GC 0.25) and [3,7) (GC 0.75) breach too, not only the extremes");
            Assert.That(Locations(result), Is.EqualTo(new[] { (0, 8) }),
                "locations_span = 50 groups all four breaching windows into one segment (0, last start + w)");
            Assert.That(result.WindowsEvaluated, Is.EqualTo(5),
                "len - w + 1 = 8 - 4 + 1 = 5 sliding windows (M36: the CODE, against its own docstring)");
            Assert.That(result.Passed, Is.False, "a negative score is a breach");
        });
    }

    // M35 / INV-10 - a window longer than the sequence yields NO windows: score 0, no breach. Not an
    // error, and not a fall-back to a global evaluation (DnaChisel evaluates an empty window array).
    [Test]
    public void M35_WindowLongerThanTheSequence_YieldsNoWindows()
    {
        var result = MolToolsTools.EvaluateGcContent("GCGCGCGC", 0.0, 1.0, window: 12);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.Zero, "no window fits, so nothing is evaluated and nothing breaches");
            Assert.That(result.BreachWindowStarts, Is.Empty, "no breaching window");
            Assert.That(result.WindowsEvaluated, Is.Zero, "w > len: zero sliding windows");
            Assert.That(result.Passed, Is.True,
                "score 0 is the best possible score; a window that does not fit is not an error");
        });
    }

    // M37 - locationsSpan splits distant breaches: the two breaching windows start 120 nt apart, which is
    // beyond max_start_spread = max(1, 50) = 50, so DnaChisel reports two locations, not one.
    // The 200 nt sequence is built so that exactly the windows starting at 0 and at 120 breach
    // maxi = 0.5 with w = 10: a window breaches iff it holds 6 of 10 G/C.
    //   [0, 10)    = GGGGGGAAAA        -> 6 G/C = 0.6 > 0.5   (breach 0.1)
    //   [1, 11)    = GGGGGAAAAA        -> 5 G/C = 0.5          (the bound is inclusive: no breach)
    //   [119, 129) = A GGGGGAAAA       -> 5 G/C = 0.5          (no breach)
    //   [120, 130) = GGGGGAAAAG        -> 6 G/C = 0.6 > 0.5   (breach 0.1)
    //   [121, 131) = GGGGAAAAG A       -> 5 G/C = 0.5          (no breach)
    [Test]
    public void M37_LocationsSpanSplitsDistantBreaches()
    {
        string sequence = "GGGGGGAAAA" + new string('A', 110) + "GGGGGAAAAG" + new string('A', 70);
        Assert.That(sequence, Has.Length.EqualTo(200), "the test's own fixture is 200 nt");

        var result = MolToolsTools.EvaluateGcContent(sequence, 0.0, 0.5, window: 10, locationsSpan: 50);

        Assert.Multiple(() =>
        {
            Assert.That(result.BreachWindowStarts, Is.EqualTo(new[] { 0, 120 }),
                "exactly the windows at 0 and 120 hold 6 of 10 G/C");
            Assert.That(Locations(result), Is.EqualTo(new[] { (0, 10), (120, 130) }),
                "120 - 0 >= max_start_spread 50, so group_nearby_segments starts a second group");
            Assert.That(result.Score, Is.EqualTo(-0.2).Within(1e-12), "two breaches of 0.6 - 0.5 = 0.1 each");
            Assert.That(result.WindowsEvaluated, Is.EqualTo(191), "len - w + 1 = 200 - 10 + 1");
        });
    }

    // M37 (second half) - the same breaches are ONE location when the grouping resolution is wide enough,
    // which is what makes locationsSpan the resolution knob DnaChisel documents.
    [Test]
    public void M37_WideLocationsSpanGroupsTheSameBreachesIntoOne()
    {
        string sequence = "GGGGGGAAAA" + new string('A', 110) + "GGGGGAAAAG" + new string('A', 70);

        var result = MolToolsTools.EvaluateGcContent(sequence, 0.0, 0.5, window: 10, locationsSpan: 200);

        Assert.That(Locations(result), Is.EqualTo(new[] { (0, 130) }),
            "with max_start_spread = 200 both starts fall in one group, reported as (0, last start + w)");
    }

    // M38 / INV-4 - an invalid window is refused before delegation (the member's documented
    // ArgumentOutOfRangeException: "The GC window must be a positive number of nucleotides").
    [TestCase(0)]
    [TestCase(-1)]
    public void M38_InvalidWindowIsRefusedBeforeDelegation(int window)
    {
        Assert.That(() => MolToolsTools.EvaluateGcContent("AAAAGGGG", 0.4, 0.6, window),
            Throws.InstanceOf<ArgumentOutOfRangeException>(),
            "a window size must be a positive number of nucleotides");
    }

    #endregion

    #region Documented divergences and invariants

    // S8 - the documented C# extension (Evidence L-3): the canonical counting primitive counts G and C in
    // ANY case and treats RNA U as neither, so lower-case and RNA input score the same as their upper-case
    // DNA equivalents. DnaChisel itself tests the byte values 71 (G) and 67 (C) only, so it would score the
    // lower-case sequence as GC = 0. The divergence is asserted here, not hidden.
    [Test]
    public void S8_LowerCaseAndRnaInputFollowTheDocumentedCSharpExtension()
    {
        var upper = MolToolsTools.EvaluateGcContent("GCGCGCGC", 0.9, 1.0);
        var lower = MolToolsTools.EvaluateGcContent("gcgcgcgc", 0.9, 1.0);
        var dnaWithT = MolToolsTools.EvaluateGcContent("GCGCGCGT", 0.9, 1.0);
        var rnaWithU = MolToolsTools.EvaluateGcContent("GCGCGCGU", 0.9, 1.0);

        Assert.Multiple(() =>
        {
            Assert.That(lower.Score, Is.EqualTo(upper.Score).Within(1e-12),
                "DOCUMENTED DIVERGENCE (Evidence L-3): the C# member counts lower-case g/c, so both score 0. " +
                "DnaChisel's gc_content tests the byte values 71/67 only and would score the lower-case " +
                "sequence as GC = 0, i.e. -0.9");
            Assert.That(rnaWithU.Score, Is.EqualTo(dnaWithT.Score).Within(1e-12),
                "DOCUMENTED DIVERGENCE (Evidence L-3): RNA U is neither G nor C, exactly as T is, so the " +
                "RNA sequence scores like its DNA equivalent: GC = 7/8 = 0.875, breach 0.9 - 0.875 = 0.025");
            Assert.That(dnaWithT.Score, Is.EqualTo(-0.025).Within(1e-12),
                "hand computation: max(0, 0.9 - 0.875) = 0.025");
            Assert.That(MolToolsTools.EvaluateGcContent("", 0.4, 0.6).Score, Is.Zero,
                "DOCUMENTED DIVERGENCE (Evidence L-3, corner case 10): the C# member short-circuits the " +
                "empty sequence to \"no breach\"; DnaChisel divides by zero there");
        });
    }

    // S13 - an impossible constraint (mini > maxi): the DnaChisel formula adds BOTH max(0, ...) terms, so
    // it is sign-blind and every window breaches. Hand computation on AAAAGGGG with w = 4, mini = 0.8,
    // maxi = 0.2: the five windows have GC 0.00, 0.25, 0.50, 0.75, 1.00 and breaches
    //   0.00 -> (0.8 - 0.00) + 0        = 0.80
    //   0.25 -> (0.8 - 0.25) + (0.25 - 0.2) = 0.55 + 0.05 = 0.60
    //   0.50 -> (0.8 - 0.50) + (0.50 - 0.2) = 0.30 + 0.30 = 0.60
    //   0.75 -> (0.8 - 0.75) + (0.75 - 0.2) = 0.05 + 0.55 = 0.60
    //   1.00 -> 0 + (1.00 - 0.2)        = 0.80
    // The three middle windows each breach by exactly maxi - mini inverted (0.8 - 0.2 = 0.6) because both
    // terms are non-zero inside the inverted band; sum 3.4, score -3.4.
    [Test]
    public void S13_ImpossibleConstraint_BreachesEveryWindowBecauseTheFormulaIsSignBlind()
    {
        var result = MolToolsTools.EvaluateGcContent("AAAAGGGG", 0.8, 0.2, window: 4);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.EqualTo(-3.4).Within(1e-12),
                "0.80 + 0.60 + 0.60 + 0.60 + 0.80 = 3.40: the DnaChisel formula adds both max(0, ...) terms " +
                "and never checks mini <= maxi, so an inverted band breaches everywhere");
            Assert.That(result.BreachWindowStarts, Is.EqualTo(new[] { 0, 1, 2, 3, 4 }), "every window breaches");
            Assert.That(result.WindowsEvaluated, Is.EqualTo(5), "len - w + 1 = 5");
        });
    }

    // INV-9 / INV-11 - the structural invariants of the result on the M34 case: the score is never
    // positive, score 0 holds exactly when there is no breach, the starts lie in [0, len - w] and are
    // strictly increasing, and every location covers at least one breach start.
    [Test]
    public void Inv9_Inv11_StructuralInvariantsOfTheResult()
    {
        var breaching = MolToolsTools.EvaluateGcContent("AAAAGGGG", 0.4, 0.6, window: 4);
        var clean = MolToolsTools.EvaluateGcContent("AAAAGGGG", 0.4, 0.6);

        Assert.Multiple(() =>
        {
            Assert.That(breaching.Score, Is.LessThanOrEqualTo(0),
                "INV-9: the score is a negated sum of non-negative terms");
            Assert.That(clean.Score == 0, Is.EqualTo(clean.BreachWindowStarts.Count == 0),
                "INV-9: score 0 exactly when nothing breaches");
            Assert.That(clean.BreachLocations, Is.Empty, "INV-9: no breach, no location");
            Assert.That(breaching.BreachWindowStarts, Is.Ordered.Ascending.And.Unique,
                "INV-11: the breach starts are strictly increasing");
            Assert.That(breaching.BreachWindowStarts, Is.All.InRange(0, 8 - 4),
                "INV-11: every start lies in [0, len - w]");
            foreach (var location in breaching.BreachLocations)
            {
                Assert.That(location.Start, Is.LessThan(location.End), "INV-11: 0 <= Start < End");
                Assert.That(location.End, Is.LessThanOrEqualTo(8), "INV-11: End <= len");
                Assert.That(breaching.BreachWindowStarts.Any(s => s >= location.Start && s < location.End), Is.True,
                    "INV-11: a location covers at least one breach start");
            }
        });
    }

    #endregion

    #region Binding and schema (M51, M53, M54, M56)

    private static MethodInfo ToolMethod() =>
        typeof(MolToolsTools).GetMethods(BindingFlags.Public | BindingFlags.Static)
            .Single(m => m.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()?.Name
                == "evaluate_gc_content");

    // M51 - the gold-standard binding shape of docs/mcp/MCP_STATUS.md.
    [Test]
    public void M51_ToolSchemaIsGoldStandard()
    {
        var method = ToolMethod();
        var attribute = method.GetCustomAttribute<ModelContextProtocol.Server.McpServerToolAttribute>()!;

        Assert.Multiple(() =>
        {
            Assert.That(attribute.Title, Is.Not.Null.And.Not.Empty, "non-empty Title");
            Assert.That(attribute.ReadOnly, Is.True, "a constraint evaluation writes nothing");
            Assert.That(method.GetCustomAttribute<DescriptionAttribute>()?.Description,
                Is.Not.Null.And.Not.Empty, "non-empty tool description");
            foreach (var parameter in method.GetParameters())
            {
                Assert.That(parameter.GetCustomAttribute<DescriptionAttribute>()?.Description,
                    Is.Not.Null.And.Not.Empty, $"evaluate_gc_content.{parameter.Name} must carry a [Description]");
            }

            Assert.That(method.GetParameters().Single(p => p.Name == "locationsSpan").DefaultValue,
                Is.EqualTo(50), "DnaChisel EnforceGCContent.locations_span = 50");
        });
    }

    // M53 / INV-3 - pure delegation: Score, BreachWindowStarts and BreachLocations are the member's own
    // output, field for field. WindowsEvaluated and Passed are the two declared reporting fields: each is
    // a pure function of the member's output and the sequence length, and nothing else is derived.
    [Test]
    public void M53_ResultsEqualADirectCallToTheDelegateMember()
    {
        const string sequence = "AAAAGGGG";
        var tool = MolToolsTools.EvaluateGcContent(sequence, 0.4, 0.6, window: 4);
        var member = CodonOptimizer.EvaluateGcContent(sequence, 0.4, 0.6, 4);

        Assert.Multiple(() =>
        {
            Assert.That(tool.Score, Is.EqualTo(member.Score), "INV-3: the score is the member's, unrounded");
            Assert.That(tool.BreachWindowStarts, Is.EqualTo(member.BreachWindowStarts),
                "INV-3: the breach starts are the member's, unreordered");
            Assert.That(Locations(tool), Is.EqualTo(member.BreachLocations.Select(l => (l.Start, l.End))),
                "INV-3: the breach locations are the member's, unreordered");
            Assert.That(tool.Passed, Is.EqualTo(member.Score == 0),
                "reporting field: Passed is Score == 0 (DnaChisel best_possible_score = 0)");
            Assert.That(tool.WindowsEvaluated, Is.EqualTo(sequence.Length - 4 + 1),
                "reporting field: len - w + 1 windows");
        });
    }

    // M54 / INV-4 - a null sequence is refused before delegation.
    [Test]
    public void M54_NullSequenceIsRefusedBeforeDelegation()
    {
        Assert.That(() => MolToolsTools.EvaluateGcContent(null!), Throws.ArgumentNullException);
    }

    // M56 / INV-27 - the result carries only numbers; nothing can leak a path or an identity.
    [Test]
    public void M56_ResultCarriesOnlyNumbers()
    {
        var properties = typeof(EvaluateGcContentResult).GetProperties();

        Assert.That(properties.Select(p => p.PropertyType), Has.None.EqualTo(typeof(string)),
            "INV-27: no string field exists on the result, so no path or identity can reach the caller");
    }

    #endregion
}

/// <summary>
/// M52 / INV-28 for <c>evaluate_gc_content</c>: <c>docs/mcp/tools/moltools/evaluate_gc_content.md</c> and
/// <c>.mcp.json</c> exist and agree with the binding.
/// </summary>
[TestFixture]
public sealed class EvaluateGcContentToolDocsTests : Seqeron.Mcp.Tests.Contracts.GapToolDocsContractTestsBase
{
    protected override Type ToolsType => typeof(MolToolsTools);

    protected override string DocsFolder => "moltools";

    protected override string[] DocumentedGapTools { get; } = { "evaluate_gc_content" };
}
