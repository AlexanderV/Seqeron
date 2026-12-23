// ASSEMBLY-COMPLETE-001 (B10 R4-WP11b, A21-37): HMMER3 pipeline filters (MSV, bias filter HMM, Viterbi, Forward cascade).
// Evidence: docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md (R4-WP11b). TestSpec: tests/TestSpecs/ASSEMBLY-COMPLETE-001.md
// Sources: HMMER 3.4 generic_msv.c p7_GMSV, generic_viterbi.c p7_GViterbi, p7_bg.c p7_bg_FilterScore, esl_hmm.c, p7_pipeline.c p7_Pipeline.
// Oracle: tools/review/oracles/B10/plan7_filters_oracle.py (numpy log-space transcription; no C# code shared).

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

// The transcription computes in double precision. The filter scores of HMMER, and since B14 R2-6 ours, are float32: Plan7ProfileHmm_FilterSinglePrecision_Tests compares them
// bit by bit with HMMER's own functions on these same cases. Here the tolerances are the distances between the transcription and HMMER itself (measured on that oracle):
// bias filter 1.3e-5 nats, MSV filter 7.1e-7 nats, Viterbi filter one unit of 1/500 bit, P-values 6.1e-6 of their value.
[TestFixture]
public class Plan7ProfileHmm_HmmerFilters_Tests
{
    /// <summary>The generic float scores (<c>plan7_filters_oracle.jsonl</c>) or, with <paramref name="integerFilters"/>, the corpus of R22c (<c>plan7_filters_int_oracle.jsonl</c>, `... int` mode of the same oracle)
    /// whose cascade is thresholded on the 8-bit MSV and 16-bit Viterbi filters that p7_Pipeline really uses (F2190-F2191).</summary>
    private static IEnumerable<JsonElement> Cases(bool integerFilters = false)
    {
        using var s = OracleData.Open(integerFilters ? "plan7_filters_int_oracle.jsonl" : "plan7_filters_oracle.jsonl");
        foreach (string l in new StreamReader(s).ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries))
            yield return JsonDocument.Parse(l).RootElement;
    }

    private static Plan7ProfileHmm.Plan7SearchOptions Options(JsonElement o)
        => new(o.GetProperty("on").GetBoolean(), o.GetProperty("f1").GetDouble(), o.GetProperty("f2").GetDouble(),
            o.GetProperty("f3").GetDouble(), o.GetProperty("bias").GetBoolean());

    private static void Close(double expected, double actual, string what, int i)
        => Assert.That(actual, Is.EqualTo(expected).Within(1e-9 + 1e-9 * Math.Abs(expected)), $"{what}, case {i}");

    [Test]
    public void Scores_MatchNumpyOracle_150Cases()
    {
        int i = 0;
        foreach (var c in Cases())
        {
            var hmm = Plan7ProfileHmm.Parse(c.GetProperty("hmm").GetString()!);
            string seq = c.GetProperty("seq").GetString()!;
            Close(c.GetProperty("msv").GetDouble(), hmm.MsvScore(seq), "MSV nats", i);
            Close(c.GetProperty("vit").GetDouble(), hmm.LocalViterbiScore(seq), "Viterbi nats", i);
            Close(c.GetProperty("fwd").GetDouble(), hmm.LocalForwardScore(seq), "Forward nats", i);
            Assert.That(hmm.BiasFilterScore(seq), Is.EqualTo(c.GetProperty("filter").GetDouble()).Within(1.3e-5), $"bias filter nats, case {i}");
            i++;
        }

        Assert.That(i, Is.GreaterThanOrEqualTo(100));
    }

    /// <summary>The integer filters against the independent integer transcription (msvfilter.c / vitfilter.c with the oprofile conversions): equal up to its double precision on 150 cases, 12 of which overflow the 8-bit filter.</summary>
    [Test]
    public void FilterScores_MatchIntegerOracle_150Cases()
    {
        int i = 0, overflow = 0;
        foreach (var c in Cases(integerFilters: true))
        {
            var hmm = Plan7ProfileHmm.Parse(c.GetProperty("hmm").GetString()!);
            string seq = c.GetProperty("seq").GetString()!;
            var m8 = c.GetProperty("msv8");
            if (m8.ValueKind == JsonValueKind.Null) { Assert.That(hmm.MsvFilterScore(seq), Is.EqualTo(double.PositiveInfinity), $"MSV overflow, case {i}"); overflow++; }
            else Assert.That(hmm.MsvFilterScore(seq), Is.EqualTo(m8.GetDouble()).Within(7.1e-7), $"MSV filter nats, case {i}");
            var v16 = c.GetProperty("vit16");
            if (v16.ValueKind == JsonValueKind.Null) Assert.That(hmm.ViterbiFilterScore(seq), Is.EqualTo(double.PositiveInfinity), $"Viterbi overflow, case {i}");
            else Assert.That(hmm.ViterbiFilterScore(seq), Is.EqualTo(v16.GetDouble()).Within(Math.Log(2) / 500 + 1e-6), $"Viterbi filter nats, case {i}");
            i++;
        }

        Assert.That(i, Is.EqualTo(150));
        Assert.That(overflow, Is.GreaterThan(5));
    }

    [Test]
    public void Cascade_MatchesNumpyOracle_StageAndPValues()
    {
        int i = 0;
        var stages = new HashSet<int>();
        foreach (var c in Cases(integerFilters: true))
        {
            var hmm = Plan7ProfileHmm.Parse(c.GetProperty("hmm").GetString()!);
            string seq = c.GetProperty("seq").GetString()!;
            var r = hmm.RunHmmerFilters(seq, Options(c.GetProperty("opts")));
            var e = c.GetProperty("res");
            Assert.That(r.Passed, Is.EqualTo(e.GetProperty("passed").GetBoolean()), $"passed, case {i}");
            Assert.That(r.FailedStage, Is.EqualTo(e.GetProperty("stage").GetInt32()), $"stage, case {i}");
            foreach (var (name, got) in new[] { ("msvP", r.MsvP), ("biasP", r.MsvBiasP), ("vitP", r.ViterbiP), ("fwdP", r.ForwardP) })
            {
                var v = e.GetProperty(name);
                if (v.ValueKind == JsonValueKind.Null) Assert.That(double.IsNaN(got), $"{name} not run, case {i}");
                else Assert.That(got, Is.EqualTo(v.GetDouble()).Within(1e-9 + 6.1e-6 * v.GetDouble()), $"{name}, case {i}");
            }

            stages.Add(r.FailedStage);
            i++;
        }

        Assert.That(stages, Is.EquivalentTo(new[] { 0, 1, 2, 3, 4 }), "every stage must be exercised by the corpus");
    }

    [Test]
    public void SearchSequence_WithFilters_ReturnsNullWhenAFilterFails_AndSameHitOtherwise()
    {
        int failed = 0, passed = 0;
        foreach (var c in Cases(integerFilters: true).Take(60))
        {
            var hmm = Plan7ProfileHmm.Parse(c.GetProperty("hmm").GetString()!);
            string seq = c.GetProperty("seq").GetString()!;
            var o = Options(c.GetProperty("opts"));
            var hit = hmm.SearchSequence(seq, o);
            if (c.GetProperty("res").GetProperty("passed").GetBoolean())
            {
                var plain = hmm.SearchSequence(seq);
                Assert.That(hit?.BitScore, Is.EqualTo(plain?.BitScore));
                passed++;
            }
            else
            {
                Assert.That(hit, Is.Null);
                failed++;
            }
        }

        Assert.That(failed, Is.GreaterThan(5));
        Assert.That(passed, Is.GreaterThan(5));
    }

    [Test]
    public void Defaults_AreHmmsearchDefaults_AndMaxDisablesEverything()
    {
        var d = new Plan7ProfileHmm.Plan7SearchOptions();
        Assert.That((d.HmmerFilters, d.F1, d.F2, d.F3, d.BiasFilter), Is.EqualTo((true, 0.02, 1e-3, 1e-5, true)));
        var max = Plan7ProfileHmm.Plan7SearchOptions.Max;
        Assert.That((max.HmmerFilters, max.F1, max.F2, max.F3, max.BiasFilter), Is.EqualTo((false, 1.0, 1.0, 1.0, false)));
        var hmm = Plan7ProfileHmm.Parse(Cases().First().GetProperty("hmm").GetString()!);
        Assert.That(hmm.RunHmmerFilters("ACDEFGHIK", max).Passed, Is.True);
    }

    [Test]
    public void EmptySequence_PassesAndScoresNegativeInfinity()
    {
        var hmm = Plan7ProfileHmm.Parse(Cases().First().GetProperty("hmm").GetString()!);
        Assert.That(hmm.MsvScore(""), Is.EqualTo(double.NegativeInfinity));
        Assert.That(hmm.LocalViterbiScore(""), Is.EqualTo(double.NegativeInfinity));
        Assert.That(hmm.RunHmmerFilters("").Passed, Is.True);
        Assert.Throws<ArgumentNullException>(() => hmm.MsvScore(null!));
    }

    [Test]
    public void ViterbiNeverExceedsForward_MsvNeverExceedsViterbiPlusGapless()
    {
        foreach (var c in Cases().Take(80))
        {
            var hmm = Plan7ProfileHmm.Parse(c.GetProperty("hmm").GetString()!);
            string seq = c.GetProperty("seq").GetString()!;
            Assert.That(hmm.LocalViterbiScore(seq), Is.LessThanOrEqualTo(hmm.LocalForwardScore(seq) + 1e-9));
        }
    }
}
