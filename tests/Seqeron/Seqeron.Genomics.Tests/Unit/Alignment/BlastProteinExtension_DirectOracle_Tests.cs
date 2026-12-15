using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R10-WP12, A22-10): direct oracle tests of <see cref="BlastProteinExtension.CompareByScore"/>,
/// <see cref="BlastProteinExtension.PreliminaryFrame"/> and <see cref="BlastCompositionRedo.ReapContained"/>
/// (<c>tools/review/oracles/B10/blast_prelim_oracle.py</c>: NCBI <c>ScoreCompareHSPs</c> / <c>s_HitlistReapContained</c> transcription,
/// Biopython 1.88 local alignment with BLOSUM62 gap 11/1).
/// </summary>
[TestFixture]
public class BlastProteinExtension_DirectOracle_Tests
{
    private static List<JsonElement> Rows(string op)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("blast_prelim_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            if (doc.RootElement.GetProperty("op").GetString() == op) list.Add(doc.RootElement.Clone());
        }
        return list;
    }

    private static BlastProteinExtension.Hsp ToHsp(JsonElement e) => new()
    {
        Score = e.GetProperty("score").GetInt32(),
        QStart = e.GetProperty("qo").GetInt32(), QEnd = e.GetProperty("qe").GetInt32(),
        SStart = e.GetProperty("so").GetInt32(), SEnd = e.GetProperty("se").GetInt32(),
        Frame = e.GetProperty("frame").GetInt32(),
    };

    private static (int, int, int, int, int, int) Key(BlastProteinExtension.Hsp h) => (h.Score, h.SStart, h.SEnd, h.QStart, h.QEnd, h.Frame);

    [Test]
    public void CompareByScore_SortsLikeNcbiScoreCompareHSPs()
    {
        int n = 0;
        foreach (var r in Rows("cmp"))
        {
            var hsps = r.GetProperty("hsps").EnumerateArray().Select(ToHsp).ToList();
            var expected = r.GetProperty("sorted").EnumerateArray().Select(e => Key(ToHsp(e))).ToList();
            var actual = hsps.OrderBy(h => h, Comparer<BlastProteinExtension.Hsp>.Create(BlastProteinExtension.CompareByScore)).Select(Key).ToList();
            // equal-comparing HSPs (only the frame can differ) keep their input order in both orderings; compare the five compared fields
            Assert.That(actual.Select(k => (k.Item1, k.Item2, k.Item3, k.Item4, k.Item5)), Is.EqualTo(expected.Select(k => (k.Item1, k.Item2, k.Item3, k.Item4, k.Item5))), $"case {n}");
            n++;
        }
        Assert.That(n, Is.EqualTo(40));
    }

    [Test]
    public void ReapContained_RemovesContainedSameFrameHsps_LikeNcbiHitlistReapContained()
    {
        int n = 0, removed = 0;
        foreach (var r in Rows("reap"))
        {
            var list = r.GetProperty("hsps").EnumerateArray().Select(e =>
                new BlastCompositionRedo.Aligned { Hsp = ToHsp(e), Frame = e.GetProperty("frame").GetInt32(), ScaledScore = e.GetProperty("score").GetInt32() }).ToList();
            var expected = r.GetProperty("kept").EnumerateArray().Select(e => Key(ToHsp(e))).ToList();
            int before = list.Count;
            BlastCompositionRedo.ReapContained(list);
            Assert.That(list.Select(a => Key(a.Hsp)), Is.EqualTo(expected), $"case {n}");
            removed += before - list.Count;
            n++;
        }
        Assert.That(n, Is.EqualTo(40));
        Assert.That(removed, Is.GreaterThan(5), "the generated lists must contain contained HSPs");
    }

    [Test]
    public void PreliminaryFrame_ScoreAndEndpoints_EqualBiopythonLocalAlignment_OnPlantedHomologs()
    {
        var p = BlastProteinExtension.ComputeParameters(100, 1000, 1_000_000, 10, sumStatistics: false);
        int n = 0;
        foreach (var r in Rows("prelim"))
        {
            string q = r.GetProperty("query").GetString()!, s = r.GetProperty("subject").GetString()!;
            // every identical 3-mer (subject-scan order: subject offset, then query offset)
            var hits = new List<(int S, int Q)>();
            for (int si = 0; si + 3 <= s.Length; si++)
                for (int qi = 0; qi + 3 <= q.Length; qi++)
                    if (string.CompareOrdinal(s, si, q, qi, 3) == 0) hits.Add((si, qi));
            var result = BlastProteinExtension.PreliminaryFrame(q, s, 1, hits, BlastProteinExtension.HspMaxWindow, p);
            var best = result.OrderBy(h => h, Comparer<BlastProteinExtension.Hsp>.Create(BlastProteinExtension.CompareByScore)).First();
            Assert.That(best.Score, Is.EqualTo((int)r.GetProperty("score").GetDouble()), $"case {n}: score");
            Assert.That((best.QStart, best.QEnd, best.SStart, best.SEnd),
                Is.EqualTo((r.GetProperty("qs").GetInt32(), r.GetProperty("qe").GetInt32(), r.GetProperty("ss").GetInt32(), r.GetProperty("se").GetInt32())), $"case {n}: endpoints");
            Assert.That(best.Frame, Is.EqualTo(1));
            n++;
        }
        Assert.That(n, Is.EqualTo(12));
    }
}
