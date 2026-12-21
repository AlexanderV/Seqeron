// B10 R19d (F1389, F1630-F1639): hmmsearch scoring of the degenerate amino letters X, B, Z, J (expected log-odds over the members weighted by the background,
// Easel esl_abc_FExpectScVec; null2 odds averaged without weights, esl_abc_FAvgScVec), one-to-one U / O, --nonull2 and workaround_bug_h74 (p7_tophits_Threshold)
// against the REAL hmmsearch 3.4 (apt hmmer 3.4+dfsg-2). Oracle: tools/review/oracles/B10/hmmer_degenerate_oracle.py (same schema as hmmer_default_oracle);
// frozen: hmmer_degenerate_oracle.jsonl.gz (8 families x 90 targets x 11 option sets).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class Plan7ProfileHmm_HmmsearchDegenerateReal_R19d_Tests
{
    [Test]
    public void HmmSearch_DegenerateLetters_AllOptionSets_MatchHmmsearch()
    {
        var (hmms, targets, runs) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_degenerate_oracle.jsonl");
        Assert.That(runs, Has.Count.EqualTo(88));
        var caches = hmms.Keys.ToDictionary(f => f, _ => (IDictionary<string, Plan7ProfileHmm.SequenceHit>)new Dictionary<string, Plan7ProfileHmm.SequenceHit>());
        var perFamily = runs.GroupBy(r => r.Fam).ToList();
        var results = new List<(List<string> Msgs, int H, int D)>[perFamily.Count];
        Parallel.For(0, perFamily.Count, fi =>
        {
            var list = new List<(List<string>, int, int)>();
            foreach (var run in perFamily[fi])
            {
                var res = hmms[run.Fam].HmmSearch(targets[run.Fam], Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.OptionsOf(run.Args), caches[run.Fam]);
                list.Add((Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Compare(run, res, out int h, out int d).ToList(), h, d));
            }

            results[fi] = list;
        });
        var all = new List<string>();
        int hits = 0, doms = 0;
        foreach (var fam in results)
            foreach (var (m, h, d) in fam) { all.AddRange(m); hits += h; doms += d; }

        TestContext.Out.WriteLine($"runs {runs.Count} compared hits {hits} domains {doms} mismatches {all.Count}\n" + string.Join("\n", all.Take(80)));
        Assert.That(hits, Is.GreaterThan(3000));
        Assert.That(all, Is.Empty);
    }

    /// <summary>The corpus really exercises the degenerate letters: at least 100 reported hits whose target holds X, B, Z or J.</summary>
    [Test]
    public void Corpus_HoldsAtLeast100DegenerateTargetsThatHmmsearchReports()
    {
        var (_, targets, runs) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_degenerate_oracle.jsonl");
        int n = 0;
        foreach (var run in runs.Where(r => r.Config == "all"))
        {
            var seqOf = targets[run.Fam].ToDictionary(t => t.Item1, t => t.Item2);
            n += run.Seqs.EnumerateArray().Count(x => seqOf[x.GetProperty("name").GetString()!].ToUpperInvariant().IndexOfAny("XBZJ".ToCharArray()) >= 0);
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(100));
    }

    /// <summary>Easel digitisation: a one-member degeneracy (U = C, O = K) scores as its member, B / J / Z / X as expectations; the score of "…X…" lies between the extremes of its members.</summary>
    [Test]
    public void DegenerateScore_IsTheBackgroundWeightedMeanOfTheMembers()
    {
        var (hmms, _, _) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_degenerate_oracle.jsonl");
        var hmm = hmms[0];
        string core = new string('A', 10);
        // check on the uncorrected local multihit Forward score: a replacement of one residue by its degeneracy
        // must score between the replacements by the least and by the most favourable member
        string prefix = "MKVLAAGIVGLLLAQP";
        double Score(char c) => hmm.LocalForwardBitScore(prefix + c + core);
        double u = Score('U'), cys = Score('C'), o = Score('O'), lys = Score('K');
        Assert.That(u, Is.EqualTo(cys).Within(1e-9));
        Assert.That(o, Is.EqualTo(lys).Within(1e-9));
        double x = Score('X');
        var all = "ACDEFGHIKLMNPQRSTVWY".Select(Score).ToArray();
        Assert.That(x, Is.InRange(all.Min() - 1e-9, all.Max() + 1e-9));
        double b = Score('B');
        Assert.That(b, Is.InRange(Math.Min(Score('D'), Score('N')) - 1e-9, Math.Max(Score('D'), Score('N')) + 1e-9));
    }
}
