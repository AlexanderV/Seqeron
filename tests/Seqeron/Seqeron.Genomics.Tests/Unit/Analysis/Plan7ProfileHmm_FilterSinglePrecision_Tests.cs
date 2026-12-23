// PROTMOTIF-HMM-001 (B14 R2-6): the filter cascade in the float variables of hmmsearch 3.4.
// Oracle: tools/review/oracles/B14/hmmer_filter_thresholds_oracle.py + hmmer_filter_scores_oracle.c (HMMER's own p7_bg_NullOne, p7_MSVFilter,
// p7_bg_FilterScore, p7_ViterbiFilter, p7_ForwardParser; the P-values checked against the hmmsearch binary with --F1 / --F3 next to them).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class Plan7ProfileHmm_FilterSinglePrecision_Tests
{
    private static readonly Dictionary<string, string> Profiles = new()
    {
        ["PF00018"] = "PF00018_SH3_1.hmm", ["PF00595"] = "PF00595_PDZ.hmm", ["PF00400"] = "PF00400_WD40.hmm",
    };

    private sealed record Case(string Name, Plan7ProfileHmm Hmm, string Sequence, double?[] V)
    {
        public double? Msv => V[1];
        public double Bias => V[2]!.Value;
        public double? Viterbi => V[3];
        public double MsvP => V[5]!.Value;
        public double BiasP => V[6]!.Value;
        public double ViterbiP => V[7]!.Value;
        public double ForwardP => V[8]!.Value;
        public double ForwardPWithoutBias => V[9]!.Value;
    }

    // "BJOUXZ*" in every 7th position, as in the oracle script
    private static string WithSpecialLetters(string sequence) =>
        string.Concat(sequence.Select((c, i) => i % 7 == 6 ? "BJOUXZ*"[i / 7 % 7] : c));

    private static List<Case> Load(params string[] corpora)
    {
        var artificial = new[] { "plan7_filters_oracle", "plan7_filters_int_oracle" }
            .ToDictionary(name => name, name => OracleData.ReadRows(name + ".jsonl").ToArray());
        var proteins = OracleData.ReadRows("plan7_bundled_hmmsearch_oracle.jsonl").Where(r => r.TryGetProperty("id", out _))
            .ToDictionary(r => r.GetProperty("id").GetString()!, r => r.GetProperty("seq").GetString()!);
        var bundled = Profiles.ToDictionary(p => p.Key, p => Plan7ProfileHmm.LoadEmbedded(p.Value));

        var cases = new List<Case>();
        foreach (var r in OracleData.ReadRows("plan7_filters_sse_oracle.jsonl"))
        {
            string corpus = r.GetProperty("corpus").GetString()!;
            if (corpora.Length > 0 && !corpora.Contains(corpus)) continue;
            double?[] v = r.GetProperty("v").EnumerateArray().Select(x => x.ValueKind == JsonValueKind.Null ? (double?)null : x.GetDouble()).ToArray();
            if (artificial.TryGetValue(corpus, out var rows))
            {
                int i = r.GetProperty("i").GetInt32();
                cases.Add(new Case($"{corpus} {i}", Plan7ProfileHmm.Parse(rows[i].GetProperty("hmm").GetString()!), rows[i].GetProperty("seq").GetString()!, v));
                continue;
            }

            string acc = r.GetProperty("acc").GetString()!, id = r.GetProperty("id").GetString()!;
            cases.Add(new Case($"{corpus} {acc} {id}", bundled[acc],
                corpus == "letters" ? WithSpecialLetters(proteins[id]) : proteins[id], v));
        }

        return cases;
    }

    // Exact comparison of the floats: a tolerance would hide what this fixture is about.
    [Test]
    public void FilterScores_EqualHmmerToTheLastBit()
    {
        var cases = Load();
        Assert.That(cases, Has.Count.EqualTo(537));
        Assert.Multiple(() =>
        {
            foreach (var c in cases)
            {
                Assert.That((float)c.Hmm.BiasFilterScore(c.Sequence), Is.EqualTo((float)c.Bias), $"bias filter, {c.Name}");
                Assert.That((float)c.Hmm.MsvFilterScore(c.Sequence), Is.EqualTo((float?)c.Msv ?? float.PositiveInfinity), $"MSV, {c.Name}");
                Assert.That((float)c.Hmm.ViterbiFilterScore(c.Sequence), Is.EqualTo((float?)c.Viterbi ?? float.PositiveInfinity), $"Viterbi, {c.Name}");
            }
        });
    }

    [Test]
    public void FilterPValues_EqualHmmer()
    {
        Assert.Multiple(() =>
        {
            foreach (var c in Load())
            {
                // F1 = F3 = 1 pass everything; F2 = 0 runs the Viterbi filter whenever the MSV P-value is not 0.
                var withBias = c.Hmm.RunHmmerFilters(c.Sequence, new(true, 1, 1, 1));
                var viterbi = c.Hmm.RunHmmerFilters(c.Sequence, new(true, 1, 0, 1));
                var withoutBias = c.Hmm.RunHmmerFilters(c.Sequence, new(true, 1, 1, 1, BiasFilter: false));

                AssertP(withBias.MsvP, c.MsvP, $"MSV, {c.Name}");
                AssertP(withBias.MsvBiasP, c.BiasP, $"bias, {c.Name}");
                if (c.BiasP > 0) AssertP(viterbi.ViterbiP, c.ViterbiP, $"Viterbi, {c.Name}");
                AssertP(withBias.ForwardP, c.ForwardP, $"Forward, {c.Name}");
                AssertP(withoutBias.ForwardP, c.ForwardPWithoutBias, $"Forward without bias filter, {c.Name}");
            }
        });

        // The scores are equal floats; what remains is the last bits of exp() in the C library and in .NET.
        static void AssertP(double actual, double expected, string what) => Assert.That(actual, Is.EqualTo(expected).Within(1e-13 * expected), what);
    }

    // hmmsearch passes a sequence with --F1 / --F3 = P and rejects it at the next smaller double (1422 runs of the binary in the oracle script). Here the threshold is P
    // moved by 1e-12 of its value; one unit in the last place of a float score moves P by 1e-7 to 1e-6 of its value.
    [Test]
    public void Thresholds_NextToThePValue_DecideAsHmmsearch()
    {
        const double above = 1 + 1e-12, below = 1 - 1e-12;
        int forward = 0, msv = 0;
        Assert.Multiple(() =>
        {
            foreach (var c in Load("bundled"))
            {
                foreach (bool bias in new[] { true, false })
                {
                    double p = bias ? c.ForwardP : c.ForwardPWithoutBias;
                    if (p is > 0 and < 1)
                    {
                        Assert.That(c.Hmm.RunHmmerFilters(c.Sequence, new(true, 1, 1, p * above, bias)).FailedStage, Is.Zero, $"F3 above, {c.Name}, {bias}");
                        Assert.That(c.Hmm.RunHmmerFilters(c.Sequence, new(true, 1, 1, p * below, bias)).FailedStage, Is.EqualTo(4), $"F3 below, {c.Name}, {bias}");
                        forward++;
                    }
                }

                if (c.MsvP is > 0 and < 1)
                {
                    double last = Math.Max(c.MsvP, c.BiasP);
                    Assert.That(c.Hmm.RunHmmerFilters(c.Sequence, new(true, last * above, 1, 1)).FailedStage, Is.Zero, $"F1 above, {c.Name}");
                    Assert.That(c.Hmm.RunHmmerFilters(c.Sequence, new(true, last * below, 1, 1)).FailedStage, Is.EqualTo(c.MsvP >= c.BiasP ? 1 : 2), $"F1 below, {c.Name}");
                    msv++;
                }
            }
        });
        Assert.That((forward, msv), Is.EqualTo((408, 150)), "pairs with 0 < P < 1 in the oracle");
    }
}
