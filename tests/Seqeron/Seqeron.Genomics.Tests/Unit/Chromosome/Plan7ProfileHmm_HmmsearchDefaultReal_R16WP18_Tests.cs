// B10 R16-WP18 (F1530-F1534): Plan7ProfileHmm.HmmSearch against the REAL hmmsearch 3.4 (apt hmmer 3.4+dfsg-2) WITHOUT --max: default filter cascade (bias on), -E/-T/--domE/--domT,
// --incE/--incT/--incdomE/--incdomT, -Z/--domZ, --cut_ga/--cut_tc/--cut_nc, --nobias, --F1/--F2/--F3. Oracle: tools/review/oracles/B10/hmmer_default_oracle.py (hmmsearch text output
// parsed: sequence table, every reported domain with its '!'/'?' flag, score, bias, c-/i-Evalue, coordinates; Z and domZ). Frozen: hmmer_default_oracle.jsonl.gz.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests
{
    internal sealed record Run(int Fam, string Config, JsonElement Seqs, JsonElement Doms, int NSeq, double DomZ, string[] Args);

    internal static (Dictionary<int, Plan7ProfileHmm> Hmms, Dictionary<int, List<(string, string)>> Targets, List<Run> Runs) Load(string corpus = "hmmer_default_oracle.jsonl")
    {
        using var stream = OracleData.Open(corpus);
        using var reader = new StreamReader(stream);
        var hmms = new Dictionary<int, Plan7ProfileHmm>();
        var targets = new Dictionary<int, List<(string, string)>>();
        var runs = new List<Run>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            int fam = r.GetProperty("fam").GetInt32();
            switch (r.GetProperty("kind").GetString())
            {
                case "hmm": hmms[fam] = Plan7ProfileHmm.Parse(r.GetProperty("text").GetString()!); break;
                case "target":
                    if (!targets.TryGetValue(fam, out var l)) targets[fam] = l = new();
                    l.Add((r.GetProperty("name").GetString()!, r.GetProperty("seq").GetString()!));
                    break;
                default:
                    runs.Add(new Run(fam, r.GetProperty("config").GetString()!, r.GetProperty("seqs").Clone(), r.GetProperty("doms").Clone(),
                        r.GetProperty("nseq").GetInt32(), r.GetProperty("domZ").GetDouble(), r.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToArray()));
                    break;
            }
        }

        return (hmms, targets, runs);
    }

    internal static Plan7ProfileHmm.HmmSearchOptions OptionsOf(string[] a)
    {
        var o = new Plan7ProfileHmm.HmmSearchOptions();
        double F1 = 0.02, F2 = 1e-3, F3 = 1e-5; bool bias = true, filt = true, null2 = true;
        int i = 0;
        double V() => double.Parse(a[++i], System.Globalization.CultureInfo.InvariantCulture);
        for (; i < a.Length; i++)
        {
            switch (a[i])
            {
                case "-E": o = o with { E = V() }; break;
                case "-T": o = o with { T = V() }; break;
                case "--domE": o = o with { DomE = V() }; break;
                case "--domT": o = o with { DomT = V() }; break;
                case "--incE": o = o with { IncE = V() }; break;
                case "--incT": o = o with { IncT = V() }; break;
                case "--incdomE": o = o with { IncDomE = V() }; break;
                case "--incdomT": o = o with { IncDomT = V() }; break;
                case "-Z": o = o with { Z = V() }; break;
                case "--domZ": o = o with { DomZ = V() }; break;
                case "--cut_ga": o = o with { Cutoff = Plan7ProfileHmm.ModelCutoff.Gathering }; break;
                case "--cut_tc": o = o with { Cutoff = Plan7ProfileHmm.ModelCutoff.Trusted }; break;
                case "--cut_nc": o = o with { Cutoff = Plan7ProfileHmm.ModelCutoff.Noise }; break;
                case "--nobias": bias = false; break;
                case "--nonull2": null2 = false; break;
                case "--max": filt = false; F1 = F2 = F3 = 1.0; bias = false; break;
                case "--F1": F1 = V(); break;
                case "--F2": F2 = V(); break;
                case "--F3": F3 = V(); break;
                default: throw new InvalidOperationException(a[i]);
            }
        }

        return o with { Filters = new Plan7ProfileHmm.Plan7SearchOptions(filt, F1, F2, F3, bias), Null2 = null2 };
    }

    // the text output prints E-values with 2 significant digits and scores with 0.1 resolution (score error 0.05 bit = 3.5 % in E)
    private static bool EClose(double got, double real) => real == 0 ? got < 1e-300 || got == 0 : Math.Abs(got - real) <= 0.12 * real + 1e-3 * double.Epsilon;

    internal static IEnumerable<string> Compare(Run run, Plan7ProfileHmm.HmmSearchResult res, out int hits, out int doms)
    {
        var msgs = new List<string>();
        hits = 0; doms = 0;
        var real = run.Seqs.EnumerateArray().ToDictionary(x => x.GetProperty("name").GetString()!);
        var got = res.Hits.ToDictionary(h => h.Name);
        string tag = $"fam{run.Fam}/{run.Config}";
        foreach (var n in real.Keys.Except(got.Keys)) msgs.Add($"{tag} {n}: reported by hmmsearch only");
        foreach (var n in got.Keys.Except(real.Keys)) msgs.Add($"{tag} {n}: reported by C# only (score {got[n].Hit.BitScore:F1}, E {got[n].EValue:G3})");
        if (Math.Abs(res.DomZ - run.DomZ) > 1e-9) msgs.Add($"{tag}: domZ {res.DomZ} vs {run.DomZ}");
        foreach (var (n, r) in real)
        {
            if (!got.TryGetValue(n, out var g)) continue;
            hits++;
            double rs = r.GetProperty("score").GetDouble();
            if (Math.Abs(g.Hit.BitScore - rs) > 0.051) msgs.Add($"{tag} {n}: score {g.Hit.BitScore:F2} vs {rs}");
            if (Math.Abs(g.Hit.BiasBits - r.GetProperty("bias").GetDouble()) > 0.051) msgs.Add($"{tag} {n}: bias {g.Hit.BiasBits:F2} vs {r.GetProperty("bias").GetDouble()}");
            if (!EClose(g.EValue, r.GetProperty("E").GetDouble())) msgs.Add($"{tag} {n}: E {g.EValue:G3} vs {r.GetProperty("E").GetDouble():G3}");
            var rd = run.Doms.GetProperty(n).EnumerateArray().ToList();
            var gd = g.Domains.Where(d => d.Reported).ToList();
            if (rd.Count != gd.Count) { msgs.Add($"{tag} {n}: reported domains {gd.Count} vs {rd.Count}"); continue; }
            if (r.GetProperty("n").GetInt32() != g.Domains.Count && g.Domains.Count(d => d.Reported) == g.Domains.Count) msgs.Add($"{tag} {n}: domain count");
            if (Math.Abs(g.Domains[g.BestDomain].Hit.Envelope.BitScore - r.GetProperty("bestScore").GetDouble()) > 0.051) msgs.Add($"{tag} {n}: best domain score");
            for (int i = 0; i < rd.Count; i++)
            {
                doms++;
                var d = gd[i]; var x = rd[i];
                var env = d.Hit.Envelope;
                if (env.EnvelopeStart != x.GetProperty("env")[0].GetInt32() || env.EnvelopeEnd != x.GetProperty("env")[1].GetInt32()) { msgs.Add($"{tag} {n} dom{i}: env {env.EnvelopeStart}-{env.EnvelopeEnd}"); continue; }
                if (d.Hit.AlignmentStart != x.GetProperty("ali")[0].GetInt32() || d.Hit.AlignmentEnd != x.GetProperty("ali")[1].GetInt32()) msgs.Add($"{tag} {n} dom{i}: ali");
                if (d.Hit.HmmFrom != x.GetProperty("hmm")[0].GetInt32() || d.Hit.HmmTo != x.GetProperty("hmm")[1].GetInt32()) msgs.Add($"{tag} {n} dom{i}: hmm");
                if (Math.Abs(env.BitScore - x.GetProperty("score").GetDouble()) > 0.051) msgs.Add($"{tag} {n} dom{i}: score {env.BitScore:F2} vs {x.GetProperty("score").GetDouble()}");
                if (Math.Abs(env.BiasBits - x.GetProperty("bias").GetDouble()) > 0.051) msgs.Add($"{tag} {n} dom{i}: bias");
                if (!EClose(d.ConditionalEValue, x.GetProperty("cE").GetDouble())) msgs.Add($"{tag} {n} dom{i}: cE {d.ConditionalEValue:G3} vs {x.GetProperty("cE").GetDouble():G3}");
                if (!EClose(d.IndependentEValue, x.GetProperty("iE").GetDouble())) msgs.Add($"{tag} {n} dom{i}: iE {d.IndependentEValue:G3} vs {x.GetProperty("iE").GetDouble():G3}");
                if (d.Included != x.GetProperty("inc").GetBoolean()) msgs.Add($"{tag} {n} dom{i}: included {d.Included}");
            }
        }

        return msgs;
    }

    [Test]
    public void HmmSearch_AllConfigurations_MatchHmmsearch()
    {
        var (hmms, targets, runs) = Load();
        Assert.That(runs, Has.Count.EqualTo(96));
        var all = new List<string>();
        int hits = 0, doms = 0;
        var caches = hmms.Keys.ToDictionary(f => f, _ => (IDictionary<string, Plan7ProfileHmm.SequenceHit>)new Dictionary<string, Plan7ProfileHmm.SequenceHit>());
        // one worker per family (the cache of a family is not shared); the runs of a family stay sequential
        var perFamily = runs.GroupBy(r => r.Fam).ToList();
        var results = new List<(List<string> Msgs, int H, int D)>[perFamily.Count];
        Parallel.For(0, perFamily.Count, fi =>
        {
            var list = new List<(List<string>, int, int)>();
            foreach (var run in perFamily[fi])
            {
                var res = hmms[run.Fam].HmmSearch(targets[run.Fam], OptionsOf(run.Args), caches[run.Fam]);
                list.Add((Compare(run, res, out int h, out int d).ToList(), h, d));
            }

            results[fi] = list;
        });
        foreach (var fam in results)
            foreach (var (m, h, d) in fam) { all.AddRange(m); hits += h; doms += d; }

        TestContext.Out.WriteLine($"runs {runs.Count} compared hits {hits} domains {doms} mismatches {all.Count}\n" + string.Join("\n", all.Take(80)));
        Assert.That(hits, Is.GreaterThan(3000));
        Assert.That(all, Is.Empty);
    }

    /// <summary>GA / TC / NC carry two numbers each (<c>p7_pli_NewModelThresholds</c>: sequence cutoff, domain cutoff); a profile without the requested line fails like hmmsearch ("bit thresholds unavailable").</summary>
    [Test]
    public void Cutoffs_AreParsedFromTheTwoNumbers_AndAMissingLineThrows()
    {
        using var stream = OracleData.Open("hmmer_default_oracle.jsonl");
        using var reader = new StreamReader(stream);
        string? text = null;
        string? line;
        while (text is null && (line = reader.ReadLine()) is not null)
        {
            using var doc = JsonDocument.Parse(line);
            if (doc.RootElement.GetProperty("kind").GetString() == "hmm") text = doc.RootElement.GetProperty("text").GetString()!;
        }

        var hmm = Plan7ProfileHmm.Parse(text!);
        Assert.That(hmm.GatheringCutoff, Is.Not.Null);
        Assert.That(hmm.TrustedCutoff!.Value.Sequence, Is.GreaterThanOrEqualTo(hmm.GatheringCutoff!.Value.Sequence));
        Assert.That(hmm.NoiseCutoff!.Value.Sequence, Is.LessThanOrEqualTo(hmm.GatheringCutoff.Value.Sequence));
        Assert.That(hmm.GatheringThreshold, Is.EqualTo(hmm.GatheringCutoff.Value.Sequence));

        var noGa = Plan7ProfileHmm.Parse(string.Join("\n", text!.Split('\n').Where(l => !l.StartsWith("GA ", StringComparison.Ordinal))));
        Assert.That(noGa.GatheringCutoff, Is.Null);
        Assert.Throws<InvalidOperationException>(() => noGa.HmmSearch(new[] { ("t", "ACDEFGHIKLMNPQRSTVWY") }, new Plan7ProfileHmm.HmmSearchOptions(Cutoff: Plan7ProfileHmm.ModelCutoff.Gathering)));
        var uncalibrated = Plan7ProfileHmm.Parse(string.Join("\n", text!.Split('\n').Where(l => !l.StartsWith("STATS ", StringComparison.Ordinal))));
        Assert.Throws<InvalidOperationException>(() => uncalibrated.HmmSearch(new[] { ("t", "ACDEFGHIKLMNPQRSTVWY") }));
        Assert.That(hmm.HmmSearch(Array.Empty<(string, string)>()).Hits, Is.Empty);
    }

    /// <summary>Fuzz: random thresholds on the real targets never throw, a larger E / a smaller T reports a superset, inclusion implies reporting, and every domain E-value equals P x domZ / Z.</summary>
    [Test]
    public void RandomThresholds_AreMonotone_AndConsistent()
    {
        var (hmms, targets, _) = Load();
        var rng = new Random(1618);
        var cache = new Dictionary<string, Plan7ProfileHmm.SequenceHit>();
        var tg = targets[0].Take(30).ToList();
        for (int trial = 0; trial < 12; trial++)
        {
            double e1 = Math.Pow(10, rng.Next(-8, 3)), e2 = e1 * rng.Next(2, 50);
            double d1 = Math.Pow(10, rng.Next(-8, 3)), d2 = d1 * rng.Next(2, 50);
            var small = hmms[0].HmmSearch(tg, new Plan7ProfileHmm.HmmSearchOptions(E: e1, DomE: d1), cache);
            var large = hmms[0].HmmSearch(tg, new Plan7ProfileHmm.HmmSearchOptions(E: e2, DomE: d2), cache);
            Assert.That(small.Hits.Select(h => h.Name).Except(large.Hits.Select(h => h.Name)), Is.Empty, "larger E reports a superset");
            Assert.That(large.DomZ, Is.EqualTo(large.Hits.Count));
            foreach (var h in large.Hits)
            {
                Assert.That(double.IsNaN(h.EValue), Is.False);
                Assert.That(h.EValue, Is.LessThanOrEqualTo(e2));
                foreach (var d in h.Domains)
                {
                    if (d.Included) Assert.That(d.Reported && h.Included);
                    if (d.Reported) Assert.That(d.ConditionalEValue, Is.LessThanOrEqualTo(d2));
                    Assert.That(d.ConditionalEValue * large.Z, Is.EqualTo(d.IndependentEValue * large.DomZ).Within(1e-9 * Math.Max(1.0, d.IndependentEValue * large.DomZ)));
                }
            }

            double t1 = rng.Next(-5, 60), t2 = t1 + rng.Next(1, 30);
            var low = hmms[0].HmmSearch(tg, new Plan7ProfileHmm.HmmSearchOptions(T: t1, DomT: 0), cache);
            var high = hmms[0].HmmSearch(tg, new Plan7ProfileHmm.HmmSearchOptions(T: t2, DomT: 0), cache);
            Assert.That(high.Hits.Select(h => h.Name).Except(low.Hits.Select(h => h.Name)), Is.Empty, "a larger T reports a subset");
            Assert.That(high.Hits.All(h => h.Hit.BitScore >= t2 - 1e-4));
        }
    }
}
