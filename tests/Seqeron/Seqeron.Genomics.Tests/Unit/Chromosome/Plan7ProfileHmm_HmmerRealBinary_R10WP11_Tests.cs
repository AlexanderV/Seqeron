// B10 R10-WP11 (F900-F909): Plan7ProfileHmm against the REAL hmmsearch 3.4 (apt package hmmer 3.4+dfsg-2; hmmbuild --amino builds the profiles).
// Oracle: tools/review/oracles/B10/hmmer_real_oracle.py. Frozen: hmmer_real_oracle.jsonl = 3 profiles (60-240 positions) x 60 targets (homologs with
// indels, random sequences, flanked and two-domain homologs): real `hmmsearch --max` sequence score / bias / envelopes / domain scores and whether
// default `hmmsearch` (MSV, bias, Viterbi, Forward filters) lists the target.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class Plan7ProfileHmm_HmmerRealBinary_R10WP11_Tests
{
    private sealed record Target(int Fam, string Name, string Seq, JsonElement Max, List<(int Start, int End, double Score, double Bias)> Domains, bool Reported);

    private static (Dictionary<int, Plan7ProfileHmm> Hmms, List<Target> Targets) Load()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("hmmer_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var hmms = new Dictionary<int, Plan7ProfileHmm>();
        var targets = new List<Target>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            if (r.GetProperty("kind").GetString() == "hmm")
            {
                hmms[r.GetProperty("fam").GetInt32()] = Plan7ProfileHmm.Parse(r.GetProperty("text").GetString()!);
                continue;
            }

            var doms = r.GetProperty("domains").EnumerateArray()
                .Select(d => (d.GetProperty("start").GetInt32(), d.GetProperty("end").GetInt32(), d.GetProperty("score").GetDouble(), d.GetProperty("bias").GetDouble())).ToList();
            targets.Add(new Target(r.GetProperty("fam").GetInt32(), r.GetProperty("name").GetString()!, r.GetProperty("seq").GetString()!, r.GetProperty("max").Clone(), doms,
                r.GetProperty("default_reported").GetBoolean()));
        }

        return (hmms, targets);
    }

    /// <summary>The filter cascade passes exactly the targets that default hmmsearch lists (MSV, bias, Viterbi, Forward).</summary>
    [Test]
    public void FilterCascade_MatchesDefaultHmmsearch()
    {
        var (hmms, targets) = Load();
        Assert.That(targets, Has.Count.EqualTo(180));
        int reported = 0;
        foreach (var t in targets)
        {
            Assert.That(hmms[t.Fam].RunHmmerFilters(t.Seq).Passed, Is.EqualTo(t.Reported), t.Name);
            if (t.Reported) reported++;
        }

        Assert.That(reported, Is.GreaterThan(100));
    }

    /// <summary>The per-sequence score as hmmsearch computes it (null2 of the envelopes only): within the 0.1-bit rounding of the tblout column (F901).</summary>
    [Test]
    public void SequenceBitScore_FromEnvelopeNull2_MatchesHmmsearch()
    {
        var (hmms, targets) = Load();
        int ok = 0, rows = 0, oldOk = 0;
        foreach (var t in targets.Where(t => t.Max.ValueKind != JsonValueKind.Null))
        {
            rows++;
            double real = t.Max.GetProperty("score").GetDouble();
            if (Math.Abs(hmms[t.Fam].HmmSearchSequenceBitScore(t.Seq) - real) <= 0.051) ok++;
            if (Math.Abs(hmms[t.Fam].HmmSearchBitScore(t.Seq) - real) <= 0.051) oldOk++;
        }

        TestContext.Out.WriteLine($"rows {rows} envelope-null2 within 0.051: {ok}; whole-sequence null2 (HmmSearchBitScore): {oldOk}");
        Assert.That(ok, Is.GreaterThanOrEqualTo(EXPECTED_OK));
        Assert.That(ok, Is.GreaterThan(oldOk));
    }

    private const int EXPECTED_OK = 153;

    /// <summary>
    /// R10-WP18 (F901 follow-up): the score the BUSCO / profile-completeness callers use (<see cref="Plan7ProfileHmm.SearchSequence"/> = <c>p7_pli_postDomainDef</c>:
    /// <c>max(seq_score, sum_score)</c>) against the real hmmsearch --max sequence score. Counts rows within the 0.1-bit rounding of tblout; the documented residue is the
    /// domain decomposition (stochastic-traceback clustering differences), listed per row in the test output.
    /// </summary>
    [Test]
    public void SearchSequence_BitScore_MatchesHmmsearch_ResidueListed()
    {
        var (hmms, targets) = Load();
        int ok = 0, rows = 0, envOnlyOk = 0, missing = 0;
        var residue = new List<string>();
        foreach (var t in targets.Where(t => t.Max.ValueKind != JsonValueKind.Null))
        {
            rows++;
            double real = t.Max.GetProperty("score").GetDouble();
            var hit = hmms[t.Fam].SearchSequence(t.Seq);
            if (hit is null) { missing++; residue.Add($"{t.Name}: no domain (real {real})"); continue; }
            if (Math.Abs(hit.BitScore - real) <= 0.051) ok++;
            else residue.Add($"{t.Name}: {hit.BitScore:F2} vs real {real:F1}");
            if (Math.Abs(hmms[t.Fam].HmmSearchSequenceBitScore(t.Seq) - real) <= 0.051) envOnlyOk++;
        }

        TestContext.Out.WriteLine($"rows {rows} SearchSequence within 0.051: {ok}; HmmSearchSequenceBitScore: {envOnlyOk}; no-domain {missing}\n" + string.Join("\n", residue));
        Assert.That(ok, Is.GreaterThanOrEqualTo(EXPECTED_SEARCH_OK));
        Assert.That(ok, Is.GreaterThanOrEqualTo(envOnlyOk));
    }

    private const int EXPECTED_SEARCH_OK = 153;

    /// <summary>Envelopes (env from / env to) and per-domain scores of FindDomains against the real domain table.</summary>
    [Test]
    public void DomainEnvelopes_MatchHmmsearchDomtblout()
    {
        var (hmms, targets) = Load();
        int same = 0, rows = 0, scoreOk = 0;
        foreach (var t in targets.Where(t => t.Max.ValueKind != JsonValueKind.Null))
        {
            var got = hmms[t.Fam].FindDomains(t.Seq).OrderBy(d => d.EnvelopeStart).ToList();
            var real = t.Domains.OrderBy(d => d.Start).ToList();
            rows++;
            if (got.Count != real.Count) continue;
            if (got.Zip(real).All(p => p.First.EnvelopeStart == p.Second.Start && p.First.EnvelopeEnd == p.Second.End)) same++;
            if (got.Zip(real).All(p => Math.Abs(p.First.BitScore - p.Second.Score) <= 0.051)) scoreOk++;
        }

        TestContext.Out.WriteLine($"rows {rows} same envelopes {same} domain scores within 0.051 {scoreOk}");
        Assert.That(same, Is.GreaterThanOrEqualTo(EXPECTED_ENV));
        Assert.That(scoreOk, Is.GreaterThanOrEqualTo(EXPECTED_DOM));
    }

    private const int EXPECTED_ENV = 161;
    private const int EXPECTED_DOM = 154;
}
