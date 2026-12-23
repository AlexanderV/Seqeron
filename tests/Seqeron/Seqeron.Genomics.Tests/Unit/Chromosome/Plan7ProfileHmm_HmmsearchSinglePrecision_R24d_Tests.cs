// B10 R24d (F2290-F2299): domain definition of hmmsearch 3.4 in the single-precision striped SSE arithmetic (p7_Forward / p7_Backward / p7_Decoding /
// p7_StochasticTrace / p7_Null2_* / p7_OATrace and the float sums of p7_Pipeline). Oracle: tools/review/oracles/B10/hmmer_r24d_sp_oracle.py: 22 targets of
// freshly generated real runs on which the previous double-precision port differed from hmmsearch (domain count, envelope, coordinates, score, bias; five
// of them hmmsearch does not report at all). Frozen: hmmer_r24d_sp_oracle.jsonl.gz.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class Plan7ProfileHmm_HmmsearchSinglePrecision_R24d_Tests
{
    private static IEnumerable<JsonElement> Rows()
    {
        using var stream = OracleData.Open("hmmer_r24d_sp_oracle.jsonl");
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            yield return doc.RootElement.Clone();
        }
    }

    [Test]
    public void BorderlineTargets_HaveTheDomainDefinitionOfHmmsearch()
    {
        var mismatches = new List<string>();
        int rows = 0, domains = 0, unreported = 0;
        foreach (var row in Rows())
        {
            rows++;
            string name = row.GetProperty("name").GetString()!;
            var hmm = Plan7ProfileHmm.Parse(row.GetProperty("hmm").GetString()!);
            var filters = row.TryGetProperty("max", out _) ? Plan7ProfileHmm.Plan7SearchOptions.Max : new Plan7ProfileHmm.Plan7SearchOptions();
            var result = hmm.HmmSearch(new[] { (name, row.GetProperty("seq").GetString()!) },
                new Plan7ProfileHmm.HmmSearchOptions(E: 1e9, DomE: 1e9, Filters: filters));
            var real = row.GetProperty("hit");
            if (real.ValueKind == JsonValueKind.Null)
            {
                unreported++;
                if (result.Hits.Count != 0) mismatches.Add($"{name}: reported, hmmsearch does not report it");
                continue;
            }

            if (result.Hits.Count != 1) { mismatches.Add($"{name}: not reported"); continue; }
            var hit = result.Hits[0];
            void Near(string what, double got, double expected)
            {
                if (Math.Abs(got - expected) > 0.05 + 1e-5) mismatches.Add($"{name} {what}: {got:F3} vs {expected}");
            }

            Near("score", hit.Hit.BitScore, real.GetProperty("score").GetDouble());
            Near("bias", hit.Hit.BiasBits, real.GetProperty("bias").GetDouble());
            var expectedDomains = row.GetProperty("doms").EnumerateArray().ToList();
            if (hit.Domains.Count != expectedDomains.Count) { mismatches.Add($"{name}: domains {hit.Domains.Count} vs {expectedDomains.Count}"); continue; }
            for (int i = 0; i < expectedDomains.Count; i++)
            {
                domains++;
                var d = hit.Domains[i].Hit;
                var x = expectedDomains[i];
                int[] Pair(string key) => x.GetProperty(key).EnumerateArray().Select(v => v.GetInt32()).ToArray();
                Assert.Multiple(() =>
                {
                    Assert.That(new[] { d.Envelope.EnvelopeStart, d.Envelope.EnvelopeEnd }, Is.EqualTo(Pair("env")), $"{name} dom{i} env");
                    Assert.That(new[] { d.AlignmentStart, d.AlignmentEnd }, Is.EqualTo(Pair("ali")), $"{name} dom{i} ali");
                    Assert.That(new[] { d.HmmFrom, d.HmmTo }, Is.EqualTo(Pair("hmm")), $"{name} dom{i} hmm");
                });
                Near($"dom{i} score", d.Envelope.BitScore, x.GetProperty("score").GetDouble());
                Near($"dom{i} bias", d.Envelope.BiasBits, x.GetProperty("bias").GetDouble());
            }
        }

        Assert.That(rows, Is.EqualTo(22));
        Assert.That(unreported, Is.EqualTo(5));
        Assert.That(domains, Is.GreaterThan(100));
        Assert.That(mismatches, Is.Empty);
    }

    /// <summary>
    /// The single-precision path is the SSE one: the sequence score is a float value, degenerate and one-to-one codes are accepted, and the model sizes around the
    /// stripe boundaries (Q = max(2, (M-1)/4+1), the serial / early-exit D-D passes split at M = 100) keep scores within float tolerance of the generic double Forward.
    /// </summary>
    [TestCase(1)] [TestCase(2)] [TestCase(5)] [TestCase(8)] [TestCase(9)] [TestCase(99)] [TestCase(100)] [TestCase(130)]
    public void ModelSizesAroundTheStripes_EnvelopeAgreesWithDoubleForward(int m)
    {
        var rng = new Random(2290 + m);
        const string aa = "ACDEFGHIKLMNPQRSTVWY";
        var consensus = new int[m];
        for (int k = 0; k < m; k++) consensus[k] = rng.Next(20);
        var text = new System.Text.StringBuilder("HMMER3/f [test]\nNAME  t\nLENG  " + m + "\nALPH  amino\nHMM  " + string.Join(' ', aa.ToCharArray()) + "\n       m->m m->i m->d i->m i->i d->m d->d\n");
        string N(double p) => p <= 0 ? "*" : (-Math.Log(p)).ToString("F5", System.Globalization.CultureInfo.InvariantCulture);
        string flat = string.Join(' ', Enumerable.Repeat(N(0.05), 20));
        string Transitions(bool first, bool last) => last
            ? $"{N(0.98)} {N(0.02)} * {N(0.6)} {N(0.4)} {N(1.0)} *"
            : $"{N(0.96)} {N(0.02)} {N(0.02)} {N(0.6)} {N(0.4)} {(first ? $"{N(1.0)} *" : $"{N(0.6)} {N(0.4)}")}";
        text.Append(flat).Append('\n').Append(Transitions(true, false)).Append('\n');
        for (int k = 1; k <= m; k++)
        {
            text.Append(k).Append(' ').Append(string.Join(' ', Enumerable.Range(0, 20).Select(a => N(a == consensus[k - 1] ? 0.81 : 0.01)))).Append(" - - - - -\n");
            text.Append(flat).Append('\n').Append(Transitions(false, k == m)).Append('\n');
        }

        var hmm = Plan7ProfileHmm.Parse(text.Append("//\n").ToString());
        string flank = "UOXBZJ";
        string sequence = flank + new string(consensus.Select(a => aa[a]).ToArray()) + flank;

        var hit = hmm.SearchSequence(sequence);
        var envelopes = hmm.FindDomains(sequence);

        if (m < 5)
        {
            // a model of one or two nodes may not open a region; it must still not throw and both entry points must agree
            Assert.That(hit is null, Is.EqualTo(envelopes.Count == 0));
            return;
        }

        Assert.That(hit, Is.Not.Null);
        Assert.That(envelopes, Has.Count.EqualTo(1));
        Assert.That(envelopes[0].EnvelopeStart, Is.LessThanOrEqualTo(flank.Length + 1));
        Assert.That(envelopes[0].EnvelopeEnd, Is.GreaterThanOrEqualTo(flank.Length + m));
        Assert.That(hit!.BitScore, Is.EqualTo((double)(float)hit.BitScore), "float arithmetic of p7_Pipeline");
        Assert.That(hit.Domains[0].HmmFrom, Is.EqualTo(1));
        Assert.That(hit.Domains[0].HmmTo, Is.EqualTo(m));
        double generic = hmm.LocalForwardBitScore(sequence);
        Assert.That(hit.BitScore + hit.BiasBits, Is.EqualTo(generic).Within(0.01));
    }
}
