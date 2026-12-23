// PROTMOTIF-HMM-001 — the bundled-profile facade (FindDomainsByHmm, FindDomainHitsByHmm, ScoreDomainHmm, ScoreDomainHmmEValue, FindDomainEnvelopes)
// and the glocal core-model scores against real HMMER 3.4.
// plan7_bundled_hmmsearch_oracle: hmmsearch (apt hmmer 3.4+dfsg-2) of the three bundled profiles against 69 sequences (61 human UniProt proteins,
// the SH3 / PDZ / WD40 test domains, copies with B/Z/J/X/U/O, low-complexity / X / O / K runs); tools/review/oracles/B14/hmmer_bundled_domains_oracle.py.
// plan7_glocal_oracle: p7_GViterbi / p7_GForward of libhmmer 3.4 on the uniglocal, L = 0 core profile; tools/review/oracles/B14/hmmer_glocal_oracle.c.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
[Category("PROTMOTIF-HMM-001")]
public class ProteinMotifFinder_BundledHmmsearchReal_Tests
{
    private const double Z = 1000;
    private static readonly string[] Accessions = ["PF00018", "PF00595", "PF00400"];

    private sealed record Row(string Target, double SeqE, double SeqScore, double DomE, double DomScore, double DomBias, int From, int To);

    private static List<(string Id, string Seq)> _proteins = null!;
    private static Dictionary<(string Acc, string Mode), List<Row>> _runs = null!;

    [OneTimeSetUp]
    public void Load()
    {
        _proteins = [];
        _runs = [];
        foreach (var r in OracleData.ReadRows("plan7_bundled_hmmsearch_oracle.jsonl"))
        {
            if (r.TryGetProperty("id", out var id)) _proteins.Add((id.GetString()!, r.GetProperty("seq").GetString()!));
            else
                _runs[(r.GetProperty("acc").GetString()!, r.GetProperty("mode").GetString()!)] = r.GetProperty("rows").EnumerateArray()
                    .Select(x => new Row(x[0].GetString()!, x[1].GetDouble(), x[2].GetDouble(), x[3].GetDouble(), x[4].GetDouble(), x[5].GetDouble(),
                        x[6].GetInt32(), x[7].GetInt32())).ToList();
        }
    }

    // hmmsearch prints scores with one decimal and E-values with two significant digits; its floats add up to one unit in the last printed place.
    private static void AssertScore(double actual, double printed, string what) => Assert.That(actual, Is.EqualTo(printed).Within(0.0601), what);

    private static void AssertEValue(double actual, double printed, string what) => Assert.That(actual, Is.EqualTo(printed).Within(6).Percent, what);

    private static void AssertDomains(string mode, Func<string, List<ProteinMotifFinder.ProteinDomainHit>> find, int expectedDomains)
    {
        int domains = 0;
        Assert.Multiple(() =>
        {
            foreach (var (id, seq) in _proteins)
            {
                var hits = find(seq);
                foreach (string acc in Accessions)
                {
                    var expected = _runs[(acc, mode)].Where(r => r.Target == id).OrderBy(r => r.From).ToList();
                    var actual = hits.Where(h => h.Accession == acc).ToList();
                    Assert.That(actual.Select(h => (h.Start + 1, h.End + 1)), Is.EqualTo(expected.Select(r => (r.From, r.To))), $"{mode} {acc} {id}: envelopes");
                    foreach (var (h, r) in actual.Zip(expected))
                    {
                        AssertScore(h.Score, r.DomScore, $"{mode} {acc} {id} {r.From}: score");
                        AssertEValue(h.EValue, r.DomE, $"{mode} {acc} {id} {r.From}: i-Evalue");
                        domains++;
                    }
                }
            }
        });
        Assert.That(domains, Is.EqualTo(expectedDomains));
    }

    [Test]
    public void FindDomainHitsByHmm_Default_EqualsHmmsearchCutGa()
        => AssertDomains("ga", s => ProteinMotifFinder.FindDomainHitsByHmm(s, Z).ToList(), 135);

    [Test]
    public void FindDomainHitsByHmm_BitThreshold_EqualsHmmsearchT()
        => AssertDomains("t10", s => ProteinMotifFinder.FindDomainHitsByHmm(s, Z, minBitScore: 10).ToList(), 141);

    [Test]
    public void FindDomainsByHmm_ReportsTheSameDomainsAsFindDomainHitsByHmm()
    {
        string src = _proteins.Single(p => p.Id == "P12931").Seq;
        var sh3 = ProteinMotifFinder.FindDomainsByHmm(src).Single();

        // Before the B14 review the SH3 domain of full-length human SRC was not found (whole-protein glocal score).
        Assert.That((sh3.Name, sh3.Accession, sh3.Start + 1, sh3.End + 1), Is.EqualTo(("SH3", "PF00018", 90, 137)));
        AssertScore(sh3.Score, 62.0, "domain score");
        foreach (var (_, seq) in _proteins.Take(12))
        {
            Assert.That(ProteinMotifFinder.FindDomainsByHmm(seq).Select(d => (d.Accession, d.Start, d.End, d.Score)),
                Is.EqualTo(ProteinMotifFinder.FindDomainHitsByHmm(seq).Select(d => (d.Accession, d.Start, d.End, d.Score))));
            Assert.That(ProteinMotifFinder.FindDomainsByHmm(seq, 10).Select(d => (d.Accession, d.Start, d.End, d.Score)),
                Is.EqualTo(ProteinMotifFinder.FindDomainHitsByHmm(seq, 1, 10).Select(d => (d.Accession, d.Start, d.End, d.Score))));
        }
    }

    [TestCase("PF00018")]
    [TestCase("PF00595")]
    [TestCase("PF00400")]
    public void ScoreDomainHmmEValue_And_FindDomainEnvelopes_EqualHmmsearchMax(string acc)
    {
        Assert.Multiple(() =>
        {
            foreach (var (id, seq) in _proteins)
            {
                var rows = _runs[(acc, "max")].Where(r => r.Target == id).OrderBy(r => r.From).ToList();
                var envelopes = ProteinMotifFinder.FindDomainEnvelopes(seq, acc);
                Assert.That(envelopes.Select(e => (e.EnvelopeStart, e.EnvelopeEnd)), Is.EqualTo(rows.Select(r => (r.From, r.To))), $"{acc} {id}: envelopes");
                foreach (var (e, r) in envelopes.Zip(rows))
                {
                    AssertScore(e.BitScore, r.DomScore, $"{acc} {id} {r.From}: domain score");
                    AssertScore(e.BiasBits, r.DomBias, $"{acc} {id} {r.From}: domain bias");
                }

                var (bits, eValue) = ProteinMotifFinder.ScoreDomainHmmEValue(seq, acc, Z);
                Assert.That(bits, Is.EqualTo(ProteinMotifFinder.ScoreDomainHmm(seq, acc)));
                if (rows.Count > 0)
                {
                    AssertScore(bits, rows[0].SeqScore, $"{acc} {id}: sequence score");
                    AssertEValue(eValue, rows[0].SeqE, $"{acc} {id}: sequence E-value");
                }
                else
                    Assert.That(bits, Is.LessThan(5).And.Not.NaN, $"{acc} {id}: hmmsearch defines no domain");
            }
        });
    }

    [Test]
    public void GlocalScores_EqualHmmerUniglocalCoreProfile()
    {
        var sequences = _proteins.ToDictionary(p => p.Id, p => p.Seq);
        int rows = 0;
        Assert.Multiple(() =>
        {
            foreach (var r in OracleData.ReadRows("plan7_glocal_oracle.jsonl"))
            {
                string acc = r.GetProperty("acc").GetString()!, id = r.GetProperty("id").GetString()!;
                var hmm = ProteinMotifFinder.GetBundledDomainProfile(acc);
                double viterbi = r.GetProperty("vitCore").GetDouble(), forward = r.GetProperty("fwdCore").GetDouble();
                // HMMER accumulates in float: up to half an ulp per residue (P00519: the same recurrence in float32 gives HMMER's -784.5515, in
                // float64 -784.5613). Forward adds the table-driven log-sum (p7_FLogsum).
                double rounding = 1e-3 + sequences[id].Length * Math.Pow(2, -24) * Math.Abs(viterbi);
                Assert.That(hmm.ViterbiScore(sequences[id]), Is.EqualTo(viterbi).Within(rounding), $"{acc} {id} Viterbi");
                Assert.That(hmm.ForwardScore(sequences[id]), Is.EqualTo(forward).Within(5e-3 + 1e-4 * Math.Abs(forward)), $"{acc} {id} Forward");
                rows++;
            }
        });
        Assert.That(rows, Is.EqualTo(207));
    }

    // Easel create_amino: O = K, U = C. hmmsearch --max scores K x 50 and O x 50 identically against PF00595 (-3.6 bits); X x 50 differs.
    [Test]
    public void PyrrolysineAndSelenocysteine_ScoreAsLysineAndCysteine()
    {
        string k = new('K', 50), o = new('O', 50), c = new('C', 50), u = new('U', 50), x = new('X', 50);
        var hmm = ProteinMotifFinder.GetBundledDomainProfile("PF00018");
        Assert.Multiple(() =>
        {
            AssertScore(ProteinMotifFinder.ScoreDomainHmm(o, "PF00595"), -3.6, "hmmsearch O x 50");
            Assert.That(ProteinMotifFinder.ScoreDomainHmm(o, "PF00595"), Is.EqualTo(ProteinMotifFinder.ScoreDomainHmm(k, "PF00595")));
            Assert.That(hmm.ViterbiScore(o), Is.EqualTo(hmm.ViterbiScore(k)));
            Assert.That(hmm.ViterbiScore(u), Is.EqualTo(hmm.ViterbiScore(c)));
            Assert.That(hmm.ViterbiScore(o), Is.EqualTo(-36.25943).Within(1e-3), "p7_GViterbi O x 50");
            Assert.That(hmm.ViterbiScore(x), Is.EqualTo(-46.58408).Within(1e-3), "p7_GViterbi X x 50");
        });
    }

    [Test]
    public void Facade_EdgeCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.FindDomainHitsByHmm("", 1, 0), Is.Empty);
            Assert.That(ProteinMotifFinder.ScoreDomainHmm("", "PF00018"), Is.EqualTo(double.NegativeInfinity));
            Assert.That(ProteinMotifFinder.ScoreDomainHmmEValue("", "PF00018", 7).EValue, Is.EqualTo(7), "P = 1");
            Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainHitsByHmm("MK", -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainHitsByHmm("MK", double.NaN, 5));
            Assert.Throws<ArgumentException>(() => ProteinMotifFinder.GetBundledDomainProfile("PF00001"));
            Assert.Throws<ArgumentNullException>(() => ProteinMotifFinder.GetBundledDomainProfile(null!));
        });
    }
}
