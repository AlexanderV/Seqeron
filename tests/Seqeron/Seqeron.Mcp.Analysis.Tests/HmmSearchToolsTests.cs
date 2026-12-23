using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_protein_domains_hmm</c> and <c>hmmsearch</c> MCP tools. Oracle: hmmsearch 3.4 of the three
/// bundled Pfam profiles against 69 sequences with -Z 1000 (plan7_bundled_hmmsearch_oracle, written by
/// tools/review/oracles/B14/hmmer_bundled_domains_oracle.py); the single cases quote hmmsearch 3.4 --domtblout lines.
/// </summary>
[TestFixture]
public class HmmSearchToolsTests
{
    private const double Z = 1000;

    private static readonly (string Accession, string File)[] Profiles =
        [("PF00018", "PF00018_SH3_1.hmm"), ("PF00595", "PF00595_PDZ.hmm"), ("PF00400", "PF00400_WD40.hmm")];

    private sealed record Row(string Target, double SeqE, double SeqScore, double DomE, double DomScore, double DomBias, int From, int To);

    private static HmmSearchTargetInput[] _targets = null!;
    private static Dictionary<(string Accession, string Mode), Row[]> _runs = null!;

    [OneTimeSetUp]
    public void Load()
    {
        var targets = new List<HmmSearchTargetInput>();
        _runs = [];
        foreach (var r in OracleData.ReadRows("plan7_bundled_hmmsearch_oracle.jsonl"))
        {
            if (r.TryGetProperty("id", out var id))
                targets.Add(new HmmSearchTargetInput(id.GetString()!, r.GetProperty("seq").GetString()!));
            else
                _runs[(r.GetProperty("acc").GetString()!, r.GetProperty("mode").GetString()!)] = r.GetProperty("rows").EnumerateArray()
                    .Select(x => new Row(x[0].GetString()!, x[1].GetDouble(), x[2].GetDouble(), x[3].GetDouble(), x[4].GetDouble(), x[5].GetDouble(),
                        x[6].GetInt32(), x[7].GetInt32())).ToArray();
        }

        _targets = targets.ToArray();
    }

    private static string AllProfiles() => string.Concat(Profiles.Select(p => OracleData.ReadAllText(p.File)));

    private static HmmSearchTargetInput[] Targets(params string[] names) =>
        names.Select(n => _targets.Single(t => t.Name == n)).ToArray();

    // hmmsearch prints scores with one decimal and E-values with two significant digits; its floats add up to one unit
    // in the last printed place (tolerances of ProteinMotifFinder_BundledHmmsearchReal_Tests).
    private static void AssertScore(double actual, double printed, string what) => Assert.That(actual, Is.EqualTo(printed).Within(0.0601), what);

    private static void AssertEValue(double actual, double printed, string what) => Assert.That(actual, Is.EqualTo(printed).Within(6).Percent, what);

    #region find_protein_domains_hmm

    [Test]
    public void FindProteinDomainsHmm_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.FindProteinDomainsHmm("MKTAYIAKQR"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindProteinDomainsHmm(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindProteinDomainsHmm(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindProteinDomainsHmm("MKTAYIAKQR", databaseSize: -1));
    }

    [TestCase(null, "ga", 135)]
    [TestCase(10.0, "t10", 141)]
    public void FindProteinDomainsHmm_Binding_EqualsHmmsearch(double? minBitScore, string mode, int expectedDomains)
    {
        int domains = 0;
        Assert.Multiple(() =>
        {
            foreach (var target in _targets)
            {
                var items = AnalysisTools.FindProteinDomainsHmm(target.Sequence, minBitScore, Z).Items;
                foreach (var (accession, _) in Profiles)
                {
                    var expected = _runs[(accession, mode)].Where(r => r.Target == target.Name).OrderBy(r => r.From).ToArray();
                    var actual = items.Where(i => i.Accession == accession).ToArray();
                    Assert.That(actual.Select(i => (i.Start + 1, i.End + 1)), Is.EqualTo(expected.Select(r => (r.From, r.To))), $"{accession} {target.Name}");
                    foreach (var (item, row) in actual.Zip(expected))
                    {
                        AssertScore(item.Score, row.DomScore, $"{accession} {target.Name} {row.From}");
                        AssertEValue(item.EValue, row.DomE, $"{accession} {target.Name} {row.From}");
                        domains++;
                    }
                }
            }
        });
        Assert.That(domains, Is.EqualTo(expectedDomains));
    }

    #endregion

    #region hmmsearch

    [Test]
    public void HmmSearch_Schema_ValidatesCorrectly()
    {
        string hmm = OracleData.ReadAllText("PF00018_SH3_1.hmm");
        HmmSearchTargetInput[] targets = [new("t", "MKTAYIAKQR")];

        Assert.That(AnalysisTools.HmmSearch(hmm, targets).Profiles.Single().Hits, Is.Empty);
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmSearch("", targets));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmSearch(null!, targets));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmSearch(hmm, []));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmSearch(hmm, null!));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmSearch(hmm, [new("empty", "")]));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmSearch(hmm, targets, cutoff: "strict"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.HmmSearch(hmm, targets, maxEValue: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.HmmSearch(hmm, targets, z: 0));
        Assert.Throws<FormatException>(() => AnalysisTools.HmmSearch("not a profile", targets));
        string noTrustedCutoff = string.Join('\n', hmm.Split('\n').Where(l => !l.StartsWith("TC ", StringComparison.Ordinal)));
        Assert.Throws<InvalidOperationException>(() => AnalysisTools.HmmSearch(noTrustedCutoff, targets, cutoff: "tc"));
    }

    // One call: three profiles in one text. All 69 targets, 12 without filters (the full set is slow and is covered by
    // ProteinMotifFinder_BundledHmmsearchReal_Tests).
    [TestCase("ga", 69)]
    [TestCase("t10", 69)]
    [TestCase("max", 12)]
    public void HmmSearch_Binding_EqualsHmmsearch(string mode, int targetCount)
    {
        var targets = _targets.Take(targetCount).ToArray();
        var names = targets.Select(t => t.Name).ToHashSet();
        Assert.That(targets, Has.Length.EqualTo(targetCount));
        var result = mode switch
        {
            "ga" => AnalysisTools.HmmSearch(AllProfiles(), targets, cutoff: "ga", z: Z),
            "t10" => AnalysisTools.HmmSearch(AllProfiles(), targets, minScore: 10, minDomainScore: 10, z: Z),
            _ => AnalysisTools.HmmSearch(AllProfiles(), targets, noFilters: true, minScore: -1000, minDomainScore: -1000, z: Z),
        };

        Assert.That(result.Profiles.Select(p => p.Accession.Split('.')[0]), Is.EqualTo(Profiles.Select(p => p.Accession)));
        Assert.Multiple(() =>
        {
            foreach (var profile in result.Profiles)
            {
                string accession = profile.Accession.Split('.')[0];
                var rows = _runs[(accession, mode)].Where(r => names.Contains(r.Target)).ToLookup(r => r.Target);
                Assert.That(profile.Z, Is.EqualTo(Z));
                Assert.That(profile.DomZ, Is.EqualTo(profile.Hits.Length), "domZ = number of reported sequences");
                Assert.That(profile.Hits.Select(h => h.Name), Is.EquivalentTo(rows.Select(g => g.Key)), $"{mode} {accession}: targets");
                Assert.That(profile.Hits.Select(h => h.EValue), Is.Ordered, $"{mode} {accession}: order");
                foreach (var hit in profile.Hits)
                {
                    var expected = rows[hit.Name].OrderBy(r => r.From).ToArray();
                    string what = $"{mode} {accession} {hit.Name}";
                    AssertScore(hit.Score, expected[0].SeqScore, what);
                    AssertEValue(hit.EValue, expected[0].SeqE, what);
                    Assert.That(hit.Domains.Select(d => (d.EnvelopeFrom, d.EnvelopeTo)), Is.EqualTo(expected.Select(r => (r.From, r.To))), what);
                    foreach (var (domain, row) in hit.Domains.Zip(expected))
                    {
                        AssertScore(domain.Score, row.DomScore, what);
                        AssertScore(domain.Bias, row.DomBias, what);
                        AssertEValue(domain.IndependentEValue, row.DomE, what);
                    }
                }
            }
        });
    }

    // hmmsearch --domtblout PF00018_SH3_1.hmm (P12931 P46109 P62873), default options:
    // P46109  1.3e-25  76.6  0.3 | 1.3e-20  2e-20   60.0 0.1 | hmm 2-48   ali 130-175 env 129-175 !
    //                            | 2.3e-06  3.5e-06 14.4 0.0 | hmm 13-47  ali 255-287 env 249-288 !
    // P12931    1e-21  64.1  0.1 | 3.3e-21  4.9e-21 62.0 0.0 | hmm 1-48   ali 90-137  env 90-137  !
    //                            | 0.21     0.32    -1.5 0.0 | hmm 29-39  ali 148-158 env 145-161 ?
    [Test]
    public void HmmSearch_Defaults_MatchDomtblout()
    {
        var profile = AnalysisTools.HmmSearch(
            OracleData.ReadAllText("PF00018_SH3_1.hmm"), Targets("P12931", "P46109", "P62873")).Profiles.Single();

        var expected = new (double CE, double IE, double Score, double Bias, int[] Coordinates, bool Included)[]
        {
            (1.3e-20, 2e-20, 60.0, 0.1, [2, 48, 130, 175, 129, 175], true),
            (2.3e-06, 3.5e-06, 14.4, 0.0, [13, 47, 255, 287, 249, 288], true),
            (3.3e-21, 4.9e-21, 62.0, 0.0, [1, 48, 90, 137, 90, 137], true),
            (0.21, 0.32, -1.5, 0.0, [29, 39, 148, 158, 145, 161], false),
        };
        var domains = profile.Hits.SelectMany(h => h.Domains).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That((profile.Name, profile.Accession, profile.Description, profile.Length, profile.Z, profile.DomZ),
                Is.EqualTo(("SH3_1", "PF00018.35", "SH3 domain", 48, 3.0, 2.0)));
            Assert.That(profile.Hits.Select(h => (h.Name, h.Included, h.UnreportedDomains)), Is.EqualTo(new[] { ("P46109", true, 0), ("P12931", true, 0) }));
            AssertEValue(profile.Hits[0].EValue, 1.3e-25, "P46109");
            AssertScore(profile.Hits[0].Bias, 0.3, "P46109 bias");
            Assert.That(domains, Has.Length.EqualTo(4));
            foreach (var (d, e) in domains.Zip(expected))
            {
                Assert.That(new[] { d.HmmFrom, d.HmmTo, d.AlignmentFrom, d.AlignmentTo, d.EnvelopeFrom, d.EnvelopeTo }, Is.EqualTo(e.Coordinates));
                AssertEValue(d.ConditionalEValue, e.CE, "c-Evalue");
                AssertEValue(d.IndependentEValue, e.IE, "i-Evalue");
                AssertScore(d.Score, e.Score, "score");
                AssertScore(d.Bias, e.Bias, "bias");
                Assert.That(d.Included, Is.EqualTo(e.Included));
            }

            // Alignment lines of hmmsearch for P46109 domain 1.
            Assert.That(domains[0].AlignedTarget, Is.EqualTo("TLYDFPGNDAEDLPFKKGEILVIIEKPEEQWWSARNKD-GRVGMIPV"));
            Assert.That(domains[0].StatePath, Is.EqualTo(new string('M', 38) + "D" + new string('M', 8)));
        });
    }

    // hmmsearch --cut_ga prints one domain for P46109 and one for P12931 (GA 22.9 bits); the second ones stay below it.
    [Test]
    public void HmmSearch_CountsUnreportedDomains()
    {
        var hits = AnalysisTools.HmmSearch(
            OracleData.ReadAllText("PF00018_SH3_1.hmm"), Targets("P12931", "P46109"), cutoff: "GA").Profiles.Single().Hits;

        Assert.That(hits.Select(h => (h.Name, h.Domains.Length, h.UnreportedDomains)), Is.EqualTo(new[] { ("P46109", 1, 1), ("P12931", 1, 1) }));
    }

    // hmmsearch --nonull2 -E 1e-22 --domE 1e-6 on the same three proteins: P46109 only, 1.1e-25 76.8 0.0,
    // domain c-Evalue 6.2e-21, i-Evalue 1.9e-20, 60.1 bits.
    [Test]
    public void HmmSearch_ForwardsNull2AndEValueLimits()
    {
        var hit = AnalysisTools.HmmSearch(
            OracleData.ReadAllText("PF00018_SH3_1.hmm"), Targets("P12931", "P46109", "P62873"),
            maxEValue: 1e-22, maxDomainEValue: 1e-6, null2: false).Profiles.Single().Hits.Single();

        Assert.Multiple(() =>
        {
            Assert.That(hit.Name, Is.EqualTo("P46109"));
            AssertScore(hit.Score, 76.8, "sequence score");
            Assert.That(hit.Bias, Is.Zero);
            AssertEValue(hit.Domains[0].ConditionalEValue, 6.2e-21, "c-Evalue");
            AssertScore(hit.Domains[0].Score, 60.1, "domain score");
        });
    }

    // Same three proteins; '!' / '?' and E-values as hmmsearch prints them with the options in the comments.
    [Test]
    public void HmmSearch_ForwardsInclusionFilterAndSearchSpaceOptions()
    {
        string hmm = OracleData.ReadAllText("PF00018_SH3_1.hmm");
        HmmSearchTargetInput[] targets = Targets("P12931", "P46109", "P62873");
        static IEnumerable<bool> Included(HmmSearchToolResult r) => r.Profiles[0].Hits.SelectMany(h => h.Domains).Select(d => d.Included);
        static IEnumerable<string> Names(HmmSearchToolResult r) => r.Profiles[0].Hits.Select(h => h.Name);

        var inclusionE = AnalysisTools.HmmSearch(hmm, targets, inclusionEValue: 1e-23, inclusionDomainEValue: 1e-19); // --incE --incdomE
        var inclusionT = AnalysisTools.HmmSearch(hmm, targets, inclusionScore: 70, inclusionDomainScore: 20);          // --incT --incdomT
        var space = AnalysisTools.HmmSearch(hmm, targets, z: 100, domZ: 50);                                          // -Z --domZ
        var filtered = AnalysisTools.HmmSearch(hmm, targets, f3: 1e-22);                                              // --F3
        var byScore = AnalysisTools.HmmSearch(hmm, targets, minScore: 70, minDomainScore: 50);                        // -T --domT

        Assert.Multiple(() =>
        {
            Assert.That(inclusionE.Profiles[0].Hits.Select(h => h.Included), Is.EqualTo(new[] { true, false }));
            Assert.That(Included(inclusionE), Is.EqualTo(new[] { true, false, false, false }));
            Assert.That(Included(inclusionT), Is.EqualTo(new[] { true, false, false, false }));
            AssertEValue(space.Profiles[0].Hits[0].EValue, 4.4e-24, "E-value, Z = 100");
            AssertEValue(space.Profiles[0].Hits[0].Domains[0].ConditionalEValue, 3.3e-19, "c-Evalue, domZ = 50");
            Assert.That(Names(filtered), Is.EqualTo(new[] { "P46109" }));
            Assert.That(Names(byScore), Is.EqualTo(new[] { "P46109" }));
            Assert.That(byScore.Profiles[0].Hits[0].Domains, Has.Length.EqualTo(1));
        });
    }

    // hmmsearch [options] --domtblout PF00595_PDZ.hmm (O14908 Q14168): the targets each run reports. MSV P-values:
    // O14908 6.5e-7 (7.1e-7 with the bias filter), Q14168 2.3e-7 (2.4e-7). An MSV P-value below F2 skips the Viterbi filter.
    [TestCase("", "O14908 Q14168")]
    [TestCase("--F1 3e-7", "Q14168")]
    [TestCase("--F2 3e-7", "O14908 Q14168")]
    [TestCase("--F1 1e-12", "")]
    [TestCase("--F2 1e-12", "Q14168")]
    [TestCase("--F1 6.8e-7", "Q14168")]
    [TestCase("--F1 6.8e-7 --nobias", "O14908 Q14168")]
    public void HmmSearch_ForwardsFilterThresholdsAndBiasFilter(string hmmsearchOptions, string expectedTargets)
    {
        string[] words = hmmsearchOptions.Split(' ');
        double Threshold(string name, double standard) =>
            Array.IndexOf(words, name) is >= 0 and var i ? double.Parse(words[i + 1], CultureInfo.InvariantCulture) : standard;

        var hits = AnalysisTools.HmmSearch(
            OracleData.ReadAllText("PF00595_PDZ.hmm"), Targets("O14908", "Q14168"),
            f1: Threshold("--F1", 0.02), f2: Threshold("--F2", 1e-3), biasFilter: !words.Contains("--nobias")).Profiles.Single().Hits;

        Assert.That(string.Join(" ", hits.Select(h => h.Name).Order()), Is.EqualTo(expectedTargets));
    }

    // hmmsearch --cut_ga | --cut_tc | --cut_nc --domtblout on P12931 P46109 P62873; the TC and NC lines of the profile are
    // changed to "TC 63 61;" and "NC 12 14;" because in Pfam they lie within 0.1 bit of GA (22.9 22.9).
    [TestCase("ga", new[] { "P46109 129-175", "P12931 90-137" })]
    [TestCase("tc", new[] { "P12931 90-137" })]
    [TestCase("nc", new[] { "P46109 129-175", "P46109 249-288", "P12931 90-137" })]
    public void HmmSearch_ForwardsModelCutoff(string cutoff, string[] expectedDomains)
    {
        string hmm = string.Join('\n', OracleData.ReadAllText("PF00018_SH3_1.hmm").Split('\n').Select(line =>
            line.StartsWith("TC ", StringComparison.Ordinal) ? "TC    63 61;"
            : line.StartsWith("NC ", StringComparison.Ordinal) ? "NC    12 14;"
            : line));

        var hits = AnalysisTools.HmmSearch(hmm, Targets("P12931", "P46109", "P62873"), cutoff: cutoff).Profiles.Single().Hits;

        Assert.That(hits.SelectMany(h => h.Domains, (h, d) => $"{h.Name} {d.EnvelopeFrom}-{d.EnvelopeTo}"), Is.EqualTo(expectedDomains));
    }

    #endregion
}
