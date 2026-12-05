using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-1): profile-HMM (BUSCO-style) completeness. Oracle:
/// tools/review/oracles/B10/profile_hmm_completeness_oracle.py (independent pure-Python unihit Forward/Backward + OA
/// alignment, and a transcription of BUSCO busco_tools/hmmer.py). Sources: HMMER3 generic_optacc.c / p7_domaindef.c /
/// p7_alidisplay.c (hmm from/to = first/last match state of the OA trace), BUSCO hmmer.py.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProfileCompleteness_Tests
{
    private static string Read(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var s = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        return new StreamReader(s).ReadToEnd();
    }

    private static string Sh3Text()
    {
        var asm = typeof(Plan7ProfileHmm).Assembly;
        using var s = asm.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        return new StreamReader(s).ReadToEnd();
    }

    private static IEnumerable<JsonElement> Lines(string suffix)
        => Read(suffix).Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => JsonDocument.Parse(l).RootElement);

    // ---- (1) HMM coordinates vs the independent OA oracle ----

    [Test]
    public void FindDomainHits_OaOracle_HmmAliCoordinatesAndStatePathMatch()
    {
        var hmm = Plan7ProfileHmm.Parse(Sh3Text());
        int n = 0;
        foreach (var c in Lines("profile_hmm_oa_oracle.jsonl"))
        {
            string seq = c.GetProperty("seq").GetString()!;
            int envFrom = c.GetProperty("env_from").GetInt32(), envTo = c.GetProperty("env_to").GetInt32();
            var hit = hmm.FindDomainHits(seq).Single(h => h.Envelope.EnvelopeStart == envFrom && h.Envelope.EnvelopeEnd == envTo);
            Assert.Multiple(() =>
            {
                Assert.That(hit.HmmFrom, Is.EqualTo(c.GetProperty("hmm_from").GetInt32()), "hmm from");
                Assert.That(hit.HmmTo, Is.EqualTo(c.GetProperty("hmm_to").GetInt32()), "hmm to");
                Assert.That(hit.AlignmentStart, Is.EqualTo(c.GetProperty("ali_from").GetInt32()), "ali from");
                Assert.That(hit.AlignmentEnd, Is.EqualTo(c.GetProperty("ali_to").GetInt32()), "ali to");
                Assert.That(hit.StatePath, Is.EqualTo(c.GetProperty("states").GetString()), "state path");
            });
            n++;
        }
        Assert.That(n, Is.EqualTo(16));
    }

    [Test]
    public void FindDomainHits_Invariants_AlignmentInsideEnvelopeAndProfile()
    {
        var hmm = Plan7ProfileHmm.Parse(Sh3Text());
        foreach (var c in Lines("profile_hmm_oa_oracle.jsonl"))
        {
            string seq = c.GetProperty("seq").GetString()!;
            var plain = hmm.FindDomains(seq);
            var hits = hmm.FindDomainHits(seq);
            Assert.That(hits.Select(h => h.Envelope), Is.EqualTo(plain), "FindDomainHits keeps the FindDomains envelopes");
            foreach (var h in hits)
            {
                Assert.That(h.HmmFrom, Is.InRange(1, h.HmmTo));
                Assert.That(h.HmmTo, Is.LessThanOrEqualTo(hmm.Length));
                Assert.That(h.AlignmentStart, Is.GreaterThanOrEqualTo(h.Envelope.EnvelopeStart));
                Assert.That(h.AlignmentEnd, Is.LessThanOrEqualTo(h.Envelope.EnvelopeEnd));
                Assert.That(h.StatePath.Count(ch => ch != 'D'), Is.EqualTo(h.AlignmentEnd - h.AlignmentStart + 1), "M+I columns = aligned residues");
                Assert.That(h.StatePath.Count(ch => ch != 'I'), Is.EqualTo(h.HmmTo - h.HmmFrom + 1), "M+D columns = model span");
                Assert.That(h.StatePath[0], Is.EqualTo('M'));
                Assert.That(h.StatePath[^1], Is.EqualTo('M'));
            }
        }
    }

    [Test]
    public void SearchSequence_PlantedDomain_ScoreAtLeastDomainScoreAndEmptyForNoDomain()
    {
        var hmm = Plan7ProfileHmm.Parse(Sh3Text());
        string dom = "VALYDYEAEESDELSFKKGDVIIVLEKSEDGWWKGRLKDGGKEGLIPS";
        var hit = hmm.SearchSequence("MKQ" + dom + "GGSR")!;
        Assert.That(hit.Domains, Has.Count.EqualTo(1));
        Assert.That(hit.BitScore, Is.GreaterThan(30));
        Assert.That(hit.PValue, Is.LessThan(1e-5));
        Assert.That(hmm.SearchSequence(""), Is.Null);
    }

    // ---- (2) ORF segments ----

    [Test]
    public void FindOrfSegments_SplitsAtStops_CoordinatesTranslateToSegment()
    {
        string dna = "ATGGCTTAAGGTTGTCATTGATTTCCCGGGAAATAGCATGGCTTGA";
        var segs = FindOrfSegments([("s", dna)]);
        Assert.That(segs, Is.Not.Empty);
        foreach (var s in segs)
        {
            string nt = dna.Substring(s.Start - 1, s.End - s.Start + 1);
            if (s.Strand == '-') nt = DnaSequence.GetReverseComplementString(nt);
            Assert.That(Translator.TranslateSixFrames(nt)[1].Sequence, Is.EqualTo(s.Protein), $"{s.Strand}{s.Frame} {s.Start}-{s.End}");
            Assert.That(s.Protein, Does.Not.Contain('*'));
        }
        Assert.That(segs.Any(s => s.Protein == "MA" && s.Strand == '+' && s.Start == 1 && s.End == 6), "first ORF segment before TAA");
    }

    // ---- (3) BUSCO logic ----

    [Test]
    public void SumHmmLen_BuscoExamples()
    {
        Assert.That(SumHmmLen([(1, 10), (5, 20), (30, 35)]), Is.EqualTo(26));
        Assert.That(SumHmmLen([(30, 35), (1, 10)]), Is.EqualTo(16));
        Assert.That(SumHmmLen([(1, 10), (2, 3)]), Is.EqualTo(10));
    }

    [Test]
    public void ParseCutoffs_Odb10Columns_SigmaZeroBecomesOne()
    {
        var scores = ParseBuscoScoreCutoffs("1at1 55.5\n\n2at1\t30\n");
        Assert.That(scores["1at1"], Is.EqualTo(55.5));
        Assert.That(scores["2at1"], Is.EqualTo(30));
        var len = ParseBuscoLengthCutoffs("1at1\t0.2\t0\t300.5\n2at1 0 7.5 120\n");
        Assert.That(len["1at1"], Is.EqualTo((300.5, 1.0)));
        Assert.That(len["2at1"], Is.EqualTo((120.0, 7.5)));
        Assert.Throws<FormatException>(() => ParseBuscoLengthCutoffs("a b c\n"));
    }

    [Test]
    public void ClassifyProfileDomainRows_BuscoOracleScenarios_MatchTranscription()
    {
        int n = 0;
        foreach (var c in Lines("busco_hmmer_oracle.jsonl"))
        {
            bool proteins = c.GetProperty("proteins").GetBoolean();
            var profs = c.GetProperty("profiles").EnumerateArray().ToList();
            var cutoffs = profs.ToDictionary(
                p => p.GetProperty("id").GetString()!,
                p => new BuscoProfileCutoff(p.GetProperty("score").GetDouble(), p.GetProperty("length").GetDouble(), p.GetProperty("sigma").GetDouble()));
            var rows = profs.Select(p => (Id: p.GetProperty("id").GetString()!, Rows: (IReadOnlyList<HmmerDomainRow>)p.GetProperty("rows").EnumerateArray()
                .Select(r => new HmmerDomainRow(r.GetProperty("target").GetString()!, r.GetProperty("tlen").GetInt32(), r.GetProperty("qlen").GetInt32(),
                    r.GetProperty("score").GetDouble(), r.GetProperty("hf").GetInt32(), r.GetProperty("ht").GetInt32(),
                    r.GetProperty("ef").GetInt32(), r.GetProperty("et").GetInt32())).ToList())).ToList();
            var report = ClassifyProfileDomainRows(rows, cutoffs, profs.Select(p => p.GetProperty("id").GetString()!).ToList(), proteins);
            var expect = c.GetProperty("expect");
            foreach (var (cls, name) in new[] { (BuscoProfileClass.Single, "single"), (BuscoProfileClass.Duplicated, "duplicated"),
                         (BuscoProfileClass.Fragmented, "fragmented"), (BuscoProfileClass.Missing, "missing") })
            {
                var got = report.Calls.Where(x => x.Class == cls).Select(x => x.ProfileId).Order(StringComparer.Ordinal).ToList();
                var exp = expect.GetProperty(name).EnumerateArray().Select(e => e.GetString()!).ToList();
                Assert.That(got, Is.EqualTo(exp), $"scenario {n} {name}");
            }
            Assert.That(report.Summary.TotalGenes, Is.EqualTo(profs.Count));
            n++;
        }
        Assert.That(n, Is.EqualTo(60));
    }

    [Test]
    public void ClassifyProfileDomainRows_ScoreBelowCutoff_IsMissing_AndZetaBoundaries()
    {
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["a"] = new(50, 100, 5) };
        HmmerDomainRow Row(string t, double sc, int from, int to) => new(t, 120, 120, sc, from, to, 1, 120);
        IReadOnlyList<HmmerDomainRow> low = [Row("x|c:1-300|+", 49.9, 1, 100)];
        Assert.That(ClassifyProfileDomainRows([("a", low)], cut, ["a"], false).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Missing));
        // matched length 90 → zeta (100-90)/5 = 2 → complete (boundary inclusive); 89 → zeta 2.2 → fragment; 111 → zeta -2.2 → very large (counts as complete).
        foreach (var (len, expected) in new[] { (90, BuscoProfileClass.Single), (89, BuscoProfileClass.Fragmented), (110, BuscoProfileClass.Single), (111, BuscoProfileClass.Single) })
        {
            IReadOnlyList<HmmerDomainRow> r = [Row("x|c:1-300|+", 60, 1, len)];
            Assert.That(ClassifyProfileDomainRows([("a", r)], cut, ["a"], false).Calls[0].Class, Is.EqualTo(expected), $"len {len}");
        }
        // two non-overlapping loci → duplicated; overlapping loci on the same contig keep only the longer-matching one
        IReadOnlyList<HmmerDomainRow> two = [Row("x|c:1-300|+", 60, 1, 100), Row("x|c:1000-1300|-", 59, 1, 100)];
        Assert.That(ClassifyProfileDomainRows([("a", two)], cut, ["a"], false).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Duplicated));
        IReadOnlyList<HmmerDomainRow> over = [Row("x|c:1-300|+", 60, 1, 100), Row("x|c:100-400|-", 59, 1, 100)];
        Assert.That(ClassifyProfileDomainRows([("a", over)], cut, ["a"], false).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Single));
        // 0.85 x best score filter: 40 < 0.85*60 → second copy dropped
        IReadOnlyList<HmmerDomainRow> weak = [Row("x|c:1-300|+", 60, 1, 100), Row("x|c:1000-1300|-", 50.9, 1, 100)];
        Assert.That(ClassifyProfileDomainRows([("a", weak)], cut, ["a"], false).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Single));
    }

    // ---- (4) planted-profile simulations ----

    [Test]
    public void AssessProfileCompleteness_PlantedGenomes_ClassifyAsPlanted()
    {
        var hmm = Plan7ProfileHmm.Parse(Sh3Text());
        var profile = new BuscoProfile("sh3at1", hmm, new BuscoProfileCutoff(15, 48, 4));
        int n = 0;
        foreach (var c in Lines("profile_hmm_planted.jsonl"))
        {
            string genome = c.GetProperty("genome").GetString()!;
            string expect = c.GetProperty("expect").GetString()!;
            var rep = AssessProfileCompleteness([("g", genome)], [profile]);
            var call = rep.Calls.Single();
            Assert.That(call.Class.ToString().ToLowerInvariant(), Is.EqualTo(expect), $"case {n} ({genome.Length} nt)");
            Assert.That(rep.Summary.TotalGenes, Is.EqualTo(1));
            if (expect == "duplicated") Assert.That(call.GeneIds, Has.Count.EqualTo(2));
            n++;
        }
        Assert.That(n, Is.EqualTo(12));
    }

    [Test]
    public void AssessProfileCompleteness_TextOverload_MatchesParsedOverload()
    {
        var c = Lines("profile_hmm_planted.jsonl").First(x => x.GetProperty("expect").GetString() == "single");
        string genome = c.GetProperty("genome").GetString()!;
        var r = AssessProfileCompleteness([("g", genome)], [("SH3_1", Sh3Text())], "SH3_1 15\n", "SH3_1 0.1 4 48\n");
        Assert.That((r.TotalGenes, r.CompleteSingleCopy, r.Missing), Is.EqualTo((1, 1, 0)));
    }

    [Test]
    public void AssessProfileCompleteness_Validation()
    {
        Assert.Throws<ArgumentNullException>(() => AssessProfileCompleteness(null!, new List<BuscoProfile>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssessProfileCompleteness([("g", "ACGT")], new List<BuscoProfile>(), 0));
        Assert.That(AssessProfileCompleteness([("g", "ACGT")], new List<BuscoProfile>()).Summary.TotalGenes, Is.EqualTo(0));
        Assert.Throws<ArgumentException>(() => AssessProfileCompleteness([("g", "ACGT")], [("nope", Sh3Text())], "x 1", "x 0 1 1"));
    }
}
