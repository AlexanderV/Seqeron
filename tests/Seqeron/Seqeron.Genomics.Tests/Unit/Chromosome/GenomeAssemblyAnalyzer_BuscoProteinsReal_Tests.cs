// ASSEMBLY-COMPLETE-001 (B10 R16-WP9, A23-6, F1385-F1389): BUSCO protein mode against real `busco -m proteins` 5.5.0 runs (apt busco 5.5.0-2, hmmer 3.4)
// on a 24-profile subset of bacteria_odb10. Oracle: tools/review/oracles/B10/busco_proteins_real_oracle.py (proteomes generated from the profile
// emissions: complete, duplicated, fragmented, tandem two-domain, extended, chimeric, identical copies, X/B/Z/J and U/O residues, lower case, terminal
// stop, decoys; two proteomes with `contig:start-end` ids). Corpora: TestData/Profile/busco_proteins_real_profiles.jsonl.gz (HMM text + cut-offs) and
// busco_proteins_real_oracle.jsonl.gz (proteome + frozen full_table.tsv rows).
// Sources: BUSCO 5.5.0 busco_tools/hmmer.py and base.py (read from the apt package), Easel esl_alphabet.c create_amino (U, O one-to-one degeneracies).

using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_BuscoProteinsReal_Tests
{
    private const string Letters20 = "ACDEFGHIKLMNPQRSTVWY";
    private static IReadOnlyList<BuscoProfile>? _profiles;

    internal static IReadOnlyList<BuscoProfile> Profiles => _profiles ??= OracleData.ReadRows("busco_proteins_real_profiles.jsonl")
        .Select(r =>
        {
            var len = r.GetProperty("length").EnumerateArray().Select(x => double.Parse(x.GetString()!, CultureInfo.InvariantCulture)).ToArray();
            return new BuscoProfile(r.GetProperty("id").GetString()!, Plan7ProfileHmm.Parse(r.GetProperty("hmm").GetString()!),
                new BuscoProfileCutoff(double.Parse(r.GetProperty("score").GetString()!, CultureInfo.InvariantCulture), len[2], len[1] == 0 ? 1 : len[1]));
        }).ToList();

    private static BuscoProfileClass Map(string status) => status switch
    {
        "Complete" => BuscoProfileClass.Single, "Duplicated" => BuscoProfileClass.Duplicated, "Fragmented" => BuscoProfileClass.Fragmented, _ => BuscoProfileClass.Missing,
    };

    private static readonly Lazy<List<JsonElement>> Cases = new(() => OracleData.ReadRows("busco_proteins_real_oracle.jsonl"));

    // one search per proteome (the search is the expensive part), shared by the tests below
    private static readonly Lazy<List<(JsonElement Case, ProfileCompletenessReport Report)>> Reports = new(()
        => Cases.Value.Select(c => (c, AssessProfileProteinCompleteness(Proteins(c), Profiles, BuscoDatasetVersion.Odb10, BuscoRelease.Busco5))).ToList());

    private static List<(string, string)> Proteins(JsonElement c) => c.GetProperty("proteins").EnumerateArray().Select(p => (p[0].GetString()!, p[1].GetString()!)).ToList();

    // Classes, gene sets and best scores of one proteome against the frozen full_table.tsv. Scores are exact for proteins made of the 20 letters (one-decimal
    // domtblout value); a gene containing X, B, Z or J is compared within 5 bits (ambiguity-code expected scores of hmmsearch are not ported, F1389).
    private static (int Bad, int Total) Compare(JsonElement c, ProfileCompletenessReport rep)
    {
        var byId = rep.Calls.ToDictionary(x => x.ProfileId);
        var seqOf = Proteins(c).ToDictionary(p => p.Item1, p => p.Item2);
        int bad = 0, total = 0;
        foreach (var g in c.GetProperty("full_table").EnumerateArray().GroupBy(r => r.GetProperty("busco").GetString()!))
        {
            total++;
            var rows = g.ToList();
            var want = Map(rows[0].GetProperty("status").GetString()!);
            var got = byId[g.Key];
            var wantGenes = rows.Where(r => r.GetProperty("sequence").ValueKind == JsonValueKind.String).Select(r => r.GetProperty("sequence").GetString()!).OrderBy(x => x, StringComparer.Ordinal).ToList();
            bool ok = got.Class == want && got.GeneIds.OrderBy(x => x, StringComparer.Ordinal).SequenceEqual(wantGenes);
            if (ok && want != BuscoProfileClass.Missing)
            {
                double wantScore = rows.Max(r => r.GetProperty("score").GetDouble());
                bool degenerate = wantGenes.Any(n => seqOf[n].ToUpperInvariant().Any(ch => ch != '*' && !Letters20.Contains(ch)));
                ok = Math.Abs(got.BestScore - wantScore) <= (degenerate ? 5.0 : 1e-9);
            }
            if (!ok) { bad++; TestContext.Out.WriteLine($"case {c.GetProperty("case").GetInt32()} {g.Key}: want {want} [{string.Join(",", wantGenes)}] got {got.Class} [{string.Join(",", got.GeneIds)}] score {got.BestScore}"); }
        }
        return (bad, total);
    }

    [Test]
    public void Busco5_ProteinMode_EqualsRealBusco_ClassesGenesAndScores_144ProfileCalls()
    {
        int bad = 0, total = 0;
        foreach (var (c, report) in Reports.Value)
        {
            var (b, t) = Compare(c, report);
            bad += b; total += t;
        }
        Assert.That(total, Is.EqualTo(144));
        Assert.That(bad, Is.EqualTo(0));
    }

    [Test]
    public void Busco5_ProteinMode_SummaryCountsEqualRealFullTable()
    {
        foreach (var (c, report) in Reports.Value)
        {
            var rows = c.GetProperty("full_table").EnumerateArray().GroupBy(r => r.GetProperty("busco").GetString()!).Select(g => g.First().GetProperty("status").GetString()!).ToList();
            var s = report.Summary;
            Assert.That((s.CompleteSingleCopy, s.CompleteDuplicated, s.Fragmented, s.Missing, s.TotalGenes),
                Is.EqualTo((rows.Count(x => x == "Complete"), rows.Count(x => x == "Duplicated"), rows.Count(x => x == "Fragmented"), rows.Count(x => x == "Missing"), 24)),
                $"case {c.GetProperty("case").GetInt32()}");
        }
    }

    // Selenocysteine U is scored as C and pyrrolysine O as K by hmmsearch (Easel one-to-one degeneracies): identical scores, no exception.
    [Test]
    public void UnusualResidues_UAndO_ScoreAsCAndK()
    {
        var p = Profiles[0].Profile;
        string s = string.Concat(Enumerable.Repeat("ACDEKGHIKLMNPCRSTVWY", 6));
        string u = s.Replace('C', 'U').Replace('K', 'O');
        Assert.That(p.SearchSequence(u)?.BitScore, Is.EqualTo(p.SearchSequence(s)?.BitScore));
    }

    // hmmsearch --domtblout prints the sequence score with one decimal and BUSCO parses that text: the printed value feeds the cut-off and the 85 % rule.
    [TestCase(165.5456, 165.5)]
    [TestCase(140.6951, 140.7)]
    [TestCase(-0.04, 0.0)]
    [TestCase(1234.5678, 1234.6)]
    public void DomtblScore_RoundsToOneDecimalAsPrinted(double raw, double printed) => Assert.That(DomtblScore(raw), Is.EqualTo(printed));

    // BUSCO 5.5.0 sums hmm_to - hmm_from (no +1); 6.1.0 takes the union of the HMM ranges + 1: a single row 1-80 of a profile with mean 100 and sigma 10
    // is zeta (100 - 79) / 10 = 2.1 (fragment) in 5.5.0 and (100 - 80) / 10 = 2.0 (complete) in 6.1.0.
    [Test]
    public void ReleaseRowHandling_SingleRow1To80_FragmentIn5_CompleteIn6()
    {
        var rows = new List<(string, IReadOnlyList<HmmerDomainRow>)> { ("p", [new HmmerDomainRow("g", 100, 100, 50.0, 1, 80, 1, 100)]) };
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["p"] = new(10.0, 100.0, 10.0) };
        Assert.That(ClassifyProfileDomainRows(rows, cut, ["p"], true, BuscoDatasetVersion.Odb10, BuscoRelease.Busco5).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Fragmented));
        Assert.That(ClassifyProfileDomainRows(rows, cut, ["p"], true, BuscoDatasetVersion.Odb10, BuscoRelease.Busco6).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Single));
    }

    // 5.5.0 counts the rows of a repeated domain twice: two rows 1-50 and 1-50 are size 98 (zeta 0.2, complete), the single row 1-50 is size 49 (fragment).
    [Test]
    public void Busco5_RepeatedDomainRows_AreSummed()
    {
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["p"] = new(10.0, 100.0, 10.0) };
        var two = new List<(string, IReadOnlyList<HmmerDomainRow>)> { ("p", [new("g", 200, 100, 50.0, 1, 50, 1, 50), new("g", 200, 100, 50.0, 1, 50, 101, 150)]) };
        var one = new List<(string, IReadOnlyList<HmmerDomainRow>)> { ("p", [new("g", 200, 100, 50.0, 1, 50, 1, 50)]) };
        Assert.That(ClassifyProfileDomainRows(two, cut, ["p"], true, BuscoDatasetVersion.Odb10, BuscoRelease.Busco5).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Single));
        Assert.That(ClassifyProfileDomainRows(one, cut, ["p"], true, BuscoDatasetVersion.Odb10, BuscoRelease.Busco5).Calls[0].Class, Is.EqualTo(BuscoProfileClass.Fragmented));
    }

    private static BuscoProfileClass Overlap(string idA, double scoreA, string idB, double scoreB)
    {
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["p"] = new(10.0, 100.0, 10.0) };
        var rows = new List<(string, IReadOnlyList<HmmerDomainRow>)>
        {
            ("p", [new(idA, 100, 100, scoreA, 1, 100, 1, 100), new(idB, 100, 100, scoreB, 1, 100, 1, 100)]),
        };
        return ClassifyProfileDomainRows(rows, cut, ["p"], true, BuscoDatasetVersion.Odb10, BuscoRelease.Busco5).Calls[0].Class;
    }

    // remove_overlaps (5.5.0, pandas): ids 'sequence:low-high' whose later start lies inside an earlier record lose against the better score.
    [Test]
    public void Busco5_OverlappingCoordinateIds_LowerScoreRemoved()
        => Assert.That(Overlap("c:100-900", 80.0, "c:200-300", 75.0), Is.EqualTo(BuscoProfileClass.Single));

    [Test]
    public void Busco5_NonOverlappingOrOtherSequenceIds_StayDuplicated()
    {
        Assert.That(Overlap("c:100-200", 80.0, "c:300-400", 75.0), Is.EqualTo(BuscoProfileClass.Duplicated));
        Assert.That(Overlap("c:100-900", 80.0, "d:200-300", 75.0), Is.EqualTo(BuscoProfileClass.Duplicated));
    }

    // ids that do not parse as 'seq:int-int' make the ValueError handler return every record unfiltered.
    [Test]
    public void Busco5_UnparsableIds_SkipOverlapFiltering()
    {
        Assert.That(Overlap("c:100-900", 80.0, "plain", 75.0), Is.EqualTo(BuscoProfileClass.Duplicated));
        Assert.That(Overlap("c:100-900", 80.0, "a:b:200-300", 75.0), Is.EqualTo(BuscoProfileClass.Duplicated));
        Assert.That(Overlap("c:100-900", 80.0, "c:x-300", 75.0), Is.EqualTo(BuscoProfileClass.Duplicated));
    }

    // Real `busco -m proteins` 5.5.0 on one protein under the ids 'c:100-200' and 'c:100-200_x' (equal coordinates, equal scores) reports the BUSCO Missing:
    // each record removes the other; for 'c:100-200' and 'c:150-300' (equal scores) the earlier-starting record stays Complete (frozen 2026-12 runs).
    [Test]
    public void Busco5_IdenticalCoordinatesAndScores_RemoveBoth_StaggeredStartKeepsTheFirst()
    {
        Assert.That(Overlap("c:100-200", 70.0, "c:100-200_x", 70.0), Is.EqualTo(BuscoProfileClass.Missing));
        Assert.That(Overlap("c:100-200", 70.0, "c:150-300", 70.0), Is.EqualTo(BuscoProfileClass.Single));
        Assert.That(Overlap("c:150-300", 70.0, "c:100-200", 70.0), Is.EqualTo(BuscoProfileClass.Single));
    }

    [Test]
    public void Busco5_RequiresOdb10AndProteinMode()
    {
        var rows = new List<(string, IReadOnlyList<HmmerDomainRow>)> { ("p", []) };
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["p"] = new(10.0, 100.0, 10.0) };
        Assert.Throws<ArgumentException>(() => ClassifyProfileDomainRows(rows, cut, ["p"], true, BuscoDatasetVersion.Odb12, BuscoRelease.Busco5));
        Assert.Throws<ArgumentException>(() => ClassifyProfileDomainRows(rows, cut, ["p"], false, BuscoDatasetVersion.Odb10, BuscoRelease.Busco5));
    }

    [Test]
    public void AssessProfileProteinCompleteness_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => AssessProfileProteinCompleteness(null!, Profiles));
        Assert.Throws<ArgumentNullException>(() => AssessProfileProteinCompleteness([("a", "MKV")], null!));
        Assert.Throws<ArgumentException>(() => AssessProfileProteinCompleteness([("a", "MKV"), ("a", "MKV")], Profiles));
        Assert.Throws<ArgumentException>(() => AssessProfileProteinCompleteness([("a b", "MKV")], Profiles));
        Assert.Throws<ArgumentException>(() => AssessProfileProteinCompleteness([("a", "")], Profiles));
        Assert.That(AssessProfileProteinCompleteness([("a", "MKV")], []).Summary.TotalGenes, Is.EqualTo(0));
    }
}
