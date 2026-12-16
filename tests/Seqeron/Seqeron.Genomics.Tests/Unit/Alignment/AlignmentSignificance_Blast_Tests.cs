using System.Globalization;
using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114, F491, R15-14): BLAST+ composition-based statistics and sum statistics through <see cref="AlignmentSignificance"/>.
/// Oracle 1: NCBI BLAST+ 2.12.0 <c>blastp -db -seg no -soft_masking false -evalue 10 -gapopen G -gapextend E -comp_based_stats 0|1|2|3 -outfmt 5</c> on 320 generated protein pairs
/// (scripts/alignment/generate_blastp_cbs_oracle.py: 7 composition kinds, 11 BLOSUM62 gap-cost pairs, a quarter of the pairs against 2 - 4 subjects): 1 280 pair-mode cases, 3 976 HSP rows;
/// every field is compared as the string BLAST prints (bit score and E-value at 6 significant digits).
/// Oracle 2: the B10 tblastn <c>-sum_stats true</c> corpus (TestData/Assembly/tblastn_sumstats_oracle.jsonl), extended here by feeding the recorded HSP sets of one subject to
/// <see cref="AlignmentSignificance.SumStatistics"/>. blastp has no sum statistics (<c>-sum_stats</c> is an unknown argument of blastp 2.12.0).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class AlignmentSignificance_Blast_Tests
{
    private static string G6(double d) => d.ToString("G6", CultureInfo.InvariantCulture).Replace("E", "e", StringComparison.Ordinal);

    private static List<string[]> ReadTable(string resource)
    {
        using var stream = TestDataResource.Open(resource) ?? throw new InvalidOperationException(resource);
        using var reader = new StreamReader(stream);
        reader.ReadLine();
        var rows = new List<string[]>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length > 0)
                rows.Add(line.Split('\t'));
        }

        return rows;
    }

    private static readonly Lazy<(List<string[]> Pairs, Dictionary<(string, string), List<string>> Rows)> Oracle = new(() =>
    {
        var pairs = ReadTable("Seqeron.Genomics.Tests.TestData.Alignment.blastp_cbs_oracle_pairs.tsv");
        var rows = ReadTable("Seqeron.Genomics.Tests.TestData.Alignment.blastp_cbs_oracle.tsv")
            .GroupBy(c => (c[0], c[1]))
            .ToDictionary(g => g.Key, g => g.Select(c => string.Join("|", c.Skip(2))).ToList());
        return (pairs, rows);
    });

    private static List<string> Run(string[] pair, int mode)
    {
        var subjects = pair[5].Split(',').Select(x =>
        {
            int i = x.IndexOf(':', StringComparison.Ordinal);
            return (x[..i], x[(i + 1)..]);
        }).ToList();
        return AlignmentSignificance.BlastpSignificance(pair[4], subjects, mode, 10.0, int.Parse(pair[2], CultureInfo.InvariantCulture), int.Parse(pair[3], CultureInfo.InvariantCulture))
            .Select(h => string.Join("|", h.SubjectId, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, G6(h.BitScore), G6(h.EValue), h.Identities, h.Positives, h.Columns))
            .ToList();
    }

    [Test]
    public void OracleCorpus_HasThe320Pairs_And3976HspRows()
    {
        var (pairs, rows) = Oracle.Value;
        Assert.That(pairs, Has.Count.EqualTo(320));
        Assert.That(rows.Values.Sum(v => v.Count), Is.EqualTo(3976));
        Assert.That(pairs.Select(p => (p[2], p[3])).Distinct().Count(), Is.EqualTo(11), "11 gap-cost pairs");
        Assert.That(pairs.Select(p => p[1]).Distinct().Count(), Is.EqualTo(7), "7 composition kinds");
    }

    [TestCase(0)]
    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void BlastpSignificance_EveryPair_IsByteEqualToBlastp_ForTheMode(int mode)
    {
        var (pairs, rows) = Oracle.Value;
        var mismatches = new List<string>();
        foreach (var p in pairs)
        {
            rows.TryGetValue((p[0], mode.ToString(CultureInfo.InvariantCulture)), out var expected);
            if (!Run(p, mode).SequenceEqual(expected ?? []))
                mismatches.Add($"pair {p[0]} ({p[1]}, gap {p[2]}/{p[3]})");
        }

        Assert.That(mismatches, Is.Empty, "320 pairs, every HSP, byte for byte");
    }

    [Test]
    public void BlastpSignificance_ModeZero_EqualsSpougeSignificance_OfTheReportedScores()
    {
        var (pairs, _) = Oracle.Value;
        int checkedHsps = 0;
        foreach (var p in pairs.Where(p => !p[5].Contains(',', StringComparison.Ordinal)).Take(60))
        {
            string subject = p[5][(p[5].IndexOf(':', StringComparison.Ordinal) + 1)..];
            int open = int.Parse(p[2], CultureInfo.InvariantCulture), ext = int.Parse(p[3], CultureInfo.InvariantCulture);
            foreach (var h in AlignmentSignificance.BlastpSignificance(p[4], [("s1", subject)], 0, 10.0, open, ext))
            {
                var r = AlignmentSignificance.SpougeSignificance(h.Score, "BLOSUM62", open, ext, p[4].Length, subject.Length, subject.Length);
                Assert.That(G6(r.EValue), Is.EqualTo(G6(h.EValue)));
                Assert.That(G6(r.BitScore), Is.EqualTo(G6(h.BitScore)));
                checkedHsps++;
            }
        }

        Assert.That(checkedHsps, Is.GreaterThan(60));
    }

    [Test]
    public void BlastpSignificance_CompositionBiasedPair_ChangesScore_UnderModesOneToThree()
    {
        var (pairs, rows) = Oracle.Value;
        var p = pairs.First(x => x[1] == "biasboth");
        string key0 = string.Join("|", rows[(p[0], "0")].First().Split('|').Skip(5).Take(1));
        var scores = Enumerable.Range(0, 4).Select(m => rows[(p[0], m.ToString(CultureInfo.InvariantCulture))].First().Split('|')[5]).ToList();
        Assert.That(scores.Distinct().Count(), Is.GreaterThan(1), "the composition adjustment moves the score of a biased pair: " + string.Join(",", scores) + " / " + key0);
    }

    [Test]
    public void BlastpSignificance_RejectsUnknownMode_AndUntabulatedGapCosts()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentSignificance.BlastpSignificance("MKV", [("s", "MKV")], 4));
        Assert.Throws<ArgumentException>(() => AlignmentSignificance.BlastpSignificance("MKV", [("s", "MKV")], 2, 10, 5, 5));
        Assert.Throws<ArgumentNullException>(() => AlignmentSignificance.BlastpSignificance(null!, []));
    }

    [Test]
    public void StableSort_KeepsTheInputOrderOfEqualElements_AsGlibcQsortDoes()
    {
        // The C# List.Sort is unstable; the endpoint purge of BLAST keeps the first of two equal HSPs, which the stable sort reproduces (root cause of the 'lowc 13/1' pairs).
        var list = Enumerable.Range(0, 200).Select(i => (Key: i % 3, Order: i)).ToList();
        var method = typeof(BlastProteinExtension).GetMethod("StableSort", BindingFlags.NonPublic | BindingFlags.Static)!.MakeGenericMethod(typeof((int Key, int Order)));
        method.Invoke(null, [list, (Comparison<(int Key, int Order)>)((a, b) => a.Key.CompareTo(b.Key))]);
        for (int i = 1; i < list.Count; i++)
        {
            Assert.That(list[i - 1].Key, Is.LessThanOrEqualTo(list[i].Key));
            if (list[i - 1].Key == list[i].Key)
                Assert.That(list[i - 1].Order, Is.LessThan(list[i].Order));
        }
    }

    // ------------------------------------------------------------------ sum statistics

    private sealed record Oracle2(string Marker, (string Id, string Seq)[] Contigs, JsonElement On);

    private static List<Oracle2> LoadSumOracle()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("tblastn_sumstats_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<Oracle2>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement.Clone();
            list.Add(new Oracle2(r.GetProperty("marker").GetString()!,
                r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray(), r.GetProperty("sum_on")));
        }

        return list;
    }

    private static AlignmentSignificance.TranslatedHsp ToTranslated(JsonElement h, int nucLength)
    {
        int s = h.GetProperty("sstart").GetInt32(), e = h.GetProperty("send").GetInt32();
        int q0 = h.GetProperty("qstart").GetInt32() - 1, q1 = h.GetProperty("qend").GetInt32();
        int score = h.GetProperty("score").GetInt32();
        if (s <= e)
        {
            int offset = (s - 1) % 3;
            return new AlignmentSignificance.TranslatedHsp(q0, q1, (s - 1 - offset) / 3, (e - offset) / 3, score, offset + 1);
        }

        int minusOffset = (nucLength - s) % 3;
        return new AlignmentSignificance.TranslatedHsp(q0, q1, (nucLength - s - minusOffset) / 3, (nucLength - e + 1 - minusOffset) / 3, score, -(minusOffset + 1));
    }

    [Test]
    public void SumStatistics_OnTheRecordedTblastnHspSets_ReproducesTheLinkedEValues()
    {
        var cases = LoadSumOracle();
        int hsps = 0, linked = 0, compared = 0, strong = 0;
        foreach (var c in cases)
        {
            long total = c.Contigs.Sum(x => (long)x.Seq.Length);
            foreach (var contig in c.Contigs)
            {
                var recorded = c.On.EnumerateArray().Where(h => h.GetProperty("sseqid").GetString() == contig.Id).ToList();
                if (recorded.Count == 0)
                    continue;
                var input = recorded.Select(h => ToTranslated(h, contig.Seq.Length)).ToList();
                var result = AlignmentSignificance.SumStatistics(input, c.Marker.Length, contig.Seq.Length, total, c.Contigs.Length);
                for (int i = 0; i < recorded.Count; i++)
                {
                    hsps++;
                    if (result[i].SetSize > 1)
                        linked++;
                    if (input[i].Score < 80 || result[i].SetSize == 0)
                        continue;
                    strong++;
                    double expected = recorded[i].GetProperty("evalue").GetDouble();
                    bool equal = expected == 0 ? result[i].EValue < 1e-150 : Math.Abs(result[i].EValue - expected) <= 0.05 * expected;
                    if (equal)
                        compared++;
                }
            }
        }

        TestContext.Out.WriteLine($"HSPs {hsps}, linked {linked}, strong HSPs {strong}, within 5 %: {compared}");
        Assert.That(linked, Is.GreaterThanOrEqualTo(45), "the oracle must exercise linked HSP sets");
        Assert.That(strong, Is.GreaterThanOrEqualTo(236));
        Assert.That(compared, Is.EqualTo(strong), "every strong HSP: linked / single E-value within the 3 printed digits of tblastn");
    }

    [Test]
    public void SumStatistics_SingleHsp_IsTheSpougeEValueOfTheThirdedSubjectLength_DividedByTheGapDecayDivisor()
    {
        var result = AlignmentSignificance.SumStatistics([new AlignmentSignificance.TranslatedHsp(0, 100, 0, 100, 548, 1)], 200, 684, 684);
        Assert.That(result, Has.Length.EqualTo(1));
        Assert.That(result[0].SetSize, Is.EqualTo(1));
        var sp = BlastStatistics.GetBlosum62SpougeParameters(11, 1);
        Assert.That(result[0].EValue, Is.EqualTo(BlastStatistics.SpougeEValue(548, sp, 200, 76, 228) / 0.9).Within(1e-9).Percent);
    }

    [Test]
    public void SumStatistics_DropsHspsAbovePreLinkEValue_AndRejectsUntabulatedGapCosts()
    {
        var r = AlignmentSignificance.SumStatistics([new AlignmentSignificance.TranslatedHsp(0, 5, 0, 5, 12, 1)], 200, 3000, 3000);
        Assert.That(r[0].SetSize, Is.EqualTo(0));
        Assert.That(double.IsPositiveInfinity(r[0].EValue));
        Assert.Throws<ArgumentException>(() => AlignmentSignificance.SumStatistics([], 100, 100, 100, 1, 5, 5));
    }
}
