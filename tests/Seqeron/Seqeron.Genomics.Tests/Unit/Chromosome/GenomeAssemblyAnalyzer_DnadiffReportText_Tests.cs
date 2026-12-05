using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 R4-WP11a (A21-40): the dnadiff <c>.report</c> text (<c>FormatDnadiffReport</c>) against the printf layout of
/// <c>MakeReport</c> in mummer4 scripts/dnadiff.pl. Oracle: tools/review/oracles/B10/dnadiff_report_format_oracle.py (independent
/// transcription of the printf statements; 30 random reports embedded as TestData/Assembly/dnadiff_report_format_oracle.jsonl) plus
/// a hand-built golden text derived from the formats <c>%-15s %20d %20d</c>, <c>%10d(%.4f%%)</c>, <c>%20.4f</c>.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_DnadiffReportText_Tests
{
    /// <summary>One <c>sprintf "%10d(%.4f%%)"</c> value in a <c>%20s</c> column (longer strings are not truncated).</summary>
    private static string Cell(long n, string pct) => (n.ToString().PadLeft(10) + "(" + pct + "%)").PadLeft(20);

    private static DnadiffAlignmentSummary Summary(JsonElement a)
    {
        int n = a.GetProperty("n").GetInt32();
        long rs = a.GetProperty("rSum").GetInt64(), qs = a.GetProperty("qSum").GetInt64();
        double idySum = a.GetProperty("idySum").GetDouble(), lenSum = a.GetProperty("lenSum").GetInt64();
        return new DnadiffAlignmentSummary(n, rs, qs, n > 0 ? (double)rs / n : 0, n > 0 ? (double)qs / n : 0, lenSum != 0 ? idySum / lenSum * 100.0 : 0);
    }

    private static DnadiffSideCounts Side(JsonElement s) => new(
        s.GetProperty("brk").GetInt32(), s.GetProperty("rel").GetInt32(), s.GetProperty("trn").GetInt32(), s.GetProperty("inv").GetInt32(),
        s.GetProperty("ins").GetInt32(), s.GetProperty("insSum").GetInt64(), s.GetProperty("tins").GetInt32(), s.GetProperty("tinsSum").GetInt64());

    private static Dictionary<string, int> Counts(JsonElement e) => e.EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32());

    private static DnadiffReport FromFields(JsonElement f) => new(
        f.GetProperty("refSeqs").GetInt32(), f.GetProperty("qrySeqs").GetInt32(), f.GetProperty("refASeqs").GetInt32(), f.GetProperty("qryASeqs").GetInt32(),
        f.GetProperty("refBases").GetInt64(), f.GetProperty("qryBases").GetInt64(), f.GetProperty("refABases").GetInt64(), f.GetProperty("qryABases").GetInt64(),
        Summary(f.GetProperty("one")), Summary(f.GetProperty("many")), Side(f.GetProperty("ref")), Side(f.GetProperty("qry")),
        f.GetProperty("snps").GetInt32(), f.GetProperty("indels").GetInt32(), f.GetProperty("gsnps").GetInt32(), f.GetProperty("gindels").GetInt32(),
        Counts(f.GetProperty("vc")), Counts(f.GetProperty("gvc")), [], [], [], [], [], []);

    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("dnadiff_report_format_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    [Test]
    public void FormatDnadiffReport_MatchesOracle_30Reports()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.EqualTo(30));
        foreach (var (row, i) in rows.Select((r, i) => (r, i)))
        {
            var f = row.GetProperty("fields");
            string text = FormatDnadiffReport(FromFields(f), f.GetProperty("refName").GetString()!, f.GetProperty("qryName").GetString()!);
            Assert.That(text, Is.EqualTo(row.GetProperty("text").GetString()), $"report {i}");
        }
    }

    [Test]
    public void FormatDnadiffReport_HandBuiltGolden_Sections()
    {
        // TotalSeqs 2/1; aligned 1 (50%) / 1 (100%); bases 1000/800, aligned 900/800; one 1-to-1 alignment 900/800 at 99.5%;
        // M-to-M two alignments; SNPs AG=3, GA=1 (so QRY column of AG shows the GA count); one deletion A. = 2, one insertion .C = 1.
        var report = new DnadiffReport(
            2, 1, 1, 1, 1000, 800, 900, 800,
            new DnadiffAlignmentSummary(1, 900, 800, 900.0, 800.0, 99.5),
            new DnadiffAlignmentSummary(2, 1000, 900, 500.0, 450.0, 98.0),
            new DnadiffSideCounts(2, 1, 0, 1, 3, 30, 1, 10), new DnadiffSideCounts(1, 0, 0, 0, 0, 0, 0, 0),
            4, 3, 2, 1,
            new Dictionary<string, int> { ["AG"] = 3, ["GA"] = 1, ["A."] = 2, [".C"] = 1 },
            new Dictionary<string, int> { ["AG"] = 2, ["A."] = 1 },
            [], [], [], [], [], []);
        string text = FormatDnadiffReport(report, "R.fa", "Q.fa");
        string[] lines = text.Split('\n');
        // header: two delta header lines and a blank, then the column header (%-15s %20s %20s)
        Assert.That(lines[0], Is.EqualTo("R.fa Q.fa"));
        Assert.That(lines[1], Is.EqualTo("NUCMER"));
        Assert.That(lines[2], Is.EqualTo(""));
        Assert.That(lines[3], Is.EqualTo(new string(' ', 15) + " " + "               [REF]" + " " + "               [QRY]"));
        Assert.That(lines[4], Is.EqualTo("[Sequences]"));
        Assert.That(lines[5], Is.EqualTo("TotalSeqs" + new string(' ', 6) + " " + new string(' ', 19) + "2" + " " + new string(' ', 19) + "1"));
        Assert.That(lines[6], Is.EqualTo("AlignedSeqs".PadRight(15) + " " + Cell(1, "50.0000") + " " + Cell(1, "100.0000")));
        Assert.That(lines[7], Is.EqualTo("UnalignedSeqs".PadRight(15) + " " + Cell(1, "50.0000") + " " + Cell(0, "0.0000")));
        Assert.That(lines[9], Is.EqualTo("[Bases]"));
        Assert.That(lines[11], Is.EqualTo("AlignedBases".PadRight(15) + " " + Cell(900, "90.0000") + " " + Cell(800, "100.0000")));
        Assert.That(text, Does.Contain("AvgIdentity".PadRight(15) + " " + "             99.5000" + " " + "             99.5000"));
        Assert.That(text, Does.Contain("AvgLength".PadRight(15) + " " + "            500.0000" + " " + "            450.0000"));
        Assert.That(text, Does.Contain("InsertionAvg".PadRight(15) + " " + "             10.0000" + " " + "              0.0000"));
        Assert.That(text, Does.Contain("TotalSNPs".PadRight(15) + " " + new string(' ', 19) + "4" + " " + new string(' ', 19) + "4"));
        // the AG row: REF column AG = 3 of 4 SNPs (75%), QRY column = GA = 1 (25%)
        Assert.That(text, Does.Contain("AG".PadRight(15) + " " + Cell(3, "75.0000") + " " + Cell(1, "25.0000")));
        // good SNP block uses the good counts: AG = 2 of 2
        Assert.That(text, Does.Contain("AG".PadRight(15) + " " + Cell(2, "100.0000") + " " + Cell(0, "0.0000")));
        // indel rows: A. = 2 of 3 (66.6667%), QRY column = .A = 0; .C = 1 of 3 (33.3333%), QRY column = C. = 0
        Assert.That(text, Does.Contain("A.".PadRight(15) + " " + Cell(2, "66.6667") + " " + Cell(0, "0.0000")));
        Assert.That(text, Does.Contain(".C".PadRight(15) + " " + Cell(1, "33.3333") + " " + Cell(0, "0.0000")));
        Assert.That(text, Does.EndWith("\n"));
        Assert.That(text, Does.Not.EndWith("\n\n"));
        // section order of the script
        int[] at = new[] { "[Sequences]", "[Bases]", "[Alignments]", "[Feature Estimates]", "[SNPs]", "TotalGSNPs", "TotalIndels", "TotalGIndels" }
            .Select(k => text.IndexOf(k, StringComparison.Ordinal)).ToArray();
        Assert.That(at, Is.Ordered);
    }

    [Test]
    public void FormatDnadiffReport_PrintfRounding_IsHalfEvenOnTheExactBinaryValue()
    {
        // 1/32 = 0.03125 exactly -> %.4f = 0.0312 (C), not .NET's away-from-zero 0.0313; 3/32 = 0.09375 -> 0.0938 (tie to even)
        Assert.That(PrintfF(0.03125, 4), Is.EqualTo("0.0312"));
        Assert.That(PrintfF(0.09375, 4), Is.EqualTo("0.0938"));
        Assert.That(PrintfF(0.5, 0), Is.EqualTo("0"));
        Assert.That(PrintfF(1.5, 0), Is.EqualTo("2"));
        Assert.That(PrintfF(2.0 / 3.0 * 100, 4), Is.EqualTo("66.6667"));
        Assert.That(PrintfF(0, 4), Is.EqualTo("0.0000"));
        Assert.That(PrintfF(100, 4), Is.EqualTo("100.0000"));
    }

    [Test]
    public void FormatDnadiffReport_EmptyQueryWithReference_DiesLikePerl()
    {
        var r = new DnadiffReport(1, 0, 0, 0, 10, 0, 0, 0,
            new DnadiffAlignmentSummary(0, 0, 0, 0, 0, 0), new DnadiffAlignmentSummary(0, 0, 0, 0, 0, 0),
            new DnadiffSideCounts(0, 0, 0, 0, 0, 0, 0, 0), new DnadiffSideCounts(0, 0, 0, 0, 0, 0, 0, 0),
            0, 0, 0, 0, new Dictionary<string, int>(), new Dictionary<string, int>(), [], [], [], [], [], []);
        Assert.Throws<InvalidOperationException>(() => FormatDnadiffReport(r));
        Assert.Throws<ArgumentNullException>(() => FormatDnadiffReport(null!));
    }

    [Test]
    public void FormatDnadiffReport_EndToEnd_FromDnadiff()
    {
        string a = "ACGTTGCATGCAAGCTTGACCGTAGGCTAACGTTAGCCGATTACGGATCCATGCAATGCCGTAGGATCCGATCGATGCATGGCCTAGGAATCGTAGCTAGGCT";
        string b = a[..50] + "T" + a[51..];
        var rep = Dnadiff([("r1", a)], [("q1", b)]);
        string text = FormatDnadiffReport(rep, "a.fa", "b.fa");
        Assert.That(text, Does.StartWith("a.fa b.fa\nNUCMER\n\n"));
        Assert.That(text, Does.Contain("TotalSeqs".PadRight(15) + " " + new string(' ', 19) + "1" + " " + new string(' ', 19) + "1"));
        Assert.That(text.Split('\n').Count(l => l.StartsWith("Total", StringComparison.Ordinal)), Is.EqualTo(8), "TotalSeqs, TotalBases, TotalLength x2, TotalSNPs, TotalGSNPs, TotalIndels, TotalGIndels");
    }
}
