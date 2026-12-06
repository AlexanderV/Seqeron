using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 R7-WP3: MUMmer 4.0.1 <c>show-coords</c> (-b -B -c -d -g -G -H -I -k -l -L -o -q -r -T -w) and <c>show-aligns</c> (-q -r -w -m -c -x)
/// for nucmer and promer delta files. Oracle tools/review/oracles/B10/show_coords_oracle.py: an independent Python transcription of show-coords.cc,
/// show-aligns.cc and delta.cc (the translate and scoring tables are parsed from translate.hh / sw_alignscore.hh text; libc rand() through ctypes),
/// 206 show-coords and 160 show-aligns cases compared as exact text.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ShowCoords_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("show_coords_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static bool Flag(JsonElement o, string k) => o.TryGetProperty(k, out var v) && v.ValueKind == JsonValueKind.True;

    private static ShowCoordsOptions CoordsOptions(JsonElement o) => new()
    {
        Brief = Flag(o, "b"), Btab = Flag(o, "B"), Coverage = Flag(o, "c"), Direction = Flag(o, "d"),
        NoHeader = o.TryGetProperty("H", out var h) && h.ValueKind == JsonValueKind.False,
        MinIdentity = o.TryGetProperty("I", out var i) ? i.GetDouble() : 0, Knockout = Flag(o, "k"), SequenceLengths = Flag(o, "l"),
        MinLength = o.TryGetProperty("L", out var l) ? l.GetInt64() : 0, AnnotateOverlaps = Flag(o, "o"), SortByQuery = Flag(o, "q"),
        SortByReference = Flag(o, "r"), Las = Flag(o, "g"), WeightedLas = Flag(o, "G"), Tabular = Flag(o, "T"), ShowWarnings = Flag(o, "w"),
        AminoAcidCoordinates = Flag(o, "aa"), RandomSeed = o.TryGetProperty("seed", out var s) ? s.GetUInt32() : 1,
        BtabDate = "Jan 01 2000",
    };

    [Test]
    public void ShowCoords_MatchesOracle_AllSwitches()
    {
        var rows = Rows().Where(r => r.GetProperty("kind").GetString() == "coords").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(120));
        int promer = 0, nonEmpty = 0;
        foreach (var (c, idx) in rows.Select((c, i) => (c, i)))
        {
            string delta = c.GetProperty("delta").GetString()!;
            var got = ShowCoords(delta, CoordsOptions(c.GetProperty("options")));
            Assert.That(got.Text, Is.EqualTo(c.GetProperty("expected").GetString()), $"case {idx}");
            Assert.That(got.Warnings, Is.EqualTo(c.GetProperty("warnings").EnumerateArray().Select(w => w.GetString()!).ToList()), $"case {idx} warnings");
            if (delta.Contains("PROMER")) promer++;
            if (got.Rows.Count > 0) nonEmpty++;
        }

        Assert.That(promer, Is.GreaterThan(60));
        Assert.That(nonEmpty, Is.GreaterThan(120));
    }

    [Test]
    public void ShowAligns_MatchesOracle_NucmerAndPromer()
    {
        var rows = Rows().Where(r => r.GetProperty("kind").GetString() == "aligns").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(120));
        int promer = 0, colored = 0;
        foreach (var (c, idx) in rows.Select((c, i) => (c, i)))
        {
            var o = c.GetProperty("options");
            var opt = new ShowAlignsOptions
            {
                SortByQuery = Flag(o, "q"), SortByReference = Flag(o, "r"), Colorize = Flag(o, "c"),
                ScreenWidth = o.TryGetProperty("w", out var w) ? w.GetInt32() : null,
                MarkerWidth = o.TryGetProperty("m", out var m) ? m.GetInt32() : 10, MatrixType = o.TryGetProperty("x", out var x) ? x.GetInt32() : 2,
            };
            var recs = (JsonElement r) => r.EnumerateArray().Select(e => (e[0].GetString()!, e[1].GetString()!)).ToList();
            string delta = c.GetProperty("delta").GetString()!;
            var got = ShowAligns(delta, c.GetProperty("refId").GetString()!, c.GetProperty("qryId").GetString()!,
                recs(c.GetProperty("refs")), recs(c.GetProperty("qrys")), opt);
            Assert.That(got.Text, Is.EqualTo(c.GetProperty("expected").GetString()), $"case {idx}");
            Assert.That(got.Warnings, Is.EqualTo(c.GetProperty("warnings").EnumerateArray().Select(e => e.GetString()!).ToList()), $"case {idx} warnings");
            if (delta.Contains("PROMER")) promer++;
            if (opt.Colorize) colored++;
        }

        Assert.That(promer, Is.GreaterThan(50));
        Assert.That(colored, Is.GreaterThan(30));
    }

    private const string Nucmer =
        "a.fa b.fa\nNUCMER\n>r1 q1 1000 800\n" +
        "101 200 51 150 10 10 0\n0\n" +
        "151 300 701 552 15 15 0\n-3\n0\n";

    [Test]
    public void ParseDeltaFile_ComputesIdentitySimilarityStop_AsDeltaAlignmentRead()
    {
        var f = ParseDeltaFile(Nucmer);
        Assert.That(f.DataType, Is.EqualTo("NUCMER"));
        var a = f.Records.Single().Alignments;
        // idy = (total - idyc) / total * 100, total = |eR - sR| + 1 (+1 per negative delta)
        Assert.That(a[0].Identity, Is.EqualTo(90f));
        Assert.That(a[1].Delta, Is.EqualTo(new long[] { -3 }));
        Assert.That(a[1].Identity, Is.EqualTo((float)((151f - 15f) / 151f * 100.0)));
        Assert.That(a[0].Stop, Is.EqualTo(0f));
    }

    [Test]
    public void ShowCoords_Default_PrintsHeaderAndRows()
    {
        var r = ShowCoords(Nucmer);
        string[] lines = r.Text.Split('\n');
        Assert.That(lines[0], Is.EqualTo("a.fa b.fa"));
        Assert.That(lines[1], Is.EqualTo("NUCMER"));
        Assert.That(lines[3], Is.EqualTo("    [S1]     [E1]  |     [S2]     [E2]  |  [LEN 1]  [LEN 2]  |  [% IDY]  | [TAGS]"));
        Assert.That(lines[4], Is.EqualTo(new string('=', 12 + 36 + 37)));
        Assert.That(lines[5], Is.EqualTo("     101      200  |       51      150  |      100      100  |    90.00  | r1\tq1"));
        Assert.That(lines[6], Is.EqualTo("     151      300  |      701      552  |      150      150  |    90.07  | r1\tq1"));
        Assert.That(r.Rows, Has.Count.EqualTo(2));
    }

    [Test]
    public void ShowCoords_Brief_MergesOverlappingAlignmentsRegardlessOfStrand()
    {
        string delta = "a.fa b.fa\nNUCMER\n>r1 q1 1000 800\n101 200 51 150 0 0 0\n0\n151 300 200 51 0 0 0\n0\n";
        var r = ShowCoords(delta, new ShowCoordsOptions { Brief = true, NoHeader = true });
        // sA-sorted, the second overlaps the first on the reference (151 <= 200) and on the query (reversed 200..51 -> swapped 51..200 against 51..150): one merged row (-b)
        Assert.That(r.Rows, Has.Count.EqualTo(1));
        Assert.That(r.Text, Is.EqualTo("     101      300  |       51      200  |      200      150  | r1\tq1\n"));
    }

    [Test]
    public void ShowCoords_IdentityAndLengthCutoffs_AndTabular()
    {
        var r = ShowCoords(Nucmer, new ShowCoordsOptions { MinIdentity = 90.05, MinLength = 120, Tabular = true, NoHeader = true, Coverage = true, SequenceLengths = true });
        Assert.That(r.Text, Is.EqualTo("151\t300\t701\t552\t150\t150\t90.07\t1000\t800\t15.00\t18.75\tr1\tq1\n"));
    }

    [Test]
    public void ShowCoords_Btab_UsesQueryFirstColumnsAndDate()
    {
        var r = ShowCoords(Nucmer, new ShowCoordsOptions { Btab = true, BtabDate = "Dec 05 2026" });
        string[] l = r.Text.TrimEnd('\n').Split('\n');
        Assert.That(l[0], Is.EqualTo("q1\tDec 05 2026\t800\tNUCMER\ta.fa\tr1\t51\t150\t101\t200\t90.000000\t90.000000\t100\t0\t0\tNULL\t0\tPlus\t1000\t0\t0"));
        Assert.That(l[1], Does.Contain("\t701\t552\t151\t300\t"));
        Assert.That(l[1], Does.Contain("\t0\tMinus\t1000\t0\t0"));
    }

    [Test]
    public void ShowCoords_OptionConflicts_ReportTheSourceWarnings()
    {
        var r = ShowCoords(Nucmer, new ShowCoordsOptions { Knockout = true, Las = true, SortByQuery = true, SortByReference = true });
        Assert.That(r.Warnings, Is.EqualTo(new[]
        {
            "WARNING: both -r and -q were passed, -q ignored",
            "WARNING: -k only applies to PROmer data, -k ignored",
        }));
        var r2 = ShowCoords(Nucmer, new ShowCoordsOptions { Las = true });
        Assert.That(r2.Warnings, Does.Contain("WARNING: -g option requires -r or -q, using -r"));
        Assert.That(ShowCoords(Nucmer, new ShowCoordsOptions { Brief = true, Knockout = true }).Warnings,
            Does.Contain("WARNING: -k and -g have no effect when used with -b, -k and -g ignored"));
        Assert.That(ShowCoords(Nucmer, new ShowCoordsOptions { Btab = true, Brief = true }).Warnings,
            Does.Contain("WARNING: the options -bdHcloTw are all ignored for btab"));
        Assert.That(ShowCoords(Nucmer, new ShowCoordsOptions { ShowWarnings = true, AnnotateOverlaps = true }).Warnings[0],
            Is.EqualTo("WARNING: -o and -w are mutually exclusive, -w ignored"));
    }

    [Test]
    public void ShowCoords_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ShowCoords(Nucmer, new ShowCoordsOptions { MinIdentity = 100.5 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => ShowCoords(Nucmer, new ShowCoordsOptions { MinLength = -1 }));
        Assert.Throws<FormatException>(() => ParseDeltaFile("a b\nBLAST\n"));
        Assert.Throws<FormatException>(() => ParseDeltaFile("a b\nNUCMER\n>r q 10 10\n1 5 1 5 0 0 0\n"));
        // a nucmer alignment reversed on the reference trips the assert of parseDelta
        Assert.Throws<InvalidDataException>(() => ShowCoords("a b\nNUCMER\n>r q 100 100\n50 10 1 41 0 0 0\n0\n"));
    }

    [Test]
    public void ShowCoords_Promer_ComputesFramesAndKeepsNucleotideCoordinates_AminoAcidOption()
    {
        // forward reference frame 2 (sA = 2): 1 + (2 + 2) % 3 = 2; reverse query (sB > eB): revC(298, 300) = 3 -> frame -(1 + 5 % 3) = -3
        string delta = "a b\nPROMER\n>r q 300 300\n2 43 298 257 3 3 0\n0\n";
        var r = ShowCoords(delta);
        Assert.That(r.Rows.Single().ReferenceFrame, Is.EqualTo(2));
        Assert.That(r.Rows.Single().QueryFrame, Is.EqualTo(-3));
        Assert.That(r.Rows.Single().ReferenceStart, Is.EqualTo(2));
        var aa = ShowCoords(delta, new ShowCoordsOptions { AminoAcidCoordinates = true }).Rows.Single();
        Assert.That((aa.ReferenceStart, aa.ReferenceEnd), Is.EqualTo((1L, 14L)));
        Assert.That(r.Text, Does.Contain("[% SIM]").And.Contain("[% STP]").And.Contain("[FRM]"));
    }

    [Test]
    public void CFixed_RoundsTheExactBinaryValueHalfToEven_AsPrintf()
    {
        Assert.That(CFixed(0.125, 2), Is.EqualTo("0.12"));   // exact tie: half to even
        Assert.That(CFixed(0.375, 2), Is.EqualTo("0.38"));
        Assert.That(CFixed(2.675, 2), Is.EqualTo("2.67"));   // binary value is below the tie
        Assert.That(CFixed(100, 2), Is.EqualTo("100.00"));
        Assert.That(CFixed(-0.001, 2), Is.EqualTo("-0.00"));
        Assert.That(CFixed(99.99f, 6), Is.EqualTo("99.989998"));
        Assert.That(CFixed(0, 0), Is.EqualTo("0"));
    }

    [Test]
    public void ShowAligns_Nucmer_RendersMismatchAndIndelMarks()
    {
        // delta +4 = 3 matches then a reference-only base: the query line shows '.' at column 4 and the shifted pair at column 5 is a mismatch ('^^' under both)
        string delta = "r.fa q.fa\nNUCMER\n>r q 12 11\n1 12 1 11 2 2 0\n4\n0\n";
        var r = ShowAligns(delta, "r", "q", [("r", "ACGTACGTACGT")], [("q", "ACGTCGTACGT")], new ShowAlignsOptions { ScreenWidth = 60 });
        Assert.That(r.Text, Does.Contain("-- BEGIN alignment [ +1 1 - 12 | +1 1 - 11 ]"));
        Assert.That(r.Text, Does.Contain("1           acgtacgtacgt"));
        Assert.That(r.Text, Does.Contain("1           acg.tcgtacgt"));
        Assert.That(r.Text, Does.Contain("--   END alignment [ +1 1 - 12 | +1 1 - 11 ]"));
        Assert.That(r.Text, Does.Contain("            " + "   ^^       "));
    }

    [Test]
    public void ShowAligns_ErrorsAreReported()
    {
        string delta = "r.fa q.fa\nNUCMER\n>r q 12 12\n1 12 1 12 0 0 0\n0\n";
        Assert.Throws<ArgumentException>(() => ShowAligns(delta, "zz", "q", [("r", "ACGTACGTACGT")], [("q", "ACGTACGTACGT")]));
        Assert.Throws<ArgumentException>(() => ShowAligns(delta, "r", "q", [("x", "ACGT")], [("q", "ACGTACGTACGT")]));
        Assert.Throws<InvalidDataException>(() => ShowAligns(delta, "r", "q", [("r", "ACGT")], [("q", "ACGTACGTACGT")]));
        var w = ShowAligns(delta, "r", "q", [("r", "ACGTACGTACGT")], [("q", "ACGTACGTACGT")], new ShowAlignsOptions { ScreenWidth = 5, MatrixType = 9, SortByQuery = true, SortByReference = true });
        Assert.That(w.Warnings, Is.EqualTo(new[]
        {
            "WARNING: invalid screen width 5, using default",
            "WARNING: invalid matrix type 9, using default",
            "WARNING: both -r and -q were passed, -q ignored",
        }));
    }
}
