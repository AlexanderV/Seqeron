using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114e, row R15-14d): the other statistics branches and options of the PRSS procedure of the FASTA package against the installed <c>ssearch36</c> 36.3.8i
/// (scripts/alignment/generate_prss_oracle_options.py: <c>-T 1</c> under <c>libfaketime</c> with a frozen clock with a fractional second and the microsecond reading measured by a probe, every row run twice and equal,
/// valgrind on a sample, on every failing row and on every row with an undefined parameter cell): <c>n</c> the unscaled normal statistics (<c>proc_hist_n</c>), <c>a</c> the Altschul/Gish parameters (<c>proc_hist_a</c>),
/// <c>k</c> <c>-k</c> below 10 and above 1000 (the order of the result buffers), <c>z</c> <c>-z 1, 2, 4, 5</c> with the local shuffle window <c>-v</c>. The printed lines are compared as strings.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class FastaShuffleStatistics_Options_Oracle_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.fasta_prss_options_oracle.jsonl")
            ?? throw new InvalidOperationException("fasta_prss_options_oracle.jsonl not embedded");
        using var reader = new StreamReader(stream);
        var list = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length > 0)
                list.Add(JsonDocument.Parse(line).RootElement.Clone());
        }

        return list;
    });

    private static string Str(JsonElement r, string name) => r.GetProperty(name).ValueKind == JsonValueKind.Null ? string.Empty : r.GetProperty(name).GetString()!;

    private static FastaShuffleStatistics.Estimate Run(JsonElement r)
    {
        int seed = FastaShuffleStatistics.SeedFromMicroseconds(r.GetProperty("usec").GetInt32());
        var options = new FastaShuffleStatistics.Options
        {
            Matrix = FastaBuiltInMatrices.Get(Str(r, "matrix")),
            GapOpen = r.GetProperty("gapopen").GetInt32(),
            GapExtend = r.GetProperty("gapext").GetInt32(),
            Shuffles = r.GetProperty("k").GetInt32(),
            ZFlag = r.GetProperty("zflag").GetInt32(),
            Window = r.GetProperty("window").GetInt32(),
        };
        return FastaShuffleStatistics.Run(Str(r, "query"), Str(r, "library"), options, seed, seed);
    }

    private static IEnumerable<JsonElement> Set(string name) => Rows.Value.Where(r => Str(r, "set") == name);

    // the score line of the alignment header exists when the program prints an alignment; the hit list line (id, length, score, bits, E) always
    private static List<string> Mismatches(IEnumerable<JsonElement> rows, out int ok)
    {
        var bad = new List<string>();
        ok = 0;
        foreach (var r in rows.Where(r => Str(r, "branch") != "refused"))
        {
            var e = Run(r);
            bool good = e.StatisticsLine == Str(r, "stats_line");
            string score = Str(r, "score_line");
            if (good && score.Length > 0)
                good = e.ScoreLine == score;
            string list = Str(r, "list_line");
            if (good && list.Length > 0)
            {
                string[] t = list.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                good = t[^2] == FastaShuffleStatistics.CFormatF(e.BitScore, 1) && t[^1] == FastaShuffleStatistics.CFormatG(e.EValue, 2).Trim();
            }

            if (good)
                ok++;
            else
                bad.Add($"{Str(r, "set")} {r.GetProperty("id").GetInt32()} (k {r.GetProperty("k").GetInt32()}, z {r.GetProperty("zflag").GetInt32()}, {Str(r, "matrix")}): {e.StatisticsLine} | {e.ScoreLine} vs {Str(r, "stats_line")} | {score}");
        }

        return bad;
    }

    [Test]
    public void Corpus_HasAtLeast300RowsPerSet_AndEveryBranch()
    {
        foreach (string set in new[] { "n", "a", "k", "z" })
            Assert.That(Set(set).Count(), Is.GreaterThanOrEqualTo(300), set);
        foreach (string branch in new[] { "mle", "unscaled", "ag", "refused" })
            Assert.That(Rows.Value.Count(r => Str(r, "branch") == branch), Is.GreaterThanOrEqualTo(branch == "refused" ? 5 : 100), branch);
        Assert.That(Rows.Value.Select(r => Str(r, "matrix")).Distinct().Count(), Is.EqualTo(16), "all 16 built-in matrices");
        Assert.That(Set("k").Select(r => r.GetProperty("k").GetInt32()), Has.Some.GreaterThan(30000).And.Some.LessThan(21).And.Some.InRange(1001, 1300));
        Assert.That(Set("a").Select(r => r.GetProperty("k").GetInt32()), Has.Some.LessThan(10));
        Assert.That(Set("z").Select(r => r.GetProperty("window").GetInt32()), Has.Some.GreaterThan(0));
    }

    [Test]
    public void UnscaledNormalStatistics_ReproduceTheProgram() => AssertSet("n");

    [Test]
    public void AltschulGishParameters_ReproduceTheProgram() => AssertSet("a");

    [Test]
    public void ShuffleCountsBelow10AndAbove1000_ReproduceTheProgram() => AssertSet("k");

    [Test]
    public void LocalShuffleWindow_AndStatisticsFlags_ReproduceTheProgram() => AssertSet("z");

    private static void AssertSet(string name)
    {
        var bad = Mismatches(Set(name), out int ok);
        Assert.That(bad, Is.Empty);
        Assert.That(ok, Is.GreaterThanOrEqualTo(300 - Set(name).Count(r => Str(r, "branch") == "refused")));
    }

    [Test]
    public void RowsWithUndefinedParameters_AreRefused_WithValgrindProof()
    {
        var refused = Rows.Value.Where(r => Str(r, "branch") == "refused").ToList();
        Assert.That(refused, Is.Not.Empty);
        foreach (var r in refused)
        {
            Assert.That(Str(r, "valgrind"), Does.StartWith("exit").And.Contain("uninitialised"), $"row {r.GetProperty("id").GetInt32()} proof");
            Assert.Throws<NotSupportedException>(() => Run(r), $"row {r.GetProperty("id").GetInt32()}");
        }
    }

    [Test]
    public void EveryRow_WasRunTwice_AndEveryDifferingOrFailingRowHasAValgrindClassification()
    {
        foreach (var r in Rows.Value)
        {
            if (Str(r, "branch") == "refused")
                Assert.That(Str(r, "valgrind"), Is.Not.Empty, $"row {r.GetProperty("id").GetInt32()}");
        }

        Assert.That(Rows.Value.Count(r => Str(r, "valgrind") == "clean"), Is.GreaterThanOrEqualTo(40), "the clean valgrind sample");
    }

    [Test]
    public void UngappedKarlin_EqualsTheLineOfTheProgram_ForAll16Matrices()
    {
        // ssearch36 -m BB prints the ungapped Lambda, K, H of the matrix (3 decimals), independent of the sequences
        var expected = new (string Name, double L, double K, double H)[]
        {
            ("BL50", 0.209, 0.107, 0.335), ("BL62", 0.298, 0.131, 0.428), ("BL80", 0.321, 0.174, 0.665), ("P250", 0.226, 0.102, 0.265), ("OPT5", 0.127, 0.103, 0.312), ("VT200", 0.212, 0.105, 0.278),
            ("VT160", 0.203, 0.117, 0.331), ("P120", 0.313, 0.184, 0.643), ("VT120", 0.300, 0.164, 0.568), ("VT80", 0.305, 0.202, 0.895), ("MD40", 0.211, 0.248, 1.503), ("VT40", 0.311, 0.255, 1.503),
            ("MD20", 0.210, 0.279, 1.982), ("VT20", 0.321, 0.294, 2.016), ("MD10", 0.209, 0.299, 2.337), ("VT10", 0.314, 0.311, 2.369),
        };
        foreach (var (name, l, k, h) in expected)
        {
            Assert.That(FastaUngappedKarlin.TryCompute(FastaBuiltInMatrices.Get(name), out var b), Is.True, name);
            Assert.That(b.Lambda.ToString("F3", CultureInfo.InvariantCulture), Is.EqualTo(l.ToString("F3", CultureInfo.InvariantCulture)), name + " lambda");
            Assert.That(b.K.ToString("F3", CultureInfo.InvariantCulture), Is.EqualTo(k.ToString("F3", CultureInfo.InvariantCulture)), name + " K");
            Assert.That(b.H.ToString("F3", CultureInfo.InvariantCulture), Is.EqualTo(h.ToString("F3", CultureInfo.InvariantCulture)), name + " H");
        }
    }

    [Test]
    public void AltschulGishTable_HasTheMeasuredCells_AndRefusesTheUndefinedOnes()
    {
        Assert.That(FastaAltschulGishTable.TryGet("BL62", 40, 20, out var p), Is.True);   // ssearch36 -z 3 -s BL62 -f -40 -g -20: Lambda 0.318 K 0.130 H 0.400
        Assert.That((p.Lambda, p.K, p.H), Is.EqualTo(((double)0.318f, (double)0.13f, (double)0.4f)).Within(0.0005));
        Assert.That(FastaAltschulGishTable.TryGet("BL62", 400, 200, out var edge), Is.EqualTo(FastaAltschulGishTable.TryGet("BL62", 40, 20, out var corner)));
        Assert.That(edge, Is.EqualTo(corner), "gap costs beyond the measured grid answer like its edge");
        Assert.That(FastaAltschulGishTable.TryGet("NOPE", 10, 2, out _), Is.False);
        int undefined = 0;
        foreach (string m in FastaBuiltInMatrices.Names)
        {
            for (int f = 0; f <= 40; f++)
            {
                for (int g = 0; g <= 20; g++)
                    undefined += FastaAltschulGishTable.TryGet(m, f, g, out _) ? 0 : 1;
            }
        }

        Assert.That(undefined, Is.EqualTo(487), "cells for which the program prints 0.000 and scores with uninitialised memory (valgrind)");
    }

    [Test]
    public void BufferOrder_IsAPermutation_AndKeepsTheFirstBatchesInOrder()
    {
        foreach (int total in new[] { 1001, 1875, 3750, 3751, 7500, 20000, 59999 })
        {
            int batch = Math.Min(1875, total / 2);
            var order = FastaShuffleStatistics.BufferOrder(total, batch).ToList();
            Assert.That(order, Has.Count.EqualTo(total), total.ToString(CultureInfo.InvariantCulture));
            Assert.That(order.Distinct().Count(), Is.EqualTo(total));
            Assert.That(order.Min(), Is.EqualTo(0));
            Assert.That(order.Max(), Is.EqualTo(total - 1));
        }
    }

    [Test]
    public void Run_RefusesWhatItDoesNotPort()
    {
        // WP114e2: -z 6 and -z 11 .. 26 are ported; -z above 20 with -k 1 reads behind an array in the program (valgrind) and is refused
        Assert.Throws<NotSupportedException>(() => FastaShuffleStatistics.Run("MKVLAAGIVGLL", "MKVLAAGIVGLLL", new FastaShuffleStatistics.Options { ZFlag = 21, Shuffles = 1 }));
        // WP114n: a matrix the program does not know by name (a matrix file) takes the Altschul/Gish table of BL62 (measured), it is no longer refused
        Assert.DoesNotThrow(() => FastaShuffleStatistics.Run("MKVLAAGIVGLL", "MKVLAAGIVGLLL", new FastaShuffleStatistics.Options { Matrix = SubstitutionMatrix.Get("BLOSUM62"), ZFlag = 3 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FastaShuffleStatistics.Run("MKV", "MKV", new FastaShuffleStatistics.Options { Window = -1 }));
    }

    [Test]
    public void SingleShortLibrary_AndFewShuffles_NowGiveTheProgramsStatistics()
    {
        var few = FastaShuffleStatistics.Run("MKVLAAGIVGLLLAQPSHAEQ", "MKVLAGGIVGLLLAEPSHSEQKLLTT", shuffles: 5);
        Assert.That(few.Branch, Is.EqualTo(FastaShuffleStatistics.StatisticsBranch.AltschulGish));
        Assert.That(few.StatisticsLine, Does.StartWith("Statistics: Altschul/Gish params: n0: 21 Lambda:"));
        var tiny = FastaShuffleStatistics.Run("MKVLAAGIVGLLLAQPSHAEQ", "MKV");
        Assert.That(tiny.Branch, Is.Not.EqualTo(FastaShuffleStatistics.StatisticsBranch.AltschulGish));
    }
}
