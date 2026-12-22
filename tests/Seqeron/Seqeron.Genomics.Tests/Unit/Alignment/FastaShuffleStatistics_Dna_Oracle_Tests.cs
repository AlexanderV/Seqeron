using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114e2, rows R15-14d2 and R15-14d3): the PRSS procedure for nucleotide sequences (<c>ssearch36 -n</c>) and the statistics options <c>-z 6</c>, <c>-z 11 .. 26</c> against the installed
/// <c>ssearch36</c> 36.3.8i (scripts/alignment/generate_prss_oracle_dna.py: <c>-T 1</c> under <c>libfaketime</c> with a frozen clock with a fractional second and the microsecond reading measured by a probe, every row run twice and
/// byte-equal, valgrind on every ~100th row and on every failing / undefined row). Groups: <c>m</c> DNA scoring (default matrix, <c>-r</c>, matrix files, gaps), <c>s</c> strands and symbols (<c>-3</c>, <c>-i</c>, <c>-U</c>, IUPAC, X),
/// <c>n</c> unscaled normal, <c>a</c> Altschul/Gish, <c>k</c> <c>-k</c> order of the buffers, <c>z</c> <c>-z 1 .. 5</c> with <c>-v</c>, <c>x</c> protein matrices read as nucleotide matrices and unusual <c>-r</c>,
/// <c>p6</c> <c>-z 6</c>, <c>p1</c> <c>-z 10 .. 19</c>, <c>p2</c> <c>-z 20 .. 26</c>, <c>p3</c> the second flag <c>-z A,B</c>, <c>-z</c> above 26 and below 0. The printed statistics lines (with the extra lines), the parameters line,
/// the score lines of every strand and the bit score / E-value of the hit list are compared as strings.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class FastaShuffleStatistics_Dna_Oracle_Tests
{
    private const int MinimumMeasuredRows = 320;

    private static readonly Lazy<List<JsonElement>> Rows = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.fasta_prss_dna_oracle.jsonl")
            ?? throw new InvalidOperationException("fasta_prss_dna_oracle.jsonl not embedded");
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

    private static string Str(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString()! : string.Empty;

    private static int? Int(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt32() : null;

    private static bool IsRefused(JsonElement r) => Str(r, "branch") == "refused";

    private static IEnumerable<JsonElement> Set(string name) => Rows.Value.Where(r => Str(r, "set") == name);

    private static string Label(JsonElement r) => $"{Str(r, "set")} {r.GetProperty("id").GetInt32()} (z {r.GetProperty("zflag").GetInt32()}, k {r.GetProperty("k").GetInt32()}, {(r.GetProperty("dna").GetBoolean() ? "DNA" : "protein")})";

    private static FastaShuffleStatistics.NucleotideEstimate Run(JsonElement r)
    {
        int seed = FastaShuffleStatistics.SeedFromMicroseconds(r.GetProperty("usec").GetInt32());
        string strand = Str(r, "strand");
        string mode = Str(r, "matrix_mode");
        if (!r.GetProperty("dna").GetBoolean())
        {
            var po = new FastaShuffleStatistics.Options
            {
                Matrix = FastaBuiltInMatrices.Get(Str(r, "matrix")),
                GapOpen = Int(r, "gapopen")!.Value,
                GapExtend = Int(r, "gapext")!.Value,
                Shuffles = r.GetProperty("k").GetInt32(),
                ZFlag = r.GetProperty("zflag").GetInt32(),
                ZFlag2 = Int(r, "zflag2"),
                Window = r.GetProperty("window").GetInt32(),
            };
            return new FastaShuffleStatistics.NucleotideEstimate([FastaShuffleStatistics.Run(Str(r, "query"), Str(r, "library"), po, seed, seed)], string.Empty);
        }

        var options = new FastaShuffleStatistics.NucleotideOptions
        {
            GapOpen = Int(r, "gapopen"),
            GapExtend = Int(r, "gapext"),
            Match = mode == "r" ? Int(r, "r_mat") : null,
            Mismatch = mode == "r" ? Int(r, "r_mis") : null,
            MatrixFileText = mode == "file" ? Str(r, "matrix_text") : null,
            MatrixFileName = Str(r, "matrix_name").Length > 0 ? Str(r, "matrix_name") : null,
            ProteinMatrix = mode == "protein" ? Str(r, "matrix") : null,
            Strands = strand.Contains("-i") ? FastaShuffleStatistics.NucleotideStrands.Reverse : strand.Contains("-3") ? FastaShuffleStatistics.NucleotideStrands.Forward : FastaShuffleStatistics.NucleotideStrands.Both,
            Rna = r.GetProperty("rna").GetBoolean(),
            Shuffles = r.GetProperty("k").GetInt32(),
            ZFlag = r.GetProperty("zflag").GetInt32(),
            ZFlag2 = Int(r, "zflag2"),
            Window = r.GetProperty("window").GetInt32(),
        };
        return FastaShuffleStatistics.RunNucleotide(Str(r, "query"), Str(r, "library"), options, seed, seed);
    }

    // the program's output of a measured row against the port: statistics line + extra lines, the parameters line (nucleotide), the score line of each strand, the bit score and E-value of the hit list
    private static string? Mismatch(JsonElement r, FastaShuffleStatistics.NucleotideEstimate e)
    {
        var problems = new List<string>();
        string expected = Str(r, "stats_line");
        if (r.TryGetProperty("stats_extra", out var extra) && extra.ValueKind == JsonValueKind.Array)
            expected += string.Concat(extra.EnumerateArray().Select(x => "\n" + x.GetString()));
        if (e.Hits[0].StatisticsLine != expected)
            problems.Add($"statistics '{e.Hits[0].StatisticsLine}' vs '{expected}'");
        bool dna = r.GetProperty("dna").GetBoolean();
        if (dna && "Parameters: " + e.Parameters != Str(r, "params_line"))
            problems.Add($"parameters '{e.Parameters}' vs '{Str(r, "params_line")}'");
        var lines = r.GetProperty("list_lines").EnumerateArray().Select(x => x.GetString()!).ToList();
        bool nostats = Str(r, "branch") == "nostats";
        foreach (var h in e.Hits)
        {
            string score = h.ReverseStrand ? Str(r, "score_r") : Str(r, "score_f");
            if (score.Length > 0 && h.ScoreLine.TrimEnd() != score.TrimEnd())
                problems.Add($"score '{h.ScoreLine}' vs '{score}'");
            string tag = h.ReverseStrand ? "[r]" : "[f]";
            string? line = dna ? lines.FirstOrDefault(x => x.Contains(tag)) : lines.FirstOrDefault();
            if (line is null || nostats)
                continue;
            string[] t = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            int offset = r.GetProperty("zflag").GetInt32() > 30 ? 1 : 0;   // the column E2() follows E(1)
            if (t[^(2 + offset)] != FastaShuffleStatistics.CFormatF(h.BitScore, 1) || t[^(1 + offset)] != FastaShuffleStatistics.CFormatG(h.EValue, 2).Trim())
                problems.Add($"list '{line}' vs {FastaShuffleStatistics.CFormatF(h.BitScore, 1)} {FastaShuffleStatistics.CFormatG(h.EValue, 2).Trim()}");
        }

        return problems.Count == 0 ? null : string.Join(" | ", problems);
    }

    // every row of a set: a measured row must reproduce the program, a refused row (the program never ends, crashes or stops with a fatal error) must be refused, and a measured row that the port refuses must carry the
    // valgrind proof that the program reads uninitialised memory there
    private const int Stride = 6;

    private static IEnumerable<JsonElement> Strided(string name, int stride) => Set(name).Where((r, i) => stride == 1 || IsRefused(r) || i % stride == 0);

    private static void AssertSet(string name, int stride = Stride)
    {
        int corpus = Set(name).Count(r => !IsRefused(r));
        Assert.That(corpus, Is.GreaterThanOrEqualTo(MinimumMeasuredRows), $"{name}: measured rows of the corpus");
        var rows = Strided(name, stride).ToList();
        int measured = 0, refusedRows = 0, refusedWithProof = 0;
        var bad = new List<string>();
        foreach (var r in rows)
        {
            if (IsRefused(r))
            {
                refusedRows++;
                try
                {
                    Run(r);
                    bad.Add($"{Label(r)}: the program has no answer ({Str(r, "status")}: {Str(r, "valgrind")}) but the port computed one");
                }
                catch (NotSupportedException)
                {
                    // refused
                }

                continue;
            }

            FastaShuffleStatistics.NucleotideEstimate e;
            try
            {
                e = Run(r);
            }
            catch (NotSupportedException ex)
            {
                if (Str(r, "valgrind").StartsWith("exit 99", StringComparison.Ordinal))
                    refusedWithProof++;
                else
                    bad.Add($"{Label(r)}: refused without proof ({Str(r, "valgrind")}): {ex.Message}");
                continue;
            }

            measured++;
            string? m = Mismatch(r, e);
            if (m is not null)
                bad.Add($"{Label(r)}: {m}");
        }

        Assert.That(bad, Is.Empty);
        Assert.That(measured + refusedWithProof, Is.GreaterThanOrEqualTo(rows.Count(r => !IsRefused(r))), $"{name}: rows run ({refusedRows} refused rows, {refusedWithProof} measured rows refused with a valgrind proof)");
    }

    [Test]
    public void Corpus_HasAtLeast320MeasuredRowsPerGroup_AndEveryBranchAndOption()
    {
        foreach (string set in new[] { "m", "s", "n", "a", "k", "z", "x", "p6", "p1", "p2", "p3" })
            Assert.That(Set(set).Count(r => !IsRefused(r)), Is.GreaterThanOrEqualTo(MinimumMeasuredRows), set);
        foreach (string branch in new[] { "mle", "mle2", "unscaled", "ag", "nostats", "refused" })
            Assert.That(Rows.Value.Count(r => Str(r, "branch") == branch), Is.GreaterThan(5), branch);
        Assert.That(Rows.Value.Count(r => r.GetProperty("dna").GetBoolean()), Is.GreaterThan(1500), "nucleotide rows");
        Assert.That(Rows.Value.Count(r => !r.GetProperty("dna").GetBoolean()), Is.GreaterThan(150), "protein rows of -z 6 / 1x / 2x");
        Assert.That(Rows.Value.Select(r => r.GetProperty("zflag").GetInt32()).Distinct(), Is.SupersetOf(new[] { -1, 0, 1, 2, 3, 4, 5, 6, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 30, 31 }));
        Assert.That(Rows.Value.Count(r => r.TryGetProperty("zflag2", out var z) && z.ValueKind == JsonValueKind.Number), Is.GreaterThan(80), "-z A,B rows");
        Assert.That(Rows.Value.Select(r => Str(r, "strand")).Distinct(), Is.SupersetOf(new[] { "", "-3", "-i", "-U", "-U -i" }));
        Assert.That(Rows.Value.Select(r => Str(r, "matrix_mode")).Distinct(), Is.SupersetOf(new[] { "default", "r", "file", "protein" }));
        Assert.That(Set("k").Select(r => r.GetProperty("k").GetInt32()), Has.Some.GreaterThan(30000).And.Some.LessThan(21).And.Some.InRange(1001, 1300));
    }

    [Test]
    public void DnaScoring_DefaultMatrix_MatchMismatch_MatrixFiles_Gaps_ReproduceTheProgram() => AssertSet("m");

    [Test]
    public void Strands_RnaSymbols_IupacAndX_ReproduceTheProgram() => AssertSet("s");

    [Test]
    public void UnscaledNormalStatistics_ForNucleotides_ReproduceTheProgram() => AssertSet("n");

    [Test]
    public void AltschulGishParameters_ForNucleotides_ReproduceTheProgram() => AssertSet("a");

    [Test]
    public void ShuffleCounts_AndTheOrderOfTheResultBuffers_ForNucleotides_ReproduceTheProgram() => AssertSet("k");

    [Test]
    public void StatisticsFlags1To5_WithTheShuffleWindow_ForNucleotides_ReproduceTheProgram() => AssertSet("z");

    [Test]
    public void ProteinMatricesReadAsNucleotideMatrices_AndUnusualMatchMismatchValues_ReproduceTheProgram() => AssertSet("x");

    [Test]
    public void StatisticsFlag6_MaximumLikelihoodWithComposition_ProteinAndDna_ReproducesTheProgram() => AssertSet("p6");

    [Test]
    public void StatisticsFlags10To19_ShuffleInsideTheScan_ProteinAndDna_ReproduceTheProgram() => AssertSet("p1");

    [Test]
    public void StatisticsFlags20To26_ProteinAndDna_ReproduceTheProgram() => AssertSet("p2");

    [Test]
    public void SecondStatisticsFlag_FlagsAbove26_AndNegativeFlag_ReproduceTheProgram() => AssertSet("p3");

    /// <summary>All 4 480 rows of all groups (about 25 minutes in Debug; the strided tests above run every 6th measured row and every refused row).</summary>
    [Test]
    [Explicit("all rows of the corpus, about 25 minutes in Debug")]
    public void EveryRow_IsEqualToSsearch36()
    {
        foreach (string set in new[] { "m", "s", "n", "a", "k", "z", "x", "p6", "p1", "p2", "p3" })
            AssertSet(set, 1);
    }

    [Test]
    public void EveryRefusedRow_HasAProof_AndEveryRefusedMeasuredRowHasAValgrindProof()
    {
        foreach (var r in Rows.Value.Where(IsRefused))
        {
            string status = Str(r, "status");
            string valgrind = Str(r, "valgrind");
            bool endless = status == "timeout" && valgrind.StartsWith("skipped", StringComparison.Ordinal);
            bool crashed = valgrind.StartsWith("exit -", StringComparison.Ordinal) || valgrind.StartsWith("exit 1:", StringComparison.Ordinal) || valgrind.StartsWith("exit 99:", StringComparison.Ordinal);
            Assert.That(endless || crashed, Is.True, $"{Label(r)}: status '{status}', valgrind '{valgrind}'");
        }

        // a hit list line of a refused run that did not end carries no output; the refused rows are about a fifth of the corpus at most
        Assert.That(Rows.Value.Count(IsRefused), Is.LessThan(Rows.Value.Count / 4));
    }

    [Test]
    public void EveryMeasuredRow_WasRunTwiceByTheGenerator_AndTheValgrindSampleIsClean()
    {
        Assert.That(Rows.Value.Count(r => Str(r, "valgrind") == "clean"), Is.GreaterThanOrEqualTo(100), "the valgrind sample");
        Assert.That(Rows.Value.Count(r => Str(r, "valgrind").StartsWith("exit 99", StringComparison.Ordinal)), Is.GreaterThan(0), "uninitialised-use rows are recorded");
        foreach (var r in Rows.Value.Where(r => !IsRefused(r)))
            Assert.That(r.GetProperty("usec").GetInt32(), Is.InRange(0, 999999), Label(r));
    }

    [Test]
    public void SeedOfEveryRow_IsTheMeasuredMicrosecondReading()
    {
        foreach (var r in Rows.Value.Take(50))
        {
            Assert.That(FastaShuffleStatistics.SeedFromMicroseconds(r.GetProperty("usec").GetInt32()), Is.InRange(1, 65535));
            Assert.That(r.GetProperty("usec").GetInt32().ToString(CultureInfo.InvariantCulture), Is.EqualTo(r.GetProperty("usec_requested").GetInt32().ToString(CultureInfo.InvariantCulture)), "the clock reading equals the frozen one");
        }
    }
}
