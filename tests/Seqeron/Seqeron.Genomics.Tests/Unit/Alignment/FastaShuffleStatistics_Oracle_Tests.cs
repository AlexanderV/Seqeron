using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114, row R15-14a): the PRSS procedure of the FASTA package (shuffle statistics of two sequences) against the installed <c>ssearch36</c> 36.3.8i (<c>prss36</c> is a link to it; EMBOSS 6.6.0 has no <c>prss</c>),
/// run with <c>-T 1</c> under <c>libfaketime</c> with a frozen clock WITH a fractional second (the seed of both generators is the microsecond reading <c>usec</c> that a probe under the same clock shows: libfaketime reads the fraction in floating point, 0.535588 is seen as 535587, <c>usec % 65535</c> made odd), every row run twice and equal;
/// scripts/alignment/generate_prss_oracle.py. The printed lines (<c>Statistics: (shuffled [k]) MLE statistics: Lambda= ..;  K=..</c> and <c>s-w opt: .. Z-score: .. bits: .. E(1): ..</c>) are compared as strings.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class FastaShuffleStatistics_Oracle_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.fasta_prss_oracle.jsonl")
            ?? throw new InvalidOperationException("fasta_prss_oracle.jsonl not embedded");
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

    private static SubstitutionMatrix Matrix(string name) => FastaBuiltInMatrices.Get(name);

    private static FastaShuffleStatistics.Estimate Run(JsonElement r)
    {
        int seed = FastaShuffleStatistics.SeedFromMicroseconds(r.GetProperty("usec").GetInt32());
        return FastaShuffleStatistics.Run(r.GetProperty("query").GetString()!, r.GetProperty("library").GetString()!, Matrix(r.GetProperty("matrix").GetString()!),
            r.GetProperty("gapopen").GetInt32(), r.GetProperty("gapext").GetInt32(), r.GetProperty("k").GetInt32(), seed, seed);
    }

    [Test]
    public void Corpus_HasAtLeast200Rows_EveryRowRunTwice()
    {
        var rows = Rows.Value;
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        Assert.That(rows.Count(r => r.GetProperty("branch").GetString() == "mle"), Is.GreaterThanOrEqualTo(200), "rows of the maximum-likelihood branch");
        Assert.That(rows.Select(r => r.GetProperty("k").GetInt32()).Distinct().Count(), Is.GreaterThanOrEqualTo(6), "several shuffle counts");
        Assert.That(rows.Select(r => r.GetProperty("matrix").GetString()).Distinct().Count(), Is.EqualTo(16), "all 16 built-in matrices");
    }

    [Test]
    public void EveryMleRow_ReproducesTheStatisticsLine_AndTheScoreLine()
    {
        var bad = new List<string>();
        int ok = 0;
        foreach (var r in Rows.Value.Where(r => r.GetProperty("branch").GetString() == "mle"))
        {
            var e = Run(r);
            if (e.StatisticsLine == r.GetProperty("stats_line").GetString() && e.ScoreLine == r.GetProperty("score_line").GetString())
                ok++;
            else
                bad.Add($"row {r.GetProperty("id").GetInt32()} (k {r.GetProperty("k").GetInt32()}, {r.GetProperty("matrix").GetString()}): {e.StatisticsLine} | {e.ScoreLine} vs {r.GetProperty("stats_line").GetString()} | {r.GetProperty("score_line").GetString()}");
        }

        Assert.That(bad, Is.Empty);
        Assert.That(ok, Is.GreaterThanOrEqualTo(300));
    }

    [Test]
    public void RowsOfTheOtherBranches_AreReproducedSince_WP114e_NotRefused()
    {
        // the 48 rows that WP114 refused (unscaled normal statistics, Altschul/Gish parameters) are ported in WP114e (R15-14d)
        var other = Rows.Value.Where(r => r.GetProperty("branch").GetString() == "other").ToList();
        Assert.That(other, Has.Count.EqualTo(48));
        foreach (var r in other)
        {
            var e = Run(r);
            Assert.That(e.StatisticsLine, Is.EqualTo(r.GetProperty("stats_line").GetString()), $"row {r.GetProperty("id").GetInt32()}");
            Assert.That(e.ScoreLine, Is.EqualTo(r.GetProperty("score_line").GetString()), $"row {r.GetProperty("id").GetInt32()}");
        }
    }

    [Test]
    public void Seed_IsTheMicrosecondsModulo65535_MadeOdd()
    {
        Assert.That(FastaShuffleStatistics.SeedFromMicroseconds(0), Is.EqualTo(1));
        Assert.That(FastaShuffleStatistics.SeedFromMicroseconds(123456), Is.EqualTo(57921));
        Assert.That(FastaShuffleStatistics.SeedFromMicroseconds(2), Is.EqualTo(3));
    }

    [Test]
    public void FrozenClockAtAWholeSecond_GivesTheMeasuredLine()
    {
        // ssearch36 -T 1 -q a.fa b.fa under FAKETIME="2026-01-01 00:00:00": Lambda= 0.2493;  K=0.2892, s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11
        var e = FastaShuffleStatistics.Run("MKVLAAGIVGLLLAQPSHAEQ", "MKVLAGGIVGLLLAEPSHSEQKLLTT", null, 10, 2, 500, 1, 1);
        Assert.That(e.StatisticsLine, Is.EqualTo("Statistics: (shuffled [500]) MLE statistics: Lambda= 0.2493;  K=0.2892"));
        Assert.That(e.ScoreLine, Is.EqualTo(" s-w opt: 115  Z-score: 229.6  bits: 43.2 E(1): 5.6e-11"));
    }

    [Test]
    public void BuiltInMatrices_Bl50AndBl62_EqualTheRepositoryMatrices_Others_AreSymmetricOver23Symbols()
    {
        Assert.That(FastaBuiltInMatrices.Names, Has.Count.EqualTo(16));
        foreach ((string fasta, string repo) in new[] { ("BL50", "BLOSUM50"), ("BL62", "BLOSUM62") })
        {
            Assert.That(SubstitutionMatrix.TryGet(repo, out var expected), Is.True);
            var m = FastaBuiltInMatrices.Get(fasta);
            foreach (char a in m.Alphabet)
            {
                foreach (char b in m.Alphabet)
                {
                    if (expected!.TryGetScore(a, b, out int s))
                        Assert.That(m.GetScore(a, b), Is.EqualTo(s), $"{fasta} {a}{b}");
                }
            }
        }

        foreach (string name in FastaBuiltInMatrices.Names)
        {
            var m = FastaBuiltInMatrices.Get(name.ToLowerInvariant());
            Assert.That(m.Alphabet, Is.EqualTo("ARNDCQEGHILKMFPSTWYVBZX"), name);
            foreach (char a in m.Alphabet)
            {
                foreach (char b in m.Alphabet)
                    Assert.That(m.GetScore(a, b), Is.EqualTo(m.GetScore(b, a)), $"{name} {a}{b}");
            }
        }

        Assert.That(FastaBuiltInMatrices.Get("BL80").GetScore('W', 'W'), Is.EqualTo(11), "half-bit BL80, not the repository's BLOSUM80");
        Assert.Throws<ArgumentException>(() => FastaBuiltInMatrices.Get("BLOSUM45"));
    }

    [Test]
    public void CFormatG_FollowsPrintf()
    {
        Assert.That(FastaShuffleStatistics.CFormatG(5.6e-11, 2), Is.EqualTo("5.6e-11"));
        Assert.That(FastaShuffleStatistics.CFormatG(0.2892, 4), Is.EqualTo("0.2892"));
        Assert.That(FastaShuffleStatistics.CFormatG(0.08217, 4), Is.EqualTo("0.08217"));
        Assert.That(FastaShuffleStatistics.CFormatG(0.0000123, 4), Is.EqualTo("1.23e-05"));
        Assert.That(FastaShuffleStatistics.CFormatG(12.0, 2), Is.EqualTo("12"));
        Assert.That(FastaShuffleStatistics.CFormatG(123.0, 2), Is.EqualTo("1.2e+02"));
    }

    [Test]
    public void Run_RefusesWhatItDoesNotPort()
    {
        // -z 6 is ported since WP114e2; -z above 20 with -k 1 reads behind an array in the program (valgrind) and is refused
        Assert.Throws<NotSupportedException>(() => FastaShuffleStatistics.Run("MKVLAAGIVGLL", "MKVLAAGIVGLLL", new FastaShuffleStatistics.Options { ZFlag = 22, Shuffles = 1 }));
        Assert.Throws<ArgumentException>(() => FastaShuffleStatistics.Run("", "MKV"));
    }
}
