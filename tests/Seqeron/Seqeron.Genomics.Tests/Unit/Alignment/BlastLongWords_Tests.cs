using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>Word sizes 5, 6 and 7 of BlastTranslatedSearch / BlastProteinSearch against recorded NCBI BLAST+ 2.12.0
/// <c>tblastn -subject</c> / <c>blastp -db</c> runs (<c>tools/review/oracles/B10/blast_long_words_oracle.py</c>, seed 2).</summary>
[TestFixture]
public class BlastLongWords_Tests
{
    private const int RecordedRuns = 40;

    private static List<JsonElement> Runs()
        => [.. OracleData.ReadAllText("blast_long_words_oracle.jsonl")
            .Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(line => JsonDocument.Parse(line).RootElement.Clone())];

    [Test]
    public void RecordedBlast212Runs_AreReproduced()
    {
        var runs = Runs();
        Assert.Multiple(() =>
        {
            Assert.That(runs, Has.Count.EqualTo(RecordedRuns));
            foreach (var run in runs)
                Assert.That(Port(run, BlastLongWordRules.BlastPlus212), Is.EqualTo(Reference(run)), Name(run));
        });
    }

    // Word sizes 6 and 7 build the same compressed tables in every release, so with an explicit -threshold the current rules
    // give the 2.12.0 results too.
    [Test]
    public void WordSizes6And7_WithExplicitThreshold_DoNotDependOnTheRules()
    {
        var runs = Runs().Where(r => r.GetProperty("word").GetInt32() > 5
            && r.GetProperty("threshold").ValueKind == JsonValueKind.Number).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(runs, Is.Not.Empty);
            foreach (var run in runs)
                Assert.That(Port(run, BlastLongWordRules.Current), Is.EqualTo(Reference(run)), Name(run));
        });
    }

    // tblastn 2.12.0 -word_size 5 -threshold 19.3 indexes the query words that hold X (WWXDD), giving the second hit of the
    // two-hit window; the compressed table of 2.16.0 and later (s_CompressedAddWordHits) skips them.
    [Test]
    public void WordSize5_WordsWithX_AreIndexedOnlyByBlast212()
    {
        const string marker = "WWXDDDDWWW";
        string[] contigs = ["TGGTGGGCTGGTGGTGGTGGTTGGTGGTGGTAATAATAA"];
        var options = new BlastTranslatedSearch.Options { MaxEValue = 1000, EffectiveDatabaseLength = 1_000_000 };

        var old = BlastTranslatedSearch.Search([marker], contigs, options with { WordRules = BlastLongWordRules.BlastPlus212, Threshold = 19.3 });
        var current = BlastTranslatedSearch.Search([marker], contigs, options);

        Assert.Multiple(() =>
        {
            Assert.That(old, Has.Count.EqualTo(1));
            Assert.That((old[0].QueryStart, old[0].QueryEnd, old[0].SubjectStart, old[0].SubjectEnd), Is.EqualTo((0, 9, 1, 30)));
            Assert.That(old[0].BitScore.ToString("0.0", CultureInfo.InvariantCulture), Is.EqualTo("23.9"));
            Assert.That(current, Is.Empty);
        });
    }

    // blast_args.cpp: -word_size 5 / 6 / 7 takes T = 19.3 / 21 / 20.25 since BLAST+ 2.16.0; 2.12.0 keeps the program default.
    [TestCase(3, BlastLongWordRules.Current, 13, 19.3)]
    [TestCase(5, BlastLongWordRules.Current, 19.3, 19.3)]
    [TestCase(6, BlastLongWordRules.Current, 21, 21)]
    [TestCase(7, BlastLongWordRules.Current, 20.25, 20.25)]
    [TestCase(5, BlastLongWordRules.BlastPlus212, 13, 11)]
    [TestCase(6, BlastLongWordRules.BlastPlus212, 13, 11)]
    [TestCase(7, BlastLongWordRules.BlastPlus212, 13, 11)]
    public void DefaultThreshold_FollowsWordSizeAndRules(int wordSize, BlastLongWordRules rules, double tblastn, double blastp)
    {
        var translated = new BlastTranslatedSearch.Options { WordSize = wordSize, WordRules = rules };
        var protein = new BlastProteinSearch.Options { WordSize = wordSize, WordRules = rules };

        Assert.Multiple(() =>
        {
            Assert.That(translated.Threshold, Is.EqualTo(tblastn));
            if (wordSize > 3)
                Assert.That(protein.CompressedThreshold, Is.EqualTo(blastp));
            Assert.That((translated with { Threshold = 100 }).Threshold, Is.EqualTo(100));
        });
    }

    [TestCase(2)]
    [TestCase(4)]
    [TestCase(8)]
    public void Search_UnsupportedWordSize_Throws(int wordSize)
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => BlastTranslatedSearch.Search(["MKVLAAGGHW"], ["ATGAAA"], new() { WordSize = wordSize }),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => BlastProteinSearch.Search("MKVLAAGGHW", ["MKVLAAGGHW"], new() { WordSize = wordSize }),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }

    private static string Name(JsonElement run)
        => $"{run.GetProperty("program").GetString()} {run.GetProperty("setting").GetString()} query {run.GetProperty("query").GetString()}";

    private static List<string> Reference(JsonElement run)
        => [.. run.GetProperty("blast").EnumerateArray()
            .Select(h => Row(h[0].GetString()!, h[1].GetString()!, h[2].GetInt32(), h[3].GetInt32(), h[4].GetInt32(), h[5].GetInt32(),
                h[6].GetDouble(), h[7].GetDouble(), h[8].GetDouble()))
            .Order(StringComparer.Ordinal)];

    private static List<string> Port(JsonElement run, BlastLongWordRules rules)
    {
        string query = run.GetProperty("query").GetString()!;
        var subjects = run.GetProperty("subjects").EnumerateArray().Select(s => s.GetString()!).ToList();
        int word = run.GetProperty("word").GetInt32();
        double? threshold = run.GetProperty("threshold").ValueKind == JsonValueKind.Null ? null : run.GetProperty("threshold").GetDouble();
        double evalue = run.GetProperty("evalue").GetDouble();
        if (run.GetProperty("program").GetString() == "tblastn")
        {
            var options = new BlastTranslatedSearch.Options
            {
                WordSize = word,
                WordRules = rules,
                MaxEValue = evalue,
                EffectiveDatabaseLength = 1_000_000,
            };
            if (threshold is { } t)
                options = options with { Threshold = t };
            return [.. BlastTranslatedSearch.Search([query], subjects, options)
                .Select(h => Row($"c{h.SubjectIndex}", h.Frame > 0 ? "+" : "-", Math.Min(h.SubjectStart, h.SubjectEnd) - 1,
                    Math.Max(h.SubjectStart, h.SubjectEnd) - 1, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
                    h.AlignedQuery.Zip(h.AlignedSubject).Count(p => p.First == p.Second) / (double)h.AlignedQuery.Length))
                .Order(StringComparer.Ordinal)];
        }

        var search = new BlastProteinSearch.Options
        {
            WordSize = word,
            WordRules = rules,
            MaxEValue = evalue,
            CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)run.GetProperty("cbs").GetInt32(),
        };
        if (threshold is { } value)
            search = search with { CompressedThreshold = value };
        return [.. BlastProteinSearch.Search(query, subjects, search)
            .Select(h => Row($"c{h.SubjectIndex}", "+", h.SubjectStart, h.SubjectEnd, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
                h.Identities / (double)h.Columns))
            .Order(StringComparer.Ordinal)];
    }

    // blast_format/tabular.cpp: the printed bit score and E-value
    private static string Row(string id, string strand, int start, int end, int qStart, int qEnd, double bits, double e, double identity)
    {
        string format = e < 1e-180 ? "0" : e < 0.0009 ? "0.00e+00" : e < 0.1 ? "0.000" : e < 1 ? "0.00" : e < 10 ? "0.0" : "0";
        double printed = e < 1e-180 ? 0 : double.Parse(e.ToString(format, CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        return string.Create(CultureInfo.InvariantCulture,
            $"{id} {strand} {start}-{end} {qStart}-{qEnd} {(bits > 99.9 ? Math.Truncate(bits) : Math.Round(bits, 1))} {printed} {identity:F9}");
    }
}
