using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (F3950-F3952): the protein marker search and <see cref="BlastTranslatedSearch"/> run one tblastn pipeline:
/// word lookup over the BLAST+ toolkit matrix (words with B, Z, X included), seeding and preliminary extension on the 2-bit packed
/// translation, ambiguous codons as X in the traceback, no E-value filter before the sum-statistics linking, one stat_length for the
/// E-values of a subject. All expected values are from NCBI BLAST+ 2.12.0 <c>tblastn</c>
/// (tools/review/oracles/B10/tblastn_marker_words_oracle.py).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinWords_Tests
{
    private static IReadOnlyList<MarkerHit> Search(string marker, string dna, double maxEValue = 1000)
        => FindProteinMarkerHits(marker, [("c0", dna)], maxEValue: maxEValue, compositionBasedStatistics: CompositionBasedStatistics.None);

    // subject WWWGGGGC?A: with X from NNN the word CSA scores 9 - 1 + 4 = 12 < 13 (toolkit matrix; the matrix file says 13)
    [Test]
    public void NeighbourhoodWords_UseTheToolkitMatrix_XScoresMinusOne()
    {
        Assert.That(Search("WWWDDDDCSA", "TGGTGGTGGGGTGGTGGTGGTTGTNNNGCTTAATAATAA"), Is.Empty);
        var hit = Search("WWWDDDDCSA", "TGGTGGTGGGGTGGTGGTGGTTGTTCTGCTTAATAATAA").Single();
        Assert.Multiple(() =>
        {
            Assert.That((hit.Start, hit.End, hit.MarkerStart, hit.MarkerEnd), Is.EqualTo((0, 29, 0, 9)));
            Assert.That(hit.EValue.ToString("0.00e+00", CultureInfo.InvariantCulture), Is.EqualTo("2.06e-06"));
        });
    }

    // the query words WWX / WWB / WWZ are one of the two word hits each search needs; tblastn: raw scores 50, 55, 55
    [TestCase("WWXDDDDWWW", "TGGTGGGCTGGTGGTGGTGGTTGGTGGTGGTAATAATAA", 50)]
    [TestCase("WWBDDDDWWW", "TGGTGGAATGGTGGTGGTGGTTGGTGGTGGTAATAATAA", 55)]
    [TestCase("WWZDDDDWWW", "TGGTGGCAAGGTGGTGGTGGTTGGTGGTGGTAATAATAA", 55)]
    public void QueryWordsWithBZX_AreSeeded(string marker, string dna, int rawScore)
    {
        var hit = Search(marker, dna).Single();
        var parameters = BlastStatistics.GetBlosum62GappedParameters(11, 1);
        Assert.Multiple(() =>
        {
            Assert.That((hit.Start, hit.End), Is.EqualTo((0, 29)));
            Assert.That(hit.BitScore, Is.EqualTo(BlastStatistics.BitScore(rawScore, parameters)).Within(1e-9));
        });
    }

    // RAY, SAR, MTH are B, Z, J for the translator; BLAST+ scores X: raw score 83, E = 7.72e-12
    [Test]
    public void AmbiguousCodons_AreScoredAsX()
    {
        var hit = Search("WWWKDNEIQLWWW", "TGGTGGTGGAAAGATRAYSARMTHCAATTATGGTGGTGGTAATAATAA").Single();
        var parameters = BlastStatistics.GetBlosum62GappedParameters(11, 1);
        Assert.Multiple(() =>
        {
            Assert.That(hit.BitScore, Is.EqualTo(BlastStatistics.BitScore(83, parameters)).Within(1e-9));
            Assert.That(hit.EValue.ToString("0.00e+00", CultureInfo.InvariantCulture), Is.EqualTo("7.72e-12"));
        });
    }

    // Recorded tblastn runs on which the previous private driver (and, for -subject, BlastTranslatedSearch) differed: -db runs are
    // replayed through FindProteinMarkerHits, -subject -dbsize 1000000 runs (word size 3 and 5, BLAST+ 2.12.0 rules) through
    // BlastTranslatedSearch.
    [Test]
    public void RecordedTblastnRuns_AreReproduced()
    {
        using var reader = new StreamReader(OracleData.Open("tblastn_marker_words_oracle.jsonl"));
        var failures = new List<string>();
        int runs = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            using var doc = JsonDocument.Parse(line);
            var run = doc.RootElement;
            runs++;
            var expected = run.GetProperty("blast").EnumerateArray()
                .Select(h => (h[0].GetString()!, h[1].GetString()!, h[2].GetInt32(), h[3].GetInt32(), h[4].GetInt32(), h[5].GetInt32(),
                    Bits(h[6].GetDouble()), h[7].GetDouble(), Math.Round(h[8].GetDouble(), 9)))
                .Order().ToList();
            var actual = Port(run)
                .Select(h => (h.Id, h.Strand, h.Start, h.End, h.QStart, h.QEnd, Bits(h.Bits), EValue(h.EValue), Math.Round(h.Identity, 9)))
                .Order().ToList();
            if (!expected.SequenceEqual(actual))
                failures.Add($"seed {run.GetProperty("seed")} case {run.GetProperty("id")} {run.GetProperty("kind")} cbs {run.GetProperty("cbs")}");
        }

        Assert.Multiple(() =>
        {
            Assert.That(runs, Is.EqualTo(44));
            Assert.That(failures, Is.Empty);
        });
    }

    private static IEnumerable<(string Id, string Strand, int Start, int End, int QStart, int QEnd, double Bits, double EValue, double Identity)>
        Port(JsonElement run)
    {
        string marker = run.GetProperty("marker").GetString()!;
        var contigs = run.GetProperty("contigs").EnumerateArray().Select(c => c.GetString()!).ToList();
        double maxEValue = run.GetProperty("evalue").GetDouble();
        if (run.TryGetProperty("mode", out var mode))
        {
            int word = mode.GetInt32();
            var options = new BlastTranslatedSearch.Options
            {
                WordSize = word,
                Threshold = word == 3 ? 13 : 19.3,
                WordRules = BlastLongWordRules.BlastPlus212, // recorded with BLAST+ 2.12.0
                MaxEValue = maxEValue,
                EffectiveDatabaseLength = 1_000_000,
            };
            return BlastTranslatedSearch.Search([marker], contigs, options).Select(h => ($"c{h.SubjectIndex}", h.Frame > 0 ? "+" : "-",
                Math.Min(h.SubjectStart, h.SubjectEnd) - 1, Math.Max(h.SubjectStart, h.SubjectEnd) - 1, h.QueryStart, h.QueryEnd,
                h.BitScore, h.EValue, h.AlignedQuery.Zip(h.AlignedSubject).Count(p => p.First == p.Second) / (double)h.AlignedQuery.Length));
        }

        return FindProteinMarkerHits(marker, contigs.Select((c, i) => ($"c{i}", c)), maxEValue: maxEValue,
                sumStatistics: run.GetProperty("sum").GetBoolean(),
                compositionBasedStatistics: (CompositionBasedStatistics)run.GetProperty("cbs").GetInt32())
            .Select(h => (h.SequenceId, h.Strand.ToString(), h.Start, h.End, h.MarkerStart, h.MarkerEnd, h.BitScore, h.EValue, h.Identity));
    }

    // blast_format/tabular.cpp: the printed bit score and E-value
    private static double Bits(double bits) => bits > 99.9 ? Math.Truncate(bits) : Math.Round(bits, 1);

    private static double EValue(double e)
    {
        string format = e < 1e-180 ? "0" : e < 0.0009 ? "0.00e+00" : e < 0.1 ? "0.000" : e < 1 ? "0.00" : e < 10 ? "0.0" : "0";
        return e < 1e-180 ? 0 : double.Parse(e.ToString(format, CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
    }
}
