using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>The special letters J, U, O, B, Z, X and '*' in the BLAST+ protein searches (F4300-F4302), against NCBI BLAST+
/// 2.12.0 (<c>tools/review/oracles/B10/blast_special_residues_oracle.py</c>): J has its own BLOSUM62 row, U scores as C, O
/// as X (<c>BlastScoreBlkProteinMatrixLoad</c>).</summary>
[TestFixture]
public class BlastSpecialResidues_Tests
{
    private const string Left = "MKTAYWAKQRQISFVKSHFSRQ", Right = "LEERLGLIEVQAPILSRVGDGT";

    // blastp -subject -seg no, query Left + q + Right against Left + s + Right: score, identities, positives.
    [TestCase('A', 'A', 0, 226, 45, 45)]
    [TestCase('J', 'I', 0, 225, 44, 44)] // J-I scores 3 but is not counted as a positive
    [TestCase('J', 'L', 0, 225, 44, 44)]
    [TestCase('J', 'J', 0, 225, 45, 45)]
    [TestCase('J', 'A', 0, 221, 44, 44)]
    [TestCase('U', 'C', 0, 231, 44, 45)] // U scores as C; the letters are not identical
    [TestCase('U', 'U', 0, 231, 45, 45)]
    [TestCase('U', 'A', 0, 222, 44, 44)]
    [TestCase('O', 'A', 0, 221, 44, 44)]
    [TestCase('O', 'O', 0, 221, 45, 45)]
    [TestCase('X', 'X', 0, 221, 45, 45)] // identical letters are positives whatever their score
    [TestCase('X', 'O', 0, 221, 44, 44)]
    [TestCase('B', 'B', 0, 226, 45, 45)]
    [TestCase('Z', 'B', 0, 222, 44, 44)]
    [TestCase('J', 'L', 2, 232, 44, 44)]
    [TestCase('U', 'C', 2, 237, 44, 45)]
    [TestCase('O', 'O', 2, 227, 45, 45)]
    public void ProteinSearch_ScoresAndCountsAsBlastp(char q, char s, int mode, int score, int identities, int positives)
    {
        var hit = BlastProteinSearch.Search(Left + q + Right, [Left + s + Right],
            new BlastProteinSearch.Options { CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)mode }).Single();

        Assert.That((hit.Score, hit.Identities, hit.Positives), Is.EqualTo((score, identities, positives)));
    }

    // The "Lambda K H" block of blastp and tblastn (identical for both) for a 100-residue query followed by 40 copies of a
    // letter: every letter but X takes part in the composition, pyrrolysine being replaced by X.
    [TestCase('J', 0.334, 0.144, 0.457)]
    [TestCase('B', 0.330, 0.139, 0.453)]
    [TestCase('Z', 0.308, 0.124, 0.365)]
    [TestCase('U', 0.336, 0.142, 0.658)]
    [TestCase('*', 0.448, 0.200, 1.26)]
    [TestCase('O', 0.319, 0.131, 0.447)]
    [TestCase('X', 0.319, 0.131, 0.447)]
    public void UngappedKarlinBlock_CountsTheLettersBlastCounts(char letter, double lambda, double k, double h)
    {
        const string query = "CYNHDSPSMEDSAMFVAPHGYDLAAAWAMEFATGPSWGKGGPIAFWDQIDLTFTEIIYSTMYRSGMFQKWKNPTDQTMKSASRIVYYMQQTGAEWWGMTK";

        var block = BlastUngappedKarlin.Compute(query + new string(letter, 40));

        Assert.Multiple(() =>
        {
            Assert.That(block.Lambda, Is.EqualTo(lambda).Within(0.0005));
            Assert.That(block.K, Is.EqualTo(k).Within(0.0005));
            Assert.That(block.H, Is.EqualTo(h).Within(h > 1 ? 0.005 : 0.0005));
        });
    }

    // The exhaustive marker engine aligns with the same table: J-L 3, U-C 9, O-A -1; J pairs are not positives.
    [TestCase("WWWWJWWWW", "WWWWLWWWW", 91, 8)]
    [TestCase("WWWWUWWWW", "WWWWCWWWW", 97, 9)]
    [TestCase("WWWWOWWWW", "WWWWAWWWW", 87, 8)]
    public void LocalAlign_UsesTheBlastTable(string query, string subject, int score, int positives)
    {
        var alignment = BlastProteinExtension.LocalAlign(query, subject);

        Assert.That((alignment.Score, alignment.Positives, alignment.Columns), Is.EqualTo((score, positives, 9)));
    }

    [Test]
    public void RecordedBlast212Runs_AreReproduced()
    {
        var runs = OracleData.ReadAllText("blast_special_residues_oracle.jsonl")
            .Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(line => JsonDocument.Parse(line).RootElement.Clone()).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(runs, Has.Count.GreaterThanOrEqualTo(30));
            foreach (var run in runs)
                Assert.That(Port(run), Is.EqualTo(Reference(run)),
                    $"{run.GetProperty("program").GetString()} word {run.GetProperty("word").GetInt32()} query {run.GetProperty("query").GetString()}");
        });
    }

    internal static List<string> Reference(JsonElement run)
        => [.. run.GetProperty("blast").EnumerateArray()
            .Select(h => Row(h[0].GetString()!, h[1].GetString()!, h[2].GetInt32(), h[3].GetInt32(), h[4].GetInt32(), h[5].GetInt32(),
                h[6].GetDouble(), h[7].GetDouble(), h[8].GetDouble(), h[9].GetInt32()))
            .Order(StringComparer.Ordinal)];

    internal static List<string> Port(JsonElement run)
    {
        string query = run.GetProperty("query").GetString()!;
        var subjects = run.GetProperty("subjects").EnumerateArray().Select(s => s.GetString()!).ToList();
        int word = run.GetProperty("word").GetInt32();
        double evalue = run.GetProperty("evalue").GetDouble();
        if (run.GetProperty("program").GetString() == "tblastn")
        {
            var options = new BlastTranslatedSearch.Options
            {
                WordSize = word,
                WordRules = BlastLongWordRules.BlastPlus212,
                MaxEValue = evalue,
                EffectiveDatabaseLength = run.TryGetProperty("dbsize", out var size) ? size.GetInt64() : 1_000_000,
            };
            return [.. BlastTranslatedSearch.Search([query], subjects, options)
                .Select(h => Row($"c{h.SubjectIndex}", h.Frame > 0 ? "+" : "-", Math.Min(h.SubjectStart, h.SubjectEnd) - 1,
                    Math.Max(h.SubjectStart, h.SubjectEnd) - 1, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
                    h.AlignedQuery.Zip(h.AlignedSubject).Count(p => p.First == p.Second) / (double)h.AlignedQuery.Length, 0))
                .Order(StringComparer.Ordinal)];
        }

        var search = new BlastProteinSearch.Options
        {
            WordSize = word,
            WordRules = BlastLongWordRules.BlastPlus212,
            MaxEValue = evalue,
            CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)run.GetProperty("cbs").GetInt32(),
            SegFilterQuery = run.GetProperty("seg").GetString() == "yes",
        };
        return [.. BlastProteinSearch.Search(query, subjects, search)
            .Select(h => Row($"c{h.SubjectIndex}", "+", h.SubjectStart, h.SubjectEnd, h.QueryStart, h.QueryEnd, h.BitScore, h.EValue,
                h.Identities / (double)h.Columns, h.Positives))
            .Order(StringComparer.Ordinal)];
    }

    // blast_format/tabular.cpp: the printed bit score and E-value
    private static string Row(string id, string strand, int start, int end, int qStart, int qEnd, double bits, double e,
        double identity, int positives)
    {
        string format = e < 1e-180 ? "0" : e < 0.0009 ? "0.00e+00" : e < 0.1 ? "0.000" : e < 1 ? "0.00" : e < 10 ? "0.0" : "0";
        double printed = e < 1e-180 ? 0 : double.Parse(e.ToString(format, CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        return string.Create(CultureInfo.InvariantCulture,
            $"{id} {strand} {start}-{end} {qStart}-{qEnd} {(bits > 99.9 ? Math.Truncate(bits) : Math.Round(bits, 1))} {printed} {identity:F9} {positives}");
    }
}
