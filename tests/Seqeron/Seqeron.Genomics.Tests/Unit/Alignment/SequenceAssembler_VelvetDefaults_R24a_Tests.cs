// B10 R24a (F2200-F2205): the DEFAULTS of the Velvet repeat-resolution entry points are those of the REAL velveth/velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8).
// Oracle: tools/review/oracles/B10/velvet_default_real_oracle.py. velvetg was run with -exp_cov (number or auto) and, for part of the paired rows, -ins_length[_sd]; nothing else.
// The port is called with the same arguments and no other; contigs must be equal including letter case (-coverage_mask 1).

using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetDefaults_R24a_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }));

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(r.ToUpperInvariant(), s.ToUpperInvariant()) < 0 ? r : s; }

    private static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<JsonElement> Rows(string kind) => OracleData.ReadRows("velvet_default_real_oracle.jsonl").Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static List<string> Strings(JsonElement a) => a.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> Run(JsonElement row)
    {
        var reads = Strings(row.GetProperty("reads"));
        int k = row.GetProperty("k").GetInt32();
        double? exp = row.GetProperty("exp").GetString() is var e && e == "auto" ? null : double.Parse(e!, System.Globalization.CultureInfo.InvariantCulture);
        switch (row.GetProperty("kind").GetString())
        {
            case "pairs":
                var pairs = Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList();
                if (row.TryGetProperty("ins", out var ins) && row.GetProperty("sd").ValueKind == JsonValueKind.Number)
                    return SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, k, ins.GetInt32(), row.GetProperty("sd").GetInt32(), exp);
                return SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(pairs, ins.ValueKind == JsonValueKind.Number ? ins.GetInt32() : null, null)], k, exp);
            case "single":
                return SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, exp);
            default:
                return SequenceAssembler.ResolveRepeatsWithLongReads(reads, Strings(row.GetProperty("longs")), k, exp);
        }
    }

    [TestCase("pairs", 100)]
    [TestCase("long", 80)]
    [TestCase("single", 80)]
    [TestCase("polya", 60)]
    public void Defaults_EqualRealVelvetg_LetterCase(string kind, int count)
    {
        var rows = Rows(kind);
        Assert.That(rows, Has.Count.EqualTo(count));
        var wrong = rows.Where(r => !CanonSorted(Run(r)).SequenceEqual(CanonSorted(Strings(r.GetProperty("contigs")))))
            .Select(r => r.GetProperty("name").GetString()).ToList();
        Assert.That(wrong, Is.Empty);
    }

    /// <summary>The corpus exercises what the defaults changed: auto and numeric -exp_cov, lower-case (masked) contigs, and rows where the old defaults differ from velvetg.</summary>
    [Test]
    public void Corpus_DiscriminatesTheOldDefaults()
    {
        var rows = OracleData.ReadRows("velvet_default_real_oracle.jsonl").ToList();
        int auto = rows.Count(r => r.GetProperty("exp").GetString() == "auto");
        int masked = rows.Count(r => Strings(r.GetProperty("contigs")).Any(c => c.Any(char.IsAsciiLetterLower)));
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(320));
            Assert.That(auto, Is.InRange(120, 220));
            Assert.That(masked, Is.GreaterThanOrEqualTo(1));
        });
    }
}
