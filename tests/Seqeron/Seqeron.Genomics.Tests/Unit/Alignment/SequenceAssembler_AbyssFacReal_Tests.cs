// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4) — ABySS 2.3.7 abyss-fac, real-binary parity.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R16-WP7); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/abyss_fac_real_oracle.py (apt abyss 2.3.7 abyss-fac; TestData/Assembly/abyss_fac_real_oracle.jsonl.gz, 600 runs).

using System.Text;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssFacReal_Tests
{
    private static List<AbyssFacSequence> Records(JsonElement row) => row.GetProperty("records").EnumerateArray().Select(r =>
    {
        var sb = new StringBuilder();
        foreach (var seg in r.GetProperty("segs").EnumerateArray())
            for (int i = 0; i < seg[1].GetInt32(); i++) sb.Append(seg[0].GetString());
        var c = r.GetProperty("comment");
        return new AbyssFacSequence(sb.ToString(), c.ValueKind == JsonValueKind.Null ? null : c.GetString());
    }).ToList();

    [Test]
    public void CalculateAbyssContiguity_MatchesRealAbyssFac_AllRuns()
    {
        var rows = OracleData.ReadRows("abyss_fac_real_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(60));
        int runs = 0;
        var mismatches = new List<string>();
        foreach (var row in rows)
        {
            var recs = Records(row);
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var o = run.GetProperty("options").EnumerateArray().Select(x => x.GetString()!).ToList();
                int minLength = o.Contains("-s") ? int.Parse(o[o.IndexOf("-s") + 1]) : 500;
                long genome = o.Contains("-G") ? long.Parse(o[o.IndexOf("-G") + 1]) : 0;
                var c = CalculateAbyssContiguity(recs, minLength, genome, o.Contains("--count-ambig"), o.Contains("--trim-masked"), !o.Contains("--no-chastity"));
                string exp = run.GetProperty("stdout").GetString()!;
                string got = FormatAbyssContiguity(c, minLength, exp.TrimEnd('\n').Split('\t')[^1]); // the name column is the temporary file path of the real run
                if (got != exp) mismatches.Add($"case {row.GetProperty("case")} {string.Join(' ', o)}\n  exp {exp.Replace("\n", "|")}\n  got {got.Replace("\n", "|")}");
                runs++;
            }
        }
        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(8)));
        Assert.That(runs, Is.EqualTo(600));
    }

    [Test]
    public void CalculateAbyssContiguity_N50_AscendingRule_DiffersFromQuastAtExactHalf()
    {
        // {10, 5, 5}: the ascending cumulative length reaches 10 = 50% at the second 5, so abyss-fac prints N50 5 and L50 3; QUAST's descending rule gives N50 10.
        var seqs = new[] { new string('A', 10), new string('C', 5), new string('G', 5) };
        var c = CalculateAbyssContiguity(seqs, minLength: 1);
        Assert.That((c.N50, c.L50, c.Sum), Is.EqualTo((5, 3, 20L)));
        Assert.That(CalculateStats(seqs, 3).N50, Is.EqualTo(10));
    }

    [Test]
    public void CalculateAbyssContiguity_CountsOnlyAcgt_AndTrimsMaskedEnds()
    {
        var seqs = new[] { "acgtNNNNACGTRY" };
        Assert.That(CalculateAbyssContiguity(seqs, 1).Sum, Is.EqualTo(8));
        Assert.That(CalculateAbyssContiguity(seqs, 1, countAmbiguous: true).Sum, Is.EqualTo(14));
        Assert.That(CalculateAbyssContiguity(new[] { "nnACGTac" }, 1, trimMasked: true, countAmbiguous: true).Sum, Is.EqualTo(4));
    }

    [Test]
    public void CalculateAbyssContiguity_Empty_AndInvalid()
    {
        var c = CalculateAbyssContiguity(Array.Empty<string>(), 1);
        Assert.That((c.Count, c.CountAtLeastMin, c.L50, c.N50, c.Sum, c.ESize), Is.EqualTo((0, 0, 0, 0, 0L, 0)));
        Assert.Throws<ArgumentNullException>(() => CalculateAbyssContiguity((IEnumerable<string>)null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateAbyssContiguity(new[] { "ACGT" }, -1));
    }
}
