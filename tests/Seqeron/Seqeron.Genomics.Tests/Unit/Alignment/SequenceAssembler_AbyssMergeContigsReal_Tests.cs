// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4) — ABySS 2.3.7 MergeContigs, real-binary parity of the Scaffold gap/overlap merge.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R16-WP7); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/abyss_mergecontigs_real_oracle.py (apt abyss 2.3.7 MergeContigs; TestData/Assembly/abyss_mergecontigs_real_oracle.jsonl.gz).
// A path `c0 mN c1 ...` (ambiguous node of m bases, every edge to it at distance -(k-1)) corresponds to the port link gap d = m - (k-1).

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssMergeContigsReal_Tests
{
    private static string Rc(string s)
    {
        const string from = "ACGTRYMKBDHVNWSacgtrymkbdhvnws", to = "TGCAYRKMVHDBNWStgcayrkmvhdbnws";
        var a = s.Reverse().Select(c => to[from.IndexOf(c)]).ToArray();
        return new string(a);
    }

    [Test]
    public void Scaffold_MatchesRealMergeContigs_PathsWithAmbiguousNodes()
    {
        var rows = OracleData.ReadRows("abyss_mergecontigs_real_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        var mismatches = new List<string>();
        int exact = 0;
        foreach (var row in rows)
        {
            int k = row.GetProperty("k").GetInt32();
            var contigs = row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var rev = row.GetProperty("reversed").EnumerateArray().Select(x => x.GetBoolean()).ToList();
            var gaps = row.GetProperty("gaps").EnumerateArray().Select(x => x.GetInt32()).ToList();
            string expected = row.GetProperty("merged").GetString()!;
            var links = new List<ScaffoldLink>();
            for (int i = 0; i + 1 < contigs.Count; i++)
                links.Add(new ScaffoldLink(i, i + 1, gaps[i] - (k - 1), rev[i], rev[i + 1]));
            var got = Scaffold(contigs, links, unknownGapLength: 1);
            if (got.Count != 1) { mismatches.Add($"case {row.GetProperty("case")}: {got.Count} scaffolds"); continue; }
            if (got[0] == expected) exact++;
            else if (got[0] == Rc(expected)) exact++;
            else mismatches.Add($"case {row.GetProperty("case")} k={k} gaps=[{string.Join(',', gaps)}] rev=[{string.Join(',', rev)}]\n  exp {expected}\n  got {got[0]}");
        }
        Assert.That(mismatches, Is.Empty, $"{mismatches.Count}/{rows.Count} differ:\n" + string.Join("\n", mismatches.Take(6)));
        Assert.That(exact, Is.EqualTo(rows.Count));
    }
}
