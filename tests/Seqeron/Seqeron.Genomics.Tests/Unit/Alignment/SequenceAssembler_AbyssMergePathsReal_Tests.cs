// B10 R23a (F2140-F2142): ABySS MergePaths (--no-greedy, --greedy, -s, -G, -g) against the REAL ABySS 2.3.7 binary (apt package abyss 2.3.7-2ubuntu3, /usr/lib/abyss/MergePaths).
// Oracle: tools/review/oracles/B10/abyss_mergepaths_real_oracle.py (frozen rows: abyss_mergepaths_real_oracle.jsonl.gz through OracleData): synthetic LEN / PATH files (genome walks with tandem repeats,
// N gaps and gaps standing for runs of contigs, overlapping sub-paths, reverse-complemented pieces, cycles); the -o file, standard output, the statistics line (standard error) and the -g graph are compared byte for byte.

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssMergePathsReal_Tests
{
    private static (int Rows, int Diffs, List<string> First) Run(Func<System.Text.Json.JsonElement, bool> select)
    {
        int n = 0, diffs = 0;
        var first = new List<string>();
        foreach (var row in OracleData.ReadRows("abyss_mergepaths_real_oracle.jsonl"))
        {
            if (!select(row)) continue;
            n++;
            int k = row.GetProperty("k").GetInt32();
            var opt = new SequenceAssembler.AbyssMergePathsOptions(k, row.GetProperty("s").GetInt32(), row.GetProperty("G").GetInt64(), row.GetProperty("greedy").GetBoolean(), row.GetProperty("graph").GetBoolean());
            string real = row.GetProperty("out").GetString()!;
            try
            {
                var got = SequenceAssembler.AbyssMergePaths(row.GetProperty("len").GetString()!, row.GetProperty("paths").GetString()!, opt);
                string gotOut = string.Concat(got.Paths.Select(p => p.Id + "\t" + p.Path + "\n"));
                bool ok = gotOut == real && got.Stdout == row.GetProperty("stdout").GetString() && got.Stats == row.GetProperty("stderr").GetString() && got.GraphDot == row.GetProperty("dot").GetString();
                if (!ok)
                {
                    diffs++;
                    if (first.Count < 3) first.Add($"case {row.GetProperty("case")} k={k} {opt}\nlen\n{row.GetProperty("len").GetString()}paths\n{row.GetProperty("paths").GetString()}got\n{gotOut}\nreal\n{real}\nstdout got [{got.Stdout}] real [{row.GetProperty("stdout").GetString()}]\nstats got [{got.Stats}] real [{row.GetProperty("stderr").GetString()}]\ndot got [{got.GraphDot}] real [{row.GetProperty("dot").GetString()}]");
                }
            }
            catch (Exception e)
            {
                diffs++;
                if (first.Count < 3) first.Add($"case {row.GetProperty("case")} threw {e.GetType().Name}: {e.Message}\nlen\n{row.GetProperty("len").GetString()}paths\n{row.GetProperty("paths").GetString()}real\n{real}");
            }
        }

        return (n, diffs, first);
    }

    private static void Check(Func<System.Text.Json.JsonElement, bool> select, int minRows)
    {
        var (n, diffs, first) = Run(select);
        Assert.That(n, Is.GreaterThanOrEqualTo(minRows), "corpus rows");
        Assert.That(diffs, Is.EqualTo(0), $"{diffs}/{n} rows differ from the real MergePaths 2.3.7\n" + string.Join("\n", first));
    }

    [Test] public void NoGreedy_EqualsRealBinary() => Check(r => !r.GetProperty("greedy").GetBoolean() && !r.GetProperty("graph").GetBoolean(), 100);

    [Test] public void NoGreedyWithGraphFile_EqualsRealBinary() => Check(r => r.GetProperty("graph").GetBoolean(), 100);

    [Test] public void Greedy_EqualsRealBinary() => Check(r => r.GetProperty("greedy").GetBoolean(), 100);

    [Test] public void SeedLength_EqualsRealBinary() => Check(r => r.GetProperty("s").GetInt32() > 0, 100);

    [Test] public void GenomeSize_EqualsRealBinary() => Check(r => r.GetProperty("G").GetInt64() > 0, 100);

    [Test]
    public void Corpus_ExercisesMergedAndSubsumedPaths()
    {
        int merged = 0, fewer = 0, gaps = 0;
        foreach (var row in OracleData.ReadRows("abyss_mergepaths_real_oracle.jsonl"))
        {
            var inputs = row.GetProperty("paths").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')[1]).OrderBy(x => x).ToList();
            var outputs = row.GetProperty("out").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')[1]).OrderBy(x => x).ToList();
            if (!inputs.SequenceEqual(outputs)) merged++;
            if (outputs.Count < inputs.Count) fewer++;
            if (outputs.Any(o => o.Contains('N'))) gaps++;
        }

        Assert.That(merged, Is.GreaterThanOrEqualTo(300));
        Assert.That(fewer, Is.GreaterThanOrEqualTo(100));
        Assert.That(gaps, Is.GreaterThanOrEqualTo(50));
    }

    [Test]
    public void InvalidInput_IsRejected()
    {
        var o = new SequenceAssembler.AbyssMergePathsOptions(25);
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.AbyssMergePaths(null!, "", o));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssMergePaths("0 100\n", "0\t0+ 9+\n", o)); // the binary: "error: unexpected ID: `9'" and abort
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssMergePaths("0 100\n", "0\t0+ 0+\n", new SequenceAssembler.AbyssMergePathsOptions(0)));
        Assert.Throws<InvalidOperationException>(() => SequenceAssembler.AbyssMergePaths("0 10\n", "0\t0+\n", o)); // len >= k assertion
    }

    [Test]
    public void KnownExample_MergesOverlappingPaths()
    {
        // real: MergePaths -k25 -s30 -G1000 -o out.path len.fai p.path -> "6\t0+ 1+ 2+ 3+ 4+ 5+" (the file of the R23a probe)
        string len = "0 100 0\n1 80 0\n2 60 0\n3 90 0\n4 70 0\n5 50 0\n";
        string paths = "0\t0+ 1+ 2+\n1\t1+ 2+ 3+\n3\t2+ 3+ 4+\n4\t3+ 4+ 5+\n";
        var r = SequenceAssembler.AbyssMergePaths(len, paths, new SequenceAssembler.AbyssMergePathsOptions(25, 30, 1000, OutName: "out.path"));
        Assert.That(r.Paths, Is.EqualTo(new[] { ("6", "0+ 1+ 2+ 3+ 4+ 5+") }));
        Assert.That(r.Stdout, Is.EqualTo("Ignored 0 paths whose seeds are shorter than 30 bp.\n"));
        Assert.That(r.Stats, Is.EqualTo("n\tn:30\tL50\tLG50\tNG50\tmin\tN75\tN50\tN25\tE-size\tmax\tsum\tname\n1\t1\t1\t1\t306\t306\t306\t306\t306\t306\t306\t306\tout.path\n"));
    }
}
