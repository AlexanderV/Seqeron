// B10 R20c (F1940): ABySS PathOverlap (--overlap, --assemble, --assemble --SS, --trim) against the REAL ABySS 2.3.7 binary (apt package abyss 2.3.7-2ubuntu3, /usr/lib/abyss/PathOverlap).
// Oracle: tools/review/oracles/B10/abyss_pathoverlap_real_oracle.py (frozen rows: abyss_pathoverlap_real_oracle.jsonl.gz through OracleData): random complement-closed contig graphs in ADJ format and
// path files (random walks, families of overlapping sub-walks, reverse-complemented pieces, gap nodes); the written paths (standard output; --overlap writes none), the -r repeat-contig file and the graph written by -g (ADJ text: merged path vertices, summed lengths / coverage, overlap-edge distances) are compared.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssPathOverlapReal_Tests
{
    private static (int Rows, int Diffs, List<string> First) Run(string mode, bool ss)
    {
        int n = 0, diffs = 0;
        var first = new List<string>();
        foreach (var row in OracleData.ReadRows("abyss_pathoverlap_real_oracle.jsonl"))
        {
            if (row.GetProperty("mode").GetString() != mode || row.GetProperty("ss").GetBoolean() != ss) continue;
            n++;
            var m = mode switch { "assemble" => SequenceAssembler.AbyssPathOverlapMode.Assemble, "trim" => SequenceAssembler.AbyssPathOverlapMode.Trim, _ => SequenceAssembler.AbyssPathOverlapMode.Overlap };
            var got = SequenceAssembler.AbyssPathOverlap(row.GetProperty("adj").GetString()!, row.GetProperty("paths").GetString()!, new SequenceAssembler.AbyssPathOverlapOptions(m, ss, 25));
            var realPaths = row.GetProperty("stdout").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries).ToList();
            var gotPaths = got.Paths.Select(p => p.Id + "\t" + p.Path).ToList();
            var realRepeats = row.GetProperty("repeats").EnumerateArray().Select(x => x.GetString()!).ToList();
            bool ok = gotPaths.SequenceEqual(realPaths) && (mode != "trim" || got.RepeatContigs.SequenceEqual(realRepeats)) && got.GraphAdj == row.GetProperty("graph").GetString();
            if (!ok)
            {
                diffs++;
                if (first.Count < 3) first.Add($"[{mode} ss={ss}] case {row.GetProperty("case")}\n paths\n{row.GetProperty("paths").GetString()}\n got\n{string.Join("\n", gotPaths)}\n real\n{string.Join("\n", realPaths)}\n graph got\n{got.GraphAdj}\n graph real\n{row.GetProperty("graph").GetString()}\n repeats got {string.Join(",", got.RepeatContigs)} real {string.Join(",", realRepeats)}");
            }
        }

        return (n, diffs, first);
    }

    private static void Check(string mode, bool ss)
    {
        var (n, diffs, first) = Run(mode, ss);
        Assert.That(n, Is.GreaterThanOrEqualTo(200), "corpus rows");
        Assert.That(diffs, Is.EqualTo(0), $"{diffs}/{n} rows differ from the real PathOverlap 2.3.7\n" + string.Join("\n", first));
    }

    [Test] public void Overlap_EqualsRealBinary() => Check("overlap", false);

    [Test] public void Assemble_EqualsRealBinary() => Check("assemble", false);

    [Test] public void AssembleStrandSpecific_EqualsRealBinary() => Check("assemble", true);

    [Test] public void Trim_EqualsRealBinary() => Check("trim", false);

    [Test]
    public void Corpus_ExercisesMergedAndTrimmedPaths()
    {
        int merged = 0, trimmed = 0;
        foreach (var row in OracleData.ReadRows("abyss_pathoverlap_real_oracle.jsonl"))
        {
            string mode = row.GetProperty("mode").GetString()!;
            var inputs = row.GetProperty("paths").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')[1]).OrderBy(x => x).ToList();
            var outputs = row.GetProperty("stdout").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')[1]).OrderBy(x => x).ToList();
            if (mode == "assemble" && !inputs.SequenceEqual(outputs)) merged++;
            if (mode == "trim" && row.GetProperty("repeats").GetArrayLength() > 0) trimmed++;
        }

        Assert.That(merged, Is.GreaterThanOrEqualTo(100));
        Assert.That(trimmed, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void NonWalkPath_AbortsLikeTheRealBinary_AndInvalidInputIsRejected()
    {
        const string adj = "0 50 100\t; 1+\t; \n1 60 100\t;\t; 0+\n";
        var r = SequenceAssembler.AbyssPathOverlap(adj, "7\t0+ 1+\n", new SequenceAssembler.AbyssPathOverlapOptions(SequenceAssembler.AbyssPathOverlapMode.Assemble));
        Assert.That(r.Paths, Is.EqualTo(new[] { ("7", "0+ 1+") }));
        Assert.That(r.GraphAdj, Does.StartWith("7 "), "the path vertex carries the path id");
        // real PathOverlap 2.3.7: `--overlap` and `--assemble` abort with "error: no edge 1+ -> 0+" (path 8 is not a walk); `--trim` trims both paths away and writes nothing
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssPathOverlap(adj, "7\t0+ 1+\n8\t1+ 0+\n"));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssPathOverlap(adj, "7\t0+ 1+\n8\t1+ 0+\n", new SequenceAssembler.AbyssPathOverlapOptions(SequenceAssembler.AbyssPathOverlapMode.Assemble)));
        var trimmed = SequenceAssembler.AbyssPathOverlap(adj, "7\t0+ 1+\n8\t1+ 0+\n", new SequenceAssembler.AbyssPathOverlapOptions(SequenceAssembler.AbyssPathOverlapMode.Trim));
        Assert.That(trimmed.Paths, Is.Empty);
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AbyssPathOverlap("not an adj file", "7\t0+ 1+\n"));
    }
}
