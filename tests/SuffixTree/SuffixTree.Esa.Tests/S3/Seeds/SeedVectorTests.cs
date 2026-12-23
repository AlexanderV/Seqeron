using System.Text.Json;
using SuffixTree.Esa.Tests.S3.Ms;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>S3.5, row R16: the golden vector <c>smem.jsonl</c> of S3.1 (the expected output of the definition of SMEM), reproduced by the product.</summary>
[TestFixture]
public class SeedVectorTests
{
    [Test]
    public void SmemVector_IsReproduced()
    {
        string path = Path.Combine(MummerCorpus.RepositoryRoot, "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s31", "vectors", "smem.jsonl");
        var memory = new Tally();
        var container = new Tally();
        foreach (string line in File.ReadAllLines(path))
        {
            using JsonDocument row = JsonDocument.Parse(line);
            string id = row.RootElement.GetProperty("id").GetString()!;
            if (id == "format") continue;
            string text = row.RootElement.GetProperty("text").GetString()!;
            string query = row.RootElement.GetProperty("query").GetString()!;
            var options = new SeedOptions(row.RootElement.GetProperty("min").GetInt32());
            List<OracleSeed> expected = [.. row.RootElement.GetProperty("smem").EnumerateArray().Select(e => new OracleSeed(e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32(), [.. e[3].EnumerateArray().Select(p => p.GetInt32())], false))];
            using (EsaSuffixTree tree = MsRun.Memory(text))
            {
                string? diff = SeedRun.Diff(expected, SeedRun.Find(tree, query, options), tree, options);
                memory.Count(1, 1, expected.Count);
                if (diff is not null) memory.Differ($"{id}: {diff}");
            }

            using EsaSuffixTree? mapped = MsRun.Container(text);
            if (mapped is null) continue;
            string? difference = SeedRun.Diff(expected, SeedRun.Find(mapped, query, options), mapped, options);
            container.Count(1, 1, expected.Count);
            if (difference is not null) container.Differ($"{id}: {difference}");
        }

        SeedRun.Report("vector-smem", "default", "memory", memory);
        SeedRun.Report("vector-smem", "default", "container", container);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.EqualTo(112), "every case of the file");
    }
}
