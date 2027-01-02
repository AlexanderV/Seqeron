using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

// ASSEMBLY-SCAFFOLD-001 P40: abyss-pe with single-end reads only, the goals unitigs / contigs / scaffolds and the *_OPTIONS variables.
// Oracle (installed apt abyss 2.3.7): tools/review/oracles/B10/abyss_pe_goals_options_real_oracle.py.

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class SequenceAssembler_AbyssPeGoalsOptions_P40_Tests
{
    private static readonly JsonSerializerOptions Json = new() { PropertyNameCaseInsensitive = true };

    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows("abyss_pe_goals_options_real_oracle.jsonl"));

    private static IEnumerable<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!);

    private static AbyssPeResult Replay(JsonElement row)
    {
        var parameters = row.GetProperty("params");
        int? Number(string name) => parameters.TryGetProperty(name, out var v) ? v.GetInt32() : null;
        var options = new AbyssPeOptions(Number("k")!.Value)
        {
            Name = "x", S = Number("s")!.Value, N = Number("n")!.Value, ScaffoldN = Number("N")?.ToString(System.Globalization.CultureInfo.InvariantCulture) ?? "15-20",
            BloomSize = parameters.TryGetProperty("B", out var b) ? SequenceAssembler.ParseAbyssByteSize(b.GetString()!) : null,
            Goal = row.GetProperty("goal").GetString() switch
            {
                "unitigs" => AbyssPeGoal.Unitigs, "contigs" => AbyssPeGoal.Contigs, "scaffolds" => AbyssPeGoal.Scaffolds, _ => AbyssPeGoal.Default,
            },
            Stages = row.GetProperty("stages").Deserialize<AbyssPeStageOptions>(Json),
            ScaffoldDeS = row.TryGetProperty("scaffoldDeS", out var ds) ? ds.GetInt32() : null,
            ScaffoldDeN = row.TryGetProperty("scaffoldDeN", out var dn) ? dn.GetInt32() : null,
        };
        var libraries = row.GetProperty("libs").EnumerateArray().Select(l =>
        {
            var r1 = Strings(l, "r1").ToList();
            var r2 = Strings(l, "r2").ToList();
            string name = l.GetProperty("name").GetString()!;
            return new AbyssPeLibrary(name, r1.Select((r, i) => (new AbyssPeRead(r), new AbyssPeRead(r2[i]))).ToList())
            {
                PairedEnd = l.GetProperty("pe").GetBoolean(), MatePair = l.GetProperty("mp").GetBoolean(), PairNames = r1.Select((_, i) => name + "q" + i).ToList(),
                DistanceEst = l.TryGetProperty("de", out var de) ? de.Deserialize<AbyssPeDistanceEstStageOptions>(Json) : null,
            };
        }).ToList();
        var unchaste = row.GetProperty("unchaste").EnumerateArray().Select(x => x.GetInt32()).ToHashSet();
        var single = Strings(row, "se").Select((s, i) => new AbyssPeRead(s, Unchaste: unchaste.Contains(i))).ToList();
        var longs = row.GetProperty("long").ValueKind == JsonValueKind.Array
            ? new List<AbyssPeLongLibrary> { new("lng", Strings(row, "long").Select((s, i) => ("lng_" + i, s)).ToList()) }
            : null;
        return SequenceAssembler.AbyssPeWithLibraries(libraries, options, single.Count > 0 ? single : null, longs);
    }

    [Test]
    public void EveryRunOfRealAbyssPe_IsReproducedFileByFile()
    {
        Assert.That(Rows.Value.Select(r => r.GetProperty("mode").GetString()).Distinct(), Is.EquivalentTo(new[] { "se", "se+mp", "pe", "pe+mp" }));
        Assert.Multiple(() =>
        {
            foreach (var row in Rows.Value)
            {
                string label = $"seed {row.GetProperty("seed")} {row.GetProperty("mode")} goal={row.GetProperty("goal")} {row.GetProperty("options")}";
                if (row.GetProperty("exit").GetInt32() != 0)
                {
                    Assert.That(() => Replay(row), NUnit.Framework.Throws.Exception, label);
                    continue;
                }

                var expected = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
                var actual = Replay(row).Files;
                // name-stats is a link to name-stats.tab
                Assert.That(actual.Keys, Is.EquivalentTo(expected.Keys.Where(k => !k.EndsWith("-stats", StringComparison.Ordinal))), label);
                foreach (var file in actual.Where(f => expected.ContainsKey(f.Key)))
                    Assert.That(file.Value, Is.EqualTo(expected[file.Key]), label + " " + file.Key);
            }
        });
    }

    private static List<(string Read1, string Read2)> NoPairs => [];

    [Test]
    public void SingleEndReadsOnly_DefaultGoalsAreUnitigsAndStats()
    {
        var single = Strings(Rows.Value.First(r => r.GetProperty("mode").GetString() == "se" && r.GetProperty("goal").GetString() == ""), "se").ToList();

        var result = SequenceAssembler.AbyssPe(NoPairs, new AbyssPeOptions(25) { BloomSize = 1 << 20, S = 100 }, single);

        Assert.Multiple(() =>
        {
            Assert.That(result.Unitigs, Is.Not.Empty);
            Assert.That(result.Contigs, Is.Empty);
            Assert.That(result.Scaffolds, Is.Empty);
            Assert.That(result.Stats.Split('\n', StringSplitOptions.RemoveEmptyEntries), Has.Length.EqualTo(2));
            Assert.That(result.Stats, Does.Contain("abyss-unitigs.fa"));
            Assert.That(result.Files.Keys, Has.Member("abyss-3.dot").And.No.Member("abyss-3.dist").And.Member("abyss-stats.tab"));
        });
    }

    [Test]
    public void GoalAndInputContradictions_Throw()
    {
        var single = new[] { new string('A', 30) + "CGTACGGTACCGATTACG" };
        Assert.Multiple(() =>
        {
            Assert.That(() => SequenceAssembler.AbyssPe(NoPairs, new AbyssPeOptions(25)), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => SequenceAssembler.AbyssPe(NoPairs, new AbyssPeOptions(25) { ContigsOnly = true, Goal = AbyssPeGoal.Unitigs }, single), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => SequenceAssembler.AbyssPe(NoPairs, new AbyssPeOptions(25) { Goal = AbyssPeGoal.Unitigs, Scaftigs = new AbyssFatoAgpOptions() }, single),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => SequenceAssembler.AbyssPe(NoPairs, new AbyssPeOptions(25) { Goal = (AbyssPeGoal)9 }, single), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => SequenceAssembler.AbyssPe(NoPairs, new AbyssPeOptions(25) { ScaffoldDeN = 0 }, single), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => SequenceAssembler.AbyssPe(NoPairs,
                new AbyssPeOptions(25) { Stages = new AbyssPeStageOptions { Scaffold = new AbyssPeScaffoldStageOptions { N = "x" } } }, single), NUnit.Framework.Throws.ArgumentException);
        });
    }
}
