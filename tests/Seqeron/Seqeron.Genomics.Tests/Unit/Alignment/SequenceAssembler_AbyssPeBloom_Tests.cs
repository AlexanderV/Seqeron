// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 R28a: abyss-bloom-dbg, abyss-rresolver-short and abyss-pe with B=, cs=1, aligner=kaligner / bwamem against the
// real ABySS 2.3.7 binaries (oracle tools/review/oracles/B10/abyss_r28a_real_oracle.py).

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class SequenceAssembler_AbyssPeBloom_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows("abyss_r28a_real_oracle.jsonl"));

    private static List<JsonElement> Kind(string kind) => Rows.Value.Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static List<string> Strings(JsonElement array) => array.EnumerateArray().Select(e => e.GetString()!).ToList();

    [Test]
    public void AssembleAbyssBloomDbg_MatchesRealAbyssBloomDbg()
    {
        var rows = Kind("bloom");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(14));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                int q = r.GetProperty("q").GetInt32();
                var reads = r.GetProperty("reads").EnumerateArray()
                    .Where(x => !x[3].GetBoolean())
                    .Select(x => (x[0].GetString()!, TrimAbyssRead(x[1].GetString()!, x[2].GetString(), q)))
                    .ToList();
                var options = new AbyssBloomDbgOptions(ParseAbyssByteSize(r.GetProperty("bloom").GetString()!))
                {
                    Hashes = r.GetProperty("h").GetInt32(),
                    MinCoverage = r.GetProperty("kc").GetInt32(),
                    Trim = r.GetProperty("t").ValueKind == JsonValueKind.Null ? null : r.GetProperty("t").GetInt32(),
                    SingleKmer = r.GetProperty("K").GetInt32(),
                };
                Assert.That(AssembleAbyssBloomDbg(reads, r.GetProperty("k").GetInt32(), options), Is.EqualTo(r.GetProperty("out").GetString()), r.GetProperty("bloom").GetString());
            }
        });
    }

    [Test]
    public void AbyssRResolver_MatchesRealRResolver_ContigsGraphAndHistograms()
    {
        var rows = Kind("rr");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(14));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var reads = r.GetProperty("reads").EnumerateArray().Select(f => (IReadOnlyList<string>)Strings(f)).ToList();
                var options = new AbyssRResolverOptions(r.GetProperty("k").GetInt32(), ParseAbyssByteSize(r.GetProperty("bloom").GetString()!)) { BloomFactor = 0.8, HistogramPrefix = "x" };
                var result = AbyssRResolver(r.GetProperty("contigs").GetString()!, r.GetProperty("graph").GetString()!, reads, options);
                var got = result.Histograms.ToDictionary(h => h.Key, h => h.Value, StringComparer.Ordinal);
                got["c.fa"] = result.Fasta;
                got["g.dot"] = result.Graph;
                var want = r.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!, StringComparer.Ordinal);
                Assert.That(got.Keys, Is.EquivalentTo(want.Keys));
                foreach (var (name, content) in want) Assert.That(got.GetValueOrDefault(name), Is.EqualTo(content), name);
            }
        });
    }

    private static AbyssPeResult Run(JsonElement row)
    {
        var p = row.GetProperty("params");
        int Number(string name, int fallback) => p.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
        string Word(string name, string fallback) => p.TryGetProperty(name, out var v) ? v.ToString() : fallback;
        var options = new AbyssPeOptions(Number("k", 0))
        {
            Name = "x", S = Number("s", 1000), N = Number("n", 10), L = Number("l", 40), ScaffoldS = Word("S", "100-5000"), ScaffoldN = Word("N", "15-20"),
            Graph = Word("graph", "dot") switch { "adj" => AbyssGraphFormat.Adj, "gfa1" => AbyssGraphFormat.Gfa1, "gfa2" => AbyssGraphFormat.Gfa2, _ => AbyssGraphFormat.Dot },
            TrimQuality = Number("q", 3),
            StrandSpecific = Number("ss", 0) == 1,
            BloomSize = p.TryGetProperty("B", out var b) ? ParseAbyssByteSize(b.GetString()!) : null,
            BloomHashes = p.TryGetProperty("H", out var h) ? h.GetInt32() : null,
            SingleKmer = Number("K", 0),
            Assembly = new AbyssAssemblyOptions(TrimLength: p.TryGetProperty("t", out var t) ? t.GetInt32() : null, MinKmerMultiplicity: Number("kc", 0)),
            Aligner = Enum.Parse<AbyssPeAligner>(Word("aligner", "map"), true),
            Cs = p.TryGetProperty("cs", out _),
            ContigsOnly = p.TryGetProperty("cs", out _), // the frozen cs runs have the goals contigs contigs-graph
        };
        var r1 = Strings(row.GetProperty("r1"));
        var pairs = r1.Zip(Strings(row.GetProperty("r2"))).Select(z => (new AbyssPeRead(z.First), new AbyssPeRead(z.Second))).ToList();
        var library = new AbyssPeLibrary("pe1", pairs) { PairNames = Enumerable.Range(0, pairs.Count).Select(i => "q" + i).ToList() };
        var single = Strings(row.GetProperty("se")).Select(s => new AbyssPeRead(s)).ToList();
        return AbyssPeWithLibraries([library], options, single.Count > 0 ? single : null);
    }

    [TestCase("bloom", 7)]
    [TestCase("cs", 6)]
    [TestCase("kaligner", 5)]
    [TestCase("bwamem", 4)]
    public void AbyssPe_MatchesRealAbyssPe_EveryOutputFile(string mode, int minimum)
    {
        var rows = Kind("pe").Where(r => r.GetProperty("mode").GetString() == mode).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(minimum));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                string what = $"{mode} case {r.GetProperty("case")}";
                if (r.GetProperty("error").GetBoolean())
                {
                    Assert.That(() => Run(r), NUnit.Framework.Throws.InstanceOf<InvalidOperationException>().Or.InstanceOf<ArgumentException>(), what);
                    continue;
                }

                var files = Run(r).Files;
                var want = r.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!, StringComparer.Ordinal);
                Assert.That(files.Keys, Is.SupersetOf(want.Keys), what);
                foreach (var (name, content) in want) Assert.That(files.GetValueOrDefault(name), Is.EqualTo(content), what + " " + name);
            }
        });
    }

    [Test]
    public void AbyssPe_NewOptions_RejectWhatTheRealPipelineRejects()
    {
        var pairs = new[] { (new string('A', 60), new string('C', 60)) };
        Assert.Multiple(() =>
        {
            // abyss-bloom-dbg has no -e, -E or -c; -H, -s and -K belong to it
            Assert.Throws<ArgumentException>(() => AbyssPe(pairs, new AbyssPeOptions(25) { BloomSize = 1 << 20, Assembly = new AbyssAssemblyOptions(Erode: 2) }));
            Assert.Throws<ArgumentException>(() => AbyssPe(pairs, new AbyssPeOptions(25) { BloomHashes = 3 }));
            Assert.Throws<ArgumentException>(() => AbyssPe(pairs, new AbyssPeOptions(25) { BloomSize = 1 << 20, Np1 = true }));
            Assert.Throws<ArgumentException>(() => ParseAbyssByteSize("10X"));
            Assert.That(ParseAbyssByteSize("10k"), Is.EqualTo(10240));
            Assert.Throws<ArgumentException>(() => AssembleAbyssBloomDbg([("a", "ACGTACGTAC")], 8, new AbyssBloomDbgOptions(1000) { SpacedSeed = "11001011" }));
        });
    }
}
