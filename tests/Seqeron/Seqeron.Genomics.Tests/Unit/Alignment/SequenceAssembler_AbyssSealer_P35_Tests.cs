// ASSEMBLY-SCAFFOLD-001 B10 P35: abyss-sealer, abyss-bloom build (konnector), abyss-fatoagp and the abyss-pe goals scaftigs / seal-scaffolds against the real
// ABySS 2.3.7 binaries (oracles tools/review/oracles/B10/abyss_sealer_real_oracle.py and abyss_goals_real_oracle.py).

using System.Security.Cryptography;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class SequenceAssembler_AbyssSealer_P35_Tests
{
    private static readonly Lazy<List<JsonElement>> Sealer = new(() => OracleData.ReadRows("abyss_sealer_real_oracle.jsonl"));
    private static readonly Lazy<List<JsonElement>> Goals = new(() => OracleData.ReadRows("abyss_goals_real_oracle.jsonl"));

    private static List<JsonElement> Kind(List<JsonElement> rows, string kind) => rows.Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static string Text(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    private static List<AbyssPeRead> Reads(JsonElement row) =>
        row.GetProperty("reads").EnumerateArray().Select(x => new AbyssPeRead(x[0].GetString()!, x[1].GetString(), x[2].GetBoolean())).ToList();

    private static AbyssSealerOptions Options(JsonElement o)
    {
        bool Has(string name) => o.TryGetProperty(name, out _);
        int? Limit(string name, int? fallback)
        {
            if (!o.TryGetProperty(name, out var v)) return fallback;
            if (v.ValueKind != JsonValueKind.String) return v.GetInt32();
            return v.GetString() == "nolimit" ? null : int.Parse(v.GetString()!, System.Globalization.CultureInfo.InvariantCulture);
        }

        long memory = 500L << 20;
        if (o.TryGetProperty("s", out var s)) memory = s.GetString() == "0" ? 0 : ParseAbyssByteSize(s.GetString()!);
        return new AbyssSealerOptions(o.GetProperty("k").EnumerateArray().Select(e => e.GetInt32()).ToList())
        {
            BloomSize = ParseAbyssByteSize(o.GetProperty("b").GetString()!), FlankLength = Limit("L", 100)!.Value, MaxGapLength = Limit("G", 800)!.Value,
            MaxFrag = Limit("F", 0)!.Value, MaxPaths = Limit("P", 2)!.Value, MaxMismatches = Limit("M", null), MaxFlankMismatches = Limit("m", null),
            MaxCost = Limit("C", 100000), MaxBranches = Limit("B", null), SearchMemory = memory, FixErrors = Has("e"), Mask = Has("mask"), Lower = Has("lower"),
            TrimMasked = !Has("no-trim-masked"), Chastity = !Has("no-chastity"), TrimQuality = Limit("q", 0)!.Value, MinFrag = Limit("f", 0)!.Value,
        };
    }

    [Test]
    public void AbyssSealer_MatchesRealAbyssSealer_AllOutputFiles()
    {
        var rows = Kind(Sealer.Value, "sealer");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(110));
        int closed = 0;
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                Assert.That(r.GetProperty("rc").GetInt32(), Is.Zero);
                var reads = Reads(r);
                var options = Options(r.GetProperty("o"));
                if (r.GetProperty("o").TryGetProperty("i", out _))
                {
                    var blooms = options.KmerSizes.Select(k => AbyssBuildKonnectorBloom(reads, k, options.BloomSize!.Value, 2)).ToList();
                    var hashes = r.GetProperty("bloomsha").EnumerateArray().Select(e => e.GetString()!.ToUpperInvariant());
                    Assert.That(blooms.Select(b => Convert.ToHexString(SHA256.HashData(b))), Is.EqualTo(hashes), "abyss-bloom files");
                    options = options with { BloomSize = null, BloomFilters = blooms };
                    reads = [];
                }

                var got = AbyssSealer(Text(r, "scaffolds"), reads, options);
                closed += got.GapsClosed;
                var files = r.GetProperty("files");
                string label = $"case {r.GetProperty("case")} {r.GetProperty("o").GetRawText()}";
                Assert.That(got.Scaffolds, Is.EqualTo(Text(files, "x_scaffold.fa")), label);
                Assert.That(got.Merged, Is.EqualTo(Text(files, "x_merged.fa")), label);
                Assert.That(got.Log, Is.EqualTo(Text(files, "x_log.txt")), label);
                Assert.That(got.Flanks1, Is.EqualTo(Text(files, "x_flanks_1.fa")), label);
                Assert.That(got.Flanks2, Is.EqualTo(Text(files, "x_flanks_2.fa")), label);
                Assert.That(got.Gaps, Is.EqualTo(Text(files, "gaps.fa")), label);
                Assert.That(got.Trace, Is.EqualTo(Text(files, "trace.tsv")), label);
            }
        });
        Assert.That(closed, Is.GreaterThan(100));
    }

    [Test]
    public void AbyssBuildKonnectorBloom_MatchesRealAbyssBloomBuild()
    {
        var rows = Kind(Sealer.Value, "bloom");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(24));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                byte[] file = AbyssBuildKonnectorBloom(Reads(r), r.GetProperty("k").GetInt32(), ParseAbyssByteSize(Text(r, "b")), r.GetProperty("levels").GetInt32(),
                    r.GetProperty("seed").GetUInt64());
                Assert.That(Convert.ToHexString(SHA256.HashData(file)).ToLowerInvariant(), Is.EqualTo(Text(r, "sha")), Text(r, "header"));
            }
        });
    }

    private static AbyssFatoAgpOptions Agp(JsonElement o) => new()
    {
        MinScaffoldLength = o.TryGetProperty("s", out var s) ? s.GetInt32() : 200,
        MinScaftigLength = o.TryGetProperty("S", out var c) ? c.GetInt32() : 50,
    };

    [Test]
    public void AbyssFatoAgp_MatchesRealAbyssFatoAgp()
    {
        var rows = Kind(Goals.Value, "agp");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(150));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var got = AbyssFatoAgp(Text(r, "fasta"), Agp(r.GetProperty("o")));
                Assert.That(got.Agp, Is.EqualTo(Text(r, "agp")), Text(r, "fasta"));
                Assert.That(got.Contigs, Is.EqualTo(Text(r, "contigs")), Text(r, "fasta"));
            }
        });
    }

    [Test]
    public void AbyssFatoAgp_ShortScaftigBecomesGap_KeepsAbyssNamesAndPartNumbers()
    {
        string scaffold = string.Concat(Enumerable.Repeat("ACGT", 60)) + new string('N', 12) + "ACGTACGTAC" + "nnnnn" + string.Concat(Enumerable.Repeat("GGCC", 20));
        var got = AbyssFatoAgp(">0 300 10\n" + scaffold + "\n");
        Assert.Multiple(() =>
        {
            Assert.That(got.Agp, Is.EqualTo("scaffold0\t1\t240\t1\tW\tcontig0_0\t1\t240\t+\n"
                + "scaffold0\t241\t267\t2\tN\t27\tscaffold\tyes\tpaired-ends\n"
                + "scaffold0\t268\t347\t3\tW\tcontig0_1\t1\t80\t+\n"));
            Assert.That(got.Contigs, Does.StartWith(">contig0_0\nACGT").And.Contain("\n>contig0_1\nGGCC"));
        });
    }

    [Test]
    public void AbyssPe_ScaftigsAndSealScaffolds_MatchRealAbyssPe()
    {
        var rows = Kind(Goals.Value, "pe");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(24));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var p = r.GetProperty("params");
                int Number(string name, int fallback) => p.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
                string Word(string name, string fallback) => p.TryGetProperty(name, out var v) ? v.ToString() : fallback;
                var s = r.GetProperty("sealer");
                int Value(string name, int fallback) => s.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
                var ks = r.GetProperty("ks").ValueKind == JsonValueKind.Null
                    ? AbyssSealerOptions.AbyssPeKmerSizes
                    : r.GetProperty("ks").EnumerateArray().Select(e => e.GetInt32()).ToList();
                var options = new AbyssPeOptions(Number("k", 0))
                {
                    Name = "x", Library = "pe1", S = Number("s", 1000), N = Number("n", 10), L = Number("l", 40), ScaffoldS = Word("S", "100-5000"),
                    ScaffoldN = Word("N", "15-20"), Graph = Word("graph", "dot") == "adj" ? AbyssGraphFormat.Adj : AbyssGraphFormat.Dot, TrimQuality = Number("q", 3),
                    Scaftigs = Agp(r.GetProperty("agp")),
                    Sealer = new AbyssSealerOptions(ks)
                    {
                        BloomSize = ParseAbyssByteSize(Text(s, "b")), MaxPaths = Value("P", 2), FlankLength = Value("L", 100), MaxGapLength = Value("G", 800),
                    },
                };
                var pairs = r.GetProperty("r1").EnumerateArray().Zip(r.GetProperty("r2").EnumerateArray(), (a, b) => (a.GetString()!, b.GetString()!)).ToList();
                var result = AbyssPe(pairs, options);
                foreach (var file in r.GetProperty("files").EnumerateObject())
                {
                    string? got = file.Name == "x-scaffolds.fa" ? result.Scaffolds : result.Files.GetValueOrDefault(file.Name);
                    Assert.That(got, Is.EqualTo(file.Value.GetString()), file.Name + " " + p.GetRawText());
                }

                Assert.That(result.SealedScaffolds, Is.EqualTo(result.Files["x-scaffolds-sealed.fa"]));
                Assert.That(result.ScaftigsAgp, Is.EqualTo(result.Files["x-scaftigs.agp"]));
            }
        });
    }

    [Test]
    public void AbyssSealer_RejectsWhatTheBinaryRejects()
    {
        var reads = new List<AbyssPeRead> { new("ACGTACGTACGTACGTACGT") };
        const string scaffold = ">a\nACGTACGTACGTNNNNACGTACGTACGT\n";
        var valid = new AbyssSealerOptions([5]) { BloomSize = 2000 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AbyssSealer(scaffold, reads, valid with { BloomSize = null }));
            Assert.Throws<ArgumentException>(() => AbyssSealer(scaffold, reads, valid with { KmerSizes = [] }));
            // the OpenMP build divides by zero below 8000 bits per level
            Assert.Throws<ArgumentException>(() => AbyssSealer(scaffold, reads, valid with { BloomSize = 1999 }));
            Assert.Throws<ArgumentException>(() => AbyssSealer(scaffold, [], valid));
            Assert.Throws<ArgumentOutOfRangeException>(() => AbyssSealer(scaffold, reads, valid with { MaxPaths = int.MaxValue }));
            Assert.Throws<ArgumentException>(() => AbyssSealer(">a\n\n", reads, valid));
            // no gaps: the binary logs the share as 0/0
            Assert.That(AbyssSealer(">a\nACGTACGT\n", reads, valid).Log, Does.EndWith("Gaps closed = 0\n-nan%\n\n"));
        });
    }
}
