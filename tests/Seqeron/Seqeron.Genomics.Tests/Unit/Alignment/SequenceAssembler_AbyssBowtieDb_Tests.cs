// ASSEMBLY-SCAFFOLD-001 R31a: abyss-pe aligner=bowtie (Bowtie 1.3.1, -n mode) and db= (the counters of the SQLite file), against the real binaries
// (tools/review/oracles/B10/abyss_bowtie_db_real_oracle.py).

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class SequenceAssembler_AbyssBowtieDb_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows("abyss_bowtie_db_real_oracle.jsonl"));

    private static int? Number(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt32() : null;

    private static string? Text(JsonElement r, string name) => r.TryGetProperty(name, out var v) ? v.ToString() : null;

    [Test]
    public void AbyssBowtie_MatchesRealBowtie()
    {
        var rows = Rows.Value.Where(r => r.GetProperty("kind").GetString() == "sam").ToList();
        Assert.That(rows.Count(r => r.GetProperty("options").EnumerateObject().Any()), Is.GreaterThanOrEqualTo(10));
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(20));
        var failures = new List<string>();
        foreach (var r in rows)
        {
            var contigs = string.Concat(r.GetProperty("contigs").EnumerateArray().Select((c, i) => $">{i}\n{c.GetString()}\n"));
            var reads = r.GetProperty("reads").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!, x[2].GetString()!)).ToList();
            var p = r.GetProperty("options");
            var options = new BowtieSeedOptions(Number(p, "n") ?? 2, Number(p, "l") ?? 28, Number(p, "e") ?? 70, Number(p, "nomaqround") != 1,
                Number(p, "maxbts") ?? 125, (uint)(Number(p, "seed") ?? 0));
            var got = AbyssBowtie(reads, contigs, options).Where(l => l[0] != '@').ToList();
            var want = r.GetProperty("sam").EnumerateArray().Select(x => x.GetString()!).ToList();
            string where = $"{r.GetProperty("seed")}/{r.GetProperty("case")}";
            if (got.Count != want.Count) failures.Add($"{where}: {got.Count} of {want.Count} records");
            else failures.AddRange(got.Zip(want).Where(z => z.First != z.Second).Take(3).Select(z => $"{where}: {z.First} != {z.Second}"));
        }

        Assert.That(failures, Is.Empty);
    }

    private static List<AbyssPeRead> Reads(JsonElement library, string side)
    {
        var sequences = library.GetProperty("r" + side).EnumerateArray().Select(x => x.GetString()!).ToList();
        var qualities = library.TryGetProperty("q" + side, out var q) ? q.EnumerateArray().Select(x => x.GetString()!).ToList() : null;
        var unchaste = library.TryGetProperty("unchaste", out var u) ? u.EnumerateArray().Select(x => x.GetInt32()).ToHashSet() : [];
        int mate = side == "1" ? 0 : 1;
        return sequences.Select((s, i) =>
        {
            bool failed = unchaste.Contains(2 * i + mate);
            return new AbyssPeRead(s, qualities?[i], failed) { Comment = failed ? "1:Y:0:A" : null };
        }).ToList();
    }

    private static AbyssPeOptions Options(JsonElement p)
    {
        var o = new AbyssPeOptions(Number(p, "k")!.Value)
        {
            Name = "x",
            Graph = Text(p, "graph") switch { "adj" => AbyssGraphFormat.Adj, "gfa1" => AbyssGraphFormat.Gfa1, "gfa2" => AbyssGraphFormat.Gfa2, _ => AbyssGraphFormat.Dot },
            A = Number(p, "a"),
            B = Number(p, "b"),
            M = Number(p, "m"),
            GenomeSize = Number(p, "G") ?? 0,
            StrandSpecific = Number(p, "ss") == 1,
            Np1 = Number(p, "np") == 1,
            SingleKmer = Number(p, "K") ?? 0,
            Cs = Number(p, "cs") == 1,
            ContigsOnly = Number(p, "cs") == 1,
            MatePairL = Number(p, "L"),
            Assembly = new AbyssAssemblyOptions(Number(p, "e"), Number(p, "E"), Number(p, "t"), Number(p, "c"), Number(p, "kc") ?? 0),
            Aligner = Text(p, "aligner") switch
            {
                null => AbyssPeAligner.Map,
                "map-ssq" => AbyssPeAligner.MapSsq,
                "kaligner" => AbyssPeAligner.KAligner,
                "bowtie" => AbyssPeAligner.Bowtie,
                var other => throw new ArgumentException(other),
            },
        };
        if (Text(p, "B") is { } bytes && p.GetProperty("B").ValueKind == JsonValueKind.String) o = o with { BloomSize = ParseAbyssByteSize(bytes) };
        if (Number(p, "s") is { } s) o = o with { S = s };
        if (Number(p, "n") is { } n) o = o with { N = n };
        if (Number(p, "l") is { } l) o = o with { L = l };
        if (Number(p, "d") is { } d) o = o with { D = d };
        if (Number(p, "q") is { } trim) o = o with { TrimQuality = trim };
        if (Number(p, "Q") is { } mask) o = o with { MaskQuality = mask };
        if (p.TryGetProperty("p", out var identity)) o = o with { P = identity.GetDouble() };
        if (Text(p, "S") is { } seed) o = o with { ScaffoldS = seed };
        if (Text(p, "N") is { } pairs) o = o with { ScaffoldN = pairs };
        return o;
    }

    private static AbyssPeResult Run(JsonElement r, AbyssPeOptions options)
    {
        var p = r.GetProperty("params");
        var libraries = r.GetProperty("libs").EnumerateArray().Select(l =>
        {
            string name = l.GetProperty("name").GetString()!;
            var first = Reads(l, "1");
            return new AbyssPeLibrary(name, first.Zip(Reads(l, "2")).ToList())
            {
                PairedEnd = l.GetProperty("pe").GetBoolean(),
                MatePair = l.GetProperty("mp").GetBoolean(),
                PairNames = Enumerable.Range(0, first.Count).Select(i => name + "q" + i).ToList(),
                L = Number(p, name + "_l"),
                S = Number(p, name + "_s"),
                N = Number(p, name + "_n"),
            };
        }).ToList();
        var qualities = r.GetProperty("se_q");
        var single = r.GetProperty("se").EnumerateArray()
            .Select((s, i) => new AbyssPeRead(s.GetString()!, qualities.ValueKind == JsonValueKind.Array ? qualities[i].GetString() : null)).ToList();
        var longs = r.TryGetProperty("long", out var lr)
            ? lr.EnumerateArray().Select(l => new AbyssPeLongLibrary(l.GetProperty("name").GetString()!,
                l.GetProperty("seqs").EnumerateArray().Select((q, i) => (l.GetProperty("name").GetString() + "_" + i, q.GetString()!)).ToList())).ToList()
            : null;
        return AbyssPeWithLibraries(libraries, options, single, longs);
    }

    private static string Row(IEnumerable<(string Key, int Value)> row) => string.Join(' ', row.Select(c => $"{c.Key}={c.Value}").Order(StringComparer.Ordinal));

    private static IEnumerable<string> Differences(JsonElement r, AbyssPeResult result)
    {
        foreach (var file in r.TryGetProperty("files", out var files) ? files.EnumerateObject() : default)
            if (!result.Files.TryGetValue(file.Name, out var got) || got != file.Value.GetString())
                yield return file.Name;
        if (!r.TryGetProperty("db", out var db)) yield break;
        foreach (var table in db.EnumerateObject().Select(t => t.Name).Union(result.Database.Select(row => row.Table)).ToList())
        {
            var want = db.TryGetProperty(table, out var w) ? w.EnumerateArray().Select(row => Row(row.EnumerateObject().Select(c => (c.Name, c.Value.GetInt32())))).ToList() : [];
            var got = result.Database.Where(row => row.Table == table).Select(row => Row(row.Counters.Select(c => (c.Key, c.Value)))).ToList();
            if (!got.SequenceEqual(want))
                yield return $"{table}: got [{string.Join(" | ", got.Except(want))}] ({got.Count}) want [{string.Join(" | ", want.Except(got))}] ({want.Count})";
        }
    }

    [TestCase("default", true)]
    [TestCase("ss", true)]
    [TestCase("ss-kc", true)]
    [TestCase("np", true)]
    [TestCase("K", true)]
    [TestCase("Knp", true)]
    [TestCase("B", true)]
    [TestCase("map-ssq", true)]
    [TestCase("cs", true)]
    [TestCase("libs", true)]
    [TestCase("long", true)]
    [TestCase("kaligner-fail", false)]
    [TestCase("bowtie-fail", false)]
    [TestCase("bowtie", false)]
    [TestCase("libs-bowtie", false)]
    public void AbyssPe_DbTablesAndBowtieFilesEqualRealAbyssPe(string mode, bool db)
    {
        var rows = Rows.Value.Where(r => r.GetProperty("kind").GetString() == "pe" && r.GetProperty("mode").GetString() == mode).ToList();
        Assert.That(rows, Is.Not.Empty);
        if (mode is not ("kaligner-fail" or "bowtie-fail")) Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 0), Is.GreaterThanOrEqualTo(2));
        var failures = new List<string>();
        foreach (var r in rows)
        {
            int id = r.GetProperty("case").GetInt32();
            bool aborted = r.GetProperty("exit").GetInt32() != 0;
            try
            {
                var result = Run(r, Options(r.GetProperty("params")) with { Db = db || mode is "kaligner-fail" or "bowtie-fail" });
                if (aborted) failures.Add($"{id}: abyss-pe failed, no exception");
                else failures.AddRange(Differences(r, result).Select(d => $"{id}: {d}"));
            }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException)
            {
                if (!aborted) failures.Add($"{id}: {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty);
    }

    [Test]
    public void AbyssPe_Db_IsOptInAndAbyssBowtie_ValidatesArguments()
    {
        var reference = new string('A', 40) + "CGTACGGTTACGATCGATTACGGCATGCATTGCAGGCTAAGCTTCGGA";
        Assert.That(AbyssBowtie([("r x", reference.Substring(40, 30), new string('I', 30))], $">c\n{reference}\n")[^1],
            Is.EqualTo($"r\t0\tc\t41\t255\t30M\t*\t0\t0\t{reference.Substring(40, 30)}\t{new string('I', 30)}"), "real bowtie -S");
        Assert.That(() => AbyssBowtie([("r", "ACGT", "II")], ">c\nACGT\n"), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => AbyssBowtie([("r", "ACGT", "IIII")], ">c\nACGT\n", new BowtieSeedOptions(SeedMismatches: 4)), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        var row = Rows.Value.First(r => r.GetProperty("kind").GetString() == "pe" && r.GetProperty("mode").GetString() == "default" && r.GetProperty("exit").GetInt32() == 0);
        var result = Run(row, Options(row.GetProperty("params")));
        Assert.That(result.Database, Is.Empty);
        var withDb = Run(row, Options(row.GetProperty("params")) with { Db = true });
        Assert.That(withDb.Files, Is.EquivalentTo(result.Files), "db= changes no output file");
        Assert.That(withDb.Database[0].Table, Is.EqualTo("ABYSS_assembly"));
        Assert.That(withDb.Database[0]["k"], Is.EqualTo(Number(row.GetProperty("params"), "k")));
        Assert.That(withDb.Database[0]["no such column"], Is.Null);
    }
}
