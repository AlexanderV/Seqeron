// ASSEMBLY-SCAFFOLD-001 R32c: bwa bwasw (BWA 0.7.17) and abyss-pe aligner=bwasw against the real binaries
// (tools/review/oracles/B10/bwa_sw_real_oracle.py, abyss_bwasw_real_oracle.py).

using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class BwaSw_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows("bwa_sw_real_oracle.jsonl"));

    private static BwaSwOptions Options(JsonElement row)
    {
        var args = new Queue<string>(row.GetProperty("args").EnumerateArray().Select(x => x.GetString()!));
        var o = new BwaSwOptions();
        int Int() => int.Parse(args.Dequeue(), CultureInfo.InvariantCulture);
        float Number() => float.Parse(args.Dequeue(), CultureInfo.InvariantCulture);
        while (args.TryDequeue(out string? name))
        {
            o = name switch
            {
                "-a" => o with { MatchScore = Int() },
                "-b" => o with { MismatchPenalty = Int() },
                "-q" => o with { GapOpen = Int() },
                "-r" => o with { GapExtension = Int() },
                "-T" => o with { MinScore = Int() },
                "-w" => o with { BandWidth = Int() },
                "-z" => o with { ZBest = Int() },
                "-s" => o with { MaxSeedInterval = Int() },
                "-N" => o with { SeedsToSkipReverse = Int() },
                "-c" => o with { Coefficient = Number() },
                "-m" => o with { MaskLevel = Number() },
                "-G" => o with { MaxChainGap = Int() },
                "-I" => o with { MaxInsert = Int() },
                "-M" => o with { MarkSecondary = true },
                "-H" => o with { HardClip = true },
                "-C" => o with { CopyComment = true },
                "-S" => o with { SkipMateRescue = true },
                _ => throw new ArgumentException(name),
            };
        }

        return o;
    }

    private static BwaMemRead Read(JsonElement r) => new(r[0].GetString()!, r[1].GetString()!, r[2].GetString(), r[3].GetString());

    private static List<string> Align(BwaMemIndex index, JsonElement row)
    {
        var reads = row.GetProperty("reads").EnumerateArray().Select(Read).ToList();
        var records = row.GetProperty("reads2").ValueKind == JsonValueKind.Null
            ? index.AlignBwaSw(reads, Options(row))
            : index.AlignBwaSwPaired(reads.Zip(row.GetProperty("reads2").EnumerateArray().Select(Read)).ToList(), Options(row));
        return [.. index.BwaSwHeader(), .. records.SelectMany(r => r).Select(r => r.ToSamLine())];
    }

    private static List<string> Contigs(JsonElement row) => row.GetProperty("contigs").EnumerateArray().Select(c => c.GetString()!).ToList();

    private static List<string> Want(JsonElement row) => row.GetProperty("out").EnumerateArray().Select(x => x.GetString()!).ToList();

    [TestCase("random")]
    [TestCase("tandem")]
    [TestCase("duplicated")]
    [TestCase("contigs")]
    public void AlignBwaSw_EveryLineEqualsRealBwaBwasw(string kind)
    {
        var rows = Rows.Value.Select((r, i) => (Row: r, Id: i)).Where(x => x.Row.GetProperty("kind").GetString() == kind).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(10));
        var failures = new List<string>();
        foreach (var (row, id) in rows)
        {
            var contigs = Contigs(row);
            var got = Align(new BwaMemIndex(contigs.Select((_, i) => "c" + i).ToList(), contigs), row);
            var want = Want(row);
            if (!got.SequenceEqual(want))
                failures.Add($"{id}: {got.Zip(want).FirstOrDefault(z => z.First != z.Second)} ({got.Count}/{want.Count} lines)");
        }

        Assert.That(failures, Is.Empty);
    }

    [Test]
    public void AlignBwaSw_OnAnIndexWrittenByBwaIndex_EqualsRealBwaBwasw()
    {
        var rows = Rows.Value.Where(r => r.TryGetProperty("index", out _)).ToList();
        Assert.That(rows, Is.Not.Empty);
        string directory = Directory.CreateTempSubdirectory("bwasw").FullName;
        try
        {
            foreach (var row in rows)
            {
                string prefix = Path.Combine(directory, "ref.fa");
                foreach (var file in row.GetProperty("index").EnumerateObject())
                    File.WriteAllBytes(prefix + "." + file.Name, file.Value.GetBytesFromBase64());
                Assert.That(Align(BwaMemIndex.Load(prefix), row), Is.EqualTo(Want(row)));
            }
        }
        finally
        {
            Directory.Delete(directory, recursive: true);
        }
    }

    [Test]
    public void Corpus_CoversPairsRescueAmbiguityAndClipping()
    {
        var records = Rows.Value.SelectMany(r => Want(r).Where(l => l[0] != '@')).Select(l => l.Split('\t')).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(records.Count(f => f.Skip(11).Any(t => t is "XT:i:1" or "XT:i:3")), Is.Positive, "mates placed by Smith-Waterman");
            Assert.That(records.Count(f => (int.Parse(f[1], CultureInfo.InvariantCulture) & 2) != 0), Is.Positive, "proper pairs");
            Assert.That(records.Count(f => f.Skip(11).Any(t => t.StartsWith("XN:i:", StringComparison.Ordinal))), Is.Positive, "ambiguous reference bases");
            Assert.That(records.Count(f => f[5].Contains('H')), Is.Positive);
            Assert.That(records.Count(f => f[5].Contains('S')), Is.Positive);
            Assert.That(records.Count(f => f[2] == "*"), Is.Positive);
        });
    }

    [Test]
    public void AlignBwaSw_Arguments_AreValidatedAndUnalignableReadsAreReportedUnmapped()
    {
        var index = new BwaMemIndex(["c0"], ["ACGTACGGTTACGATCGATTACGACCGGTAGGATCCAGT"]);
        Assert.That(() => index.AlignBwaSw([new BwaMemRead("r", "ACGT", "II")]), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => index.AlignBwaSw([], new BwaSwOptions { ZBest = 0 }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => index.AlignBwaSw([], new BwaSwOptions { GapExtension = 0 }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(index.AlignBwaSw([]), Is.Empty);
        var records = index.AlignBwaSw([new BwaMemRead("a/1", "ACGT", "IIII"), new BwaMemRead("b", "")]);
        Assert.That(records.Select(r => r.Single().ToSamLine()), Is.EqualTo(new[] { "a\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", "b\t4\t*\t0\t0\t*\t*\t0\t0\t\t*" }));
    }

    [Test]
    public void AbyssPe_BwaSw_WhereBothMatesSurviveTheWrapper_EveryOutputFileEqualsRealAbyssPe()
    {
        var rows = OracleData.ReadRows("abyss_bwasw_real_oracle.jsonl");
        Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 0), Is.GreaterThanOrEqualTo(6));
        var failures = new List<string>();
        foreach (var r in rows)
        {
            int id = r.GetProperty("case").GetInt32();
            bool aborted = r.GetProperty("exit").GetInt32() != 0;
            var p = r.GetProperty("params");
            int? Number(string name) => p.TryGetProperty(name, out var v) ? v.GetInt32() : null;
            var options = new AbyssPeOptions(Number("k")!.Value)
            {
                Name = "x",
                Library = "pe1",
                S = Number("s") ?? 1000,
                N = Number("n") ?? 10,
                L = Number("l") ?? 40,
                TrimQuality = Number("q") ?? 3,
                Graph = p.TryGetProperty("graph", out var g) ? g.GetString() switch { "adj" => AbyssGraphFormat.Adj, "gfa1" => AbyssGraphFormat.Gfa1, "gfa2" => AbyssGraphFormat.Gfa2, _ => AbyssGraphFormat.Dot } : AbyssGraphFormat.Dot,
                Aligner = AbyssPeAligner.BwaSw,
            };
            if (p.TryGetProperty("S", out var seed)) options = options with { ScaffoldS = seed.ToString() };
            if (p.TryGetProperty("N", out var pairs)) options = options with { ScaffoldN = pairs.ToString() };
            List<AbyssPeRead> Reads(string file) => r.GetProperty(file).EnumerateArray().Select(x =>
            {
                var header = x[0].GetString()!.Split(' ', 2);
                return new AbyssPeRead(x[1].GetString()!, x[2].GetString(), header[1][2] == 'Y') { Comment = header[1] };
            }).ToList();
            var library = new AbyssPeLibrary("pe1", Reads("p1").Zip(Reads("p2")).ToList())
            {
                PairNames = r.GetProperty("p1").EnumerateArray().Select(x => x[0].GetString()!.Split(' ')[0][..^2]).ToList(),
            };
            var single = r.GetProperty("se").EnumerateArray().Select(s => new AbyssPeRead(s.GetString()!)).ToList();
            try
            {
                var result = AbyssPeWithLibraries([library], options, single);
                if (aborted)
                {
                    failures.Add($"{id}: abyss-pe failed, no exception");
                    continue;
                }

                foreach (var file in r.GetProperty("files").EnumerateObject())
                    if (!result.Files.TryGetValue(file.Name, out var got) || got != file.Value.GetString())
                        failures.Add($"{id}: {file.Name}");
            }
            catch (InvalidOperationException e)
            {
                if (!aborted) failures.Add($"{id}: {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty);
    }
}
