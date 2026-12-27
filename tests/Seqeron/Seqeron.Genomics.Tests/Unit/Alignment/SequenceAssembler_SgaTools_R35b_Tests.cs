// B10 R35b: sga rmdup, fm-merge, correct, scaffold and scaffold2fasta against the REAL sga 0.10.15 (apt 0.10.15-7build1).
// Oracles: tools/review/oracles/B10/sga_tools_real_oracle.py (frozen rows sga_r35b_tools_real_oracle.jsonl: rmdup, fm-merge, correct kmer / hybrid / overlap, output, discard file and metrics)
// and tools/review/oracles/B10/sga_scaffold_real_oracle.py (sga_r35b_scaffold_real_oracle.jsonl: scaffold and scaffold2fasta).

using System.Globalization;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaTools_R35b_Tests
{
    private static List<JsonElement> Tools(string cmd) =>
        OracleData.ReadRows("sga_r35b_tools_real_oracle.jsonl").Where(r => r.GetProperty("cmd").GetString() == cmd).ToList();

    private static List<SgaRead> Reads(JsonElement row)
    {
        var quals = row.TryGetProperty("quals", out var q) ? q.EnumerateArray().Select(x => x.GetString()).ToList() : null;
        return row.GetProperty("reads").EnumerateArray().Select((x, i) => new SgaRead("r" + i.ToString(CultureInfo.InvariantCulture), x.GetString()!) { Quality = quals?[i] }).ToList();
    }

    private static double Number(JsonElement opts, string name, double fallback) => opts.TryGetProperty(name, out var v) ? v.ValueKind == JsonValueKind.String ? double.Parse(v.GetString()!, CultureInfo.InvariantCulture) : v.GetDouble() : fallback;

    [Test]
    public void Rmdup_EqualsRealSga()
    {
        var rows = Tools("rmdup");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(30));
        foreach (var row in rows)
        {
            var got = SequenceAssembler.SgaRmdup(Reads(row), Number(row.GetProperty("opts"), "e", 0));
            Assert.That(got.Fasta, Is.EqualTo(row.GetProperty("out").GetString()));
            Assert.That(got.DuplicateFasta, Is.EqualTo(row.GetProperty("dups").GetString()));
            Assert.That(got.Reads.Count + got.Duplicates.Count, Is.EqualTo(row.GetProperty("reads").GetArrayLength()));
            Assert.That(got.SubstringRemoved + got.IdenticalRemoved, Is.EqualTo(got.Duplicates.Count));
        }
    }

    [Test]
    public void FmMerge_EqualsRealSga()
    {
        var rows = Tools("fmmerge");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(30));
        foreach (var row in rows)
            Assert.That(SequenceAssembler.SgaFmMerge(Reads(row), (int)Number(row.GetProperty("opts"), "m", 45)).Fasta, Is.EqualTo(row.GetProperty("out").GetString()));
    }

    [Test]
    public void Correct_EqualsRealSga()
    {
        var rows = Tools("correct");
        Assert.That(rows.Select(r => r.GetProperty("opts").GetProperty("a").GetString()).Distinct().Count(), Is.EqualTo(3));
        foreach (var row in rows)
        {
            var o = row.GetProperty("opts");
            var options = new SgaCorrectOptions
            {
                Algorithm = Enum.Parse<SgaCorrectionAlgorithm>(o.GetProperty("a").GetString()!, true),
                KmerLength = (int)Number(o, "k", 31), KmerThreshold = (int)Number(o, "x", 3), KmerRounds = (int)Number(o, "i", 10), CountOffset = (int)Number(o, "O", 1),
                ErrorRate = Number(o, "e", 0.04), MinOverlap = (int)Number(o, "m", 45), MinCountMaxBase = (int)Number(o, "M", 4), BaseThreshold = (int)Number(o, "X", 2),
                ConflictCutoff = (int)Number(o, "c", 5), OverlapRounds = (int)Number(o, "r", 1), Discard = Number(o, "discard", 0) == 1, Metrics = true,
            };
            var got = SequenceAssembler.SgaCorrect(Reads(row), options);
            Assert.That(got.Output, Is.EqualTo(row.GetProperty("out").GetString()));
            Assert.That(got.DiscardOutput, Is.EqualTo(row.GetProperty("dups").GetString()));
            Assert.That(got.Metrics, Is.EqualTo(row.GetProperty("metrics").GetString()));
            Assert.That(got.KmerPassed + got.OverlapPassed + got.Failed, Is.EqualTo(got.Reads.Count));
        }
    }

    private static List<SgaRead> Fasta(string text)
    {
        var lines = text.Split('\n', StringSplitOptions.RemoveEmptyEntries);
        return Enumerable.Range(0, lines.Length / 2).Select(i => new SgaRead(lines[2 * i][1..], lines[2 * i + 1])).ToList();
    }

    [Test]
    public void Scaffold_AndScaffold2Fasta_EqualRealSga()
    {
        var rows = OracleData.ReadRows("sga_r35b_scaffold_real_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(30));
        foreach (var row in rows)
        {
            var o = row.GetProperty("opts");
            var contigs = Fasta(row.GetProperty("contigs").GetString()!);
            string? Text(string name) => row.GetProperty(name).ValueKind == JsonValueKind.String ? row.GetProperty(name).GetString() : null;
            var scaffold = SequenceAssembler.SgaScaffold(contigs, [Text("pe")!], Text("mp") is { } mp ? [mp] : null, Number(o, "astat", 0) == 1 ? Text("astat") : null,
                new SgaScaffoldOptions
                {
                    MinContigLength = (int)Number(o, "m", 0), UniqueAStatistic = Number(o, "u", 20), MinCopyNumber = Number(o, "c", 0.3f), MaxSvSize = (int)Number(o, "s", 0),
                    RemoveConflicting = Number(o, "rc", 0) == 1, Strict = Number(o, "strict", 0) == 1,
                });
            Assert.That(scaffold.Scaffolds, Is.EqualTo(row.GetProperty("scaf").GetString()));

            var f = row.GetProperty("f_opts");
            bool graph = Number(f, "asqg", 0) == 1;
            var fasta = SequenceAssembler.SgaScaffoldToFasta(scaffold.Scaffolds, graph ? null : contigs, graph ? Text("asqg") : null, new SgaScaffold2FastaOptions
            {
                GraphResolve = f.TryGetProperty("g", out var g) ? Enum.Parse<SgaGraphResolveMode>(g.GetString()!, true) : SgaGraphResolveMode.Unique,
                DistanceFactor = (float)Number(f, "d", 3), UseOverlap = Number(f, "ov", 0) == 1, MinGapLength = (int)Number(f, "gap", 25), NoSingletons = Number(f, "ns", 0) == 1,
                WriteUnplaced = Number(f, "wu", 0) == 1, WriteNames = Number(f, "wn", 0) == 1, MinLength = (int)Number(f, "m", 200),
            });
            Assert.That(fasta.Fasta, Is.EqualTo(row.GetProperty("fasta").GetString()));
        }
    }

    /// <summary>F3803: the one differing case of 1000. Real sga orders the walks of --strict by heap address, so its .scaf depends on the allocator; with the glibc thread cache off
    /// the same binary writes what the port writes (tools/review/oracles/B10/sga_scaffold_heap_order.py).</summary>
    [Test]
    public void Scaffold_StrictWalkOrderOfRealSgaDependsOnTheHeap()
    {
        var row = OracleData.ReadRows("sga_r35b_scaffold_heap_order.jsonl").Single();
        var o = row.GetProperty("opts");
        var got = SequenceAssembler.SgaScaffold(Fasta(row.GetProperty("contigs").GetString()!), [row.GetProperty("pe").GetString()!], [row.GetProperty("mp").GetString()!],
            row.GetProperty("astat").GetString(), new SgaScaffoldOptions { MinContigLength = (int)Number(o, "m", 0), Strict = Number(o, "strict", 0) == 1 });
        Assert.That(row.GetProperty("default").GetString(), Is.Not.EqualTo(row.GetProperty("tcache_off").GetString()));
        Assert.That(got.Scaffolds, Is.EqualTo(row.GetProperty("tcache_off").GetString()));
    }

    /// <summary>sga preqc: the whole JSON report, byte for byte (tools/review/oracles/B10/sga_preqc_real_oracle.py; full, --simple and --diploid-reference-mode runs).</summary>
    [Test]
    public void Preqc_EqualsRealSga()
    {
        var rows = OracleData.ReadRows("sga_r35b_preqc_real_oracle.jsonl");
        Assert.That(rows.Select(r => r.GetProperty("mode").GetString()).Distinct().Count(), Is.EqualTo(3));
        foreach (var row in rows)
        {
            string mode = row.GetProperty("mode").GetString()!;
            var quals = row.GetProperty("quals").ValueKind == JsonValueKind.Array ? row.GetProperty("quals").EnumerateArray().Select(x => x.GetString()).ToList() : null;
            var reads = row.GetProperty("reads").EnumerateArray().Select((x, i) => new SgaRead("r" + i.ToString(CultureInfo.InvariantCulture), x.GetString()!) { Quality = quals?[i] }).ToList();
            var json = SequenceAssembler.SgaPreqc(reads, new SgaPreqcOptions { Simple = mode == "simple", DiploidReferenceMode = mode == "diploid" });
            Assert.That(json, Is.EqualTo(row.GetProperty("out").GetString()), mode);
        }
    }

    [Test]
    public void Preqc_RejectsWhatTheProgramCannotRead()
    {
        var read = new SgaRead("a", "ACGTACGTAC");
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaPreqc([read]));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaPreqc([read, new SgaRead("b", "ACGNACGTAC")]));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaPreqc([read, read], new SgaPreqcOptions { MaxContigLength = 0 }));
            Assert.That(SequenceAssembler.SgaPreqc([new SgaRead("n", "NNN")], new SgaPreqcOptions { Simple = true }),
                Is.EqualTo("{\n    \"QualityScores\": {\n        \"mean_quality\": [],\n        \"fraction_q30\": []\n    }\n}"));
        });
    }

    /// <summary>The program compares the decimal read indices as strings, so of the identical reads 2 and 10 the program keeps read 10.</summary>
    [Test]
    public void Rmdup_KeepsTheStringFirstIndexOfIdenticalReads()
    {
        var rng = new Random(5);
        var reads = Enumerable.Range(0, 11).Select(i => new SgaRead("r" + i, new string(Enumerable.Range(0, 30).Select(_ => "ACGT"[rng.Next(4)]).ToArray()))).ToList();
        reads[10] = reads[10] with { Sequence = reads[2].Sequence };
        var got = SequenceAssembler.SgaRmdup(reads);
        Assert.Multiple(() =>
        {
            Assert.That(got.Duplicates.Select(d => d.Id), Is.EqualTo(new[] { "r2" }));
            Assert.That(got.Reads.Single(r => r.Id == "r10").NumDuplicates, Is.EqualTo(2));
            Assert.That(got.IdenticalRemoved, Is.EqualTo(1));
        });
    }

    [Test]
    public void SgaTools_RejectBadInput()
    {
        var good = new[] { new SgaRead("a", "ACGTACGTAC") };
        var bad = new[] { new SgaRead("a", "ACGNACGTAC") };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaRmdup(bad));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaRmdup(good, 1.0));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaFmMerge(bad));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaFmMerge(good, 1));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaCorrect(good, new SgaCorrectOptions { KmerLength = 0 }));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaCorrect([new SgaRead("a", "ACGT") { Quality = "II" }]));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.SgaScaffoldToFasta("a\n"));
            Assert.Throws<KeyNotFoundException>(() => SequenceAssembler.SgaScaffoldToFasta("zz\n", good));
            Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaScaffold(good, ["a a+,5,3,1.0 ;\n"]));
            Assert.Throws<FormatException>(() => SequenceAssembler.SgaScaffold(good, ["a b+,5 ;\n"]));
            Assert.That(SequenceAssembler.SgaRmdup([]).Fasta, Is.Empty);
            Assert.That(SequenceAssembler.SgaFmMerge([]).Sequences, Is.Empty);
            Assert.That(SequenceAssembler.SgaCorrect([]).Output, Is.Empty);
        });
    }

    /// <summary>libstdc++ container orders the corrector and the scaffolder depend on: std::unordered_map (13 buckets after the first insert, a new element at the front of its bucket).</summary>
    [Test]
    public void LibstdcxxUnorderedMapModel_FrontInsertionPerBucket()
    {
        // 1, 14 and 27 share bucket 1 of 13 (front insertion); bucket 2 was opened after bucket 1 and stands before it
        Assert.That(SequenceAssembler.ReplayLibstdcxxUnorderedKeys([1, 14, 2, 27]), Is.EqualTo(new[] { 2, 27, 14, 1 }));
    }
}
