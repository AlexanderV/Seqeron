// ASSEMBLY-SCAFFOLD-001 R29a: abyss-pe K= (abyss-paired-dbg), aligner= bwa / bowtie2 / bwamem / map-ssq / bwasw, and the two Bowtie 2 defects the comparison found,
// against real binaries (tools/review/oracles/B10/abyss_r29a_real_oracle.py).

using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-SCAFFOLD-001")]
public class SequenceAssembler_AbyssR29a_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() => OracleData.ReadRows("abyss_r29a_real_oracle.jsonl"));

    private static List<AbyssPeRead> Reads(JsonElement file) => file.EnumerateArray().Select(r =>
    {
        var header = r[0].GetString()!.Split(' ', 2);
        string? comment = header.Length > 1 ? header[1] : null;
        return new AbyssPeRead(r[1].GetString()!, r[2].GetString(), comment is { Length: > 2 } && comment[2] == 'Y') { Comment = comment };
    }).ToList();

    private static AbyssPeOptions Options(JsonElement p)
    {
        int? Number(string name) => p.TryGetProperty(name, out var v) ? v.GetInt32() : null;
        string? Text(string name) => p.TryGetProperty(name, out var v) ? v.GetString() : null;
        var o = new AbyssPeOptions(Number("k")!.Value)
        {
            Name = "x",
            Library = "pe1",
            Graph = Text("graph") switch { "adj" => AbyssGraphFormat.Adj, "gfa1" => AbyssGraphFormat.Gfa1, "gfa2" => AbyssGraphFormat.Gfa2, _ => AbyssGraphFormat.Dot },
            S = Number("s") ?? 1000,
            N = Number("n") ?? 10,
            L = Number("l") ?? 40,
            TrimQuality = Number("q") ?? 3,
            StrandSpecific = Number("ss") == 1,
            SingleKmer = Number("K") ?? 0,
            Np1 = Number("np") == 1,
            Assembly = new AbyssAssemblyOptions(TrimLength: Number("t"), MinKmerMultiplicity: Number("kc") ?? 0),
            Aligner = Text("aligner") switch
            {
                null => AbyssPeAligner.Map,
                "map-ssq" => AbyssPeAligner.MapSsq,
                "bwamem" => AbyssPeAligner.BwaMem,
                "bwa" => AbyssPeAligner.Bwa,
                "bwasw" => AbyssPeAligner.BwaSw,
                "bowtie2" => AbyssPeAligner.Bowtie2,
                var other => throw new ArgumentException(other),
            },
        };
        if (Text("S") is { } seed) o = o with { ScaffoldS = seed };
        if (Text("N") is { } pairs) o = o with { ScaffoldN = pairs };
        return o;
    }

    [TestCase("K", 12)]
    [TestCase("Knp", 10)]
    [TestCase("bwa", 8)]
    [TestCase("bowtie2", 8)]
    [TestCase("bwamem", 4)]
    [TestCase("map-ssq", 2)]
    [TestCase("bwasw", 0)]
    public void AbyssPe_EveryOutputFileEqualsRealAbyssPe(string mode, int successful)
    {
        var rows = Rows.Value.Where(r => r.GetProperty("kind").GetString() == "pe" && r.GetProperty("mode").GetString() == mode).ToList();
        Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 0), Is.EqualTo(successful));
        Assert.That(rows, Is.Not.Empty);
        var failures = new List<string>();
        foreach (var r in rows)
        {
            int id = r.GetProperty("case").GetInt32();
            bool aborted = r.GetProperty("exit").GetInt32() != 0;
            var p = r.GetProperty("params");
            var library = new AbyssPeLibrary("pe1", Reads(r.GetProperty("p1")).Zip(Reads(r.GetProperty("p2"))).ToList())
            {
                PairNames = r.GetProperty("p1").EnumerateArray().Select(x => x[0].GetString()!.Split(' ')[0][..^2]).ToList(),
            };
            var single = r.GetProperty("se").EnumerateArray().Select(s => new AbyssPeRead(s.GetString()!)).ToList();
            try
            {
                var result = AbyssPeWithLibraries([library], Options(p), single);
                if (aborted)
                {
                    failures.Add($"{id}: abyss-pe failed, no exception");
                    continue;
                }

                foreach (var file in r.GetProperty("files").EnumerateObject())
                    if (!result.Files.TryGetValue(file.Name, out var got) || got != file.Value.GetString())
                        failures.Add($"{id}: {file.Name}");
            }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException)
            {
                if (!aborted) failures.Add($"{id}: {e.Message}");
            }
        }

        Assert.That(failures, Is.Empty);
    }

    [Test]
    public void AlignAlnSamseAndAbyssBowtie2_MatchRealBwaAndBowtie2OnSeveralContigs()
    {
        var rows = Rows.Value.Where(r => r.GetProperty("kind").GetString() == "sam").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(9));
        var failures = new List<string>();
        foreach (var r in rows)
        {
            var contigs = r.GetProperty("contigs").EnumerateArray().Select(c => c.GetString()!).ToList();
            var reads = r.GetProperty("reads").EnumerateArray().Select(x => (Name: x[0].GetString()!, Sequence: x[1].GetString()!, Quality: x[2].GetString())).ToList();
            string tool = r.GetProperty("tool").GetString()!;
            IReadOnlyList<string> sam = tool == "bwa"
                ? new BwaMemIndex(contigs.Select((_, i) => i.ToString()).ToList(), contigs).AlignAlnSamse(reads)
                : AbyssBowtie2(reads.Select(x => (x.Name, x.Sequence, x.Quality!)).ToList(), string.Concat(contigs.Select((c, i) => $">{i}\n{c}\n")))
                    .Where(l => l[0] != '@').ToList();
            var want = r.GetProperty("sam").EnumerateArray().Select(x => x.GetString()!).ToList();
            var got = sam.Select(l => string.Join('\t', l.Split('\t').Take(11))).ToList();
            if (got.Count != want.Count) failures.Add($"{tool} {r.GetProperty("seed")}/{r.GetProperty("case")}: {got.Count} of {want.Count} records");
            else failures.AddRange(got.Zip(want).Where(z => z.First != z.Second).Take(3).Select(z => $"{tool} {r.GetProperty("seed")}/{r.GetProperty("case")}: {z.First} != {z.Second}"));
        }

        Assert.That(failures, Is.Empty);
    }

    [TestCase("q446/2", 16)]
    [TestCase("r2", 141)]
    public void AlignReadMulti_HitAtTheEndOfTheReference_PicksTheHitBowtie2Picks(string name, int position)
    {
        // two one-mismatch hits, the second ending with the reference; real bowtie2 2.5.2 --end-to-end reports POS 16 for q446/2 and 141 for r2.
        // With the end of the text ordered before the bases in the suffix array the other hit was picked every time.
        const string reference =
            "GCAAAGGTGTCACTAACAAACGCCCGAGCTTTATAACTAGTATGTGCCTCATGCTTTTATCTAATCACATACCCCAGTGCAACAAGAACCTGGACACGCACCTTATTCAACAAGTGTACCCCACAGGCGCCC" +
            "TGTCACTAACAAACGCCCGAGCTTTATAACTAGTATGTGCCTCATGCTTTTATCTAATCACATACCCCAGTGCAACAAGAACCTGGACACGCACCTTATTCAACA";
        const string read = "ACAAACGCCCGAGCTTTATAACTAGTATGTGCCTCATGCTTTTATCTAATCACATACCCCAGTGCAACAAGAACCTGGACACGCACATTATTCAAC";
        const string quality = "#+I+I+III#I?I5?#??III5?#I##IIIIIII5#?IIIIIIIIIII?+5?5#II?I#?I?I##+I+?#II5#IIIIII++#IIIII+I#II5?5";
        var hit = AlignReadMulti(reference, read, ReadPlacementOptions.EndToEnd, true, quality, 33, name)[0];
        Assert.That(hit.Position + 1, Is.EqualTo(position));
    }

    [Test]
    public void AbyssAdjList_SingleKmer_IgnoresTheGapOfTheOverlap()
    {
        // k = 9, -K 3: the ends of k-1 = 8 bases are compared on their first and last K-1 = 2 bases only
        const string fasta = ">0 12 5\nGGGGACTTTTGT\n>1 12 5\nACGGGGGTCCCC\n";
        var options = new AbyssAdjListOptions(9, 0) { SingleKmer = 3 };
        Assert.That(AbyssAdjList(fasta, options), Is.EqualTo("0 12 5\t; 0- 1+\t;\n1 12 5\t; 1-\t; 0+ 1-\n"), "real AdjList -k9 -m0 -K3");
        Assert.That(AbyssAdjList(fasta, options with { SingleKmer = 0 }), Is.EqualTo("0 12 5\t;\t;\n1 12 5\t;\t;\n"));
    }

    [Test]
    public void AssembleAbyssPaired_Arguments_AreValidated()
    {
        string[] reads = ["ACGTACGGTTACGATCGATTACG"];
        Assert.That(() => AssembleAbyss(reads, 10, new AbyssAssemblyOptions { SingleKmer = 6 }), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(), "k < 2K");
        Assert.That(() => AssembleAbyss(reads, 10, new AbyssAssemblyOptions(StrandSpecific: true) { SingleKmer = 4, WriteGraph = true }), NUnit.Framework.Throws.ArgumentException,
            "abyss-paired-dbg --SS -g stops with a failed assertion");
        Assert.That(() => AbyssBowtie2([("r", "ACGT", "II")], ">0\nACGT\n"), NUnit.Framework.Throws.ArgumentException);
        var pair = new List<(string, string)> { (new string('A', 60), new string('C', 60)) };
        Assert.That(() => AbyssPe(pair, new AbyssPeOptions(25) { SingleKmer = 13 }), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
    }
}
