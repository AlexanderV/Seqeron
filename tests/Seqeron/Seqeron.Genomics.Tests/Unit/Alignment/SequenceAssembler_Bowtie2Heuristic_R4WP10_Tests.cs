// B10 R4-WP10 (F570-F573): Bowtie 2 heuristic read search (opt-in ReadPlacementOptions.Heuristic).
// Oracle: tools/review/oracles/B10/bowtie2_heuristic_oracle.py, an independent transcription of random_source.h, pat.cpp genRandSeed,
// random_util.h, aligner_seed.cpp/.h, aligner_sw_driver.cpp/.h, dp_framer.cpp, aln_sink.cpp, unique.h and bt2_search.cpp read as TEXT
// (nothing of Bowtie 2 compiled or run). Frozen cases: TestData/Assembly/bowtie2_heuristic_oracle.jsonl (220 simulated genomes with
// repeats, both strands, mismatches, indels, N, qualities).

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2Heuristic_R4WP10_Tests
{
    private sealed record Case(string Reference, string Read, string Name, string? Qual, JsonElement Expected);

    private static IEnumerable<Case> Cases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_heuristic_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var q = r.GetProperty("qual");
            yield return new Case(r.GetProperty("ref").GetString()!, r.GetProperty("read").GetString()!, r.GetProperty("name").GetString()!,
                q.ValueKind == JsonValueKind.Null ? null : q.GetString(), r.GetProperty("expected").Clone());
        }
    }

    private static readonly SequenceAssembler.ReadPlacementOptions Heuristic = new() { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };

    [Test]
    public void RandomSource_MatchesRandomSourceH()
    {
        // random_source.h: last = 1664525*last + 1013904223; ret = (last >> 16) ^ next last (python transcription: seed 0 -> 1196430684, 2868478712, 2670634196)
        var rnd = new SequenceAssembler.Bowtie2RandomSource(0);
        Assert.That(new[] { rnd.NextU32(), rnd.NextU32(), rnd.NextU32() }, Is.EqualTo(new uint[] { 1196430684, 2868478712, 2670634196 }));
    }

    [Test]
    public void ReadSeed_MatchesGenRandSeed()
    {
        Assert.That(SequenceAssembler.Bowtie2ReadSeed("read1/1", "ACGTACGT", "IIIIIIII", 0), Is.EqualTo(1175157892u));
        Assert.That(SequenceAssembler.Bowtie2ReadSeed("read1/2", "ACGTACGT", null, 0), Is.EqualTo(1175157892u), "name stops at '/', FASTA qualities are 'I'");
    }

    [Test]
    public void Heuristic_MatchesIndependentTranscription_OnAllCases()
    {
        int n = 0, aligned = 0;
        foreach (var c in Cases())
        {
            var got = SequenceAssembler.AlignRead(c.Reference, c.Read, Heuristic, true, c.Qual, 33, c.Name);
            n++;
            if (c.Expected.ValueKind == JsonValueKind.Null)
            {
                Assert.That(got, Is.Null, $"case {c.Name}");
                continue;
            }

            aligned++;
            Assert.That(got, Is.Not.Null, $"case {c.Name}");
            var e = c.Expected;
            Assert.Multiple(() =>
            {
                Assert.That(got!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {c.Name}");
                Assert.That(got.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {c.Name}");
                Assert.That(got.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {c.Name}");
                Assert.That(got.Value.Cigar, Is.EqualTo(e.GetProperty("cigar").GetString()), $"cigar {c.Name}");
                Assert.That(got.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {c.Name}");
                var sec = e.GetProperty("second");
                Assert.That(got.Value.SecondBestScore, Is.EqualTo(sec.ValueKind == JsonValueKind.Null ? (int?)null : sec.GetInt32()), $"second {c.Name}");
                Assert.That(got.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {c.Name}");
            });
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(200));
        Assert.That(aligned, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void Heuristic_AgreesWithExhaustiveModel_OnSimulatedReads()
    {
        // The heuristic is not the exhaustive optimum (seeds can miss, second-best is AlnSetSumm's): position / strand / score must agree on most reads.
        int n = 0, samePos = 0, sameScore = 0;
        foreach (var c in Cases())
        {
            var h = SequenceAssembler.AlignRead(c.Reference, c.Read, Heuristic, true, c.Qual, 33, c.Name);
            var x = SequenceAssembler.AlignRead(c.Reference, c.Read, SequenceAssembler.ReadPlacementOptions.EndToEnd, true, c.Qual, 33, c.Name);
            if (h is null || x is null) continue;
            n++;
            if (h.Value.Score == x.Value.Score) sameScore++;
            if (h.Value.Score == x.Value.Score && h.Value.Position == x.Value.Position && h.Value.Reverse == x.Value.Reverse) samePos++;
        }

        Assert.That(n, Is.GreaterThan(100));
        Assert.That(sameScore / (double)n, Is.GreaterThan(0.9), $"same score {sameScore}/{n}");
        TestContext.Out.WriteLine($"heuristic vs exhaustive: same score {sameScore}/{n}, same position+strand+score {samePos}/{n}");
    }

    [Test]
    public void Heuristic_IsDeterministicPerReadName_AndUnalignedWhenNoSeedHits()
    {
        var rng = new Random(11);
        string reference = new(Enumerable.Range(0, 800).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string read = reference.Substring(300, 60);
        var a = SequenceAssembler.AlignRead(reference, read, Heuristic, true, null, 33, "r1");
        var b = SequenceAssembler.AlignRead(reference, read, Heuristic, true, null, 33, "r1");
        Assert.That(a, Is.EqualTo(b));
        Assert.That(a!.Value.Position, Is.EqualTo(300));
        Assert.That(a.Value.Score, Is.EqualTo(0));
        Assert.That(SequenceAssembler.AlignRead(reference, new string('A', 60), Heuristic, true, null, 33, "r2"), Is.Null);
    }

    [Test]
    public void HeuristicOptions_AreValidated()
    {
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignRead("ACGTACGTAC", "ACGTAC",
            new SequenceAssembler.ReadPlacementOptions { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { SeedLength = 40 } }));
        // R5-WP1: --local is implemented in the heuristic search; only the ungapped placement stays refused.
        Assert.DoesNotThrow(() => SequenceAssembler.AlignRead("ACGTACGTAC", "ACGTAC",
            new SequenceAssembler.ReadPlacementOptions { Mode = SequenceAssembler.PlacementMode.Local, Heuristic = new SequenceAssembler.Bowtie2SearchOptions() }));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignRead("ACGTACGTAC", "ACGTAC",
            new SequenceAssembler.ReadPlacementOptions { Mode = SequenceAssembler.PlacementMode.Ungapped, Heuristic = new SequenceAssembler.Bowtie2SearchOptions() }));
    }
}
