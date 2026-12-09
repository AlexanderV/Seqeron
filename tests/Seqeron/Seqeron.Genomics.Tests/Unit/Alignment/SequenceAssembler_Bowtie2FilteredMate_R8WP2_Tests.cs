// B10 R8-WP2 (F740): Bowtie 2 pair with one mate rejected by the N / score / length filter (multiseedSearchWorker paired branch: filt[mate] = false -> done from the start,
// no 1.2 interval boost, no -D / -R halving, RNG seeded by read_a only; extendSeedsPaired oppFilt: foundMate = !oppFilt, the anchor is reported unpaired).
// Oracle: tools/review/oracles/B10/bowtie2_heuristic_oracle.py genpairs_filt (bt2_search.cpp, aligner_sw_driver.cpp, aln_sink.cpp ReportingState read as TEXT);
// 140 pairs (96 end-to-end + 44 --local) frozen in TestData/Assembly/bowtie2_pairs_filtered_oracle.jsonl.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2FilteredMate_R8WP2_Tests
{
    private static readonly SequenceAssembler.ReadPlacementOptions EndToEnd = new() { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };

    private static readonly SequenceAssembler.ReadPlacementOptions Local = new()
    {
        Mode = SequenceAssembler.PlacementMode.Local,
        Heuristic = new SequenceAssembler.Bowtie2SearchOptions(),
    };

    private static IEnumerable<JsonElement> Cases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(f => f.EndsWith("bowtie2_pairs_filtered_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            yield return doc.RootElement.Clone();
        }
    }

    private static void AssertMate(JsonElement e, SequenceAssembler.MateAlignment? got, string id)
    {
        Assert.That(got, Is.Not.Null, id);
        Assert.That(got!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {id}");
        Assert.That(got.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {id}");
        Assert.That(got.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {id}");
        Assert.That(got.Value.Cigar, Is.EqualTo(e.GetProperty("cigar").GetString()), $"cigar {id}");
        Assert.That(got.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {id}");
    }

    [Test]
    public void AlignReadPair_FilteredMate_MatchesIndependentTranscription()
    {
        int n = 0, unpaired = 0, none = 0, concordant = 0, local = 0;
        foreach (var c in Cases())
        {
            string id = c.GetProperty("name").GetString()!;
            bool isLocal = c.GetProperty("local").GetBoolean();
            if (isLocal) local++;
            var got = SequenceAssembler.AlignReadPair(c.GetProperty("ref").GetString()!, c.GetProperty("read1").GetString()!, c.GetProperty("read2").GetString()!,
                isLocal ? Local : EndToEnd, new SequenceAssembler.Bowtie2PairedEndPolicy { MinFragment = c.GetProperty("minins").GetInt32(), MaxFragment = c.GetProperty("maxins").GetInt32() },
                id + "/1", id + "/2");
            n++;
            var exp = c.GetProperty("expected");
            if (exp.ValueKind == JsonValueKind.Null) { none++; Assert.That(got, Is.Null, id); continue; }
            Assert.That(got, Is.Not.Null, id);
            string kind = exp.GetProperty("kind").GetString()!;
            if (kind == "UP")
            {
                unpaired++;
                Assert.That(got!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Unpaired), id);
                foreach (var (key, mate) in new[] { ("mate1", got.Mate1), ("mate2", got.Mate2) })
                {
                    var e = exp.GetProperty(key);
                    if (e.ValueKind == JsonValueKind.Null) { Assert.That(mate, Is.Null, $"{key} {id}"); continue; }
                    AssertMate(e, mate, $"{key} {id}");
                    Assert.That(mate!.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {key} {id}");
                    var sec = e.GetProperty("second");
                    Assert.That(mate.Value.SecondBestScore, Is.EqualTo(sec.ValueKind == JsonValueKind.Null ? (int?)null : sec.GetInt32()), $"xs {key} {id}");
                }

                continue;
            }

            concordant++;
            Assert.That(got!.Kind, Is.EqualTo(kind == "CP" ? SequenceAssembler.PairAlignmentKind.Concordant : SequenceAssembler.PairAlignmentKind.Discordant), id);
            AssertMate(exp.GetProperty("mate1"), got.Mate1, $"mate1 {id}");
            AssertMate(exp.GetProperty("mate2"), got.Mate2, $"mate2 {id}");
            Assert.That(got.Mate1!.Value.Mapq, Is.EqualTo(exp.GetProperty("mapq").GetInt32()), $"mapq {id}");
            Assert.That(got.Mate1.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen1").GetInt32()), $"tlen1 {id}");
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(unpaired, Is.GreaterThan(80));
        Assert.That(none, Is.GreaterThan(10));
        Assert.That(local, Is.GreaterThan(30));
        Assert.That(concordant, Is.GreaterThan(5), "control pairs where both mates pass");
    }

    [Test]
    public void AlignReadPair_OneMateAllN_AlignsTheOtherMateUnpaired_AndFlagsMateUnmapped()
    {
        var rng = new Random(11);
        string reference = new(Enumerable.Range(0, 2000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string r1 = reference.Substring(300, 60);
        var res = SequenceAssembler.AlignReadPair(reference, r1, new string('N', 40), EndToEnd, null, "q/1", "q/2");
        Assert.That(res, Is.Not.Null);
        Assert.That(res!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Unpaired));
        Assert.That(res.Mate1!.Value.Position, Is.EqualTo(300));
        Assert.That(res.Mate2, Is.Null);
        Assert.That(res.Mate1.Value.SamFlag & 0x8, Is.EqualTo(0x8), "mate unmapped");
        Assert.That(SequenceAssembler.AlignReadPair(reference, new string('N', 40), new string('N', 40), EndToEnd), Is.Null, "both mates filtered");
    }
}
