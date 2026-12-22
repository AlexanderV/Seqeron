// B10 R4-WP10 (F571-F573): Bowtie 2 paired-end search (mate rescue, concordant / discordant / mixed selection, TLEN / flags, pair MAPQ).
// Oracle: tools/review/oracles/B10/bowtie2_heuristic_oracle.py (pe.cpp otherMate / peClassifyPair, dp_framer.cpp frameFindMateAnchor{Left,Right}Rect,
// aligner_sw_driver.cpp extendSeedsPaired, aln_sink.cpp finishRead/selectByScore, aligner_result.h AlnSetSumm, unique.h) read as TEXT; 180 simulated pairs
// (insert-size variation incl. > -X, swapped mates, unmappable mate, repeats, mismatches, indels). Frozen: TestData/Assembly/bowtie2_pairs_oracle.jsonl.gz.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2Paired_R4WP10_Tests
{
    private static IEnumerable<JsonElement> Cases()
    {
        using var stream = OracleData.Open("bowtie2_pairs_oracle.jsonl");
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            yield return doc.RootElement.Clone();
        }
    }

    private static readonly SequenceAssembler.ReadPlacementOptions Heuristic = new() { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };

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
    public void AlignReadPair_MatchesIndependentTranscription_OnAllCases()
    {
        int n = 0, cp = 0, dp = 0, up = 0;
        foreach (var c in Cases())
        {
            string id = c.GetProperty("name").GetString()!;
            var got = SequenceAssembler.AlignReadPair(c.GetProperty("ref").GetString()!, c.GetProperty("read1").GetString()!, c.GetProperty("read2").GetString()!,
                Heuristic, new SequenceAssembler.Bowtie2PairedEndPolicy { MinFragment = c.GetProperty("minins").GetInt32(), MaxFragment = c.GetProperty("maxins").GetInt32() },
                id + "/1", id + "/2");
            n++;
            var exp = c.GetProperty("expected");
            if (exp.ValueKind == JsonValueKind.Null) { Assert.That(got, Is.Null, id); continue; }
            Assert.That(got, Is.Not.Null, id);
            string kind = exp.GetProperty("kind").GetString()!;
            if (kind == "UP")
            {
                up++;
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

            if (kind == "CP") cp++; else dp++;
            Assert.That(got!.Kind, Is.EqualTo(kind == "CP" ? SequenceAssembler.PairAlignmentKind.Concordant : SequenceAssembler.PairAlignmentKind.Discordant), id);
            AssertMate(exp.GetProperty("mate1"), got.Mate1, $"mate1 {id}");
            AssertMate(exp.GetProperty("mate2"), got.Mate2, $"mate2 {id}");
            Assert.That(got.Mate1!.Value.Mapq, Is.EqualTo(exp.GetProperty("mapq").GetInt32()), $"mapq {id}");
            Assert.That(got.Mate2!.Value.Mapq, Is.EqualTo(exp.GetProperty("mapq").GetInt32()), $"mapq2 {id}");
            var second = exp.GetProperty("second");
            Assert.That(got.SecondBestPairScore, Is.EqualTo(second.ValueKind == JsonValueKind.Null ? (int?)null : second.GetInt32()), $"pair second {id}");
            Assert.That(got.Mate1.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen1").GetInt32()), $"tlen1 {id}");
            Assert.That(got.Mate2.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen2").GetInt32()), $"tlen2 {id}");
            foreach (var (key, mate) in new[] { ("mate1", got.Mate1), ("mate2", got.Mate2) })
            {
                var xs = exp.GetProperty(key).GetProperty("xs");
                Assert.That(mate!.Value.SecondBestScore, Is.EqualTo(xs.ValueKind == JsonValueKind.Null ? (int?)null : xs.GetInt32()), $"xs {key} {id}");
            }
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(150));
        Assert.That(cp, Is.GreaterThanOrEqualTo(60));
        Assert.That(dp + up, Is.GreaterThan(5));
    }

    [Test]
    public void AlignReadPair_ConcordantFlagsAndTemplateLength()
    {
        var rng = new Random(5);
        string reference = new(Enumerable.Range(0, 2000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string frag = reference.Substring(400, 300);
        string r1 = frag[..50];
        string r2 = Rc(frag[^50..]);
        var res = SequenceAssembler.AlignReadPair(reference, r1, r2, Heuristic, null, "p/1", "p/2");
        Assert.That(res, Is.Not.Null);
        Assert.That(res!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Concordant));
        Assert.That(res.Mate1!.Value.Position, Is.EqualTo(400));
        Assert.That(res.Mate2!.Value.Position, Is.EqualTo(650));
        Assert.That(res.Mate1.Value.TemplateLength, Is.EqualTo(300));
        Assert.That(res.Mate2.Value.TemplateLength, Is.EqualTo(-300));
        Assert.That(res.Mate1.Value.SamFlag, Is.EqualTo(0x1 | 0x2 | 0x20 | 0x40), "99");
        Assert.That(res.Mate2.Value.SamFlag, Is.EqualTo(0x1 | 0x2 | 0x10 | 0x80), "147");
        // -X below the fragment length: the pair is no longer concordant (discordant: one unique alignment per mate).
        var tight = SequenceAssembler.AlignReadPair(reference, r1, r2, Heuristic, new SequenceAssembler.Bowtie2PairedEndPolicy { MaxFragment = 200 }, "p/1", "p/2");
        Assert.That(tight!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Discordant));
    }

    [Test]
    public void AlignReadPair_RequiresHeuristicSearch_ExhaustiveIsRejected_AndValidatesPolicy()
    {
        // R21b (F1520): the Bowtie 2 heuristic is the default placement; the explicit exhaustive models have no pair model.
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadPair("ACGTACGTACGT", "ACGTAC", "ACGTAC", SequenceAssembler.ReadPlacementOptions.Exhaustive));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadPair("ACGTACGTACGT", "ACGTAC", "ACGTAC", SequenceAssembler.ReadPlacementOptions.Bowtie1Exact));
        Assert.DoesNotThrow(() => SequenceAssembler.AlignReadPair("ACGTACGTACGT", "ACGTAC", "ACGTAC", SequenceAssembler.ReadPlacementOptions.EndToEnd));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadPair("ACGTACGTACGT", "ACGTAC", "ACGTAC", Heuristic,
            new SequenceAssembler.Bowtie2PairedEndPolicy { MinFragment = 600, MaxFragment = 500 }));
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());
}
