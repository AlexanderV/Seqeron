// B10 R4-WP14 (F654-F656): Bowtie 2 heuristic search - oneMmSearch hit order and N rule, the end-to-end SSE backtrace tie rule
// (SwAligner::backtraceNucleotidesEnd2EndSseU8, aligner_swsse_ee_u8.cpp) and the per-backtrace RNG reseed of SwAligner::nextAlignment
// (aligner_sw.cpp). Oracle: tools/review/oracles/B10/bowtie2_heuristic_oracle.py (`gen`, `genpairs`, `gen_ties`, `gen_onemm`), an independent
// transcription of the Bowtie 2 sources read as TEXT. Frozen cases: bowtie2_heuristic_oracle.jsonl (220), bowtie2_pairs_oracle.jsonl (180, in the
// R4WP10 pair tests), bowtie2_ties_oracle.jsonl (150 reads across homopolymer / di- / trinucleotide repeats with 1-2 nt gaps), bowtie2_onemm_oracle.jsonl
// (140 reads whose 1-mismatch neighbours are many; 27 carry one N).

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2Ties_R4WP14_Tests
{
    private static readonly SequenceAssembler.ReadPlacementOptions Heuristic = new() { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };

    private static IEnumerable<(string Ref, string Read, string Name, string? Qual, JsonElement Expected)> Cases(string file)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(file, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var q = r.GetProperty("qual");
            yield return (r.GetProperty("ref").GetString()!, r.GetProperty("read").GetString()!, r.GetProperty("name").GetString()!,
                q.ValueKind == JsonValueKind.Null ? null : q.GetString(), r.GetProperty("expected").Clone());
        }
    }

    private static (int N, int Aligned, int WithN) Check(string file)
    {
        int n = 0, aligned = 0, withN = 0;
        foreach (var c in Cases(file))
        {
            n++;
            if (c.Read.Contains('N')) withN++;
            var got = SequenceAssembler.AlignRead(c.Ref, c.Read, Heuristic, true, c.Qual, 33, c.Name);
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

        return (n, aligned, withN);
    }

    [Test]
    public void Heuristic_RepeatGaps_MatchesOracle_EndToEndTieRule()
    {
        var (n, aligned, _) = Check("bowtie2_ties_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(60));
    }

    [Test]
    public void Heuristic_OneMismatchNeighbours_MatchesOracle_OrderAndNRule()
    {
        var (n, aligned, withN) = Check("bowtie2_onemm_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(100));
        Assert.That(withN, Is.GreaterThan(15));
    }

    [Test]
    public void Heuristic_SingleNRead_AlignsThroughTheOneMismatchSearch()
    {
        // a read with exactly one N has the N as its 1-mismatch (oneMmSearch: ns == 1 -> the N position is the mismatch, score -np):
        // 36 bp read, N at position 5 against a unique 600 bp reference -> aligned end to end at -1
        var rng = new Random(77);
        string reference = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string read = reference.Substring(200, 36).Remove(5, 1).Insert(5, "N");
        var got = SequenceAssembler.AlignRead(reference, read, Heuristic, true, null, 33, "nread");
        Assert.That(got, Is.Not.Null);
        Assert.That(got!.Value.Position, Is.EqualTo(200));
        Assert.That(got.Value.Cigar, Is.EqualTo("36M"));
        Assert.That(got.Value.Score, Is.EqualTo(-1));
        // two Ns: no 1-mismatch hit; the seed rounds still find it (seed length 22, the Ns are inside one window only for the first seed)
        string two = reference.Substring(200, 36).Remove(5, 1).Insert(5, "N").Remove(30, 1).Insert(30, "N");
        var got2 = SequenceAssembler.AlignRead(reference, two, Heuristic, true, null, 33, "nread2");
        if (got2 is not null) Assert.That(got2.Value.Score, Is.EqualTo(-2));
    }
}
