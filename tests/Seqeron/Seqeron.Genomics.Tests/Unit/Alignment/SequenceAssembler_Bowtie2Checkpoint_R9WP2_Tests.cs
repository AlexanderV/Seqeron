// B10 R9-WP2 (F770-F779): Bowtie 2 checkpointed backtrace for reads of 2000+ bases (cminlen 2000, cpow2 4, doTri false) - the checkpoint branches of
// SwAligner::align / nextAlignment (aligner_sw.cpp), alignGatherEE8/EE16/Loc8/Loc16 (aligner_swsse_ee_u8.cpp, _ee_i16, _loc_u8, _loc_i16: candidate lists + Checkpointer
// of sse_util.h) and BtBranchTracer::initBt -> squareFill / triangleFill -> trySolutions / trySolution (aligner_bt.cpp). Oracle:
// tools/review/oracles/B10/bowtie2_heuristic_oracle.py (`gen_ckpt`, `gen_ckpt_local`, `gen_ckpt_tri`, `genpairs_ckpt`, `genpairs_ckpt_local`), an independent
// Python transcription of the Bowtie 2 v2.5.4 sources read as TEXT (numpy anti-diagonal fill, the checkpoint conversions, the mini-fill tracer).
// Frozen cases: bowtie2_ckpt_oracle.jsonl (130 end-to-end reads of 2000-2100 bases), bowtie2_ckpt_local_oracle.jsonl (130 --local reads),
// bowtie2_ckpt_tri_oracle.jsonl (36, `--tri`), bowtie2_ckpt_tri_local_oracle.jsonl (30, `--tri --local`), bowtie2_ckpt_pairs_oracle.jsonl (36 pairs of 2000+ base mates),
// bowtie2_ckpt_pairs_local_oracle.jsonl (36 --local pairs).

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2Checkpoint_R9WP2_Tests
{
    private static SequenceAssembler.ReadPlacementOptions Options(bool local, bool tri = false, int? cminlen = null) => new()
    {
        Mode = local ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
        Heuristic = new SequenceAssembler.Bowtie2SearchOptions { CheckpointTriangles = tri, CheckpointMinLength = cminlen ?? 2000 },
    };

    private static IEnumerable<JsonDocument> Lines(string file)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(file, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) yield return JsonDocument.Parse(line);
    }

    private static (int N, int Aligned, int Gapped, int Soft, int WithN) CheckReads(string file, bool local, bool tri)
    {
        int n = 0, aligned = 0, gapped = 0, soft = 0, withN = 0;
        foreach (var doc in Lines(file))
        {
            using (doc)
            {
                var r = doc.RootElement;
                string name = r.GetProperty("name").GetString()!, read = r.GetProperty("read").GetString()!;
                var q = r.GetProperty("qual");
                n++;
                if (read.Contains('N')) withN++;
                var got = SequenceAssembler.AlignRead(r.GetProperty("ref").GetString()!, read, Options(local, tri), true,
                    q.ValueKind == JsonValueKind.Null ? null : q.GetString(), 33, name);
                var e = r.GetProperty("expected");
                if (e.ValueKind == JsonValueKind.Null) { Assert.That(got, Is.Null, name); continue; }
                aligned++;
                Assert.That(got, Is.Not.Null, name);
                string cigar = e.GetProperty("cigar").GetString()!;
                if (cigar.Contains('I') || cigar.Contains('D')) gapped++;
                if (cigar.Contains('S')) soft++;
                Assert.Multiple(() =>
                {
                    Assert.That(got!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {name}");
                    Assert.That(got.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {name}");
                    Assert.That(got.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {name}");
                    Assert.That(got.Value.Cigar, Is.EqualTo(cigar), $"cigar {name}");
                    Assert.That(got.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {name}");
                    var sec = e.GetProperty("second");
                    Assert.That(got.Value.SecondBestScore, Is.EqualTo(sec.ValueKind == JsonValueKind.Null ? (int?)null : sec.GetInt32()), $"second {name}");
                    Assert.That(got.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {name}");
                });
            }
        }

        return (n, aligned, gapped, soft, withN);
    }

    [Test]
    public void EndToEnd_ReadsOf2000PlusBases_MatchOracle_CheckpointedBacktrace()
    {
        var (n, aligned, gapped, _, withN) = CheckReads("bowtie2_ckpt_oracle.jsonl", local: false, tri: false);
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(100));
        Assert.That(gapped, Is.GreaterThan(30), "alignments with gaps (the squares cross read and reference gaps)");
        Assert.That(withN, Is.GreaterThan(5));
    }

    [Test]
    public void Local_ReadsOf2000PlusBases_MatchOracle_GatherCandidatesNBestAndSoftClips()
    {
        var (n, aligned, gapped, soft, _) = CheckReads("bowtie2_ckpt_local_oracle.jsonl", local: true, tri: false);
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(100));
        Assert.That(gapped, Is.GreaterThan(30));
        Assert.That(soft, Is.GreaterThan(60));
    }

    [Test]
    public void EndToEnd_TriangularMiniFills_MatchOracle()
    {
        var (n, aligned, gapped, _, _) = CheckReads("bowtie2_ckpt_tri_oracle.jsonl", local: false, tri: true);
        Assert.That(n, Is.GreaterThanOrEqualTo(30));
        Assert.That(aligned, Is.GreaterThan(25));
        Assert.That(gapped, Is.GreaterThan(8));
    }

    [Test]
    public void Local_TriangularMiniFills_MatchOracle()
    {
        var (n, aligned, _, soft, _) = CheckReads("bowtie2_ckpt_tri_local_oracle.jsonl", local: true, tri: true);
        Assert.That(n, Is.GreaterThanOrEqualTo(30));
        Assert.That(aligned, Is.GreaterThan(25));
        Assert.That(soft, Is.GreaterThan(10));
    }

    private static void AssertMate(JsonElement e, SequenceAssembler.MateAlignment? mate, string id)
    {
        Assert.That(mate, Is.Not.Null, id);
        Assert.That(mate!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {id}");
        Assert.That(mate.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {id}");
        Assert.That(mate.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {id}");
        Assert.That(mate.Value.Cigar, Is.EqualTo(e.GetProperty("cigar").GetString()), $"cigar {id}");
        Assert.That(mate.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {id}");
    }

    private static (int N, int Concordant, int Gapped) CheckPairs(string file, bool local)
    {
        int n = 0, cp = 0, gapped = 0;
        foreach (var doc in Lines(file))
        {
            using (doc)
            {
                var c = doc.RootElement;
                string id = c.GetProperty("name").GetString()!;
                var got = SequenceAssembler.AlignReadPair(c.GetProperty("ref").GetString()!, c.GetProperty("read1").GetString()!, c.GetProperty("read2").GetString()!,
                    Options(local), new SequenceAssembler.Bowtie2PairedEndPolicy { MinFragment = c.GetProperty("minins").GetInt32(), MaxFragment = c.GetProperty("maxins").GetInt32() },
                    id + "/1", id + "/2");
                n++;
                var exp = c.GetProperty("expected");
                if (exp.ValueKind == JsonValueKind.Null) { Assert.That(got, Is.Null, id); continue; }
                Assert.That(got, Is.Not.Null, id);
                string kind = exp.GetProperty("kind").GetString()!;
                if (kind == "UP")
                {
                    Assert.That(got!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Unpaired), id);
                    foreach (var (key, mate) in new[] { ("mate1", got.Mate1), ("mate2", got.Mate2) })
                    {
                        var e = exp.GetProperty(key);
                        if (e.ValueKind == JsonValueKind.Null) { Assert.That(mate, Is.Null, $"{key} {id}"); continue; }
                        AssertMate(e, mate, $"{key} {id}");
                        Assert.That(mate!.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {key} {id}");
                    }

                    continue;
                }

                if (kind == "CP") cp++;
                Assert.That(got!.Kind, Is.EqualTo(kind == "CP" ? SequenceAssembler.PairAlignmentKind.Concordant : SequenceAssembler.PairAlignmentKind.Discordant), id);
                AssertMate(exp.GetProperty("mate1"), got.Mate1, $"mate1 {id}");
                AssertMate(exp.GetProperty("mate2"), got.Mate2, $"mate2 {id}");
                if (got.Mate1!.Value.Cigar.Any(ch => ch is 'I' or 'D') || got.Mate2!.Value.Cigar.Any(ch => ch is 'I' or 'D')) gapped++;
                Assert.That(got.Mate1.Value.Mapq, Is.EqualTo(exp.GetProperty("mapq").GetInt32()), $"mapq {id}");
                Assert.That(got.Mate1.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen1").GetInt32()), $"tlen1 {id}");
                Assert.That(got.Mate2!.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen2").GetInt32()), $"tlen2 {id}");
            }
        }

        return (n, cp, gapped);
    }

    [Test]
    public void EndToEnd_PairsOfLongMates_MatchOracle_AnchorAndMateWindowUseTheCheckpointedBacktrace()
    {
        var (n, cp, gapped) = CheckPairs("bowtie2_ckpt_pairs_oracle.jsonl", local: false);
        Assert.That(n, Is.GreaterThanOrEqualTo(30));
        Assert.That(cp, Is.GreaterThan(20));
        Assert.That(gapped, Is.GreaterThan(10));
    }

    [Test]
    public void Local_PairsOfLongMates_MatchOracle()
    {
        var (n, cp, _) = CheckPairs("bowtie2_ckpt_pairs_local_oracle.jsonl", local: true);
        Assert.That(n, Is.GreaterThanOrEqualTo(30));
        Assert.That(cp, Is.GreaterThan(10));
    }

    [Test]
    public void Options_CheckpointDefaults_AreCminlen2000Cpow2_4_NoTriangles_AndAreValidated()
    {
        var h = new SequenceAssembler.Bowtie2SearchOptions();
        Assert.That(h.CheckpointMinLength, Is.EqualTo(2000));
        Assert.That(h.CheckpointPow2, Is.EqualTo(4));
        Assert.That(h.CheckpointTriangles, Is.False);
        var rng = new Random(1);
        string reference = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string read = reference.Substring(100, 60);
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignRead(reference, read, new SequenceAssembler.ReadPlacementOptions
        { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { CheckpointPow2 = 0 } }));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignRead(reference, read, new SequenceAssembler.ReadPlacementOptions
        { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { CheckpointMinLength = 0 } }));
    }

    [Test]
    public void Threshold_ReadShorterThanCminlen_UsesTheFullMatrixBacktrace_LongerUsesCheckpoints()
    {
        // 1999 bases: not checkpointed (rdlen >= cperMinlen_ is false); lowering cminlen to 1000 checkpoints it. For one unique optimum both agree.
        var rng = new Random(11);
        string g = new(Enumerable.Range(0, 3000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var chars = g.Substring(300, 1999).ToCharArray();
        foreach (int p in new[] { 200, 900, 1500 }) chars[p] = chars[p] == 'A' ? 'C' : 'A';
        string read = new(chars);
        var full = SequenceAssembler.AlignRead(g, read, Options(false), true, null, 33, "thr");
        var ckpt = SequenceAssembler.AlignRead(g, read, Options(false, cminlen: 1000), true, null, 33, "thr");
        Assert.That(full, Is.Not.Null);
        Assert.That(ckpt, Is.Not.Null);
        Assert.That(ckpt!.Value.Cigar, Is.EqualTo(full!.Value.Cigar));
        Assert.That(ckpt.Value.Position, Is.EqualTo(full.Value.Position));
        Assert.That(ckpt.Value.Score, Is.EqualTo(full.Value.Score).And.EqualTo(-18));
    }

    [Test]
    public void EndToEnd_CheckpointedScoresEqualFullMatrixScores_OnTheOracleReads()
    {
        // The two backtraces can pick different equal-score paths (tie rules differ), never different scores for the same candidate cell.
        int n = 0, same = 0;
        foreach (var doc in Lines("bowtie2_ckpt_oracle.jsonl"))
        {
            using (doc)
            {
                var r = doc.RootElement;
                if (r.GetProperty("expected").ValueKind == JsonValueKind.Null) continue;
                string reference = r.GetProperty("ref").GetString()!, read = r.GetProperty("read").GetString()!, name = r.GetProperty("name").GetString()!;
                var q = r.GetProperty("qual");
                string? qual = q.ValueKind == JsonValueKind.Null ? null : q.GetString();
                var a = SequenceAssembler.AlignRead(reference, read, Options(false), true, qual, 33, name);
                var b = SequenceAssembler.AlignRead(reference, read, Options(false, cminlen: int.MaxValue), true, qual, 33, name);
                n++;
                if (a is not null && b is not null && a.Value.Score == b.Value.Score && a.Value.Position == b.Value.Position) same++;
            }
        }

        Assert.That(n, Is.GreaterThan(100));
        Assert.That(same / (double)n, Is.GreaterThan(0.9), $"same score + position {same}/{n}");
        TestContext.Out.WriteLine($"checkpointed vs full-matrix end-to-end: same score + position {same}/{n}");
    }
}
