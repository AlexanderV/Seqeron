using System.Reflection;
using System.Text.Json;
namespace Seqeron.Genomics.Tests.Unit.Alignment;
[TestFixture]
public class TmpDebugBt2
{
    [Test]
    public void ProbeAll()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var refs = new Dictionary<string, string>(); var sb = new System.Text.StringBuilder(); int ok = 0, bad = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var r = JsonDocument.Parse(line).RootElement;
            string set = r.GetProperty("set").GetString()!;
            if (!r.TryGetProperty("mode", out var mode)) { refs[set] = r.GetProperty("ref").GetString()!; continue; }
            var got = SequenceAssembler.AlignRead(refs[set], r.GetProperty("read").GetString()!, (mode.GetString() == "local" ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd) with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() }, true, null, 33, r.GetProperty("name").GetString()!);
            var real = r.GetProperty("real");
            bool eq;
            if (real.ValueKind == JsonValueKind.Null) eq = got is null;
            else
            {
                int? xs = real.GetProperty("xs").ValueKind == JsonValueKind.Null ? null : real.GetProperty("xs").GetInt32();
                eq = got is { } g && g.Position + 1 == real.GetProperty("pos").GetInt32() && g.Cigar == real.GetProperty("cigar").GetString() && g.Score == real.GetProperty("as").GetInt32() && g.SecondBestScore == xs && g.Mapq == real.GetProperty("mapq").GetInt32() && g.Reverse == real.GetProperty("rev").GetBoolean();
            }
            if (eq) ok++; else { bad++; sb.AppendLine($"{set} {mode.GetString()} {r.GetProperty("name").GetString()} got={(got is { } gg ? $"{gg.Position + 1} {gg.Cigar} AS{gg.Score} XS{gg.SecondBestScore} Q{gg.Mapq} rev={gg.Reverse}" : "null")} real={real}"); }
        }
        System.IO.File.WriteAllText("/tmp/claude-0/-home-user-Seqeron/9d046af5-c103-5b50-908f-c76c62434cfd/scratchpad/probeall.txt", $"ok {ok} bad {bad}\n" + sb); Assert.That(ok, Is.GreaterThan(0));
    }

    [Test]
    public void Probe2()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string refD = ""; var sb = new System.Text.StringBuilder();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var r = JsonDocument.Parse(line).RootElement;
            if (r.GetProperty("set").GetString() != "D") continue;
            if (!r.TryGetProperty("mode", out var mode)) { refD = r.GetProperty("ref").GetString()!; continue; }
            if (mode.GetString() != "end-to-end") continue;
            string name = r.GetProperty("name").GetString()!;
            if (!name.EndsWith("_0") && !name.EndsWith("_1")) continue;
            var got = SequenceAssembler.AlignRead(refD, r.GetProperty("read").GetString()!, SequenceAssembler.ReadPlacementOptions.EndToEnd with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() }, true, null, 33, name);
            sb.AppendLine($"{name} {SequenceAssembler.Bowtie2DebugLast} pos={(got is { } g ? g.Position + 1 : -1)} real={r.GetProperty("real").GetProperty("pos").GetInt32()}");
        }
        System.IO.File.WriteAllText("/tmp/claude-0/-home-user-Seqeron/9d046af5-c103-5b50-908f-c76c62434cfd/scratchpad/probe2.txt", sb.ToString()); Assert.That(sb.Length, Is.GreaterThan(0));
    }

    [Test]
    public void Probe()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var refs = new Dictionary<string, string>(); var rows = new List<(string set, string mode, string name, string read, JsonElement real)>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var r = JsonDocument.Parse(line).RootElement;
            string set = r.GetProperty("set").GetString()!;
            if (!r.TryGetProperty("mode", out var mode)) { refs[set] = r.GetProperty("ref").GetString()!; continue; }
            rows.Add((set, mode.GetString()!, r.GetProperty("name").GetString()!, r.GetProperty("read").GetString()!, r.GetProperty("real").Clone()));
        }
        var sb = new System.Text.StringBuilder();
        for (int k1 = 0; k1 < 40; k1++) for (int k = 0; k < 40; k++)
        {
            SequenceAssembler.Bowtie2DebugBurn = k; SequenceAssembler.Bowtie2DebugBurn1 = k1;
            int ok = 0, tot = 0;
            foreach (var row in rows.Where(r => r.set == "D" && !r.name.StartsWith("Dx")))
            {
                var got = SequenceAssembler.AlignRead(refs[row.set], row.read, (row.mode == "local" ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd) with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() }, true, null, 33, row.name);
                tot++;
                if (got is { } g && g.Position + 1 == row.real.GetProperty("pos").GetInt32()) ok++;
            }
            if (ok > 150) sb.AppendLine($"burn1 {k1} burn {k}: D1mm pos agree {ok}/{tot}");
        }
        SequenceAssembler.Bowtie2DebugBurn = 0; SequenceAssembler.Bowtie2DebugBurn1 = 0; sb.AppendLine("done");
        TestContext.Out.WriteLine(sb.ToString());
        System.IO.File.WriteAllText("/tmp/claude-0/-home-user-Seqeron/9d046af5-c103-5b50-908f-c76c62434cfd/scratchpad/probe1.txt", sb.ToString()); Assert.That(sb.Length, Is.GreaterThan(0));
    }
}
