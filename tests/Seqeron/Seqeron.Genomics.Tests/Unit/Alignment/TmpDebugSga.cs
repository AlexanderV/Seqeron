using System.Reflection;
using System.Text.Json;
namespace Seqeron.Genomics.Tests.Unit.Alignment;
[TestFixture]
public class TmpDebugSga
{
    [Test]
    public void Probe()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("assemblers_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var sb = new System.Text.StringBuilder();
        string? line;
        string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        string Canon(string s) { var r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var r = JsonDocument.Parse(line).RootElement;
            if (r.GetProperty("tool").GetString() != "sga") continue;
            var reads = r.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToArray();
            var real = r.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var got = SequenceAssembler.AssembleStringGraph(reads).Contigs;
            sb.AppendLine($"{r.GetProperty("name").GetString()} real order lens={string.Join(",", real.Select(c => c.Length))} got lens={string.Join(",", got.Select(c => c.Length))} sameOrderCanon={real.Select(Canon).SequenceEqual(got.Select(Canon))} sameOrientation={real.SequenceEqual(got)}");
        }
        System.IO.File.WriteAllText("/tmp/claude-0/-home-user-Seqeron/9d046af5-c103-5b50-908f-c76c62434cfd/scratchpad/probesga.txt", sb.ToString()); Assert.That(sb.Length, Is.GreaterThan(0));
    }
}
