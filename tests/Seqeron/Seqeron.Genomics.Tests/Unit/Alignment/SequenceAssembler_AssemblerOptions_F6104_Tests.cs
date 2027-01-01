// ASSEMBLY-SCAFFOLD-001 / ASSEMBLY-OLC-001 F6104-F6106 — abyss-pe xtip=1, SimpleGraph --max-cost, sga overlap -f.
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md, ASSEMBLY-OLC-001-Evidence.md.
// Source: ABySS 2.3.7 abyss-pe make file (fgopt, SIMPLEGRAPH_OPTIONS), SimpleGraph --max-cost; SGA 0.10.15 overlap.cpp / OverlapCommon.cpp.
// Oracles (installed binaries): tools/review/oracles/B10/abyss_pe_xtip_maxcost_real_oracle.py, abyss_simplegraph_maxcost_real_oracle.py, sga_overlap_target_file_real_oracle.py.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AssemblerOptions_F6104_Tests
{
    private static int? Number(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.Number ? v.GetInt32() : null;

    private static string? Text(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;

    private static bool Flag(JsonElement r, string name) => r.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.True;

    private static List<string> Strings(JsonElement r, string name) => r.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static AbyssPeOptions PeOptions(JsonElement row)
    {
        var p = row.GetProperty("params");
        var o = new AbyssPeOptions(Number(p, "k")!.Value)
        {
            Name = "x",
            Library = "pe1",
            Graph = Text(p, "graph") switch { "adj" => AbyssGraphFormat.Adj, "gfa1" => AbyssGraphFormat.Gfa1, "gfa2" => AbyssGraphFormat.Gfa2, "asqg" => AbyssGraphFormat.Asqg, _ => AbyssGraphFormat.Dot },
            A = Number(p, "a"),
            B = Number(p, "b"),
            M = Number(p, "m"),
            GenomeSize = Number(p, "G") ?? 0,
            StrandSpecific = Number(p, "ss") == 1,
            Assembly = new AbyssAssemblyOptions(Number(p, "e"), Number(p, "E"), Number(p, "t"), Number(p, "c"), Number(p, "kc") ?? 0),
            XTip = Number(row, "xtip") == 1,
            SimpleGraphMaxCost = (uint?)Number(row, "maxCost"),
        };
        if (Number(p, "s") is { } s) o = o with { S = s };
        if (Number(p, "n") is { } n) o = o with { N = n };
        if (Number(p, "l") is { } l) o = o with { L = l };
        if (Number(p, "d") is { } d) o = o with { D = d };
        if (p.TryGetProperty("p", out var identity)) o = o with { P = identity.GetDouble() };
        if (Text(p, "S") is { } seed) o = o with { ScaffoldS = seed };
        if (Text(p, "N") is { } pairs) o = o with { ScaffoldN = pairs };
        return o;
    }

    // F6104 / F6105: every output file of real abyss-pe with xtip=1 or SIMPLEGRAPH_OPTIONS=--max-cost=; each row differs from the run without the option.
    [Test]
    public void AbyssPe_XTipAndSimpleGraphMaxCost_EveryOutputFileEqualsRealAbyssPe()
    {
        var rows = OracleData.ReadRows("abyss_pe_xtip_maxcost_real_oracle.jsonl");
        Assert.That(rows.Count(r => Number(r, "xtip") == 1), Is.EqualTo(4));
        Assert.That(rows.Count(r => Number(r, "maxCost") != null), Is.EqualTo(4));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
            {
                Assert.That(Strings(row, "changed"), Is.Not.Empty);
                var result = AbyssPe(Strings(row, "p1").Zip(Strings(row, "p2")).ToList(), PeOptions(row), Strings(row, "se"));
                foreach (var file in row.GetProperty("files").EnumerateObject())
                    Assert.That(result.Files.GetValueOrDefault(file.Name), Is.EqualTo(file.Value.GetString()), $"{row.GetProperty("seed")}: {file.Name}");
            }
        });
    }

    // F6105: SimpleGraph --max-cost (unsigned: -1 = 4294967295).
    [Test]
    public void AbyssSimpleGraph_MaxCost_EqualsRealSimpleGraph()
    {
        var rows = OracleData.ReadRows("abyss_simplegraph_maxcost_real_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(33));
        Assert.Multiple(() =>
        {
            foreach (var r in rows)
            {
                var res = AbyssSimpleGraph(Text(r, "graph")!, Text(r, "estimates")!, new AbyssSimpleGraphOptions(Number(r, "k")!.Value, Number(r, "n") ?? 0, Number(r, "s") ?? 0,
                    Number(r, "d") ?? 6, !Flag(r, "noScaffold"), Flag(r, "extend"), r.GetProperty("maxCost").GetUInt32()));
                Assert.That(string.Concat(res.Paths.Select(p => p.Id + "\t" + p.Path + "\n")), Is.EqualTo(Text(r, "out")));
                Assert.That(res.Stdout, Is.EqualTo(Text(r, "stdout")));
            }
        });
    }

    private static List<SgaRead> Reads(JsonElement row, string name) =>
        row.GetProperty(name).EnumerateArray().Select(x => new SgaRead(x[0].GetString()!, x[1].GetString()!)).ToList();

    // F6106: sga overlap -f: queries searched in the index of the target file; duplicate containment records are written as the binary does.
    [Test]
    public void SgaOverlapAsqg_TargetFile_EqualsRealSgaOverlap()
    {
        var rows = OracleData.ReadRows("sga_overlap_target_file_real_oracle.jsonl");
        Assert.That(rows.Count(r => Flag(r, "abort")), Is.EqualTo(3));
        Assert.That(rows.Count(r => !Flag(r, "abort")), Is.EqualTo(36));
        Assert.Multiple(() =>
        {
            foreach (var row in rows)
            {
                Func<string> run = () => SgaOverlapAsqg(Reads(row, "reads"), Number(row, "m")!.Value, row.GetProperty("e").GetDouble(), !Flag(row, "x"), "r.fa",
                    targetReads: Reads(row, "targets"));
                if (Flag(row, "abort"))
                    Assert.That(() => run(), NUnit.Framework.Throws.InvalidOperationException.Or.InstanceOf<ArgumentException>(), $"{row.GetProperty("seed")}");
                else
                    Assert.That(run(), Is.EqualTo(Text(row, "asqg")), $"{row.GetProperty("seed")}");
            }
        });
    }

    [Test]
    public void SgaOverlapAsqg_EmptyTargetFile_Throws() =>
        Assert.That(() => SgaOverlapAsqg([new SgaRead("r0", "ACGTACGT")], 4, targetReads: []), NUnit.Framework.Throws.ArgumentException);
}
