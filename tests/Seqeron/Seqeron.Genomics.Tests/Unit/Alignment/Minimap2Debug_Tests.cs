using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit R15-8a, B09 F405): the debug lines of the <c>minimap2</c> 2.26 program on the standard error - <c>--print-seeds</c> (<c>RS</c> / <c>SD</c> / <c>CN</c> lines), <c>--print-chains</c> (<c>CN</c>), <c>--print-aln-seq</c> (the sequence blocks of
/// <c>mm_align_pair</c>), <c>--print-qname</c> (<c>QR</c> / <c>QM</c> / <c>QT</c>), <c>--no-kalloc</c> and <c>--cap-kalloc</c> - against the installed program, 330 command lines per option group (TestData/Alignment/minimap2_debug_oracle.jsonl.gz,
/// scripts/alignment/generate_minimap2_debug_oracle.py; every command line was run twice by the generator and the two results compared byte for byte, <c>-t 1</c>). The standard error is compared whole, after <see cref="Minimap2Log.Normalize"/>
/// (times, memory and the <c>QT</c> seconds replaced); the standard output is compared as in the other oracles.
/// </summary>
[TestFixture]
public class Minimap2Debug_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(() => Load("minimap2_debug_oracle"));
    private static readonly Lazy<List<JsonElement>> StressRows = new(() => Load("minimap2_kalloc_stress_oracle"));
    private static readonly Lazy<List<JsonElement>> GapFillRows = new(() => Load("minimap2_gapfill_stress_oracle"));

    private static List<JsonElement> Load(string file)
    {
        string name = $"Seqeron.Genomics.Tests.TestData.Alignment.{file}.jsonl.gz";
        using var stream = typeof(Minimap2Debug_Tests).Assembly.GetManifestResourceStream(name) ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string[] Strings(JsonElement e) => [.. e.EnumerateArray().Select(x => x.GetString()!)];

    private static string Short(string s)
    {
        string t = s.Replace("\n", " || ");
        return t.Length > 700 ? t[..700] + "..." : t;
    }

    // the first line that differs, with its neighbours
    private static string FirstDifference(string expected, string actual)
    {
        string[] a = expected.Split('\n'), b = actual.Split('\n');
        int i = 0;
        while (i < a.Length && i < b.Length && a[i] == b[i])
            i++;
        return $"line {i + 1}: expected '{(i < a.Length ? Short(a[i]) : "<end>")}' actual '{(i < b.Length ? Short(b[i]) : "<end>")}' (expected {a.Length} lines, actual {b.Length})";
    }

    private static string? Problem(JsonElement r)
    {
        var files = new Dictionary<string, string>();
        foreach (var f in r.GetProperty("files").EnumerateObject())
            files[f.Name] = f.Value.GetString()!;
        var res = Minimap2Program.Run(Strings(r.GetProperty("args")), files);
        if (res.StdOut != r.GetProperty("stdout").GetString())
            return $"stdout\n   expected {Short(r.GetProperty("stdout").GetString()!)}\n   actual   {Short(res.StdOut)}";
        if (res.ExitCode != r.GetProperty("exit").GetInt32())
            return $"exit {res.ExitCode}, expected {r.GetProperty("exit").GetInt32()}";
        string expected = r.GetProperty("stderr").GetString()!, err = Minimap2Log.Normalize(res.StdErr);
        return err != expected ? "stderr: " + FirstDifference(expected, err) : null;
    }

    private static void Check(string set, int cases, Lazy<List<JsonElement>>? source = null)
    {
        var all = (source ?? Rows).Value.Where(r => r.GetProperty("set").GetString() == set).ToList();
        Assert.That(all, Has.Count.EqualTo(cases), set);
        var failures = new List<string>();
        foreach (var r in all)
        {
            string? problem;
            try
            {
                problem = Problem(r);
            }
            catch (Exception ex) when (ex is not OperationCanceledException)
            {
                problem = $"{ex.GetType().Name}: {ex.Message}";
            }

            if (problem is not null)
                failures.Add($"{string.Join(' ', Strings(r.GetProperty("args")))}: {problem}");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {all.Count}:\n" + string.Join("\n", failures.Take(4)));
    }

    [Test] public void PrintSeeds_Lines_EqualMinimap2() => Check("print_seeds", 330);
    [Test] public void PrintChains_Lines_EqualMinimap2() => Check("print_chains", 330);
    [Test] public void PrintAlnSeq_Lines_EqualMinimap2() => Check("print_aln_seq", 330);
    [Test] public void PrintQname_Lines_EqualMinimap2() => Check("print_qname", 330);
    [Test] public void NoKalloc_Lines_EqualMinimap2() => Check("no_kalloc", 330);
    [Test] public void CapKalloc_Lines_EqualMinimap2() => Check("cap_kalloc", 330);

    /// <summary>
    /// The <c>QM</c> counters of mini-batches that need up to five 8 MiB cores of the allocator, with the reset of <c>--cap-kalloc</c> (TestData/Alignment/minimap2_kalloc_stress_oracle.jsonl.gz,
    /// scripts/alignment/generate_minimap2_kalloc_stress_oracle.py: 8 command lines with reads of tens of kilobases, run twice by the generator).
    /// </summary>
    [Test] public void KallocMultiCore_Lines_EqualMinimap2() => Check("kalloc_multicore", 8, StressRows);

    /// <summary>
    /// R15-8b (B09 WP108c, F407): output and standard error of two command lines (<c>-x asm5 -c</c>, windows of 10 kb of a 62 kb read against a 372 kb reference of three contigs with tandem repeats) whose base-level
    /// alignment is dominated by the gap filling of ksw2 (TestData/Alignment/minimap2_gapfill_stress_oracle.jsonl.gz, scripts/alignment/generate_minimap2_gapfill_stress_oracle.py, run twice by the generator).
    /// The Debug build of the port needed 380 s and 232 s for the two windows before the SSE-lane rewrite of the ksw2 kernels (Release 93 s and 56 s) and needs 24 s and 16 s now (Release 4.9 s and 3.3 s).
    /// </summary>
    [Test] public void GapFillStress_Lines_EqualMinimap2() => Check("gapfill_stress", 2, GapFillRows);
}
