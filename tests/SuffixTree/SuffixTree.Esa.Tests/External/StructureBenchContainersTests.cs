using System.Diagnostics;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.8: the structure level over containers of real data, at both widths of the stored position (category <c>StructureBench</c>, explicit and outside the nightly Vectors job: the benchmark inputs are outside the repository): the container that the head builder makes of <c>dna_10m</c> or <c>dna_100m</c>
/// (4-byte positions) and the same container re-encoded to 5-byte positions by the encoder of the tests (the only way to have one: the builder does not write them, owner decision O2). Both open at the Structure level, scan the suffix array twice, write at most 12 bytes
/// per symbol of scratch and leave the work directory empty; the line <c>STRUCTURE-ROWS</c> has the times (width 5 was not measured by S2.7). <c>SEQERON_BENCH_DIR=&lt;dir&gt; dotnet test ... --filter FullyQualifiedName~StructureBenchContainersTests</c>.
/// </summary>
[TestFixture]
[Category("StructureBench")]
[Explicit("Heavy: builds a container of 10^7 or 10^8 symbols from the benchmark inputs and opens it at the Structure level at two widths; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~StructureBenchContainersTests (see PROGRESS-S2.md, S2.8)")]
public class StructureBenchContainersTests
{
    [TestCase("dna_10m")]
    [TestCase("dna_100m")]
    public void TheContainerOfRealData_OpensAtTheStructureLevel_AtBothWidths_WithLinearScratch(string input)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the directory that gen_inputs.py filled (a missing input is a failure, never a skip)");
        string text = Path.Combine(dir!, "data", input + ".txt");
        Assert.That(File.Exists(text), Is.True, $"{text} (gen_inputs.py)");
        using var scratch = new TempDir();
        string work = scratch.Sub("work");
        string w4 = scratch.File("w4.sesa"), w5 = scratch.File("w5.sesa");
        SesaBuilder.Build(text, w4, new SesaBuildOptions { Threads = 4, IncludePsi = true });
        Sesa5Encoder.EncodeFile(w4, w5);
        long n = new FileInfo(text).Length;
        var rows = new List<string>();
        foreach ((string label, string path) in new[] { ("width4", w4), ("width5", w5) })
        {
            var clock = Stopwatch.StartNew();
            using SesaFile file = SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = work });
            double seconds = clock.Elapsed.TotalSeconds;
            SesaOpenReport r = file.Report;
            Assert.That(r.SaScans, Is.EqualTo(2), label);
            Assert.That(r.ScratchPeakBytes, Is.InRange(11L * n, 12L * (n + 1)), $"{label}: 12 bytes per symbol at the peak");
            Assert.That(file.Header.PosWidth, Is.EqualTo(label == "width4" ? 4 : 5));
            rows.Add($"{label} n={n} seconds={seconds:F2} structure_seconds={r.StructureSeconds:F2} scratch_peak_bytes={r.ScratchPeakBytes} bitmap_bytes={r.BitmapBytes} buffer_bytes={r.BufferBytes}");
        }
        Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
        foreach (string row in rows) TestContext.Out.WriteLine("STRUCTURE-ROWS " + row);
    }
}
