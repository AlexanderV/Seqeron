using System.Diagnostics;
using System.Security.Cryptography;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// Test (j) of work package S2.12: the Bench commands that build through the public builder (<c>sesa build</c> without an experiment-only flag) give the same containers as before: the SHA-256 of the whole file equals the references of the S2.11 head
/// (<c>dna_10m</c>, <c>rep_10m</c>, <c>prot_1m</c>, <c>dna_100m</c>; the 5 x 10^8 container is the identity script's), and the command says that it took the facade (<c>path facade</c>); with <c>--internal true</c> it takes the internal path and gives the same container.
/// Explicit and not in the category Vectors (S2.15: the nightly job selects <c>Category=Vectors</c> without <c>ESA_BENCH_DLL</c>, and the seven tests were red there; <c>NightlyVectorsSelectionTests</c> pins it): <c>SEQERON_BENCH_DIR=&lt;dir&gt; ESA_BENCH_DLL=&lt;SuffixTree.Esa.Bench.dll&gt; dotnet test ... --filter FullyQualifiedName~BenchFacadeIdentityTests</c>; a missing input or Bench is a failure, never a skip.
/// </summary>
[TestFixture]
[Explicit("Heavy: runs the Bench on the benchmark inputs (10^6 .. 10^8 symbols); run with SEQERON_BENCH_DIR=<dir> ESA_BENCH_DLL=<Bench dll> --filter FullyQualifiedName~BenchFacadeIdentityTests (see PROGRESS-S2.md, S2.12)")]
public sealed class BenchFacadeIdentityTests
{
    private static string Variable(string name)
    {
        string? value = Environment.GetEnvironmentVariable(name);
        Assert.That(value, Is.Not.Null.And.Not.Empty, $"{name} must be set (a missing input is a failure, never a skip)");
        return value!;
    }

    private static (string Sha, Dictionary<string, string> Rows) RunBench(TempDir dir, string input, params string[] extra)
    {
        string dll = Variable("ESA_BENCH_DLL");
        Assert.That(File.Exists(dll), Is.True, dll);
        string work = dir.Sub("work-" + Guid.NewGuid().ToString("N"));
        var start = new ProcessStartInfo(Environment.ProcessPath ?? "dotnet") { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        foreach (string arg in new[] { dll, "sesa", "build", "--input", input, "--work", work, "--threads", "4", "--keep", "true", "--label", "identity" }.Concat(extra)) start.ArgumentList.Add(arg);
        using Process p = Process.Start(start) ?? throw new InvalidOperationException("the Bench did not start");
        Task<string> stdout = p.StandardOutput.ReadToEndAsync();
        Task<string> stderr = p.StandardError.ReadToEndAsync();
        Assert.That(p.WaitForExit(TimeSpan.FromMinutes(15)), Is.True, "the Bench finished");
        Assert.That(p.ExitCode, Is.Zero, stdout.Result + stderr.Result);
        var rows = new Dictionary<string, string>();
        foreach (string line in stdout.Result.Split('\n'))
        {
            string[] f = line.Split('\t');
            if (f.Length >= 4 && f[0] == "R" && f[1] == "sesa") rows[f[2]] = f[3];
        }
        using FileStream container = File.OpenRead(Path.Combine(work, "out.sesa"));
        return (Convert.ToHexStringLower(SHA256.HashData(container)), rows);
    }

    [TestCase("dna_10m.txt", "21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026")]
    [TestCase("rep_10m.txt", "924545d61c412898f0bae579ff20e76798c459afe7317c1aae3a7b20523c9021")]
    [TestCase("prot_1m.txt", "e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5")]
    [TestCase("dna_100m.txt", "d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916")]
    public void SesaBuild_ThroughTheFacade_GivesTheReferenceContainer_AndSaysWhichPathItTook(string input, string expected)
    {
        using var dir = new TempDir();
        string path = Path.Combine(Variable("SEQERON_BENCH_DIR"), "data", input);
        Assert.That(File.Exists(path), Is.True, path);
        (string sha, Dictionary<string, string> rows) = RunBench(dir, path);
        Assert.That(sha, Is.EqualTo(expected), $"the container of {input} through the Bench's facade path");
        Assert.That(rows.GetValueOrDefault("path"), Is.EqualTo("facade"), "sesa build with no experiment-only flag builds through EsaIndexBuilder");
        Assert.That(double.Parse(rows["rssanon_peak_mb"], System.Globalization.CultureInfo.InvariantCulture), Is.LessThanOrEqualTo(320), "A1");
    }

    [TestCase("--internal true")]
    [TestCase("--lean true --scale-n 3000000000")] // --lean alone is an arena cap of 64 MB that the scaled geometry is made for: at 10^7 with the real geometry it fails on the head of the package as well
    [TestCase("--scale-n 3000000000")]
    public void TheExperimentFlags_KeepTheInternalPath_AndTheContainerIsTheSame(string flags)
    {
        using var dir = new TempDir();
        string path = Path.Combine(Variable("SEQERON_BENCH_DIR"), "data", "dna_10m.txt");
        (string sha, Dictionary<string, string> rows) = RunBench(dir, path, flags.Split(' '));
        Assert.That(rows.ContainsKey("path"), Is.False, "the internal path prints no facade row");
        Assert.That(rows["counted_read"], Is.Not.Null, "the internal path has the counters of the explicit I/O");
        Assert.That(sha, Is.EqualTo("21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026"), $"{flags}: the container is the reference container");
    }
}
