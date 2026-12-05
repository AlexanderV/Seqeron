using System.Security.Cryptography;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7, the gate "all 12 reference hashes of the S1 hand-off reproduced byte for byte": the containers of <c>analysis/s1b-handoff/reference_hashes.tsv</c> (a container is written as SESA 1.0 for every text that fits 4-byte positions, so
/// the hash of a container made by the head equals the hash that the S1 builder made) for the two texts of the table that the benchmark inputs hold, 10^6 and 10^7 random DNA (<c>dna_1m.txt</c> and <c>dna_10m.txt</c> of <c>gen_inputs.py</c>: their
/// SHA-256 are the <c>input_sha256</c> of the table, checked first). The other ten rows (genome-like, protein-like, repeat; 10^7 and 10^8) are made by <c>analysis/s1b-handoff/s1b.sh</c> from its own generators: the record of the package has the run.
/// Category <c>Vectors</c>, explicit (the inputs are outside the repository: <c>SEQERON_BENCH_DIR=&lt;dir&gt; dotnet test ... --filter FullyQualifiedName~ReferenceContainerHashTests</c>); a missing or modified input is a failure, never a skip.
/// </summary>
[TestFixture]
[Category("Vectors")]
[Explicit("Heavy: builds containers of 10^6 and 10^7 symbols from the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~ReferenceContainerHashTests (see PROGRESS-S2.md, S2.7)")]
public class ReferenceContainerHashTests
{
    private static string TablePath => Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s1b-handoff", "reference_hashes.tsv");

    private static (string ContainerSha, long ContainerBytes, string InputSha) Row(string kind, long n)
    {
        string[] lines = File.ReadAllLines(TablePath);
        foreach (string line in lines.Skip(1))
        {
            string[] c = line.Split('\t');
            if (c[0] == kind && long.Parse(c[1], System.Globalization.CultureInfo.InvariantCulture) == n && c[2] == "psi") return (c[3], long.Parse(c[4], System.Globalization.CultureInfo.InvariantCulture), c[5]);
        }
        throw new InvalidOperationException($"no row for {kind} {n} in {TablePath}");
    }

    [TestCase("dna", 1_000_000L, "dna_1m")]
    [TestCase("dna", 10_000_000L, "dna_10m")]
    public void TheContainerOfTheHead_IsTheReferenceContainer_ByteForByte(string kind, long n, string input)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the directory that gen_inputs.py filled (a missing input is a failure, never a skip)");
        string text = Path.Combine(dir!, "data", input + ".txt");
        Assert.That(File.Exists(text), Is.True, $"{text} (gen_inputs.py)");
        (string containerSha, long containerBytes, string inputSha) = Row(kind, n);
        Assert.That(Convert.ToHexStringLower(SHA256.HashData(File.ReadAllBytes(text))), Is.EqualTo(inputSha), "the input is the input of the reference");
        using var scratch = new TempDir();
        string target = scratch.File("out.sesa");
        SesaBuilder.Build(text, target, new SesaBuildOptions { Threads = 4, IncludePsi = true });
        using FileStream stream = File.OpenRead(target);
        Assert.That(stream.Length, Is.EqualTo(containerBytes));
        Assert.That(Convert.ToHexStringLower(SHA256.HashData(stream)), Is.EqualTo(containerSha), "the container of the head is the reference container of the S1 hand-off");
        SesaOracle o = SesaOracle.Read(target);
        Assert.That((o.VersionMajor, o.VersionMinor, o.PosWidth), Is.EqualTo((1, 0, 4)), "a container that fits 4-byte positions is written as 1.0");
    }
}
