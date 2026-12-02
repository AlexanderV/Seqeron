using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Packed;

/// <summary>
/// Work package S2.9: the in-memory index of a packed text against the string path, and both against libsais, on the benchmark inputs (<c>dna_1m</c>, <c>dna_10m</c>, <c>rep_10m</c> of <c>gen_inputs.py</c>): the suffix array and the LCP array
/// hash to the libsais vectors of <c>analysis/sa_vectors.tsv</c>, and the SA, the LCP array and the child table of the two paths are identical cell by cell. Category <c>Vectors</c>, <c>[Explicit]</c>, like the tests of the vectors of S1:
/// <c>SEQERON_BENCH_DIR=&lt;dir&gt; dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --filter Category=Vectors</c>. A missing or modified input is a failure, never a skip. The genome-like text is the
/// output of <c>e8-gen --case gen.genome</c> of the EmProto app at 10^7 symbols (<c>data/genome_10m.txt</c>: the repeat structure of a genome, with runs of N); it has no libsais vector, so only the string path is its oracle.
/// </summary>
[TestFixture]
[Category("Vectors")]
[Explicit("Heavy: 10 Mbp builds; run with SEQERON_BENCH_DIR=<dir> --filter Category=Vectors (S2.9)")]
public class PackedVectorsTests
{
    private const string BenchDirVariable = "SEQERON_BENCH_DIR";

    public static IEnumerable<TestCaseData> Corpora()
    {
        foreach (string corpus in new[] { "dna_1m", "dna_10m", "rep_10m" })
            yield return new TestCaseData(corpus).SetName("Packed_" + corpus);
    }

    private static string ReadInput(string corpus)
    {
        string? dir = Environment.GetEnvironmentVariable(BenchDirVariable);
        if (string.IsNullOrWhiteSpace(dir))
            Assert.Fail($"{BenchDirVariable} is not set: it must name a directory with data/{corpus}.txt (regenerate with analysis/bench/gen/gen_inputs.py <dir>, outside the repository)");
        string relative = $"data/{corpus}.txt";
        try
        {
            if (!CorpusManifest.LoadBenchManifest().Verify(relative, dir!))
                Assert.Fail($"{Path.Combine(dir!, relative)} does not match analysis/bench/MANIFEST.sha256 (wrong or modified input)");
        }
        catch (FileNotFoundException ex)
        {
            Assert.Fail($"input missing: {ex.FileName} (set {BenchDirVariable}; regenerate with analysis/bench/gen/gen_inputs.py <dir>)");
        }
        return System.Text.Encoding.Latin1.GetString(File.ReadAllBytes(Path.Combine(dir!, relative)));
    }

    [TestCaseSource(nameof(Corpora))]
    public void ThePackedIndex_HasTheSaAndLcpOfLibsais_AndEqualsTheStringPathCellByCell(string corpus)
    {
        var entry = VectorManifest.Load()[corpus];
        string text = ReadInput(corpus);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        Assert.That(packed.BitsPerSymbol, Is.EqualTo(2), "four letters");
        EsaIndex fromPacked = EsaIndex.Build(packed);
        Assert.That(EsaPipeline.HashSa(fromPacked.SuffixArray), Is.EqualTo(entry.SaSha256), "SA of the packed path against libsais");
        Assert.That(EsaPipeline.HashLcp(fromPacked.Lcp, entry.N), Is.EqualTo(entry.LcpSha256), "LCP of the packed path against libsais");
        EsaIndex fromString = EsaIndex.Build(text);
        Assert.That(fromPacked.SuffixArray.AsSpan().SequenceEqual(fromString.SuffixArray), Is.True, "SA equal to the string path");
        Assert.That(fromPacked.Lcp.Kind, Is.EqualTo(fromString.Lcp.Kind));
        Assert.That(fromPacked.Lcp.ToArray().AsSpan().SequenceEqual(fromString.Lcp.ToArray()), Is.True, "LCP equal to the string path");
        List<Array> a = PackedIndexTests.ChildArrays(fromPacked.Child), e = PackedIndexTests.ChildArrays(fromString.Child);
        Assert.That(a, Has.Count.EqualTo(e.Count));
        for (int i = 0; i < e.Count; i++) Assert.That(((uint[])a[i]).AsSpan().SequenceEqual((uint[])e[i]), Is.True, $"CHILD array {i}");
        Assert.That(fromPacked.Statistics, Is.EqualTo(fromString.Statistics));
        // the search through the packed text
        var rng = new SplitMix64(corpus.GetHashCode(StringComparison.Ordinal) == 0 ? 1UL : 12345UL);
        for (int k = 0; k < 2000; k++)
        {
            string pattern = text.Substring(rng.NextInt(text.Length - 40), 6 + rng.NextInt(30));
            Assert.That(fromPacked.CountOccurrences(pattern), Is.EqualTo(fromString.CountOccurrences(pattern)), pattern);
        }
    }

    [Test]
    public void TheGenomeLikeText_EqualsTheStringPath()
    {
        string? dir = Environment.GetEnvironmentVariable(BenchDirVariable);
        if (string.IsNullOrWhiteSpace(dir)) Assert.Fail($"{BenchDirVariable} is not set");
        string path = Path.Combine(dir!, "data", "genome_10m.txt");
        if (!File.Exists(path)) Assert.Fail($"input missing: {path} (dotnet SuffixTree.EmProto.dll e8-gen --n 10000000 --out {path} --force --case gen.genome)");
        string text = System.Text.Encoding.Latin1.GetString(File.ReadAllBytes(path));
        using PackedDnaText packed = PackedDnaText.Pack(text);
        EsaIndex fromPacked = EsaIndex.Build(packed);
        EsaIndex fromString = EsaIndex.Build(text);
        Assert.That(fromPacked.SuffixArray.AsSpan().SequenceEqual(fromString.SuffixArray), Is.True, "SA");
        Assert.That(fromPacked.Lcp.ToArray().AsSpan().SequenceEqual(fromString.Lcp.ToArray()), Is.True, "LCP");
        List<Array> a = PackedIndexTests.ChildArrays(fromPacked.Child), e = PackedIndexTests.ChildArrays(fromString.Child);
        for (int i = 0; i < e.Count; i++) Assert.That(((uint[])a[i]).AsSpan().SequenceEqual((uint[])e[i]), Is.True, $"CHILD array {i}");
        Assert.That(fromPacked.Statistics, Is.EqualTo(fromString.Statistics));
    }
}
