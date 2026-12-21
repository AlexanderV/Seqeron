using System.Text;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, R6: the golden vectors under <c>analysis/s3/s31/vectors</c> are the expected output of the definitions for fixed cases; this test regenerates every file in memory and compares the BYTES with the
/// committed file, so that a file cannot drift. The files are at most 400,000 bytes in all and hold at least 100 cases per definition.
/// </summary>
[TestFixture]
public class S3VectorTests
{
    private static string Directory => Path.Combine(MummerCorpus.RepositoryRoot, "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s31", "vectors");

    [Test]
    public void TheCommittedVectors_AreTheRegeneratedBytes()
    {
        IReadOnlyDictionary<string, string> files = S3Vectors.Generate();
        long total = 0;
        foreach ((string name, string content) in files)
        {
            byte[] expected = Encoding.ASCII.GetBytes(content);
            string path = Path.Combine(Directory, name);
            Assert.That(File.Exists(path), Is.True, path);
            byte[] committed = File.ReadAllBytes(path);
            total += committed.Length;
            Assert.That(committed.AsSpan().SequenceEqual(expected), Is.True, $"{name}: the committed bytes differ from the regenerated ones (run RegenerateTheCommittedVectors after a deliberate change)");
            int cases = content.Count(c => c == '\n') - 1;
            TestContext.Out.WriteLine($"S31-REPORT vectors file={name} cases={cases} bytes={committed.Length}");
            Assert.That(cases, Is.GreaterThanOrEqualTo(100), name);
        }

        TestContext.Out.WriteLine($"S31-REPORT vectors files={files.Count} totalBytes={total}");
        Assert.That(total, Is.LessThanOrEqualTo(400_000));
        Assert.That(System.IO.Directory.GetFiles(Directory, "*.jsonl").Select(Path.GetFileName).Order(), Is.EqualTo(files.Keys.Order()), "no other file in the directory");
    }

    [Test]
    public void TheVectors_AreAsciiOnly_WithoutBomOrCarriageReturns()
    {
        foreach ((string name, string content) in S3Vectors.Generate())
        {
            Assert.That(content.All(c => c is '\n' or (>= ' ' and <= '~')), Is.True, name);
            Assert.That(content, Does.EndWith("\n"), name);
        }
    }

    [Test]
    [Explicit("Rewrites the committed vectors from the definitions; run after a deliberate change of a definition or a generator")]
    public void RegenerateTheCommittedVectors()
    {
        System.IO.Directory.CreateDirectory(Directory);
        IReadOnlyDictionary<string, string> files = S3Vectors.Generate();
        foreach ((string name, string content) in files)
            File.WriteAllBytes(Path.Combine(Directory, name), Encoding.ASCII.GetBytes(content));
        Assert.That(System.IO.Directory.GetFiles(Directory, "*.jsonl"), Has.Length.EqualTo(files.Count));
    }
}
