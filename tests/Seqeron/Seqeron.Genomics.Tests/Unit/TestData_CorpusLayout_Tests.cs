using NUnit.Framework;

namespace Seqeron.Genomics.Tests.Unit;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R13, A22-14 / A22-8): corpus layout of <c>TestData</c>. <see cref="Helpers.OracleData"/> resolves a corpus by its plain
/// <c>x.jsonl</c> name and accepts either storage form, so a plain file left beside its gzip (<c>x.jsonl</c> next to <c>x.jsonl.gz</c>) would make
/// the loader ambiguous or silently read a stale copy, and the csproj embeds only <c>*.jsonl.gz</c>. No such pair may exist.
/// </summary>
[TestFixture]
public class TestData_CorpusLayout_Tests
{
    private static string? FindTestData()
    {
        for (var dir = new DirectoryInfo(AppContext.BaseDirectory); dir != null; dir = dir.Parent)
        {
            if (File.Exists(Path.Combine(dir.FullName, "Seqeron.Genomics.Tests.csproj")))
            {
                string data = Path.Combine(dir.FullName, "TestData");
                return Directory.Exists(data) ? data : null;
            }
            string nested = Path.Combine(dir.FullName, "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData");
            if (Directory.Exists(nested)) return nested;
        }
        return null;
    }

    [Test]
    public void NoPlainJsonl_SitsBesideItsGzipForm_UnderTestData()
    {
        string? root = FindTestData();
        if (root is null)
            Assert.Ignore("The TestData source tree is not next to the test binaries.");
        var gz = Directory.EnumerateFiles(root!, "*.jsonl.gz", SearchOption.AllDirectories).ToList();
        Assert.That(gz, Is.Not.Empty, "the gzip corpora are expected under TestData");
        var duplicated = gz.Where(p => File.Exists(p[..^3])).Select(p => Path.GetRelativePath(root!, p[..^3])).OrderBy(p => p, StringComparer.Ordinal).ToList();
        Assert.That(duplicated, Is.Empty, "plain corpus left beside its .jsonl.gz: delete it (tools/review/oracles/B10/gzip_corpora.py removes the source)");
    }
}
