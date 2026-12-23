extern alias FrozenS2;

using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;
using Frozen = FrozenS2::SuffixTree.Esa.FrozenS2.FrozenS2Reader;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>
/// Work package S3.6, row R18: golden containers. Two that S2 wrote with a record table (made by the frozen S2 builder: 1.1 with DOCMAP, and 1.0 without) and two that S3 writes (a collection of four documents with the separator, 1.2, and a collection of one document), committed under
/// <c>Golden</c> and compared byte for byte with what the builders write now (<c>ESA_UPDATE_GOLDEN=1</c> rewrites them, as the golden test of S2.7 does). The S2 files open in the S3 reader (<see cref="FrozenReaderTests.EveryS2Container_OpensInTheS3Reader"/>), the S3 files in both.
/// </summary>
[TestFixture]
public class GoldenCollectionTests
{
    private static string Dir => Path.Combine(CorpusManifest.RepositoryRoot(), "tests", "SuffixTree", "SuffixTree.Esa.Tests", "Golden");

    private static bool Updating => Environment.GetEnvironmentVariable("ESA_UPDATE_GOLDEN") == "1";

    private static readonly string[] Known = ["AB", "", "C", "BAB"];

    private static byte[] FrozenBuild(bool table)
    {
        using var dir = new TempDir();
        string input = dir.File("in.fa"), target = dir.File("out.sesa"), scratch = dir.Sub("w");
        Directory.CreateDirectory(scratch);
        File.WriteAllBytes(input, CollectionSupport.Fasta(["ACGTTGCAAC", "", "GGATC", "TTAGGACCA"]));
        Frozen.BuildFasta(input, target, scratch, caseFold: true, rejectN: false, firstOnly: false, recordTable: table, psi: true);
        return File.ReadAllBytes(target);
    }

    private static byte[] HeadBuild(string[] docs)
    {
        using var dir = new TempDir();
        return CollectionSupport.Build(dir, docs, CollectionSupport.Sep, v: 3).Container;
    }

    private static void Check(string file, byte[] actual)
    {
        string path = Path.Combine(Dir, file);
        if (Updating && (!File.Exists(path) || !File.ReadAllBytes(path).AsSpan().SequenceEqual(actual))) File.WriteAllBytes(path, actual);
        Assert.That(File.Exists(path), Is.True, $"the golden file {file} is committed (regenerate: ESA_UPDATE_GOLDEN=1)");
        byte[] golden = File.ReadAllBytes(path);
        int at = 0;
        while (at < Math.Min(actual.Length, golden.Length) && actual[at] == golden[at]) at++;
        Assert.That(actual.Length == golden.Length && at == actual.Length, Is.True, $"{file}: {actual.Length} bytes against the golden {golden.Length}, the first difference at byte {at}");
    }

    [Test]
    public void TheGoldenS2Containers_WithARecordTable_AreWhatTheFrozenS2BuilderWrites()
    {
        Check("fasta.docmap.sesa11", FrozenBuild(table: true));
        Check("fasta.nodocmap.sesa", FrozenBuild(table: false));
        Assert.That(SesaOracle.Read(Path.Combine(Dir, "fasta.docmap.sesa11")).VersionMinor, Is.EqualTo(1));
        Assert.That(SesaOracle.Read(Path.Combine(Dir, "fasta.docmap.sesa11")).Find(14), Is.Not.Null);
        Assert.That(SesaOracle.Read(Path.Combine(Dir, "fasta.nodocmap.sesa")).VersionMinor, Is.EqualTo(0));
    }

    [Test]
    public void TheGoldenS3Containers_AreWhatTheHeadWrites_AndOpenInBothReaders()
    {
        Check("collection.four.sesa12", HeadBuild(Known));
        Check("collection.one.sesa12", HeadBuild(["ACGTTGCA"]));
        foreach (string file in new[] { "collection.four.sesa12", "collection.one.sesa12" })
        {
            string path = Path.Combine(Dir, file);
            Assert.That(SesaOracle.Read(path).VersionMinor, Is.EqualTo(2));
            foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
            {
                CollectionSupport.Open(path, level).Dispose();
                _ = Frozen.Open(path, (int)level, "AB");
            }
        }
    }
}
