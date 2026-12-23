extern alias FrozenS2;

using System.Diagnostics;
using System.Security.Cryptography;
using SuffixTree.Esa.External;
using SuffixTree.Indexing;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;
using Frozen = FrozenS2::SuffixTree.Esa.FrozenS2.FrozenS2Reader;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>
/// Work package S3.6, rows R3 and R18: the two directions of the compatibility, against the FROZEN copy of the S2 head (commit ff6d7a1e7; <c>tests/SuffixTree/SuffixTree.Esa.FrozenS2</c>, every file of it byte for byte
/// what <c>git archive</c> of that commit gives). (1) Every container that an S3 writer makes, with and without a <c>COLLECTION</c> section, opens in the frozen S2 reader at the Header, Sections and Structure levels and answers
/// the patterns as the S3 reader does: the argument of T8 (the S2 reader ignores an unknown optional section and does not ask a later minor for a feature) was read from the code and is run here. (2) Every container that S2 wrote
/// (the golden files, and containers that the frozen S2 builder writes now) opens in the S3 reader at the same three levels.
/// </summary>
[TestFixture]
public class FrozenReaderTests
{
    private static readonly int[] Levels = [0, 1, 2];

    private static string GoldenDir => Path.Combine(CorpusManifest.RepositoryRoot(), "tests", "SuffixTree", "SuffixTree.Esa.Tests", "Golden");

    private static string FrozenDir => Path.Combine(CorpusManifest.RepositoryRoot(), "tests", "SuffixTree", "SuffixTree.Esa.FrozenS2");

    private static string[] PatternsOf(IReadOnlyList<string> docs)
    {
        string first = docs.FirstOrDefault(d => d.Length > 0) ?? "A";
        return ["A", "AC", "ACG", "T", first[..Math.Min(3, first.Length)], first[^Math.Min(2, first.Length)..], "GGG", "NA"];
    }

    private static void AssertOpensInBoth(string path, string[] patterns, string label)
    {
        long[] expected;
        long n;
        using (EsaSuffixTree tree = CollectionSupport.Open(path, EsaValidationLevel.Structure))
        {
            n = ((ISuffixIndex)tree).TextLength;
            expected = [.. patterns.Select(p => tree.LongCount(p))];
        }

        foreach (int level in Levels)
        {
            (long length, long[] counts) = Frozen.Open(path, level, patterns);
            Assert.That(length, Is.EqualTo(n), $"{label}: the frozen reader at level {level} sees the text of the container");
            Assert.That(counts, Is.EqualTo(expected), $"{label}: the frozen reader at level {level} answers the patterns as the S3 reader does");
        }
    }

    [Test]
    public void S3Container_Opens_AtHeaderSectionsAndStructure()
    {
        using var dir = new TempDir();
        int made = 0, withSection = 0;
        foreach ((string[] docs, int i) in CollectionSupport.Collections(S3Seeds.Default, 45).Select((d, i) => (d, i)))
        {
            // the same documents in four forms: with the separator (the section is there, 1.2), without a separator (the legacy form, 1.1), without a table (1.0) and with the separator but no PSI
            foreach ((char? sep, bool table, bool psi) in new (char?, bool, bool)[] { (CollectionSupport.Sep, true, true), (null, true, true), (null, false, true), (CollectionSupport.Sep, true, false) })
            {
                var built = CollectionSupport.Build(dir, docs, sep, table, psi, v: i, tag: $"{i}-{made}");
                SesaOracle o = SesaOracle.FromBytes(built.Container);
                bool hasSection = o.Find(CollectionSupport.KindCollection) is not null;
                Assert.That(hasSection, Is.EqualTo(sep is not null), "the section is there exactly when a separator was asked for");
                Assert.That(o.VersionMinor, Is.EqualTo(hasSection ? 2 : table ? 1 : 0), "format 1.2 exactly when the section is there; the S2 rule otherwise");
                AssertOpensInBoth(built.Target, PatternsOf(docs), $"collection {i}, separator {sep}, table {table}, psi {psi}");
                withSection += hasSection ? 1 : 0;
                made++;
                File.Delete(built.Target);
            }
        }

        Assert.That(made, Is.GreaterThan(150));
        Assert.That(withSection, Is.GreaterThan(50));
        TestContext.Out.WriteLine($"S36-FROZEN s3-containers={made} with-section={withSection} levels=3 frozen-refusals=0");
    }

    /// <summary>A container of 5-byte positions (format 1.1 body made by the S2.1 re-encoder of the text with its separators) with a DOCMAP at width 5 and the COLLECTION section appended behind it: what a writer of width 5 would write (the builder writes width 4 only).</summary>
    private static byte[] Width5Collection(string[] docs)
    {
        using var dir = new TempDir();
        CollectionLayout layout = CollectionSupport.Layout(docs);
        var text = IngestBuild.FromText(dir, System.Text.Encoding.Latin1.GetBytes(layout.Text), SesaRun.Tiny(2), "w5");
        byte[] image5 = Sesa5Encoder.Encode(text.Container);
        SesaOracle o = SesaOracle.FromBytes(image5);
        var records = new List<FastaRecord>();
        for (int k = 0; k < docs.Length; k++) records.Add(new FastaRecord(System.Text.Encoding.UTF8.GetBytes("d" + k), layout.Starts[k], layout.Lengths[k]));
        byte[] docmap = DocMapOracle.Encode(records, 5), collection = CollectionSupport.SectionPayload(CollectionSupport.Sep, docs.Length);
        var sections = o.Sections.Select(x => new SesaSection(x.Kind, x.Flags, x.Offset, x.Length, x.Count, x.ElemWidth, x.Codec, x.Param0, x.Param1, x.Crc)).ToList();
        long docAt = SesaFormat.AlignedOffset(o.FileSize, docmap.Length), collectionAt = SesaFormat.AlignedOffset(docAt + docmap.Length, collection.Length);
        sections.Add(new SesaSection(SesaFormat.KindDocMap, SesaFormat.FlagHasCrc, docAt, docmap.Length, docs.Length, 5, 1, records.Sum(r => (long)r.Name.Length), 0, Crc32C.Compute(docmap)));
        sections.Add(new SesaSection(CollectionSupport.KindCollection, SesaFormat.FlagHasCrc, collectionAt, collection.Length, docs.Length, 0, 1, CollectionSupport.Sep, 0, Crc32C.Compute(collection)));
        var header = new SesaHeader { TextLength = o.TextLen, NodeCount = o.NodeCount, FileSize = collectionAt + collection.Length, LrsDepth = o.LrsDepth, LrsRank = o.LrsRank, PosWidth = 5, Sigma = o.Sigma, TextSha256 = o.TextSha256, BuildFlags = o.BuildFlags };
        var result = new byte[header.FileSize];
        image5.CopyTo(result, 0);
        SesaFormat.EncodeHeaderPage(header, sections, withMagic: true).CopyTo(result, 0);
        docmap.CopyTo(result, docAt);
        collection.CopyTo(result, collectionAt);
        return result;
    }

    [Test]
    public void S3Container_AtWidth5_OpensInBothReaders()
    {
        using var dir = new TempDir();
        int made = 0;
        foreach ((string[] docs, int i) in CollectionSupport.Collections(S3Seeds.Default, 12).Select((d, i) => (d, i)))
        {
            byte[] image = Width5Collection(docs);
            SesaOracle o = SesaOracle.FromBytes(image);
            Assert.That((o.PosWidth, o.VersionMinor), Is.EqualTo((5, 2)), "5-byte positions and the section: 1.2");
            string path = dir.File($"w5-{i}.sesa");
            File.WriteAllBytes(path, image);
            AssertOpensInBoth(path, PatternsOf(docs), $"width 5, collection {i}");
            using EsaSuffixTree tree = CollectionSupport.Open(path);
            DocumentMap map = DocumentMap.Of(tree)!;
            Assert.That((map.Count, map.Separator), Is.EqualTo(((long)docs.Length, (char?)CollectionSupport.Sep)));
            DocumentMapChecks.Compare(map, CollectionSupport.Layout(docs), $"width 5, collection {i}");
            made++;
        }

        Assert.That(made, Is.EqualTo(12));
    }

    [Test]
    public void S3Container_WithTheRmqSectionAdded_StillOpensInTheFrozenReader()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTACGT", "", "CCGGA", "TTTACGT"];
        var built = CollectionSupport.Build(dir, docs, CollectionSupport.Sep, v: 5);
        Assert.That(EsaRmqWriter.AddRmqSection(built.Target, fsync: false), Is.GreaterThan(0));
        SesaOracle o = SesaOracle.Read(built.Target);
        Assert.That(o.VersionMinor, Is.EqualTo(2), "the post-build writer keeps the version of a container that has the section");
        Assert.That(o.Find(9), Is.Not.Null);
        AssertOpensInBoth(built.Target, PatternsOf(docs), "rmq added");
    }

    [Test]
    public void S3Container_OfAResumableBuild_StillOpensInTheFrozenReader()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTACGTAC", "GGT", "", "ACGT"];
        string input = dir.File("in.fa");
        File.WriteAllBytes(input, CollectionSupport.Fasta(docs));
        string target = dir.File("out.sesa"), work = dir.Sub("work");
        Directory.CreateDirectory(work);
        SesaBuilder.Build(IIndexInput.FromFasta(input, CollectionSupport.Options(CollectionSupport.Sep)), target, SesaRun.Tiny(4) with { Resume = true, WorkDirectory = work, MeasureRss = false });
        Assert.That(SesaOracle.Read(target).Find(CollectionSupport.KindCollection), Is.Not.Null);
        AssertOpensInBoth(target, PatternsOf(docs), "resumable build");
    }

    [Test]
    public void EveryS2Container_OpensInTheS3Reader()
    {
        string[] golden = [.. Directory.GetFiles(GoldenDir).Where(f => f.EndsWith(".sesa", StringComparison.Ordinal) || f.EndsWith(".sesa11", StringComparison.Ordinal) || f.EndsWith(".v6", StringComparison.Ordinal)).Order(StringComparer.Ordinal)];
        Assert.That(golden.Length, Is.GreaterThanOrEqualTo(9 + 2), "the golden files of S2 (v6, 1.0, 1.1) and the two with a record table");
        foreach (string file in golden)
        {
            if (file.EndsWith(".v6", StringComparison.Ordinal))
            {
                using var v6 = (IDisposable)SuffixIndexFactory.Open(file);
                continue;
            }

            foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
            {
                using EsaSuffixTree tree = CollectionSupport.Open(file, level);
                Assert.That(tree.LongCount("a") + tree.LongCount("A"), Is.GreaterThanOrEqualTo(0), Path.GetFileName(file));
            }
        }

        // containers that the frozen S2 builder writes now: FASTA with and without the record table, LF and CRLF, with N
        using var dir = new TempDir();
        int made = 0;
        foreach ((string[] docs, int i) in CollectionSupport.Collections(S3Seeds.Default, 40).Select((d, i) => (d, i)))
        {
            foreach ((bool table, bool psi, bool crlf) in new[] { (true, true, false), (false, false, true), (true, false, true) })
            {
                string fa = dir.File($"s2-{i}-{made}.fa"), target = dir.File($"s2-{i}-{made}.sesa"), scratch = dir.Sub($"s2w-{i}-{made}");
                Directory.CreateDirectory(scratch);
                File.WriteAllBytes(fa, CollectionSupport.Fasta(docs, crlf: crlf));
                Frozen.BuildFasta(fa, target, scratch, caseFold: true, rejectN: false, firstOnly: false, recordTable: table, psi: psi);
                string[] patterns = PatternsOf(docs);
                long[] frozen = Frozen.Open(target, 2, patterns).Counts;
                foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
                {
                    using EsaSuffixTree tree = CollectionSupport.Open(target, level);
                    Assert.That(patterns.Select(p => tree.LongCount(p)).ToArray(), Is.EqualTo(frozen), $"S2 container {i}/{made} at {level}");
                }

                if (table)
                {
                    using EsaSuffixTree tree = CollectionSupport.Open(target);
                    DocumentMap? map = DocumentMap.Of(tree);
                    Assert.That(map, Is.Not.Null, "an S2 container with a record table has a document map");
                    Assert.That(map!.Separator, Is.Null, "and is a legacy collection: no separator");
                    Assert.That(map.Count, Is.EqualTo(docs.Length));
                }

                File.Delete(target);
                made++;
            }
        }

        Assert.That(made, Is.GreaterThan(100));
        TestContext.Out.WriteLine($"S36-FROZEN s2-containers={made + golden.Length} golden={golden.Length}");
    }

    [Test]
    public void TheFrozenCopy_IsTheFilesOfTheCommit_ByteForByte()
    {
        string manifest = Path.Combine(FrozenDir, "MANIFEST.sha256");
        string[] lines = [.. File.ReadAllLines(manifest).Where(l => l.Length > 0)];
        Assert.That(lines.Length, Is.EqualTo(145), "the 145 source files of the project at the S2 head");
        int checkedAgainstGit = 0;
        bool gitHasCommit = Git("cat-file -e ff6d7a1e7^{commit}").Exit == 0;
        foreach (string line in lines)
        {
            string sum = line[..64], path = line[66..];
            byte[] bytes = File.ReadAllBytes(Path.Combine(FrozenDir, path));
            Assert.That(Convert.ToHexStringLower(SHA256.HashData(bytes)), Is.EqualTo(sum), $"{path} is the file of the manifest");
            if (!gitHasCommit) continue;
            // the file of the commit: Esa/<relative path> is src/SuffixTree/Algorithms/SuffixTree.Esa/<relative path>
            string blobPath = "src/SuffixTree/Algorithms/SuffixTree.Esa/" + path["Esa/".Length..];
            (int exit, byte[] blob) = Git($"cat-file blob ff6d7a1e7:{blobPath}");
            Assert.That(exit, Is.EqualTo(0), blobPath);
            Assert.That(blob.AsSpan().SequenceEqual(bytes), Is.True, $"{path} equals the blob of ff6d7a1e7");
            checkedAgainstGit++;
        }

        TestContext.Out.WriteLine($"S36-FROZEN-FILES files={lines.Length} checked-against-git-blobs={checkedAgainstGit}");
        Assert.That(File.Exists(Path.Combine(FrozenDir, "SuffixTree.Esa.FrozenS2.csproj")), Is.True);
    }

    private static (int Exit, byte[] Bytes) Git(string args)
    {
        var info = new ProcessStartInfo("git", args) { WorkingDirectory = CorpusManifest.RepositoryRoot(), RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        try
        {
            using Process p = Process.Start(info)!;
            using var ms = new MemoryStream();
            Task<string> err = p.StandardError.ReadToEndAsync();
            p.StandardOutput.BaseStream.CopyTo(ms);
            p.WaitForExit();
            _ = err.Result;
            return (p.ExitCode, ms.ToArray());
        }
        catch (System.ComponentModel.Win32Exception)
        {
            return (127, []);
        }
    }
}
