using System.Runtime.InteropServices;
using System.Text;
using System.Text.Json;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Collections;

/// <summary>A <see cref="DocumentMap"/> over a record table that lies in memory the test owns (the layout of the oracle written by the independent encoder of the DOCMAP payload), so that thousands of collections need no container.</summary>
internal sealed unsafe class MemoryDocumentMap : IDisposable
{
    private readonly nint _block;

    internal MemoryDocumentMap(EsaSuffixTree owner, CollectionLayout layout)
    {
        var records = new List<FastaRecord>();
        for (int k = 0; k < layout.Count; k++) records.Add(new FastaRecord(Encoding.UTF8.GetBytes("d" + k), layout.Starts[k], layout.Lengths[k]));
        byte[] payload = DocMapOracle.Encode(records);
        _block = Marshal.AllocHGlobal(payload.Length + 16);
        payload.CopyTo(new Span<byte>((void*)_block, payload.Length));
        long names = records.Sum(r => (long)r.Name.Length);
        var entry = new SesaSection(14, SesaFormat.FlagHasCrc, 0, payload.Length, records.Count, 4, 1, names, 0, 0);
        Map = new DocumentMap(owner, DocMapReader.Create((byte*)_block, entry, layout.Text.Length, 4), layout.Separator);
    }

    internal DocumentMap Map { get; }

    public void Dispose() => Marshal.FreeHGlobal(_block);
}

/// <summary>What the tests of <see cref="DocumentMap"/> and its exhaustive twin share: the comparison of one layout with the oracle, every position and every offset.</summary>
internal static class DocumentMapChecks
{
    /// <summary>Compares the map with the oracle layout at every position and offset, the refusals included; returns the number of values compared.</summary>
    internal static long Compare(DocumentMap map, CollectionLayout layout, string label)
    {
        long compared = 0;
        long n = layout.Text.Length;
        Assert.That((map.Count, map.TextLength, map.Separator), Is.EqualTo(((long)layout.Count, n, layout.Separator)), label);
        for (int k = 0; k < layout.Count; k++)
        {
            Assert.That((map.Start(k), map.Length(k), map.Name(k)), Is.EqualTo((layout.Starts[k], (long)layout.Lengths[k], "d" + k)), $"{label}: document {k}");
            compared += 3;
        }

        for (long p = 0; p < n; p++)
        {
            bool has = CollectionsByDefinition.TryDocumentOf(layout, p, out int document, out long offset);
            long got = map.DocumentOf(p, out long gotOffset);
            Assert.That((got, gotOffset), Is.EqualTo(has ? ((long)document, offset) : (-1L, -1L)), $"{label}: DocumentOf({p})");
            Assert.That(map.DocumentOf(p), Is.EqualTo(has ? document : -1L), $"{label}: DocumentOf({p}) without the offset");
            if (has) Assert.That(map.PositionOf(document, offset), Is.EqualTo(p), $"{label}: PositionOf(DocumentOf({p}))");
            compared += 3;
        }

        for (int k = 0; k < layout.Count; k++)
        {
            for (long o = 0; o < layout.Lengths[k]; o++)
            {
                Assert.That(map.PositionOf(k, o), Is.EqualTo(CollectionsByDefinition.PositionOf(layout, k, o)), $"{label}: PositionOf({k},{o})");
                compared++;
            }

            // the offset equal to the length is the separator or the end: refused, by name
            ArgumentOutOfRangeException e = Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(k, layout.Lengths[k]))!;
            Assert.That(e.ParamName, Is.EqualTo("offset"), $"{label}: PositionOf({k}, length)");
            Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(k, -1));
            compared += 2;
        }

        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(-1))!.ParamName, Is.EqualTo("position"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(n))!.ParamName, Is.EqualTo("position"), $"{label}: a position equal to n");
        Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(n + 1, out _));
        Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(long.MaxValue));
        Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(long.MinValue));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(-1, 0))!.ParamName, Is.EqualTo("document"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(layout.Count, 0))!.ParamName, Is.EqualTo("document"));
        Assert.Throws<ArgumentOutOfRangeException>(() => map.Start(layout.Count));
        Assert.Throws<ArgumentOutOfRangeException>(() => map.Length(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => map.Name(layout.Count));
        return compared + 11;
    }

    /// <summary>The documents of the case in the two layouts, in memory, compared with the oracle (R7 (c)).</summary>
    internal static void Run(int cases, ulong seed, string stage)
    {
        using EsaSuffixTree owner = EsaSuffixTree.Build("ACGT");
        long positions = 0, values = 0, empties = 0, separatorPositions = 0, maps = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases, 60))
        {
            foreach (char? separator in new char?[] { CollectionSupport.Sep, null })
            {
                CollectionLayout layout = CollectionSupport.Layout(c.Documents, separator);
                using var memory = new MemoryDocumentMap(owner, layout);
                values += Compare(memory.Map, layout, $"{c.Family}#{c.Index} separator {separator}");
                positions += layout.Text.Length;
                empties += layout.Lengths.Count(l => l == 0);
                separatorPositions += separator is null ? 0 : layout.Text.Count(ch => ch == separator);
                maps++;
            }
        }

        TestContext.Out.WriteLine($"S36-REPORT definition=DocumentMap stage={stage} collections={cases} maps={maps} positions={positions} values={values} empty-documents={empties} separator-positions={separatorPositions} differences=0");
        Assert.That(maps, Is.EqualTo(2L * cases));
        Assert.That(empties, Is.GreaterThan(0), "the stream has empty documents");
    }
}

/// <summary>
/// Work package S3.6, deliverable C and rows R6, R7 (c), R8: the public <see cref="DocumentMap"/>: <c>DocumentOf</c> (a separator position has NO document; an empty document owns no position), <c>PositionOf</c> (an offset equal to the length is
/// refused by name), names, starts, lengths, count; the refusals; the disposed tree; the legacy container (a record table without the section) answers as before.
/// </summary>
[TestFixture]
public class DocumentMapTests
{
    [Test]
    public void DocumentOfAndPositionOf_EqualTheOracle() => DocumentMapChecks.Run(6000, S3Seeds.Default, "default");

    [Test]
    public void TheWorkedExample_OfDefinitions_Section4()
    {
        // documents ab, (empty), c, bab with '#': ab##c#bab, starts 0 3 4 6, lengths 2 0 1 3: positions 0 .. 8 are (0,0) (0,1) none none (2,0) none (3,0) (3,1) (3,2)
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["AB", "", "C", "BAB"], '#');
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        long[] documents = [0, 0, -1, -1, 2, -1, 3, 3, 3], offsets = [0, 1, -1, -1, 0, -1, 0, 1, 2];
        for (int p = 0; p < 9; p++)
        {
            Assert.That((map.DocumentOf(p, out long o), o), Is.EqualTo((documents[p], offsets[p])), $"position {p}");
        }

        Assert.That(Enumerable.Range(0, 4).Select(k => (map.Start(k), map.Length(k))).ToArray(), Is.EqualTo(new[] { (0L, 2L), (3L, 0L), (4L, 1L), (6L, 3L) }));
        Assert.That(map.Separator, Is.EqualTo('#'));
        Assert.That(map.TextLength, Is.EqualTo(9));
    }

    [Test]
    public void TheMapOfAContainer_EqualsTheOracle_InBothForms()
    {
        using var dir = new TempDir();
        int i = 0, values = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(S3Seeds.Default, 50, 50))
        {
            foreach (char? separator in new char?[] { CollectionSupport.Sep, null })
            {
                var built = CollectionSupport.Build(dir, c.Documents, separator, v: i, tag: $"m{i}");
                CollectionLayout layout = CollectionSupport.Layout(c.Documents, separator);
                using (EsaSuffixTree tree = CollectionSupport.Open(built.Target))
                {
                    DocumentMap map = DocumentMap.Of(tree)!;
                    values += (int)DocumentMapChecks.Compare(map, layout, $"container {c.Family}#{c.Index} separator {separator}");
                }

                File.Delete(built.Target);
                i++;
            }
        }

        Assert.That(i, Is.EqualTo(100));
        TestContext.Out.WriteLine($"S36-REPORT definition=DocumentMap stage=default-container maps={i} values={values} differences=0");
    }

    [Test]
    public void TheProductReproduces_TheGoldenVector_collection_map()
    {
        string file = Path.Combine(CorpusManifest.RepositoryRoot(), "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s31", "vectors", "collection_map.jsonl");
        using var dir = new TempDir();
        int cases = 0;
        foreach (string line in File.ReadLines(file).Skip(1))
        {
            JsonElement row = JsonDocument.Parse(line).RootElement;
            string[] docs = [.. row.GetProperty("documents").EnumerateArray().Select(x => x.GetString()!)];
            JsonElement sepElement = row.GetProperty("separator");
            char? separator = sepElement.ValueKind == JsonValueKind.Null ? null : sepElement.GetString()![0];
            if (docs.Length == 0) continue; // a collection of no document has no record table
            if (docs.Any(d => d.Any(char.IsLower))) continue; // the fold would change them: the vectors use upper-case letters, this is a guard
            var built = CollectionSupport.Build(dir, docs, separator, tag: $"v{cases}");
            using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
            DocumentMap map = DocumentMap.Of(tree)!;
            long[] starts = [.. row.GetProperty("starts").EnumerateArray().Select(x => x.GetInt64())];
            Assert.That(Enumerable.Range(0, docs.Length).Select(k => map.Start(k)).ToArray(), Is.EqualTo(starts), row.GetProperty("id").GetString());
            JsonElement[] expected = [.. row.GetProperty("document_of").EnumerateArray()];
            for (int p = 0; p < expected.Length; p++)
            {
                long d = map.DocumentOf(p, out long o);
                if (expected[p].ValueKind == JsonValueKind.Null) Assert.That(d, Is.EqualTo(-1), $"{row.GetProperty("id").GetString()} position {p}");
                else Assert.That((d, o), Is.EqualTo((expected[p][0].GetInt64(), expected[p][1].GetInt64())), $"{row.GetProperty("id").GetString()} position {p}");
            }

            File.Delete(built.Target);
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void APositionAtEachBorder_IsTheLastLetter_TheSeparator_TheFirstLetterOfTheNext()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["ACG", "TT", "A"], '#');
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        // ACG#TT#A : 0 1 2 | 3 sep | 4 5 | 6 sep | 7
        Assert.That((map.DocumentOf(2, out long o2), o2), Is.EqualTo((0L, 2L)), "the last letter of the first document");
        Assert.That(map.DocumentOf(3), Is.EqualTo(-1), "the separator after it: no document");
        Assert.That((map.DocumentOf(4, out long o4), o4), Is.EqualTo((1L, 0L)), "the first letter of the next");
        Assert.That(map.DocumentOf(6), Is.EqualTo(-1));
        Assert.That((map.DocumentOf(7, out long o7), o7), Is.EqualTo((2L, 0L)), "the last position of the text is the first letter of the last document");
        Assert.That(map.DocumentOf(0), Is.EqualTo(0));
        Assert.That(map.PositionOf(2, 0), Is.EqualTo(7));
    }

    [Test]
    public void AnOffsetEqualToTheLength_IsRefusedByName_AndSoIsAnyOffsetOutsideTheDocument()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["ACG", "", "T"], '#');
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        ArgumentOutOfRangeException e = Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(0, 3))!;
        Assert.That(e.ParamName, Is.EqualTo("offset"));
        Assert.That(e.Message, Does.Contain("length").Or.Contain("separator"), "the message says why");
        Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(0, 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(1, 0), "an empty document has no letter: offset 0 is its length");
        Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(2, 1));
        Assert.That(map.PositionOf(2, 0), Is.EqualTo(5));
    }

    [Test]
    public void APositionBeyondN_AndANegativeOne_AreRefusedByName()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["ACG", "T"], '#');
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        foreach (long p in new[] { -1L, 5, 6, 1000, long.MaxValue, long.MinValue, int.MaxValue + 1L })
        {
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(p))!.ParamName, Is.EqualTo("position"), $"{p}");
            Assert.Throws<ArgumentOutOfRangeException>(() => map.DocumentOf(p, out _));
        }

        Assert.That(map.DocumentOf(4), Is.EqualTo(1), "the last position of the text, n - 1");
    }

    [Test]
    public void ADocumentIndexOutOfRange_IsRefusedByName()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["AC", "T"], '#');
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        foreach (long k in new[] { -1L, 2, 3, long.MaxValue, long.MinValue })
        {
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => map.PositionOf(k, 0))!.ParamName, Is.EqualTo("document"), $"{k}");
            Assert.Throws<ArgumentOutOfRangeException>(() => map.Name(k));
            Assert.Throws<ArgumentOutOfRangeException>(() => map.Start(k));
            Assert.Throws<ArgumentOutOfRangeException>(() => map.Length(k));
        }
    }

    [Test]
    public void ADisposedTree_IsObjectDisposed_AndTheMappingIsNeverRead()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["ACGT", "TT"], '#');
        EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        Assert.That(map.DocumentOf(0), Is.EqualTo(0));
        tree.Dispose();
        Assert.Throws<ObjectDisposedException>(() => map.DocumentOf(0));
        Assert.Throws<ObjectDisposedException>(() => map.DocumentOf(0, out _));
        Assert.Throws<ObjectDisposedException>(() => map.PositionOf(0, 0));
        Assert.Throws<ObjectDisposedException>(() => map.Name(0));
        Assert.Throws<ObjectDisposedException>(() => map.Start(0));
        Assert.Throws<ObjectDisposedException>(() => map.Length(0));
        Assert.Throws<ObjectDisposedException>(() => _ = map.Count);
        Assert.Throws<ObjectDisposedException>(() => _ = map.TextLength);
        Assert.Throws<ObjectDisposedException>(() => DocumentMap.Of(tree));

        // a legacy container (no COLLECTION section to read) is refused as well
        var legacy = CollectionSupport.Build(dir, ["ACGT", "TT"], null, tag: "legacy");
        EsaSuffixTree legacyTree = CollectionSupport.Open(legacy.Target);
        legacyTree.Dispose();
        Assert.Throws<ObjectDisposedException>(() => DocumentMap.Of(legacyTree));
    }

    [Test]
    public void AnEmptyDocument_OwnsNoPosition_First_Middle_Last()
    {
        using var dir = new TempDir();
        foreach (string[] docs in new[] { new[] { "", "AC", "G" }, ["AC", "", "G"], ["AC", "G", ""], ["", "", "A"], ["A", "", ""], [""], ["", ""] })
        {
            var built = CollectionSupport.Build(dir, docs, '#', tag: string.Join("_", docs.Select(d => d.Length)) + docs.Length);
            using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
            DocumentMap map = DocumentMap.Of(tree)!;
            CollectionLayout layout = CollectionSupport.Layout(docs);
            DocumentMapChecks.Compare(map, layout, $"[{string.Join("|", docs)}]");
            for (int k = 0; k < docs.Length; k++)
            {
                if (docs[k].Length > 0) continue;
                for (long p = 0; p < map.TextLength; p++) Assert.That(map.DocumentOf(p), Is.Not.EqualTo(k), $"[{string.Join("|", docs)}]: the empty document {k} owns position {p}");
            }
        }
    }

    [Test]
    public void TheLegacyContainer_AnswersTheMapAsBefore()
    {
        // DOCMAP without COLLECTION: the separator-free layout, no separator, Length is the next start minus the start; positions all belong to a document unless the document is empty
        using var dir = new TempDir();
        string[] docs = ["AB", "", "C", "BAB"];
        var built = CollectionSupport.Build(dir, docs, null);
        Assert.That(SesaOracle.FromBytes(built.Container).Find(CollectionSupport.KindCollection), Is.Null);
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        Assert.That(map.Separator, Is.Null);
        Assert.That((map.Count, map.TextLength), Is.EqualTo((4L, 6L)));
        Assert.That(Enumerable.Range(0, 4).Select(k => (map.Start(k), map.Length(k))).ToArray(), Is.EqualTo(new[] { (0L, 2L), (2L, 0L), (2L, 1L), (3L, 3L) }));
        Assert.That(Enumerable.Range(0, 6).Select(p => map.DocumentOf(p)).ToArray(), Is.EqualTo(new long[] { 0, 0, 2, 3, 3, 3 }));
        DocumentMapChecks.Compare(map, CollectionSupport.Layout(docs, null), "legacy");
        // and the S2 reader's own reading of the table, unchanged
        using var file = SesaFile.Open(built.Target, new EsaOpenOptions { Validation = EsaValidationLevel.Structure });
        DocMapReader reader = DocMapReader.Open(file)!;
        Assert.That(Enumerable.Range(0, 4).Select(k => reader.Length(k)).ToArray(), Is.EqualTo(new long[] { 2, 0, 1, 3 }));
    }

    [Test]
    public void ATreeWithoutARecordTable_HasNoMap()
    {
        using var dir = new TempDir();
        var built = CollectionSupport.Build(dir, ["AC", "GT"], null, table: false);
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        Assert.That(DocumentMap.Of(tree), Is.Null, "a container without DOCMAP");
        using EsaSuffixTree memory = EsaSuffixTree.Build("ACGT");
        Assert.That(DocumentMap.Of(memory), Is.Null, "an in-memory tree");
        Assert.Throws<ArgumentNullException>(() => DocumentMap.Of(null!));
    }

    [Test]
    public void TheNamesOfTheRecords_AreTheNamesOfTheMap_EvenWithTheSeparatorLetterInThem()
    {
        using var dir = new TempDir();
        string[] names = ["chr#1 first", "x#", "#", "é-ü"];
        var built = CollectionSupport.Build(dir, ["AC", "GT", "A", "C"], '#', names: names, tag: "n");
        using EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        DocumentMap map = DocumentMap.Of(tree)!;
        Assert.That(Enumerable.Range(0, 4).Select(k => map.Name(k)).ToArray(), Is.EqualTo(names), "a name is not text: the separator letter in it is no reason to refuse");
    }

    [Test]
    [Explicit("Measurement of row R6 of S3.6 (DocumentOf <= 130 ns at r = 10^5): builds containers of 10^7 symbols; run with --filter FullyQualifiedName~DocumentOf_AtMost130ns_AtR100000")]
    public void DocumentOf_AtMost130ns_AtR100000()
    {
        long n = ProbeEnv.Number("S36_N", 10_000_000);
        foreach (long r in new long[] { 24, 1_000, 100_000 })
        {
            DocumentOfProbe.Run(n, r, TestContext.Out.WriteLine, out double median, out long allocated);
            Assert.That(allocated, Is.Zero, $"r = {r}: DocumentOf allocates nothing");
            if (r >= 100_000) Assert.That(median, Is.LessThanOrEqualTo(130.0), $"r = {r}: DocumentOf by binary search at most 130 ns");
        }
    }
}
