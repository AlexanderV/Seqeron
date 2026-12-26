using System.Buffers.Binary;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>What the tests of work package S3.8 (the derived sections <c>DOCARRAY</c>, <c>DOCCOUNT</c>, <c>DOCBITS</c>) share: the kinds, the subsets, the independent decoders and encoders of the three payloads (written from the layout of the rows, nothing of the product), the containers built with and without the options, and the oracles.</summary>
internal static class DerivedKinds
{
    internal const int DocArray = 17, DocCount = 18, DocBits = 19;

    internal const CollectionSections All = CollectionSections.DocArray | CollectionSections.DocCount | CollectionSections.DocBits;

    /// <summary>The seven non-empty subsets of the three sections.</summary>
    internal static readonly CollectionSections[] Subsets = [.. Enumerable.Range(1, 7).Select(i => (CollectionSections)i)];

    internal static int KindOf(CollectionSections one) => one switch
    {
        CollectionSections.DocArray => DocArray,
        CollectionSections.DocCount => DocCount,
        CollectionSections.DocBits => DocBits,
        _ => throw new ArgumentOutOfRangeException(nameof(one)),
    };

    internal static string NameOf(int kind) => kind switch { DocArray => "DOCARRAY", DocCount => "DOCCOUNT", DocBits => "DOCBITS", _ => "kind " + kind };

    internal static IEnumerable<CollectionSections> Singles() => [CollectionSections.DocArray, CollectionSections.DocCount, CollectionSections.DocBits];
}

/// <summary>The packed numbers of <c>DOCARRAY</c> and <c>DOCCOUNT</c> by the definition of the rows: entry <c>i</c> occupies bits <c>i w .. i w + w - 1</c> of the payload, bit 0 of byte 0 first, and one zero word ends the payload.</summary>
internal static class PackedOracle
{
    internal static long Get(ReadOnlySpan<byte> payload, int width, long index)
    {
        long value = 0;
        for (int b = 0; b < width; b++)
        {
            long bit = (index * width) + b;
            if (((payload[(int)(bit >> 3)] >> (int)(bit & 7)) & 1) != 0) value |= 1L << b;
        }

        return value;
    }

    internal static byte[] Pack(IReadOnlyList<long> values, int width)
    {
        long words = ((((long)values.Count * width) + 63) / 64) + 1;
        var bytes = new byte[words * 8];
        for (int i = 0; i < values.Count; i++)
        {
            for (int b = 0; b < width; b++)
            {
                if (((values[i] >> b) & 1) == 0) continue;
                long bit = ((long)i * width) + b;
                bytes[(int)(bit >> 3)] |= (byte)(1 << (int)(bit & 7));
            }
        }

        return bytes;
    }

    /// <summary>The bits of an entry of <c>DOCARRAY</c>: the smallest w of at least 1 with 2^w >= r.</summary>
    internal static int ArrayWidth(long documents)
    {
        int w = 1;
        while ((1L << w) < documents) w++;
        return w;
    }

    /// <summary>The bits of an entry of <c>DOCCOUNT</c>: the smallest w of at least 1 with 2^w > r (the bit length of r).</summary>
    internal static int CountWidth(long documents)
    {
        int w = 1;
        while ((1L << w) <= documents) w++;
        return w;
    }
}

/// <summary>The oracles of the three sections: written from the definitions (the rank of a position among the starts, the brute-force suffix array, the count of the documents of a pattern) and from the S3.1 oracle of collections.</summary>
internal static class DerivedOracle
{
    /// <summary>The suffix array of a text with the sentinel suffix first, by sorting the suffixes with the ordinal comparison (a prefix before the longer string).</summary>
    internal static int[] SuffixArray(string text)
    {
        int[] sa = [.. Enumerable.Range(0, text.Length)];
        Array.Sort(sa, (a, b) => string.CompareOrdinal(text, a, text, b, int.MaxValue));
        return [text.Length, .. sa];
    }

    /// <summary>The number of starts at or before <paramref name="position"/>.</summary>
    internal static long Rank(CollectionLayout layout, long position)
    {
        long ones = 0;
        foreach (long start in layout.Starts) if (start <= position) ones++;
        return ones;
    }

    /// <summary>The entries of <c>DOCARRAY</c>: <c>Rank(SA[rank]) - 1</c> for every rank (a separator rank and the sentinel rank included: the document that the separator ends).</summary>
    internal static long[] DocArray(CollectionLayout layout, int[] sa) => [.. sa.Select(p => Rank(layout, p) - 1)];

    /// <summary>The words of <c>DOCBITS</c>: bit p of the vector is set when a document starts at p, positions 0 .. n + 1, in blocks of 512 bits, then the running counts (one more than the blocks).</summary>
    internal static byte[] DocBits(CollectionLayout layout)
    {
        long n = layout.Text.Length;
        long blocks = (n + 2 + 511) / 512;
        var bytes = new byte[(blocks * 64) + (4 * (blocks + 1))];
        foreach (long start in layout.Starts) bytes[(int)(start >> 3)] |= (byte)(1 << (int)(start & 7));
        uint ones = 0;
        for (long b = 0; b < blocks; b++)
        {
            BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan((int)((blocks * 64) + (4 * b))), ones);
            for (int i = 0; i < 64; i++) ones += (uint)System.Numerics.BitOperations.PopCount(bytes[(int)((b * 64) + i)]);
        }

        BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan((int)((blocks * 64) + (4 * blocks))), ones);
        return bytes;
    }

    /// <summary>The numbers of distinct documents that the definition gives for the forward occurrences of a pattern: the oracle's listing.</summary>
    internal static int CountOf(CollectionLayout layout, string pattern, int kind, StrandMode mode) =>
        CollectionsByDefinition.CountDocuments(layout, pattern, CollectionChecks.OracleMode(mode), CollectionAlphabets.OracleOf(kind));
}

/// <summary>The containers of the package: built with and without the options by the head's builder, read back by the independent oracle of the file format.</summary>
internal static class DerivedBuild
{
    /// <summary>The container of the documents with the sections of <paramref name="kinds"/> (none: the container of the S3.7 head).</summary>
    internal static IngestBuild.Built Of(TempDir dir, IReadOnlyList<string> docs, char? separator, CollectionSections kinds, int v = 3, string tag = "", bool psi = true)
        => IngestBuild.FromFasta(dir, CollectionSupport.Fasta(docs), CollectionSupport.Options(separator), SesaRun.Tiny(v, 1, psi) with { DerivedSections = kinds }, tag);

    /// <summary>The same container opened at a level.</summary>
    internal static EsaSuffixTree Open(string path, EsaValidationLevel level = EsaValidationLevel.Structure) => CollectionSupport.Open(path, level);

    /// <summary>Compares the three sections of a container image with the oracles: every entry of <c>DOCARRAY</c>, the whole of <c>DOCBITS</c>, the entries of <c>DOCCOUNT</c> against the on-demand pass of S3.7 (the stored counts) read from a tree of the container. Returns the number of values compared.</summary>
    internal static long CompareSections(byte[] image, CollectionLayout layout, int[] sa, CollectionSections kinds, string label)
    {
        SesaOracle o = SesaOracle.FromBytes(image);
        long n = layout.Text.Length, r = layout.Count, compared = 0;
        Assert.That(o.VersionMinor, Is.EqualTo(2), label + ": format 1.2");
        if ((kinds & CollectionSections.DocArray) != 0)
        {
            OracleSection s = o.Get(DerivedKinds.DocArray);
            byte[] payload = o.Payload(s);
            int w = PackedOracle.ArrayWidth(r);
            Assert.That((s.Flags, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Length), Is.EqualTo((2, n + 1, 0, 1, (long)w, r, ((((n + 1) * w) + 63) / 64 * 8) + 8)), label + ": the DOCARRAY entry");
            long[] expected = DerivedOracle.DocArray(layout, sa);
            for (int rank = 0; rank <= n; rank++) Assert.That(PackedOracle.Get(payload, w, rank), Is.EqualTo(expected[rank]), $"{label}: DOCARRAY[{rank}]");
            compared += n + 1;
        }

        if ((kinds & CollectionSections.DocBits) != 0)
        {
            OracleSection s = o.Get(DerivedKinds.DocBits);
            byte[] expected = DerivedOracle.DocBits(layout);
            Assert.That(o.Payload(s), Is.EqualTo(expected), label + ": the DOCBITS payload");
            Assert.That((s.Flags, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Length), Is.EqualTo((2, r, 0, 1, 512L, 0L, (long)expected.Length)), label + ": the DOCBITS entry");
            compared += expected.Length;
        }

        if ((kinds & CollectionSections.DocCount) != 0)
        {
            OracleSection s = o.Get(DerivedKinds.DocCount);
            byte[] payload = o.Payload(s);
            int w = PackedOracle.CountWidth(r);
            Assert.That((s.Flags, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Length), Is.EqualTo((2, n + 1, 0, 1, (long)w, r, ((((n + 1) * w) + 63) / 64 * 8) + 8)), label + ": the DOCCOUNT entry");
            long[] stored = OnDemandCounts(layout, n);
            for (int i = 0; i <= n; i++) Assert.That(PackedOracle.Get(payload, w, i), Is.EqualTo(stored[i]), $"{label}: DOCCOUNT[{i}]");
            compared += n + 1;
        }

        return compared;
    }

    /// <summary>The stored counts of the on-demand pass of S3.7 (the first l-index of each interval) of the collection, entries 0 .. n: the same code that <see cref="CollectionIndex.PrepareCounting"/> runs, over an in-memory tree of the separated text.</summary>
    internal static long[] OnDemandCounts(CollectionLayout layout, long n)
    {
        using MemoryCollection mc = MemoryCollection.Of(layout.Documents, layout.Separator);
        DocumentMap map = mc.Index.Documents;
        var counts = new PackedCounts(n + 2, PackedCounts.BitsFor(layout.Count));
        var sink = new StoreAll(counts);
        ColourPass.Run(mc.Tree.Index, layout.Count, new StartsBitVector(map, n), 1 << 20, ref sink);
        return [.. Enumerable.Range(0, (int)n + 1).Select(i => counts.Get(i))];
    }

    private readonly struct StoreAll(PackedCounts counts) : IColourSink
    {
        public void Interval(long first, long lb, long ell, long parentEll, long count) => counts.Set(first, count);
    }
}

/// <summary>A collection over an in-memory tree and the in-memory record table, with the three sections made by the passes of the product into pinned memory and attached to the map and the index: the comparison of 10^5 collections needs no container.</summary>
internal sealed unsafe class MemoryDerived : IDisposable
{
    private readonly nint _records;
    private readonly byte[]?[] _payloads;

    private MemoryDerived(CollectionLayout layout, EsaSuffixTree tree, nint records, byte[]?[] payloads, DocumentMap map, CollectionIndex index)
    {
        Layout = layout;
        Tree = tree;
        _records = records;
        _payloads = payloads;
        Map = map;
        Index = index;
    }

    internal CollectionLayout Layout { get; }

    internal EsaSuffixTree Tree { get; }

    internal DocumentMap Map { get; }

    internal CollectionIndex Index { get; }

    internal byte[]? ArrayPayload => _payloads[0];

    internal byte[]? CountPayload => _payloads[1];

    internal byte[]? BitsPayload => _payloads[2];

    internal static MemoryDerived Of(IReadOnlyList<string> documents, char separator, CollectionSections kinds)
    {
        CollectionLayout layout = CollectionsByDefinition.Build(documents, separator);
        EsaSuffixTree tree = EsaSuffixTree.Build(layout.Text);
        long n = layout.Text.Length, r = layout.Count;
        var records = new List<FastaRecord>();
        for (int k = 0; k < layout.Count; k++) records.Add(new FastaRecord(System.Text.Encoding.UTF8.GetBytes("d" + k), layout.Starts[k], layout.Lengths[k]));
        byte[] table = DocMapOracle.Encode(records);
        nint block = Marshal.AllocHGlobal(table.Length + 16);
        table.CopyTo(new Span<byte>((void*)block, table.Length));
        var entry = new SesaSection(14, SesaFormat.FlagHasCrc, 0, table.Length, records.Count, 4, 1, records.Sum(x => (long)x.Name.Length), 0, 0);
        var reader = DocMapReader.Create((byte*)block, entry, n, 4);
        var plain = new DocumentMap(tree, reader, separator);
        var payloads = new byte[]?[3];
        DocArrayView? array = null;
        DocCountView? count = null;
        DocBitsView? bits = null;
        if ((kinds & CollectionSections.DocArray) != 0)
        {
            payloads[0] = GC.AllocateArray<byte>((int)DerivedLayout.ArrayLength(n, r), pinned: true);
            fixed (byte* p = payloads[0]) DerivedPasses.DocArray(tree, plain, p, default);
            array = new DocArrayView((byte*)Unsafe.AsPointer(ref payloads[0]![0]), n + 1, r);
        }

        if ((kinds & CollectionSections.DocCount) != 0)
        {
            payloads[1] = GC.AllocateArray<byte>((int)DerivedLayout.CountLength(n, r), pinned: true);
            fixed (byte* p = payloads[1]) DerivedPasses.DocCount(tree, plain, p, 1 << 20, default);
            count = new DocCountView((byte*)Unsafe.AsPointer(ref payloads[1]![0]), n + 1, r);
        }

        if ((kinds & CollectionSections.DocBits) != 0)
        {
            payloads[2] = GC.AllocateArray<byte>((int)DerivedLayout.BitsLength(n), pinned: true);
            fixed (byte* p = payloads[2]) DerivedPasses.DocBits(plain, n, p);
            bits = new DocBitsView((byte*)Unsafe.AsPointer(ref payloads[2]![0]), n, r);
        }

        var map = new DocumentMap(tree, reader, separator, bits);
        var index = new CollectionIndex(tree, map, CollectionIndex.DefaultCountingBudgetBytes, new DerivedViews(array, count, bits));
        return new MemoryDerived(layout, tree, block, payloads, map, index);
    }

    public void Dispose()
    {
        Tree.Dispose();
        Marshal.FreeHGlobal(_records);
    }
}

/// <summary>The cases of the package: the streams of S3.1 with the separator rotating through the letters of the complement table and symbols outside it, and the shapes that the widths and the blocks of the structures depend on.</summary>
internal static class DerivedCases
{
    /// <summary>The documents of a stream case, converted to one of the three alphabets and without the separator letter.</summary>
    internal static IEnumerable<(string[] Docs, char Separator, int Kind, string[] Patterns, long Index)> Stream(ulong seed, int count, string? palette = null, int maxLength = 60)
    {
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, count, maxLength))
        {
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            char sep = CollectionStreams.SeparatorOf(c.Index, palette);
            string[] docs = CollectionStreams.Sanitize(CollectionAlphabets.Convert(c.Documents, kind, c.Index), sep);
            string[] patterns = [.. CollectionAlphabets.Convert(c.Patterns, kind, c.Index), .. CollectionStreams.ExtraPatterns(docs, kind), .. CollectionStreams.SeparatorPatterns(docs, sep, kind)];
            yield return (docs, sep, kind, patterns, c.Index);
        }
    }

    /// <summary>Collections of exactly <paramref name="r"/> documents of a few letters each (a document of 0, 1, 2 letters in turn): the widths of the two packed sections change at r = 2^k - 1, 2^k and 2^k + 1.</summary>
    internal static string[] OfCount(int r, int variant = 0) => [.. Enumerable.Range(0, r).Select(k => ((k + variant) % 5) switch { 0 => string.Empty, 1 => "A", 2 => "AC", 3 => "ACG", _ => "CGT" })];

    /// <summary>One document of exactly <paramref name="length"/> letters (the text is that long: the words of 64 bits and the blocks of 512 of the rank structures end or begin here), the letters of a tandem repeat of 3.</summary>
    internal static string[] OfLength(int length) => [string.Concat(Enumerable.Repeat("ACG", (length / 3) + 1))[..length]];

    /// <summary>Documents that sum to a text of exactly <paramref name="textLength"/> letters with the separators in it (two documents).</summary>
    internal static string[] OfTextLength(int textLength)
    {
        int first = Math.Max(0, (textLength - 1) / 2), second = Math.Max(0, textLength - 1 - first);
        return [new string('A', first), string.Concat(Enumerable.Repeat("CG", (second / 2) + 1))[..second]];
    }

    /// <summary>The shapes of the lesson of the S3.6 verification: no letters at all, one letter, all letters equal, tandem repeats, long runs, empty documents in every place.</summary>
    internal static IEnumerable<(string Name, string[] Docs)> Shapes()
    {
        yield return ("one empty document", [string.Empty]);
        yield return ("two empty documents", [string.Empty, string.Empty]);
        yield return ("three empty documents", [string.Empty, string.Empty, string.Empty]);
        yield return ("one letter", ["A"]);
        yield return ("one letter, two documents", ["A", "A"]);
        yield return ("all letters equal", ["AAAA", "AAAA", "AAA", "A"]);
        yield return ("a long run", [new string('A', 300), new string('A', 70)]);
        yield return ("a tandem repeat", [string.Concat(Enumerable.Repeat("ACG", 90)), string.Concat(Enumerable.Repeat("ACG", 20))]);
        yield return ("empty first", [string.Empty, "ACGT", "AC"]);
        yield return ("empty middle", ["ACGT", string.Empty, "AC"]);
        yield return ("empty last", ["ACGT", "AC", string.Empty]);
        yield return ("the known four", ["AB", string.Empty, "C", "BAB"]);
        yield return ("identical documents", ["ACGTACGT", "ACGTACGT", "ACGTACGT"]);
    }
}

/// <summary>The comparison of two indexes over the same collection, one with sections and one without: every answer must be identical, the order of a listing included.</summary>
internal static class DerivedCompare
{
    private static (string? Refusal, T Value) Try<T>(Func<T> call)
    {
        try
        {
            return (null, call());
        }
        catch (Exception e) when (e is ArgumentException or NotSupportedException or InvalidDataException)
        {
            return (e.GetType().Name + ":" + (e as ArgumentException)?.ParamName, default!);
        }
    }

    /// <summary>The documents of a pattern in the order of the listing, by pages of <paramref name="page"/>.</summary>
    internal static List<long> ListAll(CollectionIndex index, string pattern, StrandMode mode, StrandAlphabet alphabet, int page)
    {
        var all = new List<long>();
        var buffer = new long[page];
        long skip = 0;
        while (true)
        {
            int got = index.ListDocuments(pattern, mode, alphabet, skip, buffer);
            all.AddRange(buffer.AsSpan(0, got));
            skip += got;
            if (got < buffer.Length) break;
        }

        return all;
    }

    /// <summary>Count, locate (pages of 3), the listing (pages of 1, 4 and 7) and the count of the documents of every pattern on the three modes of <paramref name="with"/> against <paramref name="without"/>.</summary>
    internal static void SameAnswers(Tally tally, CollectionIndex with, CollectionIndex without, IEnumerable<string> patterns, int kind, string where)
    {
        StrandAlphabet pa = CollectionAlphabets.ProductOf(kind);
        foreach (string pattern in patterns)
        {
            foreach (StrandMode mode in CollectionChecks.Modes)
            {
                tally.Count(0, 1, 1);
                (string? ra, long ca) = Try(() => with.LongCount(pattern, mode, pa));
                (string? rb, long cb) = Try(() => without.LongCount(pattern, mode, pa));
                if (ra != rb)
                {
                    tally.Differ($"{where} '{pattern}' {mode}: refused {ra} with the sections, {rb} without");
                    continue;
                }

                if (ra is not null) continue;
                if (ca != cb) tally.Differ($"{where} '{pattern}' {mode}: count {ca} with the sections, {cb} without");
                if (CollectionChecks.DiffHits(CollectionChecks.LocateAll(with, pattern, mode, pa, 3), CollectionChecks.LocateAll(without, pattern, mode, pa, 3)) is { } hits) tally.Differ($"{where} '{pattern}' {mode}: locate {hits}");
                List<long> expected = ListAll(without, pattern, mode, pa, 5);
                foreach (int page in new[] { 1, 4, 7 })
                {
                    if (!ListAll(with, pattern, mode, pa, page).SequenceEqual(expected)) tally.Differ($"{where} '{pattern}' {mode}: the listing by pages of {page} differs from the listing without the sections");
                }

                long da = with.CountDocuments(pattern, mode, pa), db = without.CountDocuments(pattern, mode, pa);
                if (da != db || da != expected.Count) tally.Differ($"{where} '{pattern}' {mode}: CountDocuments {da} with the sections, {db} without, the listing has {expected.Count}");
                tally.Count(0, 0, 4 + expected.Count);
            }
        }
    }

    /// <summary>The maps of two indexes: the numbers, every start and length, and the document and the offset of every position (at most <paramref name="limit"/> positions, evenly spread, the first and the last included).</summary>
    internal static void SameMaps(Tally tally, DocumentMap with, DocumentMap without, string where, int limit = 4000)
    {
        tally.Count(0, 0, 3);
        if ((with.Count, with.TextLength, with.Separator) != (without.Count, without.TextLength, without.Separator)) tally.Differ($"{where}: the numbers of the maps differ");
        for (long k = 0; k < without.Count; k++)
        {
            if ((with.Start(k), with.Length(k)) != (without.Start(k), without.Length(k))) tally.Differ($"{where}: document {k} differs");
        }

        long n = without.TextLength;
        long step = Math.Max(1, n / limit);
        for (long p = 0; p < n; p += step)
        {
            long da = with.DocumentOf(p, out long oa), db = without.DocumentOf(p, out long ob);
            tally.Count(0, 0, 2);
            if ((da, oa) != (db, ob) || with.DocumentOf(p) != db) tally.Differ($"{where}: position {p}: ({da}, {oa}) with the sections, ({db}, {ob}) without");
        }

        if (n > 0 && with.DocumentOf(n - 1) != without.DocumentOf(n - 1)) tally.Differ($"{where}: the last position differs");
    }
}
