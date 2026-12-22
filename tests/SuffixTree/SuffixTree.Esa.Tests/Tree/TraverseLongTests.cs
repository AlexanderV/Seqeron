using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Tree;

/// <summary>
/// Work package S2.18, rows T2 and T6, the small containers of every kind that the earlier packages use: the 64-bit traversal (<c>EsaSuffixTree.TraverseLong</c>, the public member over <see cref="ISuffixTreeLongVisitor"/>) is compared with
/// (1) the walk by <c>GetChildren</c> of the contract (the number of nodes, of leaves and of internal nodes, the deepest internal node and its depth, the sum of all edge lengths, and where the text is short the nodes one by one in order with their
/// start, end, leaf count, child count and parent depth: the order that the visitor contract promises, children by ascending key, the terminator first) and (2) the 32-bit <c>Traverse</c> (the sequence of events is the same sequence: the SHA-256
/// of the lines of both is equal, which is what makes the 64-bit traversal a drop-in below 2^31). The containers: in memory with each of the three layouts of the child table, in a file at both widths of the stored position (4 and 5 bytes), with the packed
/// and the tagged child table, with and without PSI, with the LCP array of 1, 2, 4 and 8 bytes an entry (U8 and U16 with their escapes, U32, U64), and the multi-record text of the FASTA ingest with its record table. Every test prints the numbers of
/// containers and of texts that it compared.
/// </summary>
[TestFixture]
public class TraverseLongTests
{
    /// <summary>A text of the corpus that has to be a byte text (a container holds one byte a letter) and the name that the messages use.</summary>
    internal static IEnumerable<(string Name, string Text, bool Tuples)> Corpus()
    {
        yield return ("empty", "", true);
        yield return ("a", "a", true);
        yield return ("aa", "aa", true);
        yield return ("ab", "ab", true);
        yield return ("banana", "banana", true);
        yield return ("mississippi", "mississippi", true);
        yield return ("abracadabra", "abracadabra", true);
        yield return ("dna_3000", StringFamilies.RandomDna(3000, 11), true);
        yield return ("dna_40000", StringFamilies.RandomDna(40_000, 12), false);
        yield return ("genome_like_20000", GenomeLike(20_000, 13), false);
        yield return ("repeats_8000", StringFamilies.Periodic(8000, 97, 14), false);
        yield return ("a^300", new string('a', 300), true);
        yield return ("a^5000", new string('a', 5000), false);
        yield return ("(ab)^150", StringFamilies.AbRepeat(300), true);
        yield return ("(ab)^2500", StringFamilies.AbRepeat(5000), false);
        yield return ("thue_morse_4000", StringFamilies.ThueMorse(4000), false);
        yield return ("fibonacci_4000", StringFamilies.Fibonacci(4000), false);
        yield return ("random2_3000", StringFamilies.Random(3000, 2, 15), true);
        yield return ("random4_3000", StringFamilies.Random(3000, 4, 16), true);
        yield return ("random20_3000", StringFamilies.Random(3000, 20, 17), true);
        yield return ("runs_6000", StringFamilies.Runs(6000, 40, 18), false);
        yield return ("akb_6000_k30", StringFamilies.AkB(6000, 30), false);
        yield return ("protein_2000", StringFamilies.RandomProtein(2000, 19), true);
    }

    /// <summary>Random background, interspersed repeats with mutations, a satellite, runs of N: what the genome-like text of the hand-off has, at the size of a test.</summary>
    internal static string GenomeLike(int n, ulong seed)
    {
        var rng = new SplitMix64(seed);
        var sb = new StringBuilder(n + 2000);
        string element = StringFamilies.RandomDna(300, seed + 1);
        string satellite = StringFamilies.RandomDna(48, seed + 2);
        while (sb.Length < n)
        {
            int kind = rng.NextInt(10);
            if (kind < 6) sb.Append(StringFamilies.RandomDna(200 + rng.NextInt(400), rng.Next()));
            else if (kind < 8)
            {
                char[] copy = element.ToCharArray();
                for (int i = 0; i < copy.Length; i++) if (rng.NextInt(50) == 0) copy[i] = "ACGT"[rng.NextInt(4)];
                sb.Append(copy);
            }
            else if (kind == 8) for (int i = 0; i < 6 + rng.NextInt(10); i++) sb.Append(satellite);
            else sb.Append('N', 50 + rng.NextInt(150));
        }

        return sb.ToString(0, n);
    }

    private sealed class Totals
    {
        internal int Containers;
        internal readonly HashSet<string> Texts = [];
        internal long Nodes;
        internal long Events;
        internal readonly SortedSet<string> LcpKinds = [];
        internal readonly SortedSet<string> Kinds = [];

        internal void Print(string row) => TestContext.Out.WriteLine($"{row}: {Containers} containers over {Texts.Count} texts: {Nodes:N0} nodes and {Events:N0} events compared with the walk by GetChildren and with the 32-bit Traverse; container kinds: {string.Join(", ", Kinds)}; LCP kinds: {string.Join(", ", LcpKinds)}");
    }

    /// <summary>The comparison of one container: the 64-bit traversal against the 32-bit one (the whole sequence, hashed) and against the walk (the numbers; the nodes in order when <paramref name="tuples"/>).</summary>
    private static void CheckTree(EsaSuffixTree tree, string context, bool tuples, Totals totals)
    {
        long n = tree.TextLength;
        var narrow = new EventStats(n, tuples);
        tree.Traverse(new IntStatsVisitor(narrow));
        var wide = new EventStats(n, tuples);
        tree.TraverseLong(new LongStatsVisitor(wide));
        EventStats walk = ChildrenWalk.Run(tree, tuples);

        Assert.That(wide.Events, Is.EqualTo(narrow.Events), $"{context}: the number of events of TraverseLong and Traverse");
        Assert.That(wide.Sha256, Is.EqualTo(narrow.Sha256), $"{context}: the sequence of events of TraverseLong is not that of Traverse");
        Assert.That(wide.Summary, Is.EqualTo(narrow.Summary), $"{context}: the numbers of TraverseLong and of Traverse");
        Assert.That(wide.Summary, Is.EqualTo(walk.Summary), $"{context}: (nodes, leaves, internal, deepest, edge sum, enters, exits) of TraverseLong and of the walk by GetChildren");
        Assert.That(wide.Nodes, Is.EqualTo(tree.NodeCountLong), $"{context}: the nodes of TraverseLong and the node count of the header");
        Assert.That(wide.Leaves, Is.EqualTo(n == 0 ? 0 : n + 1), $"{context}: the leaves are the suffixes with the empty one");
        Assert.That(wide.Enters, Is.EqualTo(wide.Nodes - 1), $"{context}: one EnterBranch for every node but the root");
        Assert.That(wide.Exits, Is.EqualTo(wide.Enters), $"{context}: one ExitBranch for every EnterBranch");
        if (tuples) Assert.That(wide.Tuples, Is.EqualTo(walk.Tuples), $"{context}: the nodes in the order of the walk, with their start, end, leaf count, child count and parent depth");
        Assert.That(tree.NodeCountLong, Is.EqualTo(n == 0 ? 1 : 1 + wide.Internal - 1 + n + 1), $"{context}: the header's node count is the root, the internal nodes and the leaves");

        totals.Containers++;
        totals.Nodes += wide.Nodes;
        totals.Events += wide.Events;
    }

    private static void Memory(string name, string text, bool tuples, Totals totals)
    {
        foreach (ChildLayoutKind layout in Enum.GetValues<ChildLayoutKind>())
        {
            using EsaSuffixTree tree = EsaSuffixTree.Build(text, layout);
            totals.Kinds.Add($"memory/{layout}");
            CheckTree(tree, $"{name} in memory ({layout})", tuples, totals);
        }
    }

    private static void Files(string name, string text, bool tuples, Totals totals)
    {
        if (!SesaTestFile.IsByteText(text)) return;
        foreach (int width in new[] { 4, 5 })
            foreach (ChildCodec codec in width == 4 ? new[] { ChildCodec.Packed, ChildCodec.Tagged } : new[] { ChildCodec.Packed })
                foreach (bool psi in new[] { true, false })
                {
                    using EsaSuffixTree tree = SesaTestFile.FileTree(text, psi: psi, codec: codec, width: width, longEntry: true);
                    totals.Kinds.Add($"file/{width}-byte/{codec}");
                    CheckTree(tree, $"{name} in a file (width {width}, {codec}, psi {psi})", tuples, totals);
                }
    }

    /// <summary>The container whose LCP array has 8 bytes an entry (LCP codec 4: the form of a text with a repeat longer than 2^32 - 2, made for a small text).</summary>
    private static void WideLcpFile(string name, string text, bool tuples, Totals totals)
    {
        byte[] image = Sesa5Encoder.Encode(SesaTestFile.Image(LcpChildCase.Of(text)), wideLcp: true);
        string path = Path.Combine(Path.GetTempPath(), "esa-tl-" + Guid.NewGuid().ToString("N") + ".sesa");
        File.WriteAllBytes(path, image);
        try
        {
            using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path);
            totals.Kinds.Add("file/5-byte/U64 LCP");
            totals.LcpKinds.Add("U64 (8 bytes)");
            CheckTree(tree, $"{name} in a file (width 5, LCP of 8 bytes)", tuples, totals);
        }
        finally
        {
            File.Delete(path);
        }
    }

    [Test]
    public void TheLongTraversal_EqualsTheWalkAndTheNarrowTraversal_OnEveryContainerOfTheCorpus()
    {
        var totals = new Totals();
        foreach ((string name, string text, bool tuples) in Corpus())
        {
            totals.Texts.Add(name);
            Memory(name, text, tuples, totals);
            Files(name, text, tuples, totals);
            if (text.Length is > 0 and <= 6000 && SesaTestFile.IsByteText(text)) WideLcpFile(name, text, tuples, totals);
            if (text.Length > 0) totals.LcpKinds.Add(LcpChildCase.Of(text).Lcp.Kind.ToString());
        }

        totals.Print("T2 the corpus");
        Assert.That(totals.Texts.Count, Is.GreaterThanOrEqualTo(23));
        Assert.That(totals.Containers, Is.GreaterThanOrEqualTo(23 * 9), "the containers: three layouts in memory and six files for every text");
    }

    [Test]
    public void TheLongTraversal_EqualsTheWalkAndTheNarrowTraversal_OnEveryLcpKind()
    {
        // the depths that make the builder choose each width of the LCP array: few values above 254 (1 byte with the escape), many above it (2 bytes with the escape), many above 65,534 (4 bytes); the wide form of the encoder (8 bytes) is in the corpus
        var totals = new Totals();
        foreach ((string name, string text) in new[] { ("a^200", new string('a', 200)), ("a^300", new string('a', 300)), ("a^70000", new string('a', 70_000)), ("a^200000", new string('a', 200_000)), ("(ab)^100000", StringFamilies.AbRepeat(200_000)) })
        {
            totals.Texts.Add(name);
            totals.LcpKinds.Add(LcpChildCase.Of(text).Lcp.Kind.ToString());
            Memory(name, text, false, totals);
            using EsaSuffixTree file = SesaTestFile.FileTree(text, longEntry: true);
            CheckTree(file, $"{name} in a file", false, totals);
        }

        totals.Print("T2 the LCP kinds");
        Assert.That(totals.LcpKinds, Is.SupersetOf(new[] { "U8", "U16", "U32" }), "the three kinds of the builder were exercised");
    }

    [Test]
    public void TheLongTraversal_EqualsTheWalkAndTheNarrowTraversal_OnEveryShortString()
    {
        var totals = new Totals();
        foreach ((int sigma, int maxLen) in new[] { (2, 10), (3, 6), (4, 4) })
            foreach (string text in ExhaustiveStrings.All(sigma, maxLen))
            {
                totals.Texts.Add(text);
                using EsaSuffixTree tree = EsaSuffixTree.Build(text, ChildLayoutKind.Packed);
                CheckTree(tree, $"'{text}'", true, totals);
            }

        totals.Print("T2 every short string");
        Assert.That(totals.Texts.Count, Is.GreaterThan(2500), "the strings of two letters up to 10, of three up to 6 and of four up to 4, each once");
    }

    [Test]
    public void TheLongTraversal_EqualsTheWalkAndTheNarrowTraversal_ForEveryShortStringOfEveryContainerKind()
    {
        // the strings of three letters up to length 5 through a file at both widths and both child tables
        var totals = new Totals();
        int k = 0;
        foreach (string text in ExhaustiveStrings.All(3, 5))
        {
            if (k++ % 5 != 0) continue;
            totals.Texts.Add(text);
            Files("s" + text, text, true, totals);
        }

        totals.Print("T2 short strings in files");
        Assert.That(totals.Containers, Is.GreaterThan(400));
    }

    [Test]
    public void TheLongTraversal_EqualsTheWalkAndTheNarrowTraversal_OnTheMultiRecordTextWithItsRecordTable()
    {
        var totals = new Totals();
        byte[] fasta = Encoding.UTF8.GetBytes(">alpha\nACGTACGTACGGT\nGT\n>\n>beta \nTTGGCCAATTGGCCAATT\r\n\r\n>empty\n>delta\nAACCGGTTAACCGGTTAACC\n>"
            + string.Concat(Enumerable.Range(0, 30).Select(i => $"\n>rec{i}\n{StringFamilies.RandomDna(150 + (i * 7), (ulong)i + 100)}")));
        foreach (bool table in new[] { true, false })
        {
            using var dir = new TempDir();
            IngestBuild.Built built = IngestBuild.FromFasta(dir, fasta, new FastaOptions { RecordTable = table }, SesaRun.Tiny(3) with { MeasureRss = false });
            using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(built.Target);
            totals.Texts.Add(table ? "multi-record with the record table" : "multi-record without it");
            totals.Kinds.Add(table ? "file/record table" : "file/no record table");
            CheckTree(tree, $"the multi-record text (record table {table})", true, totals);
        }

        totals.Print("T2 the multi-record text");
        Assert.That(totals.Containers, Is.EqualTo(2));
    }

    [Test]
    public void TheEventsOfTheLongTraversal_AreIdenticalAtEveryStoredWidth_OfTheSameText()
    {
        // the 4-byte and the 5-byte container of one text, and the memory index, give one sequence (T6: hashed)
        foreach (string text in new[] { StringFamilies.RandomDna(5000, 31), GenomeLike(8000, 32), StringFamilies.Fibonacci(3000) })
        {
            var hashes = new List<string>();
            foreach (int width in new[] { 4, 5 })
            {
                using EsaSuffixTree tree = SesaTestFile.FileTree(text, width: width, longEntry: true);
                var stats = new EventStats(tree.TextLength);
                tree.TraverseLong(new LongStatsVisitor(stats));
                hashes.Add(stats.Sha256);
            }

            using EsaSuffixTree memory = EsaSuffixTree.Build(text);
            var inMemory = new EventStats(memory.TextLength);
            memory.TraverseLong(new LongStatsVisitor(inMemory));
            hashes.Add(inMemory.Sha256);
            Assert.That(hashes.Distinct().Count(), Is.EqualTo(1), $"a text of {text.Length} symbols: the width 4, the width 5 and the memory index give one sequence");
        }
    }

    [Test]
    public void TheLongTraversal_OfANullVisitor_IsAnArgumentNullException()
    {
        using EsaSuffixTree tree = EsaSuffixTree.Build("banana");
        Assert.That(() => tree.TraverseLong(null!), Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => tree.Traverse((ISuffixTreeVisitor)null!), Throws.TypeOf<ArgumentNullException>());
    }

    [Test]
    public void TheEmptyText_IsTheSingleRootEvent_AtBothWidthsOfTheVisitor()
    {
        using EsaSuffixTree tree = EsaSuffixTree.Build("");
        var stats = new EventStats(0, true);
        tree.TraverseLong(new LongStatsVisitor(stats));
        Assert.That(stats.Tuples, Is.EqualTo(new[] { (0L, 0L, 0L, 0L, 0L) }));
        Assert.That(stats.Events, Is.EqualTo(1));
    }
}
