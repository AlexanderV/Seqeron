using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Tree;

/// <summary>
/// Work package S2.18, rows T7, T14 and T15: what the 64-bit traversal does when something goes wrong, against what the 32-bit <c>Traverse</c> does. (a) A visitor that throws (at the first, a middle and the last event): the exception reaches the caller
/// as the very object that was thrown, no event follows it, the tree can be traversed again and disposed at once. (b) A cancellation (the visitor throws <see cref="OperationCanceledException"/>: neither member takes a token): the same. (c) A container that is
/// cut short is refused at the opening, a disposed tree is <see cref="ObjectDisposedException"/>. (d) The damages of the child table, the LCP array and the suffix array: for every byte of the three sections of a small container, set to a few values, the
/// two traversals are run and their outcomes are put in a table (refused by both, accepted by both, refused by one only), which is printed; a refusal is an <see cref="InvalidDataException"/> in time; what was reported before a refusal is a prefix of what the clean
/// tree reports. (e) The stack: the frames of the walk (T14) and the permutation check of the suffix array (T15).
/// </summary>
[TestFixture]
public class TraverseLongOutcomeTests
{
    private const string Mississippi = "mississippi";

    private static byte[] Sealed(string text, Action<byte[], SesaOracle> damage)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(text));
        damage(image, SesaOracle.FromBytes(image));
        SesaTestFile.Reseal(image);
        return image;
    }

    private static void SetI32(byte[] image, long offset, int value) => BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan((int)offset), value);

    private static T WithTimeout<T>(Func<T> work, int seconds)
    {
        var task = Task.Run(work);
        try
        {
            if (!task.Wait(TimeSpan.FromSeconds(seconds))) Assert.Fail($"no answer in {seconds} s: the walk hangs");
        }
        catch (AggregateException e) when (e.InnerException is not null)
        {
            System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(e.InnerException).Throw();
        }

        return task.Result;
    }

    // ------------------------------------------------------------------------------------------------ (a) a visitor that throws

    private static long FullEvents(EsaSuffixTree tree)
    {
        var stats = new EventStats(tree.TextLength);
        tree.TraverseLong(new LongStatsVisitor(stats));
        return stats.Events;
    }

    [Test]
    public void AVisitorThatThrows_ReachesTheCaller_AsTheSameObject_AndNoEventFollows_AtBothWidths([Values(false, true)] bool inFile, [Values(1, 2, 3, 40, -1)] int at)
    {
        string text = StringFamilies.RandomDna(400, 5);
        using EsaSuffixTree tree = inFile ? SesaTestFile.FileTree(text, longEntry: true) : EsaSuffixTree.Build(text);
        long events = FullEvents(tree);
        long k = at == -1 ? events : at;
        var error = new InvalidOperationException("the visitor says no");

        var narrow = new ThrowingVisitor(k, error);
        Assert.That(() => tree.Traverse((ISuffixTreeVisitor)narrow), Throws.Exception.SameAs(error));
        var wide = new ThrowingVisitor(k, error);
        Assert.That(() => tree.TraverseLong(wide), Throws.Exception.SameAs(error));
        Assert.That(wide.Delivered, Is.EqualTo(narrow.Delivered), "the events delivered up to the exception, the throwing one included");
        Assert.That(wide.Delivered, Is.EqualTo(k), "no event after the exception");

        // the tree is usable again and the whole sequence is there
        Assert.That(FullEvents(tree), Is.EqualTo(events));
        Assert.That(() => tree.Dispose(), Throws.Nothing, "the read scope was released: the tree disposes at once");
        Assert.That(() => tree.TraverseLong(new LongStatsVisitor(new EventStats(1))), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => tree.Traverse(new IntStatsVisitor(new EventStats(1))), Throws.TypeOf<ObjectDisposedException>());
    }

    // ------------------------------------------------------------------------------------------------ (b) a cancellation

    [Test]
    public void ACancellationOfTheVisitor_IsPropagatedAsSuch_AndTheTreeStaysUsable([Values(false, true)] bool inFile)
    {
        string text = StringFamilies.RandomDna(300, 6);
        using EsaSuffixTree tree = inFile ? SesaTestFile.FileTree(text, longEntry: true) : EsaSuffixTree.Build(text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        var canceled = new OperationCanceledException(cts.Token);
        var narrow = new ThrowingVisitor(25, canceled);
        var e32 = Assert.Throws<OperationCanceledException>(() => tree.Traverse((ISuffixTreeVisitor)narrow));
        var wide = new ThrowingVisitor(25, canceled);
        var e64 = Assert.Throws<OperationCanceledException>(() => tree.TraverseLong(wide));
        Assert.That(e64, Is.SameAs(e32));
        Assert.That(e64!.CancellationToken, Is.EqualTo(cts.Token));
        Assert.That(wide.Delivered, Is.EqualTo(narrow.Delivered));
        Assert.That(FullEvents(tree), Is.GreaterThan(25));
    }

    // ------------------------------------------------------------------------------------------------ (c) a container cut short

    [Test]
    public void AContainerCutShort_IsRefusedAtTheOpening_ByBothEntries()
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(StringFamilies.RandomDna(2000, 9)));
        int sa = (int)SesaTestFile.Section(image, SesaFormat.KindSa).Offset;
        int refused = 0;
        foreach (int length in new[] { 0, 1, 100, 4095, 4096, sa + 100, image.Length / 2, image.Length - 1 })
        {
            using var dir = new TempDir();
            string path = dir.File("cut.sesa");
            File.WriteAllBytes(path, image.AsSpan(0, length).ToArray());
            Assert.That(() => SuffixIndexFactory.OpenIndex(path), Throws.TypeOf<InvalidDataException>(), $"cut at {length}: a refusal at the opening (never a traversal)");
            Assert.That(() => EsaSuffixTreeFactory.Open(path), Throws.TypeOf<InvalidDataException>(), $"cut at {length}: the 32-bit entry refuses it as well");
            refused++;
        }

        TestContext.Out.WriteLine($"T7 (c): {refused} cuts of a container, every one refused at the opening before any traversal");
    }

    // ------------------------------------------------------------------------------------------------ (d) damage

    /// <summary>One damage: what it is and the bytes that it makes of a clean image.</summary>
    private sealed record Damage(string Name, byte[] Image);

    private static (string Kind, long Events, List<string> Prefix) Outcome32(EsaSuffixTree tree)
    {
        var recorder = new TraverseRecorder();
        try
        {
            WithTimeout(() => { tree.Traverse(recorder); return 0; }, 20);
            return ("accepted", recorder.Events.Count, recorder.Events);
        }
        catch (InvalidDataException)
        {
            return ("refused", recorder.Events.Count, recorder.Events);
        }
    }

    private static (string Kind, long Events, List<string> Prefix) Outcome64(EsaSuffixTree tree)
    {
        var recorder = new LongRecorder();
        try
        {
            WithTimeout(() => { tree.TraverseLong(recorder); return 0; }, 20);
            return ("accepted", recorder.Events.Count, recorder.Events);
        }
        catch (InvalidDataException)
        {
            return ("refused", recorder.Events.Count, recorder.Events);
        }
    }

    private sealed class LongRecorder : ISuffixTreeLongVisitor
    {
        internal List<string> Events { get; } = [];

        public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => Events.Add($"N {startIndex} {endIndex} {leafCount} {childCount} {depth}");

        public void EnterBranch(int key) => Events.Add($"E {key}");

        public void ExitBranch() => Events.Add("X");
    }

    private static IEnumerable<(string Name, byte[] Image)> Damages(string text)
    {
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text));
        foreach (int kind in new[] { SesaFormat.KindLcp, SesaFormat.KindChild, SesaFormat.KindSa })
        {
            OracleSection section = SesaTestFile.Section(clean, kind);
            string name = kind == SesaFormat.KindLcp ? "lcp" : kind == SesaFormat.KindChild ? "child" : "sa";
            for (long b = 0; b < section.Length; b++)
                foreach (byte value in new byte[] { 0, 1, 2, 3, 7, 10, 11, 12, 200, 255 })
                {
                    if (clean[section.Offset + b] == value) continue;
                    byte[] image = (byte[])clean.Clone();
                    image[section.Offset + b] = value;
                    SesaTestFile.Reseal(image);
                    yield return ($"{name}[{b}] = {value}", image);
                }
        }
    }

    [Test]
    public void EveryDamageOfTheThreeSections_IsAnswered_ByTheTwoTraversals_AlikeInTheClassOfTheOutcome()
    {
        int total = 0, both = 0, accepted = 0, only32 = 0, only64 = 0, differentEvents = 0;
        var only32List = new List<string>();
        var only64List = new List<string>();
        foreach ((string name, byte[] image) in Damages(Mississippi))
        {
            using var dir = new TempDir();
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
            var (k32, _, events32) = Outcome32(tree);
            var (k64, _, events64) = Outcome64(tree);
            total++;
            if (k32 == "refused" && k64 == "refused") both++;
            else if (k32 == "accepted" && k64 == "accepted")
            {
                accepted++;
                if (!events32.SequenceEqual(events64)) differentEvents++;
            }
            else if (k32 == "refused")
            {
                only32++;
                only32List.Add(name);
            }
            else
            {
                only64++;
                only64List.Add(name);
            }

        }

        TestContext.Out.WriteLine($"T7 (d)/(e): {total} damages of the LCP array, the child table and the suffix array of a container of 11 symbols: refused by both {both}, accepted by both {accepted} ({differentEvents} with other events), refused by the 32-bit traversal only {only32}, by the 64-bit one only {only64}");
        TestContext.Out.WriteLine("refused by the 32-bit traversal only: " + string.Join("; ", only32List.Take(40)));
        TestContext.Out.WriteLine("refused by the 64-bit traversal only: " + string.Join("; ", only64List.Take(40)));
        Assert.That(only32, Is.Zero, "every damage that the 32-bit walk refuses is refused by the 64-bit walk: " + string.Join("; ", only32List.Take(20)));
        Assert.That(only64, Is.Zero, "no damage is refused by the 64-bit walk and accepted by the 32-bit one: " + string.Join("; ", only64List.Take(20)));
        Assert.That(both, Is.GreaterThan(100), "the table has refusals to compare");
    }

    [Test]
    public void TheDamagesOfTheReaderIsolationTests_AreRefused_InTime_AndWhatWasReportedIsAPrefixOfTheCleanSequence()
    {
        using var clean = SesaTestFile.FileTree(Mississippi, longEntry: true);
        var cleanEvents = new LongRecorder();
        clean.TraverseLong(cleanEvents);
        var damages = new (string Name, byte[] Image)[]
        {
            // 'si' = [8, 9] is made as deep as its parent 's' by LCP[9] = 1; and deeper than the text by 200
            ("a child as deep as its parent", Sealed(Mississippi, (img, o) => img[o.Get(SesaFormat.KindLcp).Offset + 9] = 1)),
            ("a child deeper than the text", Sealed(Mississippi, (img, o) => img[o.Get(SesaFormat.KindLcp).Offset + 9] = 200)),
            ("the first l-index of the root outside the text", Sealed(Mississippi, (img, o) => SetI32(img, o.Get(SesaFormat.KindChild).Offset, 11 + 3))),
            ("the first l-index of 'i' outside its interval", Sealed(Mississippi, (img, o) => SetI32(img, o.Get(SesaFormat.KindChild).Offset + (4 * 4), 9))),
            ("a suffix array entry above n", Sealed(Mississippi, (img, o) => SetI32(img, o.Get(SesaFormat.KindSa).Offset + (4 * 5), 40))),
        };
        foreach ((string name, byte[] image) in damages)
        {
            using var dir = new TempDir();
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
            var narrow = new TraverseRecorder();
            Exception? e32 = WithTimeout(() => Assert.Catch(() => tree.Traverse(narrow)), 10);
            var wide = new LongRecorder();
            Exception? e64 = WithTimeout(() => Assert.Catch(() => tree.TraverseLong(wide)), 10);
            Assert.That(e32, Is.TypeOf<InvalidDataException>(), name + ": the 32-bit walk refuses it");
            Assert.That(e64, Is.TypeOf<InvalidDataException>(), name + ": the 64-bit walk refuses it as well");
            // what was reported before the refusal is what the clean walk reports first, but for the last event: the branch that was entered and then refused (a damaged leaf reports the key of its damaged position)
            if (wide.Events.Count == 0) continue; // a damaged root is found before the root is reported (ARootWhoseFirstLIndexIsOutsideTheText_...)
            Assert.That(wide.Events[^1], Does.StartWith("E"), name + ": the last thing reported is the branch that the walk then refused");
            Assert.That(wide.Events.Take(wide.Events.Count - 1), Is.EqualTo(cleanEvents.Events.Take(wide.Events.Count - 1)), name + ": what was reported before the refusal is what the clean walk reports first");
        }
    }

    [Test]
    public void ARootWhoseFirstLIndexIsOutsideTheText_IsRefused_BeforeTheWalkReportsAnything()
    {
        byte[] image = Sealed(Mississippi, (img, o) => SetI32(img, o.Get(SesaFormat.KindChild).Offset, 11 + 3));
        using var dir = new TempDir();
        using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
        var visitor = new LongRecorder();
        Exception? e = WithTimeout(() => Assert.Catch(() => tree.TraverseLong(visitor)), 10);
        Assert.That(e, Is.TypeOf<InvalidDataException>());
        Assert.That(visitor.Events, Is.Empty, "a damaged root is found before the root node is reported");
    }

    // ------------------------------------------------------------------------------------------------ (e) the permutation check of the suffix array (T15)

    [Test]
    public void ASuffixArrayThatNamesAPositionTwice_IsRefused_AtTheEndOfTheWalk_AndAPositionAboveNAtItsLeaf()
    {
        string text = StringFamilies.RandomDna(60, 3);
        byte[] clean = SesaTestFile.Image(LcpChildCase.Of(text));
        long sa = SesaTestFile.Section(clean, SesaFormat.KindSa).Offset;
        int n = text.Length;
        int Entry(int rank) => BinaryPrimitives.ReadInt32LittleEndian(clean.AsSpan((int)sa + (4 * rank)));

        // (1) one entry replaced by the position that another rank already holds: still inside the text, no longer a permutation
        byte[] twice = (byte[])clean.Clone();
        SetI32(twice, sa + (4 * 10), Entry(11));
        SesaTestFile.Reseal(twice);
        // (2) two entries exchanged: still a permutation (the array is out of order, a damage that the sums cannot see and the 32-bit walk does not either)
        byte[] swapped = (byte[])clean.Clone();
        SetI32(swapped, sa + (4 * 20), Entry(21));
        SetI32(swapped, sa + (4 * 21), Entry(20));
        SesaTestFile.Reseal(swapped);
        // (3) a position above n
        byte[] above = (byte[])clean.Clone();
        SetI32(above, sa + (4 * 30), n + 5);
        SesaTestFile.Reseal(above);

        // (4) two entries moved towards each other by one (x + 1 and y - 1): the sum of the positions is the sum of a permutation, only the sum of the squares tells (the second check of the walk)
        int i1 = 40, j1 = 41;
        while (Math.Abs(Entry(i1) - Entry(j1)) < 3) j1++;
        (int lowRank, int highRank) = Entry(i1) < Entry(j1) ? (i1, j1) : (j1, i1);
        byte[] closer = (byte[])clean.Clone();
        SetI32(closer, sa + (4 * lowRank), Entry(lowRank) + 1);
        SetI32(closer, sa + (4 * highRank), Entry(highRank) - 1);
        SesaTestFile.Reseal(closer);

        // (5) the position n + 1: just above the text (the check at the leaf is at n, not at n + 1)
        byte[] justAbove = (byte[])clean.Clone();
        SetI32(justAbove, sa + (4 * 35), n + 1);
        SesaTestFile.Reseal(justAbove);
        // (6) the positions 1 and 7 both become 5: the sum of the squares is that of a permutation (1 + 49 = 25 + 25), the sum is not
        int rankOf1 = Enumerable.Range(0, n + 1).First(r => Entry(r) == 1), rankOf7 = Enumerable.Range(0, n + 1).First(r => Entry(r) == 7);
        byte[] squaresKept = (byte[])clean.Clone();
        SetI32(squaresKept, sa + (4 * rankOf1), 5);
        SetI32(squaresKept, sa + (4 * rankOf7), 5);
        SesaTestFile.Reseal(squaresKept);

        long fullEvents;
        using (EsaSuffixTree cleanTree = SesaTestFile.FileTree(text, longEntry: true)) fullEvents = FullEvents(cleanTree);
        var table = new List<string>();
        foreach ((string name, byte[] image, bool refuses) in new[] { ("a repeated position", twice, true), ("two entries exchanged", swapped, false), ("a position above n", above, true), ("two entries moved towards each other (the same sum)", closer, true), ("the position n + 1", justAbove, true), ("two positions that keep the squares and not the sum", squaresKept, true) })
        {
            using var dir = new TempDir();
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
            var (k32, c32, _) = Outcome32(tree);
            var (k64, c64, _) = Outcome64(tree);
            table.Add($"{name}: 32-bit {k32} after {c32} events, 64-bit {k64} after {c64} events");
            Assert.That(k64, Is.EqualTo(refuses ? "refused" : "accepted"), name);
            Assert.That(k64, Is.EqualTo(k32), name + ": the class of the outcome is the 32-bit one's");
            if (name.StartsWith("a position above n", StringComparison.Ordinal) || name.StartsWith("the position n + 1", StringComparison.Ordinal))
                Assert.That(c64, Is.LessThan(fullEvents), name + ": a position outside the text is refused where it is read, before the walk has ended");
        }

        TestContext.Out.WriteLine("T15: " + string.Join("; ", table));
    }

    [Test]
    public void APositionJustAboveN_AtALeafThatIsNotScanned_IsRefusedAtThatLeaf()
    {
        // a leaf that is a child of the root is not part of any scan, so the check at the leaf is the only one before the sums: 'c' occurs once
        string text = new string('a', 20) + "c" + new string('a', 20);
        int n = text.Length;
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(text));
        long sa = SesaTestFile.Section(image, SesaFormat.KindSa).Offset;
        int rank = Enumerable.Range(0, n + 1).First(r => BinaryPrimitives.ReadInt32LittleEndian(image.AsSpan((int)sa + (4 * r))) == 20);
        SetI32(image, sa + (4 * rank), n + 1);
        SesaTestFile.Reseal(image);
        long fullEvents;
        using (EsaSuffixTree cleanTree = SesaTestFile.FileTree(text, longEntry: true)) fullEvents = FullEvents(cleanTree);
        using var dir = new TempDir();
        using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
        var (k64, c64, _) = Outcome64(tree);
        Assert.That(k64, Is.EqualTo("refused"));
        Assert.That(c64, Is.LessThan(fullEvents), "refused where the leaf is read, not at the end of the walk");
    }

    // ------------------------------------------------------------------------------------------------ the stack (T14)

    private static (long Peak, EventStats Stats) PeakFrames(string text)
    {
        EsaIndex index = EsaIndex.Build(text);
        var stats = new EventStats(index.TextLength);
        WideTraversalReport report = index.TraverseLong(new LongStatsVisitor(stats));
        var narrow = new EventStats(index.TextLength);
        index.Traverse(new IntStatsVisitor(narrow));
        Assert.That(stats.Sha256, Is.EqualTo(narrow.Sha256), "the events are the 32-bit ones");
        Assert.That(report.Leaves, Is.EqualTo(stats.Leaves));
        Assert.That(report.InternalNodes, Is.EqualTo(stats.Internal));
        return (report.PeakOpenFrames, stats);
    }

    [Test]
    public void TheChainsWhoseDeepPathIsTheLastChild_HoldAtMostFourFrames_AtTwoToTheSixteen()
    {
        int n = 1 << 16;
        var rows = new List<string>();
        foreach ((string name, string text, int frames) in new[] { ("a^n", new string('a', n), 1), ("(ab)^(n/2)", StringFamilies.AbRepeat(n), 2) })
        {
            (long peak, EventStats stats) = PeakFrames(text);
            rows.Add($"{name}: {peak} open frames for {stats.Nodes:N0} nodes");
            Assert.That(peak, Is.EqualTo(frames), name);
        }

        TestContext.Out.WriteLine("T14 (a): " + string.Join("; ", rows));
    }

    [Test]
    public void AChainWhoseDeepPathIsTheFirstChild_NeedsAFramePerLevel_AndIsCorrect()
    {
        int n = 100_000;
        (long peak, EventStats stats) = PeakFrames(new string('a', n) + "b");
        TestContext.Out.WriteLine($"T14 (a): a^{n} b: {peak} open frames for {stats.Nodes:N0} nodes");
        Assert.That(peak, Is.InRange(n - 2, n + 2));
    }

    [Test]
    public void ATreeThatNeedsMoreFramesThanTheCap_IsRefusedByName_AfterAPrefixOfTheCleanSequence()
    {
        string text = new string('a', 5000) + "b";
        EsaIndex index = EsaIndex.Build(text);
        var clean = new EventStats(index.TextLength, true);
        index.TraverseLong(new LongStatsVisitor(clean));
        var partial = new EventStats(index.TextLength, true);
        var e = Assert.Throws<NotSupportedException>(() => index.TraverseLong(new LongStatsVisitor(partial), maxOpenFrames: 1000));
        Assert.That(e!.Message, Does.Contain("1000").And.Contain("open"), "the refusal names the bound");
        Assert.That(partial.Tuples!.Count, Is.LessThan(clean.Tuples!.Count));
        Assert.That(partial.Tuples, Is.EqualTo(clean.Tuples.Take(partial.Tuples.Count)), "what was reported before the refusal is a prefix of the clean sequence");
        Assert.That(WideTraversal.MaxOpenFrames, Is.EqualTo(1 << 24));
    }
}

/// <summary>Work package S2.18, row T14 (b), reported and bounded loosely: the ranks of the suffix array that the scans for the leftmost occurrences read, per leaf, for texts of random letters, of a genome-like composition and of repeats.</summary>
[TestFixture]
public class TraverseLongScanTests
{
    [Test]
    public void TheScansOfTheLeftmostOccurrences_ReadAFewTensOfRanksPerLeaf_AtMost()
    {
        var rows = new List<string>();
        foreach ((string name, string text) in new[]
        {
            ("dna 200,000", StringFamilies.RandomDna(200_000, 41)),
            ("random 2 letters 100,000", StringFamilies.Random(100_000, 2, 42)),
            ("genome-like 200,000", TraverseLongTests.GenomeLike(200_000, 43)),
            ("repeats of period 97, 100,000", StringFamilies.Periodic(100_000, 97, 44)),
            ("a^100,000", new string('a', 100_000)),
            ("(ab)^50,000", StringFamilies.AbRepeat(100_000)),
            ("(a^100 b)*, 100,000", StringFamilies.AkB(100_000, 100)),
        })
        {
            EsaIndex index = EsaIndex.Build(text);
            WideTraversalReport report = index.TraverseLong(new LongStatsVisitor(new EventStats(index.TextLength)));
            if (name.StartsWith("a^", StringComparison.Ordinal)) Assert.That(report.ScannedRanks, Is.EqualTo(index.TextLength), "a^n: the child of the root is scanned once and every deeper node inherits the minimum of its parent");
            double perLeaf = report.ScannedRanks / (double)report.Leaves;
            rows.Add($"{name}: {report.ScannedRanks:N0} ranks scanned for {report.Leaves:N0} leaves = {perLeaf:F1} a leaf, {report.PeakOpenFrames} open frames");
            Assert.That(perLeaf, Is.LessThan(60), name);
        }

        TestContext.Out.WriteLine("T14 (b): " + string.Join("; ", rows));
    }

    /// <summary>
    /// The text in which the leftmost occurrence of every node lies in a small child, <c>a b a^2 b a^3 b ...</c>: the node <c>a^i</c> has its leftmost occurrence in the block i, which its deep child (<c>a^(i+1)</c>) does not hold, so the scans read
    /// the ranks of the deep child again at every level. The walk is correct (its events are those of the 32-bit walk); the number of ranks that the scans read grows as n^1.5 (reported, finding 2 of the hand-off).
    /// </summary>
    [Test]
    public void TheTextOfIncreasingRuns_IsWalkedRight_AndTheScansReadNToTheOnePointFive_Reported()
    {
        var rows = new List<string>();
        foreach (int blocks in new[] { 100, 200, 400, 800 })
        {
            string text = string.Concat(Enumerable.Range(1, blocks).Select(i => new string('a', i) + "b"));
            EsaIndex index = EsaIndex.Build(text);
            var stats = new EventStats(index.TextLength);
            WideTraversalReport report = index.TraverseLong(new LongStatsVisitor(stats));
            var narrow = new EventStats(index.TextLength);
            index.Traverse(new IntStatsVisitor(narrow));
            Assert.That(stats.Sha256, Is.EqualTo(narrow.Sha256), $"{blocks} blocks");
            rows.Add($"n = {index.TextLength:N0}: {report.ScannedRanks:N0} ranks scanned = {report.ScannedRanks / (double)report.Leaves:F1} a leaf = {report.ScannedRanks / Math.Pow(index.TextLength, 1.5):F3} n^1.5");
        }

        TestContext.Out.WriteLine("T14 (b), the text a b a^2 b a^3 b ...: " + string.Join("; ", rows));
    }
}

/// <summary>
/// Work package S2.18, the audit of the checks of the walk (row T12): a child table is read twice by the walk, once to count the children of a node and once to walk them, and the second read is checked as the first is, so that a table that
/// changes between the two reads (a file that is changed under the mapping: outside the contract, but the walk must not follow a number that cannot be an l-index of its interval) is refused. The cells below serve the true table for the first
/// read of every l-index and an injected value for the second: a value that cannot be an l-index of that interval (not -1 and not in (k, rb]) must be <see cref="InvalidDataException"/>; a value that could be one but is not the true one is a table
/// that lies consistently (another tree is reported, or the end of the walk finds the leaves and their positions wrong): outside the audit, but the walk ends. The bound of the stack is tested at its smallest.
/// </summary>
[TestFixture]
public class TraverseLongRereadTests
{
    private sealed class Rereading(IWideCells inner, Func<long, long, int, long?> inject, List<string>? events = null, Dictionary<(long, long), int>? atSecondRead = null, int readNumber = 2) : IWideCells
    {
        private readonly Dictionary<(long, long), int> _reads = [];

        public Func<long, long, bool, long?>? InjectFirst { get; init; }

        public long First(long lb, long rb, bool lastChild) => InjectFirst?.Invoke(lb, rb, lastChild) ?? inner.First(lb, rb, lastChild);

        public long Next(long k, long rb)
        {
            long truth = inner.Next(k, rb);
            _reads[(k, rb)] = _reads.GetValueOrDefault((k, rb)) + 1;
            if (events is not null && atSecondRead is not null && _reads[(k, rb)] == readNumber) atSecondRead[(k, rb)] = events.Count; // the events that the walk has reported when it reads the l-index again
            return inject(k, rb, _reads[(k, rb)]) ?? truth;
        }

        public long Depth(long first) => inner.Depth(first);
    }

    private static void SetI32(byte[] image, long offset, int value) => BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan((int)offset), value);

    private static (List<string> Events, Exception? Error) Run(EsaIndex index, Func<List<string>, IWideCells> cellsOf, int maxOpenFrames = WideTraversal.MaxOpenFrames)
    {
        var events = new List<string>();
        IWideCells cells = cellsOf(events);
        try
        {
            WideTraversal.Run(index.TextLength, PosSource.Of(index.Sa), cells, new EsaLetters(index.TextView), mapped: true, new LongTextVisitor(events), maxOpenFrames);
            return (events, null);
        }
        catch (Exception e) when (e is InvalidDataException or NotSupportedException)
        {
            return (events, e);
        }
    }

    private static (List<string> Events, Exception? Error) Run(EsaIndex index, IWideCells cells, int maxOpenFrames = WideTraversal.MaxOpenFrames) => Run(index, _ => cells, maxOpenFrames);

    private sealed class LongTextVisitor(List<string> events) : IWideTreeVisitor
    {
        public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => events.Add($"N {startIndex} {endIndex} {leafCount} {childCount} {depth}");

        public void EnterBranch(int key) => events.Add($"E {key}");

        public void ExitBranch() => events.Add("X");
    }

    [Test]
    public void ATableThatChangesBetweenTheTwoReads_IsRefusedWhereTheValueCannotBeAnLIndex_AndNeverCrashesWhereItCan()
    {
        int injections = 0, mustRefuse = 0, ranOn = 0, walkedAsBefore = 0;
        foreach (string text in new[] { "banana", "mississippi", "abracadabra", StringFamilies.Random(60, 3, 51), StringFamilies.Fibonacci(50), "aaaaaa", "abababab" })
        {
            EsaIndex index = EsaIndex.Build(text);
            var cells = new ChildTableCells(index.Child, index.Lcp);
            (List<string> clean, Exception? none) = Run(index, cells);
            Assert.That(none, Is.Null);
            // the l-indices that the walk reads, found by a run that records them, and the number of events that the walk has reported when it reads each of them the second time
            var seen = new List<(long K, long Rb)>();
            var atSecondRead = new Dictionary<(long, long), int>();
            Run(index, events => new Rereading(cells, (k, rb, read) =>
            {
                if (read == 1) seen.Add((k, rb));
                return null;
            }, events, atSecondRead));
            var atFirstRead = new Dictionary<(long, long), int>();
            Run(index, events => new Rereading(cells, (k, rb, read) => null, events, atFirstRead, readNumber: 1));
            long n = index.TextLength;
            foreach ((long k, long rb) in seen)
                foreach (long value in new[] { -1L, 0L, 1L, k - 1, k, k + 1, rb - 1, rb, rb + 1, n + 1, n + 7 })
                {
                    // the same value into the first read (the count of the children of the node): refused there when it cannot be an l-index
                    (List<string> events1, Exception? error1) = Run(index, new Rereading(cells, (kk, rr, read) => kk == k && rr == rb && read == 1 ? value : null));
                    bool impossible1 = value != -1 && (value <= k || value > rb);
                    if (impossible1)
                    {
                        Assert.That(error1, Is.TypeOf<InvalidDataException>(), $"{text}: the first read of Next({k}, {rb}) gave {value}");
                        Assert.That(events1, Is.EqualTo(clean.Take(atFirstRead[(k, rb)])), $"{text}: the first read of Next({k}, {rb}) gave {value}: refused where it is read");
                        mustRefuse++;
                        injections++;
                    }

                    (List<string> events, Exception? error) = Run(index, new Rereading(cells, (kk, rr, read) => kk == k && rr == rb && read == 2 ? value : null));
                    injections++;
                    bool impossible = value != -1 && (value <= k || value > rb); // a next l-index of an interval that ends at rb lies in (k, rb], or is -1: the end of the chain
                    if (impossible)
                    {
                        mustRefuse++;
                        Assert.That(error, Is.TypeOf<InvalidDataException>(), $"{text}: the second read of Next({k}, {rb}) gave {value}, which cannot be an l-index of that interval: the walk must refuse it");
                        Assert.That(events, Is.EqualTo(clean.Take(atSecondRead[(k, rb)])), $"{text}: the second read of Next({k}, {rb}) gave {value}: the walk refuses it where it reads it, before the next child is entered");
                    }
                    else
                    {
                        // a value that could be an l-index but is not the true one is a table that lies consistently (the walk reports another tree): outside the audit, but the walk ends and says nothing but InvalidDataException
                        Assert.That(error, Is.Null.Or.TypeOf<InvalidDataException>(), $"{text}: the second read of Next({k}, {rb}) gave {value}");
                        if (error is null && events.SequenceEqual(clean)) walkedAsBefore++;
                        else ranOn++;
                    }
                }
        }

        TestContext.Out.WriteLine($"T12: {injections} values injected into the second read of the l-indices of 7 texts: {mustRefuse} cannot be an l-index (all refused as InvalidDataException), {walkedAsBefore} possible and the true one or harmless, {ranOn} possible and wrong (the walk ends: another tree, or InvalidDataException at the end)");
        Assert.That(mustRefuse, Is.GreaterThan(injections / 3));
    }

    [Test]
    public void AFirstLIndexThatCannotBeOneIsRefusedWhereItIsRead_BeforeTheNodeIsReported()
    {
        foreach (string text in new[] { "banana", "mississippi", StringFamilies.Random(50, 3, 52) })
        {
            EsaIndex index = EsaIndex.Build(text);
            var cells = new ChildTableCells(index.Child, index.Lcp);
            // the intervals whose first l-index is read, in order, and the events that the walk has reported when it reads each
            var firsts = new List<(long Lb, long Rb, bool Last, int Events)>();
            (List<string> clean, _) = Run(index, events => new Rereading(cells, (k, rb, read) => null) { InjectFirst = (lb, rb, last) => { firsts.Add((lb, rb, last, events.Count)); return null; } });
            Assert.That(firsts, Is.Not.Empty);
            foreach ((long lb, long rb, bool last, int count) in firsts)
                foreach (long value in new[] { lb - 1, lb, rb + 1, index.TextLength + 3 })
                {
                    var injected = new Rereading(cells, (k, r, read) => null) { InjectFirst = (l, r, ls) => l == lb && r == rb && ls == last ? value : null };
                    (List<string> events, Exception? error) = Run(index, injected);
                    Assert.That(error, Is.TypeOf<InvalidDataException>(), $"{text}: the first l-index of [{lb}..{rb}] read as {value}");
                    Assert.That(events, Is.EqualTo(clean.Take(count)), $"{text}: the first l-index of [{lb}..{rb}] read as {value}: refused where it is read");
                }
        }
    }

    [Test]
    public void TheStackOfOneFrame_WalksATreeWhoseDeepPathIsTheLastChild_AndRefusesOneThatIsNot()
    {
        foreach (string text in new[] { "ab", "a", "aaaa", "aaaaaaaaaa", StringFamilies.AbRepeat(20), "abab", "ba" })
        {
            EsaIndex index = EsaIndex.Build(text);
            var cells = new ChildTableCells(index.Child, index.Lcp);
            (List<string> clean, _) = Run(index, cells);
            (List<string> events, Exception? error) = Run(index, cells, maxOpenFrames: 2);
            if (error is null) Assert.That(events, Is.EqualTo(clean), text);
            (List<string> one, Exception? error1) = Run(index, cells, maxOpenFrames: 1);
            if (text is "a" or "aaaa" or "aaaaaaaaaa" or "ab" or "ba")
            {
                Assert.That(error1, Is.Null, $"{text}: the root's frame is all that the walk needs");
                Assert.That(one, Is.EqualTo(clean), text);
            }
        }

        EsaIndex banana = EsaIndex.Build("banana");
        (_, Exception? tooDeep) = Run(banana, new ChildTableCells(banana.Child, banana.Lcp), maxOpenFrames: 1);
        Assert.That(tooDeep, Is.TypeOf<NotSupportedException>(), "banana has a first child that is internal: it needs a second frame");
    }

    [Test]
    public void APositionAboveN_InAnInternalChildOfTheRoot_IsRefusedByTheScan_BeforeTheChildIsReported()
    {
        // 'i' = [1, 4] of mississippi is the first internal child of the root: the scan of its ranks finds the entry above n when the walk enters it, so the events are the root, the leaf of the terminator and the branch 'i' (five)
        byte[] image = SesaTestFile.Image(LcpChildCase.Of("mississippi"));
        long sa = SesaTestFile.Section(image, SesaFormat.KindSa).Offset;
        SetI32(image, sa + (4 * 3), 40);
        SesaTestFile.Reseal(image);
        using var dir = new TempDir();
        using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image);
        var events = new List<string>();
        Exception? e = Assert.Catch(() => tree.TraverseLong(new LongListVisitor(events)));
        Assert.That(e, Is.TypeOf<InvalidDataException>());
        Assert.That(events, Has.Count.EqualTo(5), "the scan refuses it before the child's node is reported: " + string.Join(" | ", events));
        Assert.That(events[^1], Does.StartWith("E"));
    }

    private sealed class LongListVisitor(List<string> events) : ISuffixTreeLongVisitor
    {
        public void VisitNode(long startIndex, long endIndex, long leafCount, long childCount, long depth) => events.Add($"N {startIndex} {endIndex} {leafCount} {childCount} {depth}");

        public void EnterBranch(int key) => events.Add($"E {key}");

        public void ExitBranch() => events.Add("X");
    }

    [Test]
    public void TheStackGrowsToItsBound_AndNotBeyondIt()
    {
        // a^100 b needs 100 frames. The stack starts at 64 frames. With the bound at 100 it grows to 100, with a bound far above it
        // doubles to 128: the second run allocates 28 frames of 56 bytes more than the first, and the two differ in nothing else.
        string text = new string('a', 100) + "b";
        EsaIndex index = EsaIndex.Build(text);
        WideTraversalReport report = index.TraverseLong(new LongStatsVisitor(new EventStats(index.TextLength)));
        int cap = (int)report.PeakOpenFrames;
        Assert.That(cap, Is.GreaterThan(64).And.LessThan(128), "the bound is between the first size of the stack and its double");

        long Allocated(int bound)
        {
            var visitor = new LongStatsVisitor(new EventStats(index.TextLength));
            index.TraverseLong(visitor, bound); // warm
            long before = GC.GetAllocatedBytesForCurrentThread();
            index.TraverseLong(visitor, bound);
            return GC.GetAllocatedBytesForCurrentThread() - before;
        }

        long atTheBound = Allocated(cap);
        long unbounded = Allocated(WideTraversal.MaxOpenFrames);
        Assert.That(unbounded - atTheBound, Is.InRange(56L * (128 - cap) - 200, 56L * (128 - cap) + 200),
            $"bound {cap}: {atTheBound} bytes; bound {WideTraversal.MaxOpenFrames}: {unbounded} bytes");
    }

    [TestCase(0)]
    [TestCase(-1)]
    public void ABoundBelowOne_IsRefused_BeforeAnythingIsReported(int bound)
    {
        EsaIndex index = EsaIndex.Build("banana");
        var stats = new EventStats(index.TextLength);
        Assert.Throws<ArgumentOutOfRangeException>(() => index.TraverseLong(new LongStatsVisitor(stats), bound));
        Assert.That(stats.Nodes + stats.Enters, Is.Zero);
    }

    [Test]
    public void ASourceThatIsNull_IsAnArgumentNullException_BeforeAnythingIsReported()
    {
        EsaIndex index = EsaIndex.Build("banana");
        var stats = new EventStats(index.TextLength);
        PosSource sa = PosSource.Of(index.Sa);
        IWideCells cells = new ChildTableCells(index.Child, index.Lcp);
        ILetters letters = new EsaLetters(index.TextView);
        Assert.Throws<ArgumentNullException>(() => WideTraversal.Run(index.TextLength, null!, cells, letters, true, new LongStatsVisitor(stats)));
        Assert.Throws<ArgumentNullException>(() => WideTraversal.Run(index.TextLength, sa, null!, letters, true, new LongStatsVisitor(stats)));
        Assert.Throws<ArgumentNullException>(() => WideTraversal.Run(index.TextLength, sa, cells, null!, true, new LongStatsVisitor(stats)));
        Assert.That(stats.Nodes + stats.Enters, Is.Zero);
    }

    [Test]
    public void TheReportOfTheEmptyText_IsOneInternalNodeAndNoLeaf()
    {
        EsaIndex index = EsaIndex.Build("");
        WideTraversalReport report = index.TraverseLong(new LongStatsVisitor(new EventStats(0)));
        Assert.That(report, Is.EqualTo(new WideTraversalReport(0, 1, 1, 0)));
    }

    [Test]
    public void TheMinimumOfTheRoot_IsNotKnownInAdvance_AndTheScansAreCounted()
    {
        // the children of the root are scanned, the child that holds the minimum of its parent is not: the scans of banana read the ranks of the internal children of the root
        EsaIndex index = EsaIndex.Build("banana");
        WideTraversalReport report = index.TraverseLong(new LongStatsVisitor(new EventStats(index.TextLength)));
        Assert.That(report.ScannedRanks, Is.GreaterThan(0));
        Assert.That(report.ScannedRanks, Is.LessThan(index.TextLength * 4));
        Assert.That(report, Is.EqualTo(new WideTraversalReport(report.Leaves, report.InternalNodes, report.PeakOpenFrames, report.ScannedRanks)));
        Assert.That((report.Leaves, report.InternalNodes), Is.EqualTo((7L, 4L)), "banana: seven leaves, the root and three internal nodes (a, ana, na)");
    }
}
