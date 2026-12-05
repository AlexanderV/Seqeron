using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Contract;

/// <summary>A way to build one engine of the long search surface over a text (<see cref="ISuffixIndexSearch"/>); the suite of <see cref="SearchConformanceTests"/> runs against each.</summary>
/// <param name="Name">Display name, also the NUnit fixture name.</param>
/// <param name="Create">Builds the engine of a text.</param>
/// <param name="Accepts">Whether the engine can hold the text (null: every text).</param>
/// <param name="Oracle">True for the engine that the others are compared with (the Ukkonen tree behind its adapter).</param>
public sealed record SearchEngineFactory(string Name, Func<string, ISuffixIndexSearch> Create, Func<string, bool>? Accepts = null, bool Oracle = false)
{
    /// <summary>Whether the engine can hold the text.</summary>
    public bool AcceptsText(string text) => Accepts?.Invoke(text) ?? true;

    /// <inheritdoc />
    public override string ToString() => Name;
}

/// <summary>The engines of the long search surface (work package S2.6): the Ukkonen adapter is the oracle, the facade over memory, over a container through the 32-bit entry and through <c>OpenIndex</c>, in both access modes.</summary>
public static class SearchEngines
{
    /// <summary>Every engine that the suite runs against by default.</summary>
    public static IEnumerable<SearchEngineFactory> All { get; } =
    [
        new SearchEngineFactory("ukkonen-adapter", text => new UkkonenIndexAdapter(text), Oracle: true),
        new SearchEngineFactory("esa-facade", text => EsaSuffixTree.Build(text, null)),
        new SearchEngineFactory("esa-facade-packed", text => EsaSuffixTree.Build(text, ChildLayoutKind.Packed)),
        new SearchEngineFactory("esa-packed-text", Packed.PackedTrees.Of, Packed.PackedEngines.Fits),
        new SearchEngineFactory("esa-file", text => SesaTestFile.FileTree(text), SesaTestFile.IsByteText),
        new SearchEngineFactory("esa-file-trusted", text => SesaTestFile.FileTree(text, psi: false, access: EsaAccessMode.Trusted, level: EsaValidationLevel.Structure), SesaTestFile.IsByteText),
        new SearchEngineFactory("esa-open-index", text => SesaTestFile.FileTree(text, longEntry: true), SesaTestFile.IsByteText),
        new SearchEngineFactory("esa-open-index-trusted", text => SesaTestFile.FileTree(text, psi: false, access: EsaAccessMode.Trusted, level: EsaValidationLevel.Structure, longEntry: true), SesaTestFile.IsByteText),
    ];

    /// <summary>The containers of 5-byte positions (the same container re-encoded by <see cref="Large.Sesa5Encoder"/>): category <c>Width5</c> (explicit and red until work package S2.7, in the default set since).</summary>
    public static IEnumerable<SearchEngineFactory> WideContainers { get; } =
    [
        new SearchEngineFactory("esa-file-w5", text => SesaTestFile.FileTree(text, width: 5), SesaTestFile.IsByteText),
        new SearchEngineFactory("esa-open-index-w5", text => SesaTestFile.FileTree(text, width: 5, longEntry: true), SesaTestFile.IsByteText),
    ];

    /// <summary>The fixtures: the default engines, then the 5-byte engines as fixtures of the category <c>Width5</c> (work package S2.7: the reader opens them).</summary>
    public static IEnumerable<TestFixtureData> WithWidths()
    {
        foreach (SearchEngineFactory factory in All) yield return new TestFixtureData(factory).SetArgDisplayNames(factory.Name);
        foreach (SearchEngineFactory factory in WideContainers)
        {
            TestFixtureData data = new TestFixtureData(factory).SetArgDisplayNames(factory.Name);
            data.Properties.Add("Category", "Width5");
            yield return data;
        }
    }
}

/// <summary>
/// The long search surface of the index contract (<see cref="ISuffixIndexSearch"/>, work package S2.6, ADR-005 section 3.2) against its definitions and against the oracle engine: <c>LongCount</c> is the number of start positions (overlapping
/// occurrences included), <c>TryFind</c> is <c>TryExtendRight(Root, pattern, ...)</c>, <c>Locate</c> pages through the positions in engine order and <c>EnumerateOccurrences</c> gives the same positions lazily. The definitions are brute force over
/// the text; the oracle is the Ukkonen tree behind <see cref="UkkonenIndexAdapter"/>. Run against every engine of <see cref="SearchEngines"/>.
/// </summary>
[TestFixtureSource(typeof(SearchEngines), nameof(SearchEngines.WithWidths))]
public class SearchConformanceTests(SearchEngineFactory factory)
{
    private static readonly string[] AllTexts =
    [
        "", "a", "aa", "ab", "ba", "aba", "banana", "mississippi", "abracadabra", "aaaaaaaa", "abababab", "abaababaabaab", "xyzxyz",
        "\uD800a\uD800", "\0￿\0",
    ];

    private IEnumerable<string> Texts => AllTexts.Where(factory.AcceptsText);

    private ISuffixIndexSearch Build(string text) => factory.Create(text);

    /// <summary>Every start position of the pattern, by the definition (the empty pattern: every position of the text).</summary>
    private static long[] Brute(string text, string pattern)
    {
        var positions = new List<long>();
        if (pattern.Length == 0)
        {
            for (int i = 0; i < text.Length; i++) positions.Add(i);
            return [.. positions];
        }
        for (int i = 0; i + pattern.Length <= text.Length; i++)
            if (string.CompareOrdinal(text, i, pattern, 0, pattern.Length) == 0) positions.Add(i);
        return [.. positions];
    }

    private static IEnumerable<string> Patterns(string text)
    {
        var seen = new HashSet<string>(StringComparer.Ordinal) { string.Empty };
        yield return string.Empty;
        for (int i = 0; i < text.Length; i++)
            for (int l = 1; l <= Math.Min(12, text.Length - i); l++)
                if (seen.Add(text.Substring(i, l))) yield return text.Substring(i, l);
        yield return "q";
        yield return text + "q";
        yield return "q" + text;
        if (text.Length > 0)
        {
            yield return text + text[0];
            yield return new string(text[^1], text.Length + 1);
            yield return string.Concat(text.AsSpan(0, text.Length - 1), "\u0001");
        }
    }

    private static long[] Page(ISuffixIndexSearch index, string pattern, int page)
    {
        var all = new List<long>();
        var buffer = new long[page];
        long skip = 0;
        while (true)
        {
            int got = index.Locate(pattern, skip, buffer);
            Assert.That(got, Is.InRange(0, page), $"'{pattern}' skip {skip}");
            all.AddRange(buffer.Take(got));
            if (got < page) return [.. all];
            skip += page;
        }
    }

    [Test]
    public void LongCount_IsTheNumberOfStartPositions_OverlapsIncluded()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            foreach (string pattern in Patterns(text))
                Assert.That(index.LongCount(pattern), Is.EqualTo(Brute(text, pattern).Length), $"'{text}' / '{pattern}'");
        }
    }

    [Test]
    public void LongCount_OfTheEmptyPattern_IsTheTextLength_AndOfASpanThatIsNotAString_IsTheSame()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            Assert.That(index.LongCount(string.Empty), Is.EqualTo(text.Length), text);
            Assert.That(index.LongCount(default), Is.EqualTo(text.Length), text);
            Assert.That(index.LongCount(text.ToCharArray().AsSpan(0, 0)), Is.EqualTo(text.Length), text);
            Assert.That(index.LongCount((string)null!), Is.EqualTo(text.Length), "a null string converts to the empty span: the empty pattern");
        }
    }

    [Test]
    public void LongCount_AgreesWithTheOracleEngine_OnRandomTexts()
    {
        var rng = new SplitMix64(0x5EA2C4);
        for (int round = 0; round < 40; round++)
        {
            int n = 1 + rng.NextInt(200);
            string text = StringFamilies.Random(n, 2 + rng.NextInt(3), rng.Next());
            if (!factory.AcceptsText(text)) continue;
            ISuffixIndexSearch index = Build(text);
            var oracle = new UkkonenIndexAdapter(text);
            for (int q = 0; q < 30; q++)
            {
                int start = rng.NextInt(n), length = 1 + rng.NextInt(Math.Min(8, n - start));
                string pattern = text.Substring(start, length);
                if (q % 3 == 0) pattern += "ab"[rng.NextInt(2)];
                Assert.That(index.LongCount(pattern), Is.EqualTo(oracle.LongCount(pattern)), $"'{text}' / '{pattern}'");
                Assert.That(index.TryFind(pattern, out IndexLocus a), Is.EqualTo(oracle.TryFind(pattern, out IndexLocus b)));
                if (a != default) Assert.That(index.Count(a), Is.EqualTo(oracle.Count(b)));
            }
        }
    }

    [Test]
    public void TryFind_IsTryExtendRightFromTheRoot_AndItsLocusCountsLikeLongCount()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            foreach (string pattern in Patterns(text))
            {
                bool expected = pattern.Length == 0 || Brute(text, pattern).Length > 0;
                bool found = index.TryFind(pattern, out IndexLocus locus);
                Assert.That(found, Is.EqualTo(expected), $"'{text}' / '{pattern}'");
                if (!found)
                {
                    Assert.That(locus, Is.EqualTo(default(IndexLocus)), "a failed call leaves the default locus");
                    continue;
                }
                Assert.That(locus.Length, Is.EqualTo(pattern.Length), $"'{text}' / '{pattern}'");
                Assert.That(index.Count(locus), Is.EqualTo(index.LongCount(pattern)), $"'{text}' / '{pattern}'");
                if (index is not UkkonenIndexAdapter)
                {
                    bool walked = index.TryExtendRight(index.Root, pattern, out IndexLocus viaWalk);
                    Assert.That(walked, Is.True);
                    Assert.That(locus, Is.EqualTo(viaWalk), $"'{text}' / '{pattern}': TryFind is TryExtendRight(Root, pattern)");
                }
            }
            Assert.That(index.TryFind(string.Empty, out IndexLocus empty), Is.True);
            if (index is not UkkonenIndexAdapter) Assert.That(empty, Is.EqualTo(index.Root));
        }
    }

    [Test]
    public void Locate_PagesThroughEveryPositionOnce_ForEveryPageSize()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            foreach (string pattern in Patterns(text))
            {
                long[] expected = Brute(text, pattern);
                foreach (int page in new[] { 1, 3, 64 })
                {
                    long[] got = Page(index, pattern, page);
                    Assert.That(got.Order(), Is.EqualTo(expected), $"'{text}' / '{pattern}' pages of {page}");
                    Assert.That(got.Distinct().Count(), Is.EqualTo(got.Length), "every position once");
                }
            }
        }
    }

    [Test]
    public void Locate_SkipsInEngineOrder_AndBeyondTheCountWritesNothing()
    {
        foreach (string text in Texts.Where(t => t.Length > 0))
        {
            ISuffixIndexSearch index = Build(text);
            foreach (string pattern in Patterns(text).Take(12))
            {
                long[] all = Page(index, pattern, 1000);
                var buffer = new long[4];
                for (int skip = 0; skip <= all.Length + 2; skip++)
                {
                    int got = index.Locate(pattern, skip, buffer);
                    Assert.That(buffer.Take(got), Is.EqualTo(all.Skip(skip).Take(4)), $"'{text}' / '{pattern}' skip {skip}");
                }
                Assert.That(index.Locate(pattern, all.Length, buffer), Is.Zero);
                Assert.That(index.Locate(pattern, long.MaxValue, buffer), Is.Zero, "a skip beyond 2^31 and beyond the count");
                Assert.That(index.Locate(pattern, 5_000_000_000L, buffer), Is.Zero);
                Assert.That(index.Locate(pattern, (1L << 32) + 1, buffer), Is.Zero, "a skip that a 32-bit cast would wrap to 1");
                Assert.That(index.Locate(pattern, (1L << 32), buffer), Is.Zero, "a skip that a 32-bit cast would wrap to 0");
                Assert.That(index.Locate(pattern, 0, Span<long>.Empty), Is.Zero, "no room, nothing written");
            }
        }
    }

    [Test]
    public void Locate_WithANegativeSkip_IsArgumentOutOfRange_AlsoForAnAbsentPattern()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            var buffer = new long[2];
            foreach (string pattern in new[] { string.Empty, "q", text.Length > 0 ? text[..1] : "a" })
            {
                Assert.That(() => index.Locate(pattern, -1, buffer), Throws.TypeOf<ArgumentOutOfRangeException>(), $"'{text}' / '{pattern}'");
                Assert.That(() => index.Locate(pattern, long.MinValue, buffer), Throws.TypeOf<ArgumentOutOfRangeException>());
            }
        }
    }

    [Test]
    public void EnumerateOccurrences_GivesTheSamePositionsAsLocate_AndCanBeEnumeratedTwice()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            foreach (string pattern in Patterns(text))
            {
                long[] expected = Brute(text, pattern);
                IEnumerable<long> sequence = index.EnumerateOccurrences(pattern);
                long[] first = [.. sequence];
                Assert.That(first.Order(), Is.EqualTo(expected), $"'{text}' / '{pattern}'");
                Assert.That(sequence.ToArray(), Is.EqualTo(first), $"'{text}' / '{pattern}': the second enumeration");
                if (index is not UkkonenIndexAdapter) Assert.That(first, Is.EqualTo(Page(index, pattern, 5)), "engine order: the order of Locate");
            }
        }
    }

    [Test]
    public void EnumerateOccurrences_ReadsMoreThanOnePage_AndEveryPositionOnce()
    {
        // the sequence reads the positions in pages of a fixed size: 5,000 occurrences are 20 pages and a short one
        string text = string.Concat(Enumerable.Repeat("abcab", 1000));
        if (!factory.AcceptsText(text))
        {
            Assert.Pass("the engine cannot hold the text");
            return;
        }
        ISuffixIndexSearch index = Build(text);
        long[] all = [.. index.EnumerateOccurrences("ab")];
        Assert.That(all, Has.Length.EqualTo(2000));
        Assert.That(all.Order(), Is.EqualTo(Brute(text, "ab")));
        Assert.That(all.Distinct().Count(), Is.EqualTo(all.Length));
        Assert.That(index.EnumerateOccurrences("c").Count(), Is.EqualTo(1000));
        long[] a = [.. index.EnumerateOccurrences(string.Empty)];
        Assert.That(a.Order(), Is.EqualTo(Enumerable.Range(0, text.Length).Select(i => (long)i)), "the empty pattern: every position, across pages");
        Assert.That(Page(index, "ab", 64).Order(), Is.EqualTo(Brute(text, "ab")), "Locate pages of 64 over 2,000 positions");
        if (!factory.Oracle) Assert.That(a, Is.EqualTo(Page(index, string.Empty, 97)), "the order of the sequence is the order of Locate");
    }

    [Test]
    public void EnumerateOccurrences_OfANullPattern_IsArgumentNull_AtTheCall()
    {
        ISuffixIndexSearch index = Build(Texts.First(t => t.Length > 0));
        Assert.That(() => index.EnumerateOccurrences(null!), Throws.TypeOf<ArgumentNullException>().With.Property("ParamName").EqualTo("pattern"), "at the call, not at the first step");
    }

    [Test]
    public void EnumerateOccurrences_IsLazy_AFewPositionsOfAPatternWithManyAreCheap()
    {
        string text = new('a', 200_000);
        if (!factory.AcceptsText(text) || factory.Oracle)
        {
            Assert.Pass("nothing to show for the oracle engine (it materialises the list)");
            return;
        }
        ISuffixIndexSearch index = Build(text);
        long[] head = [.. index.EnumerateOccurrences("aa").Take(3)];
        Assert.That(head, Has.Length.EqualTo(3));
        Assert.That(index.EnumerateOccurrences("aa").Take(3), Is.EqualTo(Page(index, "aa", 3).Take(3)));
        Assert.That(index.LongCount("aa"), Is.EqualTo(199_999));
    }

    [Test]
    public void APatternWithACodeUnitThatTheTextDoesNotHold_IsAbsent()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            foreach (string pattern in new[] { "Ā", "￾", "aሴ", "ሴa" })
            {
                if (Brute(text, pattern).Length > 0) continue;
                Assert.That(index.LongCount(pattern), Is.Zero, $"'{text}' / U+{(int)pattern[0]:X4}");
                Assert.That(index.TryFind(pattern, out IndexLocus locus), Is.False);
                Assert.That(locus, Is.EqualTo(default(IndexLocus)));
                Assert.That(index.EnumerateOccurrences(pattern), Is.Empty);
                Assert.That(index.Locate(pattern, 0, new long[3]), Is.Zero);
            }
        }
    }

    [Test]
    public void ALongPattern_OfMoreThanTheStackLimit_IsAnswered()
    {
        string text = string.Concat(Enumerable.Repeat("abcab", 400)); // 2,000 symbols
        if (!factory.AcceptsText(text))
        {
            Assert.Pass("the engine cannot hold the text");
            return;
        }
        ISuffixIndexSearch index = Build(text);
        string pattern = text.Substring(5, 700);
        Assert.That(index.LongCount(pattern), Is.EqualTo(Brute(text, pattern).Length));
        Assert.That(Page(index, pattern, 64).Order(), Is.EqualTo(Brute(text, pattern)));
        Assert.That(index.LongCount(text + "a"), Is.Zero);
        Assert.That(index.LongCount(text), Is.EqualTo(1));
    }

    [Test]
    public void ADisposedEngine_RefusesEveryMemberOfTheSurface_BeforeAnyArgumentCheck()
    {
        string text = Texts.First(t => t.Length > 3);
        ISuffixIndexSearch index = Build(text);
        if (index is not IDisposable disposable)
        {
            Assert.Pass("the engine has nothing to dispose");
            return;
        }
        disposable.Dispose();
        Assert.That(() => index.LongCount("a"), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => index.TryFind("a", out _), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => index.Locate("a", 0, new long[2]), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => index.Locate("a", -1, new long[2]), Throws.TypeOf<ObjectDisposedException>(), "the disposal check comes before the check of the argument");
        Assert.That(() => index.EnumerateOccurrences("a"), Throws.TypeOf<ObjectDisposedException>());
        Assert.That(() => index.EnumerateOccurrences(null!), Throws.TypeOf<ObjectDisposedException>(), "the disposal check comes before the check of the argument");
    }

    [Test]
    public void ASequenceThatWasStartedBeforeTheDisposal_RefusesItsNextStep_NeverReadsAfterTheDisposal()
    {
        string text = new('a', 3000);
        if (!factory.AcceptsText(text))
        {
            Assert.Pass("the engine cannot hold the text");
            return;
        }
        ISuffixIndexSearch index = Build(text);
        if (index is not IDisposable disposable)
        {
            Assert.Pass("nothing to show");
            return;
        }
        using IEnumerator<long> steps = index.EnumerateOccurrences("aa").GetEnumerator();
        Assert.That(steps.MoveNext(), Is.True);
        disposable.Dispose();
        bool overNativeMemory = factory.Name.Contains("file", StringComparison.Ordinal) || factory.Name.Contains("open-index", StringComparison.Ordinal) || factory.Name.Contains("packed-text", StringComparison.Ordinal);
        if (overNativeMemory)
        {
            // every step of the sequence of a tree over a container (or over a packed text: native memory that its disposal gives back) is a call of the tree: after the disposal it refuses, it does not read an unmapped file or freed memory
            Assert.That(() => { while (steps.MoveNext()) { } }, Throws.TypeOf<ObjectDisposedException>());
        }
        else
        {
            // an in-memory tree releases nothing at Dispose (the arrays are managed memory): the sequence that was started is valid to its end
            long steps2 = 1;
            while (steps.MoveNext()) steps2++;
            Assert.That(steps2, Is.EqualTo(2999));
        }
    }

    [Test]
    public void TheLongAndTheIntSurfaces_AnswerTheSame_WhereBothExist()
    {
        foreach (string text in Texts)
        {
            ISuffixIndexSearch index = Build(text);
            if (index is not ISuffixTree tree) continue;
            foreach (string pattern in Patterns(text))
            {
                Assert.That(index.LongCount(pattern), Is.EqualTo(tree.CountOccurrences(pattern)), $"'{text}' / '{pattern}'");
                Assert.That(index.EnumerateOccurrences(pattern).Select(p => (int)p).Order(), Is.EqualTo(tree.FindAllOccurrences(pattern).Order()), $"'{text}' / '{pattern}'");
            }
        }
    }
}
