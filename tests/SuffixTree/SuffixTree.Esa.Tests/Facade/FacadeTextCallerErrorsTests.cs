using SuffixTree.Esa.Tests.External;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Facade;

/// <summary>
/// Review row R06 at the facade (work package S2.6): a caller's out-of-range argument to the text of a tree over a container is the caller's error, the exception that the in-memory tree throws for the same call, and never "the file is damaged"
/// (<see cref="InvalidDataException"/> is what a position that came from the file gets). The review found <c>Text[81]</c> of an 81-symbol container to be <c>InvalidDataException("the text is read at position 81, but it has 81 symbols: the file is
/// damaged")</c>, where the in-memory tree throws <see cref="IndexOutOfRangeException"/>; S2.3 made the views right (<c>TextViewTests</c>), this fixture pins the tree that a caller holds: through <c>Open</c> and <c>OpenIndex</c>, in both
/// access modes and at two validation levels, for the <see cref="ITextSource"/> view and the long <see cref="IIndexText"/>.
/// </summary>
[TestFixture]
public class FacadeTextCallerErrorsTests
{
    private static string Sample(int n) => string.Concat(Enumerable.Range(0, n).Select(i => (char)('a' + (((i * 7) + (i / 5)) % 4))));

    private static (int Start, int Length)[] Ranges(int n) =>
        [(0, 0), (n, 0), (n + 1, 0), (-1, 1), (0, -1), (n, 1), (n - 1, 2), (0, n + 1), (int.MaxValue, 1), (int.MinValue, 1), (1, int.MaxValue), (-1, -1)];

    public static IEnumerable<object[]> Trees()
    {
        foreach (int n in new[] { 81, 5, 1 })
            foreach (bool longEntry in new[] { false, true })
                foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
                    foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Structure })
                        yield return new object[] { n, longEntry, access, level };
    }

    private static Exception? Capture<T>(Func<T> call)
    {
        try
        {
            call();
            return null;
        }
        catch (Exception e)
        {
            return e;
        }
    }

    private static void AssertSame<T>(Func<T> inMemory, Func<T> fromFile, string what)
    {
        Exception? e = Capture(inMemory), a = Capture(fromFile);
        Assert.That(a?.GetType(), Is.EqualTo(e?.GetType()), $"{what}: {a?.GetType().Name} {a?.Message}");
        Assert.That(a, Is.Not.InstanceOf<InvalidDataException>(), what);
    }

    [TestCaseSource(nameof(Trees))]
    public void TheTextOfATreeOverAContainer_ThrowsTheCallersErrors_OfTheInMemoryTree(int n, bool longEntry, EsaAccessMode access, EsaValidationLevel level)
    {
        string text = Sample(n);
        using EsaSuffixTree memory = EsaSuffixTree.Build(text);
        using EsaSuffixTree file = SesaTestFile.FileTree(text, access: access, level: level, longEntry: longEntry);
        ITextSource expected = memory.Text, actual = file.Text;
        Assert.That(actual.Length, Is.EqualTo(n));
        foreach ((int start, int length) in Ranges(n))
        {
            AssertSame(() => expected.Substring(start, length), () => actual.Substring(start, length), $"Substring({start}, {length})");
            AssertSame(() => expected.Slice(start, length).ToString(), () => actual.Slice(start, length).ToString(), $"Slice({start}, {length})");
        }
        foreach (int index in new[] { n, n + 1, -1, int.MaxValue, int.MinValue, n + 1000 })
            AssertSame(() => expected[index], () => actual[index], $"Text[{index}]");
        // the values that are in range are the text
        Assert.That(actual[n - 1], Is.EqualTo(text[n - 1]));
        Assert.That(actual.Substring(0, n), Is.EqualTo(text));
        Assert.That(actual.ToString(), Is.EqualTo(text));
        Assert.That(actual.Slice(n, 0).Length, Is.Zero);
    }

    [TestCaseSource(nameof(Trees))]
    public void TheLongTextOfATreeOverAContainer_ThrowsTheCallersErrors_OfTheInMemoryTree(int n, bool longEntry, EsaAccessMode access, EsaValidationLevel level)
    {
        string text = Sample(n);
        using EsaSuffixTree memory = EsaSuffixTree.Build(text);
        using EsaSuffixTree file = SesaTestFile.FileTree(text, access: access, level: level, longEntry: longEntry);
        IIndexText expected = ((ISuffixIndex)memory).Text, actual = ((ISuffixIndex)file).Text;
        Assert.That(actual.Length, Is.EqualTo(n));
        foreach (long position in new long[] { -1, long.MinValue, n - 1, n, n + 1, n + 100, long.MaxValue, 1L << 40 })
        {
            AssertSame(() => expected.SymbolAt(position), () => actual.SymbolAt(position), $"SymbolAt({position})");
            if (position >= 0) Assert.That(actual.SymbolAt(position), Is.EqualTo(expected.SymbolAt(position)), $"SymbolAt({position})");
        }
        var a = new char[7];
        var b = new char[7];
        foreach (long start in new long[] { -1, long.MinValue, 0, n - 3, n, n + 1, n + 100, long.MaxValue })
        {
            AssertSame(() => expected.CopyTo(start, a), () => actual.CopyTo(start, b), $"CopyTo({start})");
            if (start >= 0 && start <= n) Assert.That(actual.CopyTo(start, b), Is.EqualTo(expected.CopyTo(start, a)), $"CopyTo({start})");
        }
    }

    [Test]
    public void ARangeThatCameFromTheFile_IsStillInvalidData_AndTheCallerIsStillTheCaller()
    {
        // the suffix array of a damaged container sends the text read outside the text: the file is damaged, whoever asks (the callers' errors above are not this)
        string text = Sample(81);
        using EsaSuffixTree file = SesaTestFile.FileTree(text);
        Assert.That(() => file.Text[81], Throws.TypeOf<IndexOutOfRangeException>());
        Assert.That(() => file.Text.Substring(80, 5), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => ((ISuffixIndex)file).Text.CopyTo(82, new char[2]), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => file.SuffixAt(-1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => file.SuffixAt(82), Throws.TypeOf<ArgumentOutOfRangeException>());
    }
}
