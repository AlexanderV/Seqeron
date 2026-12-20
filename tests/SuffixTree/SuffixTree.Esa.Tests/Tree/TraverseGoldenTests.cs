using System.Security.Cryptography;
using System.Text;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Tree;

/// <summary>
/// Work package S2.18, row T5: the 32-bit <c>Traverse</c> is UNCHANGED. The SHA-256 of its sequence of events (<c>N start end leaves children depth</c>, <c>E key</c>, <c>X</c>, one per line) on a fixed set of containers was taken on the head
/// <c>fe8e5e757</c> BEFORE the first line of the package and is pinned here; the refusal of the 32-bit visitor above 2^31 symbols (the exception type and its message, for each of the five numbers of an event) is pinned in the same way.
/// A pin that differs is a Blocker (the 32-bit traversal changed), never an edit of the pin.
/// </summary>
[TestFixture]
public class TraverseGoldenTests
{
    /// <summary>The fixed set: the name, the text and the SHA-256 of the sequence of events of <c>Traverse</c> over the in-memory index and over the container that <see cref="SesaTestFile.FileTree"/> writes (the two are equal).</summary>
    private static readonly (string Name, string Text, string Sha256)[] Pins =
    [
        ("empty", "", "dec59e56494bf3146669657cbfef425f7de2518e39acdca0c24265d41f7eee89"),
        ("a", "a", "0c67bd651ec2ca02b8fd39a505541fd3c744334f647991b7dc9da71970e3ad52"),
        ("banana", "banana", "fa5ad6af684962c3e717e82077e6e68239b385ba5c39af6d4ef5b8683a8106b4"),
        ("mississippi", "mississippi", "140bb33e3a794a6a6d1b27d3cc48c6afd42003aa80fcf64d59159804d383ceb5"),
        ("a^300", new string('a', 300), "4e4e1b37a9d9e11ba6049b0b1d8cdc7002b7a08a3e2ab3b909bd68d2ae945f2c"),
        ("(ab)^200", StringFamilies.AbRepeat(400), "58ea9538d959173dcb956168cf67c0efb22764f31b4715d58e6aeeaaac4b78db"),
        ("random4_2000", StringFamilies.Random(2000, 4, 20261220), "79ef8150024df10b459918a48a5af7d81229ca4ea5ad023d2cebabf01ca7fc90"),
        ("dna_5000", StringFamilies.RandomDna(5000, 7), "594f0156de317fa3ac475acc1ee72e6d47d767da0f269dc0e3727b95576775ff"),
        ("thue_morse_1500", StringFamilies.ThueMorse(1500), "417bbaa7d14ef98843b57eaef514464fdcc58eaa2da57cc1d5a9a2b97991ba62"),
        ("akb_3000_k40", StringFamilies.AkB(3000, 40), "abebf46736957d6a3f084cdadda015e5d9abc88bc71371b1d388e177df954672"),
    ];

    private static string Hash(Action<ISuffixTreeVisitor> traverse)
    {
        var recorder = new TraverseRecorder();
        traverse(recorder);
        return Convert.ToHexString(SHA256.HashData(Encoding.ASCII.GetBytes(string.Join('\n', recorder.Events)))).ToLowerInvariant();
    }

    [Test]
    public void ThePinnedSequencesOfTheMemoryIndex_AreUnchanged()
    {
        foreach ((string name, string text, string sha) in Pins)
        {
            string actual = Hash(EsaIndex.Build(text).Traverse);
            Assert.That(actual, Is.EqualTo(sha), $"{name}: the visit sequence of the 32-bit Traverse changed");
        }
    }

    [Test]
    public void ThePinnedSequencesOfTheContainers_AreUnchanged([Values(4, 5)] int width)
    {
        foreach ((string name, string text, string sha) in Pins)
        {
            if (!SesaTestFile.IsByteText(text)) continue;
            using EsaSuffixTree tree = SesaTestFile.FileTree(text, width: width, longEntry: true);
            string actual = Hash(tree.Traverse);
            Assert.That(actual, Is.EqualTo(sha), $"{name} at width {width}: the visit sequence of the 32-bit Traverse over a container changed");
        }
    }

    /// <summary>The refusal above 2^31, by name: the text of the message for each number of an event that does not fit an <c>int</c>.</summary>
    [Test]
    public void TheRefusalOfTheNarrowVisitor_AboveTwoTo31_IsUnchanged()
    {
        long big = (1L << 31) + 10;
        var visitor = new TraverseRecorder();
        string Refusal(long start, long end, long leaves, long children, long depth)
        {
            var e = Assert.Throws<NotSupportedException>(() => new NarrowingVisitor(visitor).VisitNode(start, end, leaves, children, depth));
            return e!.Message;
        }

        Assert.That(Refusal(big, 5, 1, 1, 0), Is.EqualTo("EsaIndex.Traverse (the 32-bit visitor; the 64-bit one is IWideTreeVisitor) is 2147483658, more than the 32-bit engine holds (2147483647): use the 64-bit member (stage S2 replaces the 32-bit engine)"));
        Assert.That(Refusal(1, big, 1, 1, 0), Is.EqualTo("EsaIndex.Traverse (the 32-bit visitor; the 64-bit one is IWideTreeVisitor) is 2147483658, more than the 32-bit engine holds (2147483647): use the 64-bit member (stage S2 replaces the 32-bit engine)"));
        Assert.That(Refusal(0, 0, big + 1, 1, 0), Is.EqualTo("EsaIndex.Traverse (the 32-bit visitor; the 64-bit one is IWideTreeVisitor) is 2147483659, more than the 32-bit engine holds (2147483647): use the 64-bit member (stage S2 replaces the 32-bit engine)"));
        Assert.That(Refusal(0, 0, 1, big, 0), Is.EqualTo("EsaIndex.Traverse (the 32-bit visitor; the 64-bit one is IWideTreeVisitor) is 2147483658, more than the 32-bit engine holds (2147483647): use the 64-bit member (stage S2 replaces the 32-bit engine)"));
        Assert.That(Refusal(0, 0, 1, 1, big), Is.EqualTo("EsaIndex.Traverse (the 32-bit visitor; the 64-bit one is IWideTreeVisitor) is 2147483658, more than the 32-bit engine holds (2147483647): use the 64-bit member (stage S2 replaces the 32-bit engine)"));
        Assert.That(visitor.Events, Is.Empty, "nothing was reported to the 32-bit visitor");
    }
}
