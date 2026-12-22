using System.Reflection;
using System.Runtime.CompilerServices;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1 and ADR-006 section 2.3: the coordinates of a reverse-strand hit (the text interval <c>[p, p + m)</c> on the forward strand and the position <c>n - (p + m)</c> on the reverse strand) and of a reverse-strand
/// match (the query coordinate on the strand searched and the forward query coordinate <c>L - (q' + len)</c>) against the S3.1 oracle and against the meaning of the numbers (the pattern read off the reverse
/// complement of the text), in memory and over an opened container; the fields are wide (<c>long</c>) from the start.
/// </summary>
[TestFixture]
public class StrandCoordinatesTests
{
    [Test]
    public void TheFieldsAreWide_FromTheStart()
    {
        Assert.That(typeof(StrandHit).GetProperty(nameof(StrandHit.TextStart))!.PropertyType, Is.EqualTo(typeof(long)));
        Assert.That(typeof(StrandHit).GetProperty(nameof(StrandHit.StrandStart))!.PropertyType, Is.EqualTo(typeof(long)));
        Assert.That(typeof(StrandHit).GetProperty(nameof(StrandHit.Length))!.PropertyType, Is.EqualTo(typeof(int)));
        Assert.That(typeof(ProductMatch).GetProperty(nameof(ProductMatch.TextStart))!.PropertyType, Is.EqualTo(typeof(long)));
        Assert.That(typeof(ProductMatch).GetProperty(nameof(ProductMatch.QueryStart))!.PropertyType, Is.EqualTo(typeof(long)));
        Assert.That(typeof(ProductMatch).GetProperty(nameof(ProductMatch.ForwardQueryStart))!.PropertyType, Is.EqualTo(typeof(long)));
        Assert.That(typeof(ProductMatch).GetProperty(nameof(ProductMatch.Length))!.PropertyType, Is.EqualTo(typeof(int)));
        Assert.That(typeof(StrandHit).IsValueType && typeof(ProductMatch).IsValueType, Is.True);
        Assert.That(typeof(StrandHit).GetCustomAttribute<System.Runtime.CompilerServices.IsReadOnlyAttribute>(), Is.Not.Null, "a readonly struct");
        Assert.That(typeof(ProductMatch).GetCustomAttribute<System.Runtime.CompilerServices.IsReadOnlyAttribute>(), Is.Not.Null, "a readonly struct");
        Assert.That((int)Strand.Forward, Is.Zero);
        Assert.That((int)Strand.Reverse, Is.EqualTo(1));
        Assert.That(Enum.GetValues<StrandMode>().Select(m => (int)m), Is.EqualTo(new[] { 0, 1, 2 }));
    }

    [Test]
    public void AStrandHit_IsAtMost24Bytes_AndTheWideningNeedsOnlyAMultipleOf8()
    {
        int size = Unsafe.SizeOf<StrandHit>();
        TestContext.Out.WriteLine($"S32-REPORT definition=hit-size sizeOfStrandHit={size} bytes");
        Assert.That(size, Is.LessThanOrEqualTo(24), "the hit is 24 bytes: the two longs, the int and the strand");
        Assert.That(size % 8, Is.Zero, "hit i occupies bytes 24i .. 24i + 23 and an unread position j < i lies at 8j .. 8j + 7: the widening needs a multiple of 8");
        Assert.That(size, Is.GreaterThanOrEqualTo(8));
    }

    [Test]
    public void KnownAnswers_OfAHit_AndOfAMatch()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("AACGTT");
        var hits = new StrandHit[3];
        Assert.That(tree.Locate("ACG", StrandMode.Reverse, StrandAlphabet.Dna, 0, hits), Is.EqualTo(1));
        Assert.That(hits[0], Is.EqualTo(new StrandHit(Strand.Reverse, TextStart: 2, Length: 3, StrandStart: 1)));
        Assert.That(StrandsByDefinition.ReverseStrandPosition(6, 2, 3), Is.EqualTo(hits[0].StrandStart));
        using EsaSuffixTree matches = StrandSupport.Memory("TTTACGT");
        IReadOnlyList<ProductMatch> mems = matches.FindMaximalExactMatches("ACGAAA", 3, StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(mems.Select(m => (m.Strand, m.TextStart, m.QueryStart, m.Length, m.ForwardQueryStart)), Is.EqualTo(new[]
        {
            (Strand.Forward, 3L, 0L, 3, 0L),
            (Strand.Reverse, 0L, 0L, 3, 3L),
            (Strand.Reverse, 4L, 3L, 3, 0L),
        }));
        Assert.That(StrandsByDefinition.ForwardQueryStart(6, 3, 3), Is.Zero);
        Assert.That(StrandsByDefinition.ForwardQueryStart(6, 0, 3), Is.EqualTo(3));
    }

    [Test]
    public void ReverseStrandPosition_AndForwardQueryStart_EqualTheOracle()
    {
        var tally = new Tally();
        foreach (bool rna in new[] { false, true })
        {
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, 3000))
            {
                CheckHitCoordinates(tally, c, "memory");
                CheckMatchCoordinates(tally, c, "memory");
                if (c.Index % StrandSupport.ContainerStride != 0) continue;
                CheckHitCoordinates(tally, c, "container");
                CheckMatchCoordinates(tally, c, "container");
            }
        }

        StrandSupport.Report("coordinates", "default", "Dna+Rna", "memory+container", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(5000));
    }

    private static EsaSuffixTree? TreeOf(StrandCase c, string backing) => backing == "memory" ? StrandSupport.Memory(c.Text) : StrandSupport.Container(c.Text);

    private static void CheckHitCoordinates(Tally tally, StrandCase c, string backing)
    {
        if (StrandSupport.FirstRefused(c.Alphabet, c.Pattern) >= 0) return;
        using EsaSuffixTree? tree = TreeOf(c, backing);
        if (tree is null) return;
        StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
        string rcPattern = alphabet.ReverseComplement(c.Pattern);
        string? rcText = StrandsByDefinition.TryReverseComplement(c.Text, c.Alphabet, out string? rt) ? rt : null;
        var hits = new StrandHit[c.Text.Length + 2];
        int n = tree.Locate(c.Pattern, StrandMode.Reverse, alphabet, 0, hits);
        tally.Count(1, 1, n);
        for (int i = 0; i < n; i++)
        {
            StrandHit h = hits[i];
            long expected = StrandsByDefinition.ReverseStrandPosition(c.Text.Length, h.TextStart, c.Pattern.Length);
            if (h.Strand != Strand.Reverse || h.StrandStart != expected) tally.Differ($"{c} {backing}: hit {h} against the oracle's strand start {expected}");
            else if (!string.Equals(c.Text.Substring((int)h.TextStart, h.Length), rcPattern, StringComparison.Ordinal)) tally.Differ($"{c} {backing}: the text interval of {h} is not rc(pattern)");
            else if (rcText is not null && h.Length > 0 && !string.Equals(rcText.Substring((int)h.StrandStart, h.Length), c.Pattern, StringComparison.Ordinal))
                tally.Differ($"{c} {backing}: the pattern is not read off the reverse complement of the text at {h.StrandStart}");
        }
    }

    private static void CheckMatchCoordinates(Tally tally, StrandCase c, string backing)
    {
        if (StrandSupport.FirstRefused(c.Alphabet, c.Query) >= 0) return;
        using EsaSuffixTree? tree = TreeOf(c, backing);
        if (tree is null) return;
        StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
        IReadOnlyList<ProductMatch> mems = tree.FindMaximalExactMatches(c.Query, c.MinLength, StrandMode.Both, alphabet);
        tally.Count(1, 1, mems.Count);
        foreach (ProductMatch m in mems)
        {
            if (m.Strand == Strand.Forward)
            {
                if (m.ForwardQueryStart != m.QueryStart) tally.Differ($"{c} {backing}: a forward match {m} has a forward query start that is not its query start");
                continue;
            }

            long expected = StrandsByDefinition.ForwardQueryStart(c.Query.Length, m.QueryStart, m.Length);
            string word = c.Text.Substring((int)m.TextStart, m.Length);
            if (m.ForwardQueryStart != expected) tally.Differ($"{c} {backing}: {m} against the oracle's forward query start {expected}");
            else if (!string.Equals(alphabet.ReverseComplement(word), c.Query.Substring((int)m.ForwardQueryStart, m.Length), StringComparison.Ordinal))
                tally.Differ($"{c} {backing}: the reverse complement of the text word is not the query word at the forward query start of {m}");
        }
    }
}
