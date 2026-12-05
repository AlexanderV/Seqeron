using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7: the <c>Structure</c> level and the corruption of a container of <c>POS_WIDTH</c> 5 (small n: the level is the 32-bit pass of S1 until S2.8, now reading its arrays at the stored width). Every container of every short string
/// opens at the level and answers as the tree in memory; every damage of the body that is sealed again (the section checksums made to fit) is seen by that level and by no earlier one; a value that has bits above 2^32 is damage and never an alias of a
/// position (a 40-bit entry read as a 32-bit one would make <c>2^32 + p</c> the position <c>p</c>); a flipped byte of the header page (8,192 of them) is refused at <c>Header</c>, and 1,000 flips of the body at <c>Sections</c>, as at width 4.
/// </summary>
[TestFixture]
public class SesaWidth5StructureTests
{
    private static readonly string WithOverflowText = Width5Texts.Overflow1800;

    private static byte[] Image5(string text, bool psi = true, bool rmq = false) => Sesa5Encoder.Encode(SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: ChildCodec.Packed, rmq: rmq));

    private static string Message(Action open)
    {
        InvalidDataException? e = Assert.Throws<InvalidDataException>(() => open());
        return e!.Message;
    }

    private static void OpenAt(byte[] image, EsaValidationLevel level, bool sha = false)
    {
        using var dir = new TempDir();
        using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image, level, sha: sha);
        Assert.That(tree, Is.Not.Null);
    }

    // ------------------------------------------------------------------------------------------------ valid containers

    public static IEnumerable<string> EveryShortString()
    {
        yield return string.Empty;
        for (int length = 1; length <= 8; length++)
            for (int k = 0; k < 1 << length; k++)
                yield return string.Create(length, k, static (span, bits) => { for (int i = 0; i < span.Length; i++) span[i] = (bits >> i & 1) == 0 ? 'a' : 'b'; });
        foreach (string text in new[] { "abc", "cab", "abcabc", "abcabd", "aabcc", "abcabcabcab", "mississippi", "abracadabra", "banana", "aaaaaaaaaaaa", "abababababab", "GATTACAGATTACAGGTA" }) yield return text;
    }

    [Test]
    [CancelAfter(600_000)]
    public void EveryShortString_AsAContainerOfWidth5_IsAcceptedAtTheStructureLevel_AndAnswersAsTheTreeInMemory()
    {
        int checkedTexts = 0;
        foreach (string text in EveryShortString())
        {
            using EsaSuffixTree memory = EsaSuffixTree.Build(text);
            foreach ((bool psi, EsaAccessMode access) in new[] { (true, EsaAccessMode.Checked), (false, EsaAccessMode.Trusted) })
            {
                using EsaSuffixTree tree = SesaTestFile.FileTree(text, psi, access, EsaValidationLevel.Structure, ChildCodec.Packed, width: 5);
                Assert.That(tree.NodeCountLong, Is.EqualTo(memory.NodeCountLong), text);
                foreach (string pattern in new[] { "a", "b", "ab", "ba", "aa", "abc", "ss", "ana" })
                    Assert.That(tree.FindAllOccurrences(pattern), Is.EqualTo(memory.FindAllOccurrences(pattern)), $"'{pattern}' in '{text}'");
            }
            checkedTexts++;
        }
        Assert.That(checkedTexts, Is.EqualTo(1 + 510 + 12));
    }

    [Test]
    public void ABiggerContainerOfWidth5_WithAnOverflowListAndTheRmq_IsAcceptedAtTheStructureLevel_InBothAccessModes()
    {
        using var dir = new TempDir();
        byte[] image = Image5(WithOverflowText, rmq: true);
        Assert.That(SesaOracle.FromBytes(image).Find(SesaFormat.KindLcpOverflow), Is.Not.Null);
        foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
        {
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image, EsaValidationLevel.Structure, access, sha: true);
            Assert.That(tree.CountOccurrences(WithOverflowText[..300]), Is.EqualTo(2));
            Assert.That(tree.LongestRepeatedSubstring(), Has.Length.GreaterThanOrEqualTo(300));
        }
    }

    // ------------------------------------------------------------------------------------------------ sealed damage: only the Structure level sees it

    private const ulong Alias = 1UL << 32;

    private static void Put40(byte[] image, OracleSection s, long index, ulong value, int entryBytes = 5, int fieldOffset = 0)
    {
        for (int j = 0; j < 5; j++) image[s.Offset + (entryBytes * index) + fieldOffset + j] = (byte)(value >> (8 * j));
    }

    private static ulong Get40(byte[] image, OracleSection s, long index, int entryBytes = 5, int fieldOffset = 0) => Sesa5Image.Pos40At(image, s.Offset + fieldOffset, index * entryBytes / 5);

    private static byte[] Sealed(byte[] image, Action<byte[], SesaOracle> damage)
    {
        byte[] copy = (byte[])image.Clone();
        damage(copy, SesaOracle.FromBytes(copy));
        SesaTestFile.Reseal(copy);
        return copy;
    }

    private static void AssertOnlyStructureSees(string label, byte[] image, string? messagePart = null)
    {
        OpenAt(image, EsaValidationLevel.Header);
        OpenAt(image, EsaValidationLevel.Sections);
        string message = Message(() => OpenAt(image, EsaValidationLevel.Structure, sha: true));
        Assert.That(message, Is.Not.Empty, label);
        if (messagePart is not null) Assert.That(message, Does.Contain(messagePart), $"{label}: {message}");
        // the damaged file is refused in the other access mode too, and never read outside its mapping
        using var dir = new TempDir();
        string path = dir.File("t.sesa");
        File.WriteAllBytes(path, image);
        Assert.Throws<InvalidDataException>(() => SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, Access = EsaAccessMode.Trusted }).Dispose(), label);
    }

    [TestCase("banana")]
    [TestCase("mississippi")]
    [TestCase("aaaaaaaaaaaa")]
    [TestCase("abababababab")]
    [TestCase("GATTACAGATTACAGGTA")]
    public void TheSuffixArray_WithTwoAdjacentEntriesSwapped_IsCaughtByTheStructureLevel_AtEveryRank(string text)
    {
        byte[] image = Image5(text);
        for (int rank = 1; rank < text.Length; rank++)
        {
            int r = rank;
            byte[] damaged = Sealed(image, (img, o) =>
            {
                OracleSection sa = o.Get(SesaFormat.KindSa);
                ulong a = Get40(img, sa, r), b = Get40(img, sa, r + 1);
                Put40(img, sa, r, b);
                Put40(img, sa, r + 1, a);
            });
            AssertOnlyStructureSees($"swap SA[{r}] and SA[{r + 1}] of '{text}'", damaged);
        }
    }

    [TestCase(SesaFormat.KindSa, 3, "SA")]
    [TestCase(SesaFormat.KindSa, 0, "SA[0] (the empty suffix)")]
    [TestCase(SesaFormat.KindPsi, 4, "PSI")]
    [TestCase(SesaFormat.KindPsi, 0, "PSI[0]")]
    [TestCase(SesaFormat.KindPsi, 1, "PSI of the last suffix (the entry that must be 0)")]
    public void AnEntryWithABitAbove2To32_IsDamage_NeverTheAliasOfThePositionThatHasTheSameLow32Bits(int kind, int index, string what)
    {
        byte[] image = Image5("mississippi");
        byte[] damaged = Sealed(image, (img, o) =>
        {
            OracleSection s = o.Get(kind);
            Put40(img, s, index, Get40(img, s, index) + Alias);
        });
        AssertOnlyStructureSees($"{what} entry {index} + 2^32", damaged);
        byte[] top = Sealed(image, (img, o) =>
        {
            OracleSection s = o.Get(kind);
            Put40(img, s, index, 0xFF_FFFF_FFFFUL);
        });
        AssertOnlyStructureSees($"{what} entry {index} = 2^40 - 1", top);
    }

    [Test]
    public void AChildCellThatTheScanDefines_WithABitAbove2To32_IsDamage_AndSoIsAnEmptyCellThatIsZeroInItsLow32Bits()
    {
        byte[] image = Image5("mississippi");
        OracleSection child = SesaOracle.FromBytes(image).Get(SesaFormat.KindChild);
        long used = Enumerable.Range(0, 12).First(k => Get40(image, child, k) != 0);
        long empty = Enumerable.Range(0, 12).First(k => Get40(image, child, k) == 0);
        AssertOnlyStructureSees($"the defined cell {used} + 2^32", Sealed(image, (img, o) => Put40(img, o.Get(SesaFormat.KindChild), used, Get40(img, child, used) + Alias)));
        AssertOnlyStructureSees($"the empty cell {empty} = 2^32", Sealed(image, (img, o) => Put40(img, o.Get(SesaFormat.KindChild), empty, Alias)));
    }

    [TestCase(SesaFormat.KindSa)]
    [TestCase(SesaFormat.KindPsi)]
    [TestCase(SesaFormat.KindChild)]
    public void TheEmptyText_AtWidth5_RefusesAnEntryThatIsZeroInItsLow32BitsButNotZero(int kind)
    {
        byte[] image = Image5(string.Empty);
        AssertOnlyStructureSees($"the only entry of kind {kind} = 2^32", Sealed(image, (img, o) => Put40(img, o.Get(kind), 0, Alias)));
    }

    [TestCase(0)]
    [TestCase(1)]
    public void AnRmqEntry_WithABitAbove2To32_IsDamage_AtEveryLevelOfThePyramid(int index)
    {
        // level 0 (the minima of 32 LCP entries) and, for a text above 32 symbols, level 1; the low 32 bits of the damaged entry are the right minimum
        byte[] image = Image5(WithOverflowText, rmq: true);
        AssertOnlyStructureSees($"RMQ entry {index} + 2^32", Sealed(image, (img, o) => Put40(img, o.Get(SesaFormat.KindRmq), index, Get40(img, o.Get(SesaFormat.KindRmq), index) + Alias)));
        OracleSection rmq = SesaOracle.FromBytes(image).Get(SesaFormat.KindRmq);
        long last = rmq.Count - 1; // the entry of the top level
        AssertOnlyStructureSees($"RMQ entry {last} + 2^32", Sealed(image, (img, o) => Put40(img, o.Get(SesaFormat.KindRmq), last, Get40(img, o.Get(SesaFormat.KindRmq), last) + Alias)));
    }

    [Test]
    public void AnOverflowPair_WithABitAbove2To32_InItsRankOrItsValue_IsDamage()
    {
        byte[] image = Image5(WithOverflowText);
        for (int field = 0; field < 2; field++)
        {
            int f = field;
            byte[] damaged = Sealed(image, (img, o) =>
            {
                OracleSection s = o.Get(SesaFormat.KindLcpOverflow);
                Put40(img, s, 0, Get40(img, s, 0, 10, 5 * f) + Alias, 10, 5 * f);
            });
            AssertOnlyStructureSees($"overflow pair 0 field {f} + 2^32", damaged);
        }
    }

    [Test]
    public void TheDamageOfEverySection_AtWidth5_IsSeenByTheStructureLevelAlone()
    {
        byte[] image = Image5("mississippi", rmq: true);
        var cases = new (string Label, Action<byte[], SesaOracle> Damage)[]
        {
            ("SA[0] is not n", (i, o) => Put40(i, o.Get(SesaFormat.KindSa), 0, 3)),
            ("a position twice", (i, o) => Put40(i, o.Get(SesaFormat.KindSa), 5, Get40(i, o.Get(SesaFormat.KindSa), 4))),
            ("a position above n", (i, o) => Put40(i, o.Get(SesaFormat.KindSa), 5, 11)),
            ("a child cell raised", (i, o) => Put40(i, o.Get(SesaFormat.KindChild), 2, Get40(i, o.Get(SesaFormat.KindChild), 2) + 1)),
            ("a child cell set where the scan defines none", (i, o) =>
            {
                OracleSection child = o.Get(SesaFormat.KindChild);
                long empty = Enumerable.Range(0, 12).First(k => Get40(i, child, k) == 0);
                Put40(i, child, empty, 1);
            }),
            ("PSI[0] is not 0", (i, o) => Put40(i, o.Get(SesaFormat.KindPsi), 0, 1)),
            ("a PSI entry", (i, o) => Put40(i, o.Get(SesaFormat.KindPsi), 3, Get40(i, o.Get(SesaFormat.KindPsi), 3) ^ 1)),
            ("the primary row of PSI", (i, o) => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(128 + (64 * o.Get(SesaFormat.KindPsi).Index) + 40), 3)),
            ("an LCP value", (i, o) => i[o.Get(SesaFormat.KindLcp).Offset + 5]++),
            ("an RMQ entry", (i, o) => Put40(i, o.Get(SesaFormat.KindRmq), 0, Get40(i, o.Get(SesaFormat.KindRmq), 0) + 1)),
            ("a letter of the text", (i, o) => i[o.Get(SesaFormat.KindText).Offset + 1] ^= 0xFF),
            ("the node count", (i, _) => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(24), BinaryPrimitives.ReadInt64LittleEndian(i.AsSpan(24)) + 1)),
        };
        foreach ((string label, Action<byte[], SesaOracle> damage) in cases)
        {
            byte[] damaged = Sealed(image, damage);
            AssertOnlyStructureSees(label, damaged);
        }
    }

    // ------------------------------------------------------------------------------------------------ the corruption fuzz at width 5

    private static void AssertRefused(Action open, string label)
    {
        Exception? caught = Assert.Catch(() => open(), label);
        Assert.That(caught, Is.Not.Null, $"{label}: opened");
        Assert.That(caught is InvalidDataException or NotSupportedException, Is.True, $"{label}: {caught!.GetType().Name}: {caught.Message}");
    }

    [Test]
    [CancelAfter(300_000)]
    public void EveryByteOfThePageAndTheTable_OfAContainerOfWidth5_Flipped_IsRefusedAtHeader()
    {
        byte[] image = Image5(WithOverflowText);
        Assert.That(SesaOracle.FromBytes(image).SectionCount, Is.EqualTo(9), "every section kind of the container is present");
        using var dir = new TempDir();
        string path = dir.File("flip.sesa");
        int flips = 0;
        foreach (byte mask in new byte[] { 0x01, 0xFF })
        {
            for (int i = 0; i < SesaFormat.PageBytes; i++)
            {
                byte[] copy = (byte[])image.Clone();
                copy[i] ^= mask;
                File.WriteAllBytes(path, copy);
                int at = i;
                AssertRefused(() => OpenAt(path, EsaValidationLevel.Header), $"byte {at} xor {mask:X2} of the header page of a container of width 5");
                flips++;
            }
        }
        Assert.That(flips, Is.EqualTo(8_192));
    }

    private static void OpenAt(string path, EsaValidationLevel level)
    {
        using EsaSuffixTree tree = SesaTestFile.Open(path, level, EsaAccessMode.Checked);
        Assert.That(tree, Is.Not.Null);
    }

    [Test]
    [CancelAfter(300_000)]
    public void ThousandRandomBodyFlips_OfAContainerOfWidth5_AreCaughtBySections()
    {
        byte[] image = Image5(WithOverflowText, rmq: true);
        using var dir = new TempDir();
        string path = dir.File("body.sesa");
        var rng = new SplitMix64(0x1B7F5);
        int caught = 0;
        for (int i = 0; i < 1_000; i++)
        {
            byte[] copy = (byte[])image.Clone();
            int at = SesaFormat.PageBytes + rng.NextInt(image.Length - SesaFormat.PageBytes);
            copy[at] ^= (byte)(1 + rng.NextInt(255));
            File.WriteAllBytes(path, copy);
            int where = at;
            AssertRefused(() => OpenAt(path, EsaValidationLevel.Sections), $"flip {i} at byte {where} (file of {image.Length})");
            caught++;
        }
        Assert.That(caught, Is.EqualTo(1_000));
    }

    [Test]
    [CancelAfter(300_000)]
    public void SealedFlipsOfTheHeaderPage_AndOfTheBody_AreRefusedOrOpened_NeverAnythingElse()
    {
        byte[] image = Image5(WithOverflowText, rmq: true);
        using var dir = new TempDir();
        string path = dir.File("sealed.sesa");
        var rng = new SplitMix64(0x5EA1ED);
        for (int i = 0; i < 1_500; i++)
        {
            byte[] copy = (byte[])image.Clone();
            bool header = i % 3 != 2;
            int at = header ? rng.NextInt(SesaFormat.PageBytes) : SesaFormat.PageBytes + rng.NextInt(image.Length - SesaFormat.PageBytes);
            copy[at] ^= (byte)(1 + rng.NextInt(255));
            if (header) SesaTestFile.ResealHeader(copy);
            else SesaTestFile.Reseal(copy);
            File.WriteAllBytes(path, copy);
            try
            {
                using EsaSuffixTree tree = SesaTestFile.Open(path, EsaValidationLevel.Structure, i % 2 == 0 ? EsaAccessMode.Checked : EsaAccessMode.Trusted);
                Assert.That(tree.TextLength, Is.EqualTo(WithOverflowText.Length), $"flip {i} at byte {at}: opened, so the flip was in a byte that the format does not constrain");
            }
            catch (Exception e) when (e is InvalidDataException or NotSupportedException)
            {
                // refused: the verdict of the level
            }
        }
    }
}
