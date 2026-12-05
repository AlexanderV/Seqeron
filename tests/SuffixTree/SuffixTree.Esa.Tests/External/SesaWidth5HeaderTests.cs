using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7: the header level of the reader at <c>POS_WIDTH</c> 5 and the version word (ADR-005 sections 6 and 6.1; the container is SESA 1.1 when it needs a feature of 1.1: 5-byte positions, LCP codec 4). A container of width 5 opens at every
/// level; the rules of the version word (width 5 and LCP codec 4 need 1.1, 1.1 needs a feature, a later minor is opened), the widths of the sections and their 3 bytes of padding, the codecs that exist at width 5 and the limits of the text length
/// are each pinned by their own case, sealed so that no other check sees the damage first. The containers are the 4-byte containers of the tests re-encoded by <see cref="Sesa5Encoder"/>, whose readers (<see cref="Sesa5Image"/>) know the layout of
/// section 6.1 and nothing else.
/// </summary>
[TestFixture]
public unsafe class SesaWidth5HeaderTests
{
    private static readonly string[] Texts =
    [
        string.Empty, "a", "ab", "banana", "mississippi", "abracadabra", new string('a', 40), "abababababab", StringFamilies.Random(300, 3, 7), StringFamilies.RandomDna(2000, 0x75),
        Width5Texts.Overflow1800,
    ];

    private static byte[] Image4(string text, bool psi = true, bool rmq = false) => SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: ChildCodec.Packed, rmq: rmq);

    private static byte[] Image5(string text, bool psi = true, bool rmq = false) => Sesa5Encoder.Encode(Image4(text, psi, rmq));

    private static void Patch(byte[] image, Action<byte[], SesaOracle> edit)
    {
        edit(image, SesaOracle.FromBytes(image));
        SesaTestFile.ResealHeader(image);
    }

    private static void SetEntry(byte[] image, SesaOracle o, int kind, int field, long value, int bytes)
    {
        int at = 128 + (64 * o.Get(kind).Index) + field;
        if (bytes == 4) BinaryPrimitives.WriteInt32LittleEndian(image.AsSpan(at), (int)value);
        else BinaryPrimitives.WriteInt64LittleEndian(image.AsSpan(at), value);
    }

    private const int FieldKind = 0, FieldLength = 16, FieldElemWidth = 32, FieldCodec = 36, FieldParam0 = 40;

    private static string Refusal<TException>(byte[] image, EsaValidationLevel level = EsaValidationLevel.Header) where TException : Exception
    {
        using var dir = new TempDir();
        string path = dir.File("i.sesa");
        File.WriteAllBytes(path, image);
        TException? e = Assert.Throws<TException>(() => SesaFile.Open(path, new EsaOpenOptions { Validation = level }).Dispose());
        return e!.Message;
    }

    private static SesaFile OpenFile(TempDir dir, byte[] image, EsaValidationLevel level, EsaAccessMode access = EsaAccessMode.Checked)
    {
        string path = dir.File("o.sesa");
        File.WriteAllBytes(path, image);
        return SesaFile.Open(path, new EsaOpenOptions { Validation = level, Access = access, VerifyTextSha256 = true });
    }

    // ------------------------------------------------------------------------------------------------ a container of width 5 opens

    public static IEnumerable<TestCaseData> EveryText() => Texts.Select((t, i) => new TestCaseData(t).SetArgDisplayNames($"text{i}-{t.Length}"));

    [TestCaseSource(nameof(EveryText))]
    public void AContainerOfWidth5_OpensAtEveryLevelAndAccessMode_AndAnswersLikeTheContainerOfWidth4(string text)
    {
        using var dir = new TempDir();
        foreach (bool psi in new[] { true, false })
        foreach (bool rmq in text.Length == 0 ? new[] { false } : new[] { false, true })
        {
            byte[] image5 = Image5(text, psi, rmq);
            Assert.That((SesaOracle.FromBytes(image5).PosWidth, SesaOracle.FromBytes(image5).VersionMinor), Is.EqualTo((5, 1)));
            foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
            foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
            {
                using SesaFile file = OpenFile(dir, image5, level, access);
                Assert.That((file.Header.PosWidth, file.Header.TextLength), Is.EqualTo((5, (long)text.Length)), $"{level} {access} psi={psi} rmq={rmq}");
            }
            using EsaSuffixTree five = SesaTestFile.OpenImage(dir, image5, EsaValidationLevel.Structure, name: "five.sesa");
            using EsaSuffixTree four = SesaTestFile.OpenImage(dir, Image4(text, psi, rmq), EsaValidationLevel.Structure, name: "four.sesa");
            Assert.That(five.NodeCountLong, Is.EqualTo(four.NodeCountLong));
            foreach (string pattern in new[] { string.Empty, "a", "an", "ana", "ss", "mississippi", "abra", "zz", text.Length > 5 ? text.Substring(2, 4) : "b" })
            {
                Assert.That(five.LongCount(pattern), Is.EqualTo(four.LongCount(pattern)), $"count of '{pattern}' psi={psi} rmq={rmq}");
                Assert.That(five.FindAllOccurrences(pattern), Is.EqualTo(four.FindAllOccurrences(pattern)), $"positions of '{pattern}'");
            }
        }
    }

    // ------------------------------------------------------------------------------------------------ the version word

    [Test]
    public void AContainerOfWidth5_WithVersion10_IsDamage_NamingTheWidthAndTheVersion()
    {
        byte[] image = Image5("mississippi");
        Patch(image, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 0));
        string message = Refusal<InvalidDataException>(image);
        Assert.That(message, Does.Contain("POS_WIDTH is 5").And.Contain("1.0").And.Contain("1.1"));
    }

    [Test]
    public void AContainerOfVersion11_WithoutAFeatureOf11_IsDamage()
    {
        byte[] image = Image4("mississippi");
        Patch(image, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 1));
        string message = Refusal<InvalidDataException>(image);
        Assert.That(message, Does.Contain("1.1").And.Contain("no feature"));
        // with the PSI and the RMQ too: they are sections of 1.0 (optional kinds that a 1.0 reader ignores), not features of 1.1
        byte[] withRmq = Image4("mississippi", rmq: true);
        Patch(withRmq, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 1));
        Assert.That(Refusal<InvalidDataException>(withRmq), Does.Contain("no feature"));
    }

    [TestCase(2)]
    [TestCase(7)]
    [TestCase(65535)]
    public void ALaterMinor_IsOpened_WhateverItUses_AtEveryLevel(int minor)
    {
        using var dir = new TempDir();
        foreach (byte[] image in new[] { Image4("banana"), Image5("banana"), Image5("banana", rmq: true) })
        {
            byte[] copy = (byte[])image.Clone();
            Patch(copy, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), (ushort)minor));
            using SesaFile file = OpenFile(dir, copy, EsaValidationLevel.Structure);
            Assert.That(file.Header.TextLength, Is.EqualTo(6));
        }
    }

    [Test]
    public void TheLcpCodec4_IsAFeatureOf11_AtWidth4Too()
    {
        using var dir = new TempDir();
        string text = Texts[^1];
        byte[] image4 = Image4(text);
        byte[] wide5 = Sesa5Encoder.Encode(image4, wideLcp: true);
        byte[] wide4 = Sesa4Decoder.Decode(wide5, keepWideLcp: true);
        SesaOracle o4 = SesaOracle.FromBytes(wide4);
        Assert.That((o4.PosWidth, o4.VersionMinor, o4.Get(SesaFormat.KindLcp).Codec, o4.Get(SesaFormat.KindLcp).ElemWidth, o4.Find(SesaFormat.KindLcpOverflow)), Is.EqualTo((4, 1, 4, 8, (OracleSection?)null)), "the writer says 1.1: the codec is the feature");
        using EsaSuffixTree reference = SesaTestFile.OpenImage(dir, image4, EsaValidationLevel.Structure, name: "ref.sesa");
        foreach (byte[] image in new[] { wide4, wide5 })
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, image, level, name: "wide.sesa");
            Assert.That(tree.LongCount(text.AsSpan(100, 10)), Is.EqualTo(reference.LongCount(text.AsSpan(100, 10))));
            Assert.That(tree.LongestRepeatedSubstring(), Is.EqualTo(reference.LongestRepeatedSubstring()));
        }
        // version 1.0 with LCP codec 4: the header says what the container does not need to be (damage), a minor of 1.1 and above is fine
        byte[] lying = (byte[])wide4.Clone();
        Patch(lying, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 0));
        Assert.That(Refusal<InvalidDataException>(lying), Does.Contain("LCP codec 4").And.Contain("1.1"));
    }

    [Test]
    public void ASectionOfKind15_IsAFeatureOf11_ThatThisReaderIgnores_AndKind14IsTheDocMapThatItReads()
    {
        // CHILD_ESC (15) is defined by 1.1: an optional section of that kind justifies version 1.1 and is ignored (a 1.0 container may carry an unknown optional kind as well); DOCMAP (14, S2.11) is read: a payload that is none is damage
        using var dir = new TempDir();
        byte[] withKind = Image4("mississippi");
        Patch(withKind, (i, o) => SetEntry(i, o, SesaFormat.KindBuildInfo, FieldKind, 15, 4));
        using (SesaFile minor0 = OpenFile(dir, withKind, EsaValidationLevel.Sections)) Assert.That(minor0.Header.PosWidth, Is.EqualTo(4), "kind 15, version 1.0: an unknown optional kind is ignored");
        byte[] minor1 = (byte[])withKind.Clone();
        Patch(minor1, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 1));
        using (SesaFile file = OpenFile(dir, minor1, EsaValidationLevel.Sections)) Assert.That(file.Header.PosWidth, Is.EqualTo(4), "kind 15, version 1.1");
        byte[] docMap = Image4("mississippi");
        Patch(docMap, (i, o) => SetEntry(i, o, SesaFormat.KindBuildInfo, FieldKind, 14, 4));
        Assert.That(Refusal<InvalidDataException>(docMap, EsaValidationLevel.Sections), Does.Contain("DOCMAP"), "kind 14 is the DOCMAP: the entry of the build information is not one");
        byte[] kind13 = Image4("mississippi");
        Patch(kind13, (i, _) => BinaryPrimitives.WriteUInt16LittleEndian(i.AsSpan(10), 1));
        Assert.That(Refusal<InvalidDataException>(kind13), Does.Contain("no feature"), "the sections of 1.0 are no feature");
    }

    // ------------------------------------------------------------------------------------------------ the width and the text length

    [TestCase(0)]
    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    [TestCase(6)]
    [TestCase(7)]
    [TestCase(9)]
    [TestCase(16)]
    [TestCase(255)]
    [TestCase(-1)]
    public void APositionWidthThatIsNeitherFourNorFiveNorEight_IsDamage(int width)
    {
        byte[] image = Image5("mississippi");
        Patch(image, (i, _) => BinaryPrimitives.WriteInt32LittleEndian(i.AsSpan(72), width));
        Assert.That(Refusal<InvalidDataException>(image), Does.Contain($"POS_WIDTH is {width}").And.Contain("4, 5 or 8"));
    }

    [Test]
    public void APositionWidthOfEight_IsNotSupported_AndTheMessageNamesWhatTheReaderReads()
    {
        byte[] image = Image5("mississippi");
        Patch(image, (i, _) => BinaryPrimitives.WriteInt32LittleEndian(i.AsSpan(72), 8));
        string message = Refusal<NotSupportedException>(image);
        Assert.That(message, Does.Contain("POS_WIDTH 8").And.Contain($"MaxContainer4 = {IndexLimits.MaxContainer4}").And.Contain($"MaxContainer5 = {IndexLimits.MaxContainer5}"));
    }

    [Test]
    public void TheTextLengthOfWidth5_IsRefusedAboveMaxContainer5_ByName_AndTheLimitItselfPassesTheCheck()
    {
        foreach (long n in new[] { IndexLimits.MaxContainer5 + 1, IndexLimits.MaxContainer5 + 2, 1L << 41, long.MaxValue, -1, long.MinValue })
        {
            byte[] image = Image5("mississippi");
            Patch(image, (i, _) => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(16), n));
            Assert.That(Refusal<InvalidDataException>(image), Does.Contain($"TEXT_LEN is {n}").And.Contain($"MaxContainer5 = {IndexLimits.MaxContainer5}"), $"n = {n}");
        }
        foreach (long n in new[] { IndexLimits.MaxContainer5, IndexLimits.MaxContainer5 - 1, IndexLimits.MaxContainer4 + 1, IndexLimits.MaxContainer4 })
        {
            byte[] image = Image5("mississippi");
            Patch(image, (i, _) => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(16), n));
            Assert.That(Refusal<InvalidDataException>(image), Does.Not.Contain("TEXT_LEN is"), $"n = {n}: the length passes its check (the statistics and the sections of 11 symbols refuse the file for another reason)");
        }
        // width 4 keeps its own limit and names it
        byte[] four = Image4("mississippi");
        Patch(four, (i, _) => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(16), IndexLimits.MaxContainer4 + 1));
        Assert.That(Refusal<InvalidDataException>(four), Does.Contain("MaxContainer4 = ").And.Not.Contain("MaxContainer5"));
    }

    // ------------------------------------------------------------------------------------------------ the sections at width 5

    private static byte[] WithOverflow5() => Image5(Texts[^1]);

    [TestCase(SesaFormat.KindSa, "SA")]
    [TestCase(SesaFormat.KindChild, "CHILD")]
    [TestCase(SesaFormat.KindPsi, "PSI")]
    public void APositionSection_OfWidth5_NeedsElemWidth5(int kind, string name)
    {
        byte[] image = Image5("mississippi");
        Patch(image, (i, o) => SetEntry(i, o, kind, FieldElemWidth, 4, 4));
        Assert.That(Refusal<InvalidDataException>(image), Does.Contain(name).And.Contain("ELEM_WIDTH"));
    }

    [TestCase(SesaFormat.KindSa, "SA")]
    [TestCase(SesaFormat.KindChild, "CHILD")]
    [TestCase(SesaFormat.KindPsi, "PSI")]
    public void APositionSection_OfWidth5_NeedsTheThreeBytesOfPaddingInItsLength(int kind, string name)
    {
        byte[] image = Image5("mississippi");
        Patch(image, (i, o) => SetEntry(i, o, kind, FieldLength, 5 * 12, 8)); // the length of a container of width 4's COUNT * ELEM_WIDTH, without the padding
        Assert.That(Refusal<InvalidDataException>(image), Does.Contain(name).And.Contain("LENGTH"));
    }

    [TestCase(SesaFormat.KindSa, "SA")]
    [TestCase(SesaFormat.KindChild, "CHILD")]
    [TestCase(SesaFormat.KindPsi, "PSI")]
    [TestCase(SesaFormat.KindLcpOverflow, "LCP_OVERFLOW")]
    public void ThePaddingOfASectionOfWidth5_MustBeZero_AtTheHeaderLevel_AtEveryOfItsThreeBytes(int kind, string name)
    {
        byte[] original = WithOverflow5();
        SesaOracle o = SesaOracle.FromBytes(original);
        OracleSection s = o.Get(kind);
        for (int j = 0; j < 3; j++)
        {
            byte[] image = (byte[])original.Clone();
            image[s.Offset + s.Length - 3 + j] = 0x5A;
            SesaTestFile.Reseal(image); // the CRC of the section is made to fit: only the rule of the padding sees the damage
            string message = Refusal<InvalidDataException>(image);
            Assert.That(message, Does.Contain(name).And.Contain("padding"), $"byte {j} of the padding of {name}");
        }
    }

    [Test]
    public void TheLcpOverflowPairs_AreTenBytes_AtWidth5_AndEightAtWidth4()
    {
        byte[] image = WithOverflow5();
        Assert.That(SesaOracle.FromBytes(image).Get(SesaFormat.KindLcpOverflow).ElemWidth, Is.EqualTo(10));
        byte[] eight = (byte[])image.Clone();
        Patch(eight, (i, o) => SetEntry(i, o, SesaFormat.KindLcpOverflow, FieldElemWidth, 8, 4));
        Assert.That(Refusal<InvalidDataException>(eight), Does.Contain("LCP_OVERFLOW").And.Contain("ELEM_WIDTH"));
        byte[] four = SesaTestFile.Image(LcpChildCase.Of(Texts[^1]), codec: ChildCodec.Packed);
        Patch(four, (i, o) => SetEntry(i, o, SesaFormat.KindLcpOverflow, FieldElemWidth, 10, 4));
        Assert.That(Refusal<InvalidDataException>(four), Does.Contain("LCP_OVERFLOW").And.Contain("ELEM_WIDTH"));
    }

    [Test]
    public void TheTaggedChildCodec_DoesNotExistAtWidth5_ItIsDamageAtTheHeaderLevel()
    {
        byte[] image = Image5("mississippi");
        Patch(image, (i, o) => SetEntry(i, o, SesaFormat.KindChild, FieldCodec, 2, 4));
        Assert.That(Refusal<InvalidDataException>(image), Does.Contain("CHILD codec 2").And.Contain("POS_WIDTH 5"));
        byte[] codec3 = Image5("mississippi");
        Patch(codec3, (i, o) => SetEntry(i, o, SesaFormat.KindChild, FieldCodec, 3, 4));
        Assert.That(Refusal<NotSupportedException>(codec3), Does.Contain("CHILD codec"), "an unknown codec of a required section is a feature this reader does not have");
    }

    [Test]
    public void TheLcpCodec4_HasEightByteEntries_NoEscapes_AndNoOverflowSection()
    {
        byte[] wide = Sesa5Encoder.Encode(Image4(Texts[^1]), wideLcp: true);
        Assert.That(SesaOracle.FromBytes(wide).Find(SesaFormat.KindLcpOverflow), Is.Null);
        byte[] four = (byte[])wide.Clone();
        Patch(four, (i, o) => SetEntry(i, o, SesaFormat.KindLcp, FieldElemWidth, 4, 4));
        Assert.That(Refusal<InvalidDataException>(four), Does.Contain("LCP").And.Contain("ELEM_WIDTH"));
        byte[] escapes = (byte[])wide.Clone();
        Patch(escapes, (i, o) => SetEntry(i, o, SesaFormat.KindLcp, FieldParam0, 3, 8));
        Assert.That(Refusal<InvalidDataException>(escapes), Does.Contain("LCP PARAM0"), "a 64-bit entry has no escape: PARAM0 is 0");
        byte[] codec5 = (byte[])wide.Clone();
        Patch(codec5, (i, o) => SetEntry(i, o, SesaFormat.KindLcp, FieldCodec, 5, 4));
        Assert.That(Refusal<NotSupportedException>(codec5), Does.Contain("LCP codec 5").And.Contain("64-bit"));
        byte[] codec0 = (byte[])wide.Clone();
        Patch(codec0, (i, o) => SetEntry(i, o, SesaFormat.KindLcp, FieldCodec, 0, 4));
        Assert.That(Refusal<NotSupportedException>(codec0), Does.Contain("LCP codec 0"));
    }

    [Test]
    public void ThePsiPointer_ExistsForWidth4_AndIsNotSupportedForWidth5_WhereTheEntriesAreFiveBytes()
    {
        using var dir = new TempDir();
        using (SesaFile four = OpenFile(dir, Image4("mississippi"), EsaValidationLevel.Header)) Assert.That(four.PsiPointer == null, Is.False, "a 4-byte PSI section has a pointer to 32-bit entries");
        using (SesaFile none = OpenFile(dir, Image4("mississippi", psi: false), EsaValidationLevel.Header)) Assert.That(none.PsiPointer == null, Is.True, "no PSI section, no pointer");
        using SesaFile five = OpenFile(dir, Image5("mississippi"), EsaValidationLevel.Header);
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => _ = five.PsiPointer)!;
        Assert.That(e.Message, Does.Contain("5-byte").And.Contain("POS_WIDTH 5"));
        using SesaFile fiveNoPsi = OpenFile(dir, Image5("mississippi", psi: false), EsaValidationLevel.Header);
        Assert.That(fiveNoPsi.PsiPointer == null, Is.True, "a container of width 5 without PSI has none either: the answer is null, not a refusal");
    }

    [Test]
    public void TheRmqSection_OfWidth5_NeedsItsPadding_AndItsPaddingIsZero()
    {
        using var dir = new TempDir();
        byte[] image = Image5("mississippi", rmq: true);
        OracleSection rmq = SesaOracle.FromBytes(image).Get(SesaFormat.KindRmq);
        Assert.That((rmq.ElemWidth, rmq.Length), Is.EqualTo((5, (5 * rmq.Count) + 3)));
        byte[] noPadding = image[..^3]; // the RMQ section is the last of the file: a file that ends 3 bytes earlier, FILE_SIZE and the entry made to say so
        BinaryPrimitives.WriteInt64LittleEndian(noPadding.AsSpan(32), noPadding.Length);
        Patch(noPadding, (i, o) => SetEntry(i, o, SesaFormat.KindRmq, FieldLength, 5 * rmq.Count, 8));
        SesaTestFile.Reseal(noPadding);
        Assert.That(Refusal<InvalidDataException>(noPadding, EsaValidationLevel.Sections), Does.Contain("RMQ").And.Contain("LENGTH"));
        for (int j = 0; j < 3; j++)
        {
            byte[] dirty = (byte[])image.Clone();
            dirty[rmq.Offset + rmq.Length - 3 + j] = 1;
            SesaTestFile.Reseal(dirty);
            Assert.That(Refusal<InvalidDataException>(dirty, EsaValidationLevel.Sections), Does.Contain("RMQ").And.Contain("padding"), $"byte {j}");
        }
        byte[] width4 = (byte[])image.Clone();
        Patch(width4, (i, o) => SetEntry(i, o, SesaFormat.KindRmq, FieldElemWidth, 4, 4));
        Assert.That(Refusal<InvalidDataException>(width4, EsaValidationLevel.Sections), Does.Contain("RMQ"));
    }
}
