using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.8: the damage corpus of S1 on the linear pass, at both widths of the stored position (4 and 5 bytes), with chunks of a few positions and a stack that spills after a few frames, so that every boundary of the distribution is crossed on a
/// text of a few hundred symbols: more than 5,000 adjacent swaps of the suffix array (every rank of four texts), a swap of two entries that are not adjacent, a child cell damaged at every cell, an LCP entry one too low and one too high at every rank, a PSI entry
/// damaged at every rank, a text count that is not what a recount says, and the same damage in the scratch files of the pass itself (a place written twice, a file cut short, a tuple of another chunk). Every damage is sealed again (the section checksums and the header
/// checksum made to fit), so that the Header and Sections levels accept the file and the Structure level is the only one that can see it; every one is an <see cref="InvalidDataException"/>, and none leaves a file in the work directory.
/// </summary>
[TestFixture]
public class StructureDamageCorpusTests
{
    [TearDown]
    public void RestoreTuning() => SesaVerifierTuning.Reset();

    private static readonly string[] SwapTexts =
    [
        StringFamilies.Random(2_200, 4, 21), StringFamilies.Fibonacci(1_500), StringFamilies.ThueMorse(1_300), StringFamilies.Random(800, 2, 7),
    ];

    private static byte[] Image(string text, int width, ChildCodec codec = ChildCodec.Packed, bool psi = true, bool rmq = false)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(text), psi, codec: codec, rmq: rmq);
        return width == 5 ? Sesa5Encoder.Encode(image) : image;
    }

    private static ulong Get(byte[] image, OracleSection s, long index, int width) => width == 5 ? Sesa5Image.Pos40At(image, s.Offset, index) : BinaryPrimitives.ReadUInt32LittleEndian(image.AsSpan((int)(s.Offset + (4 * index))));

    private static void Put(byte[] image, OracleSection s, long index, ulong value, int width)
    {
        for (int j = 0; j < width; j++) image[s.Offset + (width * index) + j] = (byte)(value >> (8 * j));
    }

    private static byte[] Sealed(byte[] image, Action<byte[], SesaOracle> damage)
    {
        byte[] copy = (byte[])image.Clone();
        damage(copy, SesaOracle.FromBytes(copy));
        SesaTestFile.Reseal(copy);
        return copy;
    }

    private static unsafe void OpenAtStructure(byte[] image, string work, EsaAccessMode access = EsaAccessMode.Checked, bool sha = false)
    {
        fixed (byte* p = image)
        {
            using SesaFile file = SesaFile.FromMemory(p, image.Length, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, Access = access, VerifyTextSha256 = sha, WorkDirectory = work });
        }
    }

    private static unsafe void OpenAtSections(byte[] image)
    {
        fixed (byte* p = image)
        {
            using SesaFile file = SesaFile.FromMemory(p, image.Length, new EsaOpenOptions { Validation = EsaValidationLevel.Sections });
        }
    }

    private static void AssertRefused(byte[] damaged, string work, string label, string? messagePart = null)
    {
        Assert.DoesNotThrow(() => OpenAtSections(damaged), $"{label}: the damage is sealed, the Sections level accepts the file");
        InvalidDataException? e = Assert.Throws<InvalidDataException>(() => OpenAtStructure(damaged, work), label);
        if (messagePart is not null) Assert.That(e!.Message, Does.Contain(messagePart), label);
    }

    private static void AssertNothingLeft(string work) => Assert.That(Directory.Exists(work) ? Directory.GetFileSystemEntries(work) : [], Is.Empty, "the work directory is left as it was");

    // ------------------------------------------------------------------------------------------------ valid containers

    [TestCase(4, 1, 1, false)]
    [TestCase(4, 1, 1, true)]
    [TestCase(5, 2, 1, false)]
    [TestCase(4, 1, 2, false)]
    [TestCase(4, 1, 2, true)]
    [TestCase(4, 2, 3, false)]
    [TestCase(4, 2, 3, true)]
    [TestCase(4, 7, 4, false)]
    [TestCase(4, 7, 4, true)]
    [TestCase(4, 64, 64, false)]
    [TestCase(4, 64, 64, true)]
    [TestCase(4, 1 << 22, 1 << 22, false)]
    [TestCase(4, 1 << 22, 1 << 22, true)]
    [TestCase(5, 1, 2, false)]
    [TestCase(5, 1, 2, true)]
    [TestCase(5, 3, 2, false)]
    [TestCase(5, 3, 2, true)]
    [TestCase(5, 7, 9, false)]
    [TestCase(5, 7, 9, true)]
    [TestCase(5, 64, 64, false)]
    [TestCase(5, 64, 64, true)]
    [TestCase(5, 1 << 22, 1 << 22, false)]
    [TestCase(5, 1 << 22, 1 << 22, true)]
    public void EveryValidContainer_IsAccepted_AtEveryChunkAndStackSize_AtBothWidths(int width, int chunk, int stack, bool wide)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.WideTuple = wide;
        SesaVerifierTuning.ChunkSymbols = chunk;
        SesaVerifierTuning.StackEntries = stack;
        foreach (string text in new[] { "a", "ab", "aa", "banana", "mississippi", new string('a', 90), "abababababababababababababababab", "GATTACAGATTACAGGTAGATTACAGATTACAGATTACA", StringFamilies.Fibonacci(120), StringFamilies.ThueMorse(100), StringFamilies.Random(250, 3, 8) })
        {
            foreach (bool psi in new[] { true, false })
            {
                byte[] image = Image(text, width, psi: psi, rmq: text.Length > 60);
                OpenAtStructure(image, work, sha: true);
                OpenAtStructure(image, work, EsaAccessMode.Trusted);
            }
        }
        AssertNothingLeft(work);
    }

    // ------------------------------------------------------------------------------------------------ the suffix array

    [TestCase(4, 100)]
    [TestCase(5, 100)]
    public void AdjacentEntriesOfTheSuffixArray_Swapped_AreRefused_AtEveryRank_OfFourTexts(int width, int chunk)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = chunk;
        int swaps = 0;
        foreach (string text in SwapTexts)
        {
            byte[] image = Image(text, width);
            OracleSection sa = SesaOracle.FromBytes(image).Get(SesaFormat.KindSa);
            for (int rank = 1; rank < text.Length; rank++)
            {
                byte[] copy = (byte[])image.Clone();
                ulong a = Get(copy, sa, rank, width), b = Get(copy, sa, rank + 1, width);
                Put(copy, sa, rank, b, width);
                Put(copy, sa, rank + 1, a, width);
                SesaTestFile.Reseal(copy);
                AssertRefused(copy, work, $"width {width}: swap SA[{rank}] and SA[{rank + 1}] of a text of {text.Length}");
                swaps++;
            }
        }
        Assert.That(swaps, Is.GreaterThan(5_000), "the corpus of S1: more than 5,000 adjacent swaps");
        AssertNothingLeft(work);
    }

    [TestCase(4, 1, false)]
    [TestCase(4, 1, true)]
    [TestCase(4, 7, false)]
    [TestCase(4, 7, true)]
    [TestCase(5, 1, false)]
    [TestCase(5, 1, true)]
    [TestCase(5, 7, false)]
    [TestCase(5, 7, true)]
    public void AdjacentEntriesOfTheSuffixArray_Swapped_AreRefused_WithChunksOfOneAndSevenPositions(int width, int chunk, bool wide)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.WideTuple = wide;
        SesaVerifierTuning.ChunkSymbols = chunk;
        SesaVerifierTuning.StackEntries = 3;
        byte[] image = Image(StringFamilies.Random(150, 3, 4), width);
        OracleSection sa = SesaOracle.FromBytes(image).Get(SesaFormat.KindSa);
        for (int rank = 1; rank < 150; rank++)
        {
            byte[] copy = (byte[])image.Clone();
            ulong a = Get(copy, sa, rank, width), b = Get(copy, sa, rank + 1, width);
            Put(copy, sa, rank, b, width);
            Put(copy, sa, rank + 1, a, width);
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width} chunk {chunk}: swap SA[{rank}] and SA[{rank + 1}]");
        }
        AssertNothingLeft(work);
    }

    [TestCase(4)]
    [TestCase(5)]
    public void TwoEntriesOfTheSuffixArray_ThatAreNotAdjacent_Swapped_AreRefused(int width)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 50;
        string text = StringFamilies.Random(500, 4, 12);
        byte[] image = Image(text, width);
        OracleSection sa = SesaOracle.FromBytes(image).Get(SesaFormat.KindSa);
        var random = new Random(20261203);
        for (int i = 0; i < 300; i++)
        {
            int a = random.Next(1, 501), b = random.Next(1, 501);
            if (a == b) continue;
            byte[] copy = (byte[])image.Clone();
            ulong x = Get(copy, sa, a, width), y = Get(copy, sa, b, width);
            Put(copy, sa, a, y, width);
            Put(copy, sa, b, x, width);
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: swap SA[{a}] and SA[{b}]");
        }
        AssertNothingLeft(work);
    }

    [TestCase(4)]
    [TestCase(5)]
    public void ASuffixArray_WithARepeatedPosition_IsRefused_AtEveryRank(int width)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 64;
        byte[] image = Image(StringFamilies.Random(300, 3, 5), width);
        OracleSection sa = SesaOracle.FromBytes(image).Get(SesaFormat.KindSa);
        for (int rank = 2; rank <= 300; rank++)
        {
            byte[] copy = (byte[])image.Clone();
            Put(copy, sa, rank, Get(copy, sa, rank - 1, width), width); // the position of the rank before: a permutation that repeats one position and misses another
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: SA[{rank}] repeats SA[{rank - 1}]", "occurs twice");
        }
        AssertNothingLeft(work);
    }

    // ------------------------------------------------------------------------------------------------ the LCP array, the child table, PSI

    [TestCase(4)]
    [TestCase(5)]
    public void AnLcpEntry_JustLongerThanTheShorterSuffix_IsRefusedWhereItIsRead_AtEveryRank(int width)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 64;
        string text = StringFamilies.Random(300, 3, 17);
        LcpChildCase c = LcpChildCase.Of(text);
        int[] sa = c.Sa;
        byte[] image = Image(text, width);
        OracleSection section = SesaOracle.FromBytes(image).Get(SesaFormat.KindLcp);
        int refused = 0;
        for (int rank = 2; rank <= 300; rank++)
        {
            int shorter = 300 - Math.Max(sa[rank - 1], sa[rank]);
            if (sa[rank - 1] == 300 || shorter + 1 > 254) continue; // rank 1 follows the empty suffix; a value above 254 is an escape of the base array
            byte[] copy = (byte[])image.Clone();
            copy[section.Offset + rank] = (byte)(shorter + 1); // longer than the shorter suffix, not longer than the longer one: a bound by the longer suffix would pass it
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: LCP[{rank}] = {shorter + 1}, the shorter suffix has {shorter}", "longer than the shorter of the two suffixes");
            refused++;
        }
        Assert.That(refused, Is.GreaterThan(150));
        AssertNothingLeft(work);
    }

    [TestCase(4)]
    [TestCase(5)]
    public void ATextSymbolEqualToSigma_IsRefusedByTheTextStage_NotByAnIndexOutOfRange(int width)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        string text = StringFamilies.Random(200, 3, 18); // three letters in two bits: the code 3 is the first that is not a symbol
        byte[] image = Image(text, width);
        OracleSection section = SesaOracle.FromBytes(image).Get(SesaFormat.KindText);
        foreach (int position in new[] { 0, 1, 2, 3, 17, 100, 199 })
        {
            byte[] copy = (byte[])image.Clone();
            int bit = 2 * position;
            copy[section.Offset + (bit / 8)] |= (byte)(3 << (6 - (bit % 8)));
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: the symbol at {position} is 3 = SIGMA", "which is not below SIGMA = 3");
        }
        AssertNothingLeft(work);
    }

    [TestCase(4, EsaAccessMode.Trusted)]
    [TestCase(4, EsaAccessMode.Checked)]
    [TestCase(5, EsaAccessMode.Trusted)]
    [TestCase(5, EsaAccessMode.Checked)]
    public void AnLcpValueOfThirtyTwoBitsThatIsNegativeAsAnInteger_IsRefused_AsDamage_NotAsAnArgumentError(int width, EsaAccessMode access)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        string text = new string('a', 200_000); // a^n has an LCP value of 65,535 and more at most ranks: the base array has 32-bit entries
        LcpChildCase c = LcpChildCase.Of(text);
        Assert.That(c.Lcp.Kind, Is.EqualTo(LcpKind.U32));
        byte[] image = SesaTestFile.Image(c, psi: false);
        if (width == 5) image = Sesa5Encoder.Encode(image);
        OracleSection lcp = SesaOracle.FromBytes(image).Get(SesaFormat.KindLcp);
        image[lcp.Offset + (4 * 1_234) + 3] = 0x80; // 0x80000000: int.MinValue as a 32-bit integer, 2,147,483,648 as an unsigned one (0xFFFFFFFF is the escape marker of the reader, which asks for an overflow pair)
        SesaTestFile.Reseal(image);
        Exception? e = Assert.Catch(() => OpenAtStructure(image, work, access));
        Assert.That(e, Is.InstanceOf<InvalidDataException>(), $"width {width} {access}: {e?.GetType().Name}: {e?.Message}");
        AssertNothingLeft(work);
    }

    [TestCase(4, false, false)]
    [TestCase(4, false, true)]
    [TestCase(4, true, false)]
    [TestCase(4, true, true)]
    [TestCase(5, false, false)]
    [TestCase(5, false, true)]
    public void ASealedChildCell_IsRefused_AtEveryCell(int width, bool tagged, bool wide)
    {
        SesaVerifierTuning.WideTuple = wide;
        ChildCodec codec = tagged ? ChildCodec.Tagged : ChildCodec.Packed;
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 64;
        SesaVerifierTuning.StackEntries = 5;
        string text = StringFamilies.Random(400, 3, 6);
        byte[] image = Image(text, width, codec);
        OracleSection child = SesaOracle.FromBytes(image).Get(SesaFormat.KindChild);
        for (int cell = 0; cell <= 400; cell++)
        {
            byte[] copy = (byte[])image.Clone();
            Put(copy, child, cell, Get(copy, child, cell, width) ^ 1UL, width);
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width} {codec}: cell {cell} xor 1");
        }
        AssertNothingLeft(work);
    }

    [TestCase(4, false)]
    [TestCase(4, true)]
    [TestCase(5, false)]
    [TestCase(5, true)]
    public void AnLcpEntry_OneTooLow_OrOneTooHigh_IsRefused_AtEveryRank(int width, bool wide)
    {
        SesaVerifierTuning.WideTuple = wide;
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 64;
        string text = StringFamilies.Random(400, 3, 9);
        LcpChildCase c = LcpChildCase.Of(text);
        Assert.That(c.Lcp.Kind, Is.EqualTo(LcpKind.U8));
        int[] lcp = c.Lcp.ToArray();
        byte[] image = Image(text, width);
        OracleSection section = SesaOracle.FromBytes(image).Get(SesaFormat.KindLcp);
        for (int rank = 1; rank <= 400; rank++)
        {
            foreach (int delta in new[] { -1, 1 })
            {
                if (lcp[rank] + delta < 0) continue;
                byte[] copy = (byte[])image.Clone();
                copy[section.Offset + rank] = (byte)(lcp[rank] + delta);
                SesaTestFile.Reseal(copy);
                AssertRefused(copy, work, $"width {width}: LCP[{rank}] {delta:+0;-0}");
            }
        }
        AssertNothingLeft(work);
    }

    [TestCase(4, false)]
    [TestCase(4, true)]
    [TestCase(5, false)]
    [TestCase(5, true)]
    public void APsiEntry_Damaged_IsRefused_AtEveryRank_AndSoIsThePrimaryRow(int width, bool wide)
    {
        SesaVerifierTuning.WideTuple = wide;
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 64;
        string text = StringFamilies.Random(400, 3, 10);
        byte[] image = Image(text, width);
        OracleSection psi = SesaOracle.FromBytes(image).Get(SesaFormat.KindPsi);
        for (int rank = 0; rank <= 400; rank++)
        {
            byte[] copy = (byte[])image.Clone();
            Put(copy, psi, rank, (Get(copy, psi, rank, width) + 1) % 401, width);
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: PSI[{rank}] + 1", "PSI");
        }
        foreach (long delta in new[] { -1L, 1L })
        {
            byte[] copy = (byte[])image.Clone();
            BinaryPrimitives.WriteInt64LittleEndian(copy.AsSpan(128 + (64 * psi.Index) + 40), psi.Param0 + delta);
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: the primary row {delta:+0;-0}", "primary row");
        }
        AssertNothingLeft(work);
    }

    [TestCase(4)]
    [TestCase(5)]
    public void ARecountThatDiffers_IsRefused_ForEveryPairOfLetters(int width)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        byte[] image = Image(StringFamilies.Random(300, 4, 13), width);
        OracleSection counts = SesaOracle.FromBytes(image).Get(SesaFormat.KindCounts);
        for (int letter = 0; letter < 4; letter++)
        {
            // one more of this letter and one less of the next: the sum is still n, which the Header level checks, so that only the recount of the text can see the damage
            byte[] copy = (byte[])image.Clone();
            Span<byte> a = copy.AsSpan((int)counts.Offset + (8 * letter), 8), b = copy.AsSpan((int)counts.Offset + (8 * ((letter + 1) % 4)), 8);
            BinaryPrimitives.WriteUInt64LittleEndian(a, BinaryPrimitives.ReadUInt64LittleEndian(a) + 1);
            BinaryPrimitives.WriteUInt64LittleEndian(b, BinaryPrimitives.ReadUInt64LittleEndian(b) - 1);
            SesaTestFile.Reseal(copy);
            AssertRefused(copy, work, $"width {width}: COUNTS[{letter}] + 1 and the next - 1", "COUNTS");
        }
        AssertNothingLeft(work);
    }

    // ------------------------------------------------------------------------------------------------ the scratch files of the pass

    private static string[] ChunkFiles(string work) => [.. Directory.GetFiles(work, "*", SearchOption.AllDirectories).OrderBy(f => f, StringComparer.Ordinal)];

    private static Exception? RunWithScratchDamage(byte[] image, string work, string step, Action<string[]> damage)
    {
        SesaVerifierTuning.ChunkSymbols = 50;
        SesaVerifierTuning.TupleBufferBytes = 120; // 10 tuples: a chunk of 50 is written out in five pieces, none of it is left in memory
        SesaVerifierTuning.Trace = s => { if (s == step) damage(ChunkFiles(work)); };
        try
        {
            OpenAtStructure(image, work);
            return null;
        }
        catch (Exception e) when (e is InvalidDataException or IOException)
        {
            return e;
        }
    }

    [TestCase(4, "b2", "phi")]
    [TestCase(5, "b2", "phi")]
    [TestCase(4, "b3", "rank")]
    [TestCase(5, "b3", "rank")]
    public void ADuplicatedTupleInAScratchFile_IsRefused_NeverAccepted(int width, string step, string kind)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        const int tuple = 12; // a text of 500 symbols takes the narrow tuple at both widths of the stored position
        byte[] image = Image(StringFamilies.Random(500, 4, 14), width);
        Exception? e = RunWithScratchDamage(image, work, step, files =>
        {
            string file = files.First(f => Path.GetFileName(f).StartsWith(kind, StringComparison.Ordinal) && new FileInfo(f).Length >= 2L * tuple);
            byte[] bytes = File.ReadAllBytes(file);
            Array.Copy(bytes, 0, bytes, tuple, tuple); // the second tuple is a copy of the first: one place is written twice and one is not written
            File.WriteAllBytes(file, bytes);
        });
        Assert.That(e, Is.InstanceOf<InvalidDataException>().With.Message.Contains("written twice"));
        AssertNothingLeft(work);
    }

    [TestCase(4)]
    [TestCase(5)]
    public void ATupleThatClaimsTheRankOfTheEmptySuffix_InTheFirstRankFile_IsRefused(int width)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        byte[] image = Image(StringFamilies.Random(500, 4, 19), width);
        Exception? e = RunWithScratchDamage(image, work, "b3", files =>
        {
            string file = files.First(f => Path.GetFileName(f).StartsWith("rank-00000000", StringComparison.Ordinal));
            byte[] bytes = File.ReadAllBytes(file);
            BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan(0, 4), 0); // the place 0 of the first chunk of ranks is the empty suffix, which has no tuple
            File.WriteAllBytes(file, bytes);
        });
        Assert.That(e, Is.InstanceOf<InvalidDataException>().With.Message.Contains("written twice"));
        AssertNothingLeft(work);
    }

    [TestCase(4, "b2", "phi")]
    [TestCase(5, "b2", "phi")]
    [TestCase(4, "b3", "rank")]
    [TestCase(5, "b3", "rank")]
    public void AScratchFileCutShort_IsRefused_NeverAccepted(int width, string step, string kind)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        byte[] image = Image(StringFamilies.Random(500, 4, 15), width);
        Exception? e = RunWithScratchDamage(image, work, step, files =>
        {
            string file = files.First(f => Path.GetFileName(f).StartsWith(kind, StringComparison.Ordinal));
            using var stream = new FileStream(file, FileMode.Open, FileAccess.Write);
            stream.SetLength(stream.Length - 5);
        });
        Assert.That(e, Is.Not.Null.And.InstanceOf<IOException>().Or.InstanceOf<InvalidDataException>());
        AssertNothingLeft(work);
    }

    [TestCase(4, "b2", "phi")]
    [TestCase(5, "b2", "phi")]
    [TestCase(4, "b3", "rank")]
    [TestCase(5, "b3", "rank")]
    public void ATupleThatBelongsToAnotherChunk_InAScratchFile_IsRefused(int width, string step, string kind)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        byte[] image = Image(StringFamilies.Random(500, 4, 16), width);
        Exception? e = RunWithScratchDamage(image, work, step, files =>
        {
            string file = files.First(f => Path.GetFileName(f).StartsWith(kind, StringComparison.Ordinal));
            byte[] bytes = File.ReadAllBytes(file);
            BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan(0, 4), 50); // the place of a key inside a chunk of 50 places
            File.WriteAllBytes(file, bytes);
        });
        Assert.That(e, Is.InstanceOf<InvalidDataException>().With.Message.Contains("places"));
        AssertNothingLeft(work);
    }
}
