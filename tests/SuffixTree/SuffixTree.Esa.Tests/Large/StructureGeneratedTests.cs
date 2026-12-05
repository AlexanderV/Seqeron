using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.8, the pass over generated sections (default set, small n): the structure pass reads its arrays through readers, so the closed forms of S2.1 (<c>a^n</c>, <c>(a^k b)*</c>: suffix array, LCP array, packed child cells, PSI, the RMQ levels, the
/// header statistics, the symbol counts) run through it at both widths of the stored position and at every size of a chunk and of the stack. That is a check of the pass against an independent oracle (the closed forms are proved against the definition and the
/// in-memory index by <c>ClosedFormSelfTests</c>) and of the closed forms against the pass; the same generators run the pass at 2^31 + 10 symbols in <see cref="StructureGeneratedLargeTests"/>. A reader that is patched at one element is a damaged section: it
/// is refused.
/// </summary>
[TestFixture]
public class StructureGeneratedTests
{
    [TearDown]
    public void RestoreTuning() => SesaVerifierTuning.Reset();

    public static IEnumerable<ClosedFormText> Forms()
    {
        foreach (long n in new long[] { 1, 2, 3, 10, 100, 300 }) yield return new PowerOfA(n);
        foreach ((long n, int k) in new[] { (40L, 1), (200L, 3), (257L, 5), (1000L, 7), (2001L, 20), (777L, 1) }) yield return new PeriodicAkB(n, k);
    }

    private static string Describe(ClosedFormText f) => f.ToString();

    private static void AssertNothingLeft(string work) => Assert.That(Directory.Exists(work) ? Directory.GetFileSystemEntries(work) : [], Is.Empty, "the work directory is left as it was");

    [Test]
    public void TheGeneratedSections_OfEveryClosedForm_AreAccepted_AtBothWidths_AndEverySizeOfAChunkAndOfTheStack([ValueSource(nameof(Forms))] ClosedFormText f)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        using GeneratedText text = GeneratedText.Of(f);
        foreach ((int chunk, int stack) in new[] { (1, 2), (7, 3), (64, 5), (1 << 22, 1 << 22) })
        {
            SesaVerifierTuning.ChunkSymbols = chunk;
            SesaVerifierTuning.StackEntries = stack;
            StructureResult r4 = StructurePass.Run(GeneratedStructure.Width4(text, work: work));
            StructureResult r5 = StructurePass.Run(GeneratedStructure.Width5(text, work: work));
            Assert.That(r4.SaScans, Is.EqualTo(2), $"{Describe(f)} chunk {chunk}");
            Assert.That(r5.SaScans, Is.EqualTo(2));
            StructurePass.Run(GeneratedStructure.Width4(text, psi: false, rmq: false, work: work));
        }
        AssertNothingLeft(work);
    }

    [Test]
    public void TheSuffixArrayStage_LeavesEveryBitOfTheBitmapSet_TheEmptySuffixIncluded_AndNoBitBeyondTheText([ValueSource(nameof(Forms))] ClosedFormText f)
    {
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W5>> input = GeneratedStructure.Width5(text);
        var bits = new ulong[StructurePass.BitmapWords(f.Length)];
        long scans = 0;
        StructurePass.CheckSuffixArray(input, bits, ref scans);
        long rows = f.Length + 1;
        Assert.That(scans, Is.EqualTo(1));
        for (long i = 0; i < bits.Length * 64L; i++)
            Assert.That((bits[i >> 6] & StructureTuples.Bit(i)) != 0, Is.EqualTo(i < rows), $"bit {i} of the bitmap of a text of {f.Length} symbols (positions 0..n - 1 and the empty suffix n are set, nothing above)");
    }

    [Test]
    public void TheChildStage_ReportsThePeakOfItsStack_InFramesOf32Bytes([Values(4, 5)] int width)
    {
        // a^n is a chain of n nested intervals: the stack holds the root and the n intervals at its deepest, and nothing is spilled while the room suffices
        var f = new PowerOfA(100);
        using var dir = new TempDir();
        using GeneratedText text = GeneratedText.Of(f);
        var written = new ulong[StructurePass.BitmapWords(f.Length)];
        SesaVerifierTuning.StackEntries = 1_000;
        using var scratch = new StructurePass.ScratchDirectory(dir.Sub("work"));
        long bytes = width == 4 ? StructureChildCheck.Run(GeneratedStructure.Width4(text), written, scratch) : StructureChildCheck.Run(GeneratedStructure.Width5(text), written, scratch);
        Assert.That(bytes, Is.InRange(32L * 100, 32L * 102), "100 nested intervals and the root, 32 bytes each");
        Assert.That(Directory.Exists(dir.Sub("work")), Is.False, "nothing was spilled: no directory was made");
    }

    [Test]
    public void TheNodeCountOfTheHeader_IsTheOneThePassRecomputes([ValueSource(nameof(Forms))] ClosedFormText f)
    {
        using var dir = new TempDir();
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W5>> input = GeneratedStructure.Width5(text, work: dir.Sub("work"));
        Assert.DoesNotThrow(() => StructurePass.Run(input));
        StructureInput<PosGen<W5>> wrong = GeneratedStructure.Width5(text, work: dir.Sub("work"));
        Assert.That(() => StructurePass.Run(new StructureInput<PosGen<W5>> { N = wrong.N, Sigma = wrong.Sigma, Letters = wrong.Letters, Counts = wrong.Counts, Text = wrong.Text, Lcp = wrong.Lcp, Sa = wrong.Sa, Child = wrong.Child, Psi = wrong.Psi, HasPsi = true, PsiPrimaryRow = wrong.PsiPrimaryRow, NodeCount = wrong.NodeCount + 1, LrsDepth = wrong.LrsDepth, LrsRank = wrong.LrsRank, RmqEntry = wrong.RmqEntry, RmqFanout = wrong.RmqFanout, WorkDirectory = dir.Sub("work") }), Throws.TypeOf<InvalidDataException>().With.Message.Contains("NODE_COUNT"));
    }

    // ------------------------------------------------------------------------------------------------ damage of a generated section

    private static IEnumerable<long> Places(long rows) => new[] { 1L, 2L, rows / 3, rows / 2, rows - 2, rows - 1 }.Where(r => r >= 1 && r < rows).Distinct();

    [Test]
    public void APatchedSuffixArray_IsRefused_AtAnyRank([Values(4, 5)] int width)
    {
        var f = new PeriodicAkB(400, 3);
        using var dir = new TempDir();
        using GeneratedText text = GeneratedText.Of(f);
        SesaVerifierTuning.ChunkSymbols = 50;
        foreach (long rank in Places(f.Length + 1))
        {
            long truth = f.SuffixAt(rank);
            ulong other = (ulong)((truth + 1) % f.Length);
            if (width == 4)
            {
                StructureInput<PosGen<W4>> good = GeneratedStructure.Width4(text, work: dir.Sub("w"));
                var input = GeneratedStructure.Make(text, good.Lcp, Patch.At(good.Sa, rank, other), Patch.None(good.Child), Patch.None(good.Psi), true, true, dir.Sub("w"));
                Assert.That(() => StructurePass.Run(input), Throws.TypeOf<InvalidDataException>(), $"SA[{rank}]");
            }
            else
            {
                StructureInput<PosGen<W5>> good = GeneratedStructure.Width5(text, work: dir.Sub("w"));
                var input = GeneratedStructure.Make(text, good.Lcp, Patch.At(good.Sa, rank, other), Patch.None(good.Child), Patch.None(good.Psi), true, true, dir.Sub("w"));
                Assert.That(() => StructurePass.Run(input), Throws.TypeOf<InvalidDataException>(), $"SA[{rank}]");
            }
        }
        AssertNothingLeft(dir.Sub("w"));
    }

    [Test]
    public void APatchedChildCell_OrPsiEntry_IsRefused_AtAnyRank([Values(4, 5)] int width, [Values(false, true)] bool psiSection)
    {
        GenSection section = psiSection ? GenSection.Psi : GenSection.ChildPacked;
        var f = new PeriodicAkB(400, 3);
        using var dir = new TempDir();
        using GeneratedText text = GeneratedText.Of(f);
        SesaVerifierTuning.ChunkSymbols = 50;
        foreach (long rank in Places(f.Length + 1).Append(0L))
        {
            if (width == 4)
            {
                StructureInput<PosGen<W4>> good = GeneratedStructure.Width4(text, work: dir.Sub("w"));
                PosGen<W4> inner = section == GenSection.Psi ? good.Psi : good.Child;
                PatchedReader<PosGen<W4>> patched = Patch.At(inner, rank, inner.Get(rank) ^ 1);
                var input = section == GenSection.Psi
                    ? GeneratedStructure.Make(text, good.Lcp, Patch.None(good.Sa), Patch.None(good.Child), patched, true, true, dir.Sub("w"))
                    : GeneratedStructure.Make(text, good.Lcp, Patch.None(good.Sa), patched, Patch.None(good.Psi), true, true, dir.Sub("w"));
                Assert.That(() => StructurePass.Run(input), Throws.TypeOf<InvalidDataException>(), $"{section}[{rank}]");
            }
            else
            {
                StructureInput<PosGen<W5>> good = GeneratedStructure.Width5(text, work: dir.Sub("w"));
                PosGen<W5> inner = section == GenSection.Psi ? good.Psi : good.Child;
                PatchedReader<PosGen<W5>> patched = Patch.At(inner, rank, inner.Get(rank) ^ 1);
                var input = section == GenSection.Psi
                    ? GeneratedStructure.Make(text, good.Lcp, Patch.None(good.Sa), Patch.None(good.Child), patched, true, true, dir.Sub("w"))
                    : GeneratedStructure.Make(text, good.Lcp, Patch.None(good.Sa), patched, Patch.None(good.Psi), true, true, dir.Sub("w"));
                Assert.That(() => StructurePass.Run(input), Throws.TypeOf<InvalidDataException>(), $"{section}[{rank}]");
            }
        }
        AssertNothingLeft(dir.Sub("w"));
    }

    [Test]
    public void APatchedLcpEntry_IsRefused_AtAnyRank_ByTheFirstPassThatReadsIt([Values(-1, 1)] int delta)
    {
        var f = new PeriodicAkB(400, 3);
        using var dir = new TempDir();
        using GeneratedText text = GeneratedText.Of(f);
        SesaVerifierTuning.ChunkSymbols = 50;
        foreach (long rank in Places(f.Length + 1))
        {
            long truth = f.Lcp(rank);
            if (truth + delta < 0) continue;
            CompactLcp lcp = CompactLcp.FromReaders(LcpKind.U32, new PatchedReader<PosGen<W4>>(new PosGen<W4>(f, GenSection.LcpBase), rank, (ulong)(truth + delta)), new PosGen<W4>(f, GenSection.LcpPairsOfPowerOfA, long.MaxValue), isChecked: true);
            StructureInput<PosGen<W4>> good = GeneratedStructure.Width4(text, work: dir.Sub("w"));
            var input = GeneratedStructure.Make(text, lcp, Patch.None(good.Sa), Patch.None(good.Child), Patch.None(good.Psi), true, true, dir.Sub("w"));
            Assert.That(() => StructurePass.Run(input), Throws.TypeOf<InvalidDataException>(), $"LCP[{rank}] {delta:+0;-0}");
        }
        AssertNothingLeft(dir.Sub("w"));
    }

    [Test]
    public void ARmqLevel_WithOneEntryChanged_IsRefused_AtEveryLevel()
    {
        var f = new PeriodicAkB(5000, 3);
        using var dir = new TempDir();
        using GeneratedText text = GeneratedText.Of(f);
        var levels = new PosGen<W5>(f, GenSection.Rmq);
        Assert.That(levels.Count, Is.GreaterThan(100));
        foreach (long entry in new[] { 0L, 1L, levels.Count / 2, levels.Count - 2, levels.Count - 1 })
        {
            StructureInput<PosGen<W5>> good = GeneratedStructure.Width5(text, work: dir.Sub("w"));
            var input = GeneratedStructure.Make(text, good.Lcp, good.Sa, good.Child, good.Psi, true, false, dir.Sub("w"));
            var damaged = new StructureInput<PosGen<W5>>
            {
                N = input.N, Sigma = input.Sigma, Letters = input.Letters, Counts = input.Counts, Text = input.Text, Lcp = input.Lcp, Sa = input.Sa, Child = input.Child, Psi = input.Psi, HasPsi = true, PsiPrimaryRow = input.PsiPrimaryRow,
                NodeCount = input.NodeCount, LrsDepth = input.LrsDepth, LrsRank = input.LrsRank, RmqFanout = SesaFormat.RmqFanout, WorkDirectory = dir.Sub("w"),
                RmqEntry = i => i == entry ? (long)levels.Get(i) + 1 : (long)levels.Get(i),
            };
            Assert.That(() => StructurePass.Run(damaged), Throws.TypeOf<InvalidDataException>().With.Message.Contains("RMQ"), $"entry {entry}");
        }
    }
}
