using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.8: the sparse shells (the container of <c>a^n</c> with real data at the two ends and holes between, valid at <c>Header</c> and <c>Sections</c>) opened at the <c>Structure</c> level at every size around the borders of the 32-bit numbers and of the
/// 4-byte width (category <c>Large</c>, explicit). Each is refused as damaged by the stage that reads the zero suffix array (the order of rank 4095 and 4096 does not hold), never for the length of the text (S1: <c>NotSupportedException</c> above 2^31 - 3 symbols).
/// What a shell cannot prove: the middle of the text (it is a hole), the speed of a pass over real data; the stages over the generated sections are in <see cref="StructureStagesLargeTests"/>.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class StructureShellLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;

    private static string ScratchRoot => Path.Combine(Directory, "structure-scratch");

    public static IEnumerable<long> ShellSizes() => [TwoTo31 - 3, TwoTo31 - 2, TwoTo31 - 1, TwoTo31, TwoTo31 + 1, TwoTo31 + 10, TwoTo32 - 4, TwoTo32 - 3, TwoTo32 + 10];

    [TestCaseSource(nameof(ShellSizes))]
    public void AShell_IsFoundDamaged_AtEverySizeAroundTheBordersOfTheWidths(long n)
    {
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f);
        string path = WriteContainer("shell", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
        InvalidDataException? e = Assert.Throws<InvalidDataException>(() => SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = ScratchRoot }).Dispose());
        Assert.That(e!.Message, Does.Not.Contain("POS_WIDTH").And.Not.Contain("too long"));
        Assert.That(e.Message, Does.Contain("suffix"), $"n = {n}: {e.Message}");
        Assert.That(System.IO.Directory.Exists(ScratchRoot) ? System.IO.Directory.GetFileSystemEntries(ScratchRoot) : [], Is.Empty);
    }
}
