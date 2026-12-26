// SV-CNV-001 — absolute copy number with purity, ploidy and sex (CNVkit `call -m clonal`).
// Expected values were produced by CNVkit 0.9.14 (pip): cnvlib.call.do_call(cnarr, variants, "clonal", ploidy,
// purity, is_haploid_x_reference, is_sample_female) and call.absolute_expect on the five segments below, every one
// with BAF 0.8.

using Seqeron.Genomics.Annotation;
using A = Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class StructuralVariantAnalyzer_CallCopyNumbers_Tests
{
    private static readonly (string Chromosome, double Log2)[] Rows =
        [("chr1", 0.3), ("chr1", -20.0), ("chrX", 0.0), ("chrY", 0.0), ("chrX", -1.0)];

    private static List<A.CopyNumberSegment> Segments() =>
        Rows.Select((r, i) => new A.CopyNumberSegment(r.Chromosome, i * 1000, i * 1000 + 99, r.Log2, 2, 0.8, 5))
            .ToList();

    private static IEnumerable<TestCaseData> CnvKitCases()
    {
        yield return new TestCaseData(2.0, 0.6, true, false, new[] { 3, 0, 2, 2, 0 },
            new[] { 0.4701366697947143, -9.965784284662087, 0.0, 0.7369655941662062, -2.5849625007211565 }, 1.0,
            new[] { 2, 2, 2, 0, 2 }).SetName("Female_Purity06_Diploid");
        yield return new TestCaseData(2.0, 0.6, false, true, new[] { 3, 0, 1, 1, 0 },
            new[] { 0.4701366697947143, -9.965784284662087, 0.0, 0.0, -2.5849625007211565 }, 1.0,
            new[] { 2, 2, 1, 1, 1 }).SetName("Male_MaleReference_Purity06");
        yield return new TestCaseData(3.0, 1.0, false, false, new[] { 4, 0, 3, 2, 2 },
            new[] { 0.3, -20.0, 0.0, 0.0, -1.0 }, 0.8,
            new[] { 3, 3, 1, 1, 1 }).SetName("Male_PureTriploid");
        yield return new TestCaseData(3.0, 0.5, false, true, new[] { 4, 0, 1, 1, 0 },
            new[] { 0.5482282960228091, -9.965784284662087, -0.5849625007211563, -0.5849625007211563, -8.965784284662087 },
            1.0, new[] { 3, 3, 1, 1, 1 }).SetName("Male_MaleReference_TriploidPurity05");
        yield return new TestCaseData(4.0, 0.8, true, false, new[] { 5, 0, 4, 2, 2 },
            new[] { 0.3661744933803782, -9.965784284662087, 0.0, 0.3219280948873623, -1.4150374992788437 }, 0.875,
            new[] { 4, 4, 4, 0, 4 }).SetName("Female_TetraploidPurity08");
    }

    [TestCaseSource(nameof(CnvKitCases))]
    public void CallCopyNumbers_MatchesCnvKit(
        double ploidy, double purity, bool female, bool maleReference,
        int[] copies, double[] log2, double baf, int[] expected)
    {
        var options = new A.CopyNumberCallOptions
        {
            Ploidy = ploidy, Purity = purity, IsSampleFemale = female, IsHaploidXReference = maleReference
        };

        var called = A.CallCopyNumbers(Segments(), options).ToList();

        Assert.That(called.Select(s => s.CopyNumber), Is.EqualTo(copies));
        Assert.That(called.Select(s => s.LogRatio), Is.EqualTo(log2).Within(1e-12));
        Assert.That(called.Select(s => s.BAlleleFrequency), Is.All.EqualTo(baf).Within(1e-12));

        // export vcf: a CNV wherever cn differs from the expected copies of the chromosome.
        var cnvs = A.IdentifyCNVs(called, options).ToList();
        var changed = Enumerable.Range(0, Rows.Length).Where(i => copies[i] != expected[i]).ToList();
        Assert.That(cnvs.Select(c => c.Start), Is.EqualTo(changed.Select(i => i * 1000)));
        Assert.That(cnvs.Select(c => c.Type), Is.EqualTo(
            changed.Select(i => copies[i] < expected[i] ? A.SVType.Deletion : A.SVType.Duplication)));
    }

    [Test]
    public void CallCopyNumbers_WithoutSex_TreatsSexChromosomesAsAutosomes()
    {
        var called = A.CallCopyNumbers(Segments()).ToList();

        Assert.That(called.Select(s => s.CopyNumber), Is.EqualTo(new[] { 2, 0, 2, 2, 1 }));
        Assert.That(called.Select(s => s.LogRatio), Is.EqualTo(Rows.Select(r => r.Log2)));
    }

    // cnvlib/call.py with diploid_parx_genome="grch38" and purity 0.6 (male sample, female reference): the PAR1 X
    // segment is called as an autosome, the segment outside it against 1 expected copy.
    [Test]
    public void CallCopyNumbers_PseudoAutosomalX_IsDiploid()
    {
        var segments = new[]
        {
            new A.CopyNumberSegment("chrX", 100_000, 200_000, 0.0, 2, double.NaN, 5),
            new A.CopyNumberSegment("chrX", 5_000_000, 6_000_000, 0.0, 2, double.NaN, 5)
        };
        var options = new A.CopyNumberCallOptions { Purity = 0.6, IsSampleFemale = false, DiploidParXGenome = "grch38" };

        var called = A.CallCopyNumbers(segments, options).ToList();

        // n = (2 - 2 * 0.4) / 0.6 = 2; outside the PAR (2 - 1 * 0.4) / 0.6 = 2.67 -> 3.
        Assert.That(called.Select(s => s.CopyNumber), Is.EqualTo(new[] { 2, 3 }));
        Assert.That(A.IdentifyCNVs(called, options).Select(c => c.Start), Is.EqualTo(new[] { 5_000_000 }));
    }

    [Test]
    public void CallCopyNumbers_InvalidOptions_Throw()
    {
        void Call(A.CopyNumberCallOptions o) => A.CallCopyNumbers(Segments(), o);

        Assert.Throws<ArgumentOutOfRangeException>(() => Call(new() { Ploidy = 0.5 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Call(new() { Purity = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => Call(new() { Purity = 1.1 }));
        Assert.Throws<ArgumentException>(() => Call(new() { IsHaploidXReference = true }));
        Assert.Throws<ArgumentException>(() => Call(new() { IsSampleFemale = true, DiploidParXGenome = "mm10" }));
    }

    [Test]
    public void DetectCNV_NegativeDepth_Throws()
    {
        // A negative window mean used to be reported as a homozygous deletion (CN 0).
        Assert.Throws<ArgumentOutOfRangeException>(() => A.DetectCNV([10, 10, -10, -10], windowSize: 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => A.DetectCNV([10, -1, 10, 10], windowSize: 2, referenceDepth: 10));
    }
}
