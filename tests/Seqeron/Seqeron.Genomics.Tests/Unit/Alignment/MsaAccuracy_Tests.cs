using System.Globalization;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP116, R15-16): <see cref="MsaAccuracy.Compare"/> - hand-computed homology and column counts from the published definitions (SP / Q of Edgar 2004, modeler score of Sauder et al. 2000,
/// SPFN / SPFP and the compression factor of FastSP, Mirarab &amp; Warnow 2011) and the Q and TC of the installed MUSCLE 5.1 (<c>-qscore</c>; TestData/Alignment/msa_qscore_oracle.tsv).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class MsaAccuracy_Tests
{
    // Reference columns: {A,A,A} {C,C} {A} {G,G,G} {T,T,T} = 3 + 1 + 0 + 3 + 3 = 10 residue pairs.
    // Test columns: {A,A,A} {C,C} {G(s1),A(s2),G(s3)} {G(s2)} {T,T,T} = 10 pairs. Shared: 3 + 1 + 1 (s1-s3 G) + 3 = 8.
    private static readonly string[] Reference = ["AC-GT", "ACAGT", "A--GT"];
    private static readonly string[] Test = ["ACG-T", "ACAGT", "A-G-T"];

    [Test]
    public void Compare_HandComputedCase_CountsAndScores()
    {
        var r = MsaAccuracy.Compare(Reference, Test);
        Assert.Multiple(() =>
        {
            Assert.That((r.SequenceCount, r.ReferenceLength, r.TestLength), Is.EqualTo((3, 5, 5)));
            Assert.That((r.SharedHomologies, r.ReferenceHomologies, r.TestHomologies), Is.EqualTo((8L, 10L, 10L)));
            Assert.That((r.ReferenceAlignedColumns, r.TestAlignedColumns, r.ReferenceSingletonColumns, r.TestSingletonColumns), Is.EqualTo((4L, 4L, 1L, 1L)));
            Assert.That((r.CorrectColumns, r.ExactlyCorrectColumns), Is.EqualTo((3L, 3L)));
            Assert.That(r.SumOfPairs, Is.EqualTo(0.8));
            Assert.That(r.Modeler, Is.EqualTo(0.8));
            Assert.That(r.Spfn, Is.EqualTo(0.2).Within(1e-15));
            Assert.That(r.Spfp, Is.EqualTo(0.2).Within(1e-15));
            Assert.That(r.TotalColumn, Is.EqualTo(0.75));
            Assert.That(r.ExactTotalColumn, Is.EqualTo(0.75));
            Assert.That(r.CompressionNaive, Is.EqualTo(1.0));
            Assert.That(r.Compression, Is.EqualTo(1.0));
        });
    }

    [Test]
    public void Compare_OverAlignedTest_TotalColumnOfQscoreAndOfFastSpDiffer()
    {
        // the reference column {s1 A, s2 A} is inside the test column {A, A, C}: correct for BAliBASE / qscore / MUSCLE, not the identical column FastSP asks for
        var r = MsaAccuracy.Compare(["A-", "A-", "-C"], ["A", "A", "C"]);
        Assert.Multiple(() =>
        {
            Assert.That((r.SharedHomologies, r.ReferenceHomologies, r.TestHomologies), Is.EqualTo((1L, 1L, 3L)));
            Assert.That(r.SumOfPairs, Is.EqualTo(1.0));
            Assert.That(r.Modeler, Is.EqualTo(1.0 / 3));
            Assert.That(r.TotalColumn, Is.EqualTo(1.0));
            Assert.That(r.ExactTotalColumn, Is.EqualTo(0.0));
            Assert.That(r.CompressionNaive, Is.EqualTo(0.5));
            Assert.That(r.Compression, Is.EqualTo(0.5));
        });
    }

    [Test]
    public void Compare_PairsRowsByName_AndAcceptsOtherCaseAndGapCharacters()
    {
        var expected = MsaAccuracy.Compare(Reference, Test);
        var r = MsaAccuracy.Compare(Reference, ["a.g~t", "acg?t", "acagt"], ["x", "y", "z"], ["z", "x", "y"]);
        Assert.That(r, Is.EqualTo(expected));
    }

    [Test]
    public void Compare_LowercaseReferenceResidues_AreUnalignedOnlyWhenAsked()
    {
        string[] reference = ["Ac", "Ac"], test = ["AC", "AC"];
        var plain = MsaAccuracy.Compare(reference, test);
        var masked = MsaAccuracy.Compare(reference, test, options: new MsaAccuracyOptions { ReferenceLowercaseUnaligned = true });
        var both = MsaAccuracy.Compare(reference, reference, options: new MsaAccuracyOptions { ReferenceLowercaseUnaligned = true, TestLowercaseUnaligned = true });
        Assert.Multiple(() =>
        {
            Assert.That((plain.ReferenceHomologies, plain.ReferenceUnalignedResidues), Is.EqualTo((2L, 0L)));
            Assert.That((masked.ReferenceHomologies, masked.TestHomologies, masked.ReferenceUnalignedResidues), Is.EqualTo((1L, 2L, 2L)));
            Assert.That(masked.SumOfPairs, Is.EqualTo(1.0));
            Assert.That(masked.Modeler, Is.EqualTo(0.5));
            Assert.That(masked.Compression, Is.EqualTo(2.0 / 3)); // 2 test columns / (1 aligned column + 2 unaligned residues)
            Assert.That((both.SharedHomologies, both.TestHomologies, both.TestUnalignedResidues), Is.EqualTo((1L, 1L, 2L)));
            Assert.That(both.Compression, Is.EqualTo(1.0));
        });
    }

    [Test]
    public void Compare_NothingAligned_ScoresAreNaN()
    {
        var r = MsaAccuracy.Compare(["A-", "-C"], ["A-", "-C"]);
        Assert.Multiple(() =>
        {
            Assert.That(r.SumOfPairs, Is.NaN);
            Assert.That(r.Modeler, Is.NaN);
            Assert.That(r.TotalColumn, Is.NaN);
            Assert.That(r.ExactTotalColumn, Is.NaN);
            Assert.That(r.CompressionNaive, Is.EqualTo(1.0));
        });
    }

    [Test]
    public void Compare_EveryQscoreRun_GivesTheQAndTcOfMuscle()
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.msa_qscore_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var options = new MsaAccuracyOptions { ReferenceLowercaseUnaligned = true };
        int runs = 0;
        var failures = new List<string>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.Length == 0 || line[0] == '#' || line.StartsWith("id\t", StringComparison.Ordinal)) continue;
            var f = line.Split('\t');
            var (referenceNames, referenceRows) = Fasta(OracleEscapes.Unescape(f[1]));
            var (testNames, testRows) = Fasta(OracleEscapes.Unescape(f[2]));
            var r = MsaAccuracy.Compare(referenceRows, testRows, referenceNames, testNames, options);
            runs++;
            // MUSCLE prints %.3g and 0 for an empty denominator
            string q = double.IsNaN(r.SumOfPairs) ? "0" : CFormat.General(r.SumOfPairs, 3), tc = double.IsNaN(r.TotalColumn) ? "0" : CFormat.General(r.TotalColumn, 3);
            if (q != f[3] || tc != f[4]) failures.Add(string.Create(CultureInfo.InvariantCulture, $"{f[0]}: Q {q} / {f[3]}, TC {tc} / {f[4]}"));
        }

        Assert.Multiple(() =>
        {
            Assert.That(runs, Is.EqualTo(600));
            Assert.That(failures, Is.Empty);
        });
    }

    private static (string[] Names, string[] Rows) Fasta(string text)
    {
        var records = text.Split('>', StringSplitOptions.RemoveEmptyEntries).Select(b => b.Split('\n')).ToList();
        return (records.Select(r => r[0]).ToArray(), records.Select(r => string.Concat(r.Skip(1))).ToArray());
    }

    [Test]
    public void Compare_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MsaAccuracy.Compare(null!, Test));
            Assert.Throws<ArgumentNullException>(() => MsaAccuracy.Compare(Reference, null!));
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare([], []));
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, ["ACGT", "ACAGT"]));
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, ["ACG-T", "ACAGT", "A-G-TT"]));
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, ["ACG-T", "ACAGT", "A-C-T"]), "other residues");
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, ["ACG-T", "ACAGT", "A-G--"]), "a residue missing");
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, ["ACG T", "ACAGT", "A-G-T"]), "blank in a row");
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, Test, ["x", "y", "z"]), "names of one side only");
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, Test, ["x", "y", "y"], ["x", "y", "z"]));
            Assert.Throws<ArgumentException>(() => MsaAccuracy.Compare(Reference, Test, ["x", "y", "z"], ["x", "y", "w"]));
            using var cancelled = new CancellationTokenSource();
            cancelled.Cancel();
            Assert.Throws<OperationCanceledException>(() => MsaAccuracy.Compare(Reference, Test, cancellationToken: cancelled.Token));
        });
    }
}
