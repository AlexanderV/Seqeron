using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// DELLY's short-read calling of one sample (SV-BREAKPOINT-001): paired-end calls, their merge with split-read
/// calls, genotyping and the support filter. Expected rows are the VCF fields written by the unmodified DELLY 2.8.5
/// binary (<c>delly sr</c>, built from the v2.8.5 sources) for the reference and records of
/// <see cref="DellyCallScenario"/>.
/// </summary>
[TestFixture]
public class StructuralVariantAnalyzer_DellyCall_Tests
{
    private static readonly string[] DellyRows =
    {
        "chr1 3000 C <DEL> 480 PASS PRECISE END=3801 POS2=.:. PE=6 MAPQ=60 CI=-2,2;-2,2 SR=2 SRMAPQ=60 INSLEN=0 HOMLEN=2 CONSBP=35 GT=0/1 PL=35,0,60 GQ=35 FT=PASS RC=3136,3198,3193 RDCN=1 DR=7 DV=6 RR=3 RV=2",
        "chr1 6000 AGAGGCAAGTAATGGTGTCCTGTTCCGAAATAGCGCTGAAGTTATGTCTGAGGTAAGTAGAATCTCTTCCTACGGCGAATCCCACAGAGATCTCTTCCGGACAGATGCTTAAAACGAATTGTTTCCTTAGCCGAGAGTTGTACCCCAAAAC A 180 PASS PRECISE END=6150 POS2=.:. PE=0 MAPQ=0 CI=-1,1;-1,1 SR=3 SRMAPQ=60 INSLEN=0 HOMLEN=0 CONSBP=38 GT=1/1 PL=150,18,0 GQ=18 FT=PASS RC=525,4,552 RDCN=0 DR=0 DV=0 RR=0 RV=6",
        "chr1 8001 T <DUP> 420 PASS PRECISE END=8600 POS2=.:. PE=5 MAPQ=60 CI=-3,3;-3,3 SR=2 SRMAPQ=60 INSLEN=0 HOMLEN=2 CONSBP=38 GT=0/1 PL=51,0,101 GQ=51 FT=PASS RC=2374,7076,2390 RDCN=3 DR=14 DV=5 RR=5 RV=3",
        "chr1 11000 T <INV> 420 PASS PRECISE END=11700 POS2=.:. PE=5 MAPQ=60 CI=-2,2;-2,2 SR=2 SRMAPQ=60 INSLEN=0 HOMLEN=1 CONSBP=38 GT=0/1 PL=60,0,35 GQ=35 FT=PASS RC=2775,5433,2791 RDCN=2 DR=7 DV=5 RR=2 RV=3",
        "chr1 11001 A <INV> 480 PASS PRECISE END=11701 POS2=.:. PE=6 MAPQ=60 CI=-2,2;-2,2 SR=2 SRMAPQ=60 INSLEN=0 HOMLEN=1 CONSBP=37 GT=0/1 PL=38,0,38 GQ=35 FT=PASS RC=2772,5435,2793 RDCN=2 DR=7 DV=6 RR=2 RV=2",
        "chr1 13962 A <DEL> 240 PASS IMPRECISE END=15009 POS2=.:. PE=4 MAPQ=60 CI=-93,93;-93,93 SR=. SRMAPQ=. INSLEN=. HOMLEN=1 CONSBP=. GT=0/1 PL=207,0,387 GQ=10000 FT=PASS RC=20,20,19 RDCN=1 DR=7 DV=4 RR=0 RV=0",
        "chr2 3001 A ]chr1:19000]A 720 PASS PRECISE END=3001 POS2=chr1:19000 PE=10 MAPQ=60 CI=-3,3;-3,3 SR=2 SRMAPQ=60 INSLEN=0 HOMLEN=3 CONSBP=43 GT=0/1 PL=54,0,79 GQ=54 FT=PASS RC=2542,6370,3828 RDCN=2 DR=10 DV=10 RR=4 RV=3",
    };

    private static readonly string[] Order = { "chr1", "chr2" };

    private static string Row(DellyStructuralVariant c)
    {
        var b = c.Breakpoint;
        bool translocation = b.Type == SVType.Translocation;
        string P(int value) => c.Precise ? value.ToString() : ".";
        return $"{b.Chromosome1} {b.Position1} {c.ReferenceAllele} {c.AlternateAllele} {(int)b.Quality} {c.Filter} " +
               $"{(c.Precise ? "PRECISE" : "IMPRECISE")} END={c.End} " +
               $"POS2={(translocation ? b.Chromosome2 : ".")}:{(translocation ? b.Position2.ToString() : ".")} " +
               $"PE={c.PairedEndSupport} MAPQ={c.PairedEndMapQuality} " +
               $"CI={c.ConfidenceIntervalPosition.Low},{c.ConfidenceIntervalPosition.High};" +
               $"{c.ConfidenceIntervalEnd.Low},{c.ConfidenceIntervalEnd.High} " +
               $"SR={P(c.SplitReadSupport)} SRMAPQ={P(c.SplitReadMapQuality)} INSLEN={P(c.InsertionLength)} " +
               $"HOMLEN={(c.Precise || c.HomologyLength > 0 ? c.HomologyLength.ToString() : ".")} " +
               $"CONSBP={P(c.ConsensusBreakpoint)} GT={c.Genotype} PL={string.Join(",", c.PhredLikelihoods!)} " +
               $"GQ={c.GenotypeQuality} FT={c.GenotypeFilter} RC={c.LeftReadCount},{c.ReadCount},{c.RightReadCount} " +
               $"RDCN={c.CopyNumber} DR={c.ReferencePairs} DV={c.VariantPairs} " +
               $"RR={c.ReferenceJunctionReads} RV={c.VariantJunctionReads}";
    }

    [Test]
    public void CallStructuralVariants_WritesDellysRecords()
    {
        var (reference, records) = DellyCallScenario.Build();

        var calls = CallStructuralVariants(records, reference, Order);

        Assert.That(calls.Select(Row), Is.EqualTo(DellyRows));
        Assert.That(calls.Where(c => c.Precise).Select(c => c.AlignmentQuality), Is.All.EqualTo(1.0));
        Assert.That(calls.Where(c => !c.Precise).Select(c => c.Consensus), Is.All.Null);
    }

    [Test]
    public void CallStructuralVariants_RecordOrderDoesNotMatter()
    {
        var (reference, records) = DellyCallScenario.Build();
        var sorted = records.OrderBy(r => r.ReferenceName, StringComparer.Ordinal).ThenBy(r => r.Position).ToList();

        var calls = CallStructuralVariants(sorted, reference, Order);

        Assert.That(calls.Select(Row), Is.EqualTo(DellyRows));
    }

    // Two MAPQ-3 pairs make a paired-end cluster, but genotyping reads only MAPQ >= 5, so DELLY drops the call.
    [Test]
    public void CallStructuralVariants_DropsCallsWithoutTwoVariantObservationsAfterGenotyping()
    {
        var (reference, records) = DellyCallScenario.Build();
        var raised = records.Select(r => r.MappingQuality == 3 ? r with { MappingQuality = 5 } : r).ToList();

        var calls = CallStructuralVariants(records, reference, Order);
        var withHigherQuality = CallStructuralVariants(raised, reference, Order);

        bool Weak(DellyStructuralVariant c) => c.Breakpoint.Position1 is > 20_000 and < 22_000;
        Assert.That(calls.Any(Weak), Is.False);
        var weak = withHigherQuality.Single(Weak);
        Assert.Multiple(() =>
        {
            Assert.That(weak.Precise, Is.False);
            Assert.That(weak.Filter, Is.EqualTo("LowQual"));
            Assert.That(weak.PairedEndSupport, Is.EqualTo(2));
            Assert.That(weak.VariantPairs, Is.EqualTo(2));
        });
    }

    [Test]
    public void CallStructuralVariants_WithoutPairedEndLibraryKeepsSplitReadCalls()
    {
        var (reference, records) = DellyCallScenario.Build();

        var calls = CallStructuralVariants(records, reference, Order, new DellyLibrary(100, 0, 0));

        Assert.That(calls, Is.Not.Empty);
        Assert.That(calls.Select(c => (c.Precise, c.PairedEndSupport, c.VariantPairs)), Is.All.EqualTo((true, 0, 0)));
    }

    [Test]
    public void CallStructuralVariants_GivenTheEstimatedLibraryGivesTheSameCalls()
    {
        var (reference, records) = DellyCallScenario.Build();
        var library = new DellyLibrary(100, Median(records), Deviation(records));

        var calls = CallStructuralVariants(records, reference, Order, library);

        Assert.That(calls.Select(Row), Is.EqualTo(DellyRows));

        static List<int> Inserts(List<SequenceIO.SamRecord> all) => all
            .Where(r => (r.Flag & (0x80 | 0x800)) == 0 && r.MateReferenceName == "=")
            .Select(r => Math.Abs(r.TemplateLength)).Order().ToList();
        static int Median(List<SequenceIO.SamRecord> all) => Inserts(all)[Inserts(all).Count / 2];
        static int Deviation(List<SequenceIO.SamRecord> all)
        {
            int median = Median(all);
            var deviations = Inserts(all).Select(i => Math.Abs(i - median)).Order().ToList();
            return deviations[deviations.Count / 2];
        }
    }

    [Test]
    public void CallStructuralVariants_RejectsUnusableInput()
    {
        var (reference, records) = DellyCallScenario.Build();

        Assert.Multiple(() =>
        {
            Assert.That(() => CallStructuralVariants(null!, reference), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CallStructuralVariants(records, null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CallStructuralVariants(records.Take(100), reference),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("1000 reads"));
            Assert.That(() => CallStructuralVariants(records, new Dictionary<string, string> { ["chr1"] = reference["chr1"] }),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("chr2"));
            Assert.That(() => CallStructuralVariants(records, reference, Order, new DellyLibrary(0, 0, 0)),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }

    [Test]
    public void CallStructuralVariants_NoRecordsWithAGivenLibraryGivesNoCalls()
    {
        var calls = CallStructuralVariants(Array.Empty<SequenceIO.SamRecord>(), new Dictionary<string, string>(),
            library: new DellyLibrary(100, 400, 10));

        Assert.That(calls, Is.Empty);
    }
}
