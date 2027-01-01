// A22b-5 (B10 P31): inputs that used to surface internal exceptions. Reference behaviour: BLAST+ 2.12.0 / BUSCO refuse an empty database ("File ... is empty");
// MUMmer 3.23 delta-filter -u segfaults on an alignment past the declared sequence length and passes it through without -u; it cannot parse coordinates below 1.

using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_InputValidation_Tests
{
    private static readonly (string, string)[] NoSequences = [];

    [Test]
    public void ProteinSearches_EmptyAssembly_ArgumentException()
    {
        (string, string)[] markers = [("g", "MKVLAAGGHW")];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => FindProteinMarkerHits("MKVLAAGGHW", NoSequences));
            Assert.Throws<ArgumentException>(() => FindSplicedProteinHits("MKVLAAGGHW", NoSequences));
            Assert.Throws<ArgumentException>(() => AssessProteinCompleteness(NoSequences, markers));
            Assert.Throws<ArgumentException>(() => AssessSplicedProteinCompleteness(NoSequences, markers));
        });
    }

    [TestCase(-1)]
    [TestCase(3)]
    public void AlignProteinToWindow_MinIntronBelowFour_ArgumentOutOfRange(int minIntron) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignProteinToWindow("MK", "ACGTACGTACGT", minIntron));

    [TestCase("NC_000001")]
    [TestCase("x|contig")]
    public void ClassifyProfileDomainRows_GenomeModeBadTargetName_ArgumentException(string target)
    {
        // two targets: the overlap check parses 'contig:start-end' of both
        IReadOnlyList<HmmerDomainRow> rows = [new(target, 300, 100, 60, 1, 100, 1, 100), new(target + "b", 300, 100, 60, 1, 100, 1, 100)];
        var cut = new Dictionary<string, BuscoProfileCutoff> { ["P"] = new(50, 100, 10) };
        Assert.Throws<ArgumentException>(() => ClassifyProfileDomainRows([("P", rows)], cut, ["P"], proteinsMode: false));
        Assert.DoesNotThrow(() => ClassifyProfileDomainRows([("P", rows)], cut, ["P"], proteinsMode: true));
    }

    private static NucmerAlignment Alignment(int refStart, int refEnd, int refLength) =>
        new("r", "q", refLength, 200, refStart, refEnd, 1, refEnd - refStart + 1, 0, 0, 0, []);

    [Test]
    public void DeltaFilter_AlignmentPastDeclaredLength_RejectedOnlyByMinUnique()
    {
        NucmerAlignment[] a = [Alignment(5, 100, 21)];
        Assert.Throws<ArgumentException>(() => DeltaFilter(a, new DeltaFilterOptions { MinUnique = 0.1 }));
        Assert.That(DeltaFilter(a, new DeltaFilterOptions { OneToOne = true }), Has.Count.EqualTo(1));
        Assert.That(DeltaFilter(a), Has.Count.EqualTo(1));
        // excluded by -l first, so -u never reads it
        Assert.That(DeltaFilter(a, new DeltaFilterOptions { MinLength = 500, MinUnique = 0.1 }), Is.Empty);
    }

    [Test]
    public void DeltaFilter_CoordinateBelowOne_ArgumentException() =>
        Assert.Throws<ArgumentException>(() => DeltaFilter([Alignment(0, 100, 200)]));
}
