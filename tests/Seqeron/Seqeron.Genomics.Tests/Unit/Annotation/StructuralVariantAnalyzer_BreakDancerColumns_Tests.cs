using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// BreakDancerMax mapping-quality filter, per-library support / copy-number / allele-frequency columns and -t
/// (SV-DETECT-001). Expected values are the output of <c>breakdancer-max -h -y -1</c> (built from genome/breakdancer
/// master) with -a, -t and -q 10 on BAM files holding the same reads (read length 100).
/// </summary>
[TestFixture]
public class StructuralVariantAnalyzer_BreakDancerColumns_Tests
{
    private const string BamA = "t/s.bam";
    private const string BamB = "t/t.bam";

    private static (string, string, int, char, string, int, char, int) Pair(
        string id, string chr1, int pos1, string chr2, int pos2, int insert) =>
        (id, chr1, pos1, '+', chr2, pos2, '-', insert);

    /// <summary>Two libraries: concordant background, a heterozygous-looking deletion and a translocation.</summary>
    private static List<PairedEndLibrary> Libraries(bool qualities = true)
    {
        var a = new List<(string, string, int, char, string, int, char, int)>();
        var b = new List<(string, string, int, char, string, int, char, int)>();
        for (int p = 0; p < 20000; p += 40)
            a.Add(Pair($"ca{p}", "chr1", p, "chr1", p + 300, 400));
        for (int p = 7; p < 20000; p += 90)
            b.Add(Pair($"cb{p}", "chr1", p, "chr1", p + 350, 450));

        var qa = Enumerable.Repeat((60, 60), a.Count).ToList();
        foreach (var (offset, quality, i) in new[] { (0, 60, 0), (13, 60, 1), (29, 20, 2), (41, 60, 3) })
        {
            a.Add(Pair($"d{i}", "chr1", 4700 + offset, "chr1", 8050 + offset, 3450));
            qa.Add((quality, 60));
        }

        b.Add(Pair("e0", "chr1", 4712, "chr1", 8052, 3440));
        b.Add(Pair("e1", "chr1", 4738, "chr1", 8078, 3440));
        foreach (var offset in new[] { 0, 11, 25 })
        {
            a.Add(Pair($"t{offset}", "chr1", 12000 + offset, "chr2", 3000 + offset, 0));
            qa.Add((60, 60));
        }

        return new List<PairedEndLibrary>
        {
            new(a, 400, 30) { Name = "a", BamFile = BamA, MappingQualities = qualities ? qa : null },
            new(b, 450, 40) { Name = "b", BamFile = BamB }
        };
    }

    private static List<StructuralVariant> Detect(
        List<PairedEndLibrary> libraries, int quality = 35, bool translocationsOnly = false, bool perLibrary = false) =>
        DetectSVs(libraries, minScore: -1, readLength: 100, minMappingQuality: quality,
            transchromosomalOnly: translocationsOnly, perLibraryCopyNumber: perLibrary).ToList();

    [Test]
    public void DetectSVs_PerBamColumns_MatchBreakDancer()
    {
        var calls = Detect(Libraries());

        Assert.That(calls, Has.Count.EqualTo(2));
        var deletion = calls[0];
        Assert.Multiple(() =>
        {
            Assert.That((deletion.Chromosome, deletion.Start, deletion.End, deletion.Type),
                Is.EqualTo(("chr1", 4836, 8050, SVType.Deletion)));
            Assert.That((deletion.SizeEstimate, deletion.Quality, deletion.SupportingReads), Is.EqualTo((3026, 99.0, 5)));
            Assert.That(deletion.Libraries!.Select(l => (l.Library, l.SupportingPairs)),
                Is.EqualTo(new[] { (BamA, 3), (BamB, 2) }));
            Assert.That(deletion.Libraries![0].CopyNumber, Is.EqualTo(2.03).Within(0.005));
            Assert.That(deletion.Libraries![1].CopyNumber, Is.EqualTo(2.04).Within(0.005));
            Assert.That(deletion.AlleleFrequency, Is.EqualTo(-0.0165592).Within(1e-6));
        });

        var translocation = calls[1];
        Assert.Multiple(() =>
        {
            Assert.That((translocation.Start, translocation.End, translocation.Chromosome2, translocation.Quality),
                Is.EqualTo((12025, 3000, "chr2", 86.0)));
            Assert.That(translocation.Libraries, Is.EqualTo(new[] { new LibrarySupport(BamA, 3, null) }));
            // BreakDancer prints a number computed across two chromosomes here; not reported.
            Assert.That(translocation.AlleleFrequency, Is.Null);
        });
    }

    [Test]
    public void DetectSVs_PerLibraryColumns_UseLibraryNames()
    {
        var deletion = Detect(Libraries(), perLibrary: true)[0];

        Assert.Multiple(() =>
        {
            Assert.That(deletion.Libraries!.Select(l => (l.Library, l.SupportingPairs)), Is.EqualTo(new[] { ("a", 3), ("b", 2) }));
            Assert.That(deletion.Libraries![0].CopyNumber, Is.EqualTo(2.03).Within(0.005));
            Assert.That(deletion.Libraries![1].CopyNumber, Is.EqualTo(2.04).Within(0.005));
        });
    }

    [Test]
    public void DetectSVs_MappingQuality_DropsTheMate()
    {
        // The pair d2 has one mate of quality 20: unsupported at -q 35, supporting at -q 10 or without qualities.
        var lowered = Detect(Libraries(), quality: 10)[0];
        var unfiltered = Detect(Libraries(qualities: false))[0];
        var atThreshold = Detect(Libraries(), quality: 20)[0];

        Assert.Multiple(() =>
        {
            Assert.That((lowered.SupportingReads, lowered.SizeEstimate, lowered.Libraries![0].SupportingPairs),
                Is.EqualTo((6, 3030, 4)));
            Assert.That(unfiltered, Is.EqualTo(lowered));
            Assert.That(atThreshold.SupportingReads, Is.EqualTo(5), "quality must be greater than the threshold");
        });
    }

    [Test]
    public void DetectSVs_LibraryMinimumQuality_OverridesTheDefault()
    {
        var libraries = Libraries();
        libraries[0] = libraries[0] with { MinMappingQuality = 10 };

        Assert.That(Detect(libraries)[0].SupportingReads, Is.EqualTo(6));
    }

    [Test]
    public void DetectSVs_TranschromosomalOnly_ReportsTranslocationsWithoutCopyNumber()
    {
        var call = Detect(Libraries(), translocationsOnly: true).Single();

        Assert.Multiple(() =>
        {
            Assert.That((call.Type, call.Start, call.End, call.Quality, call.SupportingReads),
                Is.EqualTo((SVType.Translocation, 12025, 3000, 86.0, 3)));
            Assert.That(call.Libraries, Is.EqualTo(new[] { new LibrarySupport(BamA, 3, null) }));
            Assert.That(call.AlleleFrequency, Is.Null);
        });
    }

    [Test]
    public void DetectSVs_SingleLibraryOverload_TakesQualitiesAndTranschromosomalFlag()
    {
        var library = Libraries()[0];

        var filtered = DetectSVs(library.ReadPairs, 400, 30, minScore: -1, readLength: 100,
            mappingQualities: library.MappingQualities).First();
        var translocations = DetectSVs(library.ReadPairs, 400, 30, minScore: -1, readLength: 100,
            transchromosomalOnly: true).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(filtered.SupportingReads, Is.EqualTo(3));
            Assert.That(filtered.Libraries!.Single().Library, Is.EqualTo("lib1"));
            Assert.That(translocations.Select(c => c.Type), Is.EqualTo(new[] { SVType.Translocation }));
        });
    }

    [Test]
    public void DetectSVs_InvalidLibraryInput_Throws()
    {
        var libraries = Libraries();
        var tooFew = libraries[1] with { MappingQualities = new[] { (60, 60) } };
        var tooMany = libraries[1] with { MappingQualities = Enumerable.Repeat((60, 60), 1000).ToList() };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => DetectSVs(new[] { tooFew }).ToList());
            Assert.Throws<ArgumentException>(() => DetectSVs(new[] { tooMany }).ToList());
            Assert.Throws<ArgumentException>(() => DetectSVs(new[] { libraries[0], libraries[1] with { Name = "a" } }).ToList());
        });
    }
}
