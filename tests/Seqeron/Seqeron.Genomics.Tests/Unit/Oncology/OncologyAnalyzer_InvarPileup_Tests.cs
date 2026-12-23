// ONCO-MRD-001 — INVAR pileup preparation
// Source: nrlab-CRUK/INVAR2 6b9ecf36, R/1_parse/formatAndAnnotateMutations.R and createMutationsTable.R, nextflow.config.
// Reference values: unmodified R scripts, tools/review/oracles/B25/mrd_invar2_pileup_oracle.R (same records).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_InvarPileup_Tests
{
    #region FilterInvarPileup

    private static InvarPileupRecord Rec(
        string sample, int position, string? alt, int depth, int refF, int altF, int refR, int altR, double? mqsb = 0.9, string reference = "C") =>
        new(sample, "chr1", position, reference, alt, refF, refR, altF, altR, depth, mqsb);

    private static readonly (string Id, InvarPileupRecord Record)[] Cohort =
    {
        ("pass", Rec("A", 100, "T", 300, 150, 2, 140, 1)),
        ("noAlt", Rec("A", 101, null, 300, 150, 0, 150, 0)),
        ("mqsbMissing", Rec("A", 102, "T", 300, 150, 2, 140, 1, null)),
        ("mqsbAtLimit", Rec("A", 103, "T", 300, 150, 2, 140, 1, 0.01)),
        ("mqsbAbove", Rec("A", 104, "T", 300, 150, 2, 140, 1, 0.0101)),
        ("depth499", Rec("A", 105, "T", 499, 250, 2, 240, 1)),
        ("depth500", Rec("A", 106, "T", 500, 250, 2, 240, 1)),
        ("depth1499", Rec("A", 107, "T", 1499, 750, 2, 740, 1)),
        ("depth1500", Rec("A", 108, "T", 1500, 750, 2, 740, 1)),
        ("snp", Rec("A", 109, "T", 300, 150, 2, 140, 1) with { PopulationAlleleFrequency = 0.0002 }),
        ("ref0", Rec("A", 110, "T", 10, 0, 5, 0, 5)),
        ("ref1", Rec("A", 111, "T", 10, 1, 5, 0, 4)),
        ("ref4", Rec("A", 112, "T", 10, 2, 3, 2, 3)),
        ("ref5", Rec("A", 113, "T", 10, 2, 3, 3, 2)),
        ("cosmicOffTarget", Rec("A", 114, "T", 300, 150, 2, 140, 1) with { CosmicMutationCount = 1 }),
        ("cosmicOnTarget", Rec("A", 200, "T", 300, 150, 2, 140, 1) with { CosmicMutationCount = 1, IsOnTarget = true }),
        ("softMasked", Rec("A", 115, "t", 300, 150, 2, 140, 1, reference: "c")),
        ("depth1", Rec("A", 116, null, 1, 1, 0, 0, 0)),
        ("depth2", Rec("A", 117, null, 2, 1, 0, 1, 0)),
        ("tri1", Rec("A", 300, "T", 300, 150, 2, 140, 1)),
        ("tri2", Rec("A", 300, "A", 300, 150, 1, 140, 0)),
        ("tri3", Rec("B", 300, "A", 300, 150, 1, 140, 0)),
        ("tri4", Rec("B", 300, "G", 300, 150, 1, 140, 1)),
        ("tri5", Rec("C", 300, null, 300, 150, 0, 150, 0)),
        ("min1", Rec("A", 301, "T", 300, 150, 2, 140, 1)),
        ("min2", Rec("B", 301, "A", 300, 150, 4, 140, 4)),
        ("min3", Rec("C", 301, "G", 300, 150, 1, 140, 0)),
        ("two1", Rec("A", 302, "T", 320, 150, 9, 140, 9)),
        ("two2", Rec("B", 302, "A", 320, 150, 9, 140, 9)),
        ("fil1", Rec("A", 303, "T", 320, 150, 9, 140, 9)),
        ("fil2", Rec("B", 303, "A", 320, 150, 9, 140, 9)),
        ("fil3", Rec("C", 303, "G", 320, 150, 9, 140, 9, 0.001)),
    };

    private static readonly InvarMultiallelicSite Tri = new("chr1", 300, 3, 2, 3);

    private static IEnumerable<TestCaseData> FilterCases()
    {
        yield return new TestCaseData(null,
            "pass noAlt mqsbAbove depth499 depth500 depth1499 ref5 cosmicOnTarget min1 min2 min3 two1 two2 fil1 fil2",
            new[] { Tri }).SetArgDisplayNames("script defaults");
        yield return new TestCaseData(InvarPileupFilterOptions.Pipeline,
            "pass noAlt mqsbAbove depth499 ref1 ref4 ref5 cosmicOnTarget depth2 min1 min2 min3 two1 two2 fil1 fil2",
            new[] { Tri }).SetArgDisplayNames("nextflow.config");
        yield return new TestCaseData(new InvarPileupFilterOptions { MinorAltAlleleThreshold = 1 },
            "pass noAlt mqsbAbove depth499 depth500 depth1499 ref5 cosmicOnTarget two1 two2 fil1 fil2",
            new[] { Tri, new InvarMultiallelicSite("chr1", 301, 3, 1, 8) }).SetArgDisplayNames("minor allele 1 read");
        yield return new TestCaseData(new InvarPileupFilterOptions { AltAllelesThreshold = 2 },
            "pass noAlt mqsbAbove depth499 depth500 depth1499 ref5 cosmicOnTarget min1 min2 min3",
            new[] { Tri, new InvarMultiallelicSite("chr1", 302, 2, 18, 18), new InvarMultiallelicSite("chr1", 303, 2, 18, 18) })
            .SetArgDisplayNames("two alleles");
        yield return new TestCaseData(new InvarPileupFilterOptions { CosmicThreshold = 1 },
            "pass noAlt mqsbAbove depth499 depth500 depth1499 ref5 cosmicOffTarget cosmicOnTarget min1 min2 min3 two1 two2 fil1 fil2",
            new[] { Tri }).SetArgDisplayNames("COSMIC threshold 1");
    }

    // PF1 — records kept and multiallelic blacklist of the original R scripts under five settings.
    [TestCaseSource(nameof(FilterCases))]
    public void FilterInvarPileup_MatchesInvar2(InvarPileupFilterOptions? options, string kept, InvarMultiallelicSite[] blacklist)
    {
        InvarPileupFilterResult result = FilterInvarPileup(Cohort.Select(c => c.Record), options);

        Assert.Multiple(() =>
        {
            Assert.That(string.Join(' ', Cohort.Where((_, i) => result.Verdicts[i] == InvarPileupVerdict.Pass).Select(c => c.Id)), Is.EqualTo(kept));
            Assert.That(result.MultiallelicSites, Is.EqualTo(blacklist));
        });
    }

    // PF2 — the verdict names the filter.
    [Test]
    public void FilterInvarPileup_VerdictNamesTheFailedFilter()
    {
        IReadOnlyList<InvarPileupVerdict> verdicts = FilterInvarPileup(Cohort.Select(c => c.Record)).Verdicts;
        Dictionary<string, InvarPileupVerdict> byId = Cohort.Select((c, i) => (c.Id, verdicts[i])).ToDictionary(x => x.Id, x => x.Item2);

        Assert.Multiple(() =>
        {
            Assert.That(byId["depth1"], Is.EqualTo(InvarPileupVerdict.LowDepth));
            Assert.That(byId["mqsbMissing"], Is.EqualTo(InvarPileupVerdict.MissingMqsb));
            Assert.That(byId["softMasked"], Is.EqualTo(InvarPileupVerdict.SoftMaskedRepeat));
            Assert.That(byId["mqsbAtLimit"], Is.EqualTo(InvarPileupVerdict.StrandBiasedMappingQuality));
            Assert.That(byId["depth1500"], Is.EqualTo(InvarPileupVerdict.ExcessiveDepth));
            Assert.That(byId["snp"], Is.EqualTo(InvarPileupVerdict.KnownPolymorphism));
            Assert.That(byId["ref4"], Is.EqualTo(InvarPileupVerdict.LowReferenceDepth));
            Assert.That(byId["cosmicOffTarget"], Is.EqualTo(InvarPileupVerdict.OffTargetCosmic));
            Assert.That(byId["tri5"], Is.EqualTo(InvarPileupVerdict.Multiallelic), "All records of the position are dropped.");
        });
    }

    // PF3 — a threshold of 0 or 1 alleles never blacklists a position with a single alternate allele (n() > 1 in INVAR2).
    [Test]
    public void FilterInvarPileup_OneAlternateAllele_IsNeverMultiallelic()
    {
        InvarPileupFilterResult result = FilterInvarPileup(
            new[] { Cohort[0].Record }, new InvarPileupFilterOptions { AltAllelesThreshold = 0, MinorAltAlleleThreshold = 0 });

        Assert.That(result.MultiallelicSites, Is.Empty);
        Assert.That(result.Verdicts, Is.EqualTo(new[] { InvarPileupVerdict.Pass }));
    }

    [Test]
    public void FilterInvarPileup_InvalidArguments_Throw()
    {
        InvarPileupRecord ok = Cohort[0].Record;
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FilterInvarPileup(null!));
            foreach (InvarPileupRecord bad in new[]
                     {
                         ok with { SampleId = "" }, ok with { Chromosome = "" }, ok with { ReferenceAllele = "" }, ok with { AlternateAllele = "" },
                         ok with { AlternateAllele = null }, ok with { AltForwardReads = -1 }, ok with { RefReverseReads = -1 },
                         ok with { Depth = 292 }, ok with { MappingQualityStrandBias = 1.1 }, ok with { MappingQualityStrandBias = double.NaN },
                         ok with { PopulationAlleleFrequency = -0.1 }, ok with { CosmicMutationCount = -1 },
                     })
            {
                Assert.Throws<ArgumentException>(() => FilterInvarPileup(new[] { bad }), bad.ToString());
            }

            foreach (InvarPileupFilterOptions bad in new InvarPileupFilterOptions[]
                     {
                         new() { MqsbThreshold = double.NaN }, new() { MqsbThreshold = 1.1 }, new() { MinDepth = -1 }, new() { MaxDepth = -1 },
                         new() { MinReferenceReads = -1 }, new() { CosmicThreshold = -1 }, new() { AltAllelesThreshold = -1 },
                         new() { MinorAltAlleleThreshold = -1 },
                     })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => FilterInvarPileup(new[] { ok }, bad), bad.ToString());
            }
        });
    }

    #endregion
}
