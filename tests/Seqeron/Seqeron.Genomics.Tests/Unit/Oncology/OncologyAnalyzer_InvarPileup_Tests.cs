// ONCO-MRD-001 — INVAR pileup preparation
// Source: nrlab-CRUK/INVAR2 6b9ecf36, R/1_parse/formatAndAnnotateMutations.R and createMutationsTable.R, nextflow.config.
//         R/2_size_annotation/sizeAnnotation.R (equaliseSizeCounts, resample), R/4_detection/generalisedLikelihoodRatioTest.R (doMain).
// Reference values: unmodified R code, tools/review/oracles/B25/mrd_invar2_pileup_oracle.R (same records) and
//         mrd_invar2_size_sampling_oracle.R.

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

    #region MatchFragmentSizesToPileup / SelectInvarMolecules

    private static InvarLocusFragments Site(string chromosome, int position, int alt, int wildType, int[] mutant, int[] normal) =>
        new(chromosome, position, new InvarLocus(alt, alt + wildType, 0.4, 0.001), mutant, normal);

    private static string Label(InvarLocusRead r) => $"{r.Chromosome}:{r.Position}{(r.IsMutant ? "M" : "w")}{r.FragmentLength}";

    // Numbers match the pileup, or are 0: no random choice. Mutant fragments of chr1:950 are missing although the pileup has two.
    private static readonly InvarLocusFragments[] FixedSites =
    {
        Site("chr1", 900, 2, 3, new[] { 150, 140 }, new[] { 170, 150, 165 }),
        Site("chr1", 1000, 0, 4, new[] { 99 }, new[] { 180, 160, 170, 160 }),
        Site("chr1", 950, 2, 1, Array.Empty<int>(), new[] { 200 }),
        Site("chr10", 20, 1, 2, new[] { 145 }, new[] { 145, 190 }),
    };

    // FS1 — equaliseSizeCounts without sampling.
    [Test]
    public void MatchFragmentSizesToPileup_MatchingCounts_AreInvar2Reads()
    {
        const string invar2 = "chr1:900M140 chr1:900w150 chr1:900M150 chr1:900w165 chr1:900w170 chr1:950w200 chr1:1000w160 chr1:1000w160 "
            + "chr1:1000w170 chr1:1000w180 chr10:20w145 chr10:20M145 chr10:20w190";

        IReadOnlyList<InvarLocusRead> reads = MatchFragmentSizesToPileup(FixedSites, seed: 5);

        Assert.That(reads.Select(Label), Is.EquivalentTo(invar2.Split(' ')));
        Assert.That(reads.Select(r => r.Locus).Distinct(), Is.EquivalentTo(FixedSites.Select(s => s.Locus)));
    }

    // FS2 — doMain: sort by position text and length, keep reads 1, 3, 5 ... across the loci.
    [Test]
    public void SelectInvarMolecules_KeepsEverySecondRead_AsInvar2()
    {
        // chr10:20w145 chr10:20w190 chr1:1000w160 chr1:1000w180 chr1:900w150 chr1:900w165 chr1:950w200
        InvarMoleculeSelection selection = SelectInvarMolecules(MatchFragmentSizesToPileup(FixedSites));

        Assert.Multiple(() =>
        {
            Assert.That(selection.InformativeReads, Is.EqualTo(13));
            Assert.That(selection.Molecules.Select(m => m.FragmentLength), Is.EqualTo(new[] { 145, 190, 160, 180, 150, 165, 200 }));
            Assert.That(selection.Molecules.Select(m => m.IsMutant), Is.All.False);
        });
    }

    // FS3 — reads of loci that fail a filter or have tumour AF 0 are left out before the alternation; rates go with the molecule.
    [Test]
    public void SelectInvarMolecules_UsesPassingLociAndKeepsRates()
    {
        InvarLocus passing = new(2, 3, 0.25, 0.002) { BackgroundDepth = 77 };
        InvarLocusRead Read(InvarLocus locus, int position, bool mutant, int length) => new("chr1", position, locus, mutant, length);

        InvarMoleculeSelection selection = SelectInvarMolecules(new[]
        {
            Read(passing, 5, true, 150), Read(passing, 5, false, 140), Read(passing, 5, true, 150),
            Read(passing with { OutlierPass = false }, 1, true, 100), Read(passing with { LocusNoisePass = false }, 2, true, 100),
            Read(passing with { BothStrandsPass = false }, 3, true, 100), Read(passing with { TumorAlleleFraction = 0.0 }, 4, true, 100),
        });

        Assert.That(selection.InformativeReads, Is.EqualTo(3));
        Assert.That(selection.Molecules, Is.EqualTo(new[]
        {
            new InvarMolecule(false, 140, 0.25, 0.002) { BackgroundDepth = 77 },
            new InvarMolecule(true, 150, 0.25, 0.002) { BackgroundDepth = 77 },
        }));
    }

    // FS4 — resample: too many lengths are drawn without replacement (each 3/10, a pair 3·2/(10·9)),
    // too few with replacement (12 draws from 4: mean 3, variance 12·¼·¾ = 2.25). R over 20 000 seeds: 0.2944..0.3080, 0.0633; 2.98..3.02, 2.2569.
    [Test]
    public void MatchFragmentSizesToPileup_UnequalCounts_SampleLikeInvar2()
    {
        const int seeds = 20_000;
        InvarLocusFragments[] down = { Site("1", 1, 0, 3, Array.Empty<int>(), Enumerable.Range(101, 10).ToArray()) };
        InvarLocusFragments[] up = { Site("1", 1, 12, 0, Enumerable.Range(101, 4).ToArray(), Array.Empty<int>()) };
        var downCounts = new int[10];
        int pair = 0;
        double upSum = 0, upSquares = 0;
        for (int seed = 0; seed < seeds; seed++)
        {
            int[] drawn = MatchFragmentSizesToPileup(down, seed).Select(r => r.FragmentLength).ToArray();
            Assert.That(drawn, Has.Length.EqualTo(3).And.Unique);
            Array.ForEach(drawn, l => downCounts[l - 101]++);
            pair += drawn.Contains(101) && drawn.Contains(102) ? 1 : 0;

            IReadOnlyList<InvarLocusRead> repeated = MatchFragmentSizesToPileup(up, seed);
            Assert.That(repeated, Has.Count.EqualTo(12));
            int first = repeated.Count(r => r.FragmentLength == 101);
            upSum += first;
            upSquares += first * first;
        }

        double upMean = upSum / seeds;
        Assert.Multiple(() =>
        {
            // five standard errors
            Assert.That(downCounts.Select(c => (double)c / seeds), Is.All.EqualTo(0.3).Within(0.0162));
            Assert.That((double)pair / seeds, Is.EqualTo(1.0 / 15).Within(0.0089));
            Assert.That(upMean, Is.EqualTo(3.0).Within(0.054));
            Assert.That((upSquares / seeds) - (upMean * upMean), Is.EqualTo(2.25).Within(0.12));
        });
    }

    // FS5 — the caller's seed fixes the choice; lengths outside the window are left out before sampling.
    [Test]
    public void MatchFragmentSizesToPileup_SeedAndWindow()
    {
        InvarLocusFragments[] sites = { Site("1", 1, 0, 5, Array.Empty<int>(), Enumerable.Range(100, 50).ToArray()) };
        InvarLocusFragments[] edges = { Site("1", 1, 0, 2, Array.Empty<int>(), new[] { 59, 60, 300, 301 }) };
        IReadOnlyList<InvarLocusRead> seed3 = MatchFragmentSizesToPileup(sites, 3);

        Assert.Multiple(() =>
        {
            Assert.That(MatchFragmentSizesToPileup(sites, 3), Is.EqualTo(seed3));
            Assert.That(MatchFragmentSizesToPileup(sites, 4), Is.Not.EqualTo(seed3));
            Assert.That(MatchFragmentSizesToPileup(edges).Select(r => r.FragmentLength), Is.EqualTo(new[] { 60, 300 }));
            Assert.That(MatchFragmentSizesToPileup(edges, minLength: 301, maxLength: 400).Select(r => r.FragmentLength), Is.EqualTo(new[] { 301, 301 }));
            Assert.That(sites[0].WildTypeFragmentLengths, Is.EqualTo(Enumerable.Range(100, 50)), "The input is not reordered.");
        });
    }

    [Test]
    public void MatchFragmentSizesToPileup_InvalidArguments_Throw()
    {
        InvarLocusFragments ok = FixedSites[0];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MatchFragmentSizesToPileup(null!));
            Assert.Throws<ArgumentNullException>(() => SelectInvarMolecules(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => MatchFragmentSizesToPileup(FixedSites, minLength: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => MatchFragmentSizesToPileup(FixedSites, minLength: 200, maxLength: 199));
            Assert.Throws<ArgumentException>(() => MatchFragmentSizesToPileup(new[] { ok, ok }), "repeated position");
            Assert.Throws<ArgumentException>(() => MatchFragmentSizesToPileup(new[] { ok with { Chromosome = "" } }));
            Assert.Throws<ArgumentException>(() => MatchFragmentSizesToPileup(new[] { ok with { MutantFragmentLengths = null! } }));
            Assert.Throws<ArgumentException>(() => MatchFragmentSizesToPileup(new[] { ok with { WildTypeFragmentLengths = null! } }));
            Assert.Throws<ArgumentException>(() => MatchFragmentSizesToPileup(new[] { ok with { Locus = new InvarLocus(3, 2, 0.4, 0.001) } }));
        });
        Assert.That(SelectInvarMolecules(Array.Empty<InvarLocusRead>()).Molecules, Is.Empty);
    }

    #endregion
}
