// ONCO-CHIP-001 — Clonal Hematopoiesis (CHIP) Filtering for cfDNA Liquid Biopsy
// Evidence: docs/Evidence/ONCO-CHIP-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-CHIP-001.md
// Source: Steensma DP et al. (2015). Blood 126(1):9-16 — CHIP = driver-gene somatic mutation at VAF >= 2% (0.02).
//         Genovese G et al. (2014). NEJM 371(26):2477-2487 — DNMT3A/TET2/ASXL1/PPM1D/JAK2/SF3B1 CH driver genes.
//         Razavi P et al. (2019). Nat Med 25:1928-1937 — matched-WBC subtraction identifies CH (non-tumour) cfDNA variants.
//         Bolton KL et al. (2020). Nat Genet 52(11):1219-1226 — strict matched-WBC origin call: CH = WBC VAF >= 2%
//                                  and >= 10 supporting reads and WBC VAF >= 2x tumour VAF (1.5x for lymph-node biopsy).
//         Khoury JD et al. (2022). Leukemia 36:1703-1719 + Supplemental Table S1 — WHO 5th ed. CHIP definition and CH driver criteria.
//         US 11,961,589 B2 section VI — joint cfDNA-WBC model (PGTKXGDNA of Razavi 2019).
//         Wan JCM et al. (2020). Sci Transl Med 12(548):eaaz8084 — per-locus alt-read evidence.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

using CfOrigin = Seqeron.Genomics.Oncology.OncologyAnalyzer.CfDnaOrigin;
using CfSource = Seqeron.Genomics.Oncology.OncologyAnalyzer.CfDnaSource;

[TestFixture]
public class OncologyAnalyzer_FilterCHIP_Tests
{
    // Helper: a cfDNA variant with gene + plasma VAF; locus defaults are display-only unless WBC matching is tested.
    private static OncologyAnalyzer.ChipVariant Var(
        string gene, double vaf, string chrom = "1", int pos = 100,
        string refA = "A", string altA = "T", int altReads = 0) =>
        new(chrom, pos, refA, altA, gene, vaf, altReads);

    #region IdentifyCHIPVariants

    // M1 — Steensma 2015: a driver-gene somatic mutation at VAF >= 0.02 meets the CHIP definition.
    [Test]
    public void IdentifyCHIPVariants_DriverGeneAboveThreshold_FlagsChip()
    {
        // Arrange: DNMT3A is a canonical CH driver gene (Genovese 2014), VAF 0.05 >= 0.02.
        var variants = new[] { Var("DNMT3A", 0.05) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert
        Assert.That(chip, Has.Count.EqualTo(1),
            "A CHIP driver-gene variant at VAF >= 2% is CHIP per Steensma 2015.");
    }

    // M2 — Steensma 2015: VAF below 2% does NOT meet the CHIP definition.
    [Test]
    public void IdentifyCHIPVariants_DriverGeneBelowThreshold_NotChip()
    {
        // Arrange: DNMT3A but VAF 0.01 < 0.02.
        var variants = new[] { Var("DNMT3A", 0.01) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert
        Assert.That(chip, Is.Empty,
            "VAF 0.01 < 0.02 fails the Steensma 2015 CHIP threshold, so the variant is not flagged.");
    }

    // M3 — Steensma 2015: gene not in the CHIP driver panel is not CHIP regardless of VAF.
    [Test]
    public void IdentifyCHIPVariants_NonChipGeneHighVaf_NotChip()
    {
        // Arrange: EGFR is a solid-tumour driver, not a CHIP gene; high VAF must not flag.
        var variants = new[] { Var("EGFR", 0.30) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert
        Assert.That(chip, Is.Empty,
            "EGFR is not a CHIP driver gene; high VAF alone does not make a variant CHIP (Steensma 2015).");
    }

    // M4 — Steensma 2015: threshold is inclusive ("must be >=2%"), so VAF exactly 0.02 is CHIP.
    [Test]
    public void IdentifyCHIPVariants_VafExactlyAtThreshold_FlagsChip()
    {
        // Arrange: TET2 at VAF exactly 0.02 (boundary). A '>' implementation would wrongly drop this.
        var variants = new[] { Var("TET2", 0.02) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert
        Assert.That(chip, Has.Count.EqualTo(1),
            "VAF == 0.02 is CHIP because the Steensma 2015 threshold is inclusive (>= 2%).");
    }

    // M5 — Steensma 2015 Fig. 2A lists exactly 19 genes; MLL2 is the former symbol of HGNC KMT2D (both accepted).
    [Test]
    public void IdentifyCHIPVariants_AllCanonicalGenes_AllFlagged()
    {
        // Arrange: one variant per gene of the figure, all at VAF 0.10.
        var genes = new[]
        {
            "DNMT3A", "TET2", "JAK2", "SF3B1", "ASXL1", "TP53", "CBL", "GNB1", "BCOR", "U2AF1", "CREBBP", "CUX1", "SRSF2",
            "MLL2", "SETD2", "SETDB1", "GNAS", "PPM1D", "BCORL1",
        };
        var variants = genes.Select(g => Var(g, 0.10)).ToArray();

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert: every canonical gene must be returned (not merely the right count) — a bug that
        // dropped one gene but duplicated another would still pass a count-only check.
        Assert.That(chip.Select(v => v.Gene), Is.EquivalentTo(genes),
            "All 19 genes of Steensma 2015 Fig. 2A at VAF >= 0.02 are CHIP.");
        Assert.That(OncologyAnalyzer.DefaultChipGenes, Is.EquivalentTo(genes.Append("KMT2D")),
            "The default panel is the figure's list plus the current symbol of MLL2, nothing else.");
    }

    // M6 — Razavi 2019 / Framework: a caller-supplied panel governs membership.
    [Test]
    public void IdentifyCHIPVariants_CallerSuppliedPanel_FlagsCustomGene()
    {
        // Arrange: custom panel contains ABCX (a gene absent from the default set).
        var variants = new[] { Var("ABCX", 0.05) };
        var panel = new[] { "ABCX" };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants, panel);

        // Assert
        Assert.That(chip, Has.Count.EqualTo(1),
            "The CHIP panel is caller-supplied; ABCX in the custom panel at VAF >= 0.02 is flagged.");
    }

    // M7 — Steensma 2015 set: a gene outside the default panel is not CHIP.
    [Test]
    public void IdentifyCHIPVariants_DefaultPanel_ExcludesNonMember()
    {
        // Arrange: ABCX is not in the canonical default panel.
        var variants = new[] { Var("ABCX", 0.05) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert
        Assert.That(chip, Is.Empty,
            "ABCX is absent from the canonical default panel, so it is not flagged CHIP.");
    }

    // S1 — HGNC symbols are upper-case; gene comparison must be case-insensitive.
    [Test]
    public void IdentifyCHIPVariants_LowercaseGene_FlagsChip()
    {
        // Arrange: lower-case "dnmt3a".
        var variants = new[] { Var("dnmt3a", 0.05) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants);

        // Assert
        Assert.That(chip, Has.Count.EqualTo(1),
            "Gene membership is case-insensitive; 'dnmt3a' matches the canonical DNMT3A.");
    }

    // S3 — threshold is configurable: a custom minVaf above the variant VAF excludes it.
    [Test]
    public void IdentifyCHIPVariants_CustomMinVaf_ExcludesBelowCustom()
    {
        // Arrange: DNMT3A VAF 0.05 with a stricter caller minVaf 0.10.
        var variants = new[] { Var("DNMT3A", 0.05) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> chip = OncologyAnalyzer.IdentifyCHIPVariants(variants, minVaf: 0.10);

        // Assert
        Assert.That(chip, Is.Empty,
            "VAF 0.05 < custom minVaf 0.10, so the variant is below the configured CHIP threshold.");
    }

    // V1 — repository convention: null input throws.
    [Test]
    public void IdentifyCHIPVariants_NullVariants_Throws()
    {
        Assert.That(() => OncologyAnalyzer.IdentifyCHIPVariants(null!),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(),
            "Null variant collection is rejected.");
    }

    // V4 — domain: minVaf must lie in (0, 1].
    [Test]
    public void IdentifyCHIPVariants_MinVafOutOfRange_Throws()
    {
        var variants = new[] { Var("DNMT3A", 0.05) };
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.IdentifyCHIPVariants(variants, minVaf: 0.0),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "minVaf 0 is out of (0, 1].");
            Assert.That(() => OncologyAnalyzer.IdentifyCHIPVariants(variants, minVaf: 1.5),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "minVaf 1.5 is out of (0, 1].");
        });
    }

    // X1 — WHO 2022: "VAF of >= 2% (>=4% for X-linked gene mutations in males)".
    [TestCase("X", 0.039, true, false)]
    [TestCase("X", 0.04, true, true)]
    [TestCase("chrX", 0.02, true, false)]
    [TestCase("X", 0.02, false, true)]
    [TestCase("2", 0.02, true, true)]
    public void IdentifyCHIPVariants_XLinkedGeneInMale_NeedsFourPercent(string chrom, double vaf, bool isMale, bool expected)
    {
        var variants = new[] { Var("BCOR", vaf, chrom: chrom) };

        Assert.That(OncologyAnalyzer.IdentifyCHIPVariants(variants, isMale: isMale), Has.Count.EqualTo(expected ? 1 : 0));
        Assert.That(OncologyAnalyzer.FilterCHIP(variants, Array.Empty<OncologyAnalyzer.ChipVariant>(), isMale: isMale),
            Has.Count.EqualTo(expected ? 0 : 1), "The FilterCHIP fallback uses the same threshold.");
    }

    #endregion

    #region FilterCHIP

    // M8 — Razavi 2019: a cfDNA variant present in the matched WBC is WBC/CH-derived and is removed.
    [Test]
    public void FilterCHIP_VariantInMatchedWbc_Removed()
    {
        // Arrange: EGFR (a non-CHIP gene) at the same locus in both cfDNA and matched WBC (WBC has alt reads).
        var cfDna = new[] { Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G") };
        var wbc = new[] { Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G", altReads: 8) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept, Is.Empty,
            "A cfDNA variant matched in WBC is CH-derived and removed regardless of gene (Razavi 2019).");
    }

    // M9 — Razavi 2019: a cfDNA variant absent from matched WBC (and not a CHIP gene) is retained as tumour candidate.
    [Test]
    public void FilterCHIP_VariantAbsentFromWbc_Retained()
    {
        // Arrange: EGFR variant; matched WBC has a different locus only.
        var cfDna = new[] { Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G") };
        var wbc = new[] { Var("DNMT3A", 0.04, chrom: "2", pos: 25234374, refA: "C", altA: "T", altReads: 5) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept, Has.Count.EqualTo(1),
            "An EGFR variant absent from matched WBC is retained as a candidate tumour variant (Razavi 2019).");
    }

    // M10 — Steensma 2015 fallback: a CHIP-gene variant meeting gene+VAF is removed even with no WBC evidence.
    [Test]
    public void FilterCHIP_ChipGeneVariantNotInWbc_RemovedByHeuristic()
    {
        // Arrange: DNMT3A VAF 0.05, no matched WBC evidence at all.
        var cfDna = new[] { Var("DNMT3A", 0.05, chrom: "2", pos: 25234374, refA: "C", altA: "T") };
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept, Is.Empty,
            "Without WBC evidence, a DNMT3A VAF>=0.02 variant is removed by the gene+VAF CHIP heuristic (Steensma 2015).");
    }

    // M11 — Steensma 2015: a sub-threshold CHIP-gene variant absent from WBC is retained (fails both rules).
    [Test]
    public void FilterCHIP_SubThresholdChipGeneAbsentFromWbc_Retained()
    {
        // Arrange: DNMT3A but VAF 0.01 (< 0.02) and not in WBC.
        var cfDna = new[] { Var("DNMT3A", 0.01, chrom: "2", pos: 25234374, refA: "C", altA: "T") };
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept, Has.Count.EqualTo(1),
            "VAF 0.01 fails the CHIP threshold and there is no WBC match, so the variant is retained.");
    }

    // M12 — combined: matched-WBC subtraction + gene heuristic leave only the tumour candidate.
    [Test]
    public void FilterCHIP_MixedPanel_OnlyTumorVariantRetained()
    {
        // Arrange:
        //   EGFR  (tumour, absent from WBC)        -> retained
        //   DNMT3A VAF 0.06 (CHIP gene+VAF)        -> removed by heuristic
        //   KRAS  matched in WBC (alt reads)       -> removed by matched-WBC rule
        var cfDna = new[]
        {
            Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G"),
            Var("DNMT3A", 0.06, chrom: "2", pos: 25234374, refA: "C", altA: "T"),
            Var("KRAS", 0.20, chrom: "12", pos: 25245350, refA: "C", altA: "A"),
        };
        var wbc = new[]
        {
            Var("KRAS", 0.18, chrom: "12", pos: 25245350, refA: "C", altA: "A", altReads: 6),
        };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(kept, Has.Count.EqualTo(1), "Only the EGFR tumour candidate survives both CHIP rules.");
            Assert.That(kept[0].Gene, Is.EqualTo("EGFR"),
                "EGFR is absent from WBC and not a CHIP gene, so it is the only retained variant.");
        });
    }

    // S2 — Wan 2020: a WBC locus with 0 alt reads is not 'present', so the cfDNA variant is not subtracted.
    [Test]
    public void FilterCHIP_WbcLocusZeroAltReads_TreatedAbsent()
    {
        // Arrange: same locus in WBC but with 0 alt reads (no mutant evidence).
        var cfDna = new[] { Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G") };
        var wbc = new[] { Var("EGFR", 0.0, chrom: "7", pos: 55259515, refA: "T", altA: "G", altReads: 0) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept, Has.Count.EqualTo(1),
            "A WBC locus with 0 alt reads carries no mutant evidence, so the cfDNA variant is not subtracted (Wan 2020).");
    }

    // C1 — INV-03: retained variants preserve input order.
    [Test]
    public void FilterCHIP_PreservesInputOrder()
    {
        // Arrange: three tumour-candidate variants (none CHIP genes, none in WBC), in a known order.
        var cfDna = new[]
        {
            Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G"),
            Var("KRAS", 0.25, chrom: "12", pos: 25245350, refA: "C", altA: "A"),
            Var("BRAF", 0.20, chrom: "7", pos: 140753336, refA: "A", altA: "T"),
        };
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept.Select(v => v.Gene), Is.EqualTo(new[] { "EGFR", "KRAS", "BRAF" }),
            "FilterCHIP preserves the input order of retained variants (INV-03).");
    }

    // N1 — Razavi 2019: origin is decided by the matched WBC, never by the gene. A TP53 variant at 40% whose locus was
    // genotyped in the WBC with no mutant read is somatic (label_bio_source), so the gene+VAF fallback must not remove it.
    [Test]
    public void FilterCHIP_ChipGeneGenotypedNegativeInWbc_Retained()
    {
        var cfDna = new[] { Var("TP53", 0.40, chrom: "17", pos: 7674220) };
        var negative = new[] { Var("TP53", 0.0, chrom: "17", pos: 7674220, altReads: 0) };

        Assert.That(OncologyAnalyzer.FilterCHIP(cfDna, negative), Is.EqualTo(cfDna));
        Assert.That(OncologyAnalyzer.FilterCHIP(cfDna, Array.Empty<OncologyAnalyzer.ChipVariant>()), Is.Empty,
            "Without WBC evidence at the locus the fallback still applies.");
    }

    // N2 — some WBC signal below the cutoff is not a negative genotype: the fallback still applies.
    [Test]
    public void FilterCHIP_ChipGeneWithSubCutoffWbcSignal_RemovedByFallback()
    {
        var cfDna = new[] { Var("TP53", 0.40) };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.FilterCHIP(cfDna, new[] { Var("TP53", 0.01, altReads: 2) }, minWbcAltReads: 3), Is.Empty);
            Assert.That(OncologyAnalyzer.FilterCHIP(cfDna, new[] { Var("TP53", 0.10) }), Is.Empty,
                "A WBC VAF without a read count is signal of unknown strength.");
        });
    }

    // V2 — repository convention: null cfDNA input throws.
    [Test]
    public void FilterCHIP_NullVariants_Throws()
    {
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();
        Assert.That(() => OncologyAnalyzer.FilterCHIP(null!, wbc),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "Null cfDNA collection is rejected.");
    }

    // V3 — repository convention: null matched-WBC collection throws.
    [Test]
    public void FilterCHIP_NullWbc_Throws()
    {
        var cfDna = new[] { Var("EGFR", 0.30) };
        Assert.That(() => OncologyAnalyzer.FilterCHIP(cfDna, null!),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "Null matched-WBC collection is rejected.");
    }

    // V4b — domain: FilterCHIP minVaf must lie in (0, 1] (same contract as IdentifyCHIPVariants).
    [Test]
    public void FilterCHIP_MinVafOutOfRange_Throws()
    {
        var cfDna = new[] { Var("DNMT3A", 0.05) };
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.FilterCHIP(cfDna, wbc, minVaf: 0.0),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "minVaf 0 is out of (0, 1].");
            Assert.That(() => OncologyAnalyzer.FilterCHIP(cfDna, wbc, minVaf: 1.5),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "minVaf 1.5 is out of (0, 1].");
        });
    }

    // V7 — domain (contract §3.3): minWbcAltReads must be >= 1; a value below 1 is rejected.
    [Test]
    public void FilterCHIP_MinWbcAltReadsBelowOne_Throws()
    {
        var cfDna = new[] { Var("EGFR", 0.30) };
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();
        Assert.That(() => OncologyAnalyzer.FilterCHIP(cfDna, wbc, minWbcAltReads: 0),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(),
            "minWbcAltReads must be at least 1 (Wan 2020 per-locus alt-read evidence); 0 is rejected.");
    }

    // M8b — Razavi 2019 boundary: the WBC alt-read cutoff is inclusive (>=). A WBC locus with exactly
    // minWbcAltReads alt reads counts as present, so the matched cfDNA variant is subtracted.
    [Test]
    public void FilterCHIP_WbcAltReadsExactlyAtCutoff_Removed()
    {
        // Arrange: matched locus, WBC has exactly 1 alt read (default cutoff = 1).
        var cfDna = new[] { Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G") };
        var wbc = new[] { Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G", altReads: 1) };

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.That(kept, Is.Empty,
            "A WBC locus with alt reads == cutoff (1) is 'present' (inclusive >=), so the cfDNA variant is removed.");
    }

    // V5 — empty cfDNA input yields an empty result.
    [Test]
    public void FilterCHIP_EmptyVariants_ReturnsEmpty()
    {
        var kept = OncologyAnalyzer.FilterCHIP(
            Array.Empty<OncologyAnalyzer.ChipVariant>(), Array.Empty<OncologyAnalyzer.ChipVariant>());
        Assert.That(kept, Is.Empty, "Filtering an empty cfDNA set yields an empty result.");
    }

    // V6 — Razavi 2019: with no WBC evidence, only the gene+VAF heuristic applies.
    [Test]
    public void FilterCHIP_EmptyWbc_AppliesGeneHeuristicOnly()
    {
        // Arrange: one CHIP-gene variant (removed by heuristic) + one tumour candidate (retained).
        var cfDna = new[]
        {
            Var("TET2", 0.10, chrom: "4", pos: 105234567, refA: "G", altA: "A"),
            Var("EGFR", 0.30, chrom: "7", pos: 55259515, refA: "T", altA: "G"),
        };
        var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();

        // Act
        IReadOnlyList<OncologyAnalyzer.ChipVariant> kept = OncologyAnalyzer.FilterCHIP(cfDna, wbc);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(kept, Has.Count.EqualTo(1), "Only the non-CHIP tumour candidate survives the gene heuristic.");
            Assert.That(kept[0].Gene, Is.EqualTo("EGFR"), "TET2 is removed by the CHIP gene+VAF heuristic.");
        });
    }

    #endregion

    #region IsCanonicalChipGene

    // Supporting: case-insensitive membership and null/empty handling (used by both canonical methods).
    [Test]
    public void IsCanonicalChipGene_MembershipAndNullHandling()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsCanonicalChipGene("ASXL1"), Is.True,
                "ASXL1 is a canonical CH driver gene (Genovese 2014).");
            Assert.That(OncologyAnalyzer.IsCanonicalChipGene("asxl1"), Is.True,
                "Membership is case-insensitive.");
            Assert.That(OncologyAnalyzer.IsCanonicalChipGene("EGFR"), Is.False,
                "EGFR is not a CHIP driver gene.");
            Assert.That(OncologyAnalyzer.IsCanonicalChipGene(null), Is.False,
                "A null gene is not a CHIP gene.");
            Assert.That(OncologyAnalyzer.IsCanonicalChipGene(""), Is.False,
                "An empty gene symbol is not a CHIP gene.");
        });
    }

    #endregion

    #region CallVariantOrigin (strict matched-WBC origin calling)

    // Helper: a matched-WBC observation at a locus with WBC VAF and supporting alt reads.
    private static OncologyAnalyzer.WbcObservation Wbc(
        double vaf, int altReads, string chrom = "1", int pos = 100,
        string refA = "A", string altA = "T") =>
        new(chrom, pos, refA, altA, vaf, altReads);

    // OC1 — Bolton 2020: a variant present in matched WBC at VAF >= 2%, >= 10 reads, and WBC VAF >= 2x the
    // tumour VAF is called CHIP/WBC origin (here WBC 0.30 >= 2 x tumour 0.10).
    [Test]
    public void CallVariantOrigin_PresentInWbcAtComparableVaf_CallsChip()
    {
        // Arrange: tumour variant at VAF 0.10; matched WBC at VAF 0.30 (3x), 40 reads.
        var variants = new[] { Var("DNMT3A", 0.10) };
        var wbc = new[] { Wbc(0.30, 40) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(1), "One call per input variant.");
            Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Chip),
                "WBC VAF 0.30 >= 2% and 40 reads >= 10 and 0.30 >= 2x0.10 ⇒ CHIP/WBC origin (Bolton 2020).");
            Assert.That(calls[0].WbcVaf, Is.EqualTo(0.30).Within(1e-10),
                "The call reports the matched-WBC VAF used.");
            Assert.That(calls[0].WbcAltReads, Is.EqualTo(40),
                "The call reports the matched-WBC supporting reads used.");
        });
    }

    // OC2 — Bolton 2020: a variant absent from the matched WBC (no observation at the locus) is tumour/somatic,
    // even when it is a CH driver gene — the strict rule does NOT over-remove via the gene+VAF heuristic.
    [Test]
    public void CallVariantOrigin_AbsentFromWbc_CallsTumor()
    {
        // Arrange: CH-driver-gene variant at high VAF, but NO matched-WBC observation at its locus.
        var variants = new[] { Var("DNMT3A", 0.40) };
        var wbc = Array.Empty<OncologyAnalyzer.WbcObservation>();

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor),
                "Absent from matched WBC ⇒ tumour/somatic origin under strict calling, despite being a CH gene.");
            Assert.That(calls[0].WbcVaf, Is.EqualTo(0.0).Within(1e-10),
                "No WBC observation ⇒ reported WBC VAF is 0.");
            Assert.That(calls[0].WbcAltReads, Is.EqualTo(0),
                "No WBC observation ⇒ reported WBC reads is 0.");
        });
    }

    // OC3 — Bolton 2020 read floor: present in WBC at adequate VAF but with < 10 supporting reads ⇒ NOT a
    // confident WBC call ⇒ tumour/somatic.
    [Test]
    public void CallVariantOrigin_WbcReadsBelowFloor_CallsTumor()
    {
        // Arrange: WBC VAF 0.30 (>= 2x tumour 0.10) but only 9 supporting reads (< 10).
        var variants = new[] { Var("DNMT3A", 0.10) };
        var wbc = new[] { Wbc(0.30, 9) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor),
            "WBC supporting reads 9 < 10 ⇒ not a confident WBC call ⇒ tumour (Bolton 2020 >= 10 reads).");
    }

    // OC4 — boundary: exactly 10 reads, WBC VAF exactly 2% and exactly 2x tumour VAF ⇒ CHIP (all thresholds
    // are inclusive: >=). Tumour VAF 0.01, WBC VAF 0.02 = 2 x 0.01, 10 reads.
    [Test]
    public void CallVariantOrigin_AllThresholdsExactlyAtBoundary_CallsChip()
    {
        // Arrange
        var variants = new[] { Var("DNMT3A", 0.01) };
        var wbc = new[] { Wbc(0.02, 10) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Chip),
            "WBC VAF 0.02 == 2% and == 2x0.01 and reads 10 == 10: all inclusive boundaries met ⇒ CHIP.");
    }

    // OC5 — Bolton 2020 VAF below 2%: WBC VAF 0.015 < 0.02 ⇒ not CHIP even with many reads and high fold.
    [Test]
    public void CallVariantOrigin_WbcVafBelowChipMinimum_CallsTumor()
    {
        // Arrange: tumour VAF 0.005; WBC VAF 0.015 (3x fold) with 50 reads, but 0.015 < 0.02.
        var variants = new[] { Var("DNMT3A", 0.005) };
        var wbc = new[] { Wbc(0.015, 50) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor),
            "WBC VAF 0.015 < 0.02 ⇒ below CHIP minimum ⇒ tumour (Bolton 2020 VAF >= 2%).");
    }

    // OC6 — Bolton 2020 fold rule: WBC present at >= 2% and >= 10 reads, but WBC VAF < 2x tumour VAF ⇒ the
    // tumour clone dominates ⇒ tumour-derived. Tumour 0.30, WBC 0.40 (only 1.33x).
    [Test]
    public void CallVariantOrigin_WbcVafBelowFold_CallsTumor()
    {
        // Arrange
        var variants = new[] { Var("DNMT3A", 0.30) };
        var wbc = new[] { Wbc(0.40, 40) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor),
            "WBC VAF 0.40 < 2x0.30=0.60 ⇒ fold not met ⇒ tumour-derived (Bolton 2020 >= 2x).");
    }

    // OC7 — Bolton 2020 lymph-node fold: with the 1.5x fold, WBC 0.40 >= 1.5x0.20=0.30 ⇒ CHIP, whereas the
    // default 2x (0.40 < 0.40? 2x0.20=0.40, equal ⇒ CHIP) — use tumour 0.25 so 2x=0.50 > 0.40 (tumour) but
    // 1.5x=0.375 <= 0.40 (CHIP). Demonstrates the lymph-node parameter changes the call.
    [Test]
    public void CallVariantOrigin_LymphNodeFold_ChangesCallVersusDefault()
    {
        // Arrange: tumour 0.25, WBC 0.40, 40 reads.
        var variants = new[] { Var("DNMT3A", 0.25) };
        var wbc = new[] { Wbc(0.40, 40) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> defaultFold =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> lymphNode =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc, OncologyAnalyzer.LymphNodeWbcVafFold);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(defaultFold[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor),
                "Default 2x: WBC 0.40 < 2x0.25=0.50 ⇒ tumour.");
            Assert.That(lymphNode[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Chip),
                "Lymph-node 1.5x: WBC 0.40 >= 1.5x0.25=0.375 ⇒ CHIP (Bolton 2020 lymph-node rule).");
        });
    }

    // OC8 — order preservation: one call per input variant, in input order.
    [Test]
    public void CallVariantOrigin_MixedVariants_PreservesOrderAndCallsEach()
    {
        // Arrange: variant A present in WBC (CHIP), variant B absent (tumour).
        var variants = new[]
        {
            Var("DNMT3A", 0.10, chrom: "1", pos: 100),
            Var("EGFR", 0.20, chrom: "7", pos: 200)
        };
        var wbc = new[] { Wbc(0.30, 40, chrom: "1", pos: 100) };

        // Act
        IReadOnlyList<OncologyAnalyzer.VariantOriginCall> calls =
            OncologyAnalyzer.CallVariantOrigin(variants, wbc);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(2), "One call per input variant.");
            Assert.That(calls[0].Variant.Gene, Is.EqualTo("DNMT3A"), "Order preserved: first input first.");
            Assert.That(calls[0].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Chip),
                "First variant present in matched WBC at 3x fold ⇒ CHIP.");
            Assert.That(calls[1].Origin, Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor),
                "Second variant absent from matched WBC ⇒ tumour.");
        });
    }

    // OC9 — null/empty/invalid-argument guards.
    [Test]
    public void CallVariantOrigin_InvalidArguments_Throw()
    {
        var variants = new[] { Var("DNMT3A", 0.10) };
        var wbc = new[] { Wbc(0.30, 40) };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(
                () => OncologyAnalyzer.CallVariantOrigin(null!, wbc),
                "Null variants must throw.");
            Assert.Throws<ArgumentNullException>(
                () => OncologyAnalyzer.CallVariantOrigin(variants, null!),
                "Null WBC observations must throw.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallVariantOrigin(variants, wbc, wbcVafFold: 0.99),
                "Fold < 1 must throw.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallVariantOrigin(variants, wbc, chipMinWbcVaf: 0.0),
                "chipMinWbcVaf <= 0 must throw.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallVariantOrigin(variants, wbc, chipMinWbcVaf: 1.01),
                "chipMinWbcVaf > 1 must throw.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallVariantOrigin(variants, wbc, minWbcAltReads: 0),
                "minWbcAltReads < 1 must throw.");
            Assert.That(OncologyAnalyzer.CallVariantOrigin(
                    Array.Empty<OncologyAnalyzer.ChipVariant>(), wbc),
                Is.Empty, "No variants ⇒ no calls.");
        });
    }

    // OC10 — Bolton 2020: "we removed any variant reported in any population in the gnomAD database at a frequency greater
    // than 0.005" (after the blood/tumour ratio), i.e. 0.005 itself is not removed.
    [TestCase(0.005, OncologyAnalyzer.VariantOrigin.Chip)]
    [TestCase(0.0051, OncologyAnalyzer.VariantOrigin.Germline)]
    public void CallVariantOrigin_KnownPolymorphismPassingRatio_CallsGermline(
        double populationFrequency, OncologyAnalyzer.VariantOrigin expected)
    {
        var wbc = new[] { Wbc(0.48, 240) with { MaxPopulationFrequency = populationFrequency } };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CallVariantOrigin(new[] { Var("ATM", 0.20) }, wbc)[0].Origin, Is.EqualTo(expected));
            Assert.That(OncologyAnalyzer.CallVariantOrigin(new[] { Var("ATM", 0.45) }, wbc)[0].Origin,
                Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor), "The filter only applies to variants that pass the ratio.");
        });
    }

    // OC11 — repeated observations of a locus: one with too few reads cannot hide one that meets every Bolton criterion.
    [Test]
    public void CallVariantOrigin_RepeatedLocus_ConfidentObservationWins([Values] bool reversed)
    {
        var wbc = new[] { Wbc(0.50, 5), Wbc(0.30, 40) };
        if (reversed)
        {
            Array.Reverse(wbc);
        }

        OncologyAnalyzer.VariantOriginCall call = OncologyAnalyzer.CallVariantOrigin(new[] { Var("DNMT3A", 0.10) }, wbc)[0];

        Assert.That((call.Origin, call.WbcVaf, call.WbcAltReads), Is.EqualTo((OncologyAnalyzer.VariantOrigin.Chip, 0.30, 40)));
    }

    #endregion

    #region CallCfDnaVariantOrigin (Razavi 2019 plasma origin)

    private static OncologyAnalyzer.CfDnaWbcCounts Counts(int adCf, int dpCf, int adWbc, int dpWbc) =>
        new("2", 25234374, "C", "T", "DNMT3A", adCf, dpCf, adWbc, dpWbc);

    // R1 — tools/review/oracles/B25/chip_razavi_labels_oracle.R: the ORIGINAL R functions update_filter + label_bio_source
    // (ndbrown6/MSK-GRAIL-TECHVAL 4fa6d77). blood = WbcMatchedJoint, bloodier = WbcMatchedRatio, bloodish = Ambiguous,
    // germline/germlineish = Germline. The posterior is the closed form, except for WBC depth 20, where the truncation of the
    // allele frequency at 1 (e^-20) is visible: that value is from chip_joint_model_oracle.py.
    [TestCase(250, 5000, 240, 5000, OncologyAnalyzer.CfDnaOrigin.WbcMatchedJoint, 0.000000000000, 1.04132231404959, 15.4277843167974)]
    [TestCase(250, 5000, 100, 5000, OncologyAnalyzer.CfDnaOrigin.WbcMatchedRatio, 0.979098743076, 2.47058823529412, 9.90147542976674)]
    [TestCase(250, 5000, 1, 5000, OncologyAnalyzer.CfDnaOrigin.Somatic, 1.000000000000, 84, 0.577350269189626)]
    [TestCase(5, 3000, 0, 3000, OncologyAnalyzer.CfDnaOrigin.Somatic, 0.920907806841, 3.5, 0)]
    [TestCase(5, 3000, 0, 800, OncologyAnalyzer.CfDnaOrigin.Ambiguous, 0.545253888452, 0.936750998668442, 0)]
    [TestCase(20, 4000, 6, 4000, OncologyAnalyzer.CfDnaOrigin.WbcMatchedRatio, 0.872813765393, 2.75, 2.12132034355964)]
    [TestCase(100, 4000, 25, 4000, OncologyAnalyzer.CfDnaOrigin.WbcMatchedRatio, 0.999718237177, 3.77777777777778, 4.81125224324688)]
    [TestCase(400, 4000, 45, 4000, OncologyAnalyzer.CfDnaOrigin.Somatic, 1.000000000000, 8.5531914893617, 6.56392461740526)]
    [TestCase(50, 199, 0, 1000, OncologyAnalyzer.CfDnaOrigin.LowDepth, 1.000000000000, 128.591133004926, 0)]
    [TestCase(50, 200, 0, 1000, OncologyAnalyzer.CfDnaOrigin.Somatic, 1.000000000000, 127.960784313725, 0)]
    [TestCase(900, 2000, 480, 1000, OncologyAnalyzer.CfDnaOrigin.Germline, 0.000000000000, 0.937552281329457, 21.8634008963653)]
    [TestCase(900, 2000, 150, 999, OncologyAnalyzer.CfDnaOrigin.GermlineAtypical, 0.994908650153, 2.97006644605526, 12.1666065848072)]
    [TestCase(1600, 4000, 300, 2500, OncologyAnalyzer.CfDnaOrigin.WbcMatchedRatio, 0.999999999620, 3.31738460215281, 17.2630601294531)]
    [TestCase(50, 2000, 0, 20, OncologyAnalyzer.CfDnaOrigin.Ambiguous, 0.234875834763, 0.311377245508982, 0)]
    [TestCase(30, 6000, 7, 6000, OncologyAnalyzer.CfDnaOrigin.WbcMatchedRatio, 0.975798346459, 3.55555555555556, 2.33333333333333)]
    [TestCase(90, 3000, 20, 3000, OncologyAnalyzer.CfDnaOrigin.Somatic, 0.999878791880, 4.18181818181818, 4.26401432711221)]
    [TestCase(90, 3000, 3, 300, OncologyAnalyzer.CfDnaOrigin.WbcMatchedJoint, 0.684769903627, 1.86205059920107, 1.34164078649987)]
    [TestCase(12, 2500, 1, 2500, OncologyAnalyzer.CfDnaOrigin.Somatic, 0.977467356385, 4.66666666666667, 0.577350269189626)]
    [TestCase(0, 1000, 0, 1000, OncologyAnalyzer.CfDnaOrigin.Ambiguous, 0.344827586207, 1, 0)]
    [TestCase(700, 1000, 0, 1000, OncologyAnalyzer.CfDnaOrigin.Somatic, 1.000000000000, 351, 0)]
    [TestCase(300, 3000, 60, 2500, OncologyAnalyzer.CfDnaOrigin.Somatic, 0.999999991829, 4.06022078089429, 7.62000762001143)]
    [TestCase(35, 1500, 5, 1200, OncologyAnalyzer.CfDnaOrigin.Somatic, 0.991788407415, 4.2313829787234, 1.88982236504614)]
    public void CallCfDnaVariantOrigin_MatchesOriginalRazaviCode(
        int adCf, int dpCf, int adWbc, int dpWbc, OncologyAnalyzer.CfDnaOrigin origin, double posterior, double ratio, double score)
    {
        OncologyAnalyzer.CfDnaOriginCall call = OncologyAnalyzer.CallCfDnaVariantOrigin(new[] { Counts(adCf, dpCf, adWbc, dpWbc) })[0];

        Assert.Multiple(() =>
        {
            Assert.That(call.Origin, Is.EqualTo(origin));
            Assert.That(call.Posterior, Is.EqualTo(posterior).Within(1e-10));
            Assert.That(call.SmoothedRatio, Is.EqualTo(ratio).Within(1e-12 * ratio));
            Assert.That(call.WbcScore, Is.EqualTo(score).Within(1e-13 * Math.Max(1, score)));
            Assert.That(call.IsWbcMatched, Is.EqualTo(origin is OncologyAnalyzer.CfDnaOrigin.WbcMatchedJoint
                or OncologyAnalyzer.CfDnaOrigin.WbcMatchedRatio));
        });
    }

    // R2 — tools/review/oracles/B25/chip_joint_model_oracle.py: the patent's double integral with scipy quadrature
    // (truncated low-depth case, uncovered WBC locus, lung k-curve, NB and Poisson noise).
    [TestCase(20, 4000, 6, 4000, 1.7, 0, 0, 0, 0, 0.920591872356)]
    [TestCase(1, 300, 0, 0, 1.9, 0, 0, 0, 0, 0.003508771930)]
    [TestCase(30, 50, 2, 20, 1.9, 0, 0, 0, 0, 0.896554591700)]
    [TestCase(12, 4000, 2, 3500, 1.9, 5e-4, 2.5, 2e-4, 1.5, 0.860929932944)]
    [TestCase(12, 4000, 2, 3500, 1.9, 5e-4, double.PositiveInfinity, 2e-4, double.PositiveInfinity, 0.877281591497)]
    public void CfDnaExceedsWbcProbability_MatchesQuadratureOracle(
        int adCf, int dpCf, int adWbc, int dpWbc, double k0, double mCf, double rCf, double mWbc, double rWbc, double expected)
    {
        var model = new OncologyAnalyzer.CfDnaOriginModel
        {
            FoldAtZero = k0,
            CfDnaNoiseRate = mCf,
            CfDnaNoiseDispersion = mCf > 0 ? rCf : double.PositiveInfinity,
            WbcNoiseRate = mWbc,
            WbcNoiseDispersion = mWbc > 0 ? rWbc : double.PositiveInfinity,
        };

        Assert.That(OncologyAnalyzer.CfDnaExceedsWbcProbability(adCf, dpCf, adWbc, dpWbc, model), Is.EqualTo(expected).Within(1e-10));
    }

    // R3 — without noise and truncation the posterior is I_z(ADw + 1, ADc + 1), z = Dw/(Dw + k·Dc): the two AFs are gamma variables.
    [TestCase(20000, 100000, 9000, 100000)]
    [TestCase(40, 100000, 0, 500)]
    [TestCase(3, 500, 30, 100000)]
    [TestCase(400, 60000, 150, 40000)]
    public void CfDnaExceedsWbcProbability_NoNoise_EqualsBetaClosedForm(int adCf, int dpCf, int adWbc, int dpWbc)
    {
        double k = 1.9 + (1.1 * 3.0 * adWbc / dpWbc);
        double expected = Seqeron.Genomics.Infrastructure.StatisticsHelper.RegularizedIncompleteBeta(
            dpWbc / (dpWbc + (k * dpCf)), adWbc + 1, adCf + 1);

        Assert.That(OncologyAnalyzer.CfDnaExceedsWbcProbability(adCf, dpCf, adWbc, dpWbc), Is.EqualTo(expected).Within(1e-9));
    }

    // R4 — US 11,961,589 B2 Fig. 13: k = 1.9 (breast, prostate) / 1.7 (lung) at AF 0, 3 from AF 1/3; thresholds of gdna_params.
    [Test]
    public void CfDnaOriginModel_PublishedPresets()
    {
        OncologyAnalyzer.CfDnaOriginModel breast = OncologyAnalyzer.CfDnaOriginModel.BreastProstate;
        OncologyAnalyzer.CfDnaOriginModel lung = OncologyAnalyzer.CfDnaOriginModel.Lung;

        Assert.Multiple(() =>
        {
            Assert.That(new[] { breast.FoldFor(0), breast.FoldFor(1.0 / 6), breast.FoldFor(1.0 / 3), breast.FoldFor(1) },
                Is.EqualTo(new[] { 1.9, 2.45, 3.0, 3.0 }).Within(1e-12));
            Assert.That(new[] { lung.FoldFor(0), lung.FoldFor(1.0 / 6), lung.FoldFor(0.5) }, Is.EqualTo(new[] { 1.7, 2.35, 3.0 }).Within(1e-12));
            Assert.That((breast.MinPosterior, lung.MinPosterior, new OncologyAnalyzer.CfDnaOriginModel().MinPosterior),
                Is.EqualTo((0.79, 0.82, 0.8)));
        });
    }

    // R5 — a CH variant has about the same VAF in plasma and WBC: the plasma procedure recognises it, the biopsy rule does not.
    [Test]
    public void PlasmaVariantAtWbcVaf_IsWbcMatchedInPlasmaProcedure_NotUnderBiopsyRule()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CallCfDnaVariantOrigin(new[] { Counts(250, 5000, 240, 5000) })[0].IsWbcMatched, Is.True);
            Assert.That(OncologyAnalyzer.CallVariantOrigin(new[] { Var("DNMT3A", 0.05) }, new[] { Wbc(0.048, 240) })[0].Origin,
                Is.EqualTo(OncologyAnalyzer.VariantOrigin.Tumor), "0.048 < 2 x 0.05: the Bolton rule is for solid-tumour biopsies.");
        });
    }

    [Test]
    public void CallCfDnaVariantOrigin_InvalidArguments_Throw()
    {
        var valid = new[] { Counts(5, 1000, 0, 1000) };
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.CallCfDnaVariantOrigin(null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(OncologyAnalyzer.CallCfDnaVariantOrigin(Array.Empty<OncologyAnalyzer.CfDnaWbcCounts>()), Is.Empty);
            Assert.That(() => OncologyAnalyzer.CallCfDnaVariantOrigin(new[] { Counts(11, 10, 0, 10) }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => OncologyAnalyzer.CallCfDnaVariantOrigin(new[] { Counts(1, 10, -1, 10) }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => OncologyAnalyzer.CallCfDnaVariantOrigin(valid, new() { MinPosterior = 1.1 }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => OncologyAnalyzer.CallCfDnaVariantOrigin(valid, new() { FoldHinge = 0 }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => OncologyAnalyzer.CallCfDnaVariantOrigin(valid, new() { WbcNoiseRate = double.NaN }), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => OncologyAnalyzer.CfDnaExceedsWbcProbability(5, 4, 0, 1), NUnit.Framework.Throws.ArgumentException);
        });
    }

    // R6 — edge, depth, quality, synonymous, germline and biopsy labels: output of chip_razavi_labels_oracle.R (original
    // update_filter and label_bio_source; the last column is the bio_source rule of the paper's analysis script).
    [TestCase(250, 5000, 1, 5000, 100, true, false, false, true, 0, CfOrigin.ReadEdge, CfSource.Noise, CfSource.Noise)]
    [TestCase(25, 100, 1, 5000, 100, true, false, false, true, 0, CfOrigin.ReadEdge, CfSource.Noise, CfSource.Noise)]
    [TestCase(50, 199, 0, 1000, 10, false, false, false, true, 0, CfOrigin.LowDepth, CfSource.Noise, CfSource.Noise)]
    [TestCase(250, 5000, 1, 5000, 59.9, false, false, false, true, 0, CfOrigin.LowQuality, CfSource.Noise, CfSource.Noise)]
    [TestCase(250, 5000, 1, 5000, 60, false, false, false, true, 0, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.UnknownSource)]
    [TestCase(2500, 5000, 2500, 5000, 59, false, false, false, true, 0, CfOrigin.LowQuality, CfSource.Noise, CfSource.Noise)]
    [TestCase(2500, 5000, 2500, 5000, 100, false, true, false, true, 0, CfOrigin.Germline, CfSource.Germline, CfSource.Germline)]
    [TestCase(2500, 5000, 1500, 5000, 100, false, false, false, true, 0, CfOrigin.GermlineAtypical, CfSource.Germline, CfSource.Germline)]
    [TestCase(5000, 5000, 4990, 5000, 100, false, false, false, true, 0, CfOrigin.Germline, CfSource.Germline, CfSource.Germline)]
    [TestCase(250, 5000, 1, 5000, 100, false, true, false, true, 0, CfOrigin.Synonymous, CfSource.Other, CfSource.Other)]
    [TestCase(250, 5000, 240, 5000, 100, false, true, false, true, 0, CfOrigin.Synonymous, CfSource.Other, CfSource.Other)]
    [TestCase(250, 5000, 240, 5000, 100, false, false, true, true, 0, CfOrigin.WbcMatchedJoint, CfSource.WbcMatched, CfSource.BiopsyMatched)]
    [TestCase(250, 5000, 1, 5000, 100, false, false, true, true, 9, CfOrigin.Somatic, CfSource.BiopsyMatched, CfSource.BiopsyMatched)]
    [TestCase(250, 5000, 1, 5000, 100, false, false, true, false, 9, CfOrigin.Somatic, CfSource.BiopsyMatched, CfSource.BiopsyOnly)]
    [TestCase(250, 5000, 1, 5000, 100, false, true, true, true, 0, CfOrigin.Synonymous, CfSource.BiopsyMatched, CfSource.BiopsyMatched)]
    [TestCase(5, 3000, 0, 800, 100, false, false, true, true, 0, CfOrigin.Ambiguous, CfSource.BiopsyMatched, CfSource.BiopsyMatched)]
    [TestCase(250, 5000, 1, 5000, 100, true, false, true, true, 0, CfOrigin.ReadEdge, CfSource.Noise, CfSource.BiopsyMatched)]
    [TestCase(2500, 5000, 2500, 5000, 100, false, false, true, true, 0, CfOrigin.Germline, CfSource.Germline, CfSource.BiopsyMatched)]
    [TestCase(250, 5000, 1, 5000, 100, false, false, false, true, 2, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.UnknownSource)]
    [TestCase(250, 5000, 1, 5000, 100, false, false, false, true, 3, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.BiopsyReads)]
    [TestCase(250, 5000, 240, 5000, 100, false, false, false, true, 3, CfOrigin.WbcMatchedJoint, CfSource.WbcMatched, CfSource.WbcMatched)]
    [TestCase(250, 5000, 100, 5000, 100, false, false, false, true, 3, CfOrigin.WbcMatchedRatio, CfSource.WbcMatched, CfSource.WbcMatched)]
    public void CallCfDnaVariantOrigin_WithAnnotation_MatchesOriginalRazaviCode(
        int adCf, int dpCf, int adWbc, int dpWbc, double quality, bool readEdge, bool synonymous, bool inBiopsy, bool inCfDna, int biopsyAltReads,
        CfOrigin origin, CfSource labelSource, CfSource analysisSource)
    {
        var annotation = new OncologyAnalyzer.CfDnaVariantAnnotation
        {
            Quality = quality,
            IsReadEdge = readEdge,
            IsSynonymous = synonymous,
            CalledInBiopsy = inBiopsy,
            CalledInCfDna = inCfDna,
            BiopsyAltReads = biopsyAltReads,
        };
        var variants = new[] { Counts(adCf, dpCf, adWbc, dpWbc) with { Annotation = annotation } };

        OncologyAnalyzer.CfDnaOriginCall analysis = OncologyAnalyzer.CallCfDnaVariantOrigin(variants)[0];
        OncologyAnalyzer.CfDnaOriginCall label = OncologyAnalyzer.CallCfDnaVariantOrigin(
            variants, new() { SourceRule = OncologyAnalyzer.CfDnaSourceRule.LabelBioSource })[0];

        Assert.Multiple(() =>
        {
            Assert.That(analysis.Origin, Is.EqualTo(origin));
            Assert.That(label.Origin, Is.EqualTo(origin));
            Assert.That(analysis.Source, Is.EqualTo(analysisSource));
            Assert.That(label.Source, Is.EqualTo(labelSource));
        });
    }

    // R7 — cohort of 25 patients (same oracle): pooled germline statistic; a variant below the posterior threshold in > 5% of the
    // patients is an artefact in all of them. P25 carries one variant of its own only.
    [Test]
    public void CallCfDnaCohortOrigin_MatchesOriginalRazaviCode()
    {
        (int Locus, string Patient, int AdCf, int DpCf, int AdWbc, int DpWbc, double Quality, bool Edge, bool Synonymous, bool Biopsy,
            CfOrigin Origin, CfSource LabelSource, CfSource AnalysisSource, double Deviation, double Recurrence)[] rows =
        [
            (1, "P1", 250, 5000, 240, 5000, 100, false, false, false, CfOrigin.Artifact, CfSource.Noise, CfSource.Noise, 0.000955833590641003, 0.08),
            (1, "P2", 100, 4000, 95, 4000, 100, false, false, true, CfOrigin.Artifact, CfSource.Noise, CfSource.BiopsyMatched, 0.000955833590641003, 0.08),
            (1, "P3", 250, 5000, 1, 5000, 100, false, false, false, CfOrigin.Artifact, CfSource.Noise, CfSource.Noise, 0.000955833590641003, 0.08),
            (2, "P1", 250, 5000, 240, 5000, 100, false, false, false, CfOrigin.WbcMatchedJoint, CfSource.WbcMatched, CfSource.WbcMatched, 0.00115178963055599, 0.04),
            (2, "P4", 250, 5000, 1, 5000, 100, false, false, false, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.UnknownSource, 0.00115178963055599, 0.04),
            (3, "P5", 2500, 5000, 2400, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.000300611541352281, 0.12),
            (3, "P6", 2500, 5000, 2600, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.000300611541352281, 0.12),
            (3, "P7", 5000, 5000, 4950, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.000300611541352281, 0.12),
            (4, "P8", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.GermlineAtypical, CfSource.Germline, CfSource.Germline, 0.0200060010997201, 0.08),
            (4, "P9", 2500, 5000, 1500, 5000, 100, false, false, false, CfOrigin.GermlineAtypical, CfSource.Germline, CfSource.Germline, 0.0200060010997201, 0.08),
            (5, "P10", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.00426848209422967, 0.24),
            (5, "P11", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.00426848209422967, 0.24),
            (5, "P12", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.00426848209422967, 0.24),
            (5, "P13", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.00426848209422967, 0.24),
            (5, "P14", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.00426848209422967, 0.24),
            (5, "P15", 2500, 5000, 1700, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 0.00426848209422967, 0.24),
            (6, "P16", 250, 5000, 1, 5000, 100, false, false, false, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.UnknownSource, 3.999200119984e-08, 0),
            (6, "P17", 250, 5000, 1, 5000, 100, false, false, false, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.UnknownSource, 3.999200119984e-08, 0),
            (6, "P18", 250, 5000, 1, 5000, 100, false, false, false, CfOrigin.Somatic, CfSource.UnknownSource, CfSource.UnknownSource, 3.999200119984e-08, 0),
            (7, "P19", 250, 5000, 240, 5000, 10, false, false, false, CfOrigin.LowQuality, CfSource.Noise, CfSource.Noise, 0.00153570617674092, 0.08),
            (7, "P20", 250, 5000, 240, 5000, 100, true, false, false, CfOrigin.ReadEdge, CfSource.Noise, CfSource.Noise, 0.00153570617674092, 0.08),
            (7, "P21", 250, 5000, 1, 5000, 100, false, true, false, CfOrigin.Artifact, CfSource.Noise, CfSource.Noise, 0.00153570617674092, 0.08),
            (8, "P22", 2500, 5000, 2500, 5000, 100, false, false, false, CfOrigin.Germline, CfSource.Germline, CfSource.Germline, 8.33166691663611e-10, 0.12),
            (8, "P23", 5, 3000, 0, 800, 100, false, false, false, CfOrigin.Artifact, CfSource.Noise, CfSource.Noise, 8.33166691663611e-10, 0.12),
            (8, "P24", 5, 3000, 0, 800, 100, false, false, false, CfOrigin.Artifact, CfSource.Noise, CfSource.Noise, 8.33166691663611e-10, 0.12),
        ];
        OncologyAnalyzer.CfDnaCohortVariant[] cohort = PadCohort(25, rows.Select(r => new OncologyAnalyzer.CfDnaCohortVariant(
            r.Patient,
            Counts(r.AdCf, r.DpCf, r.AdWbc, r.DpWbc) with
            {
                Chromosome = r.Patient is "P1" ? "chr1" : "1",
                Position = r.Locus,
                Annotation = new() { Quality = r.Quality, IsReadEdge = r.Edge, IsSynonymous = r.Synonymous, CalledInBiopsy = r.Biopsy },
            })));

        IReadOnlyList<OncologyAnalyzer.CfDnaCohortCall> analysis = OncologyAnalyzer.CallCfDnaCohortOrigin(cohort);
        IReadOnlyList<OncologyAnalyzer.CfDnaCohortCall> label = OncologyAnalyzer.CallCfDnaCohortOrigin(
            cohort, new() { SourceRule = OncologyAnalyzer.CfDnaSourceRule.LabelBioSource });

        Assert.That(analysis, Has.Count.EqualTo(cohort.Length));
        Assert.Multiple(() =>
        {
            for (int i = 0; i < rows.Length; i++)
            {
                string row = $"locus {rows[i].Locus}, {rows[i].Patient}";
                Assert.That(analysis[i].PatientId, Is.EqualTo(rows[i].Patient), row);
                Assert.That(analysis[i].Call.Counts, Is.EqualTo(cohort[i].Counts), row);
                Assert.That(analysis[i].Call.Origin, Is.EqualTo(rows[i].Origin), row);
                Assert.That(label[i].Call.Origin, Is.EqualTo(rows[i].Origin), row);
                Assert.That(analysis[i].Call.Source, Is.EqualTo(rows[i].AnalysisSource), row);
                Assert.That(label[i].Call.Source, Is.EqualTo(rows[i].LabelSource), row);
                Assert.That(analysis[i].GermlineDeviation, Is.EqualTo(rows[i].Deviation).Within(1e-12).Percent, row);
                Assert.That(analysis[i].WbcFilteredRecurrence, Is.EqualTo(rows[i].Recurrence).Within(1e-14), row);
            }
        });
    }

    // R8 — the recurrence limit is strict (same oracle): 1 of 19 is an artefact, 1 of 20 and 2 of 40 are not.
    [TestCase(19, 1, CfOrigin.Artifact)]
    [TestCase(20, 1, CfOrigin.WbcMatchedJoint)]
    [TestCase(40, 2, CfOrigin.WbcMatchedJoint)]
    public void CallCfDnaCohortOrigin_RecurrenceBoundary(int patients, int carriers, CfOrigin expected)
    {
        OncologyAnalyzer.CfDnaCohortVariant[] cohort = PadCohort(patients, Enumerable.Range(1, carriers)
            .Select(i => new OncologyAnalyzer.CfDnaCohortVariant($"P{i}", Counts(250, 5000, 240, 5000))));

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CallCfDnaCohortOrigin(cohort)[0].Call.Origin, Is.EqualTo(expected));
            Assert.That(OncologyAnalyzer.CallCfDnaCohortOrigin(cohort, new() { MaxWbcFilteredRecurrence = 1 })[0].Call.Origin,
                Is.EqualTo(CfOrigin.WbcMatchedJoint), "1 switches the rule off");
        });
    }

    // R9 — without annotation nothing changes, and an unknown quality score is no low score.
    [Test]
    public void CallCfDnaVariantOrigin_EmptyAnnotation_EqualsNone()
    {
        foreach ((int adCf, int dpCf, int adWbc, int dpWbc) in new[] { (250, 5000, 1, 5000), (250, 5000, 240, 5000), (5, 3000, 0, 800), (50, 199, 0, 1000) })
        {
            OncologyAnalyzer.CfDnaWbcCounts counts = Counts(adCf, dpCf, adWbc, dpWbc);
            OncologyAnalyzer.CfDnaOriginCall plain = OncologyAnalyzer.CallCfDnaVariantOrigin(new[] { counts })[0];
            OncologyAnalyzer.CfDnaOriginCall annotated = OncologyAnalyzer.CallCfDnaVariantOrigin(new[] { counts with { Annotation = new() } })[0];
            Assert.That((annotated.Origin, annotated.Source), Is.EqualTo((plain.Origin, plain.Source)));
        }
    }

    [Test]
    public void CallCfDnaCohortOrigin_InvalidArguments_Throw()
    {
        OncologyAnalyzer.CfDnaCohortVariant valid = new("P1", Counts(5, 3000, 0, 3000));
        Assert.Multiple(() =>
        {
            Assert.That(() => OncologyAnalyzer.CallCfDnaCohortOrigin(null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(OncologyAnalyzer.CallCfDnaCohortOrigin([]), Is.Empty);
            foreach (OncologyAnalyzer.CfDnaCohortVariant[] bad in new OncologyAnalyzer.CfDnaCohortVariant[][]
            {
                [valid, valid],
                [valid with { PatientId = null! }],
                [default],
                [valid with { Counts = valid.Counts with { Chromosome = null! } }],
                [valid with { Counts = Counts(2, 1, 0, 1) }],
                [valid with { Counts = valid.Counts with { Annotation = new() { Quality = double.NaN } } }],
                [valid with { Counts = valid.Counts with { Annotation = new() { BiopsyAltReads = -1 } } }],
            })
            {
                Assert.That(() => OncologyAnalyzer.CallCfDnaCohortOrigin(bad), NUnit.Framework.Throws.ArgumentException);
            }

            foreach (OncologyAnalyzer.CfDnaOriginModel bad in new OncologyAnalyzer.CfDnaOriginModel[]
            {
                new() { MinQuality = double.NaN }, new() { MaxGermlineDeviation = double.NaN }, new() { MaxWbcFilteredRecurrence = double.NaN },
                new() { BiopsyAltReadCutoff = -1 }, new() { SourceRule = (OncologyAnalyzer.CfDnaSourceRule)9 },
            })
            {
                Assert.That(() => OncologyAnalyzer.CallCfDnaCohortOrigin([valid], bad), NUnit.Framework.Throws.ArgumentException);
            }
        });
    }

    // Adds patients with one variant of their own until the cohort has the given number of patients.
    private static OncologyAnalyzer.CfDnaCohortVariant[] PadCohort(int patients, IEnumerable<OncologyAnalyzer.CfDnaCohortVariant> variants)
    {
        List<OncologyAnalyzer.CfDnaCohortVariant> cohort = variants.ToList();
        HashSet<string> present = cohort.Select(v => v.PatientId).ToHashSet();
        cohort.AddRange(Enumerable.Range(1, patients).Where(i => !present.Contains($"P{i}")).Select(i =>
            new OncologyAnalyzer.CfDnaCohortVariant($"P{i}", Counts(250, 5000, 1, 5000) with { Position = 1000 + i })));
        return cohort.ToArray();
    }

    #endregion

    #region WHO 5th edition CH driver criteria (Khoury 2022, Supplemental Table S1)

    private static OncologyAnalyzer.ChipMutation Sub(string change) => new(
        OncologyAnalyzer.ChipMutationClass.Missense,
        int.Parse(change[1..^1], System.Globalization.CultureInfo.InvariantCulture),
        ReferenceResidue: change[..1],
        AlternateResidues: change[^1..]);

    // W1 — substitutions; each row is a criterion or its direct neighbour in Table S1.
    [TestCase("DNMT3A", "R882H", true)]   // 634-912
    [TestCase("DNMT3A", "A351V", false)]  // 292-350
    [TestCase("TET2", "I1873T", true)]    // 1843-2002
    [TestCase("TET2", "I1762V", false)]   // germline polymorphism outside both ranges
    [TestCase("JAK2", "V617F", true)]
    [TestCase("JAK2", "V617L", false)]
    [TestCase("JAK2", "K539L", true)]     // 536-547
    [TestCase("TP53", "P72R", true)]
    [TestCase("TP53", "R175H", true)]
    [TestCase("TP53", "A94T", false)]
    [TestCase("TP53", "R337H", true)]
    [TestCase("SF3B1", "K700E", true)]
    [TestCase("SF3B1", "K528E", false)]
    [TestCase("SRSF2", "P95H", true)]
    [TestCase("IDH1", "R132H", true)]
    [TestCase("IDH2", "R172K", true)]
    [TestCase("KRAS", "G12D", true)]
    [TestCase("KRAS", "K117N", false)]
    [TestCase("NRAS", "A146T", false)]
    [TestCase("CTCF", "R377H", true)]
    [TestCase("CTCF", "R377S", false)]
    [TestCase("ASXL1", "G646W", false)]   // truncating only
    [TestCase("BRAF", "V600E", true)]
    [TestCase("KIT", "D816V", true)]
    [TestCase("MPL", "W515L", true)]
    [TestCase("MYD88", "L265P", true)]
    [TestCase("U2AF2", "R150C", true)]
    [TestCase("EGFR", "L858R", false)]
    public void ClassifyWhoChipDriver_Substitutions(string gene, string change, bool driver)
    {
        Assert.That(OncologyAnalyzer.ClassifyWhoChipDriver(gene, Sub(change)),
            Is.EqualTo(driver ? OncologyAnalyzer.ChipDriverStatus.Driver : OncologyAnalyzer.ChipDriverStatus.NotDriver));
    }

    // W2 — truncating, in-frame and exon-restricted criteria, and undecidable input.
    [TestCase("TET2", OncologyAnalyzer.ChipMutationClass.Frameshift, null, null, null, null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("dnmt3a", OncologyAnalyzer.ChipMutationClass.SpliceSite, null, null, null, null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("SF3B1", OncologyAnalyzer.ChipMutationClass.Nonsense, 700, null, null, null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("ASXL1", OncologyAnalyzer.ChipMutationClass.Frameshift, 646, null, null, 12, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("ASXL1", OncologyAnalyzer.ChipMutationClass.Nonsense, 100, null, null, 4, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("ASXL1", OncologyAnalyzer.ChipMutationClass.Frameshift, 646, null, null, null, OncologyAnalyzer.ChipDriverStatus.Undetermined)]
    [TestCase("PPM1D", OncologyAnalyzer.ChipMutationClass.Nonsense, 458, null, null, 6, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("CALR", OncologyAnalyzer.ChipMutationClass.Frameshift, 367, null, null, 9, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("CALR", OncologyAnalyzer.ChipMutationClass.Nonsense, 367, null, null, 9, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("CSF3R", OncologyAnalyzer.ChipMutationClass.Nonsense, 741, null, null, null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("CSF3R", OncologyAnalyzer.ChipMutationClass.Nonsense, 740, null, null, null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("NOTCH1", OncologyAnalyzer.ChipMutationClass.Missense, 1600, null, null, 26, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("NOTCH1", OncologyAnalyzer.ChipMutationClass.Missense, 1000, null, null, 19, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("SRSF2", OncologyAnalyzer.ChipMutationClass.InFrameDeletion, 95, 102, null, null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("SRSF2", OncologyAnalyzer.ChipMutationClass.InFrameDeletion, 96, 102, null, null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("JAK2", OncologyAnalyzer.ChipMutationClass.InFrameDeletion, 542, 543, null, null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("KIT", OncologyAnalyzer.ChipMutationClass.InFrameDeletion, 551, 559, null, null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("KIT", OncologyAnalyzer.ChipMutationClass.InFrameDeletion, 551, 558, null, null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("KIT", OncologyAnalyzer.ChipMutationClass.InFrameInsertion, 503, 504, "AY", null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("MPL", OncologyAnalyzer.ChipMutationClass.InFrameDelins, 515, 518, "KT", null, OncologyAnalyzer.ChipDriverStatus.Driver)]
    [TestCase("MPL", OncologyAnalyzer.ChipMutationClass.InFrameDelins, 515, 518, "RT", null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase("JAK2", OncologyAnalyzer.ChipMutationClass.Missense, 617, null, null, null, OncologyAnalyzer.ChipDriverStatus.Undetermined)]
    [TestCase("ZBTB33", OncologyAnalyzer.ChipMutationClass.Missense, 400, null, null, null, OncologyAnalyzer.ChipDriverStatus.Undetermined)]
    [TestCase("TET2", OncologyAnalyzer.ChipMutationClass.Other, 1900, null, null, null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    [TestCase(null, OncologyAnalyzer.ChipMutationClass.Frameshift, null, null, null, null, OncologyAnalyzer.ChipDriverStatus.NotDriver)]
    public void ClassifyWhoChipDriver_OtherClasses(
        string? gene, OncologyAnalyzer.ChipMutationClass mutationClass, int? first, int? last, string? alternate, int? exon,
        OncologyAnalyzer.ChipDriverStatus expected)
    {
        var mutation = new OncologyAnalyzer.ChipMutation(mutationClass, first, last, null, alternate, exon);

        Assert.That(OncologyAnalyzer.ClassifyWhoChipDriver(gene, mutation), Is.EqualTo(expected));
    }

    // W3 — WHO definition = driver mutation AND VAF >= 2% (>= 4% X-linked in males).
    [Test]
    public void IdentifyWhoChipDrivers_AppliesCriteriaAndVafThresholds()
    {
        var frameshift = new OncologyAnalyzer.ChipMutation(OncologyAnalyzer.ChipMutationClass.Frameshift);
        var variants = new[]
        {
            (Var("DNMT3A", 0.02, pos: 1), Sub("R882H")),
            (Var("DNMT3A", 0.019, pos: 2), Sub("R882H")),
            (Var("DNMT3A", 0.30, pos: 3), Sub("A351V")),
            (Var("BCOR", 0.03, chrom: "chrX", pos: 4), frameshift),
            (Var("STAG2", 0.04, chrom: "X", pos: 5), frameshift),
        };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IdentifyWhoChipDrivers(variants, isMale: true).Select(v => v.Position), Is.EqualTo(new[] { 1, 5 }));
            Assert.That(OncologyAnalyzer.IdentifyWhoChipDrivers(variants, isMale: false).Select(v => v.Position), Is.EqualTo(new[] { 1, 4, 5 }));
            Assert.That(() => OncologyAnalyzer.IdentifyWhoChipDrivers(null!, true), NUnit.Framework.Throws.ArgumentNullException);
        });
    }

    // W4 — panel sizes: Table S1 has 55 genes (counted from the supplement), chip_genes of the Razavi 2019 code 15.
    [Test]
    public void PublishedPanels_HaveTheSourcedSizes()
    {
        Assert.That((OncologyAnalyzer.WhoChipGenes.Count, OncologyAnalyzer.RazaviChipGenes.Count), Is.EqualTo((55, 15)));
    }

    #endregion
}
