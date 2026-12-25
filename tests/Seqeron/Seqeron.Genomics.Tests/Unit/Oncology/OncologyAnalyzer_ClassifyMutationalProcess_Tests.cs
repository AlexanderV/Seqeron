// ONCO-SIG-004 — Mutational Process Classification (SBS exposure → active processes)
// Evidence: docs/Evidence/ONCO-SIG-004-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-SIG-004.md
// Source: Rosenthal R. et al. (2016). deconstructSigs. Genome Biology 17:31. https://doi.org/10.1186/s13059-016-0893-4
//         deconstructSigs whichSignatures.R (signature.cutoff = 0.06). https://github.com/raerose01/deconstructSigs/blob/master/R/whichSignatures.R
//         COSMIC SBS proposed aetiologies. https://cancer.sanger.ac.uk/signatures/sbs/
//         Alexandrov L.B. et al. (2020). Nature 578:94-101. https://doi.org/10.1038/s41586-020-1943-3

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ClassifyMutationalProcess_Tests
{
    // Hand-derived dataset (Evidence §Test Datasets): raw exposures sum to 100, so normalized = raw/100.
    // SBS2 0.50, SBS13 0.30 -> APOBEC 0.80; SBS1 0.15 -> Aging; SBS4 0.05 < 0.06 -> dropped.
    private static IReadOnlyList<(string, double)> CanonicalDataset() => new (string, double)[]
    {
        ("SBS2", 50), ("SBS13", 30), ("SBS1", 15), ("SBS4", 5),
    };

    private static double ContributionOf(MutationalProcessClassification c, MutationalProcess p) =>
        c.ActiveProcesses.Single(a => a.Process == p).Contribution;

    #region ClassifyMutationalProcess — contributions, cutoff, aggregation, dominance

    // M1 — normalized contribution = exposure / Σ exposure (deconstructSigs: weights normalized 0..1).
    [Test]
    public void ClassifyMutationalProcess_NormalizesContributionsByTotal()
    {
        var result = ClassifyMutationalProcess(CanonicalDataset());

        // APOBEC = SBS2(0.50)+SBS13(0.30) = 0.80; Aging = SBS1(0.15). These are exact raw/100 sums.
        Assert.Multiple(() =>
        {
            Assert.That(ContributionOf(result, MutationalProcess.Apobec), Is.EqualTo(0.80).Within(1e-10),
                "APOBEC = (50+30)/100 = 0.80 per normalized additive contributions (Rosenthal 2016).");
            Assert.That(ContributionOf(result, MutationalProcess.Aging), Is.EqualTo(0.15).Within(1e-10),
                "Aging = SBS1 15/100 = 0.15.");
        });
    }

    // M2 — a signature whose normalized contribution < 0.06 is excluded (deconstructSigs 6% cutoff).
    [Test]
    public void ClassifyMutationalProcess_SubCutoffSignature_IsExcluded()
    {
        var result = ClassifyMutationalProcess(CanonicalDataset());

        // SBS4 = 0.05 < 0.06 -> Tobacco smoking must NOT appear as an active process.
        Assert.That(result.ActiveProcesses.Any(a => a.Process == MutationalProcess.TobaccoSmoking), Is.False,
            "SBS4 at 0.05 is below the 0.06 cutoff and must be dropped (weights[weights<0.06]<-0).");
    }

    // M3 — boundary: a contribution of exactly 0.06 is RETAINED (strict less-than cutoff).
    [Test]
    public void ClassifyMutationalProcess_ContributionExactlyAtCutoff_IsRetained()
    {
        // SBS4 = 6, others = 94: SBS4 normalized = 6/100 = 0.06 exactly; SBS1 = 0.94.
        var exposures = new (string, double)[] { ("SBS1", 94), ("SBS4", 6) };

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses.Any(a => a.Process == MutationalProcess.TobaccoSmoking), Is.True,
                "0.06 is NOT < 0.06, so SBS4 is retained (strict-less-than cutoff, deconstructSigs).");
            Assert.That(ContributionOf(result, MutationalProcess.TobaccoSmoking), Is.EqualTo(0.06).Within(1e-10),
                "Tobacco contribution = 6/100 = 0.06.");
        });
    }

    // M4 — just below the boundary (< 0.06) is excluded.
    [Test]
    public void ClassifyMutationalProcess_ContributionJustBelowCutoff_IsExcluded()
    {
        // SBS4 = 5.999, total = 100 -> 0.05999 < 0.06 -> excluded.
        var exposures = new (string, double)[] { ("SBS1", 94.001), ("SBS4", 5.999) };

        var result = ClassifyMutationalProcess(exposures);

        Assert.That(result.ActiveProcesses.Any(a => a.Process == MutationalProcess.TobaccoSmoking), Is.False,
            "0.05999 < 0.06 so SBS4 is excluded.");
    }

    // M5 — APOBEC aggregation: SBS2 + SBS13 sum into one APOBEC contribution.
    [Test]
    public void ClassifyMutationalProcess_AggregatesApobecSignatures()
    {
        var exposures = new (string, double)[] { ("SBS2", 50), ("SBS13", 30) }; // total 80

        var result = ClassifyMutationalProcess(exposures);

        Assert.That(ContributionOf(result, MutationalProcess.Apobec), Is.EqualTo(1.0).Within(1e-10),
            "Only APOBEC signatures present -> APOBEC = (50+30)/80 = 1.0 (additive weights).");
    }

    // M6 — active set is exactly {APOBEC, Aging} for the canonical dataset.
    [Test]
    public void ClassifyMutationalProcess_ActiveSet_ExcludesSubCutoffProcess()
    {
        var result = ClassifyMutationalProcess(CanonicalDataset());

        var active = result.ActiveProcesses.Select(a => a.Process).ToArray();
        Assert.That(active, Is.EquivalentTo(new[] { MutationalProcess.Apobec, MutationalProcess.Aging }),
            "Active processes are APOBEC and Aging; Tobacco (SBS4 sub-cutoff) is excluded.");
    }

    // M7 — dominant process is the one with the largest aggregated contribution (APOBEC 0.80 > Aging 0.15).
    [Test]
    public void ClassifyMutationalProcess_DominantProcess_IsLargestContribution()
    {
        var result = ClassifyMutationalProcess(CanonicalDataset());

        Assert.Multiple(() =>
        {
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Apobec),
                "APOBEC (0.80) > Aging (0.15) -> dominant = APOBEC.");
            Assert.That(result.ActiveProcesses[0].Process, Is.EqualTo(MutationalProcess.Apobec),
                "Active processes are ordered by descending contribution; APOBEC first.");
        });
    }

    // M8 — MMR aggregation: SBS6/SBS15/SBS20/SBS26 all collapse into one MMR-deficiency process.
    [Test]
    public void ClassifyMutationalProcess_AggregatesMismatchRepairSignatures()
    {
        var exposures = new (string, double)[]
        {
            ("SBS6", 25), ("SBS15", 25), ("SBS20", 25), ("SBS26", 25), // total 100
        };

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses, Has.Count.EqualTo(1),
                "All four signatures map to MMR deficiency -> a single active process.");
            Assert.That(ContributionOf(result, MutationalProcess.MismatchRepairDeficiency),
                Is.EqualTo(1.0).Within(1e-10),
                "MMR = (25+25+25+25)/100 = 1.0 (four MMR signatures summed).");
        });
    }

    // C1 — UV multi-subtype: SBS7a + SBS7b both map to UV and sum.
    [Test]
    public void ClassifyMutationalProcess_AggregatesUvSubtypes()
    {
        var exposures = new (string, double)[] { ("SBS7a", 40), ("SBS7b", 60) }; // total 100

        var result = ClassifyMutationalProcess(exposures);

        Assert.That(ContributionOf(result, MutationalProcess.UltravioletLight), Is.EqualTo(1.0).Within(1e-10),
            "SBS7a (0.40) + SBS7b (0.60) -> UV = 1.0 (all SBS7 subtypes are UV).");
    }

    // S3 — single dominant signature: one signature at 100% -> one active process, it is dominant.
    [Test]
    public void ClassifyMutationalProcess_SingleSignature_IsSoleDominant()
    {
        var exposures = new (string, double)[] { ("SBS4", 200) };

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.TobaccoSmoking),
                "Only Tobacco present -> dominant = Tobacco smoking.");
            Assert.That(ContributionOf(result, MutationalProcess.TobaccoSmoking), Is.EqualTo(1.0).Within(1e-10),
                "Single signature normalized to 1.0.");
        });
    }

    // S4 — custom cutoff override: raising the cutoff to 0.20 drops the 0.15 Aging signature.
    [Test]
    public void ClassifyMutationalProcess_CustomCutoff_DropsSignatureBelowOverride()
    {
        var result = ClassifyMutationalProcess(CanonicalDataset(), contributionCutoff: 0.20);

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses.Any(a => a.Process == MutationalProcess.Aging), Is.False,
                "Aging (SBS1 = 0.15) is below the 0.20 override cutoff and is dropped.");
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Apobec),
                "APOBEC (0.80 >= 0.20) survives and remains dominant.");
        });
    }

    #endregion

    #region Edge cases and invalid input

    // S1 — all-zero exposures: Σ = 0 -> no active processes, dominant = Unknown (INV-05).
    [Test]
    public void ClassifyMutationalProcess_AllZeroExposures_ReturnsEmpty()
    {
        var exposures = new (string, double)[] { ("SBS1", 0), ("SBS2", 0) };

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses, Is.Empty, "Σ exposure = 0 -> no active processes.");
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Unknown),
                "No process active -> dominant = Unknown.");
        });
    }

    // Weights that add up to less than 1 (a catalog of fractions): the cutoff applies to the weights divided by their
    // sum. Expected: the lines `weights <- w/sum(w)` to `unknown <- 1 - sum(weights)` of deconstructSigs 1.9.0
    // R/whichSignatures.R executed on the same w with signature.cutoff = 0.06.
    [TestCase(0.02, 0.1, 0.7142857142857143, 0.0, 0.23809523809523811)]
    [TestCase(0.024, 0.076, 0.75, 0.060000000000000005, 0.19)]
    public void ClassifyMutationalProcess_TotalBelowOne_IsNormalisedBeforeTheCutoff(
        double sbs4, double sbs1, double apobec, double tobacco, double aging)
    {
        double[][] unitSignatures = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        SignatureFitResult fit = FitSignatures([0.3, sbs4, sbs1], unitSignatures);

        var result = ClassifyMutationalProcess(
            [("SBS2", fit.Exposures[0]), ("SBS4", fit.Exposures[1]), ("SBS1", fit.Exposures[2])]);

        double Weight(MutationalProcess process) => result.ActiveProcesses.Where(a => a.Process == process).Sum(a => a.Contribution);
        Assert.Multiple(() =>
        {
            Assert.That(Weight(MutationalProcess.Apobec), Is.EqualTo(apobec).Within(1e-12));
            Assert.That(Weight(MutationalProcess.TobaccoSmoking), Is.EqualTo(tobacco).Within(1e-12));
            Assert.That(Weight(MutationalProcess.Aging), Is.EqualTo(aging).Within(1e-12));
            Assert.That(result.ActiveProcesses, Has.Count.EqualTo(tobacco > 0 ? 3 : 2));
            Assert.That(fit.NormalizedExposures.Sum(), Is.EqualTo(1.0).Within(1e-12));
        });
    }

    // Empty list -> empty result.
    [Test]
    public void ClassifyMutationalProcess_EmptyList_ReturnsEmpty()
    {
        var result = ClassifyMutationalProcess(Array.Empty<(string, double)>());

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses, Is.Empty, "No exposures -> no active processes.");
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Unknown), "No dominant process.");
        });
    }

    // S2 — unmapped signature label contributes to no recognized process.
    [Test]
    public void ClassifyMutationalProcess_UnmappedSignature_ContributesToNoProcess()
    {
        // SBS8 has COSMIC proposed aetiology "Unknown" (not in the map); SBS2 is APOBEC.
        var exposures = new (string, double)[] { ("SBS2", 50), ("SBS8", 50) };

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses, Has.Count.EqualTo(1),
                "Only the mapped SBS2 forms a process; SBS8 (unknown aetiology) contributes to none.");
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Apobec),
                "APOBEC is the only recognized active process.");
        });
    }

    [Test]
    public void ClassifyMutationalProcess_NullExposures_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => ClassifyMutationalProcess(null!),
            "Null exposures list is invalid.");
    }

    [Test]
    public void ClassifyMutationalProcess_NegativeExposure_Throws()
    {
        var exposures = new (string, double)[] { ("SBS1", -1.0) };

        Assert.Throws<ArgumentException>(
            () => ClassifyMutationalProcess(exposures),
            "Negative exposures are invalid.");
    }

    // NaN exposure is invalid input (contract §3.3: "a negative or NaN exposure → ArgumentException").
    [Test]
    public void ClassifyMutationalProcess_NaNExposure_Throws()
    {
        var exposures = new (string, double)[] { ("SBS1", double.NaN) };

        Assert.Throws<ArgumentException>(
            () => ClassifyMutationalProcess(exposures),
            "A NaN exposure is invalid.");
    }

    // NaN cutoff is rejected before the [0,1) range check (contract §3.3).
    [Test]
    public void ClassifyMutationalProcess_NaNCutoff_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => ClassifyMutationalProcess(CanonicalDataset(), contributionCutoff: double.NaN),
            "A NaN cutoff is outside the valid [0,1) interval.");
    }

    // Tie-break ordering: two processes with equal aggregated contribution are ordered by the
    // MutationalProcess enum value (Aging=1 before Apobec=2), so dominant is the lower enum.
    // Aging (SBS1=0.50) and APOBEC (SBS2=0.50) tie at 0.50 each.
    [Test]
    public void ClassifyMutationalProcess_EqualContributions_OrderedByProcessEnum()
    {
        var exposures = new (string, double)[] { ("SBS1", 50), ("SBS2", 50) }; // total 100

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(ContributionOf(result, MutationalProcess.Aging), Is.EqualTo(0.50).Within(1e-10),
                "Aging = SBS1 50/100 = 0.50.");
            Assert.That(ContributionOf(result, MutationalProcess.Apobec), Is.EqualTo(0.50).Within(1e-10),
                "APOBEC = SBS2 50/100 = 0.50.");
            Assert.That(result.ActiveProcesses[0].Process, Is.EqualTo(MutationalProcess.Aging),
                "On equal contribution the lower MutationalProcess enum (Aging) sorts first.");
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Aging),
                "Tie is broken deterministically by process enum: Aging precedes APOBEC.");
        });
    }

    [Test]
    public void ClassifyMutationalProcess_CutoffOutOfRange_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ClassifyMutationalProcess(CanonicalDataset(), contributionCutoff: 1.0),
                "Cutoff must be < 1.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ClassifyMutationalProcess(CanonicalDataset(), contributionCutoff: -0.1),
                "Cutoff must be >= 0.");
        });
    }

    #endregion

    #region GetMutationalProcess — COSMIC SBS aetiology lookup

    // M9 — each COSMIC SBS label maps to its proposed-aetiology process.
    [TestCase("SBS1", MutationalProcess.Aging)]
    [TestCase("SBS5", MutationalProcess.Aging)]
    [TestCase("SBS2", MutationalProcess.Apobec)]
    [TestCase("SBS13", MutationalProcess.Apobec)]
    [TestCase("SBS4", MutationalProcess.TobaccoSmoking)]
    [TestCase("SBS7a", MutationalProcess.UltravioletLight)]
    [TestCase("SBS6", MutationalProcess.MismatchRepairDeficiency)]
    [TestCase("SBS15", MutationalProcess.MismatchRepairDeficiency)]
    [TestCase("SBS20", MutationalProcess.MismatchRepairDeficiency)]
    [TestCase("SBS26", MutationalProcess.MismatchRepairDeficiency)]
    public void GetMutationalProcess_MapsLabelToCosmicAetiology(string label, MutationalProcess expected)
    {
        Assert.That(GetMutationalProcess(label), Is.EqualTo(expected),
            $"{label} must map to {expected} per COSMIC proposed aetiology.");
    }

    [Test]
    public void GetMutationalProcess_IsCaseInsensitive()
    {
        Assert.That(GetMutationalProcess("sbs2"), Is.EqualTo(MutationalProcess.Apobec),
            "Label matching is case-insensitive.");
    }

    [Test]
    public void GetMutationalProcess_UnmappedLabel_ReturnsUnknown()
    {
        Assert.Multiple(() =>
        {
            Assert.That(GetMutationalProcess("SBS8"), Is.EqualTo(MutationalProcess.Unknown),
                "SBS8 has COSMIC proposed aetiology Unknown.");
            Assert.That(GetMutationalProcess("SBS999"), Is.EqualTo(MutationalProcess.Unknown),
                "A label outside the COSMIC catalogue resolves to Unknown.");
        });
    }

    [Test]
    public void GetMutationalProcess_NullLabel_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => GetMutationalProcess(null!),
            "Null label is invalid.");
    }

    // F13 (ONCO-SIG-004 review): the map covers EVERY COSMIC v3.6 SBS signature with a non-Unknown proposed
    // aetiology. Aetiology strings are copied verbatim from https://cancer.sanger.ac.uk/signatures/sbs/
    // (opened 2026-12-23); the aetiology -> process table below is the test's own independent reading.
    private static readonly (string Label, string Aetiology)[] CosmicV36Aetiologies =
    {
        ("SBS1", "Spontaneous deamination of 5-methylcytosine (clock-like signature)"),
        ("SBS2", "Activity of APOBEC family of cytidine deaminases"),
        ("SBS3", "Defective homologous recombination DNA damage repair"),
        ("SBS4", "Tobacco smoking"),
        ("SBS5", "Unknown (clock-like signature)"),
        ("SBS6", "Defective DNA mismatch repair"),
        ("SBS7a", "Ultraviolet light exposure"),
        ("SBS7b", "Ultraviolet light exposure"),
        ("SBS7c", "Ultraviolet light exposure"),
        ("SBS7d", "Ultraviolet light exposure"),
        ("SBS8", "Unknown"),
        ("SBS9", "Polimerase eta somatic hypermutation activity"),
        ("SBS10a", "Polymerase epsilon exonuclease domain mutations"),
        ("SBS10b", "Polymerase epsilon exonuclease domain mutations"),
        ("SBS10c", "Defective POLD1 proofreading"),
        ("SBS10d", "Defective POLD1 proofreading"),
        ("SBS11", "Temozolomide treatment"),
        ("SBS12", "Unknown"),
        ("SBS13", "Activity of APOBEC family of cytidine deaminases"),
        ("SBS14", "Concurrent polymerase epsilon mutation and defective DNA mismatch repair"),
        ("SBS15", "Defective DNA mismatch repair"),
        ("SBS16", "Unknown"),
        ("SBS17a", "Unknown"),
        ("SBS17b", "Unknown"),
        ("SBS18", "Damage by reactive oxygen species"),
        ("SBS19", "Unknown"),
        ("SBS20", "Concurrent POLD1 mutations and defective DNA mismatch repair"),
        ("SBS21", "Defective DNA mismatch repair"),
        ("SBS22a", "Aristolochic acid exposure"),
        ("SBS22b", "Aristolochic acid exposure"),
        ("SBS22c", "Aristolochic acid exposure"),
        ("SBS23", "Unknown"),
        ("SBS24", "Aflatoxin exposure"),
        ("SBS25", "Chemotherapy treatment"),
        ("SBS26", "Defective DNA mismatch repair"),
        ("SBS28", "Unknown"),
        ("SBS29", "Tobacco chewing"),
        ("SBS30", "Defective DNA base excision repair due to NTHL1 mutations"),
        ("SBS31", "Platinum chemotherapy treatment"),
        ("SBS32", "Azathioprine treatment"),
        ("SBS33", "Unknown"),
        ("SBS34", "Unknown"),
        ("SBS35", "Platinum chemotherapy treatment"),
        ("SBS36", "Defective DNA base excision repair due to MUTYH mutations"),
        ("SBS37", "Unknown"),
        ("SBS38", "Indirect effect of ultraviolet light"),
        ("SBS39", "Unknown"),
        ("SBS40a", "Unknown"),
        ("SBS40b", "Unknown"),
        ("SBS40c", "Unknown"),
        ("SBS41", "Unknown"),
        ("SBS42", "Haloalkane exposure"),
        ("SBS44", "Defective DNA mismatch repair"),
        ("SBS84", "Activity of activation-induced cytidine deaminase (AID)"),
        ("SBS85", "Indirect effects of activation-induced cytidine deaminase (AID)"),
        ("SBS86", "Unknown chemotherapy treatment"),
        ("SBS87", "Thiopurine chemotherapy treatment"),
        ("SBS88", "Colibactin exposure (E.coli bacteria carrying pks pathogenicity island)"),
        ("SBS89", "Unknown"),
        ("SBS90", "Duocarmycin exposure"),
        ("SBS91", "Unknown"),
        ("SBS92", "Tobacco smoking"),
        ("SBS93", "Unknown"),
        ("SBS94", "Unknown"),
        ("SBS96", "Unknown"),
        ("SBS97", "Unknown"),
        ("SBS98", "Unknown"),
        ("SBS99", "Melphalan exposure"),
        ("SBS100", "Tobacco smoking"),
        ("SBS101", "Unknown"),
        ("SBS102", "Unknown"),
        ("SBS103", "Unknown"),
        ("SBS104", "Unknown"),
        ("SBS105", "Unknown"),
        ("SBS106", "Unknown"),
        ("SBS107", "Unknown"),
        ("SBS108", "Unknown"),
        ("SBS109", "Tobacco smoking"),
        ("SBS110", "Unknown"),
        ("SBS111", "Unknown"),
        ("SBS112", "Unknown"),
        ("SBS113", "Ganciclovir exposure"),
        ("SBS27", "Artefact"),
        ("SBS43", "Artefact"),
        ("SBS45", "Artefact"),
        ("SBS46", "Artefact"),
        ("SBS47", "Artefact"),
        ("SBS48", "Artefact"),
        ("SBS49", "Artefact"),
        ("SBS50", "Artefact"),
        ("SBS51", "Artefact"),
        ("SBS52", "Artefact"),
        ("SBS53", "Artefact"),
        ("SBS54", "Artefact"),
        ("SBS55", "Artefact"),
        ("SBS56", "Artefact"),
        ("SBS57", "Artefact"),
        ("SBS58", "Artefact"),
        ("SBS59", "Artefact"),
        ("SBS60", "Artefact"),
        ("SBS95", "Artefact"),
    };

    private static readonly Dictionary<string, MutationalProcess> ProcessByAetiology = new()
    {
        ["Spontaneous deamination of 5-methylcytosine (clock-like signature)"] = MutationalProcess.Aging,
        ["Unknown (clock-like signature)"] = MutationalProcess.Aging,
        ["Activity of APOBEC family of cytidine deaminases"] = MutationalProcess.Apobec,
        ["Tobacco smoking"] = MutationalProcess.TobaccoSmoking,
        ["Ultraviolet light exposure"] = MutationalProcess.UltravioletLight,
        ["Indirect effect of ultraviolet light"] = MutationalProcess.UltravioletLight,
        ["Defective DNA mismatch repair"] = MutationalProcess.MismatchRepairDeficiency,
        ["Concurrent polymerase epsilon mutation and defective DNA mismatch repair"] = MutationalProcess.MismatchRepairDeficiency,
        ["Concurrent POLD1 mutations and defective DNA mismatch repair"] = MutationalProcess.MismatchRepairDeficiency,
        ["Defective homologous recombination DNA damage repair"] = MutationalProcess.HomologousRecombinationDeficiency,
        ["Polymerase epsilon exonuclease domain mutations"] = MutationalProcess.PolymeraseProofreadingDeficiency,
        ["Defective POLD1 proofreading"] = MutationalProcess.PolymeraseProofreadingDeficiency,
        ["Polimerase eta somatic hypermutation activity"] = MutationalProcess.PolymeraseEtaHypermutation,
        ["Damage by reactive oxygen species"] = MutationalProcess.ReactiveOxygenSpecies,
        ["Activity of activation-induced cytidine deaminase (AID)"] = MutationalProcess.ActivationInducedDeaminase,
        ["Indirect effects of activation-induced cytidine deaminase (AID)"] = MutationalProcess.ActivationInducedDeaminase,
        ["Defective DNA base excision repair due to NTHL1 mutations"] = MutationalProcess.BaseExcisionRepairDeficiency,
        ["Defective DNA base excision repair due to MUTYH mutations"] = MutationalProcess.BaseExcisionRepairDeficiency,
        ["Temozolomide treatment"] = MutationalProcess.TemozolomideTreatment,
        ["Platinum chemotherapy treatment"] = MutationalProcess.PlatinumChemotherapy,
        ["Azathioprine treatment"] = MutationalProcess.ThiopurineTreatment,
        ["Thiopurine chemotherapy treatment"] = MutationalProcess.ThiopurineTreatment,
        ["Chemotherapy treatment"] = MutationalProcess.OtherChemotherapyOrDrugExposure,
        ["Unknown chemotherapy treatment"] = MutationalProcess.OtherChemotherapyOrDrugExposure,
        ["Duocarmycin exposure"] = MutationalProcess.OtherChemotherapyOrDrugExposure,
        ["Melphalan exposure"] = MutationalProcess.OtherChemotherapyOrDrugExposure,
        ["Ganciclovir exposure"] = MutationalProcess.OtherChemotherapyOrDrugExposure,
        ["Aristolochic acid exposure"] = MutationalProcess.AristolochicAcid,
        ["Aflatoxin exposure"] = MutationalProcess.Aflatoxin,
        ["Tobacco chewing"] = MutationalProcess.TobaccoChewing,
        ["Haloalkane exposure"] = MutationalProcess.Haloalkane,
        ["Colibactin exposure (E.coli bacteria carrying pks pathogenicity island)"] = MutationalProcess.Colibactin,
        ["Artefact"] = MutationalProcess.SequencingArtefact,
        // "Unknown" aetiology is deliberately absent => MutationalProcess.Unknown.
    };

    [Test]
    public void GetMutationalProcess_EveryCosmicV36Signature_MatchesProposedAetiology()
    {
        Assert.That(CosmicV36Aetiologies, Has.Length.EqualTo(101), "COSMIC v3.6 lists 101 SBS signatures.");
        Assert.Multiple(() =>
        {
            foreach ((string label, string aetiology) in CosmicV36Aetiologies)
            {
                MutationalProcess expected = ProcessByAetiology.GetValueOrDefault(aetiology, MutationalProcess.Unknown);
                Assert.That(GetMutationalProcess(label), Is.EqualTo(expected), $"{label}: \"{aetiology}\"");
            }
        });
    }

    // Named labels from the review brief: SBS10a/b POLE, SBS44 dMMR, SBS21 dMMR, SBS38 UV-indirect, SBS18 ROS.
    [TestCase("SBS10a", MutationalProcess.PolymeraseProofreadingDeficiency)]
    [TestCase("SBS10b", MutationalProcess.PolymeraseProofreadingDeficiency)]
    [TestCase("SBS44", MutationalProcess.MismatchRepairDeficiency)]
    [TestCase("SBS21", MutationalProcess.MismatchRepairDeficiency)]
    [TestCase("SBS38", MutationalProcess.UltravioletLight)]
    [TestCase("SBS18", MutationalProcess.ReactiveOxygenSpecies)]
    [TestCase("SBS3", MutationalProcess.HomologousRecombinationDeficiency)]
    [TestCase("SBS84", MutationalProcess.ActivationInducedDeaminase)]
    public void GetMutationalProcess_AdditionalCosmicAetiologies(string label, MutationalProcess expected)
    {
        Assert.That(GetMutationalProcess(label), Is.EqualTo(expected));
    }

    // F13: deconstructSigs sets weights < cutoff to 0 and a 0 weight is an absent signature. With cutoff = 0 a
    // zero-exposure signature must therefore not activate its process (R: weights[weights < 0] never fires, but
    // a weight of exactly 0 stays 0 = not present).
    [Test]
    public void ClassifyMutationalProcess_ZeroExposureSignature_WithZeroCutoff_IsNotActive()
    {
        var exposures = new (string, double)[] { ("SBS2", 0), ("SBS1", 10) };

        var result = ClassifyMutationalProcess(exposures, 0.0);

        Assert.Multiple(() =>
        {
            Assert.That(result.ActiveProcesses.Select(a => a.Process), Is.EqualTo(new[] { MutationalProcess.Aging }));
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.Aging));
        });
    }

    [Test]
    public void ClassifyMutationalProcess_NewProcesses_AggregateAndRank()
    {
        // SBS10a+SBS10c (POLE+POLD1 proofreading) 30+20 = 0.50; SBS18 (ROS) 0.30; SBS38 (UV indirect) 0.20.
        var exposures = new (string, double)[] { ("SBS10a", 30), ("SBS10c", 20), ("SBS18", 30), ("SBS38", 20) };

        var result = ClassifyMutationalProcess(exposures);

        Assert.Multiple(() =>
        {
            Assert.That(result.DominantProcess, Is.EqualTo(MutationalProcess.PolymeraseProofreadingDeficiency));
            Assert.That(result.ActiveProcesses.Select(a => a.Process), Is.EqualTo(new[]
            {
                MutationalProcess.PolymeraseProofreadingDeficiency,
                MutationalProcess.ReactiveOxygenSpecies,
                MutationalProcess.UltravioletLight,
            }));
            Assert.That(result.ActiveProcesses[0].Contribution, Is.EqualTo(0.50).Within(1e-12));
        });
    }

    #endregion
}
