using static Seqeron.Genomics.Annotation.VariantAnnotator;
using VariantType = Seqeron.Genomics.Annotation.VariantAnnotator.VariantType;
using Variant = Seqeron.Genomics.Annotation.VariantAnnotator.Variant;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// VARIANT-ANNOT-001 mutation killers (batch 6): the closed-form numeric helpers the canonical
/// fixture only smoke-tested — variant-type classification / left-normalization boundaries, the
/// ACMG-style evidence-point accumulation, classification thresholds and confidence formula
/// (Richards et al. 2015, ACMG/AMP), conserved-element segmentation (PhastCons), regulatory
/// overlap, and PWM/IUPAC transcription-factor motif scoring.
/// </summary>
[TestFixture]
public class VariantAnnotator_MutationKillers6_Tests
{
    private const double Tol = 1e-9;

    #region ClassifyVariant / NormalizeVariant boundaries

    [Test]
    public void ClassifyVariant_RefLongerButNotPureDeletion_IsIndel()
        // ref longer, alt length 1 but alt is NOT a prefix of ref ⇒ Indel, not Deletion.
        => Assert.That(ClassifyVariant("ATG", "C"), Is.EqualTo(VariantType.Indel));

    [Test]
    public void ClassifyVariant_AltLongerButNotPureInsertion_IsIndel()
        // alt longer, ref length 1 but ref is NOT a prefix of alt ⇒ Indel, not Insertion.
        => Assert.That(ClassifyVariant("C", "ATG"), Is.EqualTo(VariantType.Indel));

    [Test]
    public void NormalizeVariant_SuffixTrimStopsWhenAlternateReachesLengthOne()
    {
        // AAG/AG: trim suffix G ⇒ AA/A; trimming must STOP (alt now length 1) ⇒ deletion AA→A at 100.
        var v = NormalizeVariant("chr1", 100, "AAG", "AG");
        Assert.That(v.Position, Is.EqualTo(100));
        Assert.That(v.Reference, Is.EqualTo("AA"));
        Assert.That(v.Alternate, Is.EqualTo("A"));
        Assert.That(v.Type, Is.EqualTo(VariantType.Deletion));
    }

    [Test]
    public void NormalizeVariant_SuffixTrimStopsWhenReferenceReachesLengthOne()
    {
        // GCC/TGCC: trim suffix C,C ⇒ G/TG; ref now length 1 ⇒ STOP ⇒ G→TG (not a clean insertion prefix) = Indel.
        var v = NormalizeVariant("chr1", 100, "GCC", "TGCC");
        Assert.That(v.Position, Is.EqualTo(100));
        Assert.That(v.Reference, Is.EqualTo("G"));
        Assert.That(v.Alternate, Is.EqualTo("TG"));
        Assert.That(v.Type, Is.EqualTo(VariantType.Indel));
    }

    [Test]
    public void NormalizeVariant_PrefixTrimStopsWhenReferenceReachesLengthOne()
    {
        // AC/ACG: trim prefix A (pos→101) ⇒ C/CG; ref now length 1 ⇒ STOP ⇒ insertion at 101.
        var v = NormalizeVariant("chr1", 100, "AC", "ACG");
        Assert.That(v.Position, Is.EqualTo(101));
        Assert.That(v.Reference, Is.EqualTo("C"));
        Assert.That(v.Alternate, Is.EqualTo("CG"));
        Assert.That(v.Type, Is.EqualTo(VariantType.Insertion));
    }

    [Test]
    public void NormalizeVariant_PrefixTrimStopsWhenAlternateReachesLengthOne()
    {
        // CGA/CG: trim prefix C (pos→101) ⇒ GA/G; alt now length 1 ⇒ STOP ⇒ deletion at 101.
        var v = NormalizeVariant("chr1", 100, "CGA", "CG");
        Assert.That(v.Position, Is.EqualTo(101));
        Assert.That(v.Reference, Is.EqualTo("GA"));
        Assert.That(v.Alternate, Is.EqualTo("G"));
        Assert.That(v.Type, Is.EqualTo(VariantType.Deletion));
    }

    #endregion

    #region PredictPathogenicity — evidence points

    private static readonly Pvs1Assessment VeryStrongPvs1 = new(EvidenceStrength.VeryStrong, "predicted to undergo NMD");

    private static VariantAnnotation Ann(ConsequenceType c, ImpactLevel imp, double? sift = null, double? poly = null) =>
        new(new Variant("chr1", 100, "A", "G", VariantType.SNV),
            "ENST", "ENSG", "GENE", c, imp, null, null, null, null, sift, poly, null, null, null);

    // Net evidence points (Tavtigian et al. 2020: supporting 1, moderate 2, strong 4, very strong 8),
    // surfaced as ClinicalSignificance. Rarity alone is evidence only when the allele is absent from
    // controls (ClinGen SVI PM2_Supporting); BA1 (> 5%) is stand-alone; BS1 needs a disorder-specific maximum.
    [TestCase(0.0, 1)]
    [TestCase(0.00005, 0)]
    [TestCase(0.02, 0)]
    [TestCase(0.05, 0)]
    [TestCase(0.1, -8)]
    public void PredictPathogenicity_PopulationFrequencyPoints(double freq, int expectedNet)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate), populationFrequency: freq);
        Assert.That(p.ClinicalSignificance!.Value, Is.EqualTo(expectedNet).Within(Tol));
    }

    [TestCase(0.02, -4)]
    [TestCase(0.01, 0)]
    public void PredictPathogenicity_Bs1AboveMaximumCredibleFrequency(double freq, int expectedNet)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate),
            populationFrequency: freq, maxCredibleAlleleFrequency: 0.01);
        Assert.That(p.ClinicalSignificance!.Value, Is.EqualTo(expectedNet).Within(Tol));
    }

    // PP3 / BP4 need at least two computational lines, all agreeing (Richards 2015).
    [TestCase(0.01, null, null, 0)]     // one line only
    [TestCase(0.04, 0.447, null, 1)]    // both deleterious ⇒ PP3
    [TestCase(0.05, 0.446, null, -1)]   // boundaries: both benign ⇒ BP4
    [TestCase(0.01, 0.1, null, 0)]      // discordant
    [TestCase(0.01, null, 5.0, 1)]      // SIFT + conserved (GERP++ > 2)
    [TestCase(0.9, null, 2.0, -1)]      // tolerated + not conserved
    public void PredictPathogenicity_ComputationalEvidence(double sift, double? polyphen, double? gerp, int expectedNet)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate, sift: sift, poly: polyphen),
            conservationScore: gerp);
        Assert.That(p.ClinicalSignificance!.Value, Is.EqualTo(expectedNet).Within(Tol));
    }

    [TestCase(null, -1)]
    [TestCase(2.0, -1)]
    [TestCase(2.1, 0)]   // conserved nucleotide ⇒ no BP7
    public void PredictPathogenicity_Bp7SynonymousBenignPoint(double? gerp, int expectedNet)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.SynonymousVariant, ImpactLevel.Low), conservationScore: gerp);
        Assert.That(p.ClinicalSignificance!.Value, Is.EqualTo(expectedNet).Within(Tol));
    }

    [TestCase(true, "Pathogenic", 1)]
    [TestCase(true, "Benign", -1)]
    [TestCase(false, "Pathogenic", 0)]
    [TestCase(true, "Conflicting interpretations of pathogenicity", 0)]
    [TestCase(true, "Conflicting classifications of pathogenicity", 0)]
    // Exact ClinVar terms only (audit R1-4): substrings of other phrases are not assertions.
    [TestCase(true, "no known pathogenicity", 0)]
    [TestCase(true, "non-pathogenic", 0)]
    [TestCase(true, "Uncertain significance", 0)]
    [TestCase(true, "Likely risk allele", 0)]
    [TestCase(true, "Likely pathogenic", 1)]
    [TestCase(true, "Pathogenic/Likely pathogenic", 1)]
    [TestCase(true, "Pathogenic, low penetrance", 1)]
    [TestCase(true, "Pathogenic/Likely_pathogenic|drug_response", 1)] // VCF CLNSIG spelling
    [TestCase(true, "Pathogenic; risk factor", 1)]
    [TestCase(true, "Benign/Likely_benign", -1)]
    [TestCase(true, "Pathogenic/Benign", 0)]
    [TestCase(true, "drug_response|Pathogenic", 0)] // germline classification comes first
    public void PredictPathogenicity_ClinVarIsSupportingEvidence(bool inClinvar, string significance, int expectedNet)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate),
            inClinvar: inClinvar, clinvarSignificance: significance, useReputableSourceCriteria: true);
        Assert.That(p.ClinicalSignificance!.Value, Is.EqualTo(expectedNet).Within(Tol));
    }

    // Biesecker & Harrison 2018 (ClinGen SVI): PP5 / BP6 are not applied unless asked for.
    [TestCase("Pathogenic")]
    [TestCase("Benign")]
    public void PredictPathogenicity_ReputableSourceCriteria_OffByDefault(string significance)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate),
            inClinvar: true, clinvarSignificance: significance);
        Assert.That(p.ClinicalSignificance, Is.EqualTo(0));
        Assert.That(p.EvidenceCriteria, Is.Empty);
    }

    // PS3 / BS3 (Richards 2015) at the Brnich 2019 strength, Tavtigian 2020 points (1/2/4/8).
    [TestCase(FunctionalStudyOutcome.Damaging, EvidenceStrength.Strong, 4, "PS3: ")]
    [TestCase(FunctionalStudyOutcome.Damaging, EvidenceStrength.Supporting, 1, "PS3_Supporting: ")]
    [TestCase(FunctionalStudyOutcome.Damaging, EvidenceStrength.VeryStrong, 8, "PS3_VeryStrong: ")]
    [TestCase(FunctionalStudyOutcome.NoDamagingEffect, EvidenceStrength.Strong, -4, "BS3: ")]
    [TestCase(FunctionalStudyOutcome.NoDamagingEffect, EvidenceStrength.Moderate, -2, "BS3_Moderate: ")]
    public void PredictPathogenicity_FunctionalEvidence(
        FunctionalStudyOutcome outcome, EvidenceStrength strength, int expectedNet, string prefix)
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate),
            functionalEvidence: new FunctionalEvidence(outcome, strength, "assay X"));
        Assert.That(p.ClinicalSignificance, Is.EqualTo(expectedNet));
        Assert.That(p.EvidenceCriteria, Is.EqualTo(new[] { prefix + "assay X" }));
    }

    [Test]
    public void PredictPathogenicity_InconclusiveFunctionalStudy_AddsNothing()
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate),
            functionalEvidence: new FunctionalEvidence(FunctionalStudyOutcome.Inconclusive));
        Assert.That(p.ClinicalSignificance, Is.EqualTo(0));
        Assert.That(p.EvidenceCriteria, Is.Empty);
    }

    [TestCase((FunctionalStudyOutcome)99, EvidenceStrength.Strong)]
    [TestCase(FunctionalStudyOutcome.Damaging, (EvidenceStrength)99)]
    public void PredictPathogenicity_UndefinedFunctionalValue_Throws(
        FunctionalStudyOutcome outcome, EvidenceStrength strength)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => PredictPathogenicity(
            Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate),
            functionalEvidence: new FunctionalEvidence(outcome, strength)));
    }

    [Test]
    public void PredictPathogenicity_Pvs1RequiresLossOfFunctionMechanism()
    {
        var annotation = Ann(ConsequenceType.StopGained, ImpactLevel.High);

        Assert.That(PredictPathogenicity(annotation).ClinicalSignificance, Is.EqualTo(0));
        Assert.That(PredictPathogenicity(annotation, lossOfFunctionIsKnownMechanism: true, pvs1: VeryStrongPvs1).ClinicalSignificance, Is.EqualTo(8));
    }

    [Test]
    public void PredictPathogenicity_FrequencyOutsideUnitInterval_Throws()
    {
        var annotation = Ann(ConsequenceType.MissenseVariant, ImpactLevel.Moderate);

        Assert.Throws<ArgumentOutOfRangeException>(() => PredictPathogenicity(annotation, populationFrequency: 1.5));
    }

    #endregion

    #region Point thresholds and posterior probability

    // Posterior = O·0.1 / ((O−1)·0.1 + 1) with O = 350^(points/8) (Tavtigian et al. 2018, 2020).
    private static double Posterior(int points)
    {
        double odds = Math.Pow(350, points / 8.0);
        return odds * 0.1 / ((odds - 1) * 0.1 + 1);
    }

    [Test]
    public void Classify_NetExactly10_IsPathogenic()
    {
        // PVS1(8) + PM2_Supporting(1) + PP5(1).
        var p = PredictPathogenicity(Ann(ConsequenceType.StopGained, ImpactLevel.High), populationFrequency: 0,
            inClinvar: true, clinvarSignificance: "Pathogenic", lossOfFunctionIsKnownMechanism: true, pvs1: VeryStrongPvs1,
            useReputableSourceCriteria: true);
        Assert.That(p.ClinicalSignificance, Is.EqualTo(10));
        Assert.That(p.Classification, Is.EqualTo(PathogenicityClass.Pathogenic));
        Assert.That(p.ConfidenceScore, Is.EqualTo(Posterior(10)).Within(Tol));
    }

    [Test]
    public void Classify_Net9_IsLikelyPathogenic()
    {
        var p = PredictPathogenicity(Ann(ConsequenceType.StopGained, ImpactLevel.High), populationFrequency: 0,
            lossOfFunctionIsKnownMechanism: true, pvs1: VeryStrongPvs1);
        Assert.That(p.ClinicalSignificance, Is.EqualTo(9));
        Assert.That(p.Classification, Is.EqualTo(PathogenicityClass.LikelyPathogenic));
    }

    [Test]
    public void Classify_NetExactly6_IsLikelyPathogenic()
    {
        // PM4 stop loss(2) + PS3(4).
        var p = PredictPathogenicity(Ann(ConsequenceType.StopLost, ImpactLevel.High),
            functionalEvidence: new FunctionalEvidence(FunctionalStudyOutcome.Damaging));
        Assert.That(p.ClinicalSignificance, Is.EqualTo(6));
        Assert.That(p.Classification, Is.EqualTo(PathogenicityClass.LikelyPathogenic));
        Assert.That(p.ConfidenceScore, Is.EqualTo(Posterior(6)).Within(Tol));
        Assert.That(p.IsActionable, Is.True);
    }

    [TestCase(false, -6, PathogenicityClass.LikelyBenign)]
    [TestCase(true, -7, PathogenicityClass.Benign)]
    public void Classify_BenignThresholds(bool synonymous, int expectedNet, PathogenicityClass expected)
    {
        // BS1(4) + BP4(1) + BP6(1), plus BP7(1) for the synonymous variant.
        var consequence = synonymous ? ConsequenceType.SynonymousVariant : ConsequenceType.MissenseVariant;
        var p = PredictPathogenicity(Ann(consequence, ImpactLevel.Low, sift: 0.9, poly: 0.1), populationFrequency: 0.02,
            inClinvar: true, clinvarSignificance: "Likely benign", maxCredibleAlleleFrequency: 0.001,
            useReputableSourceCriteria: true);
        Assert.That(p.ClinicalSignificance, Is.EqualTo(expectedNet));
        Assert.That(p.Classification, Is.EqualTo(expected));
        Assert.That(p.IsActionable, Is.False);
    }

    #endregion

    #region FindConservedElements (PhastCons segmentation)

    private static IEnumerable<ConservationScore> Run(string chrom, int start, int end, double phastCons)
    {
        for (int p = start; p <= end; p++)
            yield return new ConservationScore(chrom, p, 0, phastCons, 0, 0);
    }

    [Test]
    public void FindConservedElements_TwoBlocksSplitByGapOver10bp()
    {
        // Two ≥20-bp conserved runs separated by a 20-bp gap (> 10) ⇒ two distinct elements.
        var scores = Run("chr1", 1, 20, 0.9).Concat(Run("chr1", 40, 59, 0.9)).ToList();
        var elems = FindConservedElements(scores, threshold: 0.8, minLength: 20).ToList();

        Assert.That(elems, Has.Count.EqualTo(2));
        Assert.That(elems[0].Start, Is.EqualTo(1));
        Assert.That(elems[0].End, Is.EqualTo(20));
        Assert.That(elems[0].Score, Is.EqualTo(0.9).Within(Tol));
        Assert.That(elems[1].Start, Is.EqualTo(40));
        Assert.That(elems[1].End, Is.EqualTo(59));
    }

    [Test]
    public void FindConservedElements_Defaults_JoinAdjacentPositionsOnlyAndKeepEveryRun()
    {
        // bedtools 2.31.1 merge -d 0 of chr1 positions 1, 2, 4 (0-based half-open) gives 1-2 and 4-4.
        var scores = Run("chr1", 1, 2, 0.9).Concat(Run("chr1", 4, 4, 0.9)).ToList();

        var elems = FindConservedElements(scores, threshold: 0.8).Select(e => (e.Start, e.End)).ToList();

        Assert.That(elems, Is.EqualTo(new[] { (1, 2), (4, 4) }));
        Assert.That(FindConservedElements(scores, 0.8, maxGap: 2).Single().End, Is.EqualTo(4));
    }

    [Test]
    public void FindConservedElements_ThresholdIsInclusive()
    {
        // PhastCons exactly == threshold counts as conserved (≥, not >).
        var scores = Run("chr1", 1, 20, 0.9).ToList();
        var elems = FindConservedElements(scores, threshold: 0.9, minLength: 20).ToList();
        Assert.That(elems, Has.Count.EqualTo(1));
        Assert.That(elems[0].Start, Is.EqualTo(1));
        Assert.That(elems[0].End, Is.EqualTo(20));
    }

    [Test]
    public void FindConservedElements_MinLengthIsInclusiveBoundary()
    {
        var twenty = Run("chr1", 1, 20, 0.9).ToList(); // length exactly 20
        Assert.That(FindConservedElements(twenty, threshold: 0.8, minLength: 20).Count(), Is.EqualTo(1)); // 20 ≥ 20 ⇒ kept
        Assert.That(FindConservedElements(twenty, threshold: 0.8, minLength: 21).Count(), Is.EqualTo(0)); // 20 < 21 ⇒ dropped

        var nineteen = Run("chr1", 1, 19, 0.9).ToList(); // length 19
        Assert.That(FindConservedElements(nineteen, threshold: 0.8, minLength: 20).Count(), Is.EqualTo(0));
    }

    #endregion

    #region AnnotateRegulatoryElements (overlap)

    [Test]
    public void AnnotateRegulatoryElements_ReportsOnlyOverlappingRegionsOnTheSameChromosome()
    {
        // 2-bp variant at 100..101 (ref length 2). Overlap iff varEnd(101) ≥ region.Start AND varStart(100) ≤ region.End.
        var v = new Variant("chr1", 100, "AT", "GC", VariantType.MNV);
        var regions = new (string, int, int, string, string?, double?, IReadOnlyList<string>)[]
        {
            ("chr1", 101, 200, "enhancer", null, null, new List<string>()), // touches varEnd ⇒ overlap
            ("chr1", 102, 200, "enhancer", null, null, new List<string>()), // starts past varEnd ⇒ no overlap
            ("chr1",  50, 100, "promoter", null, null, new List<string>()), // ends at varStart ⇒ overlap
            ("chr1",  50,  99, "promoter", null, null, new List<string>()), // ends before varStart ⇒ no overlap
            ("chr2", 100, 200, "silencer", null, null, new List<string>()), // wrong chromosome ⇒ skipped
        };

        var hits = AnnotateRegulatoryElements(v, regions).ToList();
        Assert.That(hits.Select(h => h.Start).OrderBy(s => s), Is.EqualTo(new[] { 50, 101 }));
    }

    #endregion

    #region PredictTfBindingChange / ScoreMotif (PWM + IUPAC)

    // A one-site PWM with no pseudocount mass to speak of: score = matched positions * log2(4) minus mismatches.
    private static PositionWeightMatrix SitePwm(string site) => MotifFinder.CreatePwm([site]);

    [Test]
    public void PredictTfBindingChange_WindowsAreLimitedToThoseCoveringTheVariant()
    {
        // A second, intact ATG far from the variant must not mask the loss of the site at the variant.
        var v = new Variant("chr1", 100, "T", "C", VariantType.SNV);
        var pwm = SitePwm("ATG");

        var result = PredictTfBindingChange(v, [("TF1", pwm, 0.0)], "ATGCCCCATGCCC", contextOffset: 8).Single();

        double match = Math.Log2(1.25 / 2 / 0.25), mismatch = Math.Log2(0.25 / 2 / 0.25); // N = 1, pseudocount 0.25
        Assert.That(result.RefScore, Is.EqualTo(3 * match).Within(Tol));
        Assert.That(result.AltScore, Is.LessThanOrEqualTo(2 * match + mismatch + Tol));
    }

    [Test]
    public void PredictTfBindingChange_EmptyMatrix_Throws()
    {
        var v = new Variant("chr1", 100, "A", "C", VariantType.SNV);
        Assert.Throws<ArgumentException>(() =>
            PredictTfBindingChange(v, [("TF", (PositionWeightMatrix)null!, 0.0)], "AAAAA", contextOffset: 2).ToList());
    }

    [Test]
    public void PredictTfBindingChange_OffsetAtOrPastContextEnd_YieldsNothing()
    {
        var v = new Variant("chr1", 100, "A", "C", VariantType.SNV);
        var motifs = new[] { ("TF3", SitePwm("ATG"), 0.5) };
        Assert.That(PredictTfBindingChange(v, motifs, "AAAAA", contextOffset: 5), Is.Empty);
    }

    [Test]
    public void PredictTfBindingChange_NonSnvYieldsNothing()
    {
        // A non-SNV must short-circuit before any scoring, even when its alternate base would disrupt the motif.
        var v = new Variant("chr1", 100, "AG", "A", VariantType.Deletion);
        var motifs = new[] { ("TF4", SitePwm("ACAGT"), 0.5) };
        Assert.That(PredictTfBindingChange(v, motifs, "TACAGTTTT", contextOffset: 4), Is.Empty);
    }

    #endregion
}
