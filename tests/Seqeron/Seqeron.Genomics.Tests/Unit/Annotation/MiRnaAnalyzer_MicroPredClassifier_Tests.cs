using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;
using static Seqeron.Genomics.Tests.Unit.Annotation.MiRnaMicroPredClassifierReferenceData;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// MIRNA-CLASSIFY-001 (F59): published microPred classifier (Batuwita &amp; Palade 2009, Bioinformatics 25:989) with the
/// authors' libsvm model and range file. Oracles: the package's own example rows (svm-scale), the authors' supplementary
/// training feature table through the model evaluated independently in numpy, the SMIRP/HuntMi per-hairpin tables
/// (structure-only features are exact; energy-based ones differ by Turner 1999 vs 2004, see the unit report), ViennaRNA 2.8
/// for the ensemble definitions and the shuffle z-score. Provenance and authors: docs/THIRD_PARTY_DATA.md.
/// </summary>
[TestFixture]
public class MiRnaAnalyzer_MicroPredClassifier_Tests
{
    private const string Hairpin = "UGGGAUGAGGUAGUAGGUUGUAUAGUUUUAGGGUCACACCCACCACUGGGAGAUAACUAUACAAUCUACUGUCUUUCCUA";

    // MC1 — feature names / count.
    [Test]
    public void MC1_FeatureNames_AreTheTwentyOneSvmFeaturesInPackageOrder()
    {
        Assert.That(MicroPredFeatureCount, Is.EqualTo(21));
        Assert.That(MicroPredFeatureNames, Has.Count.EqualTo(21));
        Assert.That(MicroPredFeatureNames[0], Is.EqualTo("%(C+G)"));
        Assert.That(MicroPredFeatureNames[5], Is.EqualTo("dF"));
        Assert.That(MicroPredFeatureNames[6], Is.EqualTo("zD"));
        Assert.That(MicroPredFeatureNames[20], Is.EqualTo("Diversity"));
    }

    // MC2 — svm-scale -r range on the package's example rows (the shipped file prints %g, six significant digits;
    // the shipped pipeline writes 20 features, feature 21 is absent and not compared).
    [Test]
    public void MC2_Scale_ReproducesShippedSvmScaleRows()
    {
        Assert.That(PackageScaleRows, Has.Length.EqualTo(5));
        foreach (var (raw, expected) in PackageScaleRows)
        {
            var scaled = ScaleMicroPredFeatures(raw.Concat(new[] { 0.16 }).ToArray());
            for (int k = 0; k < 20; k++)
                Assert.That(scaled[k], Is.EqualTo(expected[k]).Within(1e-5 + 2e-6 * Math.Abs(expected[k])), $"feature {k + 1}");
            Assert.That(scaled[20], Is.EqualTo(-1.0), "range minimum maps to -1");
        }
    }

    [Test]
    public void MC2b_Scale_MapsRangeEndsToMinusOneAndOne_AndIsLinear()
    {
        double[] min = { 21.05, -0.021068796, -0.881176471, -0.8812, 0.0051, 0.097887, -2.701, -1.323773585, 0.000769231, -1405.1, -11.48090909, 2.625, 0, 0.028571429, 0, 0, 2.962962963, 0, -0.440588235, -2.061538462, 0.16 };
        double[] max = { 91.67, -0.001475463, -0.018627451, -0.0454, 0.8856000000000001, 2, 2.662, -0.077846154, 0.170307692, -228.9, -3.388, 42, 0.302325581, 0.336363636, 0.149253731, 72.72727273, 86.36363636, 28, -0.015384615, -0.25, 24.9 };
        var lo = ScaleMicroPredFeatures(min);
        var hi = ScaleMicroPredFeatures(max);
        var mid = ScaleMicroPredFeatures(min.Zip(max, (a, b) => (a + b) / 2).ToArray());
        for (int k = 0; k < 21; k++)
        {
            Assert.That(lo[k], Is.EqualTo(-1.0), $"min {k}");
            Assert.That(hi[k], Is.EqualTo(1.0), $"max {k}");
            Assert.That(mid[k], Is.EqualTo(0.0).Within(1e-12), $"mid {k}");
        }
    }

    // MC3 — the bundled model on the authors' own training rows = the model file evaluated independently (numpy, text parse).
    [Test]
    public void MC3_DecisionValue_EqualsIndependentNumpyEvaluation()
    {
        Assert.That(TrainingRows, Has.Length.EqualTo(13));
        int positive = 0;
        foreach (var (row, _, features, expected) in TrainingRows)
        {
            double dv = MicroPredDecisionValue(features);
            Assert.That(dv, Is.EqualTo(expected).Within(1e-2), $"row {row}"); // sum of 908 terms of up to 1e8 that cancel to ~1e3: double rounding
            if (dv > 0) positive++;
        }
        Assert.That(positive, Is.GreaterThanOrEqualTo(11), "the authors' human pre-miRNAs are classified as pre-miRNAs");
    }

    [Test]
    public void MC3b_ZeroDiversityVariant_EqualsScaledFeature21SetToZero()
    {
        double[] f = TrainingRows[0].Features;
        double with21 = MicroPredDecisionValue(f);
        double without = MicroPredDecisionValue(f, zeroDiversityLikePackage: true);
        Assert.That(without, Is.Not.EqualTo(with21));
        // Diversity at the value that scales to 0 is the same as dropping the feature.
        double[] g = (double[])f.Clone();
        g[20] = 0.16 + (24.9 - 0.16) / 2.0;
        Assert.That(MicroPredDecisionValue(g), Is.EqualTo(without).Within(1e-6));
    }

    // MC4 — structure-only features on the package's own RNAfold structures are exactly the package's values.
    [Test]
    public void MC4_StructureOnlyFeatures_EqualPackageValuesOnPackageStructures()
    {
        int[] structureOnly = { 0, 5, 11, 12, 13, 14, 15, 16, 17 }; // %GC, dF, Avg_BP_Stems, (A-U)/L, (G-C)/L, (G-U)/L, %X/stems
        foreach (var (sequence, structure, package) in HuntMiRows)
        {
            var f = ComputeMicroPredFeatures(sequence, structure, package[6])!;
            foreach (int k in structureOnly)
                Assert.That(f[k], Is.EqualTo(package[k]).Within(1e-9), $"{MicroPredFeatureNames[k]} of {sequence[..12]}…");
            Assert.That(f[6], Is.EqualTo(package[6]), "zD is passed through (rounded as printed)");
            // MFEI3 / MFEI2 = loops / stems of the tree graph: independent of the energy.
            Assert.That(f[18] / f[2], Is.EqualTo(package[18] / package[2]).Within(1e-9), "loops/stems");
        }
    }

    // MC5 — ensemble features: NEFE = EFE/L, dQ = Q/L (Q = -sum p log2 p), Diversity = sum p(1-p) = half the mean base-pair distance,
    // Diff = (E - EFE)/L, from the library's own partition function; and, as a sanity check of the model, within ViennaRNA 2.8's
    // (Turner 2004) values (the library uses the NNDB parameters, ViennaRNA its rounded parameter file: MFE differs by up to 0.5 kcal/mol,
    // the same structure can differ by 1.3 kcal/mol, so the ensemble populations and Q, D differ by up to 30 %; the definitions are tested exactly above).
    [Test]
    public void MC5_EnsembleFeatures_FollowTheDefinitions()
    {
        foreach (var (sequence, _, efe, q, d) in ViennaEnsembleRows)
        {
            string structure = RnaSecondaryStructure.CalculateMfeStructure(sequence).DotBracket;
            var f = ComputeMicroPredFeatures(sequence, structure, 0.0)!;
            int len = sequence.Length;
            var pf = RnaSecondaryStructure.CalculatePartitionFunction(sequence);
            double qLib = -pf.BasePairProbabilities.Values.Sum(p => p * Math.Log2(p));
            double dLib = pf.BasePairProbabilities.Values.Sum(p => p * (1 - p));
            double e = RnaSecondaryStructure.CalculateFreeEnergy(sequence, structure);
            Assert.That(f[4], Is.EqualTo(qLib / len).Within(6e-5), "dQ = Q/L (4 decimals)");
            Assert.That(f[20], Is.EqualTo(dLib).Within(0.0051), "Diversity = sum p(1-p) (ensemble diversity printed with 2 decimals, halved)");
            Assert.That(f[20] * 2, Is.EqualTo(pf.EnsembleDiversity).Within(0.0051), "= half of ViennaRNA's mean_bp_distance definition");
            Assert.That(f[7], Is.EqualTo(pf.EnsembleFreeEnergy / len).Within(0.005 / len + 1e-12), "NEFE = EFE/L");
            Assert.That(f[8], Is.EqualTo((Math.Round(e, 2) - Math.Round(pf.EnsembleFreeEnergy, 2)) / len).Within(1e-9), "Diff = (E - EFE)/L");
            Assert.That(f[7] * len, Is.EqualTo(efe).Within(0.03 * Math.Abs(efe) + 0.1), "EFE vs ViennaRNA 2.8 (the library differs by up to 1 kcal/mol at 50 kcal/mol)");
            Assert.That(f[4] * len, Is.EqualTo(q).Within(0.35 * q), "Q vs ViennaRNA 2.8 (populations of near-degenerate structures differ, see the comment)");
            Assert.That(f[20], Is.EqualTo(d).Within(0.30 * d), "D vs ViennaRNA 2.8");
        }
    }

    // MC6 — closed-form hairpin: every definition by hand.
    [Test]
    public void MC6_ClosedFormHairpin_FeaturesFollowTheDefinitions()
    {
        const string seq = "GGGGAAAACCCC";
        const string db = "((((....))))";
        var f = ComputeMicroPredFeatures(seq, db, 0.5)!;
        double e = RnaSecondaryStructure.CalculateFreeEnergy(seq, db);
        double eRounded = Math.Round(e, 2);
        double dG = Math.Round(eRounded / 12, 4);
        Assert.Multiple(() =>
        {
            Assert.That(f[0], Is.EqualTo(66.67), "%(C+G) = 100*8/12 printed with 2 decimals");
            Assert.That(f[1], Is.EqualTo(dG / 66.67).Within(1e-12), "MFEI1");
            Assert.That(f[3], Is.EqualTo(dG).Within(1e-12), "dG");
            Assert.That(f[5], Is.EqualTo(2.0).Within(1e-9), "dF of a single helix");
            Assert.That(f[6], Is.EqualTo(0.5), "zD");
            Assert.That(f[11], Is.EqualTo(4.0), "Avg_BP_Stems = 4 pairs / 1 stem");
            Assert.That(f[12], Is.EqualTo(0.0), "(A-U)/L");
            Assert.That(f[13], Is.EqualTo(4.0 / 12).Within(1e-12), "(G-C)/L");
            Assert.That(f[14], Is.EqualTo(0.0), "(G-U)/L");
            Assert.That(f[15], Is.EqualTo(0.0), "%(A-U)/stems");
            Assert.That(f[16], Is.EqualTo(100.0), "%(G-C)/stems");
            Assert.That(f[17], Is.EqualTo(0.0), "%(G-U)/stems");
            double nmfe = Math.Round((double)Math.Round((decimal)eRounded, 1, MidpointRounding.AwayFromZero) / 12, 12);
            Assert.That(f[2], Is.EqualTo(nmfe / 1).Within(1e-9), "MFEI2 = (E/L)/stems, E read with one decimal by RNAspectral");
            Assert.That(f[18], Is.EqualTo(nmfe / 2).Within(1e-9), "MFEI3 = (E/L)/loops (2 vertices)");
            Assert.That(f[19], Is.EqualTo(eRounded / 4).Within(1e-12), "MFEI4 = E/bp");
        });
    }

    // MC7 — end to end: result fields are consistent and deterministic for a seed.
    [Test]
    public void MC7_Classify_IsConsistentAndDeterministic()
    {
        var a = ClassifyPreMiRnaMicroPred(Hairpin, random: new Random(5), shuffleCount: 40)!.Value;
        var b = ClassifyPreMiRnaMicroPred(Hairpin, random: new Random(5), shuffleCount: 40)!.Value;
        var c = ClassifyPreMiRnaMicroPred(Hairpin, random: new Random(6), shuffleCount: 40)!.Value;
        Assert.Multiple(() =>
        {
            Assert.That(a.Features, Has.Length.EqualTo(21));
            Assert.That(a.ScaledFeatures, Is.EqualTo(ScaleMicroPredFeatures(a.Features)));
            Assert.That(a.DecisionValue, Is.EqualTo(MicroPredDecisionValue(a.Features)).Within(1e-9));
            Assert.That(a.IsPreMiRna, Is.EqualTo(a.DecisionValue > 0));
            Assert.That(a.DotBracket, Is.EqualTo(RnaSecondaryStructure.CalculateMfeStructure(Hairpin).DotBracket));
            Assert.That(a.FreeEnergy, Is.EqualTo(Math.Round(RnaSecondaryStructure.CalculateMfeStructure(Hairpin).FreeEnergy, 2)));
            Assert.That(a.ShuffleCount, Is.EqualTo(40));
            Assert.That(b.Features, Is.EqualTo(a.Features), "same seed → same features");
            Assert.That(b.DecisionValue, Is.EqualTo(a.DecisionValue));
            Assert.That(c.Features[6], Is.Not.EqualTo(a.Features[6]), "zD is statistical: another seed draws other shuffles");
            for (int k = 0; k < 21; k++)
                if (k != 6)
                    Assert.That(c.Features[k], Is.EqualTo(a.Features[k]), $"only zD depends on the RNG ({MicroPredFeatureNames[k]})");
        });
    }

    [Test]
    public void MC7b_Classify_WithGivenStructure_UsesItAndDropsNothing()
    {
        string db = RnaSecondaryStructure.CalculateMfeStructure(Hairpin).DotBracket;
        var viaFold = ClassifyPreMiRnaMicroPred(Hairpin, random: new Random(1), shuffleCount: 10)!.Value;
        var viaGiven = ClassifyPreMiRnaMicroPred(Hairpin.Replace('U', 'T'), db, new Random(1), 10)!.Value;
        Assert.That(viaGiven.Sequence, Is.EqualTo(Hairpin));
        Assert.That(viaGiven.Features, Is.EqualTo(viaFold.Features).Within(1e-9));
    }

    [Test]
    public void MC7c_Classify_ZeroDiversityLikePackage_ChangesOnlyTheDecision()
    {
        var a = ClassifyPreMiRnaMicroPred(Hairpin, random: new Random(2), shuffleCount: 10)!.Value;
        var b = ClassifyPreMiRnaMicroPred(Hairpin, random: new Random(2), shuffleCount: 10, zeroDiversityLikePackage: true)!.Value;
        Assert.That(b.Features, Is.EqualTo(a.Features));
        Assert.That(b.DecisionValue, Is.EqualTo(MicroPredDecisionValue(a.Features, true)).Within(1e-9));
    }

    // MC8 — zD: z-score of D = sum p(1-p) against the shuffles; reference = ViennaRNA 2.8 on the same 24 shuffles.
    [Test]
    public void MC8_ShuffleZScore_EqualsViennaRnaOnTheSameShuffles()
    {
        var rnd = new Random(7);
        foreach (string expected in Shuffles)
            Assert.That(DinucleotideShuffle(ShuffleSequence, rnd), Is.EqualTo(expected), "draw order of the shuffles");
        double z = CalculateMicroPredShuffleZScore(ShuffleSequence, new Random(7), Shuffles.Length);
        Assert.That(z, Is.EqualTo(ShuffleZViennaRNA).Within(0.05)); // Turner 2004 parameter rounding between NNDB and ViennaRNA
        Assert.That(CalculateMicroPredShuffleZScore(ShuffleSequence, new Random(7), Shuffles.Length), Is.EqualTo(z), "parallel folding is order independent");
    }

    [Test]
    public void MC8b_ShuffleZScore_OfAHomopolymer_IsZero()
        => Assert.That(CalculateMicroPredShuffleZScore("AAAAAAAAAAAAAAAAAAAAAAAA", new Random(1), 5), Is.EqualTo(0.0));

    // MC9 — package precision: the features carry the rounding of the package's text files.
    [Test]
    public void MC9_Features_CarryPackagePrinting()
    {
        var f = ComputeMicroPredFeatures(Hairpin, RnaSecondaryStructure.CalculateMfeStructure(Hairpin).DotBracket, 0.123456)!;
        Assert.That(f[0], Is.EqualTo(Math.Round(f[0], 2)), "%GC: 2 decimals");
        Assert.That(f[3], Is.EqualTo(Math.Round(f[3], 4)), "dG: 4 decimals");
        Assert.That(f[4], Is.EqualTo(Math.Round(f[4], 4)), "dQ: 4 decimals");
        Assert.That(f[5], Is.EqualTo(Math.Round(f[5], 6)), "dF: 6 decimals");
        Assert.That(f[6], Is.EqualTo(0.1235), "zD: 4 decimals");
        Assert.That(f[9], Is.EqualTo(Math.Round(f[9], 1)), "dS: 1 decimal");
        Assert.That(f[10] * Hairpin.Length, Is.EqualTo(f[9]).Within(1e-9), "dS/L");
    }

    // MC10 — undefined features give null, not NaN.
    [TestCase("GGGGAAAACCCC", ".............")]
    [TestCase("AAAAUUUUUUUU", "((((....))))")]
    public void MC10_UndefinedFeatures_ReturnNull(string seq, string db)
    {
        db = db.Length == seq.Length ? db : new string('.', seq.Length);
        Assert.That(ComputeMicroPredFeatures(seq, db, 0.0), Is.Null);
    }

    [Test]
    public void MC10b_NoBasePairs_ClassifyReturnsNull()
        => Assert.That(ClassifyPreMiRnaMicroPred("GGGGAAAACCCC", "............", new Random(1), 3), Is.Null);

    [Test]
    public void MC10c_EmptyAfterCleanup_ReturnsNull()
        => Assert.That(ClassifyPreMiRnaMicroPred("NNNN--", null, new Random(1), 3), Is.Null);

    // MC11 — argument contract (like the sibling classifiers).
    [Test]
    public void MC11_Arguments_AreValidated()
    {
        Assert.Throws<ArgumentNullException>(() => ClassifyPreMiRnaMicroPred(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaMicroPred(Hairpin, shuffleCount: 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyPreMiRnaMicroPred(Hairpin, minLoopSize: -1));
        Assert.Throws<ArgumentException>(() => ClassifyPreMiRnaMicroPred(Hairpin, "(((...)))", shuffleCount: 2), "length mismatch");
        Assert.Throws<ArgumentException>(() => ClassifyPreMiRnaMicroPred("GGGGAAAACCNC", "((((....))))", shuffleCount: 2), "non-ACGU with a structure");
        Assert.Throws<ArgumentException>(() => ClassifyPreMiRnaMicroPred("GGGGAAAACCCC", "((((....)))]", shuffleCount: 2), "bracket family");
        Assert.Throws<ArgumentNullException>(() => ComputeMicroPredFeatures(null!, "((..))", 0));
        Assert.Throws<ArgumentNullException>(() => ComputeMicroPredFeatures("GGAACC", null!, 0));
        Assert.Throws<ArgumentException>(() => ComputeMicroPredFeatures("GGGGAAAACCCC", "((((....))", 0));
        Assert.Throws<ArgumentNullException>(() => CalculateMicroPredShuffleZScore(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateMicroPredShuffleZScore(Hairpin, shuffleCount: 1));
        Assert.Throws<ArgumentException>(() => CalculateMicroPredShuffleZScore("GGGNAAAACCCC", shuffleCount: 2));
        Assert.Throws<ArgumentNullException>(() => ScaleMicroPredFeatures(null!));
        Assert.Throws<ArgumentException>(() => ScaleMicroPredFeatures(new double[20]));
        Assert.Throws<ArgumentNullException>(() => MicroPredDecisionValue(null!));
        Assert.Throws<ArgumentException>(() => MicroPredDecisionValue(new double[22]));
    }
}
