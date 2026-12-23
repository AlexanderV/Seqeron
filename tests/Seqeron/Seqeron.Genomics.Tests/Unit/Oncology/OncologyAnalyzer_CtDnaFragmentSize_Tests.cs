// ONCO-CTDNA-001 — ctDNA fragment-size analysis (audit A3)
// Evidence: docs/Evidence/ONCO-CTDNA-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-CTDNA-001.md (M32-M36, S21)
// References: finaletoolkit 1.1.0; Mouliere et al. 2018 (PMC6483061, PMC6284385); INVAR2 sizeCharacterisation.R (6b9ecf36).
//             tools/review/oracles/B25/ctdna_fragment_size_oracle.py, ctdna_invar2_size_oracle.R.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_CtDnaFragmentSize_Tests
{
    private const double Tolerance = 1e-12;

    // The 27 452 fragments of the oracle script: 50 + (7919 L^2 mod 97) fragments of each length L = 60..340.
    private static CtDnaFragmentSizeDistribution OracleSample() => CtDnaFragmentSizeDistribution.FromCounts(
        Enumerable.Range(60, 281).Select(length => KeyValuePair.Create(length, 50L + length * length * 7919 % 97)));

    // M32 — finaletoolkit _frag_length_stats.
    [Test]
    public void Distribution_Statistics_MatchFinaleToolkit()
    {
        CtDnaFragmentSizeDistribution sizes = OracleSample();
        Assert.Multiple(() =>
        {
            Assert.That(sizes.TotalFragments, Is.EqualTo(27452));
            Assert.That(sizes.Mean, Is.EqualTo(200.62618388459856).Within(Tolerance * 200));
            Assert.That(sizes.Median, Is.EqualTo(201.0));
            Assert.That(sizes.StandardDeviation, Is.EqualTo(80.94525115294478).Within(Tolerance * 80));
            Assert.That(sizes.MinimumLength, Is.EqualTo(60));
            Assert.That(sizes.MaximumLength, Is.EqualTo(340));
            Assert.That(sizes.ModalLengths, Is.EqualTo(new[] { 62, 132, 159, 229, 256, 326 }));
            Assert.That(CtDnaFragmentSizeDistribution.FromLengths([160, 100, 160, 100]).Median, Is.EqualTo(130.0));
        });
    }

    // M33 — the nine features of Mouliere et al. 2018 and the DELFI ratio.
    [Test]
    public void Features_MatchIndependentCalculation()
    {
        CtDnaFragmentSizeFeatures features = CalculateCtDnaFragmentSizeFeatures(OracleSample());
        Assert.Multiple(() =>
        {
            Assert.That(features.Proportion20To150, Is.EqualTo(0.32252659186944482).Within(Tolerance));
            Assert.That(features.Proportion100To150, Is.EqualTo(0.18359318082471224).Within(Tolerance));
            Assert.That(features.Proportion160To180, Is.EqualTo(0.072271601340521643).Within(Tolerance));
            Assert.That(features.Proportion180To220, Is.EqualTo(0.14283112341541601).Within(Tolerance));
            Assert.That(features.Proportion250To320, Is.EqualTo(0.24923502841323036).Within(Tolerance));
            Assert.That(features.Ratio20To150Over160To180, Is.EqualTo(4.4627016129032251).Within(Tolerance));
            Assert.That(features.Ratio100To150Over163To169, Is.EqualTo(8.2487725040916526).Within(Tolerance));
            Assert.That(features.Ratio20To150Over180To220, Is.EqualTo(2.2580974241264982).Within(Tolerance));
            Assert.That(features.OscillationAmplitude, Is.EqualTo(0.0033877313128369523).Within(Tolerance));
            Assert.That(features.ShortToLongRatio, Is.EqualTo(0.74501108647450121).Within(Tolerance));
        });
    }

    // M34 — extrema by the +-2 bp rule of PMC6284385.
    [Test]
    public void LocalExtrema_MatchIndependentCalculation()
    {
        CtDnaFragmentSizeDistribution sizes = OracleSample();
        Assert.Multiple(() =>
        {
            Assert.That(sizes.LocalMaxima(), Is.EqualTo(new[] { 76, 82, 87, 92, 102, 107, 112, 118, 124, 132, 135, 140, 144, 147 }));
            Assert.That(sizes.LocalMinima(), Is.EqualTo(new[] { 79, 84, 91, 97, 103, 110, 115, 120, 123, 130, 134, 142, 149 }));
            Assert.That(CtDnaFragmentSizeDistribution.FromLengths([100, 101]).LocalMaxima(), Is.Empty, "tie");
        });
    }

    // M35 — amplitude by hand: 2 of 4 fragments at peak positions 81 and 92, 1 of 4 at the valley 84.
    [Test]
    public void OscillationAmplitude_PublishedOrCustomPositions()
    {
        CtDnaFragmentSizeDistribution sizes = CtDnaFragmentSizeDistribution.FromLengths([81, 92, 84, 167]);
        Assert.Multiple(() =>
        {
            Assert.That(sizes.OscillationAmplitude(), Is.EqualTo(0.25).Within(Tolerance));
            Assert.That(sizes.OscillationAmplitude([167], [81, 92]), Is.EqualTo(-0.25).Within(Tolerance));
        });
    }

    // M36 — INVAR2 calculateSizeCharacteristics and main.
    [Test]
    public void InvarSizeCharacterization_MatchesInvar2()
    {
        InvarSizedRead Read(string sample, string mutationPatient, bool mutant, int size) => new(
            sample, sample == "S1" ? "P1" : "P9", mutationPatient, sample == "S1" ? "case" : "control_negative", mutant, size);

        InvarSizeCharacterization result = CharacterizeInvarFragmentSizes(
        [
            Read("S1", "P1", true, 145), Read("S1", "P1", true, 145), Read("S1", "P1", false, 166),
            Read("S2", "P1", true, 150) with { OutlierPass = false }, Read("S2", "P1", false, 170), Read("S2", "P1", false, 166),
            Read("S1", "P2", false, 166), Read("S1", "P2", false, 170) with { BothStrandsPass = false }, Read("S1", "P2", true, 145),
            Read("S2", "P2", false, 166), Read("S2", "P2", false, 150),
            Read("S2", "P2", false, 150) with { LocusNoisePass = false },
        ]);

        Assert.Multiple(() =>
        {
            Assert.That(result.PerSample, Is.EqualTo(new InvarSampleFragmentSize[]
            {
                new("S1", "P1", "case", true, false, 166, 1), new("S1", "P1", "case", true, true, 145, 2),
                new("S1", "P2", "case", false, false, 166, 1), new("S1", "P2", "case", false, true, 145, 1),
                new("S2", "P1", "control_negative", false, false, 166, 1), new("S2", "P1", "control_negative", false, false, 170, 1),
                new("S2", "P2", "control_negative", false, false, 150, 1), new("S2", "P2", "control_negative", false, false, 166, 1),
            }));
            Assert.That(result.Summary, Is.EqualTo(new InvarFragmentSizeSummary[]
            {
                new(false, "case", false, 166, 1, 1), new(false, "case", true, 145, 1, 1),
                new(false, "control_negative", false, 150, 1, 4), new(false, "control_negative", false, 166, 2, 4),
                new(false, "control_negative", false, 170, 1, 4),
                new(true, "case", false, 166, 1, 1), new(true, "case", true, 145, 2, 2),
            }));
            Assert.That(result.Summary[3].Proportion, Is.EqualTo(0.5));
        });
    }

    // S21 — empty ranges and invalid input.
    [Test]
    public void EmptyRangesAndInvalidInput()
    {
        CtDnaFragmentSizeDistribution sizes = CtDnaFragmentSizeDistribution.FromLengths([120]);
        Assert.Multiple(() =>
        {
            Assert.That(sizes.Ratio(100, 150, 151, 220), Is.EqualTo(double.PositiveInfinity));
            Assert.That(sizes.Ratio(160, 180, 180, 220), Is.NaN);
            Assert.That(CharacterizeInvarFragmentSizes([]).Summary, Is.Empty);
            Assert.Throws<ArgumentNullException>(() => CtDnaFragmentSizeDistribution.FromLengths(null!));
            Assert.Throws<ArgumentNullException>(() => CtDnaFragmentSizeDistribution.FromCounts(null!));
            Assert.Throws<ArgumentException>(() => CtDnaFragmentSizeDistribution.FromLengths([]));
            Assert.Throws<ArgumentOutOfRangeException>(() => CtDnaFragmentSizeDistribution.FromLengths([0]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CtDnaFragmentSizeDistribution.FromCounts([KeyValuePair.Create(100, -1L)]));
            Assert.Throws<ArgumentOutOfRangeException>(() => sizes.Proportion(150, 100));
            Assert.Throws<ArgumentOutOfRangeException>(() => sizes.LocalMaxima(150, 100));
            Assert.Throws<ArgumentNullException>(() => CalculateCtDnaFragmentSizeFeatures(null!));
            Assert.Throws<ArgumentNullException>(() => CharacterizeInvarFragmentSizes(null!));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CharacterizeInvarFragmentSizes([new InvarSizedRead("S", "P", "P", "case", true, 0)]));
        });
    }
}
