using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic tests for the repeat-based analyses of a chromosome sequence.
/// Units: CHROM-ALPHASAT-001, CHROM-HOR-001, CHROM-CENT-001, CHROM-HETERO-001, CHROM-GBAND-001, CHROM-TELO-001.
///
/// Relations, from the definitions:
///   • STRAND: both strands of the DNA are the same molecule, so the reverse complement gives the mirrored result.
///   • SHIFT:  sequence without any signal in front moves the coordinates and changes nothing else.
///   • LOCAL:  parts that are too far apart to interact give the results of the parts.
///   • SCALE:  the staining compares window contents, so repeating every base c times scales all coordinates by c.
///   • COMPLEMENT: exchanging GC and AT exchanges dark and light bands.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class ChromosomeSatelliteMetamorphicTests
{
    // Equally good alignments place borders and single diverged copies differently on the two strands.
    private const int BorderTolerance = 40;

    private static string ReverseComplement(string sequence) => DnaSequence.GetReverseComplementString(sequence);

    private static string Slice(string name) => AlphaSatelliteSlices.Get(name);

    #region Alpha satellite and HOR — STRAND, SHIFT

    [TestCase("D7Z1")]
    [TestCase("DXZ1")]
    [TestCase("D17Z1")]
    [TestCase("mon_5_1")]
    public void AlphaSatellite_ReverseComplement_GivesTheMirroredMonomers(string slice)
    {
        string sequence = Slice(slice);

        var forward = DecomposeAlphaSatellite(sequence);
        var reverse = DecomposeAlphaSatellite(ReverseComplement(sequence)).Reverse().ToList();

        Assert.That(reverse, Has.Count.EqualTo(forward.Count).Within(1), "a copy at the identity limit");
        int same = forward.Count(m => reverse.Any(r => r.IsReverseStrand != m.IsReverseStrand
            && Math.Abs(sequence.Length - r.End - m.Start) <= 5 && Math.Abs(sequence.Length - r.Start - m.End) <= 5));
        Assert.That(same, Is.GreaterThanOrEqualTo(forward.Count - 1));

        var (a, b) = (DetectAlphaSatellite(sequence), DetectAlphaSatellite(ReverseComplement(sequence)));
        Assert.That((b.IsAlphaSatellite, b.CenpBBoxCount, b.BestPeriod), Is.EqualTo((a.IsAlphaSatellite, a.CenpBBoxCount, a.BestPeriod)));
        Assert.That(b.PeriodicityScore, Is.EqualTo(a.PeriodicityScore).Within(1e-12));
        Assert.That(FindReverseCenpBBoxes(ReverseComplement(sequence)),
            Is.EqualTo(FindCenpBBoxes(sequence).Reverse().Select(p => sequence.Length - p - CenpBBoxConsensus.Length)));
    }

    [TestCase("D7Z1")]
    [TestCase("DXZ1")]
    [TestCase("hor_19_13")]
    public void HigherOrderRepeats_ReverseComplement_KeepTheRepeat(string slice)
    {
        string sequence = Slice(slice), reverse = ReverseComplement(sequence);

        Assert.That(DetectHigherOrderRepeat(reverse).MonomersPerUnit, Is.EqualTo(DetectHigherOrderRepeat(sequence).MonomersPerUnit));
        Assert.That(AssignSuprachromosomalFamily(reverse).Family, Is.EqualTo(AssignSuprachromosomalFamily(sequence).Family));
        var (a, b) = (AnnotateHigherOrderRepeats(sequence).Repeats[0], AnnotateHigherOrderRepeats(reverse).Repeats[0]);
        Assert.That((b.Unit.Count, b.RepeatCount), Is.EqualTo((a.Unit.Count, a.RepeatCount)));
    }

    /// <summary>Another start of a tandem array is the same repeat: one full unit moved from the front to the end.</summary>
    [TestCase(1)]
    [TestCase(3)]
    public void HigherOrderRepeats_RotatedArray_HasTheSameUnit(int moved)
    {
        string[] monomers = Enumerable.Range(0, 5).SelectMany(_ => new[] { "W1", "W2", "W3", "W4", "W5" }).Select(AlphaSatelliteSlices.Consensus).ToArray();
        string rotated = string.Concat(monomers.Skip(moved).Concat(monomers.Take(moved)));

        var original = AnnotateHigherOrderRepeats(string.Concat(monomers), reference: LoadSuprachromosomalFamilyReference());
        var result = AnnotateHigherOrderRepeats(rotated, reference: LoadSuprachromosomalFamilyReference());

        Assert.That((result.Repeats[0].Unit.Count, result.Repeats[0].RepeatCount, result.Repeats[0].Score),
            Is.EqualTo((original.Repeats[0].Unit.Count, original.Repeats[0].RepeatCount, original.Repeats[0].Score)));
        Assert.That(DetectHigherOrderRepeat(rotated).MonomersPerUnit, Is.EqualTo(5));
    }

    #endregion

    #region Centromere — STRAND, SHIFT, chromosome order

    [Test]
    public void CentromereCandidates_ReverseComplement_MirrorsTheRegions()
    {
        string sequence = SyntheticSatellite.Random(3000, 1) + SyntheticSatellite.Array(6000, 171, seed: 10)
            + SyntheticSatellite.Random(3000, 2) + SyntheticSatellite.Array(4000, 150, seed: 11) + SyntheticSatellite.Random(3000, 3);
        var parameters = new CentromereSearchParameters { MinRegionLength = 3000, MaxGap = 1000 };

        var forward = FindCentromereCandidates("c", sequence, parameters);
        var reverse = FindCentromereCandidates("c", ReverseComplement(sequence), parameters);

        Assert.That(reverse, Has.Count.EqualTo(forward.Count).And.Count.EqualTo(2));
        foreach (var (a, b) in forward.Zip(reverse))
        {
            Assert.That(sequence.Length - b.End, Is.EqualTo(a.Start).Within(BorderTolerance));
            Assert.That(sequence.Length - b.Start, Is.EqualTo(a.End).Within(BorderTolerance));
            Assert.That(b.Monomer, Has.Length.EqualTo(a.Monomer.Length));
        }
    }

    /// <summary>The abundance is counted over the whole genome, so the order of the chromosomes does not change the result.</summary>
    [Test]
    public void CentromereCandidates_ChromosomeOrder_DoesNotMatter()
    {
        (string, string)[] genome =
        [
            ("a", SyntheticSatellite.Random(2000, 1) + SyntheticSatellite.Array(5000, 171, seed: 10) + SyntheticSatellite.Random(2000, 2)),
            ("b", SyntheticSatellite.Random(2000, 3) + SyntheticSatellite.Array(7000, 150, seed: 11) + SyntheticSatellite.Random(2000, 4)),
            ("c", SyntheticSatellite.Random(2000, 5) + SyntheticSatellite.Array(4000, 171, seed: 10) + SyntheticSatellite.Random(2000, 6))
        ];
        var parameters = new CentromereSearchParameters { MinRegionLength = 3000, MaxGap = 1000 };

        Assert.That(FindCentromereCandidates(genome.Reverse(), parameters), Is.EqualTo(FindCentromereCandidates(genome, parameters)));
    }

    #endregion

    #region Heterochromatin — STRAND, SHIFT, LOCAL

    [TestCase("hsat1A_14_1", "gsat_8_6")]
    [TestCase("bsat_8_1", "hsat3_7_6")]
    public void Heterochromatin_DistantParts_GiveTheRegionsOfTheParts(string left, string right)
    {
        const int CopyLength = 200; // the best division into copies is one of the whole sequence, and the first or last can be at the limit
        const int gap = 6000; // more than the largest distance of joined copies
        string sequence = Slice(left) + new string('N', gap) + Slice(right);
        int offset = Slice(left).Length + gap;

        var expected = FindHeterochromatinRegions(Slice(left))
            .Concat(FindHeterochromatinRegions(Slice(right)).Select(r => r with { Start = r.Start + offset, End = r.End + offset }));

        var actual = FindHeterochromatinRegions(sequence);
        Assert.That(actual.Select(r => r.Type), Is.EqualTo(expected.Select(r => r.Type)));
        Assert.That(actual.Select(r => r.Start), Is.EqualTo(expected.Select(r => r.Start)).Within(CopyLength));
        Assert.That(actual.Select(r => r.End), Is.EqualTo(expected.Select(r => r.End)).Within(CopyLength));
    }

    [TestCase("hsat2_7_6")]
    [TestCase("gsat_8_6")]
    [TestCase("D7Z1")]
    public void Heterochromatin_ReverseComplement_MirrorsTheRegion(string slice)
    {
        string sequence = Slice(slice);

        var forward = FindHeterochromatinRegions(sequence).Single();
        var reverse = FindHeterochromatinRegions(ReverseComplement(sequence)).Single();

        Assert.That(reverse.Type, Is.EqualTo(forward.Type));
        Assert.That(sequence.Length - reverse.End, Is.EqualTo(forward.Start).Within(BorderTolerance));
        Assert.That(sequence.Length - reverse.Start, Is.EqualTo(forward.End).Within(BorderTolerance));
    }

    #endregion

    #region G bands — SCALE, COMPLEMENT, STRAND

    private const int Local = 200, Regional = 900, Step = 20;

    private static string Isochores(int seed)
    {
        var random = new Random(seed);
        return string.Concat(Enumerable.Range(0, 25).Select(_ =>
        {
            double gc = 0.3 + 0.3 * random.NextDouble();
            return string.Concat(Enumerable.Range(0, 20 * random.Next(5, 25)).Select(_ => (random.NextDouble() < gc ? "GC" : "AT")[random.Next(2)]));
        }));
    }

    [Test]
    public void GBands_EveryBaseRepeated_ScalesTheBands([Values(1, 2, 3)] int seed, [Values(2, 3)] int factor)
    {
        string sequence = Isochores(seed);
        string stretched = string.Concat(sequence.Select(c => new string(c, factor)));

        var bands = PredictGBands("1", sequence, localWindow: Local, regionalWindow: Regional, step: Step);
        var scaled = PredictGBands("1", stretched, localWindow: factor * Local, regionalWindow: factor * Regional, step: factor * Step);

        Assert.That(bands, Has.Count.GreaterThan(3));
        Assert.That(scaled, Is.EqualTo(bands.Select(b => b with { Start = factor * b.Start, End = factor * b.End })));
    }

    [Test]
    public void GBands_GcAndAtExchanged_ExchangeDarkAndLight([Values(1, 2, 3)] int seed)
    {
        string sequence = Isochores(seed);
        string exchanged = string.Concat(sequence.Select(c => c switch { 'G' => 'A', 'C' => 'T', 'A' => 'G', _ => 'C' }));

        bool[] dark = DarkBases(sequence), light = DarkBases(exchanged);

        // Equal contents of both windows are light either way.
        Assert.That(dark.Zip(light, (a, b) => a && b), Is.All.False);
        Assert.That(dark.Zip(light).Count(p => !p.First && !p.Second), Is.LessThan(sequence.Length / 20));

        static bool[] DarkBases(string sequence)
        {
            var dark = new bool[sequence.Length];
            foreach (var band in PredictGBands("1", sequence, localWindow: Local, regionalWindow: Regional, step: Step).Where(b => b.Stain != "gneg"))
                Array.Fill(dark, true, band.Start, band.End - band.Start);
            return dark;
        }
    }

    [Test]
    public void GBands_ReverseComplement_ExchangesTheArms([Values(1, 2, 3)] int seed)
    {
        string sequence = Isochores(seed);
        int start = 100 * Step, end = start + 5 * Step; // arms of whole steps, so that the mirrored steps are the same
        sequence = sequence[..(sequence.Length / Step * Step)];

        var forward = PredictGBands("1", sequence, start, end, Local, Regional, Step);
        var reverse = PredictGBands("1", ReverseComplement(sequence), sequence.Length - end, sequence.Length - start, Local, Regional, Step);

        Assert.That(
            reverse.Reverse().Select(b => (sequence.Length - b.End, sequence.Length - b.Start, b.Name, b.Stain)),
            Is.EqualTo(forward.Select(b => (b.Start, b.End, b.Name.Replace('p', '*').Replace('q', 'p').Replace('*', 'q'), b.Stain))));
    }

    #endregion

    #region Interstitial telomeres — STRAND, SHIFT, LOCAL

    private static string TelomericNoise(int seed)
    {
        var random = new Random(seed);
        string[] parts = ["TTAGGG", "TTAGGG", "TTAGGG", "CCCTAA", "CCCTAA", "CCCTAA", "TCAGGG", "TTAGG", "GAT", "CACACACACA"];
        return SyntheticSatellite.Tile("CA", 300) + string.Concat(Enumerable.Range(0, 300).Select(_ =>
        {
            string part = parts[random.Next(parts.Length)];
            return string.Concat(Enumerable.Repeat(part, random.Next(1, 6)));
        })) + SyntheticSatellite.Tile("CA", 300);
    }

    /// <summary>
    /// The score of an array is the same from both sides. The segments of the reverse complement are the mirrored ones except
    /// where neighbouring parts score exactly the same, so the comparison is of the covered bases.
    /// </summary>
    [Test]
    public void InterstitialTelomeres_ReverseComplement_MirrorsTheArrays([Range(1, 10)] int seed)
    {
        string sequence = TelomericNoise(seed);

        var forward = FindInterstitialTelomericRepeats(sequence);
        var reverse = FindInterstitialTelomericRepeats(ReverseComplement(sequence))
            .Select(a => (Start: sequence.Length - a.End, End: sequence.Length - a.Start, Strand: a.Strand == '+' ? '-' : '+', a.RepeatCount))
            .OrderBy(a => a.Start).ToList();

        Assert.That(forward, Is.Not.Empty);
        Assert.That(reverse, Is.EqualTo(forward.Select(a => (a.Start, a.End, a.Strand, a.RepeatCount))));
    }

    [Test]
    public void InterstitialTelomeres_DistantParts_GiveTheArraysOfTheParts([Range(1, 5)] int seed)
    {
        string left = TelomericNoise(seed), right = TelomericNoise(100 + seed);
        string gap = SyntheticSatellite.Tile("CA", 20_000); // costs more than any array scores

        var expected = FindInterstitialTelomericRepeats(left).Concat(FindInterstitialTelomericRepeats(right)
            .Select(a => a with { Start = a.Start + left.Length + gap.Length, End = a.End + left.Length + gap.Length }));

        Assert.That(FindInterstitialTelomericRepeats(left + gap + right), Is.EqualTo(expected));
    }

    #endregion
}
