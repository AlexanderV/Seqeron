using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the repeat-based analyses of a chromosome sequence: monomer decomposition, suprachromosomal families,
/// higher-order repeats, centromere candidates, heterochromatin, G bands, telomere tracts with their options and interstitial
/// telomeres. Units: CHROM-ALPHASAT-001, CHROM-HOR-001, CHROM-CENT-001, CHROM-HETERO-001, CHROM-GBAND-001, CHROM-TELO-001.
///
/// Strategies (docs/checklists/03_FUZZING.md):
///   • RB = Random Bytes and MC = Malformed Content — concatenations of random DNA, satellite pieces, telomere units,
///          homopolymers, N runs, IUPAC codes, lower case, digits and non-ASCII letters;
///   • BE = Boundary Exploitation — null, empty, single bases, windows of the size of the sequence;
///   • parameters outside their documented range.
///
/// Every input has to give a result that satisfies the documented invariants, or the documented exception.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class ChromosomeSatelliteFuzzTests
{
    #region Input

    /// <summary>Up to <paramref name="maxParts"/> pieces of anything that the scanners look for, damaged at random.</summary>
    private static string Garbage(Random random, int maxParts)
    {
        var reference = LoadSuprachromosomalFamilyReference();
        var sequence = new System.Text.StringBuilder();
        for (int i = random.Next(maxParts + 1); i > 0; i--)
        {
            sequence.Append(random.Next(9) switch
            {
                0 or 1 => SyntheticSatellite.Random(random.Next(400), random.Next()),
                2 or 3 => Damaged(reference[random.Next(reference.Count)].Sequence),
                4 => Damaged(DnaSequence.GetReverseComplementString(reference[random.Next(reference.Count)].Sequence)),
                5 => SyntheticSatellite.Tile(random.Next(2) == 0 ? "TTAGGG" : "CCCTAA", random.Next(300)),
                6 => new string("ACGTN"[random.Next(5)], random.Next(300)),
                7 => SyntheticSatellite.Array(random.Next(1500), random.Next(1, 200), random.Next()),
                _ => new string([.. Enumerable.Range(0, random.Next(40)).Select(_ => "RYKMSWBDHVN-*. 09xUuſıé\t\0"[random.Next(24)])])
            });
        }

        return random.Next(4) == 0 ? sequence.ToString().ToLowerInvariant() : sequence.ToString();

        string Damaged(string monomer)
        {
            var chars = monomer.ToList();
            for (int errors = random.Next(2) * random.Next(monomer.Length / 3); errors > 0; errors--)
            {
                int position = random.Next(chars.Count);
                switch (random.Next(5))
                {
                    case 0: chars.RemoveAt(position); break;
                    case 1: chars.Insert(position, "ACGT"[random.Next(4)]); break;
                    default: chars[position] = "ACGTN"[random.Next(5)]; break;
                }
            }

            return new string([.. chars]);
        }
    }

    #endregion

    #region Alpha satellite and HOR

    [Test]
    public void AlphaSatellite_AnySequence_GivesDisjointMonomersInOrder([Range(1, 30)] int seed)
    {
        string sequence = Garbage(new Random(seed), 12);

        var monomers = DecomposeAlphaSatellite(sequence);
        var all = DecomposeAlphaSatellite(sequence, minIdentityPercent: 0);

        int previous = 0;
        foreach (var m in all)
        {
            Assert.That(m.Start, Is.GreaterThanOrEqualTo(previous));
            Assert.That(m.End, Is.GreaterThan(m.Start).And.LessThanOrEqualTo(sequence.Length));
            Assert.That(m.Identity, Is.InRange(0, 100));
            previous = m.End;
        }

        Assert.That(monomers, Is.EqualTo(all.Where(m => m.Identity >= 65)), "the limit only selects");

        var result = DetectAlphaSatellite(sequence);
        int bases = sequence.Length - sequence.Count(c => c is 'N' or 'n');
        Assert.That(result.MonomerCount, Is.EqualTo(monomers.Count));
        Assert.That(result.MonomerCoverage, Is.InRange(0, 1));
        Assert.That(result.IsAlphaSatellite, Is.EqualTo(bases > 0 && result.MonomerCoverage >= 0.5));
        Assert.That(result.PeriodicityScore, Is.InRange(0, 1));
        Assert.That(result.BestPeriod, Is.Zero.Or.InRange(166, 176));
        Assert.That(result.AtContent, Is.InRange(0, 1));
        Assert.That(result.CenpBBoxCount, Is.EqualTo(FindCenpBBoxes(sequence).Count + FindReverseCenpBBoxes(sequence).Count));

        var family = AssignSuprachromosomalFamily(sequence);
        Assert.That(family.IsAlphaSatellite, Is.EqualTo(monomers.Count > 0));
        Assert.That(family.Family, family.IsAlphaSatellite ? Is.TypeOf<SuprachromosomalFamily>() : Is.EqualTo(SuprachromosomalFamily.Unknown));
        Assert.That(family.FamilySupport, Is.NaN.Or.InRange(0.0, 1.0));
    }

    [Test]
    public void HigherOrderRepeats_AnySequence_CoverTheArrayOnce([Range(1, 25)] int seed)
    {
        var random = new Random(seed);
        // Half of the inputs hold a repeated unit, so that there is something to find.
        string unit = Garbage(random, 6);
        string sequence = random.Next(2) == 0 ? string.Concat(Enumerable.Repeat(unit, 4)) : unit;
        double? similarity = random.Next(2) == 0 ? null : 50 + 49 * random.NextDouble();
        int maxUnit = random.Next(1, 10);

        var dominant = DetectHigherOrderRepeat(sequence);
        Assert.That(dominant.MonomersPerUnit, Is.InRange(1, Math.Max(1, dominant.MonomerCount / 2)));
        Assert.That(dominant.HasHigherOrderStructure, Is.EqualTo(dominant.MonomersPerUnit > 1));
        Assert.That(dominant.HorCopyNumber, Is.EqualTo(dominant.MonomerCount / dominant.MonomersPerUnit));
        Assert.That(dominant.PeriodSupport, Is.InRange(0, 1));
        Assert.That(dominant.MeanInterHorIdentity, Is.NaN.Or.InRange(95.0, 100.0));

        var annotation = AnnotateHigherOrderRepeats(sequence, similarity, maxUnit);
        int count = annotation.Monomers.Count;
        Assert.That(annotation.MonomerTypes, Has.Count.EqualTo(count));
        int highest = 0;
        foreach (int type in annotation.MonomerTypes)
        {
            Assert.That(type, Is.InRange(1, highest + 1), "types are numbered in the order of appearance");
            highest = Math.Max(highest, type);
        }

        Assert.That(annotation.Repeats.Select(r => r.Score), Is.Ordered.Descending);
        foreach (var repeat in annotation.Repeats)
        {
            Assert.That(repeat.Unit.Count, Is.InRange(1, maxUnit));
            Assert.That(repeat.Unit, Is.SubsetOf(annotation.MonomerTypes));
            Assert.That(repeat.RepeatCount, Is.EqualTo(repeat.Regions.Sum(r => r.RepeatCount)));
            Assert.That(repeat.Coverage, Is.EqualTo(repeat.Regions.Sum(r => r.MonomerCount) / (double)count).Within(1e-12));
            Assert.That(repeat.Score, Is.EqualTo(repeat.RepeatCount * repeat.Unit.Count / (double)count).Within(1e-12));
            Assert.That(repeat.Score, Is.LessThanOrEqualTo(repeat.Coverage + 1e-12).And.Positive);
            Assert.That(repeat.Regions.Zip(repeat.Regions.Skip(1), (a, b) => a.FirstMonomer + a.MonomerCount <= b.FirstMonomer), Is.All.True);
            Assert.That(repeat.Regions[^1].FirstMonomer + repeat.Regions[^1].MonomerCount, Is.LessThanOrEqualTo(count));

            var copies = FindHigherOrderRepeatCopies(annotation, repeat);
            Assert.That(copies.Zip(copies.Skip(1), (a, b) => a.FirstMonomer + a.MonomerTypes.Count <= b.FirstMonomer), Is.All.True);
            foreach (var copy in copies)
            {
                Assert.That(copy.MonomerTypes, Is.EqualTo(annotation.MonomerTypes.Skip(copy.FirstMonomer).Take(copy.MonomerTypes.Count)));
                Assert.That(copy.UnitPositions, Has.Count.EqualTo(copy.MonomerTypes.Count).And.All.InRange(0, repeat.CanonicalUnit.Count));
                Assert.That(copy.IsCanonical, Is.EqualTo(copy.UnitPositions.SequenceEqual(Enumerable.Range(1, repeat.CanonicalUnit.Count))));
                Assert.That(copy.Start, Is.InRange(0, copy.End - 1));
                Assert.That(copy.End, Is.LessThanOrEqualTo(sequence.Length));
            }
        }
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("N")]
    [TestCase("ſ")]
    [TestCase("ACGT")]
    public void AlphaSatellite_NothingToFind_GivesEmptyResults(string? sequence)
    {
        Assert.That(DecomposeAlphaSatellite(sequence!), Is.Empty);
        Assert.That(AssignSuprachromosomalFamily(sequence!).Family, Is.EqualTo(SuprachromosomalFamily.Unknown));
        var annotation = AnnotateHigherOrderRepeats(sequence!);
        Assert.That((annotation.Monomers.Count, annotation.MonomerTypes.Count, annotation.Repeats.Count), Is.EqualTo((0, 0, 0)));
        Assert.That(annotation.TypeSimilarityPercent, Is.NaN);
    }

    [Test]
    public void AlphaSatellite_InvalidParameters_Throw()
    {
        foreach (double percent in new[] { -1, 100.5, double.NaN, double.PositiveInfinity })
        {
            Assert.That(() => DecomposeAlphaSatellite("ACGT", minIdentityPercent: percent), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => AnnotateHigherOrderRepeats("ACGT", percent), Throws.TypeOf<ArgumentOutOfRangeException>());
        }

        Assert.That(() => AnnotateHigherOrderRepeats("ACGT", maxUnitMonomers: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DecomposeAlphaSatellite("ACGT", []), Throws.ArgumentException);
        Assert.That(() => AnnotateHigherOrderRepeats("ACGT", reference: []), Throws.ArgumentException);
        Assert.That(() => FindHigherOrderRepeatCopies(null!, null!), Throws.ArgumentNullException);
    }

    #endregion

    #region Centromere and heterochromatin

    [Test]
    public void CentromereCandidates_AnySequence_AreRankedRegionsWithinTheLimits([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        var genome = Enumerable.Range(0, random.Next(4)).Select(i => ("chr" + i, Garbage(random, 15))).ToList();
        var parameters = new CentromereSearchParameters
        {
            MinPeriod = random.Next(1, 100), MaxPeriod = random.Next(100, 400), MinMonomerIdentity = random.NextDouble(),
            MaxPeriodDifference = random.Next(20), MaxGap = random.Next(3000), MinRegionLength = random.Next(1, 1000)
        };

        var candidates = FindCentromereCandidates(genome, parameters);

        Assert.That(candidates.Zip(candidates.Skip(1), (a, b) =>
            a.FamilyLength > b.FamilyLength || (a.FamilyLength == b.FamilyLength && a.RepeatLength >= b.RepeatLength)), Is.All.True);
        foreach (var c in candidates)
        {
            int length = genome.Single(g => g.Item1 == c.Chromosome).Item2.Length;
            Assert.That(c.Start, Is.GreaterThanOrEqualTo(0));
            Assert.That(c.End, Is.LessThanOrEqualTo(length));
            Assert.That(c.Length, Is.GreaterThanOrEqualTo(parameters.MinRegionLength));
            Assert.That(c.Monomer.Length, Is.InRange(parameters.MinPeriod, parameters.MaxPeriod));
            Assert.That(c.RepeatCoverage, Is.GreaterThan(0).And.LessThanOrEqualTo(1));
            Assert.That(c.FamilyLength, Is.Positive.And.LessThanOrEqualTo(genome.Sum(g => (long)g.Item2.Length)));
        }
    }

    [Test]
    public void AnalyzeCentromere_AnySequence_IsUnknownOrARegion([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        string sequence = Garbage(random, 15);

        var result = AnalyzeCentromere("c", sequence, random.Next(1, 1500), random.NextDouble());

        Assert.That(result.AlphaSatelliteContent, Is.InRange(0, 1));
        Assert.That(result.TandemRepeatContent, Is.InRange(0, 1));
        Assert.That(result.IsAcrocentric, Is.EqualTo(result.CentromereType == "Acrocentric"));
        Assert.That(result.CentromereType == "Unknown", Is.EqualTo(result.Start is null));
        if (result.Start is { } start && result.End is { } end)
        {
            Assert.That((start >= 0, end <= sequence.Length, end - start), Is.EqualTo((true, true, result.Length)));
            Assert.That(result.CentromereType, Is.EqualTo(ClassifyChromosomeByArmRatio(CalculateArmRatio((start + end) / 2, sequence.Length))));
        }
    }

    [Test]
    public void Heterochromatin_AnySequence_GivesRegionsWithinTheLimits([Range(1, 20)] int seed)
    {
        var random = new Random(seed);
        string sequence = Garbage(random, 15);
        int minimum = random.Next(1, 1500), maxGap = random.Next(1000);
        int? unclassified = random.Next(2) == 0 ? null : random.Next(1, 500);

        var regions = FindHeterochromatinRegions(sequence, minimum, maxGap, unclassified);

        Assert.That(regions.Select(r => r.Start), Is.Ordered);
        foreach (var r in regions)
        {
            Assert.That(r.Start, Is.InRange(0, r.End - 1));
            Assert.That(r.End, Is.LessThanOrEqualTo(sequence.Length));
            Assert.That(r.RepeatCoverage, Is.InRange(0.3, 1));
            Assert.That(r.RepeatLength, r.Type switch
            {
                HeterochromatinType.Telomere => Is.GreaterThanOrEqualTo(150), // 300 bp with more hits than misses
                HeterochromatinType.UnclassifiedTandemRepeat => Is.GreaterThanOrEqualTo(unclassified!.Value),
                _ => Is.GreaterThanOrEqualTo(minimum)
            });
        }

        foreach (var type in regions.GroupBy(r => r.Type).Where(g => g.Key is not (HeterochromatinType.Telomere or HeterochromatinType.UnclassifiedTandemRepeat)))
            Assert.That(type.Zip(type.Skip(1), (a, b) => b.Start - a.End), Is.All.GreaterThan(maxGap), "closer copies are one region");
        if (unclassified is null)
            Assert.That(regions.Select(r => r.Type), Has.None.EqualTo(HeterochromatinType.UnclassifiedTandemRepeat));
    }

    [Test]
    public void Heterochromatin_InvalidParameters_Throw()
    {
        Assert.That(() => FindHeterochromatinRegions("ACGT", 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => FindHeterochromatinRegions("ACGT", 1, -1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => FindHeterochromatinRegions("ACGT", 1, 0, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(FindHeterochromatinRegions(null!), Is.Empty);
        Assert.That(FindHeterochromatinRegions("", 1, 0, 1), Is.Empty);
    }

    #endregion

    #region G bands

    private static readonly string[] Stains = ["gpos100", "gpos75", "gpos50", "gpos25", "gneg"];

    [Test]
    public void GBands_AnySequenceAndWindows_GiveDisjointAlternatingBands([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        string sequence = Garbage(random, 10);
        int local = random.Next(1, 300), regional = local + random.Next(1, 1000), step = random.Next(1, local + 1);
        int? start = random.Next(3) == 0 ? null : random.Next(sequence.Length + 1);
        int? end = start is null || random.Next(2) == 0 ? null : random.Next(start.Value, sequence.Length + 1);

        var bands = PredictGBands("9", sequence, start, end, local, regional, step);

        Assert.That(bands.Count(b => b.Stain == "acen"), Is.EqualTo(end > start ? 1 : 0));
        foreach (var band in bands)
        {
            Assert.That(band.Start, Is.InRange(0, band.End - 1));
            Assert.That(band.End, Is.LessThanOrEqualTo(sequence.Length));
            if (band.Stain == "acen")
                continue;
            Assert.That(Stains, Does.Contain(band.Stain));
            Assert.That(band.GcContent, Is.InRange(0, 1));
            Assert.That(band.Name, start is null ? Is.Empty : Does.Match(band.End <= start ? "^9p[0-9]+$" : "^9q[0-9]+$"));
        }

        foreach (var (a, b) in bands.Zip(bands.Skip(1)))
        {
            Assert.That(b.Start, Is.GreaterThanOrEqualTo(a.End));
            bool isSameArm = start is null || a.End <= start == b.End <= start;
            if (a.End == b.Start && isSameArm && a.Stain != "acen" && b.Stain != "acen")
                Assert.That(a.Stain == "gneg", Is.Not.EqualTo(b.Stain == "gneg"), "touching bands differ");
        }
    }

    [Test]
    public void GBands_InvalidParameters_Throw()
    {
        Assert.That(PredictGBands("1", null!), Is.Empty);
        Assert.That(() => PredictGBands("1", "ACGT", localWindow: 0, regionalWindow: 10, step: 1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PredictGBands("1", "ACGT", localWindow: 10, regionalWindow: 10, step: 1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PredictGBands("1", "ACGT", localWindow: 10, regionalWindow: 20, step: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PredictGBands("1", "ACGT", localWindow: 10, regionalWindow: 20, step: 11), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PredictGBands("1", "ACGT", 5), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PredictGBands("1", "ACGT", 2, 1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => PredictGBands("1", "ACGT", null, 1), Throws.TypeOf<ArgumentException>());
    }

    #endregion

    #region Telomeres

    [Test]
    public void Telomeres_AnySequenceAndOptions_StayInContract([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        string sequence = SyntheticSatellite.Tile("CCCTAA", random.Next(200)) + Garbage(random, 8) + SyntheticSatellite.Tile("TTAGGG", random.Next(200));
        int penalty = random.Next(1, 5), searchLength = random.Next(1, 3000), minimum = random.Next(400), critical = random.Next(1000);
        var variants = random.Next(2) == 0 ? null : HumanTelomereVariantRepeats;

        var ends = AnalyzeTelomeres("c", sequence, searchLength: searchLength, minTelomereLength: minimum, criticalLength: critical,
            penalty: penalty, maxDrop: random.Next(500), variantRepeats: variants);

        int[] lengths = [ends.TelomereLength5Prime, ends.TelomereLength3Prime];
        Assert.That(lengths, Is.All.InRange(0, Math.Min(sequence.Length, searchLength)));
        Assert.That(lengths.Sum(), Is.LessThanOrEqualTo(sequence.Length), "the 3' scan does not enter the 5' tract");
        Assert.That((ends.Has5PrimeTelomere, ends.Has3PrimeTelomere),
            Is.EqualTo((lengths[0] > 0 && lengths[0] >= minimum, lengths[1] > 0 && lengths[1] >= minimum)));
        Assert.That(ends.IsCriticallyShort, Is.EqualTo(lengths.Any(l => l > 0 && l < critical)));
        foreach (var (length, purity) in lengths.Zip([ends.RepeatPurity5Prime, ends.RepeatPurity3Prime]))
        {
            // A tract has a positive score: hits > penalty · misses.
            if (length > 0) Assert.That(purity, Is.GreaterThan(penalty / (penalty + 1.0)).And.LessThanOrEqualTo(1));
            else Assert.That(purity, Is.Zero);
        }
    }

    [Test]
    public void InterstitialTelomeres_AnySequence_AreDisjointArraysOfEnoughUnits([Range(1, 40)] int seed)
    {
        var random = new Random(seed);
        string sequence = Garbage(random, 25);
        int minRepeats = random.Next(1, 10), penalty = random.Next(1, 4);

        var arrays = FindInterstitialTelomericRepeats(sequence, minRepeats: minRepeats, penalty: penalty);

        var ends = AnalyzeTelomeres("c", sequence, searchLength: Math.Max(1, sequence.Length), penalty: penalty);
        foreach (var array in arrays)
        {
            Assert.That(array.Start, Is.GreaterThanOrEqualTo(array.Strand == '-' ? ends.TelomereLength5Prime : 0));
            Assert.That(array.End, Is.LessThanOrEqualTo(sequence.Length - (array.Strand == '+' ? ends.TelomereLength3Prime : 0)));
            Assert.That(array.RepeatCount, Is.InRange(minRepeats, array.Length / 6));
            Assert.That(array.Purity, Is.GreaterThan(penalty / (penalty + 1.0)).And.LessThanOrEqualTo(1));
        }

        foreach (var strand in arrays.GroupBy(a => a.Strand))
            Assert.That(strand.Zip(strand.Skip(1), (a, b) => b.Start > a.Start && b.End > a.End), Is.All.True);
    }

    [Test]
    public void Telomeres_InvalidParameters_Throw()
    {
        foreach (string repeat in new[] { "", "TTANGG", "ttagg-", "é" })
        {
            Assert.That(() => AnalyzeTelomeres("c", "ACGT", repeat), Throws.ArgumentException);
            Assert.That(() => FindInterstitialTelomericRepeats("ACGT", repeat), Throws.ArgumentException);
        }

        Assert.That(() => AnalyzeTelomeres("c", "ACGT", variantRepeats: ["TTAGG"]), Throws.ArgumentException);
        Assert.That(() => AnalyzeTelomeres("c", "ACGT", maxDrop: -1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => FindInterstitialTelomericRepeats("ACGT", minRepeats: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => FindInterstitialTelomericRepeats("ACGT", penalty: 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        foreach (double bad in new[] { -1, double.NaN, double.PositiveInfinity })
        {
            Assert.That(() => EstimateTelomereLengthFromTSRatio(bad, 1, 5000), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EstimateTelomereLengthFromTSRatio(1, bad, 5000), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EstimateTelomereLengthFromTSRatio(1, 1, bad), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EstimateTelomereLengthFromCalibration(bad, 1, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => EstimateTelomereLengthFromCalibration(1, bad, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        }

        Assert.That(() => EstimateCellDivisionsFromTelomereLength(-1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimateCellDivisionsFromTelomereLength(1, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => EstimateCellDivisionsFromTelomereLength(1, 1, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    #endregion
}
