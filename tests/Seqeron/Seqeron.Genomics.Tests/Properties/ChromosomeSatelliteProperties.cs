using FsCheck;
using Seqeron.Genomics.Tests.TestData.AlphaSatellite;
using static Seqeron.Genomics.Chromosome.ChromosomeAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for the repeat-based analyses of a chromosome sequence: monomer decomposition, suprachromosomal
/// families, higher-order repeats, centromere candidates, heterochromatin, G bands and interstitial telomeres. The inputs are
/// built from known parts, so the expected result follows from the construction.
///
/// Test Units: CHROM-ALPHASAT-001, CHROM-HOR-001, CHROM-CENT-001, CHROM-HETERO-001, CHROM-GBAND-001, CHROM-TELO-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Chromosome")]
public class ChromosomeSatelliteProperties
{
    private static readonly IReadOnlyList<AlphaSatelliteReferenceMonomer> Reference = LoadSuprachromosomalFamilyReference();

    // Pairwise well separated classes (the types of the synthetic arrays of the unit tests).
    private static readonly string[] DistinctClasses = ["W1", "W2", "W3", "W4", "W5", "J1", "J2", "Ka"];

    private static string Tile(string unit, int length) => SyntheticSatellite.Tile(unit, length);

    private static string RandomDna(Random random, int length) => SyntheticSatellite.Random(length, random.Next());

    // "CA" repeats hold no hexamer of a telomere repeat, also not across a border with one.
    private static string Spacer(int length) => Tile("CA", length);

    #region CHROM-ALPHASAT-001: decomposition and family

    /// <summary>
    /// The string decomposition problem asks for the monomers with the best total score. Error-free copies of the reference
    /// monomers score the maximum, so an array of them is split into exactly these copies.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property Decompose_ArrayOfReferenceMonomers_ReturnsThem() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        var parts = Enumerable.Range(0, random.Next(1, 9))
            .Select(_ => (Monomer: Reference[random.Next(Reference.Count)], IsReverse: random.Next(2) == 0)).ToList();
        string sequence = string.Concat(parts.Select(p =>
            p.IsReverse ? DnaSequence.GetReverseComplementString(p.Monomer.Sequence) : p.Monomer.Sequence));

        var monomers = DecomposeAlphaSatellite(sequence);

        int start = 0;
        Assert.That(monomers, Has.Count.EqualTo(parts.Count));
        foreach (var (found, (monomer, isReverse)) in monomers.Zip(parts))
        {
            Assert.That((found.Start, found.End, found.IsReverseStrand, found.Reference.Sequence, found.Identity),
                Is.EqualTo((start, start + monomer.Sequence.Length, isReverse, monomer.Sequence, 100.0)));
            start = found.End;
        }

        var detection = DetectAlphaSatellite(sequence);
        Assert.That((detection.IsAlphaSatellite, detection.MonomerCount, detection.MonomerCoverage, detection.MeanMonomerIdentity),
            Is.EqualTo((true, parts.Count, 1.0, 100.0)));
    });

    /// <summary>A family is defined by its monomer classes, so an array of classes of one family belongs to it.</summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property Family_ArrayOfClassesOfOneFamily_IsThatFamily() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        var family = Reference[random.Next(Reference.Count)].Family;
        var classes = Reference.Where(r => r.Family == family).ToList();
        string sequence = string.Concat(Enumerable.Range(0, random.Next(1, 9)).Select(_ => classes[random.Next(classes.Count)].Sequence));

        var result = AssignSuprachromosomalFamily(sequence);

        Assert.That((result.IsAlphaSatellite, result.Family, result.FamilySupport, result.MeanReferenceIdentity),
            Is.EqualTo((true, family, 1.0, 100.0)));
    });

    /// <summary>The CENP-B box is found at every place where one is written, on the strand on which it is written.</summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property CenpBBoxes_AreFoundWhereTheyAreWritten() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        List<int> forward = [], reverse = [];
        var sequence = new System.Text.StringBuilder(Spacer(random.Next(50)));
        for (int i = random.Next(10); i > 0; i--)
        {
            string box = CenpBBoxConsensus.Replace('Y', "CT"[random.Next(2)]).Replace('R', "AG"[random.Next(2)]);
            bool isReverse = random.Next(2) == 0;
            (isReverse ? reverse : forward).Add(sequence.Length);
            sequence.Append(isReverse ? DnaSequence.GetReverseComplementString(box) : box).Append(Spacer(random.Next(50)));
        }

        Assert.That(FindCenpBBoxes(sequence.ToString()), Is.EqualTo(forward));
        Assert.That(FindReverseCenpBBoxes(sequence.ToString()), Is.EqualTo(reverse));
    });

    #endregion

    #region CHROM-HOR-001: higher-order repeats

    /// <summary>n copies of a unit of k different monomers are a HOR of k monomers with n copies, whatever the strand.</summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property HigherOrderRepeats_RepeatedUnit_IsFound() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int k = random.Next(2, 7), copies = random.Next(3, 7);
        string[] unit = DistinctClasses.OrderBy(_ => random.Next()).Take(k)
            .Select(AlphaSatelliteSlices.Consensus).ToArray();
        string array = string.Concat(Enumerable.Repeat(string.Concat(unit), copies));
        if (random.Next(2) == 0)
            array = DnaSequence.GetReverseComplementString(array);

        var dominant = DetectHigherOrderRepeat(array);
        Assert.That((dominant.HasHigherOrderStructure, dominant.MonomersPerUnit, dominant.HorCopyNumber, dominant.MonomerCount),
            Is.EqualTo((true, k, copies, k * copies)));
        Assert.That((dominant.HorUnitLengthBp, dominant.MeanInterHorIdentity, dominant.PeriodSupport),
            Is.EqualTo((unit.Sum(m => m.Length), 100.0, 1.0)));

        var annotation = AnnotateHigherOrderRepeats(array, reference: Reference);
        var repeat = annotation.Repeats[0];
        Assert.That((annotation.Monomers.Count, repeat.Unit.Count, repeat.RepeatCount, repeat.Coverage, repeat.Score, repeat.IsCascading),
            Is.EqualTo((k * copies, k, copies, 1.0, 1.0, false)));
        Assert.That(annotation.MonomerTypes, Is.EqualTo(Enumerable.Range(0, k * copies).Select(i => i % k + 1)), "numbered as they appear");

        var found = FindHigherOrderRepeatCopies(annotation, repeat);
        Assert.That(found.Select(c => (c.FirstMonomer, c.IsCanonical)), Is.EqualTo(Enumerable.Range(0, copies).Select(i => (i * k, true))));
    });

    /// <summary>
    /// Deleting monomers from single copies keeps the HOR, and every copy but the changed ones stays canonical ("copies … that
    /// contain inserts or deletions compared to the canonical HOR copy are known as variants", Glunčić et al. 2024).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 10)]
    public Property HigherOrderRepeatCopies_WithADeletion_AreVariants() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int k = random.Next(4, 7), copies = random.Next(6, 9);
        int changed = random.Next(2, copies - 2), deleted = random.Next(1, k - 1); // an inner monomer of an inner copy
        string[] unit = DistinctClasses.Take(k).Select(AlphaSatelliteSlices.Consensus).ToArray();
        string array = string.Concat(Enumerable.Range(0, copies).SelectMany(c => unit.Where((_, m) => c != changed || m != deleted)));

        var annotation = AnnotateHigherOrderRepeats(array, reference: Reference);
        var found = FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);

        Assert.That(annotation.Repeats[0].Unit, Has.Count.EqualTo(k));
        Assert.That(found.Select(c => c.IsCanonical), Is.EqualTo(Enumerable.Range(0, copies).Select(c => c != changed)));
        Assert.That(found[changed].UnitPositions, Is.EqualTo(Enumerable.Range(1, k).Where(p => p != deleted + 1)));
    });

    #endregion

    #region CHROM-CENT-001: centromere candidates

    /// <summary>
    /// The arrays of the most abundant repeat come first, and every region holds the repeat that was written there (Melters et
    /// al. 2013).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 8)]
    public Property CentromereCandidates_AreThePlantedArrays_MostAbundantFirst() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int large = random.Next(100, 200), small = random.Next(100, 200);
        int largeLength = random.Next(6000, 9000), smallLength = random.Next(3000, 5000);
        string left = RandomDna(random, 2000), middle = RandomDna(random, 2000), right = RandomDna(random, 2000);
        string first = Tile(RandomDna(random, small), smallLength), second = Tile(RandomDna(random, large), largeLength);

        var candidates = FindCentromereCandidates("chr", left + first + middle + second + right,
            new CentromereSearchParameters { MinRegionLength = 2000, MaxGap = 1000 });

        // Bases that match by chance extend an array, and the finder leaves out its last mismatching bases.
        const int tolerance = 30;
        Assert.That(candidates.Select(c => c.Monomer.Length), Is.EqualTo(new[] { large, small }));
        Assert.That(candidates[0].Start, Is.EqualTo(4000 + smallLength).Within(tolerance));
        Assert.That(candidates[0].End, Is.EqualTo(4000 + smallLength + largeLength).Within(tolerance));
        Assert.That(candidates[1].Start, Is.EqualTo(2000).Within(tolerance));
        Assert.That(candidates[1].End, Is.EqualTo(2000 + smallLength).Within(tolerance));
        Assert.That(candidates.Select(c => c.RepeatCoverage), Is.All.EqualTo(1.0));
        Assert.That(candidates.Select(c => c.FamilyLength), Is.EqualTo(candidates.Select(c => (long)c.RepeatLength)));
    });

    #endregion

    #region CHROM-HETERO-001: heterochromatin

    /// <summary>Regions of satellites and telomeres are found where they were put and named by their repeat.</summary>
    [FsCheck.NUnit.Property(MaxTest = 6)]
    public Property Heterochromatin_PlantedRepeats_AreNamedByTheirSequence() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        (string Sequence, HeterochromatinType Type)[] repeats =
        [
            (string.Concat(Enumerable.Range(0, 8).Select(_ => Reference[random.Next(Reference.Count)].Sequence)), HeterochromatinType.AlphaSatellite),
            (AlphaSatelliteSlices.Get("hsat1A_14_1"), HeterochromatinType.HumanSatellite1A),
            (AlphaSatelliteSlices.Get("hsat3_7_6"), HeterochromatinType.HumanSatellite3),
            (AlphaSatelliteSlices.Get("bsat_8_1"), HeterochromatinType.BetaSatellite),
            (AlphaSatelliteSlices.Get("gsat_8_6"), HeterochromatinType.GammaSatellite)
        ];
        random.Shuffle(repeats);
        var expected = new List<(int Start, int End, HeterochromatinType Type)> { (0, 600, HeterochromatinType.Telomere) };
        var sequence = new System.Text.StringBuilder(Tile("CCCTAA", 600));
        foreach (var (repeat, type) in repeats.Take(random.Next(4)))
        {
            sequence.Append(new string('N', random.Next(100, 1000)));
            expected.Add((sequence.Length, sequence.Length + repeat.Length, type));
            sequence.Append(repeat);
        }

        var regions = FindHeterochromatinRegions(sequence.ToString(), minRepeatLength: 1000);

        Assert.That(regions.Select(r => r.Type), Is.EqualTo(expected.Select(e => e.Type)));
        foreach (var (region, (start, end, _)) in regions.Zip(expected))
        {
            Assert.That(region.Start, Is.InRange(start, start + 400), "the first copies of a slice can be diverged");
            Assert.That(region.End, Is.InRange(end - 400, end), "undetermined bases are not part of a repeat");
        }
    });

    #endregion

    #region CHROM-GBAND-001: G bands

    /// <summary>
    /// Independent evaluation of the definition (Niimura and Gojobori 2002): a step is dark when the GC content of the local
    /// window is lower than that of the regional window; windows are cut at the ends of the arm and a step whose windows hold
    /// the same bases is not called.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property GBands_AreTheStepsWithALowerLocalThanRegionalGcContent() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int step = 2 * random.Next(1, 6), local = 2 * random.Next(step, 40), regional = local + 2 * random.Next(1, 100);
        string sequence = string.Concat(Enumerable.Range(0, random.Next(1, 30)).Select(_ =>
        {
            double gc = random.NextDouble();
            return string.Concat(Enumerable.Range(0, random.Next(1, 60)).Select(_ =>
                random.Next(20) == 0 ? 'N' : random.NextDouble() < gc ? "GCgc"[random.Next(4)] : "ATat"[random.Next(4)]));
        }));
        int centromereStart = random.Next(sequence.Length + 1), centromereEnd = random.Next(centromereStart, sequence.Length + 1);

        var bands = PredictGBands("7", sequence, centromereStart, centromereEnd, local, regional, step);

        var called = new Dictionary<int, bool>(); // base → dark
        foreach (var band in bands.Where(b => b.Stain != "acen"))
        {
            for (int i = band.Start; i < band.End; i++)
                called.Add(i, band.Stain != "gneg");
            Assert.That(band.GcContent, Is.EqualTo(Gc(band.Start, band.End)!.Value).Within(1e-12));
        }

        foreach (var (armStart, armEnd) in new[] { (0, centromereStart), (centromereEnd, sequence.Length) })
        {
            for (int position = armStart; position < armEnd; position += step)
            {
                int centre = position + step / 2;
                var (localStart, localEnd) = Window(centre, local);
                var (regionalStart, regionalEnd) = Window(centre, regional);
                bool isCalled = Gc(localStart, localEnd).HasValue && localEnd - localStart < regionalEnd - regionalStart;
                if (!isCalled || !called.TryGetValue(position, out bool isDark))
                {
                    Assert.That(isCalled && Gc(position, Math.Min(position + step, armEnd)).HasValue, Is.False, $"step at {position} is missing");
                    continue;
                }

                Assert.That(isDark, Is.EqualTo(Gc(localStart, localEnd) < Gc(regionalStart, regionalEnd)), $"step at {position}");
            }

            (int, int) Window(int centre, int width) =>
                (Math.Clamp(centre - width / 2, armStart, armEnd), Math.Clamp(centre + width / 2, armStart, armEnd));
        }

        // Numbers count outwards from the centromere on both arms.
        var shortArm = bands.Where(b => b.Name.StartsWith("7p")).ToList();
        var longArm = bands.Where(b => b.Name.StartsWith("7q")).ToList();
        Assert.That(shortArm.Select(b => b.Name), Is.EqualTo(Enumerable.Range(1, shortArm.Count).Reverse().Select(n => $"7p{n}")));
        Assert.That(longArm.Select(b => b.Name), Is.EqualTo(Enumerable.Range(1, longArm.Count).Select(n => $"7q{n}")));

        // Compared as fractions of integers, so equal contents are equal.
        double? Gc(int start, int end)
        {
            string piece = sequence[start..end].ToUpperInvariant();
            int gc = piece.Count(c => c is 'G' or 'C'), valid = gc + piece.Count(c => c is 'A' or 'T');
            return valid == 0 ? null : gc / (double)valid;
        }
    });

    #endregion

    #region CHROM-TELO-001: interstitial telomeres

    /// <summary>
    /// Error-free arrays between DNA without any telomere k-mer are the maximal scoring segments: each is found with its exact
    /// borders, strand, number of units and purity 1; arrays below the minimum are left out.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property InterstitialTelomeres_PlantedArrays_AreFoundExactly() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int minRepeats = random.Next(1, 7);
        var expected = new List<InterstitialTelomericRepeat>();
        var sequence = new System.Text.StringBuilder(Spacer(200));
        for (int i = random.Next(8); i > 0; i--)
        {
            int count = random.Next(1, 30);
            bool isReverse = random.Next(2) == 0;
            if (isReverse)
                sequence.Append('G'); // "A" + CCCTAA would continue the repeat
            if (count >= minRepeats)
                expected.Add(new(sequence.Length, sequence.Length + 6 * count, isReverse ? '-' : '+', count, 1));
            sequence.Append(Tile(isReverse ? "CCCTAA" : "TTAGGG", 6 * count));
            sequence.Append(isReverse ? "GT" : "").Append(Spacer(200)); // costs more than any array gains
        }

        Assert.That(FindInterstitialTelomericRepeats(sequence.ToString(), minRepeats: minRepeats), Is.EqualTo(expected));
    });

    /// <summary>
    /// A variant unit that counts as a hit can only raise the score profile, so no tract becomes shorter (Baird et al. 1995
    /// variants in the proximal part).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property Telomeres_CountingVariants_NeverShortensATract() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        string[] units = ["TTAGGG", .. HumanTelomereVariantRepeats, "TTACGG"];
        string proximal = string.Concat(Enumerable.Range(0, random.Next(200)).Select(_ => units[random.Next(units.Length)]));
        string sequence = Spacer(4000) + proximal + Tile("TTAGGG", 6 * random.Next(1, 100));

        var plain = AnalyzeTelomeres("chr", sequence);
        var withVariants = AnalyzeTelomeres("chr", sequence, variantRepeats: HumanTelomereVariantRepeats);

        Assert.That(withVariants.TelomereLength3Prime, Is.GreaterThanOrEqualTo(plain.TelomereLength3Prime));
        Assert.That(withVariants.TelomereLength3Prime, Is.LessThanOrEqualTo(sequence.Length - 4000));
        Assert.That(withVariants.TelomereLength5Prime, Is.Zero);
    });

    /// <summary>Both calibrations are straight lines, and the loss per division inverts the shortening (Cawthon 2002; Levy 1992).</summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property TelomereLengthEstimates_AreLinear() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double ratio = random.NextDouble() * 5, reference = 0.1 + random.NextDouble(), length = 1 + random.NextDouble() * 20_000;
        int birth = random.Next(5000, 15_000), loss = random.Next(30, 150), divisions = random.Next(birth / loss);

        Assert.That(EstimateTelomereLengthFromTSRatio(reference, reference, length), Is.EqualTo(length).Within(1e-9 * length));
        Assert.That(EstimateTelomereLengthFromTSRatio(ratio, reference, length),
            Is.EqualTo(EstimateTelomereLengthFromCalibration(ratio, length / reference, 0)).Within(1e-9 * length));
        Assert.That(EstimateTelomereLengthFromCalibration(ratio, 2413, 3274), Is.EqualTo(3274 + 2413 * ratio).Within(1e-6));
        Assert.That(EstimateCellDivisionsFromTelomereLength(birth - divisions * loss, birth, loss), Is.EqualTo(divisions));
        Assert.That(EstimateCellDivisionsFromTelomereLength(birth + divisions, birth, loss), Is.Zero);
    });

    #endregion
}
