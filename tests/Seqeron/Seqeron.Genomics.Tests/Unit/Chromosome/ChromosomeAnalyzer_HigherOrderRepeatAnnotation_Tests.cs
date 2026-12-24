// CHROM-HOR-001 — all higher-order repeats of an array, nested repeats and HOR variants
// TestSpec: tests/TestSpecs/CHROM-HOR-001.md
// Sources: Gao et al. 2023, Genome Biol 24:58 (hierarchical tandem repeat mining, HOR score); Glunčić et al. 2024,
//   Int J Mol Sci 25:4395 (canonical and variant copies, cascading HORs; Supplementary Fig. S3).
// Oracle: tools/review/oracles/B19/hor_mining_oracle.py (independent implementation: networkx, edlib).

using Seqeron.Genomics.Tests.TestData.AlphaSatellite;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for <see cref="ChromosomeAnalyzer.AnnotateHigherOrderRepeats"/> and
/// <see cref="ChromosomeAnalyzer.FindHigherOrderRepeatCopies"/>. Synthetic arrays are built from consensus monomers of the
/// library, one letter per monomer class, so types and units can be read off the letters.
/// </summary>
[TestFixture]
public class ChromosomeAnalyzer_HigherOrderRepeatAnnotation_Tests
{
    private static readonly Dictionary<char, string> Classes = new()
    {
        ['A'] = "W1", ['B'] = "W2", ['C'] = "W3", ['D'] = "W4", ['E'] = "W5", ['F'] = "J1", ['G'] = "J2", ['H'] = "Ka"
    };

    /// <summary>Monomers cut where the consensus sequences of the synthetic arrays start.</summary>
    private static readonly IReadOnlyList<ChromosomeAnalyzer.AlphaSatelliteReferenceMonomer> Reference =
        ChromosomeAnalyzer.LoadSuprachromosomalFamilyReference();

    private static string Array(string letters) =>
        string.Concat(letters.Where(char.IsLetter).Select(c => AlphaSatelliteSlices.Consensus(Classes[c])));

    /// <summary>Types written with the letters they were built from.</summary>
    private static string Letters(string letters, ChromosomeAnalyzer.HigherOrderRepeatAnnotation annotation, IEnumerable<int> types)
    {
        string built = string.Concat(letters.Where(char.IsLetter));
        Assert.That(annotation.MonomerTypes, Has.Count.EqualTo(built.Length), "one monomer per letter");
        return string.Concat(types.Select(t => built[annotation.MonomerTypes.ToList().IndexOf(t)]));
    }

    // Threshold, number of types, unit length, repeats, score: hor_mining_oracle.py.
    [TestCase("D7Z1", 94.0, 7, 6, 3, 18.0 / 24)]
    [TestCase("D11Z1", 94.0, 7, 5, 4, 20.0 / 25)]
    [TestCase("D17Z1", 94.0, 17, 16, 2, 32.0 / 48)]
    [TestCase("D22Z1", 94.0, 9, 8, 2, 16.0 / 24)]
    [TestCase("DXZ1", 94.0, 12, 12, 2, 24.0 / 35)]
    [TestCase("DYZ3", 94.0, 36, 34, 2, 68.0 / 70)]
    [TestCase("hor_4_3", 94.0, 15, 15, 2, 30.0 / 41)]
    [TestCase("hor_10_4", 94.0, 15, 18, 2, 36.0 / 38)]
    [TestCase("hor_11_5", 94.0, 12, 12, 2, 24.0 / 28)]
    [TestCase("hor_19_13", 94.0, 3, 2, 9, 18.0 / 20)]
    [TestCase("hor_20_10", 94.0, 15, 18, 2, 36.0 / 38)]
    [TestCase("hor_22_3", 94.0, 22, 20, 2, 40.0 / 44)]
    [TestCase("hor_5_1", 94.0, 17, 16, 2, 32.0 / 35)]
    [TestCase("cascade_15", 95.5, 13, 15, 6, 90.0 / 104)]
    [TestCase("island_22", 94.0, 121, 16, 4, 64.0 / 172)]
    public void Annotate_Chm13Array_MatchesIndependentImplementation(
        string slice, double threshold, int types, int unitLength, int repeats, double score)
    {
        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(AlphaSatelliteSlices.Get(slice));

        var best = annotation.Repeats[0];
        Assert.Multiple(() =>
        {
            Assert.That(annotation.TypeSimilarityPercent, Is.EqualTo(threshold));
            Assert.That(annotation.MonomerTypes.Distinct().Count(), Is.EqualTo(types));
            Assert.That(best.Unit, Has.Count.EqualTo(unitLength));
            Assert.That(best.CanonicalUnit, Is.EqualTo(best.Unit));
            Assert.That(best.RepeatCount, Is.EqualTo(repeats));
            Assert.That(best.Score, Is.EqualTo(score).Within(1e-12));
            Assert.That(best.Coverage, Is.EqualTo(score).Within(1e-12), "no nested repeat");
        });
    }

    // The template published with HiCAT (AlphaSat.fa) starts with AATCTGCAAG, the consensus monomers of the library with CATTCTCAG.
    [Test]
    public void Annotate_DefaultReference_CutsMonomersAsThePublishedTemplate()
    {
        string sequence = AlphaSatelliteSlices.Get("D17Z1");

        var published = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence);
        var library = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence, reference: Reference);

        Assert.Multiple(() =>
        {
            Assert.That(CommonStart(published), Is.EqualTo("AATCTGCAAG"));
            Assert.That(CommonStart(library), Is.EqualTo("CATTCTCAGA"));
        });

        string CommonStart(ChromosomeAnalyzer.HigherOrderRepeatAnnotation annotation) => annotation.Monomers
            .Select(m => m.IsReverseStrand
                ? DnaSequence.GetReverseComplementString(sequence[m.Start..m.End])
                : sequence[m.Start..m.End])
            .GroupBy(m => m[..10]).MaxBy(g => g.Count())!.Key;
    }

    [TestCase("mon_5_1")]
    [TestCase("mon_16_1_sf8")]
    [TestCase("dhor_6_1")]
    public void Annotate_MonomericOrDivergedArray_HasNoRepeat(string slice)
    {
        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(AlphaSatelliteSlices.Get(slice));

        Assert.That(annotation.Repeats, Is.Empty);
        Assert.That(annotation.Monomers, Is.Not.Empty);
    }

    // CHM13 chr15:16851194-16869071. Supplementary Fig. S3 of Glunčić et al. lists here, in the order of the assembly,
    // a a c a' a a a e: a = canonical 15-mer with recurring types (1234 12567 389 234), a' = 11-mer without its first row,
    // e = 1234. Their c is as long as a 15-mer, with one monomer left untyped.
    // Their monomers start where those of the library do.
    [Test]
    public void Copies_CascadingHorOfChromosome15_MatchPublishedAnnotation()
    {
        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(AlphaSatelliteSlices.Get("cascade_15"), reference: Reference);

        var copies = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);

        Assert.Multiple(() =>
        {
            Assert.That(annotation.Repeats[0].IsCascading, Is.True);
            Assert.That(copies.Select(c => c.MonomerTypes.Count).Order(), Is.EqualTo(new[] { 4, 11, 15, 15, 15, 15, 15, 15 }));
            Assert.That(copies.Count(c => c.IsCanonical), Is.EqualTo(6));
            Assert.That(copies.Single(c => c.MonomerTypes.Count == 11).UnitPositions,
                Is.EqualTo(new[] { 5, 6, 7, 8, 9, 10, 0, 12, 13, 14, 15 }), "first row deleted; one monomer of another type");
            Assert.That(copies.Single(c => c.MonomerTypes.Count == 4).UnitPositions, Is.EqualTo(new[] { 1, 2, 3, 4 }));
        });
    }

    [Test]
    public void Annotate_RepeatInsideSomeUnits_DoesNotHideTheHor()
    {
        // ABCDE x 6, with BC doubled or tripled in two units: no period of 5 runs through the array.
        const string letters = "ABCDE ABCDE ABCBCDE ABCDE ABCBCBCDE ABCDE";

        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array(letters), reference: Reference);

        var hor = annotation.Repeats[0];
        Assert.Multiple(() =>
        {
            Assert.That(Letters(letters, annotation, hor.Unit), Is.EqualTo("ABCDE"));
            Assert.That(hor.RepeatCount, Is.EqualTo(6));
            Assert.That(hor.Regions, Is.EqualTo(new[] { new ChromosomeAnalyzer.HigherOrderRepeatRegion(0, 36, 6) }));
            Assert.That(hor.Coverage, Is.EqualTo(1.0));
            Assert.That(hor.Score, Is.EqualTo(30.0 / 36).Within(1e-12), "eq. 2-4: coverage x 6 / (36 / 5)");
            Assert.That(Letters(letters, annotation, hor.CanonicalUnit), Is.EqualTo("ABCDE"));
            Assert.That(hor.IsCascading, Is.False);
        });

        var nested = annotation.Repeats[1];
        Assert.Multiple(() =>
        {
            Assert.That(Letters(letters, annotation, nested.Unit), Is.EqualTo("BC"));
            Assert.That(nested.Regions, Is.EqualTo(new[]
            {
                new ChromosomeAnalyzer.HigherOrderRepeatRegion(11, 4, 2), new ChromosomeAnalyzer.HigherOrderRepeatRegion(23, 6, 3)
            }));
        });
    }

    [Test]
    public void Copies_OneDuplication_StaysInItsCopy()
    {
        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array("ABCDE ABCDE ABCBCDE ABCDE"), reference: Reference);

        var copies = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);

        Assert.That(copies.Select(c => string.Join(" ", c.UnitPositions)),
            Is.EqualTo(new[] { "1 2 3 4 5", "1 2 3 4 5", "1 2 3 2 3 4 5", "1 2 3 4 5" }));
        Assert.That(copies.Select(c => c.IsCanonical), Is.EqualTo(new[] { true, true, false, true }));
    }

    // Cut before A: 4 canonical copies and 2 with duplications. Cut before B: 5 canonical copies (BCDEA) and the duplicates BC
    // as copies of their own. The phase with the most canonical copies is reported.
    [Test]
    public void Copies_SameDuplicationTwice_PhaseWithMostCanonicalCopies()
    {
        const string letters = "ABCDE ABCDE ABCBCDE ABCDE ABCBCBCDE ABCDE";
        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array(letters), reference: Reference);

        var copies = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);

        Assert.That(copies.Select(c => Letters(letters, annotation, c.MonomerTypes)),
            Is.EqualTo(new[] { "A", "BCDEA", "BCDEA", "BC", "BCDEA", "BCDEA", "BC", "BC", "BCDEA", "BCDE" }));
        Assert.That(copies.Count(c => c.IsCanonical), Is.EqualTo(5));
    }

    [Test]
    public void Annotate_RepeatInsideMostUnits_IsPartOfTheCanonicalUnit()
    {
        const string letters = "ABABCDE ABABCDE ABCDE ABABCDE ABABCDE";

        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array(letters), reference: Reference);

        var hor = annotation.Repeats[0];
        Assert.Multiple(() =>
        {
            Assert.That(Letters(letters, annotation, hor.Unit), Is.EqualTo("ABCDE"));
            Assert.That(hor.RepeatCount, Is.EqualTo(5));
            Assert.That(Letters(letters, annotation, hor.CanonicalUnit), Is.EqualTo("ABABCDE"));
            Assert.That(hor.IsCascading, Is.True);
        });
    }

    [Test]
    public void Copies_DeletionAndForeignMonomers_AreShownOnTheUnit()
    {
        const string letters = "ABCDE ABCDE ABDE ABCDE ABCHDE CDE ABCDE ABCDE";

        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array(letters), reference: Reference);
        var copies = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);

        Assert.Multiple(() =>
        {
            Assert.That(copies.Select(c => string.Join(" ", c.UnitPositions)), Is.EqualTo(new[]
            {
                "1 2 3 4 5", "1 2 3 4 5", "1 2 4 5", "1 2 3 4 5", "1 2 3 0 4 5", "3 4 5", "1 2 3 4 5", "1 2 3 4 5"
            }));
            Assert.That(copies.Count(c => c.IsCanonical), Is.EqualTo(5));
            Assert.That(copies.Select(c => c.FirstMonomer), Is.EqualTo(new[] { 0, 5, 10, 14, 19, 25, 28, 33 }));
            Assert.That(copies[0].Start, Is.Zero);
            Assert.That(copies[^1].End, Is.EqualTo(Array(letters).Length));
            for (int i = 1; i < copies.Count; i++)
                Assert.That(copies[i].Start, Is.EqualTo(copies[i - 1].End), "copies tile the array");
        });
    }

    [Test]
    public void Annotate_TwoHorsInOneArray_AreBothReported()
    {
        const string letters = "ABCABCABCABC HDEFGDEFGDEFG";

        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array(letters), reference: Reference);

        Assert.That(annotation.Repeats.Select(h => (Letters(letters, annotation, h.Unit), h.RepeatCount)),
            Is.EqualTo(new[] { ("ABC", 4), ("DEFG", 3) }));
        var copies = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);
        Assert.That(copies.Sum(c => c.MonomerTypes.Count), Is.EqualTo(12), "the other HOR is in no copy");
    }

    [Test]
    public void Copies_LongForeignInsertion_SeparatesTwoArrays()
    {
        const string letters = "ABCABCAB DEFGH ABCABC";

        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(Array(letters), reference: Reference);
        var copies = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(annotation, annotation.Repeats[0]);

        Assert.That(copies.Select(c => (c.FirstMonomer, c.MonomerTypes.Count)),
            Is.EqualTo(new[] { (0, 3), (3, 3), (6, 2), (13, 3), (16, 3) }));
    }

    [Test]
    public void Annotate_ReverseStrand_GivesTheSameUnitAndMirroredCoordinates()
    {
        string sequence = Array("ABCDE ABCDE ABCBCDE ABCDE");
        var forward = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence, reference: Reference);

        var reverse = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(
            DnaSequence.GetReverseComplementString(sequence).ToLowerInvariant(), reference: Reference);

        Assert.Multiple(() =>
        {
            Assert.That(reverse.MonomerTypes, Is.EqualTo(forward.MonomerTypes));
            Assert.That(reverse.Repeats[0].Unit, Is.EqualTo(forward.Repeats[0].Unit));
            Assert.That(reverse.Monomers.All(m => m.IsReverseStrand), Is.True);
        });
        var first = ChromosomeAnalyzer.FindHigherOrderRepeatCopies(reverse, reverse.Repeats[0])[0];
        Assert.That(first.End, Is.EqualTo(sequence.Length), "the array is read 5'→3' on its own strand");
    }

    [Test]
    public void Annotate_SimilarityAndUnitLimits_AreUsed()
    {
        string sequence = Array("ABCDEABCDEABCDE");

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence, 97.25, reference: Reference).TypeSimilarityPercent, Is.EqualTo(97.25));
            Assert.That(ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence, maxUnitMonomers: 4, reference: Reference).Repeats, Is.Empty);
            Assert.That(ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence, maxUnitMonomers: 5, reference: Reference).Repeats, Has.Count.EqualTo(1));
        });
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("ACGTTGCA")]
    public void Annotate_NoAlphaSatellite_IsEmpty(string? sequence)
    {
        var annotation = ChromosomeAnalyzer.AnnotateHigherOrderRepeats(sequence!);

        Assert.Multiple(() =>
        {
            Assert.That(annotation.Monomers, Is.Empty);
            Assert.That(annotation.Repeats, Is.Empty);
            Assert.That(annotation.TypeSimilarityPercent, Is.NaN);
        });
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        var empty = ChromosomeAnalyzer.AnnotateHigherOrderRepeats("");
        var unit = new ChromosomeAnalyzer.HigherOrderRepeat([1, 2], 2, 1, 1, [], []);
        Assert.Multiple(() =>
        {
            foreach (double similarity in new[] { 49.9, 100, double.NaN })
            {
                Assert.That(() => ChromosomeAnalyzer.AnnotateHigherOrderRepeats("ACGT", similarity),
                    NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            }

            Assert.That(() => ChromosomeAnalyzer.AnnotateHigherOrderRepeats("ACGT", maxUnitMonomers: 0),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => ChromosomeAnalyzer.AnnotateHigherOrderRepeats("ACGT", reference: []),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => ChromosomeAnalyzer.FindHigherOrderRepeatCopies(null!, unit),
                NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.FindHigherOrderRepeatCopies(empty, null!),
                NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => ChromosomeAnalyzer.FindHigherOrderRepeatCopies(empty, unit),
                NUnit.Framework.Throws.ArgumentException);
        });
    }
}
