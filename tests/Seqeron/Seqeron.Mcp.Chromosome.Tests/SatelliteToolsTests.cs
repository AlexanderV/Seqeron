using System.Text.Json;
using ModelContextProtocol;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for the depth, telomere, centromere and alpha-satellite tools of ChromosomeAnalyzer. Expected values are those of the
/// unit tests of the canonical methods (Ginkgo, tools/review/oracles/B19) or follow from the constructed sequence.
/// </summary>
[TestFixture]
public class SatelliteToolsTests
{
    private const string CenpBBox = "TTTCGTTGGAAGCGGGA";

    private static readonly Dictionary<char, string> Classes = new()
    {
        ['A'] = "W1", ['B'] = "W2", ['C'] = "W3", ['D'] = "W4", ['E'] = "W5",
    };

    private static string Rep(string unit, int n) => string.Concat(Enumerable.Repeat(unit, n));

    private static string Consensus(string name) =>
        ChromosomeAnalyzer.LoadSuprachromosomalFamilyReference().Single(m => m.Name == name).Sequence;

    private static string Array(string letters) => string.Concat(letters.Select(c => Consensus(Classes[c])));

    /// <summary>The bundled monomers as a client passes them. <see cref="Array"/> starts where they start, not at the default cut.</summary>
    private static List<AlphaSatelliteReferenceInput> LibraryReference() => ChromosomeAnalyzer.LoadSuprachromosomalFamilyReference()
        .Select(m => new AlphaSatelliteReferenceInput(m.Name, m.Sequence, m.BoxType.ToString(), m.Family.ToString())).ToList();

    private static string Random(int length, int seed)
    {
        var random = new Random(seed);
        return string.Concat(Enumerable.Range(0, length).Select(_ => "ACGT"[random.Next(4)]));
    }

    /// <summary>What a client receives.</summary>
    private static string Json<T>(T result) => JsonSerializer.Serialize(result, McpJsonUtilities.DefaultOptions);

    [Test]
    public void EstimatePloidyFromSegmentedDepth_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.EstimatePloidyFromSegmentedDepth(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimatePloidyFromSegmentedDepth([0, 0]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimatePloidyFromSegmentedDepth([1, 1.5], priorPloidy: 9));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.EstimatePloidyFromSegmentedDepth([1, 1.5], step: 0));
    }

    [Test]
    public void EstimatePloidyFromSegmentedDepth_Binding_InvokesSuccessfully()
    {
        double[] depths = [.. Enumerable.Repeat(1.0, 60), .. Enumerable.Repeat(1.5, 20), .. Enumerable.Repeat(0.5, 20)];

        var diploid = ChromosomeTools.EstimatePloidyFromSegmentedDepth(depths);
        var tetraploid = ChromosomeTools.EstimatePloidyFromSegmentedDepth(depths, priorPloidy: 4.1);

        Assert.That((diploid.Ploidy, tetraploid.Ploidy), Is.EqualTo((2.0, 4.0)).Within(1e-12));
        Assert.That(diploid.CopyNumbers.Distinct(), Is.EqualTo(new[] { 2, 3, 1 }));
        Assert.That(tetraploid.CopyNumbers.Distinct(), Is.EqualTo(new[] { 4, 6, 2 }));
    }

    [Test]
    public void CalculateBinGcContent_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.CalculateBinGcContent(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.CalculateBinGcContent(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.CalculateBinGcContent("ACGT", 0));
    }

    [Test]
    public void CalculateBinGcContent_Binding_InvokesSuccessfully()
    {
        var result = ChromosomeTools.CalculateBinGcContent("GCATggccNNNNNGNNAC", 4);

        Assert.That(result.GcContent, Is.EqualTo(new[] { 0.5, 1.0, double.NaN, 1.0, 0.5 }));
        Assert.That(Json(result), Is.EqualTo("""{"gcContent":[0.5,1,"NaN",1,0.5]}"""));
    }

    [Test]
    public void FindInterstitialTelomericRepeats_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindInterstitialTelomericRepeats(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindInterstitialTelomericRepeats("ACGT", "TTANGG"));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindInterstitialTelomericRepeats("ACGT", minRepeats: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindInterstitialTelomericRepeats("ACGT", penalty: 0));
    }

    [Test]
    public void FindInterstitialTelomericRepeats_Binding_InvokesSuccessfully()
    {
        string sequence = new string('C', 80) + Rep("TTAGGG", 4) + new string('C', 50) + Rep("CCCTAA", 5) + new string('G', 90);

        var items = ChromosomeTools.FindInterstitialTelomericRepeats(sequence).Items;
        Assert.That(items.Select(i => (i.Strand, i.RepeatCount)), Is.EqualTo(new[] { ('+', 4), ('-', 5) }));
        Assert.That(ChromosomeTools.FindInterstitialTelomericRepeats(sequence, minRepeats: 5).Items, Has.Count.EqualTo(1));

        // Two units, one variant, two units: with the variant the array is pure.
        string variant = new string('C', 60) + "TTAGGGTTAGGGTCAGGGTTAGGGTTAGGG" + new string('C', 60);
        Assert.That(ChromosomeTools.FindInterstitialTelomericRepeats(variant).Items.Single().Purity, Is.LessThan(1));
        Assert.That(ChromosomeTools.FindInterstitialTelomericRepeats(variant, variantRepeats: ["TCAGGG"]).Items.Single().Purity, Is.EqualTo(1));
    }

    [Test]
    public void FindCentromereCandidates_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindCentromereCandidates(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCentromereCandidates([new("1", "ACGT")], minPeriod: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCentromereCandidates([new("1", "ACGT")], maxPeriod: 99));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCentromereCandidates([new("1", "ACGT")], minMonomerIdentity: 1.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCentromereCandidates([new("1", "ACGT")], maxPeriodDifference: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCentromereCandidates([new("1", "ACGT")], maxGap: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCentromereCandidates([new("1", "ACGT")], minRegionLength: 0));
    }

    [Test]
    public void FindCentromereCandidates_Binding_InvokesSuccessfully()
    {
        // chr1 has a private satellite that is larger than its share of the common one.
        string common = Rep(Random(171, 10), 35), own = Rep(Random(150, 11), 53);
        NamedSequence chr1 = new("chr1", Random(4000, 1) + own + Random(4000, 2) + common);
        NamedSequence chr2 = new("chr2", Random(4000, 3) + common + Random(4000, 4));

        var alone = ChromosomeTools.FindCentromereCandidates([chr1], maxGap: 1000, minRegionLength: 3000).Items;
        var genome = ChromosomeTools.FindCentromereCandidates([chr1, chr2], maxGap: 1000, minRegionLength: 3000).Items;

        Assert.That(alone.Select(c => c.Monomer.Length), Is.EqualTo(new[] { 150, 171 }));
        Assert.That(genome.Select(c => c.Monomer.Length), Is.EqualTo(new[] { 171, 171, 150 }));
        Assert.That(genome.Take(2).Select(c => c.Chromosome), Is.EquivalentTo(new[] { "chr1", "chr2" }));
        Assert.That(ChromosomeTools.FindCentromereCandidates([chr1, chr2]).Items, Is.Empty, "default minimum 100 kb");
    }

    [Test]
    public void DetectAlphaSatellite_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DetectAlphaSatellite(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DetectAlphaSatellite(null!));
    }

    [Test]
    public void DetectAlphaSatellite_Binding_InvokesSuccessfully()
    {
        var array = ChromosomeTools.DetectAlphaSatellite(Array("ABCDEABCDE"));
        Assert.That((array.IsAlphaSatellite, array.MonomerCount, array.MonomerCoverage, array.MeanMonomerIdentity), Is.EqualTo((true, 10, 1.0, 100.0)));

        var none = ChromosomeTools.DetectAlphaSatellite(new string('A', 400));
        Assert.That((none.IsAlphaSatellite, none.MonomerCount), Is.EqualTo((false, 0)));
        Assert.That(Json(none), Does.Contain("\"meanMonomerIdentity\":\"NaN\""));
    }

    [Test]
    public void FindCenpBBoxes_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindCenpBBoxes(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindCenpBBoxes(null!));
    }

    [Test]
    public void FindCenpBBoxes_Binding_InvokesSuccessfully()
    {
        var result = ChromosomeTools.FindCenpBBoxes("AAA" + CenpBBox + "CCCCC" + "TCCCGCTTCCAACGAAA");

        Assert.That(result.Forward, Is.EqualTo(new[] { 3 }));
        Assert.That(result.Reverse, Is.EqualTo(new[] { 25 }));
    }

    [Test]
    public void DecomposeAlphaSatellite_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DecomposeAlphaSatellite(""));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.DecomposeAlphaSatellite("ACGT", 101));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DecomposeAlphaSatellite("ACGT", reference: []));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DecomposeAlphaSatellite("ACGT", reference: [new("X", "ACGTT", "C")]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DecomposeAlphaSatellite("ACGT", reference: [new("X", "ACGTT", "A", "1")]));
    }

    [Test]
    public void DecomposeAlphaSatellite_Binding_InvokesSuccessfully()
    {
        string w1 = Consensus("W1"), w2 = Consensus("W2");
        var items = ChromosomeTools.DecomposeAlphaSatellite(w1 + w2).Items;
        Assert.That(items.Select(m => (m.Reference, m.Start, m.End, m.Identity, m.IsReverseStrand)), Is.EqualTo(new[]
        {
            ("W1", 0, w1.Length, 100.0, false), ("W2", w1.Length, w1.Length + w2.Length, 100.0, false)
        }));
        Assert.That(items.Select(m => m.Family), Is.All.EqualTo("Sf3"));

        // A custom monomer: one copy per strand.
        var custom = ChromosomeTools.DecomposeAlphaSatellite("AACGTACGTT", 0, [new("X", "ACGTT", "a", "sf2")]).Items;
        Assert.That(custom.Select(m => (m.Reference, m.Start, m.End, m.IsReverseStrand, m.BoxType, m.Family)),
            Is.EqualTo(new[] { ("X", 0, 5, true, "A", "Sf2"), ("X", 5, 10, false, "A", "Sf2") }));
    }

    [Test]
    public void DetectHigherOrderRepeat_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DetectHigherOrderRepeat(""));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.DetectHigherOrderRepeat("ACGT", 0));
    }

    [Test]
    public void DetectHigherOrderRepeat_Binding_InvokesSuccessfully()
    {
        var result = ChromosomeTools.DetectHigherOrderRepeat(Array("ABCDEABCDEABCDE"));
        Assert.That((result.HasHigherOrderStructure, result.MonomersPerUnit, result.MonomerCount, result.MeanInterHorIdentity),
            Is.EqualTo((true, 5, 15, 100.0)));

        var none = ChromosomeTools.DetectHigherOrderRepeat("ACGT");
        Assert.That(none.HasHigherOrderStructure, Is.False);
        Assert.That(Json(none), Does.Contain("\"meanInterHorIdentity\":\"NaN\""));
    }

    [Test]
    public void AnnotateHigherOrderRepeats_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnnotateHigherOrderRepeats(""));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AnnotateHigherOrderRepeats("ACGT", 100));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AnnotateHigherOrderRepeats("ACGT", maxUnitMonomers: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnnotateHigherOrderRepeats("ACGT", reference: []));
    }

    [Test]
    public void AnnotateHigherOrderRepeats_Binding_InvokesSuccessfully()
    {
        // ABCDE x 6 with BC doubled or tripled in two units (equations 2-4 of Gao et al. 2023: 30/36).
        var result = ChromosomeTools.AnnotateHigherOrderRepeats(Array("ABCDEABCDEABCBCDEABCDEABCBCBCDEABCDE"), reference: LibraryReference());

        Assert.That(result.Monomers, Has.Count.EqualTo(36));
        Assert.That(result.MonomerTypes, Has.Count.EqualTo(36));
        Assert.That(result.Repeats[0].Unit, Is.EqualTo(result.MonomerTypes.Take(5)));
        Assert.That((result.Repeats[0].RepeatCount, result.Repeats[0].Coverage), Is.EqualTo((6, 1.0)));
        Assert.That(result.Repeats[0].Score, Is.EqualTo(30.0 / 36).Within(1e-12));

        Assert.That(ChromosomeTools.AnnotateHigherOrderRepeats(Array("ABCDEABCDE"), 97.25).TypeSimilarityPercent, Is.EqualTo(97.25));
        Assert.That(Json(ChromosomeTools.AnnotateHigherOrderRepeats("ACGT")),
            Is.EqualTo("""{"monomers":[],"monomerTypes":[],"typeSimilarityPercent":"NaN","repeats":[]}"""));
    }

    [Test]
    public void FindHigherOrderRepeatCopies_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindHigherOrderRepeatCopies(null!, [1], [1]));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindHigherOrderRepeatCopies([new(0, 1)], null!, [1]));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindHigherOrderRepeatCopies([new(0, 1)], [1], null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindHigherOrderRepeatCopies([new(0, 1)], [1, 2], [1]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindHigherOrderRepeatCopies([new(0, 1)], [1], []));
    }

    [Test]
    public void FindHigherOrderRepeatCopies_Binding_InvokesSuccessfully()
    {
        var annotation = ChromosomeTools.AnnotateHigherOrderRepeats(Array("ABCDEABCDEABCBCDEABCDE"), reference: LibraryReference());

        var copies = ChromosomeTools.FindHigherOrderRepeatCopies(
            annotation.Monomers.Select(m => new MonomerSpan(m.Start, m.End)).ToList(),
            annotation.MonomerTypes, annotation.Repeats[0].CanonicalUnit).Items;

        Assert.That(copies.Select(c => string.Join(" ", c.UnitPositions)),
            Is.EqualTo(new[] { "1 2 3 4 5", "1 2 3 4 5", "1 2 3 2 3 4 5", "1 2 3 4 5" }));
        Assert.That(copies.Select(c => c.IsCanonical), Is.EqualTo(new[] { true, true, false, true }));
        Assert.That((copies[0].Start, copies[^1].End), Is.EqualTo((0, annotation.Monomers[^1].End)));
    }

    [Test]
    public void AssignSuprachromosomalFamily_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssignSuprachromosomalFamily(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AssignSuprachromosomalFamily("ACGT", []));
    }

    [Test]
    public void AssignSuprachromosomalFamily_Binding_InvokesSuccessfully()
    {
        var result = ChromosomeTools.AssignSuprachromosomalFamily(Array("ABCDEABCDE"));
        Assert.That((result.IsAlphaSatellite, result.Family, result.FamilySupport, result.MonomersPerUnit), Is.EqualTo((true, "Sf3", 1.0, 5)));
        Assert.That(result.BoxTypePattern, Has.Count.EqualTo(5).And.All.AnyOf("A", "B"));

        var none = ChromosomeTools.AssignSuprachromosomalFamily("ACGT");
        Assert.That((none.IsAlphaSatellite, none.BestReferenceName), Is.EqualTo((false, (string?)null)));
        Assert.That(Json(none), Does.Contain("\"familySupport\":\"NaN\""));
    }
}
