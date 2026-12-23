// B09 WP112h2 (answer to B10-to-B09-requests item 8, "Chromosome/ChromosomeAnalyzer.cs folds, 10 sites"): char/string ToUpperInvariant on sequence text was replaced by
// SequenceCase.ToUpperAscii at the ten sites of ChromosomeAnalyzer.cs (AnalyzeTelomeres x2, AnalyzeCentromere, DetectAlphaSatellite, FindCenpBBoxes, DetectHigherOrderRepeat,
// the reference loader, AssignSuprachromosomalFamily, PredictGBands, FindHeterochromatinRegions). Under the invariant culture U+017F 'ſ' upper-cases to 'S' (and the
// Latin-1 / Kelvin-sign letters change under other folds); the ASCII fold never leaves the ASCII range. None of the ten sites tells 'S' from any other non-ACGT / non-N letter,
// so the old fold was not observable in a result; these tests pin the contract the replacement must keep: ASCII lower case still folds, and a non-ASCII letter is exactly as
// inert as the ASCII letter 'X' (same result as 'X' at the same positions).

using Seqeron.Genomics.Chromosome;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class ChromosomeAnalyzer_NonAsciiFold_WP112h2_Tests
{
    private static string Random(int seed, int length)
    {
        var rng = new System.Random(seed);
        return new string(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Replace(string s, char with, int every)
    {
        var c = s.ToCharArray();
        for (int i = every; i < c.Length; i += every)
            if (c[i] is 'A' or 'C' or 'G' or 'T')
                c[i] = with;
        return new string(c);
    }

    private static readonly char[] NonAscii = ['\u017F', '\u0131', '\u212A', '\u0416'];

    private static string Telomeres() => string.Concat(Enumerable.Repeat("TTAGGG", 200)) + Random(1, 3000) + string.Concat(Enumerable.Repeat("CCCTAA", 200));
    private static string Satellite() => Random(2, 700) + string.Concat(Enumerable.Repeat(ChromosomeAnalyzer.AlphaSatelliteConsensus, 40)) + Random(3, 700);
    private static string Monomers() { string a = Random(4, 171), b = Random(5, 171), c = Random(6, 171); return string.Concat(Enumerable.Repeat(a + b + c, 4)); }

    private static IEnumerable<TestCaseData> Sites()
    {
        yield return new TestCaseData("AnalyzeTelomeres", (Func<string, object>)(s => ChromosomeAnalyzer.AnalyzeTelomeres("c", s, "TTAGGG", 1500, 100)), Telomeres());
        yield return new TestCaseData("AnalyzeCentromere", (Func<string, object>)(s => ChromosomeAnalyzer.AnalyzeCentromere("c", s, 400, 0.3)), Satellite());
        yield return new TestCaseData("DetectAlphaSatellite", (Func<string, object>)(s => ChromosomeAnalyzer.DetectAlphaSatellite(s)), Monomers());
        yield return new TestCaseData("FindCenpBBoxes", (Func<string, object>)(s => ChromosomeAnalyzer.FindCenpBBoxes(s)), Satellite());
        yield return new TestCaseData("DetectHigherOrderRepeat", (Func<string, object>)(s => ChromosomeAnalyzer.DetectHigherOrderRepeat(s)), Monomers());
        yield return new TestCaseData("AssignSuprachromosomalFamily", (Func<string, object>)(s => ChromosomeAnalyzer.AssignSuprachromosomalFamily(s)), Monomers());
        yield return new TestCaseData("PredictGBands", (Func<string, object>)(s => ChromosomeAnalyzer.PredictGBands("c", s, 500).ToArray()), Random(7, 3000));
        yield return new TestCaseData("FindHeterochromatinRegions", (Func<string, object>)(s => ChromosomeAnalyzer.FindHeterochromatinRegions(s, minRepeatLength: 400).ToArray()), Satellite());
    }

    [TestCaseSource(nameof(Sites))]
    public void LowerCaseSequence_IsFoldedLikeUpperCase(string name, Func<string, object> run, string sequence)
    {
        Assert.That(run(sequence.ToLowerInvariant()), Is.EqualTo(run(sequence)), name);
    }

    [TestCaseSource(nameof(Sites))]
    public void NonAsciiLetter_IsAsInertAsTheAsciiLetterX(string name, Func<string, object> run, string sequence)
    {
        object reference = run(Replace(sequence, 'X', 37));
        foreach (char c in NonAscii)
            Assert.That(run(Replace(sequence, c, 37)), Is.EqualTo(reference), $"{name}: U+{(int)c:X4}");
    }

    [Test]
    public void TelomereRepeatWithNonAsciiLetter_IsRefusedAsNotAcgt()
    {
        // 'ſ' upper-cased to 'S' before the A/C/G/T check; now it is simply a non-ACGT character: still refused with the same message.
        var ex = Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.AnalyzeTelomeres("c", Telomeres(), "TTAGG\u017F"));
        Assert.That(ex!.ParamName, Is.EqualTo("telomereRepeat"));
        Assert.That(ChromosomeAnalyzer.AnalyzeTelomeres("c", Telomeres(), "ttaggg", 1500, 100),
            Is.EqualTo(ChromosomeAnalyzer.AnalyzeTelomeres("c", Telomeres(), "TTAGGG", 1500, 100)));
    }
}
