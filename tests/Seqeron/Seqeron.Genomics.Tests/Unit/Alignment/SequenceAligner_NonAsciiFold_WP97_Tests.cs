// B09 WP97 F388 (answer to B10-to-B09-requests item 1): char.ToUpperInvariant / ToLowerInvariant on sequence characters in
// Seqeron.Genomics.Alignment were replaced by the canonical ASCII-only SequenceCase.ToUpperAscii / ToLowerAscii (same defect as
// B10 R2-WP2 F273: U+017F 'ſ' upper-cases to 'S' and U+212A KELVIN SIGN lower-cases to 'k' under the invariant culture, so a
// non-ASCII look-alike silently matched S / K). One test (or one table row) per API family that owns a replaced site; the
// expectation is always "the look-alike behaves like any other unknown residue (control '#'), never like S / K".

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAligner_NonAsciiFold_WP97_Tests
{
    private const char LongS = '\u017F';

    // Flanks make the central column part of every optimal alignment (local, semi-global and banded included):
    // 10 matches on each side outweigh the -1 mismatch (SimpleDna +1/-1, gaps -2/-1).
    private const string Left = "ACGTACGTAC";
    private const string Right = "GTACGTACGT";

    private static string Probe(char middle) => Left + middle + Right;

    private static readonly (string Name, Func<string, string, double> Score)[] Aligners =
    [
        ("GlobalAlign", (a, b) => SequenceAligner.GlobalAlign(a, b).Score),
        ("GlobalAlignAffine", (a, b) => SequenceAligner.GlobalAlignAffine(a, b).Score),
        ("LocalAlign", (a, b) => SequenceAligner.LocalAlign(a, b).Score),
        ("LocalAlignAffine", (a, b) => SequenceAligner.LocalAlignAffine(a, b).Score),
        ("SemiGlobalAlign", (a, b) => SequenceAligner.SemiGlobalAlign(a, b).Score),
        ("SemiGlobalAlignAffine", (a, b) => SequenceAligner.SemiGlobalAlignAffine(a, b).Score),
        ("GlobalAlignLinearSpace", (a, b) => SequenceAligner.GlobalAlignLinearSpace(a, b).Score),
        ("GlobalAlignAffineLinearSpace", (a, b) => SequenceAligner.GlobalAlignAffineLinearSpace(a, b).Score),
        ("LocalAlignLinearSpace", (a, b) => SequenceAligner.LocalAlignLinearSpace(a, b).Score),
        ("LocalAlignAffineLinearSpace", (a, b) => SequenceAligner.LocalAlignAffineLinearSpace(a, b).Score),
        ("SemiGlobalAlignLinearSpace", (a, b) => SequenceAligner.SemiGlobalAlignLinearSpace(a, b).Score),
        ("SemiGlobalAlignAffineLinearSpace", (a, b) => SequenceAligner.SemiGlobalAlignAffineLinearSpace(a, b).Score),
        ("LocalAlignTopN", (a, b) => SequenceAligner.LocalAlignTopN(a, b, null, 1)[0].Score),
        ("LocalAlignAffineTopN", (a, b) => SequenceAligner.LocalAlignAffineTopN(a, b, null, 1)[0].Score),
        ("LocalAlignCoOptimal", (a, b) => SequenceAligner.LocalAlignCoOptimal(a, b, null, 1)[0].Score),
        ("LocalAlignAffineCoOptimal", (a, b) => SequenceAligner.LocalAlignAffineCoOptimal(a, b, null, 1)[0].Score),
        ("LocalAlignTopNLinearSpace", (a, b) => SequenceAligner.LocalAlignTopNLinearSpace(a, b, null, 1)[0].Score),
        ("LocalAlignAffineTopNLinearSpace", (a, b) => SequenceAligner.LocalAlignAffineTopNLinearSpace(a, b, null, 1)[0].Score),
        ("GlobalAlignCoOptimal", (a, b) => SequenceAligner.GlobalAlignCoOptimal(a, b, null, 1)[0].Score),
        ("GlobalAlignAffineCoOptimal", (a, b) => SequenceAligner.GlobalAlignAffineCoOptimal(a, b, null, 1)[0].Score),
        ("SemiGlobalAlignCoOptimal", (a, b) => SequenceAligner.SemiGlobalAlignCoOptimal(a, b, null, EndGaps.Fitting, 1)[0].Score),
        ("SemiGlobalAlignAffineCoOptimal", (a, b) => SequenceAligner.SemiGlobalAlignAffineCoOptimal(a, b, null, EndGaps.Fitting, 1)[0].Score),
        ("GlobalAlignGeneralGap", (a, b) => SequenceAligner.GlobalAlignGeneralGap(a, b, k => -2 - k).Score),
        ("LocalAlignGeneralGap", (a, b) => SequenceAligner.LocalAlignGeneralGap(a, b, k => -2 - k).Score),
        ("SemiGlobalAlignGeneralGap", (a, b) => SequenceAligner.SemiGlobalAlignGeneralGap(a, b, k => -2 - k).Score),
        ("GlobalAlignDualAffine", (a, b) => SequenceAligner.GlobalAlignDualAffine(a, b, DualAffineScoring.Minimap2).Score),
        ("LocalAlignDualAffine", (a, b) => SequenceAligner.LocalAlignDualAffine(a, b, DualAffineScoring.Minimap2).Score),
        ("GlobalAlignBanded", (a, b) => SequenceAligner.GlobalAlignBanded(a, b, null, 4).Score),
        ("GlobalAlignAffineBanded", (a, b) => SequenceAligner.GlobalAlignAffineBanded(a, b, null, 4).Score),
        ("LocalAlignBanded", (a, b) => SequenceAligner.LocalAlignBanded(a, b, null, -4, 4).Score),
        ("SemiGlobalAlignBanded", (a, b) => SequenceAligner.SemiGlobalAlignBanded(a, b, null, EndGaps.Fitting, -4, 4).Score),
        ("GlobalAlignBandedExact", (a, b) => SequenceAligner.GlobalAlignBandedExact(a, b).Alignment.Score),
    ];

    private static IEnumerable<TestCaseData> AlignerCases() =>
        Aligners.Select(x => new TestCaseData(x.Name).SetName($"LongS_IsAnUnknownResidue_{x.Name}"));

    // The probe pair differs in exactly one column; with 'S' in the first sequence it is an identity, with the non-ASCII 'ſ' or the
    // control '#' it is a mismatch. The old fold turned 'ſ' into 'S' and scored the identity.
    [TestCaseSource(nameof(AlignerCases))]
    public void LongS_IsAnUnknownResidue(string name)
    {
        var score = Aligners.Single(x => x.Name == name).Score;
        double identity = score(Probe('S'), Probe('S'));
        double control = score(Probe('#'), Probe('S'));
        double longS = score(Probe(LongS), Probe('S'));

        Assert.Multiple(() =>
        {
            Assert.That(control, Is.LessThan(identity), "the control column is a mismatch");
            Assert.That(longS, Is.EqualTo(control), "old fold: 'ſ' -> 'S' -> identity");
            Assert.That(score(Probe('s'), Probe('S')), Is.EqualTo(identity), "ASCII case is still folded");
        });
    }
}
