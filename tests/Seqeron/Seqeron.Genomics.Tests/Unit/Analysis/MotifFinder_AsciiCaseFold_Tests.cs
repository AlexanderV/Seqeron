// B05-R3 — MotifFinder / ApproximateMatcher fold sequence text with the canonical ASCII fold
// (Infrastructure SequenceCase.ToUpperAscii) instead of char/string.ToUpperInvariant. For ASCII both are
// identical (locked below for all 128 code units), so every ASCII result is unchanged; the invariant fold
// additionally maps non-ASCII characters onto ASCII letters — in the .NET 10 runtime exactly two of the 65,408
// non-ASCII UTF-16 code units: U+017F 'ſ' → 'S' (upper; an IUPAC code / amino acid) and U+212A Kelvin sign → 'k'
// (lower) — so 'ſ' silently read as S. It is now a distinct, non-matching character.
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class MotifFinder_AsciiCaseFold_Tests
{
    [Test]
    public void AsciiFold_EqualsInvariantFold_ForEveryAsciiCodeUnit()
    {
        Assert.Multiple(() =>
        {
            for (char c = '\0'; c < (char)128; c++)
            {
                Assert.That(SequenceCase.ToUpperAscii(c), Is.EqualTo(char.ToUpperInvariant(c)), $"U+{(int)c:X4}");
                Assert.That(SequenceCase.ToLowerAscii(c), Is.EqualTo(char.ToLowerInvariant(c)), $"U+{(int)c:X4}");
            }
        });
    }

    [Test]
    public void InvariantFold_MapsLongSAndKelvin_OntoAsciiLetters_AsciiFoldDoesNot()
    {
        // The reason for the change: the invariant fold turns these into sequence symbols.
        Assert.Multiple(() =>
        {
            Assert.That(char.ToUpperInvariant('\u017F'), Is.EqualTo('S'));
            Assert.That(char.ToLowerInvariant('\u212A'), Is.EqualTo('k'));
            Assert.That(SequenceCase.ToUpperAscii('\u017F'), Is.EqualTo('\u017F'));
            Assert.That(SequenceCase.ToLowerAscii('\u212A'), Is.EqualTo('\u212A'));
        });
    }

    [Test]
    public void ApproximateMatcher_NonAsciiLookalike_DoesNotMatchAsciiLetter()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ApproximateMatcher.FindWithMismatches("GC\u017FA", "S", 0), Is.Empty);
            Assert.That(ApproximateMatcher.FindWithEdits("GC\u017FA", "CS", 0), Is.Empty);
            Assert.That(ApproximateMatcher.FindBestMatch("\u017F\u017F", "SS")!.Value.Distance, Is.EqualTo(2));
            // ASCII case-insensitivity unchanged.
            Assert.That(ApproximateMatcher.FindWithMismatches("gcsa", "S", 0).Select(m => m.Position), Is.EqualTo(new[] { 2 }));
            Assert.That(ApproximateMatcher.FindWithMismatches("GCSA", "s", 0).Single().MatchedSequence, Is.EqualTo("S"));
        });
    }

    [Test]
    public void FindDegenerateMotif_LongS_IsNotTheIupacCodeS()
    {
        // 'ſ' in the motif used to be accepted as IUPAC S (G/C); it is now an invalid code.
        Assert.Throws<ArgumentException>(() => MotifFinder.FindDegenerateMotif("GCGC", "\u017F", CancellationToken.None).ToList());
        // ASCII lower case still folds.
        Assert.That(MotifFinder.FindDegenerateMotif("agct", "s", CancellationToken.None).Select(m => m.Position),
            Is.EqualTo(new[] { 1, 2 }));
    }

    [Test]
    public void AlphabetPwm_LongS_IsItsOwnSymbol_NonAsciiCaseFoldKept()
    {
        // Before: alphabet "Sſ" was rejected as a duplicate (ſ folded to S). Now two rows;
        // W = log2((count/3) / (1/2)) with no pseudocount.
        var pwm = MotifFinder.CreateAlphabetPwm(new[] { "S", "s", "\u017F" }, "S\u017F");
        Assert.Multiple(() =>
        {
            Assert.That(pwm['S', 0], Is.EqualTo(Math.Log2(4.0 / 3.0)).Within(1e-12));
            Assert.That(pwm['s', 0], Is.EqualTo(Math.Log2(4.0 / 3.0)).Within(1e-12));
            Assert.That(pwm['\u017F', 0], Is.EqualTo(Math.Log2(2.0 / 3.0)).Within(1e-12));
        });

        // Case-insensitivity of genuinely non-ASCII alphabets (invariant fold within non-ASCII) is unchanged.
        var greek = MotifFinder.CreateAlphabetPwm(new[] { "\u03B1", "\u0391", "\u03B2" }, "\u03B1\u03B2");
        Assert.That(greek['\u0391', 0], Is.EqualTo(greek['\u03B1', 0]));
        Assert.That(greek['\u0392', 0], Is.EqualTo(greek['\u03B2', 0]));
    }
}
