// B04 reopened R6-WP2 (B04-R1, RepeatFinder part): string.ToUpperInvariant / char.ToLowerInvariant applied to sequence
// characters in RepeatFinder.cs were replaced by the canonical ASCII-only Seqeron.Genomics.Infrastructure.SequenceCase
// .ToUpperAscii / ToLowerAscii. Under the invariant culture (Unicode simple case mapping, UnicodeData.txt) U+017F LATIN SMALL
// LETTER LONG S upper-cases to U+0053 'S' and U+212A KELVIN SIGN lower-cases to U+006B 'k', so a non-ASCII letter silently
// became an ASCII symbol that may also occur in the input. Nucleotide/IUPAC alphabets are ASCII (IUPAC-IUB 1970,
// NC-IUB 1985); a non-ASCII character is an unknown symbol, exactly like the ASCII placeholder '#', which does not occur
// elsewhere in these inputs. Precedent: R6-WP1 SequenceComplexity_NonAsciiFold_R6WP1_Tests (B04.md F66) and
// B10 SequenceAssembler_NonAsciiFold_R2WP2_Tests (F273).
// Pattern: every test runs the method on an input containing 'ſ' (or 'K') next to the ASCII letter it used to fold to, and
// on the same input with '#' in its place; the outputs must agree once the symbol is mapped back ('ſ'/'K' -> '#').
// Explicit expected values (soft masks, MISA interruption, TRF region text, Bernoulli counts) come from an independent
// Python computation from the definitions (exact code points), see B04.md F67.
// One test per sequence-fold site of RepeatFinder.cs (line numbers at the R6-WP2 head).

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RepeatFinder_NonAsciiFold_R6WP2_Tests
{
    private const char LongS = '\u017F';   // U+017F, invariant upper-case 'S'
    private const char Kelvin = '\u212A';  // U+212A, invariant lower-case 'k'
    private const char Hash = '#';
    private const char Caret = '^'; // placeholder for the HTML pages, which contain '#' themselves

    // Microsatellite input: a GA run, then S?S?S?S? (old fold: SSSSSSSS, a mononucleotide-like run of S), then a T run.
    private static string MicroInput(char x) => "GAGAGAGAGAGA" + Interleave("S", x, 6) + "TTTTTTTTTTTT";

    private static string Interleave(string a, char b, int times) =>
        string.Concat(Enumerable.Repeat(a + b, times));

    private static string Show<T>(IEnumerable<T> items) =>
        string.Join("\n", items.Select(i => i?.ToString())).Replace(LongS, Hash).Replace(Kelvin, Hash);

    private static string Back(string s) => s.Replace(LongS, Hash).Replace(Kelvin, Hash);

    // ---------------------------------------------------------------- microsatellites (MISA / Krait)

    // :98 FindMicrosatellites(string, minUnit, maxUnit, minRepeats)
    [Test]
    public void FindMicrosatellites_Uniform_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindMicrosatellites(MicroInput(LongS), 1, 6, 3)),
            Is.EqualTo(Show(RepeatFinder.FindMicrosatellites(MicroInput(Hash), 1, 6, 3))));

    // :121 FindMicrosatellites(string, minUnit, maxUnit, minRepeats, CancellationToken, progress)
    [Test]
    public void FindMicrosatellites_UniformCancellable_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindMicrosatellites(MicroInput(LongS), 1, 6, 3, CancellationToken.None)),
            Is.EqualTo(Show(RepeatFinder.FindMicrosatellites(MicroInput(Hash), 1, 6, 3, CancellationToken.None))));

    // :253 FindMicrosatellites(string, minRepeatsByUnitLength)
    [Test]
    public void FindMicrosatellites_Map_LongSLikePlaceholder()
    {
        var map = new Dictionary<int, int> { [1] = 3, [2] = 3 };
        Assert.That(Show(RepeatFinder.FindMicrosatellites(MicroInput(LongS), map)),
            Is.EqualTo(Show(RepeatFinder.FindMicrosatellites(MicroInput(Hash), map))));
    }

    // :303 FindMicrosatellites(string, minRepeatsByUnitLength, scanMode)
    [TestCase(MicrosatelliteScanMode.MaximalRuns)]
    [TestCase(MicrosatelliteScanMode.MisaRegex)]
    public void FindMicrosatellites_MapScanMode_LongSLikePlaceholder(MicrosatelliteScanMode mode)
    {
        var map = new Dictionary<int, int> { [1] = 3, [2] = 3 };
        Assert.That(Show(RepeatFinder.FindMicrosatellites(MicroInput(LongS), map, mode)),
            Is.EqualTo(Show(RepeatFinder.FindMicrosatellites(MicroInput(Hash), map, mode))));
    }

    // :745 AssembleCompoundsCore interruption = misa.pl `lc substr(...)` of the gap: the Kelvin sign stays U+212A
    // (old: 'k'); ASCII bases are lower-cased. Oracle: ASCII lower of "T" + K + "T" = "t" + K + "t".
    [Test]
    public void CompoundMicrosatellites_Interruption_KelvinSignIsNotLowerCasedToK()
    {
        static string Input(char x) => "ACACACACACAC" + "T" + x + "T" + "AGAGAGAGAGAG";
        var got = RepeatFinder.FindCompoundMicrosatellites(Input(Kelvin), 6, 10);
        var hash = RepeatFinder.FindCompoundMicrosatellites(Input(Hash), 6, 10);
        Assert.Multiple(() =>
        {
            Assert.That(hash, Has.Count.EqualTo(1));
            Assert.That(hash[0].Interruptions, Is.EqualTo(new[] { "t#t" }));
            Assert.That(hash[0].Notation, Is.EqualTo("(AC)6t#t(AG)6"));
            Assert.That(got, Has.Count.EqualTo(1));
            Assert.That(got[0].Interruptions, Is.EqualTo(new[] { "t" + Kelvin + "t" }));
            Assert.That(got[0].Notation, Is.EqualTo("(AC)6t" + Kelvin + "t(AG)6"));
        });
    }

    // :770 AssembleCompoundsCore component notation "(unit)count": the unit is upper-cased ASCII-only; a caller-supplied
    // unit "aſ" prints as "Aſ" (old: "AS"), like "a#" prints as "A#".
    [Test]
    public void AssembleCompoundMicrosatellites_UnitNotation_LongSIsNotUpperCasedToS()
    {
        const string seq = "ACACACGTGTGT";
        static IReadOnlyList<CompoundMicrosatelliteResult> Run(char x) => RepeatFinder.AssembleCompoundMicrosatellites(seq,
        [
            new MicrosatelliteResult(0, "a" + x, 3, 6, RepeatType.Dinucleotide),
            new MicrosatelliteResult(6, "gt", 3, 6, RepeatType.Dinucleotide),
        ], 10);
        Assert.Multiple(() =>
        {
            Assert.That(Run(Hash)[0].Notation, Is.EqualTo("(A#)3(GT)3"));
            Assert.That(Run(LongS)[0].Notation, Is.EqualTo("(A" + LongS + ")3(GT)3"));
        });
    }

    // :886 NormalizeMotif: the motif is validated as A/C/G/T first, so 'ſ' is rejected like '#' (passed before the fix).
    [Test]
    public void CanonicalMotif_LongSIsRejectedLikePlaceholder()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => RepeatFinder.GetCanonicalMotifClass("A#"));
            Assert.Throws<ArgumentException>(() => RepeatFinder.GetCanonicalMotifClass("A" + LongS));
            Assert.That(RepeatFinder.GetCanonicalMotifClass("ga"), Is.EqualTo(RepeatFinder.GetCanonicalMotifClass("GA")));
        });
    }

    // ---------------------------------------------------------------- TRF (approximate tandem repeats)

    // A 5-copy ACGSTTGC tract (ACGT runs of 7 seed the k = 4 tuples) whose 3rd copy reads ACGſTTGC (old fold: five
    // identical copies), flanked by unique sequence. TRF scores non-ACGT as a mismatch but prints and compares the symbols.
    private static string TrfInput(char x) =>
        "TTGACCTAGG" + "ACGSTTGCACGSTTGCACG" + x + "TTGCACGSTTGCACGSTTGC" + "CATTGGACTT";

    // :1041 FindApproximateTandemRepeats(string, minPeriod, maxPeriod, minScore)
    [Test]
    public void ApproximateTandemRepeats_Legacy_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindApproximateTandemRepeats(TrfInput(LongS), 1, 10, 20)),
            Is.EqualTo(Show(RepeatFinder.FindApproximateTandemRepeats(TrfInput(Hash), 1, 10, 20))));

    // :1076 FindApproximateTandemRepeats(string, TandemRepeatsFinderParameters, minPeriod)
    [Test]
    public void ApproximateTandemRepeats_Parameters_LongSLikePlaceholder()
    {
        var p = TandemRepeatsFinderParameters.Recommended with { MinScore = 20 };
        Assert.That(Show(RepeatFinder.FindApproximateTandemRepeats(TrfInput(LongS), p)),
            Is.EqualTo(Show(RepeatFinder.FindApproximateTandemRepeats(TrfInput(Hash), p))));
    }

    // :1099 FindApproximateTandemRepeats(string, parameters, out outputCount, minPeriod)
    [Test]
    public void ApproximateTandemRepeats_OutputCount_LongSLikePlaceholder()
    {
        var p = TandemRepeatsFinderParameters.Recommended with { MinScore = 20 };
        var got = RepeatFinder.FindApproximateTandemRepeats(TrfInput(LongS), p, out int gotCount);
        var hash = RepeatFinder.FindApproximateTandemRepeats(TrfInput(Hash), p, out int hashCount);
        Assert.Multiple(() =>
        {
            Assert.That(Show(got), Is.EqualTo(Show(hash)));
            Assert.That(gotCount, Is.EqualTo(hashCount));
        });
    }

    // A perfect ACGT repeat detected on ASCII input, used to drive the masking and formatting sites with a sequence of the
    // same length that carries a non-ASCII letter inside (or beside) the repeat.
    private const string PureRepeat = "TTGACCTAGG" + "ACGTACGTACGTACGTACGTACGTACGT" + "CATTGGACTT";
    private static readonly TandemRepeatsFinderParameters TrfParams = TandemRepeatsFinderParameters.Recommended with { MinScore = 20 };

    private static ApproximateTandemRepeatResult OnlyRepeat()
    {
        var found = RepeatFinder.FindApproximateTandemRepeats(PureRepeat, TrfParams).ToList();
        Assert.That(found, Has.Count.EqualTo(1));
        return found[0];
    }

    private static string WithAt(string s, int index, char c) => s[..index] + c + s[(index + 1)..];

    // :1152 MaskApproximateTandemRepeats soft mask: ASCII letters inside the repeat are lower-cased, the Kelvin sign stays
    // U+212A (old: 'k'). Oracle: ASCII lower over [Start, Start + SpanLength).
    [Test]
    public void MaskApproximateTandemRepeats_SoftMask_KelvinSignIsNotLowerCasedToK()
    {
        var r = OnlyRepeat();
        int i = r.Start + 5;
        string got = RepeatFinder.MaskApproximateTandemRepeats(WithAt(PureRepeat, i, Kelvin), [r], softMask: true);
        string hash = RepeatFinder.MaskApproximateTandemRepeats(WithAt(PureRepeat, i, Hash), [r], softMask: true);
        string expected = PureRepeat[..r.Start] + PureRepeat.Substring(r.Start, r.SpanLength).ToLowerInvariant()
            + PureRepeat[(r.Start + r.SpanLength)..];
        Assert.Multiple(() =>
        {
            Assert.That(hash, Is.EqualTo(WithAt(expected, i, Hash)));
            Assert.That(got, Is.EqualTo(WithAt(expected, i, Kelvin)));
        });
    }

    // :1230 FormatTrfDatLines: the repeat text (and -ngs flanks) is printed upper-cased ASCII-only; 'ſ' stays 'ſ' (old: 'S').
    [TestCase(TrfDatLayout.Dat)]
    [TestCase(TrfDatLayout.Ngs)]
    public void FormatTrfDatLines_LongSIsPrintedVerbatim(TrfDatLayout layout)
    {
        var r = OnlyRepeat();
        int inside = r.Start + 5, flank = r.Start - 3;
        string got = RepeatFinder.FormatTrfDatLines(WithAt(WithAt(PureRepeat, inside, LongS), flank, LongS), [r], "s", TrfParams, layout);
        string hash = RepeatFinder.FormatTrfDatLines(WithAt(WithAt(PureRepeat, inside, Hash), flank, Hash), [r], "s", TrfParams, layout);
        string region = WithAt(PureRepeat, inside, LongS).Substring(r.Start, r.SpanLength);
        Assert.Multiple(() =>
        {
            Assert.That(got, Is.EqualTo(hash.Replace(Hash, LongS)));
            Assert.That(got, Does.Contain(" " + region));
        });
    }

    // :1492 FormatTrfAlignmentPages: the left flank printed before the alignment comes from the ASCII-upper-cased sequence;
    // 'ſ' stays 'ſ' (old: 'S').
    [Test]
    public void FormatTrfAlignmentPages_FlankLongSIsPrintedVerbatim()
    {
        var r = OnlyRepeat();
        int flank = r.Start - 3;
        string got = RepeatFinder.FormatTrfAlignmentPages(WithAt(PureRepeat, flank, LongS), [r], "s", TrfParams, "s.fa")[0].Html;
        string hash = RepeatFinder.FormatTrfAlignmentPages(WithAt(PureRepeat, flank, Caret), [r], "s", TrfParams, "s.fa")[0].Html;
        Assert.Multiple(() =>
        {
            Assert.That(hash, Does.Contain(Caret.ToString()));
            Assert.That(got, Is.EqualTo(hash.Replace(Caret, LongS)));
        });
    }

    // :1564 AppendTrfAlignment: the aligned sequence row is upper-cased ASCII-only; an 'ſ' in it stays 'ſ' (old: 'S').
    [Test]
    public void FormatTrfAlignmentPages_AlignedRowLongSIsPrintedVerbatim()
    {
        var r = OnlyRepeat();
        int col = r.AlignedSequence!.IndexOf('G');
        var withLongS = r with { AlignedSequence = WithAt(r.AlignedSequence, col, LongS), AlignedConsensus = WithAt(r.AlignedConsensus!, col, LongS) };
        var withCaret = r with { AlignedSequence = WithAt(r.AlignedSequence, col, Caret), AlignedConsensus = WithAt(r.AlignedConsensus!, col, Caret) };
        string got = RepeatFinder.FormatTrfAlignmentPages(PureRepeat, [withLongS], "s", TrfParams, "s.fa")[0].Html;
        string hash = RepeatFinder.FormatTrfAlignmentPages(PureRepeat, [withCaret], "s", TrfParams, "s.fa")[0].Html;
        Assert.Multiple(() =>
        {
            Assert.That(hash, Does.Contain(Caret.ToString()));
            Assert.That(got, Is.EqualTo(hash.Replace(Caret, LongS)));
        });
    }

    // :3606 ComputeBernoulliStatistics: adjacent copies are compared symbol by symbol (TRF: "matches, mismatches and indels
    // overall between adjacent copies"). ACGTTGCA x5 whose 2nd copy reads ACGSTGCA and 3rd ACGſTGCA: column 4 compares
    // T|S, S|ſ, ſ|T, T|T. Oracle (gapless copy comparison): 4 pairs x 8 columns = 32 trials, 3 mismatches, 29 matches,
    // PM = 29/32 = 0.90625 (old fold "S|S" matched: 30 matches, PM 0.9375).
    [Test]
    public void BernoulliStatistics_LongSIsDistinctSymbol()
    {
        static string Tract(char x) => "ACGTTGCA" + "ACGSTGCA" + "ACG" + x + "TGCA" + "ACGTTGCA" + "ACGTTGCA";
        var got = RepeatFinder.ComputeBernoulliStatistics(Tract(LongS), 8);
        var hash = RepeatFinder.ComputeBernoulliStatistics(Tract(Hash), 8);
        Assert.Multiple(() =>
        {
            Assert.That(got, Is.EqualTo(hash));
            Assert.That(got.BernoulliTrials, Is.EqualTo(32));
            Assert.That(got.Matches, Is.EqualTo(29));
            Assert.That(got.Mismatches, Is.EqualTo(3));
            Assert.That(got.Indels, Is.EqualTo(0));
            Assert.That(got.MatchProbability, Is.EqualTo(29.0 / 32).Within(1e-15));
            Assert.That(RepeatFinder.ComputeBernoulliStatistics(Tract('s'), 8).Matches, Is.EqualTo(30), "ASCII case still folds");
        });
    }

    // ---------------------------------------------------------------- inverted / direct / degenerate / palindromes

    // Input with a non-ACGT letter inside otherwise repeated/palindromic material: S?S next to S S.
    private static string RepeatInput(char x) =>
        "GAATTCAGS" + x + "TTGCAAGCTT" + "GAATTCAGSC" + x + "TTGCAAGCTTGAATTCAGS" + x + "S";

    // :3749 FindInvertedRepeats(string, ...)
    [Test]
    public void FindInvertedRepeats_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindInvertedRepeats(RepeatInput(LongS), 4, 50, 3)),
            Is.EqualTo(Show(RepeatFinder.FindInvertedRepeats(RepeatInput(Hash), 4, 50, 3))));

    // :4150 FindInvertedRepeatsScored(string, ...)
    [Test]
    public void FindInvertedRepeatsScored_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindInvertedRepeatsScored(RepeatInput(LongS), threshold: 10)),
            Is.EqualTo(Show(RepeatFinder.FindInvertedRepeatsScored(RepeatInput(Hash), threshold: 10))));

    // :4485 FindDirectRepeats(string, ...)
    [Test]
    public void FindDirectRepeats_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindDirectRepeats(RepeatInput(LongS), 4, 50, 1)),
            Is.EqualTo(Show(RepeatFinder.FindDirectRepeats(RepeatInput(Hash), 4, 50, 1))));

    // :4797 FindReverseComplementRepeats(string, ...)
    [Test]
    public void FindReverseComplementRepeats_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindReverseComplementRepeats(RepeatInput(LongS), 4, 50, 1)),
            Is.EqualTo(Show(RepeatFinder.FindReverseComplementRepeats(RepeatInput(Hash), 4, 50, 1))));

    // :4962 FindApproximateDirectRepeats(string, minLength, maxMismatches, maxLength, minSpacing, excludeContained)
    [Test]
    public void FindApproximateDirectRepeats_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindApproximateDirectRepeats(RepeatInput(LongS), 6, 1)),
            Is.EqualTo(Show(RepeatFinder.FindApproximateDirectRepeats(RepeatInput(Hash), 6, 1))));

    // :4995 FindApproximateDirectRepeats(string, ..., reporting, vmatchCompatible)
    [TestCase(DegenerateRepeatReporting.AllMaximal)]
    [TestCase(DegenerateRepeatReporting.BestPerSeed)]
    public void FindApproximateDirectRepeats_Reporting_LongSLikePlaceholder(DegenerateRepeatReporting reporting) =>
        Assert.That(Show(RepeatFinder.FindApproximateDirectRepeats(RepeatInput(LongS), 6, 1, int.MaxValue, 1, false, reporting)),
            Is.EqualTo(Show(RepeatFinder.FindApproximateDirectRepeats(RepeatInput(Hash), 6, 1, int.MaxValue, 1, false, reporting))));

    // :5343 FindDegenerateRepeats(string, minLength, maxDifferences, distance, reverseComplement, maxLength, minSpacing)
    [TestCase(ApproximateRepeatDistance.Edit, false)]
    [TestCase(ApproximateRepeatDistance.Hamming, true)]
    public void FindDegenerateRepeats_LongSLikePlaceholder(ApproximateRepeatDistance distance, bool reverseComplement) =>
        Assert.That(Show(RepeatFinder.FindDegenerateRepeats(RepeatInput(LongS), 6, 1, distance, reverseComplement)),
            Is.EqualTo(Show(RepeatFinder.FindDegenerateRepeats(RepeatInput(Hash), 6, 1, distance, reverseComplement))));

    // :5368 FindDegenerateRepeats(string, ..., reporting, vmatchCompatible)
    [Test]
    public void FindDegenerateRepeats_Reporting_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindDegenerateRepeats(RepeatInput(LongS), 6, 1, ApproximateRepeatDistance.Edit, false,
                int.MaxValue, 1, DegenerateRepeatReporting.BestPerSeed)),
            Is.EqualTo(Show(RepeatFinder.FindDegenerateRepeats(RepeatInput(Hash), 6, 1, ApproximateRepeatDistance.Edit, false,
                int.MaxValue, 1, DegenerateRepeatReporting.BestPerSeed))));

    // :6260 FindSupermaximalRepeats(string, minLength)
    [Test]
    public void FindSupermaximalRepeats_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindSupermaximalRepeats(RepeatInput(LongS), 4)),
            Is.EqualTo(Show(RepeatFinder.FindSupermaximalRepeats(RepeatInput(Hash), 4))));

    // :6495 GetTandemRepeatSummary(string, minRepeatsByUnitLength, scanMode) (and the overloads that delegate to it)
    [TestCase(MicrosatelliteScanMode.MaximalRuns)]
    [TestCase(MicrosatelliteScanMode.MisaRegex)]
    public void GetTandemRepeatSummary_LongSLikePlaceholder(MicrosatelliteScanMode mode)
    {
        var map = new Dictionary<int, int> { [1] = 3, [2] = 3 };
        Assert.Multiple(() =>
        {
            Assert.That(Back(RepeatFinder.GetTandemRepeatSummary(MicroInput(LongS), map, mode).ToString()),
                Is.EqualTo(RepeatFinder.GetTandemRepeatSummary(MicroInput(Hash), map, mode).ToString()));
            Assert.That(Back(RepeatFinder.GetTandemRepeatSummary(MicroInput(LongS), 3).ToString()),
                Is.EqualTo(RepeatFinder.GetTandemRepeatSummary(MicroInput(Hash), 3).ToString()));
        });
    }

    // :6659 FindPalindromes(string, minLength, maxLength)
    [Test]
    public void FindPalindromes_LongSLikePlaceholder() =>
        Assert.That(Show(RepeatFinder.FindPalindromes(RepeatInput(LongS), 4, 12)),
            Is.EqualTo(Show(RepeatFinder.FindPalindromes(RepeatInput(Hash), 4, 12))));
}
