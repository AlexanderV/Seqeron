namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Heavy-tier metamorphic relations for the B04 reopened round (docs/Validation/review-2026-09/B04.md F66, F67, F71):
/// every sequence-character case fold in <see cref="SequenceComplexity"/>, <see cref="RepeatFinder"/> and the
/// <see cref="KmerAnalyzer"/> k-mer kernels they use is ASCII-only (<see cref="SequenceCase.ToUpperAscii(string)"/> /
/// <see cref="SequenceCase.ToLowerAscii(string)"/>). Under the invariant culture (Unicode simple case mapping,
/// UnicodeData.txt) U+0130 lower-cases to 'i', U+0131 upper-cases to 'I', U+017F upper-cases to 'S' and U+212A
/// lower-cases to 'k', so the old <c>ToUpperInvariant</c>/<c>ToLowerInvariant</c> folds turned these non-ASCII letters
/// into ASCII sequence symbols. Nucleotide / IUPAC alphabets are ASCII (IUPAC-IUB 1970, NC-IUB 1985): a non-ASCII
/// character is an unknown symbol, exactly like an ASCII placeholder that no alphabet uses.
/// <para>
/// MR-1 (placeholder relabelling): for random strings over ACGT/acgt ∪ S/s/I/i/K/k ∪ {U+0130, U+0131, U+017F, U+212A}, every B04
/// measure on the string equals the measure on the same string with each non-ASCII character replaced by a distinct
/// ASCII placeholder, after the same replacement is applied to the first output. The placeholders '{', '|', '}', '~'
/// (U+007B–U+007E) are above every ASCII letter, and they are assigned in code-point order of the non-ASCII
/// characters, so the relabelling preserves ordinal order (sorting and canonical-rotation choices are unaffected).
/// MR-2 (ASCII case): flipping the case of random ASCII letters in such strings leaves every case-insensitive measure
/// unchanged (the non-ASCII characters are not touched by the ASCII fold, so they keep their identity).
/// </para>
/// Fixed seeds; every relation is exact (string equality of the rendered results, exceptions compared by type).
///
/// Test Units: SEQ-COMPLEX-001, SEQ-COMPLEX-DUST-001, SEQ-COMPLEX-KMER-001, SEQ-COMPLEX-WINDOW-001, SEQ-COMPLEX-LZ-001,
/// REP-STR-001, REP-TANDEM-001, REP-APPROX-001, REP-DIRECT-001, REP-INV-001, REP-PALIN-001.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Complexity")]
public class B04ReopenedMetamorphicTests
{
    private const int Seed = 20261222;

    /// <summary>Non-ASCII letters whose invariant case mapping is an ASCII letter (UnicodeData.txt), in code-point order.</summary>
    internal const string NonAscii = "\u0130\u0131\u017F\u212A";

    /// <summary>Order-preserving ASCII placeholders for <see cref="NonAscii"/> (all above 'z').</summary>
    internal const string Placeholders = "{|}~";

    internal static string ToPlaceholders(string s)
    {
        var chars = s.ToCharArray();
        for (int i = 0; i < chars.Length; i++)
        {
            int j = NonAscii.IndexOf(chars[i]);
            if (j >= 0) chars[i] = Placeholders[j];
        }
        return new string(chars);
    }

    /// <summary>
    /// Random DNA-like text with low-complexity structure (tandem units with point changes, inverted arms, plain runs),
    /// drawn from ACGT / acgt, the ASCII letters S/s, I/i, K/k (the targets of the old invariant folds) and the four
    /// non-ASCII letters.
    /// </summary>
    internal static string Mixed(Random rng, int length)
    {
        const string pool = "ACGTACGTACGTacgtSsIiKk" + NonAscii; // S, I, K: the ASCII letters the old invariant folds aliased
        char Pick() => pool[rng.Next(pool.Length)];
        var sb = new System.Text.StringBuilder(length + 64);
        while (sb.Length < length)
        {
            switch (rng.Next(4))
            {
                case 0:
                    for (int i = rng.Next(3, 30); i > 0; i--) sb.Append(Pick());
                    break;
                case 1:
                {
                    string unit = new(Enumerable.Range(0, rng.Next(1, 7)).Select(_ => Pick()).ToArray());
                    for (int c = rng.Next(3, 12); c > 0; c--)
                        foreach (char ch in unit) sb.Append(rng.Next(20) == 0 ? Pick() : ch);
                    break;
                }
                case 2:
                {
                    string arm = new(Enumerable.Range(0, rng.Next(4, 10)).Select(_ => Pick()).ToArray());
                    sb.Append(arm);
                    for (int i = rng.Next(0, 6); i > 0; i--) sb.Append(Pick());
                    sb.Append(new string(arm.Reverse().Select(Complement).ToArray()));
                    break;
                }
                default:
                    sb.Append(Pick(), rng.Next(4, 16));
                    break;
            }
        }
        return sb.ToString(0, length);
    }

    private static char Complement(char c) => c switch
    {
        'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C',
        'a' => 't', 't' => 'a', 'c' => 'g', 'g' => 'c',
        _ => c,
    };

    /// <summary>Renders a result (scalar, string, sequence or exception) as a culture-independent string.</summary>
    internal static string Render(Func<object?> f)
    {
        object? value;
        try
        {
            value = f();
            if (value is System.Collections.IEnumerable seq and not string)
                value = string.Join("\n", seq.Cast<object?>().Select(RenderItem));
            else
                value = RenderItem(value);
        }
        catch (Exception ex)
        {
            return "EX:" + ex.GetType().Name;
        }
        return (string)value!;
    }

    private static string RenderItem(object? o) => o switch
    {
        null => "null",
        double d => d.ToString("R", System.Globalization.CultureInfo.InvariantCulture),
        System.Collections.DictionaryEntry e => $"{e.Key}={e.Value}",
        System.Collections.IEnumerable inner and not string =>
            "[" + string.Join(",", inner.Cast<object?>().Select(RenderItem)) + "]",
        _ => Convert.ToString(o, System.Globalization.CultureInfo.InvariantCulture) ?? "null",
    };

    private static readonly TandemRepeatsFinderParameters TrfParams =
        TandemRepeatsFinderParameters.Recommended with { MinScore = 20 };

    /// <summary>The B04 measures (and the B06 k-mer kernels they rely on) as named string → rendered-output functions.</summary>
    private static IEnumerable<(string Name, Func<string, string> Run)> Measures(int m, int w, int k, int period)
    {
        yield return ("LC(m,a)", s => Render(() => SequenceComplexity.CalculateLinguisticComplexity(s, m, 10)));
        yield return ("LC(m)", s => Render(() => SequenceComplexity.CalculateLinguisticComplexity(s, m)));
        yield return ("Shannon", s => Render(() => SequenceComplexity.CalculateShannonEntropy(s)));
        yield return ("KmerEntropy", s => Render(() => SequenceComplexity.CalculateKmerEntropy(s, k)));
        yield return ("KmerEntropyMM", s => Render(() =>
            SequenceComplexity.CalculateKmerEntropy(s, k, KmerEntropyCorrection.MillerMadow, normalize: true)));
        yield return ("KmerEntropyG", s => Render(() =>
            SequenceComplexity.CalculateKmerEntropy(s, k, KmerEntropyCorrection.Grassberger)));
        yield return ("Windowed", s => Render(() => SequenceComplexity.CalculateWindowedComplexity(s, w, 3)));
        yield return ("LCR", s => Render(() => SequenceComplexity.FindLowComplexityRegions(s, w, 1.2)));
        yield return ("Bbduk", s => Render(() => SequenceComplexity.FindLowEntropyRegionsBbduk(s, 0.7, w, 3)));
        yield return ("Dust", s => Render(() => SequenceComplexity.CalculateDustScore(s)));
        yield return ("DustW", s => Render(() => SequenceComplexity.CalculateDustScore(s, k)));
        yield return ("Mask", s => Render(() => SequenceComplexity.MaskLowComplexity(s, w, 1.0, 'X')));
        yield return ("SoftMask", s => Render(() => SequenceComplexity.MaskLowComplexity(s, w, 1.0, 'X', 2, softMask: true)));
        yield return ("Intervals", s => Render(() => SequenceComplexity.FindLowComplexityIntervals(s, w, 1.0)));
        yield return ("Dustmasker", s => Render(() =>
            SequenceComplexity.FindLowComplexityIntervals(s, w, 1.0, engine: DustEngine.Dustmasker)));
        yield return ("Longdust", s => Render(() => SequenceComplexity.CalculateLongdustScore(s, 3)));
        yield return ("LongdustRegions", s => Render(() => SequenceComplexity.FindLongdustRegions(s, 3, 40)));
        yield return ("LZ", s => Render(() => SequenceComplexity.CalculateLempelZivComplexity(s)));
        yield return ("LZnorm", s => Render(() => SequenceComplexity.CalculateNormalizedLempelZivComplexity(s)));
        yield return ("Compression", s => Render(() => SequenceComplexity.EstimateCompressionRatio(s)));
        yield return ("Micro", s => Render(() => RepeatFinder.FindMicrosatellites(s, 1, 6, 3)));
        yield return ("MicroMisa", s => Render(() => RepeatFinder.FindMicrosatellites(s,
            new Dictionary<int, int> { [1] = 6, [2] = 3, [3] = 3 }, MicrosatelliteScanMode.MisaRegex)));
        yield return ("Compound", s => Render(() => RepeatFinder.FindCompoundMicrosatellites(s, 3)
            .Select(c => c.Notation + "@" + c.ToString())));
        yield return ("Summary", s => Render(() => RepeatFinder.GetTandemRepeatSummary(s, 3)));
        yield return ("Trf", s => Render(() => RepeatFinder.FindApproximateTandemRepeats(s, 1, 6, 20)));
        yield return ("TrfParams", s => Render(() => RepeatFinder.FindApproximateTandemRepeats(s, TrfParams)));
        yield return ("TrfMask", s => Render(() => RepeatFinder.MaskApproximateTandemRepeats(s, TrfParams, softMask: true)));
        yield return ("Bernoulli", s => Render(() =>
            RepeatFinder.ComputeBernoulliStatistics(s.Substring(0, Math.Min(s.Length, 6 * period)), period)));
        yield return ("Inverted", s => Render(() => RepeatFinder.FindInvertedRepeats(s, 4, 30, 3)));
        yield return ("InvertedScored", s => Render(() => RepeatFinder.FindInvertedRepeatsScored(s, threshold: 10)));
        yield return ("Direct", s => Render(() => RepeatFinder.FindDirectRepeats(s, 4, 40, 1)));
        yield return ("RevComp", s => Render(() => RepeatFinder.FindReverseComplementRepeats(s, 4, 40, 1)));
        yield return ("ApproxDirect", s => Render(() => RepeatFinder.FindApproximateDirectRepeats(s, 6, 1)));
        yield return ("Degenerate", s => Render(() =>
            RepeatFinder.FindDegenerateRepeats(s, 6, 1, ApproximateRepeatDistance.Edit, false)));
        yield return ("DegenerateRc", s => Render(() =>
            RepeatFinder.FindDegenerateRepeats(s, 6, 1, ApproximateRepeatDistance.Hamming, true)));
        yield return ("Supermaximal", s => Render(() => RepeatFinder.FindSupermaximalRepeats(s, 4)));
        yield return ("Palindromes", s => Render(() => RepeatFinder.FindPalindromes(s, 4, 12)));
        yield return ("CountKmers", s => Render(() => KmerAnalyzer.CountKmers(s, k)));
    }

    /// <summary>
    /// MR-1 (F66, F67, F71): each non-ASCII letter behaves exactly like a distinct ASCII placeholder in every B04 measure
    /// (old invariant folds mapped U+017F → 'S', U+0131 → 'I', U+212A → 'k', U+0130 → 'i' and broke this relation).
    /// </summary>
    [Test]
    [CancelAfter(300_000)]
    public void NonAsciiLetters_BehaveLikeDistinctAsciiPlaceholders_InEveryB04Measure()
    {
        var rng = new Random(Seed);
        var failures = new List<string>();
        var informative = new Dictionary<string, int>();
        int checks = 0;
        for (int trial = 0; trial < 60; trial++)
        {
            string s = Mixed(rng, rng.Next(20, 160));
            string p = ToPlaceholders(s);
            int m = rng.Next(1, 14), w = rng.Next(8, 48), k = rng.Next(1, 6), period = rng.Next(1, 7);
            foreach (var (name, run) in Measures(m, w, k, period))
            {
                checks++;
                string expected = ToPlaceholders(run(s));
                string actual = run(p);
                if (!actual.StartsWith("EX:", StringComparison.Ordinal) && actual.Length > 0 && actual != "0")
                    informative[name] = informative.GetValueOrDefault(name) + 1;
                if (expected != actual)
                    failures.Add($"{name} trial {trial} m={m} w={w} k={k} s={s}\n  ſ-run: {expected}\n  #-run: {actual}");
            }
        }
        Assert.That(failures, Is.Empty, $"{failures.Count} of {checks} relation checks failed:\n" + string.Join("\n", failures.Take(5)));
        // Non-vacuity: every measure (except the dustmasker engine, which rejects these inputs; see the next test)
        // produced a real result in some trial.
        var vacuous = Measures(1, 8, 1, 1).Select(x => x.Name).Where(n => n != "Dustmasker" && !informative.ContainsKey(n)).ToList();
        Assert.That(vacuous, Is.Empty, "measures that never produced a non-trivial result");
    }

    /// <summary>
    /// MR-1 on the dustmasker engine, which rejects non-IUPAC input: a string with a non-ASCII letter must be rejected
    /// exactly like its placeholder form (old fold: U+017F → 'S' was accepted as the IUPAC code S).
    /// </summary>
    [Test]
    public void Dustmasker_RejectsNonAsciiLetterLikePlaceholder()
    {
        var rng = new Random(Seed + 1);
        for (int trial = 0; trial < 100; trial++)
        {
            string s = Mixed(rng, rng.Next(10, 120));
            bool hasNonAscii = s.Any(c => NonAscii.Contains(c));
            string a = Render(() => SequenceComplexity.FindLowComplexityIntervals(s, engine: DustEngine.Dustmasker));
            string b = Render(() => SequenceComplexity.FindLowComplexityIntervals(ToPlaceholders(s), engine: DustEngine.Dustmasker));
            Assert.That(a, Is.EqualTo(b), s);
            if (hasNonAscii) Assert.That(a, Is.EqualTo("EX:ArgumentException"), s);
        }
    }

    /// <summary>
    /// MR-2: random ASCII case flips leave the case-insensitive B04 measures unchanged on inputs that also contain
    /// non-ASCII letters (the ASCII fold leaves those letters alone, so the fold is still a pure case normalisation).
    /// Measures that echo the input text (masks, TRF / microsatellite records, k-mer keys) are rendered after an ASCII
    /// upper-case of the output, which is the documented output case of each of them.
    /// </summary>
    [Test]
    [CancelAfter(300_000)]
    public void AsciiCaseFlips_LeaveMeasuresUnchanged_WithNonAsciiLettersPresent()
    {
        var rng = new Random(Seed + 2);
        var failures = new List<string>();
        for (int trial = 0; trial < 40; trial++)
        {
            string s = SequenceCase.ToUpperAscii(Mixed(rng, rng.Next(20, 140)));
            string flipped = new(s.Select(c => char.IsAsciiLetter(c) && rng.Next(2) == 0 ? SequenceCase.ToLowerAscii(c) : c).ToArray());
            int m = rng.Next(1, 14), w = rng.Next(8, 48), k = rng.Next(1, 6), period = rng.Next(1, 7);
            foreach (var (name, run) in Measures(m, w, k, period))
            {
                if (name is "SoftMask" or "TrfMask") continue; // soft masks keep the input case outside masked runs
                string a = SequenceCase.ToUpperAscii(run(s)), b = SequenceCase.ToUpperAscii(run(flipped));
                if (a != b) failures.Add($"{name} trial {trial} s={s} flipped={flipped}");
            }
            // The soft masks: masked positions are lower-case, others keep the input; the upper-cased mask is invariant.
            string soft = SequenceComplexity.MaskLowComplexity(flipped, w, 1.0, 'X', 2, softMask: true);
            Assert.That(SequenceCase.ToUpperAscii(soft), Is.EqualTo(SequenceCase.ToUpperAscii(
                SequenceComplexity.MaskLowComplexity(s, w, 1.0, 'X', 2, softMask: true))), s);
            Assert.That(soft.Where(c => !char.IsAsciiLetter(c)), Is.EqualTo(s.Where(c => !char.IsAsciiLetter(c))),
                "non-ASCII letters are never case-mapped by the soft mask");
        }
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(5)));
    }
}
