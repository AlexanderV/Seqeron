// PROTMOTIF-PATTERN-001 — Protein Pattern Matching Methods
// Evidence: docs/Evidence/PROTMOTIF-PATTERN-001-Evidence.md
// TestSpec: tests/TestSpecs/PROTMOTIF-PATTERN-001.md
// Source: ExPASy/PROSITE pattern syntax (scanprosite_doc.html); de Castro et al. (2006) NAR 34:W362–W365;
//         Schneider TD, Stephens RM (1990). Nucleic Acids Res 18(20):6097–6100.
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// PROTMOTIF-PATTERN-001: canonical test file for the four pattern-matching methods of
/// <see cref="ProteinMotifFinder"/>: FindMotifByPattern, ConvertPrositeToRegex,
/// FindMotifByProsite, FindDomains. Expected values are derived from PROSITE worked
/// examples (PS00001/05/16/17/29) and the information-content definition of
/// Schneider &amp; Stephens (1990) — never from running the implementation.
/// </summary>
[TestFixture]
[Category("PROTMOTIF-PATTERN-001")]
public class ProteinMotifFinder_FindMotifByPattern_Tests
{
    // Information content per position = log2(20/k); 20 = standard amino-acid alphabet.
    // Schneider & Stephens (1990), Nucleic Acids Res 18(20):6097-6100.
    private static readonly double Log2Of20 = Math.Log2(20.0); // ≈ 4.321928094887363 (k=1, fixed residue)
    private static readonly double Log2Of10 = Math.Log2(10.0); // ≈ 3.321928094887362 (k=2, two-residue class)
    private const double Tol = 1e-10;

    #region ConvertPrositeToRegex — PA-line grammar (M1–M5, INV-04)

    // M1 — PS00016 R-G-D (Cell attachment) -> RGD. https://prosite.expasy.org/PS00016
    [Test]
    public void ConvertPrositeToRegex_PS00016Literal_ProducesRGD()
    {
        Assert.That(ConvertPrositeToRegex("R-G-D"), Is.EqualTo("RGD"),
            "Literal residues map directly and '-' separators are dropped (PROSITE syntax)");
    }

    // M2 — PS00001 N-{P}-[ST]-{P} -> N[^P][ST][^P]. https://prosite.expasy.org/PS00001
    [Test]
    public void ConvertPrositeToRegex_PS00001ExclusionAndClass_ProducesNegatedAndClass()
    {
        Assert.That(ConvertPrositeToRegex("N-{P}-[ST]-{P}"), Is.EqualTo("N[^P][ST][^P]"),
            "{P} maps to [^P] and [ST] is preserved (PROSITE PS00001)");
    }

    // M3 — PS00017 [AG]-x(4)-G-K-[ST] -> [AG].{4}GK[ST]. https://prosite.expasy.org/PS00017
    [Test]
    public void ConvertPrositeToRegex_PS00017FixedRange_ProducesQuantifier()
    {
        Assert.That(ConvertPrositeToRegex("[AG]-x(4)-G-K-[ST]"), Is.EqualTo("[AG].{4}GK[ST]"),
            "x(4) maps to .{4} (PROSITE PS00017 P-loop)");
    }

    // M4 — PS00029 L-x(6)-L-x(6)-L-x(6)-L -> L.{6}L.{6}L.{6}L. https://prosite.expasy.org/PS00029
    [Test]
    public void ConvertPrositeToRegex_PS00029RepeatedRanges_ProducesFullRegex()
    {
        Assert.That(ConvertPrositeToRegex("L-x(6)-L-x(6)-L-x(6)-L"), Is.EqualTo("L.{6}L.{6}L.{6}L"),
            "Repeated x(6) segments each map to .{6} (PROSITE PS00029 leucine zipper)");
    }

    // M5 — Anchors and trailing period (PROSITE syntax: '<'->^, '>'->$, '.' terminates).
    [Test]
    public void ConvertPrositeToRegex_AnchorsAndTrailingPeriod_ProduceExpectedRegex()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ConvertPrositeToRegex("<M-x-K>"), Is.EqualTo("^M.K$"),
                "'<' maps to ^ and '>' maps to $ (PROSITE terminal anchors)");
            Assert.That(ConvertPrositeToRegex("R-G-D."), Is.EqualTo("RGD"),
                "A trailing period terminates the pattern (PROSITE PA line)");
            Assert.That(ConvertPrositeToRegex("R-G-D.A-B-C"), Is.EqualTo("RGD"),
                "Characters after the terminating period are ignored");
        });
    }

    // M11 — PS00006 [ST]-x(2)-[DE] -> [ST].{2}[DE]: the x(n) gap form. https://prosite.expasy.org/PS00006
    [Test]
    public void ConvertPrositeToRegex_PS00006GapCount_ProducesRangeQuantifier()
    {
        Assert.That(ConvertPrositeToRegex("[ST]-x(2)-[DE]"), Is.EqualTo("[ST].{2}[DE]"),
            "x(2) maps to .{2} (PROSITE PS00006 casein-kinase-II site)");
    }

    // M12 — PS00028 ranges x(2,4)/x(3,5) -> .{2,4}/.{3,5}: the x(n,m) range form.
    // https://prosite.expasy.org/PS00028
    [Test]
    public void ConvertPrositeToRegex_PS00028Ranges_ProduceRangeQuantifiers()
    {
        Assert.That(ConvertPrositeToRegex("C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H"),
            Is.EqualTo("C.{2,4}C.{3}[LIVMFYWC].{8}H.{3,5}H"),
            "x(2,4) -> .{2,4} and x(3,5) -> .{3,5} (PROSITE PS00028 C2H2 zinc finger)");
    }

    // M13 — PS00004 [RK](2)-x-[ST] -> [RK]{2}.[ST]: a fixed count on a residue element (class).
    // PROSITE doc: "A(3) corresponds to A-A-A". https://prosite.expasy.org/PS00004
    [Test]
    public void ConvertPrositeToRegex_PS00004FixedCountOnClass_ProducesQuantifier()
    {
        Assert.That(ConvertPrositeToRegex("[RK](2)-x-[ST]"), Is.EqualTo("[RK]{2}.[ST]"),
            "[RK](2) -> [RK]{2} — a fixed count applies to the preceding element (PROSITE PS00004)");
    }

    // M14 — Fixed count on a single residue letter: A(3) -> A{3}.
    // PROSITE doc (scanprosite_doc / prosuser §IV.E): "A(3) corresponds to A-A-A".
    [Test]
    public void ConvertPrositeToRegex_FixedCountOnLetter_ProducesQuantifier()
    {
        Assert.That(ConvertPrositeToRegex("A(3)"), Is.EqualTo("A{3}"),
            "A(3) maps to A{3} per PROSITE 'A(3) corresponds to A-A-A'");
    }

    #endregion

    #region FindMotifByPattern — positions and IC scoring (M6–M8, INV-02, INV-03)

    // M6 — Literal RGD at 0-based position 3 in AAARGDAAA (PS00016).
    [Test]
    public void FindMotifByPattern_LiteralRGD_ReturnsExactPositionAndSubstring()
    {
        var matches = FindMotifByPattern("AAARGDAAA", "RGD", "RGD", "PS00016").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(matches, Has.Count.EqualTo(1), "Exactly one RGD occurrence exists");
            Assert.That(matches[0].Start, Is.EqualTo(3), "RGD starts at 0-based position 3");
            Assert.That(matches[0].End, Is.EqualTo(5), "End is inclusive: 3 + len(3) - 1 = 5 (INV-02)");
            Assert.That(matches[0].Sequence, Is.EqualTo("RGD"), "Matched substring is RGD (INV-02)");
        });
    }

    // M7 — IC score for RGD = 3 fixed residues = 3*log2(20). Schneider & Stephens (1990).
    [Test]
    public void FindMotifByPattern_RGDScore_EqualsThreeTimesLog2Of20()
    {
        var match = FindMotifByPattern("AAARGDAAA", "RGD").Single();

        Assert.That(match.Score, Is.EqualTo(3.0 * Log2Of20).Within(Tol),
            "Three fixed residues contribute 3*log2(20/1) bits (INV-03; Schneider & Stephens 1990)");
    }

    // M8 — IC score for [ST].[RK] = log2(10) + 0 + log2(10). Two 2-residue classes + one wildcard.
    [Test]
    public void FindMotifByPattern_ClassPatternScore_EqualsTwoTimesLog2Of10()
    {
        // PS00005 PKC site [ST]-x-[RK] -> [ST].[RK]; "SAR" matches.
        var match = FindMotifByPattern("AASARAA", "[ST].[RK]").Single();

        Assert.That(match.Score, Is.EqualTo(2.0 * Log2Of10).Within(Tol),
            "Two 2-residue classes (log2(20/2) each) + wildcard (0) = 2*log2(10) bits (INV-03)");
    }

    // M8b — IC score for a negated class: PS00001 N[^P][ST][^P].
    // k = 1, 19, 2, 19 -> IC = log2(20) + log2(20/19) + log2(10) + log2(20/19). Schneider & Stephens (1990).
    [Test]
    public void FindMotifByPattern_NegatedClassScore_EqualsSumOfPerPositionIC()
    {
        // "NASA": N (k=1), A (in [^P], k=19), S (in [ST], k=2), A (in [^P], k=19).
        var match = FindMotifByPattern("NASA", "N[^P][ST][^P]").Single();

        double expected = Math.Log2(20.0 / 1) + Math.Log2(20.0 / 19)
                        + Math.Log2(20.0 / 2) + Math.Log2(20.0 / 19);
        Assert.That(match.Score, Is.EqualTo(expected).Within(Tol),
            "Negated class [^P] allows 20-1=19 residues -> log2(20/19) bits each (INV-03)");
    }

    #endregion

    #region FindMotifByProsite — end-to-end delegate (M9, INV-05)

    // M9 — PS00001 over AANASAAANGTAAAA: matches at 0-based starts {2,8} = {NASA, NGTA}.
    [Test]
    public void FindMotifByProsite_PS00001_FindsBothSequonsAtExactPositions()
    {
        var matches = FindMotifByProsite("AANASAAANGTAAAA", "N-{P}-[ST]-{P}", "N-glycosylation").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(matches.Select(m => m.Start), Is.EqualTo(new[] { 2, 8 }),
                "PS00001 N-{P}-[ST]-{P} matches at 0-based positions 2 and 8");
            Assert.That(matches[0].Sequence, Is.EqualTo("NASA"), "First sequon is NASA");
            Assert.That(matches[1].Sequence, Is.EqualTo("NGTA"), "Second sequon is NGTA");
        });
    }

    #endregion

    #region FindDomains — built-in signature delegate (M10)

    // M10 — P-loop / Walker A signature [AG]-x(4)-G-K-[ST] (PS00017).
    [Test]
    public void FindDomains_PLoopSignature_DetectedAtExactPosition()
    {
        // Synthetic: 3 prefix residues, then A-AAAA-G-K-S = [AG].{4}GK[ST] starting at index 3.
        const string sequence = "QQQACDEFGKSQQQ";
        var domains = FindDomains(sequence).ToList();

        var pLoop = domains.Where(d => d.Accession == "PS00017").ToList();
        Assert.Multiple(() =>
        {
            Assert.That(pLoop, Has.Count.EqualTo(1), "Exactly one P-loop match");
            Assert.That(pLoop[0].Start, Is.EqualTo(3),
                "Walker-A [AG]x(4)GK[ST] starts at 0-based position 3 (the A)");
            Assert.That(pLoop[0].End, Is.EqualTo(10),
                "Match spans 8 residues (A..S): End = 3 + 8 - 1 = 10");
            Assert.That(pLoop[0].Name, Is.EqualTo("P-loop (Walker A)"),
                "Domain name is the P-loop signature");
        });
    }

    #endregion

    #region Overlapping enumeration, E-value, rejection, case (S1–S4, INV-06, INV-07)

    // S1 — lookahead enables overlapping starts: "A.A" over "AAAA" -> starts 0 and 1.
    [Test]
    public void FindMotifByPattern_OverlappingPattern_EnumeratesAllStarts()
    {
        var starts = FindMotifByPattern("AAAA", "A.A").Select(m => m.Start).ToList();

        Assert.That(starts, Is.EqualTo(new[] { 0, 1 }),
            "Lookahead wrapper lists overlapping start positions 0 and 1");
    }

    // S2 — E = (N - L + 1) * prod(p), p = Swiss-Prot frequency (Nevill-Manning et al. 1998, EMOTIF).
    // p(R) = 0.0540978, p(G) = 0.0695071, p(D) = 0.0535222 (HMMER p7_AminoFrequencies).
    [Test]
    public void FindMotifByPattern_EValue_EqualsExpectedRandomCount()
    {
        var match = FindMotifByPattern("AAARGDAAA", "RGD").Single();

        Assert.That(match.EValue, Is.EqualTo(7 * 0.0540978 * 0.0695071 * 0.0535222).Within(1e-15),
            "E = (N-L+1) * product of residue frequencies (INV-07)");
    }

    // S3 — ScanProsite extended-syntax Kleene star '*' is translated as the reference scanner
    // ps_scan.pl prositeToRegexp does ("support e.g. \"<{C}*>\""): element followed by regex '*'.
    [Test]
    public void ConvertPrositeToRegex_KleeneStar_TranslatedAsPsScan()
    {
        Assert.That(ConvertPrositeToRegex("<{C}*>"), Is.EqualTo("^[^C]*$"),
            "ps_scan.pl prositeToRegexp: '<{C}*>' -> ^([^C]*)$ (capture groups omitted)");
    }

    // S3b — '?' and '+' are likewise not PA-line atoms; reject-don't-drop (INV-06).
    // PROSITE PA-line grammar (scanprosite_doc) has no '?'/'+' metacharacters.
    [Test]
    public void ConvertPrositeToRegex_OtherRegexMetacharacters_ThrowFormatException()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<FormatException>(() => ConvertPrositeToRegex("A?"),
                "'?' is not a PA-line atom and must be rejected (INV-06)");
            Assert.Throws<FormatException>(() => ConvertPrositeToRegex("A+"),
                "'+' is not a PA-line atom and must be rejected (INV-06)");
        });
    }

    // S4 — matching is case-insensitive: lower/mixed case give the same match as upper case.
    [Test]
    public void FindMotifByPattern_CaseInsensitive_ProducesSamePosition()
    {
        var upper = FindMotifByPattern("AAARGDAAA", "RGD").Single();
        var lower = FindMotifByPattern("aaargdaaa", "RGD").Single();
        var mixed = FindMotifByPattern("AaArGdAaA", "RGD").Single();

        Assert.Multiple(() =>
        {
            Assert.That(lower.Start, Is.EqualTo(upper.Start), "Lowercase yields same start (INV-05)");
            Assert.That(mixed.Start, Is.EqualTo(upper.Start), "Mixed case yields same start (INV-05)");
            Assert.That(lower.Sequence, Is.EqualTo("RGD"), "Matched substring is upper-cased");
        });
    }

    #endregion

    #region Null / empty / invalid inputs and substring invariant (C1, C2, INV-01, INV-02)

    // C1 — null/empty inputs return empty enumerations (no throw) across the methods.
    [Test]
    public void PatternMethods_NullOrEmptyInputs_ReturnEmptyWithoutThrowing()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindMotifByPattern(null!, "RGD"), Is.Empty, "Null sequence -> empty (INV-01)");
            Assert.That(FindMotifByPattern("", "RGD"), Is.Empty, "Empty sequence -> empty (INV-01)");
            Assert.That(FindMotifByPattern("AAARGDAAA", ""), Is.Empty, "Empty pattern -> empty (INV-01)");
            Assert.That(FindMotifByPattern("AAARGDAAA", null!), Is.Empty, "Null pattern -> empty (INV-01)");
            Assert.That(ConvertPrositeToRegex(""), Is.EqualTo(""), "Empty PROSITE -> empty regex");
            Assert.That(ConvertPrositeToRegex(null!), Is.EqualTo(""), "Null PROSITE -> empty regex");
            Assert.That(FindMotifByProsite("", "R-G-D"), Is.Empty, "Empty sequence -> empty (INV-01)");
            Assert.That(FindDomains(null!), Is.Empty, "Null sequence -> empty domains (INV-01)");
            Assert.That(FindDomains(""), Is.Empty, "Empty sequence -> empty domains (INV-01)");
        });
    }

    // INV-01 — an invalid .NET regex yields an empty enumeration rather than throwing.
    [Test]
    public void FindMotifByPattern_InvalidRegex_ReturnsEmpty()
    {
        Assert.That(FindMotifByPattern("AAARGDAAA", "[unclosed"), Is.Empty,
            "Malformed regex is caught and yields no matches (INV-01)");
    }

    // C2 — every reported match's Sequence equals the substring at [Start..End] (INV-02).
    [Test]
    public void FindMotifByPattern_AllMatches_SatisfySubstringInvariant()
    {
        const string sequence = "RGDxxRGDxxRGD";
        foreach (var m in FindMotifByPattern(sequence, "RGD"))
        {
            string expected = sequence.Substring(m.Start, m.End - m.Start + 1).ToUpperInvariant();
            Assert.That(m.Sequence, Is.EqualTo(expected),
                $"Match at {m.Start} must equal substring [Start..End] (INV-02)");
        }
    }

    #endregion

    #region ps_scan options -g / -v / -i / -x (O1–O4)

    private static (int, int)[] Spans(IEnumerable<ProteinMotifFinder.MotifMatch> matches) => matches.Select(m => (m.Start, m.End)).ToArray();

    // Expected spans: ps_scan.pl 1.91 prositeToRegexp + scanPattern
    // (tools/review/oracles/B14/pattern_options_ps_scan_oracle.pl; 61 440 combinations identical).

    // O1 — ps_scan README, "pattern greediness off": ABCDC / A-x(1,3)-C -> ABCDC greedy, ABC with -g.
    [Test]
    public void FindMotifByProsite_NonGreedy_ReadmeExample()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindMotifByProsite("ABCDC", "A-x(1,3)-C").Single().Sequence, Is.EqualTo("ABCDC"));
            Assert.That(FindMotifByProsite("ABCDC", "A-x(1,3)-C", new PrositeScanOptions(NonGreedy: true)).Single().Sequence,
                Is.EqualTo("ABC"));
            // -g leaves the Kleene star greedy: only "(n,m)" gets the lazy mark in prositeToRegexp.
            Assert.That(FindMotifByProsite("ADCDC", "A-x*-C", new PrositeScanOptions(NonGreedy: true)).Single().Sequence,
                Is.EqualTo("ADCDC"));
        });
    }

    // O2/O3 — overlaps off / includes allowed.
    [Test]
    public void OverlapAndIncludeOptions_MatchPsScan()
    {
        const string s = "LLALLAL";
        const string p = "L-x(2,3)-L";
        const string regex = "L.{2,3}L";
        Assert.Multiple(() =>
        {
            Assert.That(Spans(FindMotifByProsite(s, p)), Is.EqualTo(new[] { (0, 4), (3, 6) }));
            Assert.That(Spans(FindMotifByProsite(s, p, new PrositeScanOptions(AllowIncludes: true))),
                Is.EqualTo(new[] { (0, 4), (1, 4), (3, 6) }));
            Assert.That(Spans(FindMotifByProsite(s, p, new PrositeScanOptions(NoOverlaps: true))), Is.EqualTo(new[] { (0, 4) }));
            Assert.That(Spans(FindMotifByPattern(s, regex, noOverlaps: false, allowIncludes: true)),
                Is.EqualTo(new[] { (0, 4), (1, 4), (3, 6) }));
            Assert.That(Spans(FindMotifByPattern(s, regex, noOverlaps: true, allowIncludes: false)), Is.EqualTo(new[] { (0, 4) }));
        });
    }

    // O4 — -x: X on a residue position is counted, X on x / {..} is not; a hit over the limit is discarded.
    [TestCase("RXD", "R-G-D", 0, 0)]
    [TestCase("RXD", "R-G-D", 1, 1)]
    [TestCase("XXD", "R-G-D", 1, 0)]
    [TestCase("XXD", "R-G-D", 2, 1)]
    [TestCase("XXX", "R-G-D", -1, 1)]
    [TestCase("NXTX", "N-{P}-[ST]-{P}", 0, 1)]
    [TestCase("AXXXS", "A-x(3)-S", 0, 1)]
    public void FindMotifByProsite_MaxUnknownResidues_MatchesPsScan(string s, string p, int maxX, int hits) =>
        Assert.That(FindMotifByProsite(s, p, new PrositeScanOptions(MaxUnknownResidues: maxX)).Count(), Is.EqualTo(hits));

    #endregion

    #region Hit statistics and ExpectedRandomMatches (E1–E5)

    // E1 — a repeated element contributes once per residue it matched, not once per minimum repeat.
    [Test]
    public void Score_CountsEveryMatchedResidue()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindMotifByPattern("GAAAC", "GA{1,3}C").Single().Score, Is.EqualTo(5 * Log2Of20).Within(Tol));
            Assert.That(FindMotifByPattern("GAAAC", "GA+C").Single().Score, Is.EqualTo(5 * Log2Of20).Within(Tol));
            Assert.That(FindMotifByPattern("GAC", "GA|C.").First().Score, Is.EqualTo(2 * Log2Of20).Within(Tol),
                "only the alternative that matched counts");
            Assert.That(FindMotifByPattern("GAC", @"[A-Z]\wC").Single().Score, Is.EqualTo(Log2Of20).Within(Tol),
                "ranges and \\w accept all 20 residues: 0 bits");
        });
    }

    // E2 — PROSITE B = Asx accepts N and D (k = 2), Z = Glx accepts Q and E.
    [Test]
    public void Score_AmbiguityCodeInPattern_IsTwoResidueClass() =>
        Assert.That(FindMotifByProsite("NAE", "B-x-Z").Single().Score, Is.EqualTo(2 * Log2Of10).Within(Tol));

    // E3 — a terminus anchor leaves one possible position.
    [Test]
    public void EValue_AnchoredHit_HasOnePosition()
    {
        const double pMpK = 0.0237718 * 0.0594422;
        Assert.Multiple(() =>
        {
            Assert.That(FindMotifByProsite("MAKAAAAAA", "<M-x-K").Single().EValue, Is.EqualTo(pMpK).Within(1e-15));
            Assert.That(FindMotifByProsite("AAAAAAMAK", "M-x-K>").Single().EValue, Is.EqualTo(pMpK).Within(1e-15));
            Assert.That(FindMotifByProsite("MAKAAAAAA", "M-x-K").Single().EValue, Is.EqualTo(7 * pMpK).Within(1e-15));
        });
    }

    // E4 — exact expectations by exhaustive enumeration (tools/review/oracles/B14/expected_random_matches_oracle.py).
    [TestCase("<M-x-K", 9, 0.00141304808996)]
    [TestCase("A-x(1,3)-C", 7, 0.01433429544)]
    [TestCase("<{C}*>", 10, 0.858334946166568)]
    [TestCase("A-x*-C", 5, 0.0119452462)]
    [TestCase("S-[GA>]", 4, 0.09873959237472)]
    [TestCase("L-A(1,2)>", 6, 0.00819198417580424)]
    [TestCase("B-x-{Z}", 5, 0.25457270739912)]
    public void ExpectedRandomMatches_EqualsEnumeration(string pattern, int residues, double expected) =>
        Assert.That(ExpectedRandomMatches(pattern, residues), Is.EqualTo(expected).Within(1e-12));

    // E5 — values printed by ScanProsite for 50 000 000 residues. It does not state its Swiss-Prot release, so the
    // composition differs slightly; a uniform background would give 78, 44 and 28.
    [TestCase("S-[DSRHP]-C-A-W", 13)]
    [TestCase("C-x(4)-C-x(9,15)-[FL]-x(2)-[FL]-P-x(8,9)-W", 1.9)]
    [TestCase("C-S-x-H-F-x(10,27)-[VI]-P", 5.1)]
    public void ExpectedRandomMatches_ReproducesScanProsite(string pattern, double printed) =>
        Assert.That(ExpectedRandomMatches(pattern, 50_000_000), Is.EqualTo(printed).Within(15).Percent);

    // E6 — long repetition ranges: the sum over every combination of gap lengths
    // (tools/review/oracles/B14/expected_random_matches_oracle.py, combination_sum).
    [TestCase("A-x(0,1000)-C", 5000, 5379.5404316453805)]
    [TestCase("L(3,500)-A", 2000, 0.15585649690931339)]
    [TestCase("x*", 10_000_000, 50_000_005_000_000.0)] // every span: N(N + 1) / 2
    [TestCase("A-[GA>]", 1, 0.0787945)] // the '>' alternative consumes nothing
    public void ExpectedRandomMatches_LongRanges(string pattern, int residues, double expected) =>
        Assert.That(ExpectedRandomMatches(pattern, residues), Is.EqualTo(expected).Within(1e-12).Percent);

    // E7 — x(2147483647) is an exact repetition, not the Kleene star; huge counts neither overflow nor wrap.
    [Test]
    public void ExpectedRandomMatches_HugeRepetitionsAndTextLengths()
    {
        const double pR = 0.0540978, pG = 0.0695071, pD = 0.0535222;
        Assert.Multiple(() =>
        {
            Assert.That(ExpectedRandomMatches("x(2147483647)", 100), Is.Zero);
            Assert.That(ExpectedRandomMatches("A-x(2147483647)", int.MaxValue), Is.Zero);
            Assert.That(ExpectedRandomMatches("x(2147483647)-x(2147483647)", int.MaxValue), Is.Zero);
            Assert.That(ExpectedRandomMatches("x(0,2147483647)", 3), Is.EqualTo(6), "spans of length 1, 2, 3");
            Assert.That(ExpectedRandomMatches("R-G-D", int.MaxValue),
                Is.EqualTo((int.MaxValue - 2.0) * pR * pG * pD).Within(1e-12).Percent);
            Assert.That(
                Assert.Throws<ArgumentOutOfRangeException>(() => ExpectedRandomMatches("x(0,2147483647)", int.MaxValue))!.ParamName,
                Is.EqualTo("prositePattern"));
        });
    }

    [Test]
    public void ExpectedRandomMatches_EdgeCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ExpectedRandomMatches("", 100), Is.Zero);
            Assert.That(ExpectedRandomMatches("R-G-D", 2), Is.Zero, "text shorter than the pattern");
            Assert.That(ExpectedRandomMatches("R-G-D", 0), Is.Zero);
            Assert.Throws<ArgumentOutOfRangeException>(() => ExpectedRandomMatches("R-G-D", -1));
            Assert.Throws<FormatException>(() => ExpectedRandomMatches("A-x?", 10));
        });
    }

    #endregion

    #region Regex contract (R1–R5)

    // R1 — back-references keep the numbering of the caller's own pattern.
    [TestCase(@"([A-Z])\1")]
    [TestCase(@"(?<r>[A-Z])\1")]
    [TestCase(@"(?<r>[A-Z])\k<r>")]
    public void FindMotifByPattern_BackReference_RefersToOwnGroup(string pattern) =>
        Assert.That(Spans(FindMotifByPattern("MAKKRGDAAW", pattern)), Is.EqualTo(new[] { (2, 3), (7, 8) }));

    // R2 — exponential backtracking must not lose hits. "(A+)+B" on A^40 C A A B: the run before C exhausts the
    // time budget; the only hit is AAB (AB is included in it).
    [Test]
    [CancelAfter(30000)]
    public void FindMotifByPattern_CatastrophicBacktracking_StillFindsHits() =>
        Assert.That(Spans(FindMotifByPattern(new string('A', 40) + "CAAB", "(A+)+B")), Is.EqualTo(new[] { (41, 43) }));

    // R3 — if the linear-time engine cannot take over, the unfinished scan is reported, not returned as "no hits".
    [Test]
    [CancelAfter(30000)]
    public void FindMotifByPattern_TimeoutWithBackReference_Throws() =>
        Assert.Throws<System.Text.RegularExpressions.RegexMatchTimeoutException>(
            () => FindMotifByPattern(new string('A', 40) + "C", @"(A+)+\1B").ToList());

    // R4 — case folding does not depend on the current culture (Turkish i/I).
    [Test]
    public void FindMotifByPattern_TurkishCulture_SameHits()
    {
        var previous = System.Globalization.CultureInfo.CurrentCulture;
        try
        {
            System.Globalization.CultureInfo.CurrentCulture = new System.Globalization.CultureInfo("tr-TR");
            Assert.That(Spans(FindMotifByPattern("aila", "il")), Is.EqualTo(new[] { (1, 2) }));
        }
        finally
        {
            System.Globalization.CultureInfo.CurrentCulture = previous;
        }
    }

    // R5 — only ASCII letters are residues: U+017F (long s) is not Ser.
    [Test]
    public void FindMotifByProsite_NonAsciiLetter_IsNotAResidue() =>
        Assert.That(FindMotifByProsite("NA\u017FA", "N-{P}-[ST]-{P}"), Is.Empty);

    [Test]
    public void ConvertPrositeToRegex_InvertedRange_Throws() =>
        Assert.Throws<FormatException>(() => ConvertPrositeToRegex("A-x(4,2)-C"));

    // Raw regex letters are literal; PROSITE patterns and the PROSITE catalog use the B/Z codes (ps_scan: PS00001 on BGTA -> 1-4).
    [Test]
    public void AmbiguityCodes_ApplyToPrositeScansOnly()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindMotifByPattern("BGTA", "N[^P][ST][^P]"), Is.Empty);
            Assert.That(Spans(FindMotifByProsite("BGTA", "N-{P}-[ST]-{P}")), Is.EqualTo(new[] { (0, 3) }));
            Assert.That(Spans(FindCommonMotifs("BGTA").Where(m => m.Pattern == "PS00001")), Is.EqualTo(new[] { (0, 3) }));
        });
    }

    [Test]
    public void CommonMotifs_RegexPattern_IsTheConvertedProsite()
    {
        foreach (var motif in CommonMotifs.Values)
            Assert.That(ConvertPrositeToRegex(motif.Pattern), Is.EqualTo(motif.RegexPattern), motif.Accession);
    }

    #endregion
}
