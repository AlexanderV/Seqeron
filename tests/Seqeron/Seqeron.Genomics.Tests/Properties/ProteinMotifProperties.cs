using FsCheck;
using FsCheck.Fluent;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for protein motif finding: common motifs, PROSITE patterns,
/// domain prediction. Uses FsCheck for invariant verification with random protein sequences.
///
/// Test Units: PROTMOTIF-FIND-001, PROTMOTIF-PROSITE-001, PROTMOTIF-DOMAIN-001, PROTMOTIF-CC-001, PROTMOTIF-COMMON-001, PROTMOTIF-LC-001, PROTMOTIF-PATTERN-001, PROTMOTIF-SP-001, PROTMOTIF-TM-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Analysis")]
public class ProteinMotifProperties
{
    #region Generators

    /// <summary>
    /// Generates random protein sequences from the 20 standard amino acids.
    /// </summary>
    private static Arbitrary<string> ProteinArbitrary(int minLen = 30) =>
        Gen.Elements('A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L',
                     'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y')
            .ArrayOf()
            .Where(a => a.Length >= minLen)
            .Select(a => new string(a))
            .ToArbitrary();

    /// <summary>
    /// A protein with known N-glycosylation motif N-X-[ST]-X (where X≠P).
    /// The NIS and NQT triplets in this protein match N-{P}-[ST]-{P}.
    /// </summary>
    private const string TestProtein =
        "MKTLLLTLVVVTLVLSSQPVLSRELRECPRGSGKSCQACPAG" +
        "NISTYQCQSYVMSHLCSYQCNQRCFQSLENQCQTFHCRGFQF" +
        "NSTRTMPLHCRGFQFNSTRTMPLHCRG";

    /// <summary>
    /// A protein with a zinc-finger-like CxxC motif for pattern matching.
    /// </summary>
    private const string ZincFingerProtein =
        "MKCPICGKSFSQSSSLERHIRTHTGEKPYVC" +
        "ELCGKRFRDQANLIRHLRSHTGERPFQCEWC" +
        "GKTFSDKSNLTRHQRTHTGEKKFAC";

    #endregion

    #region PROTMOTIF-FIND-001: R: positions valid; M: broader pattern → ≥ matches; D: deterministic

    /// <summary>
    /// INV-1: All motif positions are within protein bounds.
    /// Evidence: Start and End indices reference valid positions in the protein string.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindCommonMotifs_Positions_WithinBounds()
    {
        return Prop.ForAll(ProteinArbitrary(), seq =>
        {
            var motifs = ProteinMotifFinder.FindCommonMotifs(seq).ToList();
            return motifs.All(m => m.Start >= 0 && m.End <= seq.Length)
                .Label("All motif positions must be within [0, seqLen]");
        });
    }

    /// <summary>
    /// INV-2: Each found motif sequence is a substring of the protein.
    /// Evidence: Motif finding extracts substrings from the input protein.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindCommonMotifs_Sequence_IsSubstringOfProtein()
    {
        return Prop.ForAll(ProteinArbitrary(), seq =>
        {
            var motifs = ProteinMotifFinder.FindCommonMotifs(seq).ToList();
            return motifs.All(m => seq.Contains(m.Sequence))
                .Label("Motif sequence must be a substring of the protein");
        });
    }

    /// <summary>
    /// INV-3: FindCommonMotifs is deterministic.
    /// Evidence: Regex-based pattern scanning is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindCommonMotifs_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(), seq =>
        {
            var m1 = ProteinMotifFinder.FindCommonMotifs(seq).ToList();
            var m2 = ProteinMotifFinder.FindCommonMotifs(seq).ToList();
            bool same = m1.Count == m2.Count &&
                        m1.Zip(m2).All(p => p.First.Start == p.Second.Start &&
                                             p.First.End == p.Second.End &&
                                             p.First.MotifName == p.Second.MotifName);
            return same.Label("FindCommonMotifs must be deterministic");
        });
    }

    /// <summary>
    /// INV-4: CommonMotifs dictionary is non-empty (built-in patterns exist).
    /// Evidence: The library ships with standard motif definitions.
    /// </summary>
    [Test]
    [Category("Property")]
    public void CommonMotifs_Dictionary_NotEmpty()
    {
        Assert.That(ProteinMotifFinder.CommonMotifs.Count, Is.GreaterThan(0),
            "CommonMotifs dictionary should not be empty");
    }

    /// <summary>
    /// INV-5 (M, property): broadening one position of a pattern to a wildcard never loses a match.
    /// FindMotifByPattern reports overlapping matches at every start position, so the match set of a
    /// broad pattern is a SUPERSET of any pattern that fixes the wildcarded position. We take a random
    /// 3-residue window of the protein as the narrow literal pattern (guaranteeing ≥ 1 match), replace
    /// its middle residue with '.', and assert every narrow match start is also a broad match start
    /// (⇒ count(broad) ≥ count(narrow) ≥ 1).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindMotifByPattern_WildcardBroadening_NeverLosesMatches()
    {
        var gen = (from seq in ProteinArbitrary(5).Generator
                   from i in Gen.Choose(0, seq.Length - 3)
                   select (seq, i)).ToArbitrary();

        return Prop.ForAll(gen, t =>
        {
            string narrow = t.seq.Substring(t.i, 3);
            string broad = $"{narrow[0]}.{narrow[2]}";
            var narrowStarts = ProteinMotifFinder.FindMotifByPattern(t.seq, narrow).Select(m => m.Start).ToHashSet();
            var broadStarts = ProteinMotifFinder.FindMotifByPattern(t.seq, broad).Select(m => m.Start).ToHashSet();
            return (narrowStarts.Count >= 1 && narrowStarts.IsSubsetOf(broadStarts))
                .Label($"narrow '{narrow}' ({narrowStarts.Count}) must be a subset of broad '{broad}' ({broadStarts.Count})");
        });
    }

    /// <summary>
    /// INV-5b (anchor): a CxxC zinc-finger pattern broadened from a residue-restricted variant keeps
    /// ≥ as many matches on a real zinc-finger protein.
    /// </summary>
    [Test]
    [Category("Property")]
    public void FindMotifByPattern_BroaderPattern_MoreMatches()
    {
        string broad = "C..C";       // CxxC — any 2 residues between cysteines
        string narrow = "C[PIC]..C"; // C[PIC]xxC — first residue must be P, I, or C

        var broadMatches = ProteinMotifFinder.FindMotifByPattern(ZincFingerProtein, broad).ToList();
        var narrowMatches = ProteinMotifFinder.FindMotifByPattern(ZincFingerProtein, narrow).ToList();

        Assert.That(broadMatches.Count, Is.GreaterThanOrEqualTo(narrowMatches.Count),
            $"Broader pattern got {broadMatches.Count} matches, narrower got {narrowMatches.Count}");
    }

    #endregion

    #region PROTMOTIF-PROSITE-001: R: match positions valid; P: match conforms to PROSITE pattern regex; D: deterministic

    /// <summary>
    /// INV-6: FindMotifByProsite returns matches with valid positions.
    /// Evidence: PROSITE pattern scanning via regex produces valid boundary positions.
    /// Source: PROSITE database — patterns defined using PROSITE syntax notation.
    /// </summary>
    [Test]
    [Category("Property")]
    public void FindMotifByProsite_Positions_WithinBounds()
    {
        string prositePattern = "N-{P}-[ST]-{P}";  // N-glycosylation motif
        var motifs = ProteinMotifFinder.FindMotifByProsite(TestProtein, prositePattern).ToList();

        foreach (var m in motifs)
        {
            Assert.That(m.Start, Is.GreaterThanOrEqualTo(0),
                $"Start={m.Start} must be ≥ 0");
            Assert.That(m.End, Is.LessThanOrEqualTo(TestProtein.Length),
                $"End={m.End} must be ≤ {TestProtein.Length}");
        }
    }

    /// <summary>
    /// INV-7: N-glycosylation motif match starts with N (Asparagine).
    /// Evidence: PROSITE pattern N-{P}-[ST]-{P} mandates N at position 1.
    /// Source: PROSITE PS00001 — ASN_GLYCOSYLATION.
    /// </summary>
    [Test]
    [Category("Property")]
    public void FindMotifByProsite_NGlycosylation_StartsWithN()
    {
        string prositePattern = "N-{P}-[ST]-{P}";
        var motifs = ProteinMotifFinder.FindMotifByProsite(TestProtein, prositePattern).ToList();

        foreach (var m in motifs)
            Assert.That(m.Sequence[0], Is.EqualTo('N'),
                $"N-glycosylation motif must start with N, got '{m.Sequence}'");
    }

    /// <summary>
    /// INV-8: ConvertPrositeToRegex produces a valid regex.
    /// Evidence: PROSITE-to-regex conversion follows defined translation rules.
    /// </summary>
    [Test]
    [Category("Property")]
    public void ConvertPrositeToRegex_ProducesValidRegex()
    {
        string prositePattern = "N-{P}-[ST]-{P}";
        string regex = ProteinMotifFinder.ConvertPrositeToRegex(prositePattern);

        Assert.That(regex, Is.Not.Null.And.Not.Empty);
        Assert.DoesNotThrow(() => new System.Text.RegularExpressions.Regex(regex),
            $"Converted regex '{regex}' is not valid");
    }

    /// <summary>
    /// INV-9: FindMotifByProsite is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindMotifByProsite_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(), seq =>
        {
            string pattern = "N-{P}-[ST]-{P}";
            var m1 = ProteinMotifFinder.FindMotifByProsite(seq, pattern).ToList();
            var m2 = ProteinMotifFinder.FindMotifByProsite(seq, pattern).ToList();
            bool same = m1.Count == m2.Count &&
                        m1.Zip(m2).All(p => p.First.Start == p.Second.Start &&
                                             p.First.End == p.Second.End);
            return same.Label("FindMotifByProsite must be deterministic");
        });
    }

    /// <summary>
    /// INV-10: PROSITE match sequence conforms to the expected regex.
    /// Evidence: Each match should be a valid instance of the PROSITE pattern.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindMotifByProsite_MatchConformsToRegex()
    {
        return Prop.ForAll(ProteinArbitrary(), seq =>
        {
            string prositePattern = "N-{P}-[ST]-{P}";
            string regex = ProteinMotifFinder.ConvertPrositeToRegex(prositePattern);
            var re = new System.Text.RegularExpressions.Regex(regex);
            var motifs = ProteinMotifFinder.FindMotifByProsite(seq, prositePattern).ToList();
            return motifs.All(m => re.IsMatch(m.Sequence))
                .Label("PROSITE match sequence must conform to the converted regex");
        });
    }

    #endregion

    #region PROTMOTIF-DOMAIN-001: R: domain start < end; D: deterministic; P: domain score above threshold

    /// <summary>
    /// INV-11: Domain start &lt; end for all found domains.
    /// Evidence: A protein domain spans at least one amino acid residue.
    /// Source: Pfam database — domains are defined as contiguous regions.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindDomains_StartLessThanEnd()
    {
        return Prop.ForAll(ProteinArbitrary(50), seq =>
        {
            var domains = ProteinMotifFinder.FindDomains(seq).ToList();
            return domains.All(d => d.Start < d.End)
                .Label("Domain start must be < end");
        });
    }

    /// <summary>
    /// INV-12: Domain positions are within protein bounds.
    /// Evidence: Domain boundaries reference valid positions in the input protein.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindDomains_Positions_WithinBounds()
    {
        return Prop.ForAll(ProteinArbitrary(50), seq =>
        {
            var domains = ProteinMotifFinder.FindDomains(seq).ToList();
            return domains.All(d => d.Start >= 0 && d.End <= seq.Length)
                .Label("Domain positions must be within [0, seqLen]");
        });
    }

    /// <summary>
    /// INV-13: FindDomains is deterministic.
    /// Evidence: Pattern-based domain scanning uses deterministic regex matching.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindDomains_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(50), seq =>
        {
            var d1 = ProteinMotifFinder.FindDomains(seq).ToList();
            var d2 = ProteinMotifFinder.FindDomains(seq).ToList();
            bool same = d1.Count == d2.Count &&
                        d1.Zip(d2).All(p => p.First.Start == p.Second.Start &&
                                             p.First.End == p.Second.End &&
                                             p.First.Name == p.Second.Name);
            return same.Label("FindDomains must be deterministic");
        });
    }

    /// <summary>
    /// INV-14: Domain score is finite.
    /// Evidence: Scores are computed from regex match quality, yielding finite values.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindDomains_Score_IsFinite()
    {
        return Prop.ForAll(ProteinArbitrary(50), seq =>
        {
            var domains = ProteinMotifFinder.FindDomains(seq).ToList();
            return domains.All(d => double.IsFinite(d.Score))
                .Label("Domain scores must be finite");
        });
    }

    /// <summary>
    /// INV-15 (P: domain score above threshold): the HMM domain finder is a score gate — every domain
    /// it reports has bit score ≥ the requested minBitScore. Source: Eddy (2011) HMMER — a hit is only
    /// emitted when its log-odds bit score clears the reporting threshold.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindDomainsByHmm_AllDomains_ScoreAboveThreshold()
    {
        return Prop.ForAll(ProteinArbitrary(50), seq =>
        {
            const double minBits = 5.0;
            var domains = ProteinMotifFinder.FindDomainsByHmm(seq, minBitScore: minBits).ToList();
            return domains.All(d => d.Score >= minBits)
                .Label($"every reported HMM domain must have bit score ≥ {minBits}");
        });
    }

    /// <summary>
    /// INV-16 (M): raising the HMM bit-score threshold only removes hits — the higher-threshold domain
    /// set is a subset of the lower-threshold one (a monotone score gate).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property FindDomainsByHmm_HigherThreshold_IsSubset()
    {
        return Prop.ForAll(ProteinArbitrary(50), seq =>
        {
            var loose = ProteinMotifFinder.FindDomainsByHmm(seq, minBitScore: 0.0)
                .Select(d => (d.Accession, d.Start, d.End)).ToHashSet();
            var strict = ProteinMotifFinder.FindDomainsByHmm(seq, minBitScore: 10.0)
                .Select(d => (d.Accession, d.Start, d.End)).ToHashSet();
            return strict.IsSubsetOf(loose)
                .Label("higher bit-score threshold must yield a subset of the looser threshold's domains");
        });
    }

    // Signal-peptide prediction invariants are covered by Test Unit PROTMOTIF-SP-001
    // (ProteinMotifFinder_PredictSignalPeptide_Tests.cs), including the cleavage-position
    // bound property test, so they are not duplicated here.

    /// <summary>
    /// Transmembrane helix predictions have valid positions.
    /// </summary>
    [Test]
    [Category("Property")]
    public void PredictTransmembraneHelices_Positions_WithinBounds()
    {
        string protein = "AAAILLLLLLLLLLLLLLLLLLLLAAAAGGGGG" +
                          "LLLLLLLLLLLLLLLLLLLLLLLLAAAA";
        var helices = ProteinMotifFinder.PredictTransmembraneHelices(protein).ToList();

        foreach (var (start, end, score) in helices)
        {
            Assert.That(start, Is.GreaterThanOrEqualTo(0));
            Assert.That(start, Is.LessThanOrEqualTo(end));
            Assert.That(end, Is.LessThan(protein.Length)); // 0-based inclusive index (INV-02: End ≤ length-1)
            Assert.That(double.IsFinite(score), Is.True);
        }
    }

    #endregion

    #region PROTMOTIF-CC-001: R: score ∈ [0,1]; P: heptad periodicity detected; D: deterministic

    // PredictCoiledCoils scores each window by the fraction of heptad a/d core positions occupied by a
    // hydrophobic core residue (I/L/V), maximised over the 7 registers (Lupas 1991; Mason & Arndt 2004).
    // Contiguous windows ≥ threshold form a region spanning at least 3 heptads (21 residues).

    /// <summary>
    /// INV-1 (R): every reported coiled-coil region has a score in [threshold,1], valid positions,
    /// and a length of at least 3 heptads (21 residues).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property CoiledCoil_Regions_AreValid()
    {
        return Prop.ForAll(ProteinArbitrary(40), seq =>
        {
            var regions = ProteinMotifFinder.PredictCoiledCoils(seq).ToList();
            bool ok = regions.All(r =>
                r.Score >= 0.5 - 1e-9 && r.Score <= 1.0 + 1e-9 &&
                r.Start >= 0 && r.Start <= r.End && r.End < seq.Length &&
                r.End - r.Start + 1 >= 21);
            return ok.Label("a coiled-coil region had an out-of-range score, position, or length");
        });
    }

    /// <summary>
    /// INV-2 (P): A sequence with hydrophobic core residues placed at every heptad a/d position is
    /// detected as a coiled coil with peak occupancy 1.0; a sequence with no core residues is not.
    /// </summary>
    [Test]
    [Category("Property")]
    public void CoiledCoil_HeptadPeriodicity_IsDetected()
    {
        // 6 heptads (42 residues): L at positions a(0) and d(3) of each heptad, A elsewhere.
        var chars = new char[42];
        for (int i = 0; i < 42; i++) chars[i] = (i % 7 == 0 || i % 7 == 3) ? 'L' : 'A';
        string coiled = new string(chars);
        string noCore = new string('A', 42);

        var regions = ProteinMotifFinder.PredictCoiledCoils(coiled).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(regions, Is.Not.Empty, "perfect heptad pattern must be detected");
            Assert.That(regions.Max(r => r.Score), Is.EqualTo(1.0).Within(1e-9), "a/d core fully occupied → score 1");
            Assert.That(ProteinMotifFinder.PredictCoiledCoils(noCore), Is.Empty,
                "no hydrophobic core residues → no coiled coil");
        });
    }

    /// <summary>
    /// INV-3 (D): Coiled-coil prediction is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property CoiledCoil_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(40), seq =>
            ProteinMotifFinder.PredictCoiledCoils(seq).SequenceEqual(ProteinMotifFinder.PredictCoiledCoils(seq))
                .Label("PredictCoiledCoils must be deterministic"));
    }

    #endregion

    #region PROTMOTIF-COMMON-001: R: positions valid; P: each match conforms to its motif pattern; M: more occurrences → ≥ support; D: deterministic

    // FindCommonMotifs scans the curated PROSITE common-motif catalogue over a protein and reports
    // each occurrence (overlapping, ScanProsite style; De Castro et al. 2006).

    private static readonly IReadOnlyDictionary<string, string> MotifNameToRegex =
        ProteinMotifFinder.CommonMotifs.Values
            .GroupBy(m => m.Name)
            .ToDictionary(g => g.Key, g => g.First().RegexPattern);

    /// <summary>
    /// INV-1 (R): every match has valid coordinates and its reported Sequence equals the substring at
    /// those coordinates.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property CommonMotifs_PositionsAndSubstring_AreValid()
    {
        return Prop.ForAll(ProteinArbitrary(30), seq =>
        {
            var matches = ProteinMotifFinder.FindCommonMotifs(seq).ToList();
            bool ok = matches.All(m =>
                m.Start >= 0 && m.Start <= m.End && m.End < seq.Length &&
                seq.Substring(m.Start, m.End - m.Start + 1) == m.Sequence);
            return ok.Label("a common-motif match had invalid coordinates or substring");
        });
    }

    /// <summary>
    /// INV-2 (P): every reported match conforms to its motif's PROSITE-derived regex pattern.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property CommonMotifs_EachMatch_ConformsToPattern()
    {
        return Prop.ForAll(ProteinArbitrary(30), seq =>
        {
            var matches = ProteinMotifFinder.FindCommonMotifs(seq).ToList();
            bool ok = matches.All(m =>
                MotifNameToRegex.TryGetValue(m.MotifName, out string? rx) &&
                System.Text.RegularExpressions.Regex.IsMatch(
                    m.Sequence, "^(?:" + rx + ")$",
                    System.Text.RegularExpressions.RegexOptions.IgnoreCase));
            return ok.Label("a match did not conform to its motif regex");
        });
    }

    /// <summary>
    /// INV-3 (M, support): a motif-bearing protein yields matches, and duplicating it does not reduce
    /// the number of matches (more occurrences → ≥ support).
    /// </summary>
    [Test]
    [Category("Property")]
    public void CommonMotifs_MoreOccurrences_DoNotReduceSupport()
    {
        int single = ProteinMotifFinder.FindCommonMotifs(TestProtein).Count();
        int doubled = ProteinMotifFinder.FindCommonMotifs(TestProtein + TestProtein).Count();

        Assert.Multiple(() =>
        {
            Assert.That(single, Is.GreaterThan(0), "the test protein must contain common motifs");
            Assert.That(doubled, Is.GreaterThanOrEqualTo(single), "more occurrences must not reduce support");
        });
    }

    /// <summary>
    /// INV-4 (D): Common-motif scanning is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property CommonMotifs_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(30), seq =>
        {
            var a = ProteinMotifFinder.FindCommonMotifs(seq).Select(m => (m.Start, m.End, m.MotifName)).ToList();
            var b = ProteinMotifFinder.FindCommonMotifs(seq).Select(m => (m.Start, m.End, m.MotifName)).ToList();
            return a.SequenceEqual(b).Label("FindCommonMotifs must be deterministic");
        });
    }

    #endregion

    #region PROTMOTIF-LC-001: R: region start < end; M: higher complexity threshold → ≥ coverage; D: deterministic

    // FindLowComplexityRegions implements SEG (Wootton & Federhen 1993): a window with Shannon
    // complexity ≤ K1 triggers a region, extended over adjacent windows with complexity ≤ K2. NOTE:
    // because windows are flagged when complexity ≤ threshold, RAISING the threshold flags more, so
    // coverage is monotone increasing in the threshold (the checklist's wording is in the inverse
    // sense). The reported Complexity is the minimum window entropy in the region.

    private static HashSet<int> CoveredResidues(IEnumerable<(int Start, int End, double Complexity)> regions)
    {
        var set = new HashSet<int>();
        foreach (var (s, e, _) in regions)
            for (int p = s; p <= e; p++) set.Add(p);
        return set;
    }

    /// <summary>
    /// INV-1 (R + P): every region has Start &lt; End within bounds, spans at least one window, and its
    /// reported complexity does not exceed the trigger threshold (it is genuinely low-complexity).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property LowComplexity_Regions_AreValidAndLowComplexity()
    {
        return Prop.ForAll(ProteinArbitrary(30), seq =>
        {
            var regions = ProteinMotifFinder.FindLowComplexityRegions(seq).ToList();
            bool ok = regions.All(r =>
                r.Start >= 0 && r.Start < r.End && r.End < seq.Length &&
                r.End - r.Start + 1 >= 12 &&
                r.Complexity <= 2.2 + 1e-9);
            return ok.Label("a low-complexity region was invalid or above the trigger complexity");
        });
    }

    /// <summary>
    /// INV-2 (M): Raising the complexity thresholds never reduces the residues flagged as
    /// low-complexity — the low-threshold coverage is a subset of the high-threshold coverage.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property LowComplexity_HigherThreshold_CoversMore()
    {
        return Prop.ForAll(ProteinArbitrary(30), seq =>
        {
            var low = CoveredResidues(ProteinMotifFinder.FindLowComplexityRegions(seq, 12, 1.0, 1.5));
            var high = CoveredResidues(ProteinMotifFinder.FindLowComplexityRegions(seq, 12, 3.0, 3.5));
            return low.IsSubsetOf(high)
                .Label($"low-threshold coverage ({low.Count}) not ⊆ high-threshold coverage ({high.Count})");
        });
    }

    /// <summary>
    /// INV-3 (P, positive control): a homopolymer run is detected as a low-complexity region with
    /// complexity 0; a maximally diverse window is not flagged at the default thresholds.
    /// </summary>
    [Test]
    [Category("Property")]
    public void LowComplexity_Homopolymer_IsDetected()
    {
        var regions = ProteinMotifFinder.FindLowComplexityRegions(new string('G', 20)).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(regions, Is.Not.Empty, "a homopolymer must be low-complexity");
            Assert.That(regions.Min(r => r.Complexity), Is.EqualTo(0.0).Within(1e-9));
            // 20 distinct amino acids in a 20-residue window → maximal complexity, not flagged.
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions("ACDEFGHIKLMNPQRSTVWY"), Is.Empty);
        });
    }

    /// <summary>
    /// INV-4 (D): Low-complexity detection is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property LowComplexity_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(30), seq =>
            ProteinMotifFinder.FindLowComplexityRegions(seq).SequenceEqual(ProteinMotifFinder.FindLowComplexityRegions(seq))
                .Label("FindLowComplexityRegions must be deterministic"));
    }

    #endregion

    #region PROTMOTIF-PATTERN-001: P: match conforms to pattern; R: positions valid; D: deterministic

    // FindMotifByPattern reports every (overlapping) occurrence of a regex pattern (ScanProsite
    // lookahead style); FindMotifByProsite converts PROSITE notation to a regex first.

    private const string TestPattern = "[AC].[GT]"; // length-3 motif

    /// <summary>
    /// INV-1 (P + R): every match is a length-3 occurrence at valid coordinates whose reported
    /// sequence both equals the substring there and conforms to the pattern.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property PatternMatches_ConformAndHaveValidPositions()
    {
        return Prop.ForAll(ProteinArbitrary(20), seq =>
        {
            var matches = ProteinMotifFinder.FindMotifByPattern(seq, TestPattern).ToList();
            bool ok = matches.All(m =>
                m.Start >= 0 && m.End == m.Start + 2 && m.End < seq.Length &&
                seq.Substring(m.Start, 3) == m.Sequence &&
                System.Text.RegularExpressions.Regex.IsMatch(m.Sequence, "^(?:" + TestPattern + ")$",
                    System.Text.RegularExpressions.RegexOptions.IgnoreCase));
            return ok.Label("a pattern match had invalid positions or did not conform");
        });
    }

    /// <summary>
    /// INV-2 (completeness): the reported start positions are exactly all overlapping occurrences of
    /// the pattern, matched against an independent lookahead scan.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property PatternMatches_AreComplete()
    {
        return Prop.ForAll(ProteinArbitrary(20), seq =>
        {
            var got = ProteinMotifFinder.FindMotifByPattern(seq, TestPattern).Select(m => m.Start).ToList();
            var rx = new System.Text.RegularExpressions.Regex("(?=(" + TestPattern + "))",
                System.Text.RegularExpressions.RegexOptions.IgnoreCase);
            var expected = rx.Matches(seq.ToUpperInvariant()).Select(m => m.Index).ToList();
            return got.SequenceEqual(expected).Label("pattern occurrences incomplete");
        });
    }

    /// <summary>
    /// INV-3 (P, PROSITE): a PROSITE pattern is converted to a regex and its matches conform to that
    /// regex — the N-glycosylation pattern N-{P}-[ST]-{P} is recovered in the test protein.
    /// </summary>
    [Test]
    [Category("Property")]
    public void PrositeMatches_ConformToConvertedRegex()
    {
        const string prosite = "N-{P}-[ST]-{P}";
        string regex = ProteinMotifFinder.ConvertPrositeToRegex(prosite);
        var matches = ProteinMotifFinder.FindMotifByProsite(TestProtein, prosite).ToList();

        Assert.That(matches, Is.Not.Empty, "the test protein contains N-glycosylation sites");
        foreach (var m in matches)
            Assert.That(System.Text.RegularExpressions.Regex.IsMatch(m.Sequence, "^(?:" + regex + ")$",
                System.Text.RegularExpressions.RegexOptions.IgnoreCase), Is.True,
                $"match '{m.Sequence}' does not conform to {prosite}");
    }

    /// <summary>
    /// INV-4 (D): Pattern matching is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property PatternMatches_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(20), seq =>
            ProteinMotifFinder.FindMotifByPattern(seq, TestPattern).Select(m => (m.Start, m.End))
                .SequenceEqual(ProteinMotifFinder.FindMotifByPattern(seq, TestPattern).Select(m => (m.Start, m.End)))
                .Label("FindMotifByPattern must be deterministic"));
    }

    #endregion

    #region PROTMOTIF-SP-001: R: cleavage site ∈ [1, len]; P: N-terminal signal detected; D: deterministic

    // PredictSignalPeptide is von Heijne (1986) / EMBOSS sigcleave weight-matrix cleavage-site
    // prediction. The cleavage position is the 1-based start of the mature protein; the signal
    // sequence is the N-terminal prefix preceding it.

    // UniProt P17644 (ACH2_DROME): a real secreted protein with an N-terminal signal peptide;
    // EMBOSS sigcleave scores 13.739 with the mature protein starting at residue 42.
    private const string Ach2Drome =
        "MAPGCCTTRPRPIALLAHIWRHCKPLCLLLVLLLLCETVQANPDAKRLYDDLLSNYNRLI" +
        "RPVSNNTDTVLVKLGLRLSQLIDLNLKDQILTTNVWLEHEWQDHKFKWDPSEYGGVTELY" +
        "VPSEHIWLPDIVLYNNADGEYVVTTMTKAILHYTGKVVWTPPAIFKSSCEIDVRYFPFDQ" +
        "QTCFMKFGSWTYDGDQIDLKHISQKNDKDNKVEIGIDLREYYPSVEWDILGVPAERHEKY" +
        "YPCCAEPYPDIFFNITLRRKTLFYTVNLIIPCVGISYLSVLVFYLPADSGEKIALCISIL" +
        "LSQTMFFLLISEIIPSTSLALPLLGKYLLFTMLLVGLSVVITIIILNIHYRKPSTHKMRP";

    /// <summary>
    /// INV-1 (R): when a prediction is returned, the cleavage position is in [14,len] (13 upstream residues exist), the signal
    /// sequence is exactly the N-terminal prefix preceding it, and the likely-flag matches the score
    /// threshold.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property SignalPeptide_CleavageAndPrefix_AreValid()
    {
        return Prop.ForAll(ProteinArbitrary(20), seq =>
        {
            var sp = ProteinMotifFinder.PredictSignalPeptide(seq);
            if (sp is null) return true.Label("no prediction (too short)");
            var v = sp.Value;
            bool ok = v.CleavagePosition >= 14 && v.CleavagePosition <= seq.Length
                      && v.SignalSequence == seq.Substring(0, v.CleavagePosition - 1)
                      && v.IsLikelySignalPeptide == (v.Score >= 3.5);
            return ok.Label($"invalid cleavage/prefix/flag: pos={v.CleavagePosition}, len={seq.Length}");
        });
    }

    /// <summary>
    /// The hit list is sorted by score, holds exactly the sites at or above the threshold, starts with the single
    /// prediction, and restricting the search range keeps exactly the hits inside the range.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property SignalPeptide_HitList_IsConsistentWithPredictionAndRange()
    {
        return Prop.ForAll(ProteinArbitrary(20), seq =>
        {
            var all = ProteinMotifFinder.FindSignalPeptideCleavageSites(seq, new(MinWeight: double.MinValue));
            var hits = ProteinMotifFinder.FindSignalPeptideCleavageSites(seq);
            var ranged = ProteinMotifFinder.FindSignalPeptideCleavageSites(seq, new(MinWeight: double.MinValue, SearchLength: 40));
            var best = ProteinMotifFinder.PredictSignalPeptide(seq);

            bool ok = all.Count == (seq.Length < 15 ? 0 : seq.Length - 13)
                      && all.Zip(all.Skip(1), (a, b) => a.Score >= b.Score).All(x => x)
                      && hits.Select(h => h.CleavagePosition).SequenceEqual(all.Where(h => h.Score >= 3.5).Select(h => h.CleavagePosition))
                      && ranged.Select(h => h.CleavagePosition).SequenceEqual(all.Where(h => h.CleavagePosition <= 40).Select(h => h.CleavagePosition))
                      && (best is null ? all.Count == 0 : all[0].CleavagePosition == best.Value.CleavagePosition);
            return ok.Label($"inconsistent hit list for '{seq}'");
        });
    }

    /// <summary>
    /// INV-2 (P, positive control): a real N-terminal signal peptide (P17644) is detected as likely
    /// with cleavage at residue 42, and its signal sequence is the N-terminal prefix.
    /// </summary>
    [Test]
    [Category("Property")]
    public void SignalPeptide_RealSignal_IsDetected()
    {
        var sp = ProteinMotifFinder.PredictSignalPeptide(Ach2Drome);
        Assert.That(sp, Is.Not.Null);
        var v = sp!.Value;
        Assert.Multiple(() =>
        {
            Assert.That(v.IsLikelySignalPeptide, Is.True, "score ≥ 3.5 → likely signal peptide");
            Assert.That(v.CleavagePosition, Is.EqualTo(42), "EMBOSS sigcleave mature start");
            Assert.That(v.SignalSequence, Is.EqualTo(Ach2Drome.Substring(0, 41)), "signal = N-terminal prefix");
        });
    }

    /// <summary>
    /// INV-3 (D + boundary): prediction is deterministic; sequences shorter than the scoring window
    /// return null.
    /// </summary>
    [Test]
    [Category("Property")]
    public void SignalPeptide_DeterministicAndBoundary()
    {
        var a = ProteinMotifFinder.PredictSignalPeptide(Ach2Drome);
        var b = ProteinMotifFinder.PredictSignalPeptide(Ach2Drome);
        Assert.Multiple(() =>
        {
            Assert.That(a, Is.EqualTo(b), "PredictSignalPeptide must be deterministic");
            Assert.That(ProteinMotifFinder.PredictSignalPeptide("MKTLLL"), Is.Null, "too short → null");
        });
    }

    #endregion

    #region PROTMOTIF-TM-001: R: helix length ≥ window; P: hydrophobic stretch detected; M: lower threshold → ≥ coverage; D: deterministic

    // PredictTransmembraneHelices uses the Kyte & Doolittle (1982) hydropathy method: a sliding
    // 19-residue window whose mean hydropathy exceeds the threshold marks a membrane-spanning segment.

    /// <summary>
    /// INV-1 (R): every predicted helix spans at least the window width, has valid positions, and a
    /// peak score at or above the threshold.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Transmembrane_Helices_AreValid()
    {
        return Prop.ForAll(ProteinArbitrary(25), seq =>
        {
            var helices = ProteinMotifFinder.PredictTransmembraneHelices(seq).ToList();
            bool ok = helices.All(h =>
                h.Start >= 0 && h.Start <= h.End && h.End < seq.Length &&
                h.End - h.Start + 1 >= 19 &&
                h.Score >= 1.6 - 1e-9);
            return ok.Label("a TM helix had invalid length/position/score");
        });
    }

    /// <summary>
    /// INV-2 (P): a hydrophobic poly-leucine stretch is detected as a transmembrane helix, while a
    /// charged poly-glutamate stretch (negative hydropathy) is not.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Transmembrane_HydrophobicStretch_IsDetected()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.PredictTransmembraneHelices(new string('L', 25)), Is.Not.Empty,
                "a 25-residue hydrophobic stretch must be a TM helix");
            Assert.That(ProteinMotifFinder.PredictTransmembraneHelices(new string('E', 25)), Is.Empty,
                "a charged stretch has negative hydropathy → no TM helix");
        });
    }

    /// <summary>
    /// INV-3 (M): a lower hydropathy threshold detects at least as much — a moderately hydrophobic
    /// stretch (poly-alanine, KD 1.8) is a helix at threshold 1.6 but not at 2.5.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Transmembrane_LowerThreshold_DetectsMore()
    {
        string ala = new string('A', 25);
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.PredictTransmembraneHelices(ala, 19, 1.6), Is.Not.Empty,
                "poly-Ala (KD 1.8) passes threshold 1.6");
            Assert.That(ProteinMotifFinder.PredictTransmembraneHelices(ala, 19, 2.5), Is.Empty,
                "poly-Ala does not pass the higher threshold 2.5");
        });
    }

    /// <summary>
    /// INV-4 (D): Transmembrane prediction is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Transmembrane_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(25), seq =>
            ProteinMotifFinder.PredictTransmembraneHelices(seq).SequenceEqual(ProteinMotifFinder.PredictTransmembraneHelices(seq))
                .Label("PredictTransmembraneHelices must be deterministic"));
    }

    #endregion

    #region PROTMOTIF-HMM-001: R: Forward ≥ Viterbi (log-odds); R: E-value ≥ 0; D: deterministic given profile

    // Plan7 profile-HMM (HMMER3 Plan7; Eddy 2011). Forward sums the likelihood over ALL full-profile
    // paths, so it can never be below the single best-path Viterbi score (Durbin et al. 1998, §3.2).
    // The bundled SH3 profile (PF00018) is parsed once and scored against random protein sequences.

    private static readonly Lazy<Plan7ProfileHmm> Sh3Profile = new(() =>
        Plan7ProfileHmm.Parse(ReadEmbeddedHmm("PF00018_SH3_1.hmm")));

    private static string ReadEmbeddedHmm(string fileName)
    {
        var asm = typeof(Plan7ProfileHmm).Assembly;
        string resourceName = $"Seqeron.Genomics.Analysis.Resources.{fileName}";
        using var stream = asm.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Missing embedded resource: {resourceName}");
        using var reader = new System.IO.StreamReader(stream);
        return reader.ReadToEnd();
    }

    /// <summary>
    /// INV-1 (R): for every sequence, the Forward log-odds score (sum over all paths) is ≥ the Viterbi
    /// log-odds score (single best path) — the Forward ensemble includes the optimal path as one term.
    /// Source: Durbin et al. (1998) §3.2; HMMER3 (Eddy 2011).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Hmm_ForwardScore_AtLeastViterbiScore()
    {
        return Prop.ForAll(ProteinArbitrary(5), seq =>
        {
            var hmm = Sh3Profile.Value;
            double viterbi = hmm.ViterbiScore(seq);
            double forward = hmm.ForwardScore(seq);
            return (forward >= viterbi - 1e-9).Label($"Forward {forward} < Viterbi {viterbi}");
        });
    }

    /// <summary>
    /// INV-2 (R): both the Viterbi and Forward E-values are non-negative for any finite bit score and
    /// positive database size — E = P·Z with the survival probability P ∈ [0,1] and Z &gt; 0.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Hmm_EValues_AreNonNegative()
    {
        var gen = (from bitsCenti in Gen.Choose(-5000, 5000)
                   from z in Gen.Choose(1, 1_000_000)
                   select (bits: bitsCenti / 100.0, z: (double)z)).ToArbitrary();

        return Prop.ForAll(gen, t =>
        {
            var hmm = Sh3Profile.Value;
            double vE = hmm.ViterbiEValue(t.bits, t.z);
            double fE = hmm.ForwardEValue(t.bits, t.z);
            return (vE >= 0.0 && fE >= 0.0).Label($"E-values negative: Viterbi {vE}, Forward {fE}");
        });
    }

    /// <summary>
    /// INV-3 (D): given a fixed profile, Viterbi and Forward scoring are deterministic functions of the
    /// sequence — identical inputs yield bit-identical scores.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Hmm_Scoring_IsDeterministic()
    {
        return Prop.ForAll(ProteinArbitrary(5), seq =>
        {
            var hmm = Sh3Profile.Value;
            return (hmm.ViterbiScore(seq) == hmm.ViterbiScore(seq)
                    && hmm.ForwardScore(seq) == hmm.ForwardScore(seq))
                .Label("profile-HMM scoring must be deterministic for identical input");
        });
    }

    #endregion
}
