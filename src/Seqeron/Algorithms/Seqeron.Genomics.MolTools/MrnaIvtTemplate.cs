using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.MolTools;

/// <summary>A T7 promoter core (-17..+1) found on the template. Coordinates are 0-based on the supplied (top) strand.</summary>
/// <param name="Start">Forward-strand index of the first base of the matched window (for a reverse-strand hit: of the reverse-complement core).</param>
/// <param name="TranscriptionStart">Forward-strand index of +1, the first RNA nucleotide (forward hit: Start + 17; reverse hit: Start, the complement of the core's last base; the transcript then runs towards lower indices).</param>
/// <param name="IsForwardStrand">True when the core reads on the supplied strand.</param>
/// <param name="Matched">The window read in promoter orientation (5'->3' on the transcribed-strand sense).</param>
/// <param name="Mismatches">Differences to <see cref="MrnaIvtTemplate.T7PromoterCore"/> (<see cref="MrnaIvtTemplate.FindT7Promoters"/>) or to its 17-nt upstream part (<see cref="MrnaIvtTemplate.FindT7PromoterCores"/>).</param>
/// <param name="PlusOneBase">The template base at +1 read in promoter orientation (G for the standard promoter, A for AG-initiated templates; RefSeq NC_001604.1 has A at +1 in phiOL and phi2.5).</param>
public sealed record T7PromoterHit(int Start, int TranscriptionStart, bool IsForwardStrand, string Matched, int Mismatches, char PlusOneBase = 'G');

/// <summary>Kind of premature-termination signal of T7 RNA polymerase.</summary>
public enum IvtTerminationKind
{
    /// <summary>Stable stem-loop followed by a U tract (Tphi type; Macdonald 1993/1994).</summary>
    StemLoopUTract,
    /// <summary>Interrupted U tract UUUUCUUG (PTH type; Macdonald 1994), no stem-loop needed.</summary>
    InterruptedUTract,
    /// <summary>U-rich run without a stem-loop (inefficient terminator; advisory).</summary>
    UracilRun,
}

/// <summary>A termination signal; <c>End</c> is exclusive, 0-based on the transcribed strand; <c>StemFreeEnergy</c> in kcal/mol for stem-loop signals.</summary>
public sealed record IvtTerminationSignal(IvtTerminationKind Kind, int Start, int End, double? StemFreeEnergy);

/// <summary>
/// Thresholds of the termination-signal search. None is published: all are ASSUMPTIONS A1-A3 of MRNA-IVT-001,
/// exposed as parameters. Defaults lie well below the Tphi anchor (15 bp, -22.8 kcal/mol).
/// </summary>
/// <param name="MinUracilRun">Minimum U run for a U-rich flag (both characterised terminators carry six U).</param>
/// <param name="MinStemPairs">Minimum base pairs of the stem.</param>
/// <param name="MaxStemEnergy">Maximum (most positive) stem free energy, kcal/mol.</param>
/// <param name="MaxGapToUTract">Maximum unpaired distance between the stem's 3' arm and the U tract.</param>
public sealed record IvtTerminationOptions(
    int MinUracilRun = 6,
    int MinStemPairs = 6,
    double MaxStemEnergy = -10.0,
    int MaxGapToUTract = 10);

/// <summary>Status of a linearisation candidate.</summary>
public enum LinearizationStatus
{
    /// <summary>One site, run-off at or after the poly(A) end.</summary>
    Eligible,
    /// <summary>The enzyme does not cut the plasmid.</summary>
    NoSite,
    /// <summary>More than one site: the terminal site must be unique (NEB; Grier 2016).</summary>
    MultipleSites,
    /// <summary>Unique site, but the run-off ends inside the transcript before the poly(A).</summary>
    SiteInsideTranscript,
    /// <summary>Unique site whose run-off ends inside the poly(A) tract.</summary>
    TruncatesPolyA,
}

/// <summary>
/// Linearisation assessment for one enzyme. <c>RunOffEnd</c> is the exclusive end of the run-off transcript's template in
/// the supplied coordinates; <c>ExtraBases</c> = RunOffEnd - polyAEnd (non-poly(A) bases appended; negative = truncated).
/// </summary>
public sealed record LinearizationAssessment(
    string Enzyme,
    LinearizationStatus Status,
    int SiteCount,
    int? RunOffEnd,
    int? ExtraBases,
    OverhangType Overhang,
    bool IsTypeIIS,
    bool Dsrna3PrimeOverhangRisk);

/// <summary>Composition of the IVT template checks.</summary>
public sealed record IvtTemplateReport(
    IReadOnlyList<T7PromoterHit> Promoters,
    IReadOnlyList<IvtTerminationSignal> TerminationSignals,
    int ThreePrimeSelfComplementarityStem,
    IReadOnlyList<LinearizationAssessment> Linearization,
    IReadOnlyList<string> Warnings);

/// <summary>
/// In-vitro-transcription template design: T7 promoter placement, premature-termination signals and linearisation-site
/// selection. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// T7 promoter consensus -17..+6 from the 17 annotated promoters of RefSeq NC_001604.1 (Dunn and Studier 1983, J Mol Biol
/// 166:477). Termination: Macdonald, Zhou, McAllister 1993, J Mol Biol 232:1030; Macdonald et al. 1994, J Mol Biol 238.
/// RNA-templated 3' extension: Cazenave and Uhlenbeck 1994, PNAS 91:6972; Gholamalipour et al. 2018, NAR 46:9253.
/// Linearisation: NEB RNA Synthesis Brochure; Mu et al. 2018, NAR 46:5239; Grier et al. 2016, Mol Ther Nucleic Acids 5:e306.
/// Site finding is delegated to <see cref="RestrictionAnalyzer"/> (equal to Biopython 1.89 <c>search</c>); the stem-loop
/// energy to <see cref="RnaSecondaryStructure"/>. Run-off geometry (Evidence "Derivation"): run-off end = top-strand cut -
/// ovhg (ovhg = forward offset - reverse offset; Biopython convention) = position of the bottom-strand cut.
/// ASSUMPTIONS (documented in the TestSpec): A1-A3 thresholds, A4 3'-stem advisory (at least two pairs, loop at least 3),
/// A5 candidate order, A6 transcription direction = strand of the sole promoter (forward when none or ambiguous).
/// </remarks>
public static class MrnaIvtTemplate
{
    /// <summary>T7 promoter core -17..+1 (RefSeq NC_001604.1): the last base is the +1 G.</summary>
    public const string T7PromoterCore = "TAATACGACTCACTATAG";

    /// <summary>T7 promoter consensus -17..+6, column-wise majority of the 17 RefSeq promoters (equals phi6.5, phi9, phi10, phi13, phi17, phiOR).</summary>
    public const string T7PromoterConsensus = "TAATACGACTCACTATAGGGAGA";

    /// <summary>Offset of +1 inside the core (0-based): -17..-1 are 17 bases.</summary>
    public const int T7PromoterPlusOneOffset = 17;

    /// <summary>
    /// The conserved upstream part -17..-1 of the T7 promoter (<c>T7PromoterCore[..17]</c>). +1 is variable: G in the standard
    /// promoter, A in AG-initiated templates (TriLink CleanCap AG: promoter TAATACGACTCACTATA, then +1 = A, +2 = G;
    /// RefSeq NC_001604.1: phiOL and phi2.5 have A at +1, the other 15 of 17 promoters G).
    /// </summary>
    public const string T7PromoterUpstream = "TAATACGACTCACTATA";

    private const string PthMotif = "TTTTCTTG";
    private const int FoldWindow = 60;
    private const int MinThreePrimeStemPairs = 2;
    private const int MinThreePrimeLoop = 3;

    #region promoters

    /// <summary>
    /// Finds the T7 promoter core (-17..+1, +1 = G) on both strands with at most <paramref name="maxMismatches"/> differences.
    /// AG-initiated templates (+1 = A) match only with a mismatch here; use <see cref="FindT7PromoterCores"/> for them.
    /// </summary>
    /// <param name="template">DNA (A, C, G, T; case-insensitive).</param>
    /// <param name="maxMismatches">0..18.</param>
    /// <exception cref="ArgumentNullException">Null template.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT template (U is RNA).</exception>
    /// <exception cref="ArgumentOutOfRangeException">maxMismatches outside 0..18.</exception>
    public static IReadOnlyList<T7PromoterHit> FindT7Promoters(string template, int maxMismatches = 0)
    {
        string t = NormalizeDna(template, nameof(template));
        ArgumentOutOfRangeException.ThrowIfNegative(maxMismatches);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(maxMismatches, T7PromoterCore.Length);
        return ScanCore18(t, maxMismatches);
    }

    /// <summary>
    /// Finds the T7 promoter by its conserved 17-nt upstream part -17..-1 (<see cref="T7PromoterUpstream"/>) on both strands with at
    /// most <paramref name="maxMismatches"/> differences, and records the +1 base, which may be G (standard) or A (AG-initiated
    /// templates: CleanCap AG, BNT162b2). T7 RNA polymerase requires a purine at +1 (Imburgio 2000, Biochemistry 39:10419), so C and T at +1 are not
    /// reported. <see cref="T7PromoterHit.Matched"/> is the 18-nt window (-17..+1) in promoter orientation,
    /// <see cref="T7PromoterHit.Mismatches"/> counts differences in -17..-1 only, <see cref="T7PromoterHit.TranscriptionStart"/> is +1.
    /// </summary>
    /// <param name="template">DNA (A, C, G, T; case-insensitive).</param>
    /// <param name="maxMismatches">0..17.</param>
    /// <exception cref="ArgumentNullException">Null template.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT template (U is RNA).</exception>
    /// <exception cref="ArgumentOutOfRangeException">maxMismatches outside 0..17.</exception>
    public static IReadOnlyList<T7PromoterHit> FindT7PromoterCores(string template, int maxMismatches = 0)
    {
        string t = NormalizeDna(template, nameof(template));
        ArgumentOutOfRangeException.ThrowIfNegative(maxMismatches);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(maxMismatches, T7PromoterUpstream.Length);
        return ScanUpstream17(t, maxMismatches);
    }

    private static List<T7PromoterHit> ScanCore18(string t, int maxMismatches)
    {
        var hits = new List<T7PromoterHit>();
        int n = T7PromoterCore.Length;
        for (int p = 0; p + n <= t.Length; p++)
        {
            int fwd = 0;
            int rev = 0;
            for (int k = 0; k < n; k++)
            {
                if (t[p + k] != T7PromoterCore[k]) fwd++;
                if (Complement(t[p + n - 1 - k]) != T7PromoterCore[k]) rev++;
            }
            if (fwd <= maxMismatches)
                hits.Add(new T7PromoterHit(p, p + T7PromoterPlusOneOffset, true, t.Substring(p, n), fwd, t[p + T7PromoterPlusOneOffset]));
            if (rev <= maxMismatches)
                hits.Add(new T7PromoterHit(p, p, false, ReverseComplement(t.Substring(p, n)), rev, Complement(t[p])));
        }
        return hits;
    }

    private static List<T7PromoterHit> ScanUpstream17(string t, int maxMismatches)
    {
        var hits = new List<T7PromoterHit>();
        int n = T7PromoterCore.Length;
        int up = T7PromoterUpstream.Length;
        for (int p = 0; p + n <= t.Length; p++)
        {
            int fwd = 0;
            int rev = 0;
            for (int k = 0; k < up; k++)
            {
                if (t[p + k] != T7PromoterUpstream[k]) fwd++;
                if (Complement(t[p + n - 1 - k]) != T7PromoterUpstream[k]) rev++;
            }
            char fwdPlusOne = t[p + up];
            char revPlusOne = Complement(t[p]);
            if (fwd <= maxMismatches && fwdPlusOne is 'G' or 'A')
                hits.Add(new T7PromoterHit(p, p + T7PromoterPlusOneOffset, true, t.Substring(p, n), fwd, fwdPlusOne));
            if (rev <= maxMismatches && revPlusOne is 'G' or 'A')
                hits.Add(new T7PromoterHit(p, p, false, ReverseComplement(t.Substring(p, n)), rev, revPlusOne));
        }
        return hits;
    }

    #endregion

    #region termination

    /// <summary>
    /// Finds premature-termination signals of T7 RNA polymerase on a transcribed strand (DNA spelling, U as T).
    /// Stem-loop + U tract (Tphi), the interrupted U tract UUUUCUUG (PTH) and U-rich runs; A-, C- and G-runs are never signals.
    /// </summary>
    /// <param name="transcribedStrand">Transcript in DNA spelling (A, C, G, T).</param>
    /// <param name="options">Thresholds (ASSUMPTIONS A1-A3); null = defaults.</param>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT transcript (U is rejected).</exception>
    public static IReadOnlyList<IvtTerminationSignal> FindTerminationSignals(string transcribedStrand, IvtTerminationOptions? options = null)
    {
        string s = NormalizeDna(transcribedStrand, nameof(transcribedStrand));
        IvtTerminationOptions o = options ?? new IvtTerminationOptions();
        var signals = new List<IvtTerminationSignal>();
        var covered = new List<(int Start, int End)>();

        for (int p = s.IndexOf(PthMotif, StringComparison.Ordinal); p >= 0; p = s.IndexOf(PthMotif, p + 1, StringComparison.Ordinal))
        {
            signals.Add(new IvtTerminationSignal(IvtTerminationKind.InterruptedUTract, p, p + PthMotif.Length, null));
            covered.Add((p, p + PthMotif.Length));
        }

        for (int i = 0; i < s.Length;)
        {
            if (s[i] != 'T') { i++; continue; }
            int j = i;
            while (j < s.Length && s[j] == 'T') j++;
            if (j - i >= o.MinUracilRun && !covered.Exists(c => i < c.End && c.Start < j))
            {
                IvtTerminationSignal? stem = FindStemLoopBeforeUTract(s, i, j, o);
                signals.Add(stem ?? new IvtTerminationSignal(IvtTerminationKind.UracilRun, i, j, null));
            }
            i = j;
        }

        signals.Sort((a, b) => a.Start != b.Start ? a.Start.CompareTo(b.Start) : a.Kind.CompareTo(b.Kind));
        return signals;
    }

    private static IvtTerminationSignal? FindStemLoopBeforeUTract(string s, int uStart, int uEnd, IvtTerminationOptions o)
    {
        int windowEnd = Math.Min(s.Length, uEnd + 1);
        int windowStart = Math.Max(0, windowEnd - FoldWindow);
        string window = s.Substring(windowStart, windowEnd - windowStart);
        var fold = RnaSecondaryStructure.CalculateMfeStructure(window);

        var partner = new int[window.Length];
        Array.Fill(partner, -1);
        foreach (var (a, b) in fold.BasePairs) { partner[a] = b; partner[b] = a; }

        (int I, int J, int Pairs)? best = null;
        for (int i = 0; i < window.Length; i++)
        {
            int j = partner[i];
            if (j <= i) continue;
            if (i > 0 && partner[i - 1] == j + 1) continue; // not the outermost pair of its helix
            int pairs = 1;
            while (i + pairs < window.Length && partner[i + pairs] == j - pairs) pairs++;
            int armEnd = windowStart + j; // 3'-most paired base of the helix's 3' arm
            int gap = Math.Max(0, uStart - armEnd - 1);
            if (pairs < o.MinStemPairs || gap > o.MaxGapToUTract || armEnd >= uEnd) continue;
            if (best is null || pairs > best.Value.Pairs) best = (i, j, pairs);
        }
        if (best is null) return null;

        string stem = window.Substring(best.Value.I, best.Value.J - best.Value.I + 1);
        double energy = RnaSecondaryStructure.CalculateMinimumFreeEnergy(stem);
        if (energy > o.MaxStemEnergy) return null;

        int end = uEnd < s.Length && s[uEnd] == 'G' ? uEnd + 1 : uEnd;
        return new IvtTerminationSignal(IvtTerminationKind.StemLoopUTract, windowStart + best.Value.I, end, energy);
    }

    /// <summary>
    /// Longest stem (at least 2 pairs, hairpin loop at least 3 nt, Watson-Crick or G-U) that closes at the 3' terminus
    /// inside the 3'-terminal window; 0 when none. Advisory (ASSUMPTION A4): 2-3 bp 3'-end hairpins can prime
    /// RNA-templated extension (Gholamalipour 2018; Cazenave and Uhlenbeck 1994).
    /// </summary>
    /// <param name="transcript">Transcript in DNA spelling.</param>
    /// <param name="window">Number of 3'-terminal nucleotides inspected (default 20).</param>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT transcript.</exception>
    /// <exception cref="ArgumentOutOfRangeException">window below 1.</exception>
    public static int ThreePrimeSelfComplementarityStem(string transcript, int window = 20)
    {
        string t = NormalizeDna(transcript, nameof(transcript));
        ArgumentOutOfRangeException.ThrowIfLessThan(window, 1);
        int n = t.Length;
        int lo = Math.Max(0, n - window);
        int best = 0;
        for (int k = MinThreePrimeStemPairs; 2 * k + MinThreePrimeLoop <= n - lo; k++)
        {
            for (int i = lo; i + k + MinThreePrimeLoop <= n - k; i++)
            {
                bool ok = true;
                for (int x = 0; x < k && ok; x++)
                    ok = RnaSecondaryStructure.CanPair(t[i + x] == 'T' ? 'U' : t[i + x], t[n - 1 - x] == 'T' ? 'U' : t[n - 1 - x]);
                if (ok) { best = k; break; }
            }
        }
        return best;
    }

    #endregion

    #region linearisation

    /// <summary>
    /// Assesses linearising the plasmid with one enzyme. The transcript direction is that of the sole T7 promoter
    /// (forward when there is none or both strands carry one; ASSUMPTION A6). Site finding equals Biopython <c>search</c>
    /// (<see cref="RestrictionAnalyzer.FindSites(string, string, MoleculeTopology)"/>).
    /// </summary>
    /// <param name="plasmid">Plasmid, DNA, top strand.</param>
    /// <param name="polyAEnd">Boundary after the poly(A) tract in the transcript direction, as a 0-based boundary index of the supplied strand
    /// (0..length): exclusive end of the tract when the promoter is on the supplied strand; first index of the poly(T) tract when only the
    /// reverse strand carries a promoter.</param>
    /// <param name="enzymeName">Enzyme name (case-insensitive; the 754 REBASE enzymes).</param>
    /// <param name="circular">Plasmid topology (default circular).</param>
    /// <exception cref="ArgumentNullException">Null plasmid or enzyme name.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT plasmid; unknown enzyme.</exception>
    /// <exception cref="ArgumentOutOfRangeException">polyAEnd outside 0..length.</exception>
    public static LinearizationAssessment AssessLinearization(string plasmid, int polyAEnd, string enzymeName, bool circular = true)
    {
        string p = NormalizeDna(plasmid, nameof(plasmid));
        ArgumentOutOfRangeException.ThrowIfNegative(polyAEnd);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(polyAEnd, p.Length);
        RestrictionEnzyme enzyme = ResolveEnzyme(enzymeName);
        var (oriented, orientedEnd, reversed, plusOne) = Orient(p, polyAEnd);
        return Assess(oriented, orientedEnd, reversed, plusOne, enzyme, circular);
    }

    /// <summary>
    /// Eligible linearisation candidates of a panel (default: all REBASE enzymes), ordered by (extra bases = 0 first),
    /// then blunt or 5' overhang before 3' overhang, then extra bases, then enzyme name (ASSUMPTION A5).
    /// </summary>
    /// <param name="plasmid">Plasmid, DNA, top strand.</param>
    /// <param name="polyAEnd">Exclusive 0-based poly(A) end.</param>
    /// <param name="circular">Plasmid topology (default circular).</param>
    /// <param name="enzymeNames">Panel; null = <see cref="RestrictionAnalyzer.RebaseEnzymes"/>.</param>
    /// <exception cref="ArgumentNullException">Null plasmid.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT plasmid; unknown enzyme in the panel.</exception>
    /// <exception cref="ArgumentOutOfRangeException">polyAEnd outside 0..length.</exception>
    public static IReadOnlyList<LinearizationAssessment> FindLinearizationSites(
        string plasmid, int polyAEnd, bool circular = true, IEnumerable<string>? enzymeNames = null)
    {
        string p = NormalizeDna(plasmid, nameof(plasmid));
        ArgumentOutOfRangeException.ThrowIfNegative(polyAEnd);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(polyAEnd, p.Length);
        List<RestrictionEnzyme> panel = enzymeNames is null
            ? RestrictionAnalyzer.RebaseEnzymes.Values.ToList()
            : enzymeNames.Select(ResolveEnzyme).DistinctBy(e => e.Name, StringComparer.Ordinal).ToList();

        var (oriented, orientedEnd, reversed, plusOne) = Orient(p, polyAEnd);
        return panel
            .Select(e => Assess(oriented, orientedEnd, reversed, plusOne, e, circular))
            .Where(a => a.Status == LinearizationStatus.Eligible)
            .OrderBy(a => a.ExtraBases == 0 ? 0 : 1)
            .ThenBy(a => a.Overhang == OverhangType.ThreePrime ? 1 : 0)
            .ThenBy(a => a.ExtraBases)
            .ThenBy(a => a.Enzyme, StringComparer.Ordinal)
            .ToList();
    }

    private static RestrictionEnzyme ResolveEnzyme(string? name)
    {
        ArgumentNullException.ThrowIfNull(name);
        return RestrictionAnalyzer.GetEnzyme(name)
            ?? throw new ArgumentException($"Unknown restriction enzyme '{name}'.", nameof(name));
    }

    /// <summary>
    /// Returns the plasmid in transcript direction (reverse-complemented when only the reverse strand carries a promoter)
    /// and the +1 of the promoter that defines the transcript (the first promoter on the transcript strand; null when none).
    /// </summary>
    private static (string Seq, int PolyAEnd, bool Reversed, int? PlusOne) Orient(string plasmid, int polyAEnd)
    {
        var hits = FindT7PromoterCores(plasmid);
        bool hasForward = hits.Any(h => h.IsForwardStrand);
        bool hasReverse = hits.Any(h => !h.IsForwardStrand);
        bool reversed = hasReverse && !hasForward;
        T7PromoterHit? promoter = hits.FirstOrDefault(h => h.IsForwardStrand != reversed);
        int? plusOne = null;
        if (promoter is not null)
            plusOne = promoter.IsForwardStrand ? promoter.TranscriptionStart : plasmid.Length - 1 - promoter.TranscriptionStart;
        return reversed
            ? (ReverseComplement(plasmid), plasmid.Length - polyAEnd, true, plusOne)
            : (plasmid, polyAEnd, false, plusOne);
    }

    private static int Mod(int value, int modulus) => ((value % modulus) + modulus) % modulus;

    private static LinearizationAssessment Assess(string seq, int polyAEnd, bool reversed, int? plusOne, RestrictionEnzyme enzyme, bool circular)
    {
        bool typeIIS = enzyme.CutPositionForward < 0 || enzyme.CutPositionForward > enzyme.RecognitionLength
            || enzyme.CutPositionReverse < 0 || enzyme.CutPositionReverse > enzyme.RecognitionLength;
        OverhangType overhang = enzyme.OverhangType;
        bool dsRnaRisk = overhang == OverhangType.ThreePrime;

        // One record per site as Biopython search counts it: its single regex alternation reports a window once, as a forward
        // hit when both strands match, and only then drops cuts outside a linear molecule. The window-level preference is
        // therefore read from the circular records (nothing is dropped there), the cuts from the requested topology.
        var records = RestrictionAnalyzer.FindSites(seq, enzyme.Name, circular ? MoleculeTopology.Circular : MoleculeTopology.Linear).ToList();
        var forwardWindows = (circular ? records : RestrictionAnalyzer.FindSites(seq, enzyme.Name, MoleculeTopology.Circular))
            .Where(r => r.IsForwardStrand).Select(r => r.Position).ToHashSet();
        var sites = records
            .Where(r => r.IsForwardStrand || !forwardWindows.Contains(r.Position))
            .GroupBy(r => (r.Position, r.IsSecondCut))
            .Select(g => g.First())
            .ToList();

        LinearizationAssessment Result(LinearizationStatus status, int? runOff, int? extra)
        {
            int? reported = runOff;
            if (runOff is not null && reversed) reported = seq.Length - runOff.Value;
            return new(enzyme.Name, status, sites.Count, reported, extra, overhang, typeIIS, dsRnaRisk);
        }

        if (sites.Count == 0) return Result(LinearizationStatus.NoSite, null, null);
        if (sites.Count > 1) return Result(LinearizationStatus.MultipleSites, null, null);

        RestrictionSite site = sites[0];
        var (fwdOff, revOff) = site.CutOffsets;
        int siteOvhg = fwdOff - revOff;
        int top = site.IsForwardStrand ? site.CutPosition : site.CutPosition + siteOvhg;
        if (circular) top = ((top % seq.Length) + seq.Length) % seq.Length;
        int runOffEnd = top - siteOvhg;

        // Coordinates along the transcript. Linear, or circular without a promoter: the supplied numbering. Circular with a
        // promoter: the polymerase starts at +1 and may pass the origin, so both the poly(A) end and the run-off end are
        // measured from +1 around the circle (U8 F-IVT-1); a site between +1 and the poly(A) end is inside the transcript
        // wherever the origin lies, and a site beyond the poly(A) end is reached after the origin when it lies upstream of +1.
        int polyAPos = polyAEnd;
        int runOffPos = runOffEnd;
        if (circular && plusOne is int start)
        {
            polyAPos = Mod(polyAEnd - start - 1, seq.Length) + 1;
            runOffPos = Mod(runOffEnd - start, seq.Length);
        }
        int extra = runOffPos - polyAPos;

        if (extra >= 0) return Result(LinearizationStatus.Eligible, runOffEnd, extra);

        int runStart = polyAPos;
        for (int i = polyAEnd; i > 0 && seq[i - 1] == 'A'; i--) runStart--;
        return Result(runOffPos > runStart ? LinearizationStatus.TruncatesPolyA : LinearizationStatus.SiteInsideTranscript, runOffEnd, extra);
    }

    #endregion

    #region report

    /// <summary>
    /// Composes promoters, termination signals of the transcript (+1 up to the poly(A) end), the 3'-end stem advisory and the
    /// linearisation candidates; absent promoter or candidates are reported as warnings, not thrown.
    /// </summary>
    /// <param name="plasmid">Plasmid, DNA, top strand.</param>
    /// <param name="polyAEnd">Exclusive 0-based poly(A) end.</param>
    /// <param name="circular">Plasmid topology (default circular).</param>
    /// <exception cref="ArgumentNullException">Null plasmid.</exception>
    /// <exception cref="ArgumentException">Empty or non-ACGT plasmid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">polyAEnd outside 0..length.</exception>
    public static IvtTemplateReport AnalyzeTemplate(string plasmid, int polyAEnd, bool circular = true)
    {
        string p = NormalizeDna(plasmid, nameof(plasmid));
        ArgumentOutOfRangeException.ThrowIfNegative(polyAEnd);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(polyAEnd, p.Length);

        var promoters = FindT7PromoterCores(p);
        var linearization = FindLinearizationSites(p, polyAEnd, circular);
        var warnings = new List<string>();
        var signals = new List<IvtTerminationSignal>();
        int stem = 0;

        var (oriented, orientedEnd, _, plusOne) = Orient(p, polyAEnd);
        if (plusOne is not int start)
        {
            warnings.Add("No T7 promoter (TAATACGACTCACTATA + G or A at +1) found on either strand.");
        }
        else
        {
            string? transcript = null;
            if (start < orientedEnd)
                transcript = oriented.Substring(start, orientedEnd - start);
            else if (circular)
                transcript = string.Concat(oriented.AsSpan(start), oriented.AsSpan(0, orientedEnd)); // the transcript passes the origin
            else
                warnings.Add("The poly(A) end precedes the +1 of the promoter on a linear molecule: no transcript to check.");

            if (transcript is not null)
            {
                signals.AddRange(FindTerminationSignals(transcript));
                if (signals.Count > 0)
                    warnings.Add($"{signals.Count} premature-termination signal(s) in the transcript (Macdonald 1993/1994; the stem-loop, U-run and gap thresholds are ASSUMPTIONS A1-A3 of MRNA-IVT-001).");
                stem = ThreePrimeSelfComplementarityStem(transcript);
                if (stem >= 3)
                    warnings.Add($"The transcript 3' end can fold a {stem}-bp stem: risk of RNA-templated extension (Gholamalipour 2018; ASSUMPTION A4).");
            }
        }
        if (promoters.Count > 1)
            warnings.Add("More than one T7 promoter core on the plasmid.");
        if (linearization.Count == 0)
            warnings.Add("No eligible linearisation enzyme: no unique site at or after the poly(A) end (NEB; Grier 2016).");

        return new IvtTemplateReport(promoters, signals, stem, linearization, warnings);
    }

    #endregion

    #region helpers

    private static string NormalizeDna(string? sequence, string paramName)
    {
        if (sequence is null) throw new ArgumentNullException(paramName);
        if (sequence.Length == 0)
            throw new ArgumentException("Sequence cannot be empty.", paramName);
        string u = sequence.ToUpperInvariant();
        foreach (char c in u)
        {
            if (c is not ('A' or 'C' or 'G' or 'T'))
                throw new ArgumentException($"Sequence must be DNA (A, C, G, T); found '{c}'.", paramName);
        }
        return u;
    }

    private static char Complement(char c) => c switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', _ => 'C' };

    private static string ReverseComplement(string dna)
    {
        var r = new char[dna.Length];
        for (int i = 0; i < dna.Length; i++) r[dna.Length - 1 - i] = Complement(dna[i]);
        return new string(r);
    }

    #endregion
}
