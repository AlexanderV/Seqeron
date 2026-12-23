using System.Globalization;
using System.Runtime.InteropServices;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Provides algorithms for protein motif finding, domain prediction, and pattern matching.
/// </summary>
public static partial class ProteinMotifFinder
{
    #region Records and Types

    /// <summary>
    /// Represents a found protein motif.
    /// </summary>
    /// <param name="Start">0-based index of the first residue of the hit.</param>
    /// <param name="End">0-based index of the last residue of the hit (inclusive).</param>
    /// <param name="Sequence">The matched residues, upper-cased.</param>
    /// <param name="MotifName">Name the caller (or the motif catalog) gave the motif.</param>
    /// <param name="Pattern">Pattern identifier: the <c>patternId</c> argument of
    /// <see cref="FindMotifByPattern(string, string, string, string)"/>, the PROSITE pattern text for
    /// <see cref="FindMotifByProsite(string, string, string)"/>, the accession for <see cref="FindCommonMotifs"/>.</param>
    /// <param name="Score">
    /// Information content of the hit in bits: Σ log2(20/k) over the matched residues, k = number of the 20
    /// standard residues accepted at that position (Schneider &amp; Stephens 1990, with all accepted residues
    /// equally likely). A fixed residue gives log2(20) ≈ 4.32 bits, <c>x</c> gives 0.
    /// </param>
    /// <param name="EValue">
    /// Expected number of random occurrences of the hit's element configuration (same gap lengths) in a sequence of the
    /// same length: (N − L + 1)·Π P, where P is the summed Swiss-Prot frequency of the residues accepted at
    /// a position (Nevill-Manning, Wu &amp; Brutlag 1998: specificity of a motif = product of the position
    /// probabilities under the Swiss-Prot residue distribution; wild card = 1). A hit anchored to a terminus
    /// has one possible position instead of N − L + 1. The count over all gap lengths of a pattern is
    /// <see cref="ExpectedRandomMatches"/>.
    /// </param>
    public readonly record struct MotifMatch(
        int Start,
        int End,
        string Sequence,
        string MotifName,
        string Pattern,
        double Score,
        double EValue)
    {
        /// <summary>
        /// The <c>LevelTag</c> of ps_scan: <c>(0)</c> or <c>(-1)</c> when a pattern hit was evaluated with a mini-profile
        /// (<c>ps_scan.pl -b evaluator.dat</c>, <see cref="PrositeDatabaseScanOptions.Evaluator"/>); <c>null</c> otherwise.
        /// </summary>
        public string? LevelTag { get; init; }
    }

    /// <summary>
    /// Represents a protein domain.
    /// </summary>
    public readonly record struct ProteinDomain(
        string Name,
        string Accession,
        int Start,
        int End,
        double Score,
        string Description);

    /// <summary>
    /// A profile-HMM domain hit: its envelope, the HMMER domain bit <see cref="Score"/> and independent E-value.
    /// </summary>
    /// <param name="Name">Domain family name (e.g. "SH3").</param>
    /// <param name="Accession">Pfam accession (e.g. "PF00018").</param>
    /// <param name="Start">0-based start of the domain envelope (HMMER <c>env from</c> − 1).</param>
    /// <param name="End">0-based inclusive end of the domain envelope (HMMER <c>env to</c> − 1).</param>
    /// <param name="Score">Null2-corrected domain bit score (local Forward log-odds).</param>
    /// <param name="EValue">HMMER i-Evalue E = P·Z (P from the profile's <c>STATS LOCAL FORWARD</c> exponential tail, Z = database size).</param>
    /// <param name="Description">Domain description.</param>
    public readonly record struct ProteinDomainHit(
        string Name,
        string Accession,
        int Start,
        int End,
        double Score,
        double EValue,
        string Description);

    /// <summary>
    /// Represents a PROSITE-style pattern.
    /// </summary>
    public readonly record struct PrositePattern(
        string Accession,
        string Name,
        string Pattern,
        string RegexPattern,
        string Description);

    /// <summary>
    /// Signal-peptide cleavage-site prediction result (von Heijne 1986 weight-matrix method).
    /// </summary>
    /// <param name="CleavagePosition">
    /// 1-based position of the first residue of the mature protein; cleavage occurs between
    /// residue <c>CleavagePosition − 1</c> (position −1) and <c>CleavagePosition</c> (position +1).
    /// </param>
    /// <param name="Score">
    /// von Heijne weight-matrix score at the best site: sum of log-odds weights over positions
    /// −13..+2 (natural log of observed/expected residue frequencies).
    /// </param>
    /// <param name="SignalSequence">Predicted signal peptide (residues 1..<c>CleavagePosition − 1</c>).</param>
    /// <param name="WindowSequence">The scoring window (positions −13..+2) at the site; 14 residues when the
    /// mature protein would be the single last residue, otherwise 15. Shorter for a site that only
    /// <see cref="SignalPeptideScanOptions.TruncatedWindows"/> admits.</param>
    /// <param name="IsLikelySignalPeptide"><c>true</c> when <see cref="Score"/> ≥ the acceptance threshold of the
    /// call (3.5 by default). See <see cref="SignalPeptideScanOptions"/> for what the threshold is worth.</param>
    public readonly record struct SignalPeptide(
        int CleavagePosition,
        double Score,
        string SignalSequence,
        string WindowSequence,
        bool IsLikelySignalPeptide);

    /// <summary>
    /// Scan options of the von Heijne weight-matrix method. The default instance follows EMBOSS
    /// <c>sigcleave</c> (whole chain); <see cref="VonHeijne1986"/> follows the original paper.
    /// </summary>
    /// <remarks>
    /// The published error rates (≈95 % of signal peptides accepted, ≈95 % of other proteins rejected) belong to
    /// the maximum score in the <b>first 40 positions</b>. Scanning the whole chain finds high-scoring sites in
    /// transmembrane and other hydrophobic segments. Measured on 741 human proteins with an experimentally
    /// determined signal peptide and 488 cytosolic human proteins (UniProtKB, 2026-12), eukaryotic matrix, 3.5:
    /// first 40 positions 95 % accepted / 6 % false positives; whole chain 98 % / 55 %.
    /// Use <see cref="VonHeijne1986"/> to decide whether a protein has a signal peptide.
    /// </remarks>
    /// <param name="Prokaryote">Score against the 36-sequence prokaryotic matrix instead of the 161-sequence eukaryotic one.</param>
    /// <param name="MinWeight">Acceptance threshold. PSORT accepts prokaryotic sites from
    /// <see cref="ProkaryoticMinWeight"/> (7.5); <c>sigcleave</c> uses 3.5 for both matrices.</param>
    /// <param name="SearchLength">Last 1-based position that may be the first residue of the mature protein.</param>
    /// <param name="OriginalZeroCounts">
    /// How a zero count at position −3 or −1 is replaced: <c>false</c> = 1e-10 (von Heijne 1987, as in
    /// <c>sigcleave</c>), <c>true</c> = 1/N with N the number of aligned sequences (von Heijne 1986).
    /// </param>
    /// <param name="TruncatedWindows">
    /// <c>true</c> = also score sites with fewer than 13 upstream residues, exactly as <c>sigcleave</c> 6.6.0 does, to reproduce its
    /// report: residue 1 goes into column −13 whatever the site is, so these values do not measure a cleavage site. Sequences
    /// of any length are scored, position 1 can be a site (empty signal sequence), the hit list has no such site before the best site,
    /// and all sums are rounded to <c>float</c>, which in short sequences decides between equal sites.
    /// </param>
    public sealed record SignalPeptideScanOptions(
        bool Prokaryote = false,
        double MinWeight = DefaultMinWeight,
        int SearchLength = int.MaxValue,
        bool OriginalZeroCounts = false,
        bool TruncatedWindows = false)
    {
        /// <summary>
        /// The procedure of von Heijne (1986): sites within the first <see cref="VonHeijneSearchLength"/> positions,
        /// zero counts at −3/−1 replaced by 1/N, threshold 3.5. For bacterial proteins combine it with
        /// <c>Prokaryote = true</c> and <c>MinWeight = ProkaryoticMinWeight</c>.
        /// </summary>
        public static SignalPeptideScanOptions VonHeijne1986 { get; } =
            new(SearchLength: VonHeijneSearchLength, OriginalZeroCounts: true);
    }

    /// <summary>
    /// Pattern-scan options of the PROSITE reference scanner <c>ps_scan</c>. The default value is ps_scan's
    /// default: greedy, overlaps reported, included hits dropped, no sequence X on a residue position.
    /// </summary>
    /// <param name="NonGreedy"><c>-g</c>: ranges <c>(n,m)</c> take as few residues as possible
    /// (the Kleene star stays greedy, as in ps_scan).</param>
    /// <param name="NoOverlaps"><c>-v</c>: continue after the end of a hit instead of one residue after its start.</param>
    /// <param name="AllowIncludes"><c>-i</c>: also report hits that lie entirely inside the previous hit.</param>
    /// <param name="MaxUnknownResidues">
    /// <c>-x</c>: how many X of the sequence may lie on positions that accept specific residues; negative = no
    /// limit. X on <c>x</c> and <c>{...}</c> positions is always accepted and not counted. As in ps_scan, a
    /// non-zero limit lets a (greedy) element extend over X, and a hit above the limit is discarded, not shortened.
    /// ps_scan honours <c>-x</c> for database entries only; a pattern given with <c>-p</c> is always scanned as <c>-x 0</c>.
    /// </param>
    public readonly record struct PrositeScanOptions(
        bool NonGreedy = false,
        bool NoOverlaps = false,
        bool AllowIncludes = false,
        int MaxUnknownResidues = 0);

    #endregion

    #region Common Motif Patterns (PROSITE-style)

    /// <summary>
    /// Common protein motifs in PROSITE format.
    /// PROSITE patterns are the PA lines of <c>prosite.dat</c> release 2026_04; the other entries are consensus
    /// sequences from the literature (inline references).
    /// </summary>
    /// <remarks>
    /// Short consensus patterns match by chance very often: PROSITE flags all its entries here except
    /// PS00018 and PS00028 with <c>SKIP-FLAG=TRUE</c>, and the NES consensus has about 12 % precision
    /// (Xu et al. 2015, PMC4410651). A hit is a candidate site, not evidence of function.
    /// </remarks>
    public static readonly IReadOnlyDictionary<string, PrositePattern> CommonMotifs = new Dictionary<string, PrositePattern>
    {
        // PROSITE PS00001: N-glycosylation site — https://prosite.expasy.org/PS00001
        ["PS00001"] = new("PS00001", "ASN_GLYCOSYLATION", "N-{P}-[ST]-{P}", @"N[^P][ST][^P]", "N-glycosylation site"),

        // PROSITE PS00005: Protein kinase C phosphorylation site — https://prosite.expasy.org/PS00005
        ["PS00005"] = new("PS00005", "PKC_PHOSPHO_SITE", "[ST]-x-[RK]", @"[ST].[RK]", "Protein kinase C phosphorylation site"),

        // PROSITE PS00006: Casein kinase II phosphorylation site — https://prosite.expasy.org/PS00006
        ["PS00006"] = new("PS00006", "CK2_PHOSPHO_SITE", "[ST]-x(2)-[DE]", @"[ST].{2}[DE]", "Casein kinase II phosphorylation site"),

        // PROSITE PS00004: cAMP/cGMP-dependent phosphorylation site — https://prosite.expasy.org/PS00004
        ["PS00004"] = new("PS00004", "CAMP_PHOSPHO_SITE", "[RK](2)-x-[ST]", @"[RK]{2}.[ST]", "cAMP- and cGMP-dependent protein kinase phosphorylation site"),

        // PROSITE PS00007: Tyrosine kinase phosphorylation site 1 — https://prosite.expasy.org/PS00007
        ["PS00007"] = new("PS00007", "TYR_PHOSPHO_SITE_1", "[RK]-x(2)-[DE]-x(3)-Y", @"[RK].{2}[DE].{3}Y", "Tyrosine kinase phosphorylation site 1"),

        // PROSITE PS60007: Tyrosine kinase phosphorylation site 2 (documented with PS00007 in PDOC00007)
        ["PS60007"] = new("PS60007", "TYR_PHOSPHO_SITE_2", "[RK]-x(3)-[DE]-x(2)-Y", @"[RK].{3}[DE].{2}Y", "Tyrosine kinase phosphorylation site 2"),

        // PROSITE PS00008: N-myristoylation site — https://prosite.expasy.org/PS00008
        ["PS00008"] = new("PS00008", "MYRISTYL", "G-{EDRKHPFYW}-x(2)-[STAGCN]-{P}", @"G[^EDRKHPFYW].{2}[STAGCN][^P]", "N-myristoylation site"),

        // PROSITE PS00009: Amidation site — https://prosite.expasy.org/PS00009
        ["PS00009"] = new("PS00009", "AMIDATION", "x-G-[RK]-[RK]", @".G[RK][RK]", "Amidation site"),

        // PROSITE PS00016: Cell attachment sequence (RGD) — https://prosite.expasy.org/PS00016
        ["PS00016"] = new("PS00016", "RGD", "R-G-D", @"RGD", "Cell attachment sequence"),

        // PROSITE PS00017: ATP/GTP-binding site motif A (P-loop) — https://prosite.expasy.org/PS00017
        ["PS00017"] = new("PS00017", "ATP_GTP_A", "[AG]-x(4)-G-K-[ST]", @"[AG].{4}GK[ST]", "ATP/GTP-binding site motif A (P-loop)"),

        // PROSITE PS00018: EF-hand calcium-binding domain — https://prosite.expasy.org/PS00018
        ["PS00018"] = new("PS00018", "EF_HAND_1", "D-{W}-[DNS]-{ILVFYW}-[DENSTG]-[DNQGHRK]-{GP}-[LIVMC]-[DENQSTAGC]-x(2)-[DE]-[LIVMFYW]",
            @"D[^W][DNS][^ILVFYW][DENSTG][DNQGHRK][^GP][LIVMC][DENQSTAGC].{2}[DE][LIVMFYW]", "EF-hand calcium-binding domain"),

        // PROSITE PS00028: Zinc finger C2H2 type — https://prosite.expasy.org/PS00028
        ["PS00028"] = new("PS00028", "ZINC_FINGER_C2H2_1", "C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H",
            @"C.{2,4}C.{3}[LIVMFYWC].{8}H.{3,5}H", "Zinc finger C2H2 type"),

        // PROSITE PS00029: Leucine zipper pattern — https://prosite.expasy.org/PS00029
        ["PS00029"] = new("PS00029", "LEUCINE_ZIPPER", "L-x(6)-L-x(6)-L-x(6)-L", @"L.{6}L.{6}L.{6}L", "Leucine zipper pattern"),

        // NLS — Monopartite nuclear localization signal
        // Loose consensus K(K/R)X(K/R), Lys required at P1 (Lange et al. 2007, JBC 282:5101-5, PMC4502416;
        // proposed by Chelsky et al. 1989, Mol Cell Biol 9:2487-92)
        ["NLS1"] = new("NLS1", "NLS_MONOPARTITE", "K-[KR]-x-[KR]", @"K[KR].[KR]", "Monopartite nuclear localization signal"),

        // NES — Nuclear export signal (CRM1-dependent)
        // Φ1-x(2,3)-Φ2-x(2,3)-Φ3-x-Φ4, Φ = L, I, V, F or M (la Cour et al. 2004, Protein Eng Des Sel
        // 17:527-536, as restated by Xu et al. 2015, PMC4410651)
        ["NES1"] = new("NES1", "NES", "[LIVFM]-x(2,3)-[LIVFM]-x(2,3)-[LIVFM]-x-[LIVFM]", @"[LIVFM].{2,3}[LIVFM].{2,3}[LIVFM].[LIVFM]", "Nuclear export signal"),

        // SIM — SUMO-interacting motif, hydrophobic core Ψ-x-Ψ-Ψ with Ψ = I, L or V (Hecker et al. 2006,
        // JBC 281:16117-27). The acidic residues that flank the core in many SIMs are not part of the pattern.
        ["SIM1"] = new("SIM1", "SUMO_INTERACTION", "[VIL]-x-[VIL]-[VIL]", @"[VIL].[VIL][VIL]", "SUMO interaction motif"),

        // SIM, inverted core Ψ-Ψ-x-Ψ, e.g. "IVDV" of TTRAP/TDP2 (Hecker et al. 2006)
        ["SIM2"] = new("SIM2", "SUMO_INTERACTION_INVERTED", "[VIL]-[VIL]-x-[VIL]", @"[VIL][VIL].[VIL]", "SUMO interaction motif, inverted core"),

        // WW domain binding motif — PY motif
        // Core PPxY of the preliminary consensus XPPXY (Chen & Sudol 1995, PNAS 92:7819-23); ELM LIG_WW_1 = PP.Y
        ["WW1"] = new("WW1", "WW_BINDING", "P-P-x-Y", @"PP.Y", "WW domain binding motif (PY motif)"),

        // SH3 domain binding motif class I
        // Consensus +xxPxxP, + = basic residue (Mayer 2001, J Cell Sci 114:1253-63); ELM LIG_SH3_1 also accepts Y
        ["SH3_1"] = new("SH3_1", "SH3_BINDING_1", "[RK]-x(2)-P-x(2)-P", @"[RK].{2}P.{2}P", "SH3 domain binding motif class I"),

        // SH3 domain binding motif class II
        // Consensus PxxPx+, + = R or K (Mayer 2001; Aitio et al. 2008 as restated by ELM); ELM LIG_SH3_2 = P..P.[KR]
        ["SH3_2"] = new("SH3_2", "SH3_BINDING_2", "P-x(2)-P-x-[RK]", @"P.{2}P.[RK]", "SH3 domain binding motif class II"),
    };

    #endregion

    #region Motif Finding

    /// <summary>
    /// Finds all occurrences of the <see cref="CommonMotifs"/> in a protein sequence, scanned as
    /// <see cref="FindMotifByProsite(string, string, string)"/> does (including the <c>B</c>/<c>Z</c> ambiguity codes).
    /// </summary>
    public static IEnumerable<MotifMatch> FindCommonMotifs(string proteinSequence)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            yield break;

        foreach (var motif in CommonMotifs.Values)
        {
            foreach (var match in ScanProsite(proteinSequence, motif.Pattern, default, acceptUnknown: false, motif.Name, motif.Accession))
            {
                yield return match;
            }
        }
    }

    /// <summary>
    /// Time budget of one regex search with the backtracking engine. When it is exceeded the search is
    /// repeated with the linear-time engine (see <see cref="PatternRegex.Match"/>).
    /// </summary>
    private static readonly TimeSpan RegexMatchTimeout = TimeSpan.FromSeconds(2);

    /// <summary>
    /// Finds all occurrences of a regular expression in a protein sequence with the default match semantics
    /// of the PROSITE reference scanner <c>ps_scan</c> / ScanProsite (De Castro et al. 2006; Gattiker et al.
    /// 2002): <b>overlaps allowed</b> (the scan restarts one residue after the start of each hit) and
    /// <b>included matches suppressed</b> (a hit whose end does not extend beyond the end of the previously
    /// reported hit is not reported). Source: <c>ps_scan.pl</c> <c>scanPattern</c>.
    /// </summary>
    /// <remarks>
    /// The pattern is an ordinary .NET regular expression matched case-insensitively: letters are literal, so
    /// <c>B</c>, <c>Z</c> and <c>X</c> have no ambiguity meaning here (use
    /// <see cref="FindMotifByProsite(string, string, string)"/> for that). Zero-length matches are not hits.
    /// A null/empty sequence or pattern, or a pattern that does not compile, gives no hits.
    /// Back-references count as fixed residues in <c>Score</c>.
    /// </remarks>
    /// <param name="proteinSequence">Protein sequence, any case.</param>
    /// <param name="regexPattern">.NET regular expression.</param>
    /// <param name="motifName">Copied to <see cref="MotifMatch.MotifName"/>.</param>
    /// <param name="patternId">Copied to <see cref="MotifMatch.Pattern"/>.</param>
    /// <exception cref="RegexMatchTimeoutException">
    /// Thrown while enumerating when the pattern backtracks catastrophically and uses a construct that the
    /// linear-time engine cannot run (back-reference, lookaround, atomic group, conditional).
    /// </exception>
    public static IEnumerable<MotifMatch> FindMotifByPattern(
        string proteinSequence,
        string regexPattern,
        string motifName = "Custom",
        string patternId = "") =>
        FindMotifByPattern(proteinSequence, regexPattern, noOverlaps: false, allowIncludes: false, motifName, patternId);

    /// <summary>
    /// <see cref="FindMotifByPattern(string, string, string, string)"/> with the ps_scan options <c>-v</c>
    /// (<paramref name="noOverlaps"/>) and <c>-i</c> (<paramref name="allowIncludes"/>). Greediness is part of
    /// the regular expression itself (<c>{2,4}?</c>).
    /// </summary>
    public static IEnumerable<MotifMatch> FindMotifByPattern(
        string proteinSequence,
        string regexPattern,
        bool noOverlaps,
        bool allowIncludes,
        string motifName = "Custom",
        string patternId = "") =>
        Scan(proteinSequence, regexPattern, ignoreCase: true,
            new PrositeScanOptions(NoOverlaps: noOverlaps, AllowIncludes: allowIncludes, MaxUnknownResidues: -1),
            restartAtNTerminus: false, motifName, patternId);

    /// <summary>Port of the ps_scan <c>scanPattern</c> loop.</summary>
    /// <param name="restartAtNTerminus">
    /// ps_scan resumes on the rest of the sequence, whose first residue satisfies <c>^</c> again.
    /// </param>
    private static IEnumerable<MotifMatch> Scan(
        string proteinSequence,
        string regexPattern,
        bool ignoreCase,
        PrositeScanOptions options,
        bool restartAtNTerminus,
        string motifName,
        string patternId)
    {
        if (string.IsNullOrEmpty(proteinSequence) || string.IsNullOrEmpty(regexPattern))
            yield break;

        if (!PatternRegex.TryCreate(regexPattern, ignoreCase, out PatternRegex? regex))
            yield break;

        string upper = SequenceCase.ToUpperAscii(proteinSequence);
        int position = 0;
        int previousStop = 0; // exclusive end of the last reported hit

        while (position < upper.Length)
        {
            Match match = regex.Match(upper, position, restartAtNTerminus);
            if (!match.Success)
                yield break;

            if (match.Length == 0)
            {
                position = match.Index + 1;
                continue;
            }

            int stop = match.Index + match.Length;
            position = options.NoOverlaps ? stop : match.Index + 1;

            if (!options.AllowIncludes && stop <= previousStop)
                continue;
            if (options.MaxUnknownResidues >= 0 && regex.CountUnknownResidues(match) > options.MaxUnknownResidues)
                continue;
            previousStop = stop;

            (double score, double eValue) = regex.Evaluate(match, upper.Length);
            yield return new MotifMatch(match.Index, stop - 1, match.Value, motifName, patternId, score, eValue);
        }
    }

    /// <summary>
    /// Finds motif occurrences using PROSITE pattern syntax, reproducing the PROSITE reference
    /// scanner <c>ps_scan</c> / ScanProsite with its default options: IUBMB <c>B</c> = Asx and
    /// <c>Z</c> = Glx are recognised in the sequence and in the pattern
    /// (<see cref="ConvertPrositeToRegex(string, bool)"/>), matching is greedy, overlapping hits are reported
    /// and hits included in the previous one are not.
    /// </summary>
    /// <remarks>
    /// Source: <c>ps_scan.pl</c> <c>prositeToRegexp</c> / <c>scanPattern</c> (ebi-pf-team/interproscan,
    /// support-mini-x86-32/bin/prosite/ps_scan.pl) and the ps_scan README
    /// ("The ps_scan program will produce a match if the sequence has a 'B' and the pattern allows
    /// either a 'D' or a 'N', or both (and similarly for Z)"). An <c>X</c> in the sequence is
    /// matched only by pattern positions that accept any residue (<c>x</c>) or by exclusions
    /// <c>{...}</c>, as in ps_scan for user patterns (<c>-p</c>) and with <c>-x 0</c>.
    /// A bracketed terminus (<c>[&lt;A]</c>) is also satisfied at the residue after the start of the previous
    /// hit, inside the protein, because ps_scan resumes on the cut sequence: <c>[&lt;A]-C</c> hits every C of
    /// <c>CCC</c>. No PROSITE entry uses that form; a leading <c>&lt;</c> matches at the N-terminus only.
    /// A null/empty sequence or pattern gives no hits.
    /// </remarks>
    /// <param name="proteinSequence">Protein sequence, any case.</param>
    /// <param name="prositePattern">PROSITE pattern; copied to <see cref="MotifMatch.Pattern"/>.</param>
    /// <param name="motifName">Copied to <see cref="MotifMatch.MotifName"/>.</param>
    /// <exception cref="FormatException">The pattern is not valid PROSITE syntax.</exception>
    public static IEnumerable<MotifMatch> FindMotifByProsite(
        string proteinSequence,
        string prositePattern,
        string motifName = "Custom") =>
        ScanProsite(proteinSequence, prositePattern, default, acceptUnknown: false, motifName, prositePattern);

    /// <summary>
    /// <see cref="FindMotifByProsite(string, string, string)"/> with the ps_scan pattern options
    /// <c>-g</c>, <c>-v</c>, <c>-i</c> and <c>-x</c>.
    /// </summary>
    /// <exception cref="FormatException">The pattern is not valid PROSITE syntax.</exception>
    public static IEnumerable<MotifMatch> FindMotifByProsite(
        string proteinSequence,
        string prositePattern,
        PrositeScanOptions options,
        string motifName = "Custom") =>
        ScanProsite(proteinSequence, prositePattern, options, acceptUnknown: options.MaxUnknownResidues != 0, motifName, prositePattern);

    // acceptUnknown: residue positions match a sequence X (ps_scan adds X to every accepted set unless -x 0 is given).
    // Not an iterator: a malformed pattern throws at call time, not on first enumeration.
    private static IEnumerable<MotifMatch> ScanProsite(
        string proteinSequence, string prositePattern, PrositeScanOptions options, bool acceptUnknown, string motifName, string patternId)
    {
        string regex = ToRegex(prositePattern, matchAmbiguityCodes: true, acceptUnknown, options.NonGreedy);
        // ps_scan stops after the first hit of a pattern that starts with '<'.
        bool restartAtNTerminus = !regex.StartsWith('^');
        return Scan(proteinSequence, regex, ignoreCase: false, options, restartAtNTerminus, motifName, patternId);
    }

    /// <summary>
    /// Expected number of random matches of a PROSITE pattern in <paramref name="residueCount"/> residues, the
    /// statistic ScanProsite prints for a user pattern ("Approximate number of expected random matches in
    /// ~ 100'000 sequences (50'000'000 residues)").
    /// </summary>
    /// <remarks>
    /// Residues are independent with the Swiss-Prot composition. A position matches with the summed frequency of
    /// its accepted residues, a wild card with probability 1 (Nevill-Manning, Wu &amp; Brutlag 1998 PNAS
    /// 95:5865), and the expectation is the sum, over all combinations of gap lengths, of start positions ×
    /// probability; terminus anchors leave one position. For a variable-length pattern this counts every gap
    /// combination, hence is an upper bound for the number of hits left after the included-hit rule.
    /// ScanProsite does not publish the composition release it uses; HMMER's Swiss-Prot averages are used
    /// here, so its printed values are reproduced to about 15 %.
    /// Time is linear in the longest possible match (at most <paramref name="residueCount"/>) times the number of
    /// elements, whatever the repetition ranges; memory grows with the bounded repetitions only, not with a
    /// Kleene star.
    /// </remarks>
    /// <param name="prositePattern">PROSITE pattern; null/empty gives 0.</param>
    /// <param name="residueCount">Length of the random text, e.g. 50 000 000.</param>
    /// <exception cref="FormatException">The pattern is not valid PROSITE syntax.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="residueCount"/> is negative, or a bounded repetition of <paramref name="prositePattern"/>
    /// that fits in the text is longer than <see cref="MaxExpectedMatchRepeat"/>.
    /// </exception>
    public static double ExpectedRandomMatches(string prositePattern, int residueCount)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(residueCount);
        List<PrositeElement> elements = ParseProsite(prositePattern);

        long shortest = 0, longest = 0;
        foreach (PrositeElement element in elements)
        {
            if (!element.NTerminus && !element.CTerminus) // "[G>]" can also match without consuming a residue
                shortest += element.Min;
            longest = Math.Min(residueCount, longest + element.Max);
        }

        if (shortest > residueCount)
            return 0;

        foreach (PrositeElement element in elements)
        {
            if (element.Consumes && !element.IsKleene && Math.Min(element.Max, longest) > MaxExpectedMatchRepeat)
                throw new ArgumentOutOfRangeException(nameof(prositePattern),
                    $"A repetition longer than {MaxExpectedMatchRepeat} residues is not supported.");
        }

        // The length distribution is streamed: at step L, weights[anchors] is the summed probability of the gap
        // combinations of total length L; anchors: bit 0 = starts at the N-terminus, bit 1 = ends at the C-terminus.
        const int AnchorStates = 4;
        var repeats = new RepeatSum?[elements.Count, AnchorStates];
        Span<double> weights = stackalloc double[AnchorStates];
        Span<double> next = stackalloc double[AnchorStates];
        double expected = 0;

        for (long length = 0; length <= longest; length++)
        {
            weights.Clear();
            weights[0] = length == 0 ? 1 : 0;

            for (int index = 0; index < elements.Count; index++)
            {
                ref readonly PrositeElement element = ref CollectionsMarshal.AsSpan(elements)[index];
                next.Clear();
                for (int anchors = 0; anchors < AnchorStates; anchors++)
                {
                    double weight = weights[anchors];
                    if (weight == 0 && repeats[index, anchors] is null)
                        continue; // unreachable so far: nothing to add
                    if (element.Consumes)
                    {
                        if ((anchors & CTerminal) == 0)
                        {
                            // Created at the first non-zero input: the earlier inputs are all zero.
                            RepeatSum? repeat = repeats[index, anchors];
                            if (repeat is null && weight != 0)
                                repeats[index, anchors] = repeat = new RepeatSum(element, longest);
                            if (repeat is not null)
                                next[anchors] += repeat.Next(weight);
                        }
                        else if (element.Min == 0)
                        {
                            next[anchors] += weight; // nothing can follow the C-terminus
                        }
                    }

                    if (element.NTerminus && length == 0)
                        next[anchors | NTerminal] += weight;
                    if (element.CTerminus)
                        next[anchors | CTerminal] += weight;
                }

                next.CopyTo(weights);
            }

            if (length == 0)
                continue;

            for (int anchors = 0; anchors < AnchorStates; anchors++)
            {
                double positions = anchors switch
                {
                    0 => (double)residueCount - length + 1,
                    3 => length == residueCount ? 1 : 0,
                    _ => 1,
                };
                expected += positions * weights[anchors];
            }
        }

        return expected;
    }

    /// <summary>
    /// Longest bounded repetition <see cref="ExpectedRandomMatches"/> evaluates (it keeps that many terms in memory).
    /// A Kleene star has no such limit.
    /// </summary>
    public const int MaxExpectedMatchRepeat = 100_000_000;

    private const int NTerminal = 1;
    private const int CTerminal = 2;

    /// <summary>
    /// Appends one repeated element to a length distribution, one length at a time:
    /// <c>out[L] = Σ p^r · in[L − r]</c> over the repeat counts r, in amortized constant time per length.
    /// A Kleene star is the geometric recursion <c>out[L] = in[L] + p · out[L − 1]</c>. A bounded range [m, n] is
    /// <c>p^m · T[L − m]</c> with T a geometric sum over the last n − m + 1 inputs, kept block-wise (prefix sum of the
    /// current block plus suffix sum of the previous one) so that no terms are ever subtracted.
    /// </summary>
    private sealed class RepeatSum
    {
        private readonly double _probability;
        private readonly double _minWeight;
        private readonly double[] _delay;  // the last m inputs
        private readonly double[] _block;  // inputs of the current block; empty for a Kleene star
        private readonly double[] _suffix; // _suffix[k] = Σ_{t ≥ k} p^(width − 1 − t) · previous[t]
        private int _delayAt;
        private int _at;
        private double _prefix;
        private double _power;
        private readonly bool _kleene;
        private readonly bool _empty;

        public RepeatSum(PrositeElement element, long longest)
        {
            _probability = element.AcceptanceProbability();
            _power = _probability;
            _kleene = element.IsKleene;
            long max = Math.Min(element.Max, longest);
            _empty = element.Min > max;
            bool bounded = !_kleene && !_empty;
            _minWeight = bounded ? Math.Pow(_probability, element.Min) : 0;
            _delay = bounded ? new double[element.Min] : [];
            _block = bounded ? new double[max - element.Min + 1] : [];
            _suffix = bounded ? new double[_block.Length] : [];
        }

        public double Next(double input)
        {
            if (_kleene)
                return _prefix = input + _probability * _prefix;
            if (_empty)
                return 0;

            if (_delay.Length > 0)
            {
                (input, _delay[_delayAt]) = (_delay[_delayAt], input);
                _delayAt = (_delayAt + 1) % _delay.Length;
            }

            _prefix = _at == 0 ? input : input + _probability * _prefix;
            _block[_at] = input;
            double sum = _prefix;
            if (_at + 1 < _block.Length)
            {
                sum += _power * _suffix[_at + 1]; // _power = p^(_at + 1)
                _power *= _probability;
                _at++;
            }
            else
            {
                double suffix = 0, weight = 1;
                for (int t = _block.Length - 1; t >= 0; t--)
                {
                    suffix += weight * _block[t];
                    _suffix[t] = suffix;
                    weight *= _probability;
                }

                _at = 0;
                _power = _probability;
            }

            return _minWeight * sum;
        }
    }

    /// <summary>
    /// Converts a PROSITE pattern (PA-line syntax, PROSITE User Manual §IV.E / ScanProsite
    /// documentation) to an equivalent .NET regular expression. Residue letters are translated
    /// literally; see <see cref="ConvertPrositeToRegex(string, bool)"/> for the ps_scan
    /// ambiguity-aware (B/Z) translation.
    /// </summary>
    /// <exception cref="FormatException">The pattern is not valid PROSITE syntax.</exception>
    public static string ConvertPrositeToRegex(string prositePattern) =>
        ConvertPrositeToRegex(prositePattern, matchAmbiguityCodes: false);

    /// <summary>
    /// Converts a PROSITE pattern to a .NET regular expression with the tokenizing grammar of
    /// the PROSITE reference scanner <c>ps_scan.pl</c> (<c>prositeToRegexp</c>):
    /// an element is a residue letter, <c>x</c> (any residue), <c>[...]</c> (any of) or
    /// <c>{...}</c> (none of), optionally followed by a repetition <c>(n)</c> / <c>(n,m)</c> or the
    /// ScanProsite extended-syntax Kleene star <c>*</c> (e.g. <c>&lt;{C}*&gt;</c>, "sequences without
    /// Cys"); <c>-</c> separates elements; <c>&lt;</c>/<c>&gt;</c> anchor to the N-/C-terminus, also
    /// inside the terminal bracket (<c>[G&gt;]</c> = G or C-terminus, PS00267/PS00539); a period
    /// ends the pattern.
    /// </summary>
    /// <param name="prositePattern">PROSITE pattern; null/empty converts to the empty string.</param>
    /// <param name="matchAmbiguityCodes">
    /// When true, apply ps_scan's IUBMB ambiguity handling: a pattern <c>B</c> accepts N/D/B and
    /// <c>Z</c> accepts Q/E/Z; a pattern position accepting N or D also accepts a sequence
    /// <c>B</c>, and one accepting Q or E also accepts <c>Z</c>; an exclusion of <c>B</c>
    /// (<c>Z</c>) excludes N, D, B (Q, E, Z).
    /// </param>
    /// <exception cref="FormatException">
    /// Unsupported character, unterminated or empty <c>[...]</c>/<c>{...}</c>, malformed
    /// repetition, or a repetition/<c>*</c> not following an element (ps_scan: "Parsing error").
    /// </exception>
    public static string ConvertPrositeToRegex(string prositePattern, bool matchAmbiguityCodes) =>
        ToRegex(prositePattern, matchAmbiguityCodes, acceptUnknown: false, nonGreedy: false);

    private static string ToRegex(string prositePattern, bool matchAmbiguityCodes, bool acceptUnknown, bool nonGreedy)
    {
        var sb = new StringBuilder();
        foreach (PrositeElement element in ParseProsite(prositePattern))
        {
            sb.Append(ElementToRegex(element, matchAmbiguityCodes, acceptUnknown));
            sb.Append(element.Quantifier);
            if (nonGreedy && element.Quantifier.EndsWith('}'))
                sb.Append('?');
        }

        return sb.ToString();
    }

    /// <summary>
    /// One pattern element: an accepted (<c>A</c>, <c>x</c>, <c>[...]</c>) or excluded (<c>{...}</c>) residue set
    /// with its repetition, and/or a terminus anchor.
    /// </summary>
    private readonly record struct PrositeElement(
        string Letters, bool Excluded, bool Bracketed, bool NTerminus, bool CTerminus, string Quantifier, int Min, int Max)
    {
        public bool Consumes => Letters.Length > 0;

        public bool IsWildcard => Letters == ".";

        /// <summary>Repeated with <c>*</c>; a numeric repetition may also have <see cref="Max"/> = int.MaxValue.</summary>
        public bool IsKleene => Quantifier == "*";

        /// <summary>Summed Swiss-Prot frequency of the standard residues this element accepts.</summary>
        public double AcceptanceProbability()
        {
            if (IsWildcard)
                return Excluded ? 0 : 1;
            double sum = 0;
            foreach (char residue in ExpandAmbiguityCodes(Letters, Excluded).Distinct())
                sum += ResidueProbability(residue);
            return Excluded ? 1 - sum : sum;
        }
    }

    /// <summary>Tokenizer of ps_scan.pl <c>prositeToRegexp</c>; null/empty gives no elements.</summary>
    private static List<PrositeElement> ParseProsite(string prositePattern)
    {
        var elements = new List<PrositeElement>();
        if (string.IsNullOrEmpty(prositePattern))
            return elements;

        int i = 0;

        while (i < prositePattern.Length)
        {
            char c = prositePattern[i];

            if (c == '.')
                break; // PROSITE User Manual: a period ends the pattern.

            if (c == '-')
            {
                i++;
                continue;
            }

            if (c is '<' or '>')
            {
                elements.Add(new PrositeElement("", false, false, c == '<', c == '>', "", 0, 0));
                i++;
                continue;
            }

            string state;
            bool excluded = false;
            if (c == '[' || c == '{')
            {
                char close = c == '[' ? ']' : '}';
                excluded = c == '{';
                int end = prositePattern.IndexOf(close, i + 1);
                if (end < 0)
                    throw PrositeFormatError(prositePattern, i, $"unterminated '{c}'");
                state = prositePattern.Substring(i + 1, end - i - 1);
                if (state.Length == 0)
                    throw PrositeFormatError(prositePattern, i, $"empty '{c}{close}' element");
                foreach (char s in state)
                {
                    if (!char.IsAsciiLetter(s) && !(!excluded && (s == '<' || s == '>')))
                        throw PrositeFormatError(prositePattern, i, $"invalid character '{s}' inside '{c}{close}'");
                }
                i = end + 1;
            }
            else if (char.IsAsciiLetter(c))
            {
                state = c.ToString();
                i++;
            }
            else
            {
                throw PrositeFormatError(prositePattern, i, $"unsupported construct '{c}'");
            }

            string quantifier = "";
            int min = 1;
            int max = 1;
            if (i < prositePattern.Length && prositePattern[i] == '(')
            {
                int end = prositePattern.IndexOf(')', i + 1);
                if (end < 0)
                    throw PrositeFormatError(prositePattern, i, "unterminated '('");
                string range = prositePattern.Substring(i + 1, end - i - 1);
                Match repetition = RepetitionRegex.Match(range);
                if (!repetition.Success
                    || !int.TryParse(repetition.Groups["min"].ValueSpan, NumberStyles.None, CultureInfo.InvariantCulture, out min))
                    throw PrositeFormatError(prositePattern, i, $"malformed repetition '({range})'");
                max = min;
                if (repetition.Groups["max"].Success
                    && (!int.TryParse(repetition.Groups["max"].ValueSpan, NumberStyles.None, CultureInfo.InvariantCulture, out max)
                        || max < min))
                    throw PrositeFormatError(prositePattern, i, $"malformed repetition '({range})'");
                quantifier = "{" + range + "}";
                i = end + 1;
            }
            else if (i < prositePattern.Length && prositePattern[i] == '*')
            {
                quantifier = "*";
                min = 0;
                max = int.MaxValue;
                i++;
            }

            string letters = SequenceCase.ToUpperAscii(state.Replace(">", "").Replace("<", ""));
            if (letters.Contains('X'))
                letters = "."; // ps_scan: an element containing 'x' (either case) accepts any residue.
            elements.Add(new PrositeElement(letters, excluded, Bracketed: c is '[' or '{',
                state.Contains('<'), state.Contains('>'), quantifier, min, max));
        }

        return elements;
    }

    /// <summary>Repetition body: <c>n</c> or <c>n,m</c>.</summary>
    private static readonly Regex RepetitionRegex = new(@"^(?<min>[0-9]+)(?:,(?<max>[0-9]+))?\z", RegexOptions.CultureInvariant);

    private static FormatException PrositeFormatError(string pattern, int position, string reason) =>
        new($"Unsupported PROSITE construct in pattern \"{pattern}\" at position {position}: {reason}. Supported " +
            "grammar: residue letters, x, [...], {...}, each optionally followed by (n), (n,m) or " +
            "'*'; '-' separators; '<' / '>' terminus anchors (also inside the terminal [...]); " +
            "'.' terminator.");

    /// <summary>Translates one PROSITE element to regex, without its repetition (ps_scan <c>prositeToRegexp</c>).</summary>
    private static string ElementToRegex(PrositeElement element, bool matchAmbiguityCodes, bool acceptUnknown)
    {
        string letters = element.Letters;
        if (element.Consumes && !element.IsWildcard)
        {
            if (matchAmbiguityCodes)
                letters = ExpandAmbiguityCodes(letters, element.Excluded);
            if (acceptUnknown && !element.Excluded)
                letters += "X";
        }

        string core;
        if (letters.Length == 0)
            core = "";
        else if (element.Excluded)
            core = "[^" + letters + "]";
        else if (element.IsWildcard)
            core = ".";
        else if (letters.Length > 1 || (element.Bracketed && !element.CTerminus && !element.NTerminus))
            core = "[" + letters + "]";
        else
            core = letters;

        if (element.CTerminus)
            return core.Length == 0 ? "$" : "(?:" + core + "|$)";
        if (element.NTerminus)
            return core.Length == 0 ? "^" : "(?:" + core + "|^)";
        return core;
    }

    /// <summary>
    /// ps_scan IUBMB ambiguity expansion (B = Asx, Z = Glx):
    /// <c>s/B/NDB/g or s/([ND])/$1B/g; s/Z/QEZ/g or s/([QE])/$1Z/g</c> for accepted sets, and
    /// only <c>B→NDB</c>, <c>Z→QEZ</c> for exclusions.
    /// </summary>
    private static string ExpandAmbiguityCodes(string letters, bool excluded)
    {
        string result = letters;
        if (result.Contains('B'))
            result = result.Replace("B", "NDB");
        else if (!excluded && (result.Contains('N') || result.Contains('D')))
            result += "B";

        if (result.Contains('Z'))
            result = result.Replace("Z", "QEZ");
        else if (!excluded && (result.Contains('Q') || result.Contains('E')))
            result += "Z";

        return result;
    }

    #endregion

    #region Signal Peptide Prediction

    // --- von Heijne (1986) weight-matrix parameters --------------------------------------------
    // Source: von Heijne G. "A new method for predicting signal sequence cleavage sites."
    //         Nucleic Acids Res. 14:4683-4690 (1986). https://doi.org/10.1093/nar/14.11.4683
    // Reference implementation: EMBOSS 6.6.0 `sigcleave` (emboss/sigcleave.c) with data files
    //         data/Esig.euk (161 eukaryotic signal peptides) and data/Esig.pro (36 prokaryotic).
    //         https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/sigcleave.html

    /// <summary>
    /// Number of residue columns in the weight matrix: positions −13..+2 inclusive (von Heijne 1986).
    /// </summary>
    private const int WeightMatrixColumns = 15;

    /// <summary>
    /// Window offset of the first scoring column relative to the candidate +1 residue.
    /// Column 0 = position −13; EMBOSS <c>sigcleave</c> uses <c>pval = −13</c>.
    /// </summary>
    private const int FirstColumnOffset = -13;

    /// <summary>
    /// Matrix column index of position −3 (the conserved small-residue site of the (−3,−1) rule).
    /// EMBOSS treats a zero count here as a strong penalty (<see cref="ZeroCountPenaltyPseudocount"/>).
    /// </summary>
    private const int MinusThreeColumn = 10;

    /// <summary>Matrix column index of position −1 (the residue immediately N-terminal to the cleavage site).</summary>
    private const int MinusOneColumn = 12;

    /// <summary>
    /// Pseudocount substituted for a zero count at columns −3 / −1, producing a large negative
    /// log-odds weight (EMBOSS <c>sigcleave.c</c>: <c>mat[i][j] = 1.0e-10</c> for j==10 || j==12).
    /// </summary>
    private const double ZeroCountPenaltyPseudocount = 1.0e-10;

    /// <summary>
    /// Pseudocount substituted for a zero count at all other columns
    /// (EMBOSS <c>sigcleave.c</c>: <c>mat[i][j] = 1.0</c>).
    /// </summary>
    private const double ZeroCountDefaultPseudocount = 1.0;

    /// <summary>
    /// Default minimum acceptance weight (EMBOSS <c>sigcleave -minweight</c>). The ≈95 % sensitivity and
    /// specificity quoted for it hold for the first 40 positions, not for a whole-chain scan;
    /// see <see cref="SignalPeptideScanOptions"/>.
    /// </summary>
    public const double DefaultMinWeight = 3.5;

    /// <summary>
    /// Threshold used by PSORT for the prokaryotic matrix (its GvH value is the weight-matrix score − 7.5 for
    /// prokaryotes and − 3.5 for eukaryotes; PSORT Users' Manual, https://psort.hgc.jp/helpwww2.html).
    /// </summary>
    public const double ProkaryoticMinWeight = 7.5;

    /// <summary>
    /// Number of N-terminal positions scored by von Heijne (1986), as described in H. Nielsen's PhD thesis
    /// (1999), section 4.2.1.
    /// </summary>
    public const int VonHeijneSearchLength = 40;

    /// <summary>
    /// Eukaryotic amino-acid count matrix (161 aligned signal peptides), rows in alphabetical
    /// one-letter order A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y; columns −13..+2 then the
    /// per-residue background "Expect" count. Verbatim from EMBOSS 6.6.0 data/Esig.euk
    /// (von Heijne 1986).
    /// </summary>
    private static readonly int[][] EukaryoticCounts =
    {
        //         -13 -12 -11 -10  -9  -8  -7  -6  -5  -4  -3  -2  -1  +1  +2   (Expect is held separately)
        /* A */ new[] { 16, 13, 14, 15, 20, 18, 18, 17, 25, 15, 47,  6, 80, 18,  6 },
        /* C */ new[] {  3,  6,  9,  7,  9, 14,  6,  8,  5,  6, 19,  3,  9,  8,  3 },
        /* D */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  5,  3,  0,  5,  0, 10, 11 },
        /* E */ new[] {  0,  0,  0,  1,  0,  0,  0,  0,  3,  7,  0,  7,  0, 13, 14 },
        /* F */ new[] { 13,  9, 11, 11,  6,  7, 18, 13,  4,  5,  0, 13,  0,  6,  4 },
        /* G */ new[] {  4,  4,  3,  6,  3, 13,  3,  2, 19, 34,  5,  7, 39, 10,  7 },
        /* H */ new[] {  0,  0,  0,  0,  0,  1,  1,  0,  5,  0,  0,  6,  0,  4,  2 },
        /* I */ new[] { 15, 15,  8,  6, 11,  5,  4,  8,  5,  1, 10,  5,  0,  8,  7 },
        /* K */ new[] {  0,  0,  0,  1,  0,  0,  1,  0,  0,  4,  0,  2,  0, 11,  9 },
        /* L */ new[] { 71, 68, 72, 79, 78, 45, 64, 49, 10, 23,  8, 20,  1,  8,  4 },
        /* M */ new[] {  0,  3,  7,  4,  1,  6,  2,  2,  0,  0,  0,  1,  0,  1,  2 },
        /* N */ new[] {  0,  1,  0,  1,  1,  0,  0,  0,  3,  3,  0, 10,  0,  4,  7 },
        /* P */ new[] {  2,  0,  2,  0,  0,  4,  1,  8, 20, 14,  0,  1,  3,  0, 22 },
        /* Q */ new[] {  0,  0,  0,  1,  0,  6,  1,  0, 10,  8,  0, 18,  3, 19, 10 },
        /* R */ new[] {  2,  0,  0,  0,  0,  1,  0,  0,  7,  4,  0, 15,  0, 12,  9 },
        /* S */ new[] {  9,  3,  8,  6, 13, 10, 15, 16, 26, 11, 23, 17, 20, 15, 10 },
        /* T */ new[] {  2, 10,  5,  4,  5, 13,  7,  7, 12,  6, 17,  8,  6,  3, 10 },
        /* V */ new[] { 20, 25, 15, 18, 13, 15, 11, 27,  0, 12, 32,  3,  0,  8, 17 },
        /* W */ new[] {  4,  3,  3,  1,  1,  2,  6,  3,  1,  3,  0,  9,  0,  2,  0 },
        /* Y */ new[] {  0,  1,  4,  0,  0,  1,  3,  1,  1,  2,  0,  5,  0,  1,  7 },
    };

    /// <summary>Eukaryotic background "Expect" counts (one per residue), from EMBOSS data/Esig.euk.</summary>
    private static readonly double[] EukaryoticExpect =
    {
        /* A */ 14.5, /* C */ 4.5, /* D */ 8.9, /* E */ 10.0, /* F */ 5.6,
        /* G */ 12.1, /* H */ 3.4, /* I */ 7.4, /* K */ 11.3, /* L */ 12.1,
        /* M */ 2.7,  /* N */ 7.1, /* P */ 7.4, /* Q */ 6.3,  /* R */ 7.6,
        /* S */ 11.4, /* T */ 9.7, /* V */ 11.1,/* W */ 1.8,  /* Y */ 5.6,
    };

    /// <summary>
    /// Prokaryotic amino-acid count matrix (36 aligned signal peptides); same row/column layout
    /// as <see cref="EukaryoticCounts"/>. Verbatim from EMBOSS 6.6.0 data/Esig.pro (von Heijne 1986).
    /// </summary>
    private static readonly int[][] ProkaryoticCounts =
    {
        /* A */ new[] { 10,  8,  8,  9,  6,  7,  5,  6,  7,  7, 24,  2, 31, 18,  4 },
        /* C */ new[] {  1,  0,  0,  1,  1,  0,  0,  1,  1,  0,  0,  0,  0,  0,  0 },
        /* D */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  2,  8 },
        /* E */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  4,  8 },
        /* F */ new[] {  2,  4,  3,  4,  1,  1,  8,  0,  4,  1,  0,  7,  0,  1,  0 },
        /* G */ new[] {  4,  2,  2,  2,  3,  5,  2,  4,  2,  2,  0,  2,  2,  1,  0 },
        /* H */ new[] {  0,  0,  1,  0,  0,  0,  0,  1,  1,  0,  0,  7,  0,  1,  0 },
        /* I */ new[] {  3,  1,  5,  1,  5,  0,  1,  3,  0,  0,  0,  0,  0,  0,  2 },
        /* K */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  2,  0,  3,  0 },
        /* L */ new[] {  8, 11,  9,  8,  9, 13,  1,  0,  2,  2,  1,  2,  0,  0,  1 },
        /* M */ new[] {  0,  2,  1,  1,  3,  2,  3,  0,  1,  2,  0,  4,  0,  0,  1 },
        /* N */ new[] {  0,  0,  0,  0,  0,  0,  0,  1,  1,  1,  0,  3,  0,  1,  4 },
        /* P */ new[] {  0,  1,  1,  1,  1,  1,  2,  3,  5,  2,  0,  0,  0,  0,  5 },
        /* Q */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  2,  2,  0,  3,  0,  0,  1 },
        /* R */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
        /* S */ new[] {  1,  0,  1,  4,  4,  1,  5, 15,  5,  8,  5,  2,  2,  0,  0 },
        /* T */ new[] {  2,  0,  4,  2,  2,  2,  2,  2,  5,  1,  3,  0,  1,  1,  2 },
        /* V */ new[] {  5,  7,  1,  3,  1,  4,  7,  0,  0,  4,  3,  0,  0,  2,  0 },
        /* W */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
        /* Y */ new[] {  0,  0,  0,  0,  0,  0,  0,  0,  0,  3,  0,  1,  0,  0,  0 },
    };

    /// <summary>Prokaryotic background "Expect" counts, from EMBOSS data/Esig.pro.</summary>
    private static readonly double[] ProkaryoticExpect =
    {
        /* A */ 3.2, /* C */ 1.0, /* D */ 2.0, /* E */ 2.2, /* F */ 1.3,
        /* G */ 2.7, /* H */ 0.8, /* I */ 1.7, /* K */ 2.5, /* L */ 2.7,
        /* M */ 0.6, /* N */ 1.6, /* P */ 1.7, /* Q */ 1.4, /* R */ 1.7,
        /* S */ 2.6, /* T */ 2.2, /* V */ 2.5, /* W */ 0.4, /* Y */ 1.3,
    };

    /// <summary>Residue rows of the weight matrices, in matrix order (index = matrix row).</summary>
    private const string MatrixResidues = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>Number of aligned sequences behind <see cref="EukaryoticCounts"/>.</summary>
    private const int EukaryoticSampleSize = 161;

    /// <summary>Number of aligned sequences behind <see cref="ProkaryoticCounts"/>.</summary>
    private const int ProkaryoticSampleSize = 36;

    // Log-odds weight matrices [residueRow][column] = ln(count/expect), built once. The "1986" variants
    // replace a zero count at −3/−1 by 1/N instead of 1e-10.
    private static readonly double[][] EukaryoticWeights =
        BuildWeightMatrix(EukaryoticCounts, EukaryoticExpect, ZeroCountPenaltyPseudocount);

    private static readonly double[][] ProkaryoticWeights =
        BuildWeightMatrix(ProkaryoticCounts, ProkaryoticExpect, ZeroCountPenaltyPseudocount);

    private static readonly double[][] EukaryoticWeights1986 =
        BuildWeightMatrix(EukaryoticCounts, EukaryoticExpect, 1.0 / EukaryoticSampleSize);

    private static readonly double[][] ProkaryoticWeights1986 =
        BuildWeightMatrix(ProkaryoticCounts, ProkaryoticExpect, 1.0 / ProkaryoticSampleSize);

    /// <summary>
    /// Predicts the signal-peptide cleavage site with von Heijne's (1986) weight-matrix method, scanning the whole
    /// chain as EMBOSS <c>sigcleave</c> does: the score of a site is the sum of ln(observed/expected) over positions
    /// −13..+2, and the highest-scoring site is returned.
    /// </summary>
    /// <remarks>
    /// The best site can lie far inside the protein. To decide whether a protein has a signal peptide, use the
    /// overload with <see cref="SignalPeptideScanOptions.VonHeijne1986"/>, which scores the first 40 positions only.
    /// A site is scored only when all 13 upstream residues exist. <c>sigcleave</c> also scores shorter windows, but
    /// puts residue 1 into column −13 whatever the site is, so those values do not measure a cleavage site;
    /// <see cref="SignalPeptideScanOptions.TruncatedWindows"/> adds them.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence (one-letter codes; case-insensitive). Letters outside the
    /// 20 standard residues contribute 0.</param>
    /// <param name="prokaryote">
    /// When <c>true</c>, scores against the 36-sequence prokaryotic matrix; otherwise the default
    /// 161-sequence eukaryotic matrix. Source: EMBOSS <c>sigcleave -prokaryote</c>.
    /// </param>
    /// <param name="minWeight">
    /// Acceptance threshold for <see cref="SignalPeptide.IsLikelySignalPeptide"/>; defaults to
    /// <see cref="DefaultMinWeight"/> (3.5).
    /// </param>
    /// <returns>
    /// The best-scoring cleavage site, or <c>null</c> when the sequence is null/empty or has fewer than
    /// 15 residues (one scoring window).
    /// </returns>
    public static SignalPeptide? PredictSignalPeptide(
        string proteinSequence,
        bool prokaryote = false,
        double minWeight = DefaultMinWeight)
    {
        ThrowIfNotANumber(minWeight, nameof(minWeight));
        return PredictSignalPeptide(proteinSequence, new SignalPeptideScanOptions(prokaryote, minWeight));
    }

    /// <summary>
    /// Predicts the signal-peptide cleavage site with explicit scan options, e.g.
    /// <see cref="SignalPeptideScanOptions.VonHeijne1986"/> for the original procedure.
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence (one-letter codes; case-insensitive).</param>
    /// <param name="options">Matrix, threshold, search range and zero-count rule.</param>
    /// <returns>
    /// The best-scoring site in the search range (the first one on a tie), whatever its score; <c>null</c> when the
    /// sequence has fewer than 15 residues or the range ends before position 14, the first scorable site
    /// (with <see cref="SignalPeptideScanOptions.TruncatedWindows"/>: only when it is null or empty).
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is <c>null</c>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The search length is below 1, or the threshold is NaN.</exception>
    public static SignalPeptide? PredictSignalPeptide(string proteinSequence, SignalPeptideScanOptions options)
    {
        (int Site, double Score)? best = null;
        foreach (var candidate in ScoreCleavageSites(proteinSequence, options))
        {
            if (best is null || candidate.Score > best.Value.Score)
                best = candidate;
        }

        return best is null ? null : CreateSignalPeptide(proteinSequence, best.Value.Site, best.Value.Score, options.MinWeight);
    }

    /// <summary>
    /// Lists every cleavage site whose score reaches the threshold, best first, as the EMBOSS <c>sigcleave</c>
    /// report does (sites with equal scores in sequence order).
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence (one-letter codes; case-insensitive).</param>
    /// <param name="options">Scan options; <c>null</c> = the <c>sigcleave</c> defaults.</param>
    /// <returns>The accepted sites; empty when there is none or the sequence has fewer than 15 residues.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The search length is below 1, or the threshold is NaN.</exception>
    public static IReadOnlyList<SignalPeptide> FindSignalPeptideCleavageSites(
        string proteinSequence,
        SignalPeptideScanOptions? options = null)
    {
        options ??= new SignalPeptideScanOptions();
        var ranked = ScoreCleavageSites(proteinSequence, options)
            .Where(candidate => candidate.Score >= options.MinWeight)
            .OrderByDescending(candidate => candidate.Score)
            .ToList();

        // sigcleave.c: "if(maxsite+pval<0) pval = -maxsite;" for the best site, then "if(isite+pval<0) continue" for the others
        int firstListed = ranked.Count == 0 ? 0 : Math.Min(-FirstColumnOffset, ranked[0].Site);
        return ranked
            .Where(candidate => candidate.Site >= firstListed)
            .Select(candidate => CreateSignalPeptide(proteinSequence, candidate.Site, candidate.Score, options.MinWeight))
            .ToList();
    }

    /// <summary>
    /// Scores every site in the search range, in sequence order. <c>Site</c> is the 0-based index of the first
    /// mature residue (+1); its window runs from <c>Site − 13</c>, or residue 0 if that is later, to <c>Site + 1</c>.
    /// </summary>
    private static List<(int Site, double Score)> ScoreCleavageSites(string proteinSequence, SignalPeptideScanOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.SearchLength, 1);
        ThrowIfNotANumber(options.MinWeight, nameof(options));

        var sites = new List<(int Site, double Score)>();
        if (string.IsNullOrEmpty(proteinSequence) || (!options.TruncatedWindows && proteinSequence.Length < WeightMatrixColumns))
            return sites;

        string upper = SequenceCase.ToUpperAscii(proteinSequence);
        double[][] weights = (options.Prokaryote, options.OriginalZeroCounts) switch
        {
            (false, false) => EukaryoticWeights,
            (true, false) => ProkaryoticWeights,
            (false, true) => EukaryoticWeights1986,
            (true, true) => ProkaryoticWeights1986,
        };
        if (options.TruncatedWindows)
            weights = BuildSinglePrecisionWeightMatrix(options);

        int end = Math.Min(upper.Length, options.SearchLength);
        for (int site = options.TruncatedWindows ? 0 : -FirstColumnOffset; site < end; site++)
        {
            (int windowStart, int windowLength) = CleavageWindow(site, upper.Length);

            double score = 0.0;
            for (int col = 0; col < windowLength; col++)
            {
                int row = MatrixResidues.IndexOf(upper[windowStart + col]);
                if (row >= 0)
                    score += weights[row][col];
                // Windows of a short sequence often hold the same weights; the rounding of sigcleave's float sum then decides which site is the best.
                if (options.TruncatedWindows)
                    score = (float)score;
            }

            sites.Add((site, score));
        }

        return sites;
    }

    // Residues −13..+2 of a site that exist; the first of them is scored in the first column (sigcleave.c: ic = 13+pval, j = istart).
    private static (int Start, int Length) CleavageWindow(int site, int sequenceLength)
    {
        int start = Math.Max(0, site + FirstColumnOffset);
        return (start, Math.Min(site + WeightMatrixColumns + FirstColumnOffset, sequenceLength) - start);
    }

    private static SignalPeptide CreateSignalPeptide(string proteinSequence, int site, double score, double minWeight)
    {
        (int windowStart, int windowLength) = CleavageWindow(site, proteinSequence.Length);
        return new SignalPeptide(
            CleavagePosition: site + 1,
            Score: score,
            SignalSequence: SequenceCase.ToUpperAscii(proteinSequence[..site]),
            WindowSequence: SequenceCase.ToUpperAscii(proteinSequence.Substring(windowStart, windowLength)),
            IsLikelySignalPeptide: score >= minWeight);
    }

    /// <summary>
    /// The matrix of <paramref name="options"/> in the arithmetic of <c>sigcleave_readSig</c>: float quotient, double logarithm, float result.
    /// </summary>
    private static double[][] BuildSinglePrecisionWeightMatrix(SignalPeptideScanOptions options)
    {
        (int[][] counts, double[] expect, int sampleSize) = options.Prokaryote
            ? (ProkaryoticCounts, ProkaryoticExpect, ProkaryoticSampleSize)
            : (EukaryoticCounts, EukaryoticExpect, EukaryoticSampleSize);
        double conservedZeroCount = options.OriginalZeroCounts ? 1.0 / sampleSize : ZeroCountPenaltyPseudocount;
        return BuildWeightMatrix(counts, expect, conservedZeroCount, (value, expected) => (float)Math.Log((float)value / (float)expected));
    }

    /// <summary>
    /// Builds the log-odds weight matrix ln(count/expect) from raw counts. A zero count becomes
    /// <paramref name="conservedZeroCount"/> at columns −3/−1 and <see cref="ZeroCountDefaultPseudocount"/> elsewhere.
    /// Source: EMBOSS 6.6.0 emboss/sigcleave.c <c>sigcleave_readSig</c>.
    /// </summary>
    private static double[][] BuildWeightMatrix(
        int[][] counts, double[] expect, double conservedZeroCount, Func<double, double, double>? logOdds = null)
    {
        logOdds ??= (value, expected) => Math.Log(value / expected);
        var weights = new double[counts.Length][];
        for (int row = 0; row < counts.Length; row++)
        {
            weights[row] = new double[WeightMatrixColumns];
            for (int col = 0; col < WeightMatrixColumns; col++)
            {
                double value = counts[row][col];
                if (value == 0.0)
                {
                    value = (col == MinusThreeColumn || col == MinusOneColumn)
                        ? conservedZeroCount
                        : ZeroCountDefaultPseudocount;
                }

                weights[row][col] = logOdds(value, expect[row]);
            }
        }

        return weights;
    }

    #endregion

    #region Transmembrane Prediction

    // --- Kyte & Doolittle (1982) hydropathy parameters -----------------------------------------
    // Source: Kyte J, Doolittle RF. "A simple method for displaying the hydropathic character of a
    //         protein." J Mol Biol. 157(1):105-132 (1982). https://doi.org/10.1016/0022-2836(82)90515-0
    // TM-detection parameters (window 19, threshold 1.6) verified against the Davidson College
    //         Kyte-Doolittle background page (citing Kyte & Doolittle 1982):
    //         https://gcat.davidson.edu/DGPB/kd/kyte-doolittle-background.htm
    // Windowing (arithmetic mean of the window's per-residue values) matches Biopython 1.x
    //         Bio.SeqUtils.ProtParam.protein_scale with edge weight 1.0:
    //         https://github.com/biopython/biopython/blob/master/Bio/SeqUtils/ProtParam.py

    /// <summary>
    /// Default sliding-window width for transmembrane-helix detection. Kyte &amp; Doolittle (1982)
    /// found a 19-residue window optimal for identifying membrane-spanning segments.
    /// </summary>
    private const int DefaultTransmembraneWindow = 19;

    /// <summary>
    /// Default hydropathy threshold. Kyte &amp; Doolittle (1982), p. 119: a 19-residue segment whose hydropathy
    /// "averages greater than +1.6" is probably a membrane-spanning sequence.
    /// </summary>
    private const double DefaultTransmembraneThreshold = 1.6;

    /// <summary>
    /// Scale values have one decimal, so window means often equal the threshold exactly (sum 30.4 over 19 residues).
    /// Rounding error must not decide such a window; means of different sums are at least 0.1 / window apart.
    /// </summary>
    private const double TransmembraneTieTolerance = 1e-9;

    /// <summary>
    /// Minimum span (residues) a candidate region must cover to be reported as a transmembrane helix.
    /// A single α-helix needs ≈18–21 residues to cross the ≈30 Å lipid bilayer, matching the
    /// 19-residue scanning window (each residue rises ≈1.5 Å along the helix axis). Set to the
    /// default window width, so at that width or wider any above-threshold window qualifies; a narrower
    /// window needs a run of adjacent windows covering 19 residues.
    /// </summary>
    private const int MinTransmembraneHelixLength = DefaultTransmembraneWindow;

    /// <summary>
    /// Predicts transmembrane α-helices with the Kyte &amp; Doolittle (1982) hydropathy method:
    /// the mean hydropathy is computed over a sliding window of <paramref name="windowSize"/>
    /// residues, and each maximal run of windows whose mean is greater than <paramref name="threshold"/>
    /// is reported as a candidate transmembrane segment.
    /// </summary>
    /// <remarks>
    /// The profile is <see cref="SequenceStatistics.CalculateHydrophobicityProfile(string, int, double)"/>: the divisor is
    /// always <paramref name="windowSize"/>, and a letter without a Kyte-Doolittle value (B, Z, X, *) adds 0, as
    /// Biopython <c>protein_scale</c> does at the window centre. Neighbouring helices whose windows all pass are
    /// reported as one segment; <see cref="PredictMembraneTopology"/> separates them and predicts the orientation.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence (one-letter codes; case-insensitive).</param>
    /// <param name="windowSize">Sliding-window width; defaults to 19 (Kyte &amp; Doolittle 1982).</param>
    /// <param name="threshold">Mean-hydropathy cutoff; defaults to 1.6 (Kyte &amp; Doolittle 1982).</param>
    /// <returns>
    /// One tuple per predicted segment: 0-based inclusive <c>Start</c>/<c>End</c> residue indices and
    /// the peak (maximum) window mean within the segment. Empty when the sequence is null/empty or
    /// shorter than <paramref name="windowSize"/>.
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is NaN.</exception>
    public static IEnumerable<(int Start, int End, double Score)> PredictTransmembraneHelices(
        string proteinSequence,
        int windowSize = DefaultTransmembraneWindow,
        double threshold = DefaultTransmembraneThreshold)
    {
        ThrowIfNotANumber(threshold, nameof(threshold));
        return ScanTransmembraneHelices(proteinSequence, windowSize, threshold);
    }

    private static IEnumerable<(int Start, int End, double Score)> ScanTransmembraneHelices(
        string proteinSequence, int windowSize, double threshold)
    {
        if (string.IsNullOrEmpty(proteinSequence) || windowSize <= 0 || proteinSequence.Length < windowSize)
            yield break;

        // Letters without a scale value (B, Z, X, *) add 0 and keep their place in the divisor.
        List<double> hydropathy = SequenceStatistics.CalculateHydrophobicityProfile(proteinSequence, windowSize).ToList();

        // Find regions above threshold
        int? regionStart = null;
        double maxScore = 0;

        for (int i = 0; i < hydropathy.Count; i++)
        {
            if (hydropathy[i] - threshold > TransmembraneTieTolerance)
            {
                if (regionStart == null)
                {
                    regionStart = i;
                    maxScore = hydropathy[i];
                }
                else
                {
                    maxScore = Math.Max(maxScore, hydropathy[i]);
                }
            }
            else if (regionStart != null)
            {
                // End of region: the last above-threshold window starts at (i - 1) and therefore
                // covers residues up to (i - 1) + windowSize - 1. The reported End is that last
                // covered residue (0-based inclusive), clamped to the last residue index.
                int start = regionStart.Value;
                int lastCoveredResidue = i - 1 + windowSize - 1;

                if (lastCoveredResidue - start + 1 >= MinTransmembraneHelixLength)
                {
                    yield return (start, Math.Min(lastCoveredResidue, proteinSequence.Length - 1), maxScore);
                }

                regionStart = null;
                maxScore = 0;
            }
        }

        // Handle last region
        if (regionStart != null)
        {
            int start = regionStart.Value;
            int lastCoveredResidue = hydropathy.Count - 1 + windowSize - 1;

            if (lastCoveredResidue - start + 1 >= MinTransmembraneHelixLength)
            {
                yield return (start, Math.Min(lastCoveredResidue, proteinSequence.Length - 1), maxScore);
            }
        }
    }

    #endregion

    #region Disorder Prediction

    // Maximum-likelihood cutoff of the normalized TOP-IDP scale: Campen et al. (2008) Protein Pept Lett 15:956-963.
    private const double DefaultDisorderThreshold = 0.542;

    /// <summary>
    /// Predicts intrinsically disordered regions with the TOP-IDP scale (Campen et al. 2008). Shorthand for
    /// <see cref="DisorderPredictor.PredictDisorderRegions(string, int, double, int)"/>, which defines the score, the
    /// windows at the chain ends and the minimum region length.
    /// </summary>
    /// <param name="proteinSequence">One-letter amino-acid sequence (case-insensitive).</param>
    /// <param name="windowSize">Window centred on each residue (default 21).</param>
    /// <param name="threshold">Cutoff on the normalized TOP-IDP score (default 0.542).</param>
    /// <returns>0-based inclusive <c>Start</c>/<c>End</c> and the highest per-residue score of each region.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> &lt; 1, or <paramref name="threshold"/> is
    /// NaN.</exception>
    public static IEnumerable<(int Start, int End, double Score)> PredictDisorderedRegions(
        string proteinSequence,
        int windowSize = 21,
        double threshold = DefaultDisorderThreshold)
    {
        ThrowIfNotANumber(threshold, nameof(threshold));
        var prediction = DisorderPredictor.PredictDisorderRegions(proteinSequence, windowSize, threshold);
        return prediction.DisorderedRegions.Select(region => (
            region.Start,
            region.End,
            prediction.ResiduePredictions
                .Skip(region.Start)
                .Take(region.End - region.Start + 1)
                .Max(residue => residue.DisorderScore)));
    }

    #endregion

    #region Low Complexity Regions

    /// <summary>
    /// Default SEG trigger-window length W: <c>kSegWindow = 12</c> (blast_seg.c), "Trigger window length [Default 12]"
    /// (seg.doc).
    /// </summary>
    private const int DefaultSegWindow = SegOptions.DefaultWindow;

    /// <summary>
    /// Default SEG trigger complexity K1 (locut), bits/residue: <c>kSegLocut = 2.2</c> (blast_seg.c, seg.doc).
    /// </summary>
    private const double DefaultSegTriggerComplexity = SegOptions.DefaultLocut;

    /// <summary>
    /// Default SEG extension complexity K2 (hicut), bits/residue: <c>kSegHicut = 2.5</c> (blast_seg.c, seg.doc).
    /// </summary>
    private const double DefaultSegExtensionComplexity = SegOptions.DefaultHicut;

    /// <summary>
    /// Finds low-complexity regions of a protein with the two-stage SEG algorithm of Wootton &amp; Federhen (1993, 1996),
    /// as NCBI BLAST+ runs it (<c>blast_seg.c</c>; the regions are those <c>segmasker</c> masks).
    /// </summary>
    /// <remarks>
    /// <para><b>Stage 1, raw segments.</b> The complexity of a length-W window is the Shannon entropy of its residue
    /// composition, K = −Σ pᵢ·log₂ pᵢ (bits/residue, at most log₂ 20 ≈ 4.322). A window with K ≤
    /// <paramref name="triggerComplexity"/> (K1) triggers; it is extended in both directions over the neighbouring
    /// windows with K ≤ <paramref name="extensionComplexity"/> (K2).</para>
    /// <para><b>Stage 2, optimisation.</b> Each raw segment is reduced to its subsequence of lowest probability
    /// P₀ = Ω·F / 20^L (Ω = L!/Πnᵢ! sequences per composition, F compositions per complexity state). Fewer than
    /// 50 residues are trimmed (<c>maxtrim</c>). The part trimmed off the left is searched again when it holds the
    /// trigger window. Overlapping segments are merged.</para>
    /// <para>Only the 20 standard residues enter the composition. A window with more than two other symbols
    /// (B, J, O, U, X, Z, *, -, anything else) is not evaluated (<c>maxbogus = 2</c>).</para>
    /// <para>The stand-alone <c>seg</c> program differs in two settings: its trim limit is 100 residues and it has no limit on
    /// non-standard residues, so raw segments longer than 50 residues, or rich in X, can end elsewhere. The
    /// <see cref="FindLowComplexityRegions(string, SegOptions)"/> overload offers these settings and the options <c>-m</c>
    /// and <c>-o</c> of <c>seg</c>.</para>
    /// <para>The segmentation itself is <see cref="BlastSeg.FindSegments(byte[], SegOptions)"/>.</para>
    /// </remarks>
    /// <param name="proteinSequence">Protein sequence (case-insensitive).</param>
    /// <param name="windowSize">Trigger-window length W (default 12).</param>
    /// <param name="triggerComplexity">Trigger complexity K1 in bits/residue (default 2.2); a negative value acts as 0.</param>
    /// <param name="extensionComplexity">Extension complexity K2 in bits/residue (default 2.5); a value below K1 is raised
    /// to K1.</param>
    /// <returns>
    /// 0-based, inclusive, non-overlapping regions ordered by start. <c>Complexity</c> is the Shannon entropy
    /// (bits/residue) of the composition of the whole region, the <c>complexity=</c> value of the <c>seg -l</c> header.
    /// It can exceed K2 for a long region, because K2 limits each window and not the region. Empty if the sequence is
    /// null, empty or shorter than the window.
    /// </returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="windowSize"/> is not positive, or a complexity cut-off
    /// is NaN.</exception>
    public static IEnumerable<(int Start, int End, double Complexity)> FindLowComplexityRegions(
        string proteinSequence,
        int windowSize = DefaultSegWindow,
        double triggerComplexity = DefaultSegTriggerComplexity,
        double extensionComplexity = DefaultSegExtensionComplexity)
    {
        if (windowSize <= 0)
            throw new ArgumentOutOfRangeException(nameof(windowSize), "Window size must be positive.");
        if (double.IsNaN(triggerComplexity))
            throw new ArgumentOutOfRangeException(nameof(triggerComplexity), "Trigger complexity must be a number.");
        if (double.IsNaN(extensionComplexity))
            throw new ArgumentOutOfRangeException(nameof(extensionComplexity), "Extension complexity must be a number.");

        return FindLowComplexityRegions(
            proteinSequence, new SegOptions { Window = windowSize, Locut = triggerComplexity, Hicut = extensionComplexity });
    }

    /// <summary>
    /// Finds low-complexity regions of a protein with SEG and the full set of its settings: trim limit (<c>seg -t</c>), limit on
    /// non-standard residues, minimum high-complexity length (<c>seg -m</c>), unmerged segments (<c>seg -o</c>) and exact
    /// reproduction of <c>segmasker</c> or <c>seg</c>. <see cref="SegOptions.NcbiSeg"/> gives the regions of the stand-alone
    /// <c>seg</c> program.
    /// </summary>
    /// <remarks>The <c>seg</c> program deletes letters it does not know (J, O) before it counts positions; here they stay in the
    /// sequence as non-standard residues, so that the coordinates are those of the input.</remarks>
    /// <param name="proteinSequence">Protein sequence (case-insensitive).</param>
    /// <param name="options">SEG settings; the defaults are those of
    /// <see cref="FindLowComplexityRegions(string, int, double, double)"/>.</param>
    /// <returns>0-based, inclusive regions ordered by start, with the entropy (bits/residue) of each whole region. They can
    /// overlap only when <see cref="SegOptions.MergeOverlaps"/> is off.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A setting is out of range.</exception>
    public static IEnumerable<(int Start, int End, double Complexity)> FindLowComplexityRegions(
        string proteinSequence, SegOptions options)
    {
        string sequence = proteinSequence ?? string.Empty;
        return BlastSeg.FindSegments(BlastCompositionAdjustment.Encode(sequence), options)
            .Select(segment => (segment.Begin, segment.End,
                CalculateSegComplexity(sequence.AsSpan(segment.Begin, segment.End - segment.Begin + 1))));
    }

    /// <summary>
    /// SEG complexity of a residue span: Shannon entropy (bits/residue) over its standard residues; other symbols are left
    /// out, as in the SEG state vector. The entropy is the canonical <see cref="SequenceComplexity.ShannonEntropyBits"/>.
    /// </summary>
    private static double CalculateSegComplexity(ReadOnlySpan<char> residues)
    {
        var counts = new int[MatrixResidues.Length];
        foreach (char residue in residues)
        {
            int index = MatrixResidues.IndexOf(SequenceCase.ToUpperAscii(residue));
            if (index >= 0)
                counts[index]++;
        }

        return SequenceComplexity.ShannonEntropyBits(counts);
    }

    #endregion

    #region Scoring Functions

    /// <summary>
    /// Number of standard amino acids used as the alphabet size for scoring.
    /// </summary>
    private const int AminoAcidAlphabetSize = 20;

    #endregion

    #region Domain Finding

    /// <summary>
    /// The deterministic PROSITE PATTERN signatures scanned by <see cref="FindDomains"/>, in report order.
    /// Patterns are verbatim PROSITE <c>PA</c> lines (prosite.dat release 2026_04). <c>Accession</c> is the
    /// Pfam family the signature is diagnostic for, or the PROSITE accession when the signature is not
    /// specific to one family (the P-loop).
    /// </summary>
    private static readonly (string Pattern, string Name, string Accession, string Description)[] DomainSignatures =
    {
        // PS00028 ZINC_FINGER_C2H2_1 — https://prosite.expasy.org/PS00028
        (CommonMotifs["PS00028"].Pattern, "Zinc Finger C2H2", "PF00096", "Zinc finger, C2H2 type"),

        // PS00678 WD_REPEATS_1 — https://prosite.expasy.org/PS00678; Neer EJ et al. (1994) Nature 371:297–300
        ("[LIVMSTAC]-[LIVMFYWSTAGC]-[LIMSTAG]-[LIVMSTAGC]-x(2)-[DN]-x-{P}-[LIVMWSTAC]-{DP}-[LIVMFSTAG]-W-[DEN]-[LIVMFSTAGCN]",
            "WD40 Repeat", "PF00400", "WD domain, G-beta repeat"),

        // PS00107 PROTEIN_KINASE_ATP — https://prosite.expasy.org/PS00107; Hanks SK, Hunter T (1995) FASEB J 9:576–596
        ("[LIV]-G-{P}-G-{P}-[FYWMGSTNH]-[SGA]-{PW}-[LIVCAT]-{PD}-x-[GSTACLIVMFY]-x(5,18)-[LIVMFYWCSTAR]-[AIVP]-[LIVMFAGCKR]-K",
            "Protein Kinase ATP-binding", "PF00069", "Protein kinase domain, ATP-binding site"),

        // PS00017 ATP_GTP_A — https://prosite.expasy.org/PS00017; Walker JE et al. (1982) EMBO J 1:945–951.
        // Found in ATP synthases, Ras/EF-Tu GTPases, ABC transporters, helicases, ...; NOT in protein kinases
        // (PDOC00017), and shared by many Pfam families, hence the PROSITE accession.
        (CommonMotifs["PS00017"].Pattern, "P-loop (Walker A)", "PS00017", "ATP/GTP-binding site motif A (P-loop)"),
    };

    /// <summary>
    /// Finds common protein domains using deterministic PROSITE PATTERN signatures.
    /// </summary>
    /// <remarks>
    /// Detects zinc finger C2H2 (PS00028, PF00096), WD-repeats (PS00678, PF00400), the protein kinase
    /// ATP-binding region (PS00107, PF00069) and the ATP/GTP-binding P-loop / Walker A motif (PS00017).
    /// The P-loop is reported under its PROSITE accession: it is not a protein kinase signature and occurs in
    /// many unrelated families. It is also short, and PROSITE flags it as a frequently matching pattern
    /// (<c>SKIP-FLAG=TRUE</c>), so an isolated hit is weak evidence.
    /// Scanning is <see cref="FindMotifByProsite"/>, i.e. ps_scan semantics including <c>B</c>/<c>Z</c>
    /// ambiguity codes. Coordinates are those of the matched signature (0-based, inclusive), not of the
    /// whole domain.
    /// Domains whose only PROSITE signature is a weight-matrix PROFILE, such as SH3 (PS50002) and PDZ
    /// (PS50106), are not reported here; use <see cref="FindDomainsByHmm(string)"/> for those.
    /// </remarks>
    public static IEnumerable<ProteinDomain> FindDomains(string proteinSequence)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            yield break;

        foreach (var (pattern, name, accession, description) in DomainSignatures)
        {
            foreach (var hit in FindMotifByProsite(proteinSequence, pattern, name))
                yield return new ProteinDomain(name, accession, hit.Start, hit.End, hit.Score, description);
        }
    }

    #endregion

    #region Profile-HMM Domain Detection (Plan7; opt-in)

    // Bundled CC0 Pfam profile HMMs (see Resources/README.md). These domains have NO deterministic
    // PROSITE pattern — they are trained profile HMMs — so they are detected with the Plan7 engine,
    // not the regex FindDomains path. Provenance + CC0 licence documented in the Evidence artifact.
    private static readonly (string Resource, string Name, string Accession, string Description)[] BundledProfiles =
    {
        ("PF00018_SH3_1.hmm", "SH3", "PF00018", "SH3 domain"),
        ("PF00595_PDZ.hmm",   "PDZ", "PF00595", "PDZ domain"),
        ("PF00400_WD40.hmm",  "WD40", "PF00400", "WD domain, G-beta repeat"),
    };

    private static readonly Lazy<Plan7ProfileHmm[]> LazyBundledHmms = new(() =>
        BundledProfiles.Select(p => Plan7ProfileHmm.LoadEmbedded(p.Resource)).ToArray());

    /// <summary>
    /// A bundled Pfam profile HMM, for direct use of the <see cref="Plan7ProfileHmm"/> engine
    /// (<see cref="Plan7ProfileHmm.HmmSearch"/>, E-value statistics, thresholds, alignments).
    /// </summary>
    /// <param name="accession">Pfam accession: "PF00018" (SH3), "PF00595" (PDZ) or "PF00400" (WD40).</param>
    /// <exception cref="ArgumentException">The accession is not bundled.</exception>
    public static Plan7ProfileHmm GetBundledDomainProfile(string accession)
    {
        ArgumentNullException.ThrowIfNull(accession);
        int idx = Array.FindIndex(BundledProfiles, p => p.Accession == accession);
        if (idx < 0)
            throw new ArgumentException($"Unknown bundled Pfam profile: '{accession}'.", nameof(accession));
        return LazyBundledHmms.Value[idx];
    }

    /// <summary>
    /// Finds the SH3, PDZ and WD40 domains (Pfam PF00018, PF00595, PF00400) of a protein with the thresholds Pfam uses:
    /// <c>hmmsearch --cut_ga</c> of each bundled profile, i.e. the family's curated gathering (GA) bit-score cutoffs.
    /// </summary>
    /// <remarks>
    /// One <see cref="ProteinDomain"/> per domain that passes the domain cutoff in a protein that passes the sequence
    /// cutoff: <c>Start</c>/<c>End</c> is the domain envelope (HMMER <c>env from/to</c>, here 0-based inclusive), <c>Score</c>
    /// the null2-corrected domain bit score. Families in bundled order, domains in sequence order.
    /// See <see cref="Plan7ProfileHmm.HmmSearch"/>; <see cref="FindDomains"/> is the PROSITE-pattern counterpart.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    public static IEnumerable<ProteinDomain> FindDomainsByHmm(string proteinSequence)
        => ToProteinDomains(SearchBundledProfiles(proteinSequence, DefaultDatabaseSize, minBitScore: null));

    /// <summary>
    /// Finds SH3, PDZ and WD40 domains with one bit-score threshold for all profiles instead of the GA cutoffs:
    /// <c>hmmsearch -T minBitScore --domT minBitScore</c>.
    /// </summary>
    /// <remarks>
    /// Output as <see cref="FindDomainsByHmm(string)"/>. The acceleration filters of <c>hmmsearch</c> stay on, so a hit also
    /// needs a Forward P-value ≤ 1e-5 however low the threshold is; use <see cref="FindDomainEnvelopes(string, double)"/> for the
    /// unfiltered (<c>--max</c>) domains.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="minBitScore">Minimum bit score of the sequence and of each reported domain.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minBitScore"/> is NaN.</exception>
    public static IEnumerable<ProteinDomain> FindDomainsByHmm(string proteinSequence, double minBitScore)
    {
        ThrowIfNotANumber(minBitScore, nameof(minBitScore));
        return ToProteinDomains(SearchBundledProfiles(proteinSequence, DefaultDatabaseSize, minBitScore));
    }

    /// <summary>
    /// The <c>hmmsearch</c> full-sequence bit score of a protein against one bundled Pfam profile HMM: local multihit
    /// Forward log-odds, null2-corrected (HMMER <c>--max</c>: no filter, no threshold).
    /// </summary>
    /// <remarks>
    /// Comparable with the profile's gathering cutoff (<see cref="Plan7ProfileHmm.GatheringCutoff"/>). When HMMER defines no
    /// domain in the sequence, and so prints no score, the same formula without a domain correction is returned.
    /// −∞ for an empty sequence.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="accession">Pfam accession: "PF00018" (SH3), "PF00595" (PDZ) or "PF00400" (WD40).</param>
    public static double ScoreDomainHmm(string proteinSequence, string accession)
    {
        ArgumentNullException.ThrowIfNull(proteinSequence);
        var hmm = GetBundledDomainProfile(accession);
        return hmm.SearchSequence(proteinSequence)?.BitScore ?? hmm.HmmSearchSequenceBitScore(proteinSequence);
    }

    // Default threshold (bits) of FindDomainEnvelopes.
    private const double DefaultHmmMinBitScore = 10.0;
    // Default database size Z for E-value reporting (single-target search).
    private const double DefaultDatabaseSize = 1.0;

    // hmmsearch of every bundled profile against one protein, Z = databaseSize: --cut_ga, or -T/--domT when minBitScore is given.
    private static IEnumerable<ProteinDomainHit> SearchBundledProfiles(string proteinSequence, double databaseSize, double? minBitScore)
    {
        if (string.IsNullOrEmpty(proteinSequence))
            yield break;

        var options = minBitScore is { } t
            ? new Plan7ProfileHmm.HmmSearchOptions(T: t, DomT: t, Z: databaseSize)
            : new Plan7ProfileHmm.HmmSearchOptions(Cutoff: Plan7ProfileHmm.ModelCutoff.Gathering, Z: databaseSize);
        var target = new[] { (Name: string.Empty, Sequence: proteinSequence) };
        for (int p = 0; p < BundledProfiles.Length; p++)
        {
            var meta = BundledProfiles[p];
            foreach (var hit in LazyBundledHmms.Value[p].HmmSearch(target, options).Hits)
                foreach (var domain in hit.Domains)
                    if (domain.Reported)
                    {
                        var envelope = domain.Hit.Envelope;
                        yield return new ProteinDomainHit(meta.Name, meta.Accession, envelope.EnvelopeStart - 1, envelope.EnvelopeEnd - 1,
                            envelope.BitScore, domain.IndependentEValue, meta.Description);
                    }
        }
    }

    private static IEnumerable<ProteinDomain> ToProteinDomains(IEnumerable<ProteinDomainHit> hits)
        => hits.Select(h => new ProteinDomain(h.Name, h.Accession, h.Start, h.End, h.Score, h.Description));

    /// <summary>
    /// <see cref="FindDomainsByHmm(string)"/> (GA cutoffs) with the E-value of each domain for a search of
    /// <paramref name="databaseSize"/> sequences.
    /// </summary>
    /// <remarks>
    /// <c>EValue</c> is the HMMER i-Evalue, <c>Z · P</c> with <c>P = exp(−λ(S − τ))</c> from the profile's
    /// <c>STATS LOCAL FORWARD</c> line (<c>hmmsearch --cut_ga -Z databaseSize</c>). It does not affect which domains are reported.
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="databaseSize">Z — number of target sequences searched. Default 1.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="databaseSize"/> is negative or NaN.</exception>
    public static IEnumerable<ProteinDomainHit> FindDomainHitsByHmm(string proteinSequence, double databaseSize = DefaultDatabaseSize)
    {
        ThrowIfInvalidDatabaseSize(databaseSize);
        return SearchBundledProfiles(proteinSequence, databaseSize, minBitScore: null);
    }

    /// <summary>
    /// <see cref="FindDomainHitsByHmm(string, double)"/> with one bit-score threshold for the sequence and its domains
    /// instead of the GA cutoffs (<c>hmmsearch -T minBitScore --domT minBitScore -Z databaseSize</c>).
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="databaseSize">Z — number of target sequences searched.</param>
    /// <param name="minBitScore">Minimum bit score of the sequence and of each reported domain.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="databaseSize"/> is negative or NaN, or
    /// <paramref name="minBitScore"/> is NaN.</exception>
    public static IEnumerable<ProteinDomainHit> FindDomainHitsByHmm(string proteinSequence, double databaseSize, double minBitScore)
    {
        ThrowIfInvalidDatabaseSize(databaseSize);
        ThrowIfNotANumber(minBitScore, nameof(minBitScore));
        return SearchBundledProfiles(proteinSequence, databaseSize, minBitScore);
    }

    // Every comparison with NaN is false: a NaN cut-off would silently accept nothing (or everything).
    private static void ThrowIfNotANumber(double value, string parameterName)
    {
        if (double.IsNaN(value))
            throw new ArgumentOutOfRangeException(parameterName, value, "The threshold must be a number.");
    }

    private static void ThrowIfInvalidDatabaseSize(double databaseSize)
    {
        if (!(databaseSize >= 0))
            throw new ArgumentOutOfRangeException(nameof(databaseSize), databaseSize, "Z must be ≥ 0.");
    }

    /// <summary>
    /// The full-sequence bit score of <see cref="ScoreDomainHmm"/> with its HMMER E-value
    /// (E = P·Z, P from the profile's exponential <c>STATS LOCAL FORWARD</c> calibration).
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="accession">Pfam accession: "PF00018" (SH3), "PF00595" (PDZ) or "PF00400" (WD40).</param>
    /// <param name="databaseSize">Z — number of target sequences searched. Default 1.</param>
    public static (double BitScore, double EValue) ScoreDomainHmmEValue(
        string proteinSequence, string accession, double databaseSize = DefaultDatabaseSize)
    {
        double bits = ScoreDomainHmm(proteinSequence, accession);
        return (bits, GetBundledDomainProfile(accession).ForwardEValue(bits, databaseSize));
    }

    /// <summary>
    /// One automatically-decomposed Pfam domain hit of a multi-domain protein: the family, its
    /// posterior-defined envelope, and its null2-corrected per-domain bit score / independent E-value.
    /// </summary>
    /// <param name="Name">Domain family name (e.g. "WD40").</param>
    /// <param name="Accession">Pfam accession (e.g. "PF00400").</param>
    /// <param name="EnvelopeStart">1-based inclusive envelope start (HMMER <c>env from</c>).</param>
    /// <param name="EnvelopeEnd">1-based inclusive envelope end (HMMER <c>env to</c>).</param>
    /// <param name="BitScore">Null2-corrected per-domain bit score (HMMER per-domain <c>score</c>).</param>
    /// <param name="BiasBits">Per-domain null2 biased-composition correction in bits (HMMER <c>bias</c>).</param>
    /// <param name="IndependentEValue">Independent E-value <c>i-Evalue = Z·exp(lnP)</c> (HMMER <c>i-Evalue</c>).</param>
    /// <param name="Description">Domain description.</param>
    public readonly record struct DomainEnvelopeHit(
        string Name,
        string Accession,
        int EnvelopeStart,
        int EnvelopeEnd,
        double BitScore,
        double BiasBits,
        double IndependentEValue,
        string Description);

    /// <summary>
    /// Decomposes a protein into individual SH3/PDZ/WD40 domains by HMMER's automatic
    /// <c>hmmsearch</c> domain/envelope decomposition (<c>p7_domaindef</c>): posterior region
    /// identification + per-envelope null2-corrected scoring. A multi-domain target (e.g. a multi-WD40
    /// β-propeller) is automatically split into one hit per domain, each with its own envelope and score.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The unfiltered view (<c>hmmsearch --max --domT minBitScore</c>, no sequence threshold): every envelope whose
    /// domain bit score is at least <paramref name="minBitScore"/> is reported, with 1-based coordinates.
    /// <see cref="FindDomainsByHmm(string)"/> applies the filters and Pfam's GA cutoffs. See
    /// <see cref="Plan7ProfileHmm.FindDomains"/> for the algorithm. The i-Evalue is for Z = 1.
    /// </para>
    /// </remarks>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="minBitScore">Minimum per-domain bit score to report an envelope. Default 10 bits.</param>
    /// <returns>The per-domain envelope hits across all bundled families, in ascending start order.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minBitScore"/> is NaN.</exception>
    public static IReadOnlyList<DomainEnvelopeHit> FindDomainEnvelopes(
        string proteinSequence, double minBitScore = DefaultHmmMinBitScore)
    {
        ThrowIfNotANumber(minBitScore, nameof(minBitScore));
        var hits = new List<DomainEnvelopeHit>();
        if (string.IsNullOrEmpty(proteinSequence))
            return hits;

        var hmms = LazyBundledHmms.Value;
        for (int p = 0; p < BundledProfiles.Length; p++)
        {
            var meta = BundledProfiles[p];
            foreach (var env in hmms[p].FindDomains(proteinSequence))
            {
                if (env.BitScore < minBitScore) continue;
                hits.Add(new DomainEnvelopeHit(meta.Name, meta.Accession,
                    env.EnvelopeStart, env.EnvelopeEnd, env.BitScore, env.BiasBits,
                    env.IndependentEValue, meta.Description));
            }
        }

        hits.Sort((a, b) => a.EnvelopeStart.CompareTo(b.EnvelopeStart));
        return hits;
    }

    /// <summary>
    /// Decomposes a protein into individual domains against one named bundled Pfam profile HMM
    /// (HMMER <c>hmmsearch</c> domain/envelope decomposition; <see cref="FindDomainEnvelopes(string, double)"/>).
    /// </summary>
    /// <param name="proteinSequence">Amino-acid sequence.</param>
    /// <param name="accession">Pfam accession: "PF00018" (SH3), "PF00595" (PDZ) or "PF00400" (WD40).</param>
    /// <returns>The per-domain envelopes for that family, in ascending sequence order.</returns>
    public static IReadOnlyList<Plan7ProfileHmm.DomainEnvelope> FindDomainEnvelopes(
        string proteinSequence, string accession)
    {
        ArgumentNullException.ThrowIfNull(proteinSequence);
        return GetBundledDomainProfile(accession).FindDomains(proteinSequence);
    }

    #endregion
}
