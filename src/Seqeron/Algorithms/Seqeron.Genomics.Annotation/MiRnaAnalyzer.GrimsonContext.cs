using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Annotation;

public static partial class MiRnaAnalyzer
{
    #region Grimson et al. (2007) context score — TargetScan 5.0 (MIRNA-TARGET-001 / WP-6)

    /// <summary>
    /// The fitted TargetScan 5.0 context score of one 8mer / 7mer-m8 / 7mer-A1 site and its four
    /// contributions (Grimson et al. 2007, Mol Cell 27:91; <c>targetscan_50_context_scores.pl</c>).
    /// All values are log2 fold-change units: more negative = stronger predicted repression.
    /// </summary>
    /// <param name="Type">The site type scored (8mer, 7mer-m8 or 7mer-A1).</param>
    /// <param name="SiteTypeContribution">−0.310 (8mer), −0.161 (7mer-m8), −0.099 (7mer-A1).</param>
    /// <param name="ThreePrimePairingContribution">slope × 3' pairing score + intercept (not rounded, as the perl prints it).</param>
    /// <param name="LocalAuContribution">slope × local-AU fraction + intercept, rounded to 3 decimals (<c>sprintf("%.3f")</c>).</param>
    /// <param name="PositionContribution">slope × min(distance to the nearest 3'UTR end, 1500) + intercept, rounded to 3 decimals.</param>
    /// <param name="ThreePrimePairingScore">Raw 3' pairing score (1 point per pair at offset-adjusted positions 4–7, ½ elsewhere, minus ½ per nt of offset beyond 2).</param>
    /// <param name="LocalAuFraction">Position-weighted A/U fraction of the 30 nt flanking the site (unrounded).</param>
    /// <param name="ContextScore">Sum of the four contributions; <c>null</c> ("too_close") when the 1-based site start is &lt; 15.</param>
    public readonly record struct GrimsonContextScore(
        TargetSiteType Type,
        double SiteTypeContribution,
        double ThreePrimePairingContribution,
        double LocalAuContribution,
        double PositionContribution,
        double ThreePrimePairingScore,
        double LocalAuFraction,
        double? ContextScore);

    // Regression constants of targetscan_50_context_scores.pl ("Regression info from Grimson et al., 2007
    // supp data"), indexed by the perl site type 1 = 7mer-A1 ("1a"), 2 = 7mer-m8, 3 = 8mer.
    private static readonly double[] GrimsonSiteTypeContribution = { 0, -0.099, -0.161, -0.310 };
    private static readonly double[] GrimsonAuSlope = { 0, -0.42, -0.5, -0.64 };
    private static readonly double[] GrimsonAuIntercept = { 0, 0.236, 0.269, 0.365 };
    private static readonly double[] GrimsonPositionSlope = { 0, 0.000072, 0.000091, 0.000172 };
    private static readonly double[] GrimsonPositionIntercept = { 0, -0.032, -0.037, -0.07 };
    private static readonly double[] GrimsonThreePrimeSlope = { 0, -0.0211, -0.031, -0.0041 };
    private static readonly double[] GrimsonThreePrimeIntercept = { 0, 0.046, 0.067, 0.011 };
    private const int GrimsonMaxDistToUtrEnd = 1500;   // $maxDistToNearestEndOfUTREnd
    private const int GrimsonAuFlank = 30;             // substr(..., 30)

    // Perl site type 1..3 for the three site classes TargetScan 5.0 scores; 0 for every other class.
    private static int GrimsonPerlType(TargetSiteType type) => type switch
    {
        TargetSiteType.Seed7merA1 => 1,
        TargetSiteType.Seed7merM8 => 2,
        TargetSiteType.Seed8mer => 3,
        _ => 0
    };

    /// <summary>
    /// TargetScan 5.0 / Grimson et al. (2007) context score of a seed site: site type + 3' pairing +
    /// local AU + position, each with the published regression constants. <paramref name="mRnaSequence"/>
    /// is the 3'UTR (index 0 = first nt after the stop codon); <paramref name="siteStart"/> /
    /// <paramref name="siteEnd"/> are the 0-based inclusive coordinates of a <see cref="TargetSite"/>
    /// (an 8mer includes its A1).
    /// </summary>
    /// <returns>
    /// <c>null</c> for sites TargetScan 5.0 has no coefficients for (6mer, offset 6mer,
    /// centered), for empty input or for coordinates outside the sequence. For a site with a 1-based
    /// start &lt; 15 the contributions are returned and <see cref="GrimsonContextScore.ContextScore"/>
    /// is <c>null</c> (the perl prints <c>too_close</c>).
    /// </returns>
    /// <remarks>
    /// Faithful port of <c>getLocalAUcontribution</c>, <c>getPositionContribution</c> and
    /// <c>get3primePairingContribution</c> of TargetScan 5.0 (the 3' pairing alignment is shared with the
    /// context++ port). Local AU: 30 nt up- and downstream, the site excluded, weights 1/(i+1) from the
    /// site edge outward (1/(i+2) on the upstream flank of a 7mer-A1 — whose window also skips the
    /// nt adjacent to the site — and on the downstream flank of an 8mer / 7mer-A1; the first two nt
    /// downstream of a 7mer-m8 weigh ½ each). TargetScan 5.0 coordinates exclude the A1 of an 8mer, so the
    /// A1 enters the 8mer's downstream window; this port keeps that (it is part of the fit). Near the 5'
    /// end TargetScan 5.0 passes a negative <c>substr</c> offset (a defect TargetScan fixed in 5.3 by
    /// clipping); the window is clipped at the UTR start here.
    /// </remarks>
    public static GrimsonContextScore? ScoreTargetSiteGrimson(
        string mRnaSequence, string miRnaSequence, int siteStart, int siteEnd, TargetSiteType type)
    {
        int perlType = GrimsonPerlType(type);
        if (perlType == 0 || string.IsNullOrEmpty(mRnaSequence) || string.IsNullOrEmpty(miRnaSequence)
            || siteStart < 0 || siteEnd >= mRnaSequence.Length || siteStart > siteEnd)
            return null;

        string mrna = NormalizeSeed(mRnaSequence);
        string mirna = NormalizeSeed(miRnaSequence);

        double fraction = GrimsonLocalAuFraction(mrna, siteStart, siteEnd, perlType, GrimsonAuFlank);
        double au = RoundPerl3(fraction * GrimsonAuSlope[perlType] + GrimsonAuIntercept[perlType]);
        double position = GrimsonPositionContribution(mrna.Length, siteStart, siteEnd, perlType);
        double threePrimeRaw = ThreePrimePairingRaw(mrna, mirna, siteStart, siteEnd, type);
        double threePrime = threePrimeRaw * GrimsonThreePrimeSlope[perlType] + GrimsonThreePrimeIntercept[perlType];
        double siteTypeTerm = GrimsonSiteTypeContribution[perlType];

        double? total = siteStart + 1 < MinDistToCds
            ? null
            : siteTypeTerm + au + position + threePrime;

        return new GrimsonContextScore(type, siteTypeTerm, threePrime, au, position, threePrimeRaw, fraction, total);
    }

    /// <summary>
    /// <see cref="ScoreTargetSiteGrimson(string, string, int, int, TargetSiteType)"/> for a site returned by
    /// <see cref="FindTargetSites"/>.
    /// </summary>
    public static GrimsonContextScore? ScoreTargetSiteGrimson(string mRnaSequence, MiRna miRna, TargetSite site) =>
        ScoreTargetSiteGrimson(mRnaSequence, miRna.Sequence, site.Start, site.End, site.Type);

    // getPositionContribution (5.0 coordinates: the A1 of an 8mer is not part of [utrStart, utrEnd]).
    private static double GrimsonPositionContribution(int utrLength, int siteStart, int siteEnd, int perlType)
    {
        int utrStart = siteStart + 1;
        int utrEnd = siteEnd + 1 - (perlType == 3 ? 1 : 0);
        int dist = Math.Min(utrStart - 1, utrLength - utrEnd);
        if (dist > GrimsonMaxDistToUtrEnd) dist = GrimsonMaxDistToUtrEnd;
        return RoundPerl3(dist * GrimsonPositionSlope[perlType] + GrimsonPositionIntercept[perlType]);
    }

    // getLocalAUcontribution: Σ weight(A/U) / Σ weight, over up to `flank` nt on each side of the site.
    // Upstream: the flank nt ending at utrStart−1 (utrStart−2 for 7mer-A1: perl substr(utrStart−32, 30)),
    // walked outward from the site; downstream: from 1-based utrEnd+1 (5.0 coordinates).
    private static double GrimsonLocalAuFraction(string mrna, int siteStart, int siteEnd, int perlType, int flank)
    {
        int utrStart = siteStart + 1;
        int utrEnd = siteEnd + 1 - (perlType == 3 ? 1 : 0);

        double sum = 0.0, max = 0.0;

        int upEndExclusive = utrStart - 1 - (perlType == 1 ? 1 : 0);   // 0-based exclusive end of the upstream window
        int upOffset = perlType == 1 ? 2 : 1;
        for (int i = 0; i < flank; i++)
        {
            int idx = upEndExclusive - 1 - i;
            if (idx < 0) break;
            double w = 1.0 / (i + upOffset);
            if (mrna[idx] is 'A' or 'U') sum += w;
            max += w;
        }

        for (int i = 0; i < flank; i++)
        {
            int idx = utrEnd + i;
            if (idx >= mrna.Length) break;
            double w = perlType switch
            {
                2 => i == 0 ? 0.5 : 1.0 / (i + 1),   // `if ($i == 0) { $scoreThisPos = 1 / 2; }`
                _ => 1.0 / (i + 2)
            };
            if (mrna[idx] is 'A' or 'U') sum += w;
            max += w;
        }

        return max == 0.0 ? 0.0 : sum / max;
    }

    #endregion

    #region Centered sites (Shin et al. 2010)

    /// <summary>
    /// Finds centered sites (Shin et al. 2010, Mol Cell 38:789): 3'UTR sites that lack perfect seed pairing
    /// (miRNA nt 2–7 are not all Watson–Crick paired) and instead pair the centre of the miRNA with at
    /// least 11 contiguous Watson–Crick pairs — nt 4–14, nt 5–15 or nt 4–15. G:U wobble does not count.
    /// </summary>
    /// <param name="mRnaSequence">3'UTR / mRNA (DNA T → U applied internally).</param>
    /// <param name="miRna">The query miRNA (at least 15 nt).</param>
    /// <param name="excludeThreePrimeCompensatory">
    /// Shin et al. define the class as lacking "both perfect seed pairing and 3'-compensatory pairing".
    /// When <c>true</c> (default) a candidate that is also a 3'-compensatory site in the sense of
    /// <see cref="FindThreePrimeCompensatorySites"/> (Friedman et al. 2009 thresholds) is not reported as
    /// centered. Pass <c>false</c> for the bare 11-contiguous-pair rule.
    /// </param>
    /// <param name="allowSingleMismatch">
    /// When <c>true</c> also reports the "near-perfect" 11-mer class analysed by Shin et al. 2010 (Fig. S1D/F legend):
    /// 10 of the 11 positions of a window (nt 4–14 or nt 5–15) are Watson–Crick pairs and the remaining position is a
    /// mismatch or G:U wobble. A defect at the first or the last position of the window is excluded, as in the paper
    /// (those sites are perfect 10-mers). Default <c>false</c>: only perfect runs.
    /// </param>
    /// <remarks>
    /// <see cref="TargetSite.Start"/>/<see cref="TargetSite.End"/> span the contiguous paired run (11 or 12 nt,
    /// <see cref="TargetSite.SeedMatchLength"/>); the duplex fields are built like those of
    /// <see cref="FindTargetSites"/>. TargetScan has no coefficients for centered sites, so
    /// <see cref="TargetSite.Score"/> is 0 and <see cref="TargetSite.ContextScore"/> is <c>null</c>.
    /// The miRNA must be at least 15 nt long (nt 4–15 are examined); a shorter miRNA yields no sites.
    /// The near-perfect class (<paramref name="allowSingleMismatch"/>) follows the Shin et al. supplement (Fig. S1D/F legend).
    /// Shin's wording "without substantial pairing to either the 5' or the 3' ends" has no published
    /// number and is not tested (see docs/Validation/review-2026-09/B13.md F61).
    /// </remarks>
    public static IEnumerable<TargetSite> FindCenteredSites(
        string mRnaSequence, MiRna miRna, bool excludeThreePrimeCompensatory = true, bool allowSingleMismatch = false)
    {
        if (string.IsNullOrEmpty(mRnaSequence) || string.IsNullOrEmpty(miRna.Sequence))
            yield break;

        string mrna = NormalizeSeed(mRnaSequence);
        string mirna = NormalizeSeed(miRna.Sequence);
        const int firstNt = 4, lastNt = 15;
        if (mirna.Length < lastNt) yield break;

        // miRNA nt k (1-based) pairs mrna[i + lastNt − k]: window of 12 nt i..i+11 for nt 15..4.
        for (int i = 0; i + (lastNt - firstNt) < mrna.Length; i++)
        {
            bool Paired(int nt) => IsWatsonCrick(mirna[nt - 1], mrna[i + lastNt - nt]);

            bool seed = true;
            for (int nt = 2; nt <= 7 && seed; nt++)
                seed = i + lastNt - nt < mrna.Length && Paired(nt);
            if (seed) continue;   // a canonical seed site, not a centered one

            bool run4to14 = CenteredWindowPairs(4, 14, Paired, allowSingleMismatch);
            bool run5to15 = CenteredWindowPairs(5, 15, Paired, allowSingleMismatch);
            if (!run4to14 && !run5to15) continue;

            if (excludeThreePrimeCompensatory
                && ClassifyThreePrimeCompensatory(mrna, mirna, i + lastNt - 1,
                    CompensatoryMinScoreGu, CompensatoryMinScoreMismatch) is not null)
                continue;

            int ntFrom = run4to14 ? 4 : 5;
            int ntTo = run5to15 ? 15 : 14;
            int start = i + lastNt - ntTo;
            int length = ntTo - ntFrom + 1;
            yield return CreateTargetSite(mrna, start, length, i + lastNt - 1, mirna, miRna.Name, TargetSiteType.Centered, length);
        }
    }

    // True when nt from..to are all Watson–Crick pairs, or (allowSingleMismatch) exactly one interior position
    // (not the first or last of the window) is a mismatch / wobble and the rest are Watson–Crick pairs.
    private static bool CenteredWindowPairs(int from, int to, Func<int, bool> paired, bool allowSingleMismatch)
    {
        int defects = 0, defectNt = 0;
        for (int nt = from; nt <= to; nt++)
        {
            if (paired(nt)) continue;
            if (!allowSingleMismatch || ++defects > 1) return false;
            defectNt = nt;
        }
        return defects == 0 || (defectNt != from && defectNt != to);
    }

    #endregion

    #region 3'-compensatory sites (Friedman et al. 2009; Bartel 2009)

    /// <summary>Friedman et al. 2009 Table 1: minimum 3'-pairing score of a 7mer/8mer site with one G:U wobble opposite miRNA nt 2–7.</summary>
    public const double CompensatoryMinScoreGu = 6.0;

    /// <summary>Friedman et al. 2009 Table 1: minimum 3'-pairing score of a 7mer/8mer site with one mismatch opposite miRNA nt 2–7.</summary>
    public const double CompensatoryMinScoreMismatch = 7.0;

    /// <summary>
    /// Friedman et al. 2009 Table 1: minimum branch-length score (conservation) of a 3'-compensatory site — defined for
    /// Friedman's own tree (UCSC 28-genome vertebrate alignments, branch lengths by DNAML; the 3'UTR analysis used 22 non-fish genomes); the TargetScan trees bundled here have a different scale (see
    /// <see cref="FindThreePrimeCompensatorySites"/>). Default of the optional conservation filter.
    /// </summary>
    public const double CompensatoryMinBranchLength = 1.0;

    /// <summary>
    /// Finds 3'-compensatory sites (Friedman et al. 2009, Genome Res 19:92; Bartel 2009, Cell 136:215): a 7mer-m8,
    /// 7mer-A1 or 8mer seed match that carries exactly ONE imperfection — a G:U wobble or a single-nucleotide
    /// mismatch — opposite miRNA nt 2–7, compensated by 3' pairing (Grimson et al. 2007 3'-pairing score) of at
    /// least <paramref name="minScoreGu"/> / <paramref name="minScoreMismatch"/>.
    /// </summary>
    /// <param name="mRnaSequence">3'UTR / mRNA (DNA T → U applied internally).</param>
    /// <param name="miRna">The query miRNA.</param>
    /// <param name="minScoreGu">3'-pairing score cut-off for a G:U wobble site (default 6.0 = Friedman 2009 Table 1).</param>
    /// <param name="minScoreMismatch">3'-pairing score cut-off for a mismatch site (default 7.0 = Friedman 2009 Table 1).</param>
    /// <param name="branchLengthScore">
    /// Optional conservation filter (Friedman 2009 Table 1: "branch length ≥ 1.0"): the branch-length score of a found
    /// site (the total branch length of the species in which that site is perfectly aligned, see
    /// <see cref="ComputeBranchLengthScore"/>). <c>null</c> (default) = no conservation filter. Build one from a
    /// multi-species 3'UTR alignment and a tree with <see cref="CreateAlignedSiteBranchLengthScorer"/>, or pass any
    /// own function (the argument is the site as returned, coordinates relative to <paramref name="mRnaSequence"/>).
    /// </param>
    /// <param name="minBranchLength">
    /// Minimum branch-length score for a site to be kept when <paramref name="branchLengthScore"/> is given
    /// (<c>score ≥ minBranchLength</c>; default <see cref="CompensatoryMinBranchLength"/> = 1.0). Ignored without a scorer.
    /// </param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minBranchLength"/> is negative or not finite.</exception>
    /// <remarks>
    /// Definition, as published: "A mismatch or G:U wobble must occur opposite miRNA seed nucleotides 2–7" (Fig. 3
    /// legend); the site must otherwise be a 7mer or 8mer (nt 8 and/or the A opposite nt 1 present, nt 8 a
    /// Watson–Crick pair); Table 1 lists "all 7mer and 8mer G:U wobble sites with 3'-pairing score ≥ 6.0" and
    /// mismatched sites with a score ≥ 7.0 (bulged sites showed no conserved enrichment and are not emitted).
    /// The score is <see cref="ThreePrimePairingRaw"/> in the register of the equivalent canonical site
    /// (Friedman: ≥ 6.5 ≙ ≥ 9 contiguous 3' pairs centred on nt 13–17, all validated examples). TargetScan 7/8
    /// distributes the resulting sets as data only, so no reference code exists; the numbers above are the published definition.
    /// <para>
    /// Conservation filter (opt-in, <paramref name="branchLengthScore"/>): Table 1 additionally requires a branch
    /// length ≥ 1.0 (legend, verbatim: "all 7mer and 8mer G:U wobble sites with 3'-pairing score ≥6.0 and branch length ≥1.0"). The legend attaches it to the G:U wobble list; it is applied here to every returned site
    /// (the sentence for the mismatch list names only the human 3'-pairing score), so the filter is a documented
    /// choice, not a verified reading of the table. IMPORTANT: the value 1.0 is defined for Friedman's own tree (UCSC
    /// 28-genome vertebrate alignments, branch lengths by DNAML; the 3'UTR analysis used the 22 non-fish genomes). The TargetScan 7 trees bundled in this library (84 species,
    /// <see cref="GetTargetScanBinTree"/>; <see cref="GetTargetScanGenericTree"/>) have a different scale
    /// (e.g. the bin thresholds of <see cref="TargetScanUtrBinThresholds"/> run from 0 to 5.78), so 1.0 has no fixed meaning there and
    /// <paramref name="minBranchLength"/> stays a caller parameter; Friedman's tree itself is not bundled.
    /// </para>
    /// Sites are returned as <see cref="TargetSiteType.ThreePrimeCompensatory"/>: Start/End as the canonical
    /// site of the same shape, <see cref="TargetSite.SeedMatchLength"/> = number of Watson–Crick pairs in nt 2–8,
    /// <see cref="TargetSite.Score"/> = 0 and <see cref="TargetSite.ContextScore"/> = null (no TargetScan coefficients).
    /// <see cref="FindTargetSites"/> never returns them.
    /// </remarks>
    public static IEnumerable<TargetSite> FindThreePrimeCompensatorySites(
        string mRnaSequence, MiRna miRna,
        double minScoreGu = CompensatoryMinScoreGu, double minScoreMismatch = CompensatoryMinScoreMismatch,
        Func<TargetSite, double>? branchLengthScore = null, double minBranchLength = CompensatoryMinBranchLength)
    {
        if (branchLengthScore is not null && !(double.IsFinite(minBranchLength) && minBranchLength >= 0.0))
            throw new ArgumentOutOfRangeException(nameof(minBranchLength), minBranchLength, "minBranchLength must be a finite value >= 0.");
        return FindThreePrimeCompensatorySitesCore(mRnaSequence, miRna, minScoreGu, minScoreMismatch, branchLengthScore, minBranchLength);
    }

    private static IEnumerable<TargetSite> FindThreePrimeCompensatorySitesCore(
        string mRnaSequence, MiRna miRna, double minScoreGu, double minScoreMismatch,
        Func<TargetSite, double>? branchLengthScore, double minBranchLength)
    {
        if (string.IsNullOrEmpty(mRnaSequence) || string.IsNullOrEmpty(miRna.Sequence))
            yield break;

        string mrna = NormalizeSeed(mRnaSequence);
        string mirna = NormalizeSeed(miRna.Sequence);
        if (mirna.Length < 8) yield break;

        // n1 = index of the mRNA base opposite miRNA nt 1 (may equal mrna.Length for a site flush with the end).
        for (int n1 = 6; n1 <= mrna.Length; n1++)
        {
            var c = ClassifyThreePrimeCompensatory(mrna, mirna, n1, minScoreGu, minScoreMismatch);
            if (c is null) continue;
            var site = CreateTargetSite(mrna, c.Value.Start, c.Value.End - c.Value.Start + 1, n1, mirna,
                miRna.Name, TargetSiteType.ThreePrimeCompensatory, c.Value.WcPairs);
            if (branchLengthScore is not null && !(branchLengthScore(site) >= minBranchLength))
                continue;
            yield return site;
        }
    }

    private readonly record struct CompensatoryCandidate(int Start, int End, int WcPairs);

    // Classification of the register with miRNA nt 1 opposite mrna[n1]; null unless a 3'-compensatory site.
    private static CompensatoryCandidate? ClassifyThreePrimeCompensatory(
        string mrna, string mirna, int n1, double minScoreGu, double minScoreMismatch)
    {
        if (mirna.Length < 8 || n1 < 6 || n1 > mrna.Length) return null;

        int imperfect = 0;
        bool wobble = false;
        for (int nt = 2; nt <= 7; nt++)
        {
            int idx = n1 - (nt - 1);
            char m = mrna[idx];
            var type = RnaSecondaryStructure.GetBasePairType(mirna[nt - 1], m);
            if (type == RnaSecondaryStructure.BasePairType.WatsonCrick) continue;
            if (++imperfect > 1) return null;
            wobble = type == RnaSecondaryStructure.BasePairType.Wobble;
        }
        if (imperfect != 1) return null;

        bool hasPos8 = n1 - 7 >= 0 && IsWatsonCrick(mirna[7], mrna[n1 - 7]);
        bool hasA1 = n1 < mrna.Length && mrna[n1] == 'A';
        if (!hasPos8 && !hasA1) return null;   // 6mer-shaped: not a 7mer / 8mer

        TargetSiteType shape = hasPos8 ? TargetSiteType.Seed7merM8 : TargetSiteType.Seed7merA1;
        if (hasPos8 && hasA1) shape = TargetSiteType.Seed8mer;
        int start = hasPos8 ? n1 - 7 : n1 - 6;
        int end = hasA1 ? n1 : n1 - 1;

        double score = ThreePrimePairingRaw(mrna, mirna, start, end, shape);
        if (score < (wobble ? minScoreGu : minScoreMismatch)) return null;

        return new CompensatoryCandidate(start, end, 5 + (hasPos8 ? 1 : 0));
    }

    // Watson-Crick (A-U, G-C) only: G:U wobble pairs do not count towards the centered-site runs.
    private static bool IsWatsonCrick(char miRnaBase, char targetBase) =>
        RnaSecondaryStructure.GetBasePairType(miRnaBase, targetBase) == RnaSecondaryStructure.BasePairType.WatsonCrick;

    #endregion
}
