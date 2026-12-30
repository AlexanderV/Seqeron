using Seqeron.Genomics.Infrastructure;
using System.Globalization;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 — bisulfite sequencing analysis: Bismark-style methylation calling in every context on both
// strands, estimation of the non-conversion rate from an unmethylated control, merging of the two strands of a
// symmetric site, and a seeded conversion simulator with incomplete conversion.
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>
    /// A bisulfite read aligned to the forward reference, with the strand of the original DNA molecule it came from.
    /// </summary>
    /// <param name="Sequence">Read bases, aligned base-for-base to the reference from <paramref name="StartPosition"/> (case-insensitive).</param>
    /// <param name="StartPosition">0-based forward-reference coordinate of the first read base (bases left of 0 or right of the reference end are ignored).</param>
    /// <param name="ReverseStrand">
    /// <c>false</c> (default): read of the original top strand (Bismark <c>CT</c> read conversion; unconverted cytosines read C, converted read T).
    /// <c>true</c>: read of the original bottom strand shown in forward-reference orientation (Bismark <c>GA</c> read conversion; the
    /// cytosine of the bottom strand is the forward <c>G</c>: unconverted reads G, converted reads A).
    /// </param>
    public readonly record struct BisulfiteRead(string Sequence, int StartPosition, bool ReverseStrand = false)
    {
        /// <summary>
        /// <c>true</c> when the sequenced strand is the complement of the original strand (non-directional libraries: Bismark CTOT/CTOB;
        /// for a pair this describes read 1). It only fixes the sequencing direction, used by 5'/3' trimming, M-bias positions and the
        /// paired-end overlap rule: the read's 5' end is its rightmost base when <see cref="ReverseStrand"/> XOR this flag
        /// (<c>false</c>, the default, is a directional library: OT reads run left to right, OB reads right to left).
        /// </summary>
        public bool ComplementaryStrand { get; init; }

        /// <summary>Base qualities (Phred+33), in the orientation of <see cref="Sequence"/>; needed only for <see cref="BisulfiteCallingOptions.MinBaseQuality"/>.</summary>
        public string? Qualities { get; init; }

        /// <summary>
        /// SAM CIGAR of a gapped alignment (<c>M</c>, <c>I</c>, <c>D</c>, <c>S</c>; the form Bismark/Bowtie 2 write for end-to-end alignments), in forward-reference
        /// orientation; <c>null</c> (default) = ungapped, base-for-base from <see cref="StartPosition"/>. <see cref="StartPosition"/> is then the reference position
        /// of the first <c>M</c> column. Inserted and soft-clipped bases make no call, and a cytosine's context is read from the read-aligned genomic string exactly as
        /// Bismark builds it (<c>extract_corresponding_genomic_sequence_single_end</c>: deletions are skipped, inserted/clipped bases are <c>X</c>, so a context base
        /// lost to an indel leaves the call unclassified). Single-end calling only.
        /// </summary>
        public string? Cigar { get; init; }
    }

    #endregion

    #region Methylation calling from reads

    private static readonly HashSet<MethylationType> AllCytosineContexts =
        new() { MethylationType.CpG, MethylationType.CHG, MethylationType.CHH };

    /// <summary>
    /// Calls methylation at every cytosine of the requested contexts, on both strands, from aligned bisulfite reads
    /// — the per-cytosine call of Bismark's <c>methylation_call</c> (Krueger &amp; Andrews 2011).
    /// </summary>
    /// <param name="referenceSequence">Forward reference (case-insensitive; non-ACGT context bases leave a cytosine unclassified).</param>
    /// <param name="bisulfiteReads">Aligned reads with their strand (see <see cref="BisulfiteRead"/>).</param>
    /// <param name="contexts">Contexts to report; <c>null</c> = CpG, CHG and CHH (Bismark reports all three).</param>
    /// <returns>
    /// One <see cref="MethylationSite"/> per covered cytosine, ascending by forward position. A top-strand cytosine is reported at the
    /// position of its <c>C</c>, a bottom-strand cytosine at the position of the opposite <c>G</c> with
    /// <see cref="MethylationSite.ReverseStrand"/> = <c>true</c> (as <see cref="FindMethylationSites(string,bool)"/>).
    /// </returns>
    /// <remarks>
    /// <para>
    /// Call rule (Bismark <c>CT</c>/<c>GA</c> branches, v0.24.2, run unmodified as oracle): on a top-strand read, a read <c>C</c> at a reference
    /// <c>C</c> is a methylated call and a read <c>T</c> an unmethylated call; on a bottom-strand read, a read <c>G</c> at a reference
    /// <c>G</c> is methylated and a read <c>A</c> unmethylated. Every other read base (mismatch, <c>N</c>) is not a call. The
    /// context of the cytosine is read from the reference (<see cref="GetMethylationContext(string,int,bool)"/>); cytosines with an incomplete
    /// or <c>N</c>-containing context are not reported (Bismark's "unknown context" calls <c>U</c>/<c>u</c>).
    /// </para>
    /// <para>
    /// Level = methylated / (methylated + unmethylated) and <see cref="MethylationSite.Coverage"/> = methylated + unmethylated (Bismark
    /// percentage formula); uncovered cytosines are omitted. Exceptions are thrown eagerly.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="bisulfiteReads"/> is null.</exception>
    /// <exception cref="ArgumentException">A read has a null sequence.</exception>
    public static IEnumerable<MethylationSite> CalculateMethylationFromBisulfite(
        string referenceSequence,
        IEnumerable<BisulfiteRead> bisulfiteReads,
        IReadOnlySet<MethylationType>? contexts = null)
    {
        ArgumentNullException.ThrowIfNull(bisulfiteReads);
        if (string.IsNullOrEmpty(referenceSequence))
            return Array.Empty<MethylationSite>();

        return ToSites(referenceSequence, CountBisulfiteCalls(referenceSequence, bisulfiteReads, contexts ?? AllCytosineContexts));
    }

    private readonly record struct CallCount(int Position, bool Reverse, MethylationType Type, int Methylated, int Total);

    /// <summary>Tallies the C/T (top) and G/A (bottom) calls of the whole reads per cytosine; covered cytosines only, ascending by position.</summary>
    private static List<CallCount> CountBisulfiteCalls(
        string reference,
        IEnumerable<BisulfiteRead> reads,
        IReadOnlySet<MethylationType> contexts) =>
        Tally(SingleEndCalls(reference, reads, new BisulfiteCallingOptions()), contexts);

    #endregion

    #region Non-conversion rate

    /// <summary>
    /// Estimates the bisulfite non-conversion (background) rate from the calls of an unmethylated control — the fraction of
    /// control cytosines that still read as cytosine: Σ methylated reads / Σ coverage.
    /// </summary>
    /// <param name="controlSites">Measured cytosines of the unmethylated control (e.g. lambda spike-in, chloroplast, chrM), all contexts and strands pooled.</param>
    /// <returns>The non-conversion rate in [0, 1]; <c>1 − rate</c> is the conversion efficiency.</returns>
    /// <remarks>
    /// methylpy <c>calculate_non_conversion_rate</c> sums the methylated and total read counts of every line of the control region and
    /// divides (<c>mc / h</c>); Schultz et al. (2012, Box 1) use such a rate as the background of the binomial test
    /// (<see cref="GenerateMethylationProfile(IEnumerable{MethylationSite},double,double)"/>) and note it can be subtracted
    /// from the levels (<see cref="SubtractNonConversionRate"/>). Methylated reads of a site = round(level · coverage).
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="controlSites"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A site is invalid (see <see cref="GenerateMethylationProfileByLevel(IEnumerable{MethylationSite},double)"/>).</exception>
    /// <exception cref="ArgumentException">The control has no coverage (the rate is undefined).</exception>
    public static double EstimateNonConversionRate(IEnumerable<MethylationSite> controlSites)
    {
        ArgumentNullException.ThrowIfNull(controlSites);
        var sites = controlSites.ToList();
        ValidateProfileSites(sites);

        long methylated = 0, total = 0;
        foreach (var s in sites)
        {
            methylated += MethylatedReads(s);
            total += s.Coverage;
        }
        return NonConversionRate(methylated, total);
    }

    /// <summary>
    /// Estimates the non-conversion rate directly from reads of an unmethylated control sequence: every informative
    /// call of the requested contexts, both strands, enters Σ methylated / Σ (methylated + unmethylated).
    /// </summary>
    /// <param name="controlReference">Reference of the control (e.g. the lambda genome).</param>
    /// <param name="controlReads">Reads aligned to it.</param>
    /// <param name="contexts">Contexts counted; <c>null</c> = CpG, CHG and CHH.</param>
    /// <exception cref="ArgumentException">The control reference is empty or has no informative call.</exception>
    public static double EstimateNonConversionRate(
        string controlReference,
        IEnumerable<BisulfiteRead> controlReads,
        IReadOnlySet<MethylationType>? contexts = null)
    {
        ArgumentNullException.ThrowIfNull(controlReads);
        if (string.IsNullOrEmpty(controlReference))
            throw new ArgumentException("The control reference must not be empty.", nameof(controlReference));

        var counts = CountBisulfiteCalls(controlReference, controlReads, contexts ?? AllCytosineContexts);
        return NonConversionRate(counts.Sum(c => (long)c.Methylated), counts.Sum(c => (long)c.Total));
    }

    private static double NonConversionRate(long methylated, long total) =>
        total > 0
            ? (double)methylated / total
            : throw new ArgumentException("The unmethylated control has no coverage; the non-conversion rate is undefined.");

    /// <summary>
    /// Subtracts the estimated non-conversion rate from the mean/weighted methylation levels of a profile, as Schultz et al. (2012,
    /// Box 1) describe for "concerns about unconverted cytosines" ("the estimated non-conversion rate can be subtracted from the
    /// mean or weighted methylation levels"). A level cannot be negative: results are clamped at 0.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="nonConversionRate"/> is NaN or outside [0, 1].</exception>
    public static MethylationProfile SubtractNonConversionRate(MethylationProfile profile, double nonConversionRate)
    {
        ValidateRate(nonConversionRate);
        static double Sub(double level, double rate) => Math.Max(0.0, level - rate);
        return profile with
        {
            GlobalMethylation = Sub(profile.GlobalMethylation, nonConversionRate),
            CpGMethylation = Sub(profile.CpGMethylation, nonConversionRate),
            CHGMethylation = Sub(profile.CHGMethylation, nonConversionRate),
            CHHMethylation = Sub(profile.CHHMethylation, nonConversionRate),
        };
    }

    private static void ValidateRate(double rate)
    {
        if (!(rate >= 0.0 && rate <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(rate), rate, "Non-conversion rate must be in [0, 1].");
    }

    #endregion

    #region Merging the two strands of a symmetric site

    /// <summary>
    /// Merges the read counts of the two strands of every symmetric CpG site (and optionally CHG site) into one unit, as
    /// Schultz et al. (2012) describe ("combine the read counts from both strands, i.e., count the symmetric sites as one unit"),
    /// Bismark <c>coverage2cytosine --merge_CpG</c> and methylKit <c>destrand</c>.
    /// </summary>
    /// <param name="sites">Measured sites with <see cref="MethylationSite.ReverseStrand"/> set per strand.</param>
    /// <param name="includeChg">
    /// Also pair CHG sites (a forward <c>C</c> at <i>p</i> with the bottom-strand cytosine at <i>p</i>+2, the complement of the same
    /// CAG/CTG trinucleotide; the opposite strand of a <c>CCG</c> reads <c>CGG</c>, a CpG, so that top site stays unpaired). Off by
    /// default: Bismark, methylKit and Schultz define the merge for CpG only.
    /// </param>
    /// <param name="maxDiscordance">
    /// When set (fraction in [0, 1]), a pair whose two strands are both measured and whose levels differ by more than this (strict) is not
    /// merged (Bismark <c>--discordance</c>, which takes percentage points; levels compared after rounding to 6 decimals of a percent like
    /// the script). Both original sites are then omitted from the result.
    /// </param>
    /// <returns>
    /// Merged units (<see cref="MethylationSite.Position"/> = the forward position of the top-strand <c>C</c>, <see cref="MethylationSite.Context"/> =
    /// <c>CG</c> for CpG and the top-strand trinucleotide for CHG, <see cref="MethylationSite.ReverseStrand"/> = <c>false</c>, counts pooled) plus every
    /// other site unchanged, ascending by position. A merged unit with no coverage is dropped (Bismark writes pooled coverage ≥ 1 only);
    /// a unit measured on one strand only keeps that strand's counts.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A site is invalid or <paramref name="maxDiscordance"/> is outside [0, 1].</exception>
    public static IReadOnlyList<MethylationSite> MergeStrands(
        IEnumerable<MethylationSite> sites,
        bool includeChg = false,
        double? maxDiscordance = null) =>
        MergeStrands(sites, includeChg, maxDiscordance, out _);

    /// <inheritdoc cref="MergeStrands(IEnumerable{MethylationSite},bool,double?)"/>
    /// <param name="sites">Measured sites.</param>
    /// <param name="includeChg">Also pair CHG sites.</param>
    /// <param name="maxDiscordance">Discordance cut-off (fraction), or <c>null</c> for none.</param>
    /// <param name="discordantPairs">The (top, bottom) pairs held back by <paramref name="maxDiscordance"/> (Bismark's <c>discordant_CpG_evidence.cov</c>), strand totals pooled per strand.</param>
    public static IReadOnlyList<MethylationSite> MergeStrands(
        IEnumerable<MethylationSite> sites,
        bool includeChg,
        double? maxDiscordance,
        out IReadOnlyList<(MethylationSite Top, MethylationSite Bottom)> discordantPairs)
    {
        ArgumentNullException.ThrowIfNull(sites);
        var siteList = sites.ToList();
        ValidateProfileSites(siteList);
        if (maxDiscordance is { } d && !(d >= 0.0 && d <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(maxDiscordance), d, "Discordance cut-off must be a fraction in [0, 1].");

        var result = new List<MethylationSite>();
        var discordant = new List<(MethylationSite, MethylationSite)>();

        // Unit key = forward position of the top-strand cytosine; the bottom-strand partner sits at +1 (CpG) or +2 (CHG).
        var units = new Dictionary<(MethylationType Type, int Top), (MethylationSite? TopSite, MethylationSite? BottomSite)>();
        foreach (var s in siteList)
        {
            int partnerOffset = s.Type switch
            {
                MethylationType.CpG => 1,
                MethylationType.CHG when includeChg => 2,
                _ => 0
            };
            if (partnerOffset == 0)
            {
                result.Add(s);
                continue;
            }

            int topPos = s.ReverseStrand ? s.Position - partnerOffset : s.Position;
            units.TryGetValue((s.Type, topPos), out var u);
            u = s.ReverseStrand
                ? (u.TopSite, PoolSites(u.BottomSite, s))
                : (PoolSites(u.TopSite, s), u.BottomSite);
            units[(s.Type, topPos)] = u;
        }

        foreach (var ((type, topPos), (top, bottom)) in units)
        {
            if (maxDiscordance is { } cutoff && top is { Coverage: > 0 } t && bottom is { Coverage: > 0 } b
                && Math.Abs(RoundedPercent(t) - RoundedPercent(b)) > Math.Round(cutoff * 100.0, 9))
            {
                discordant.Add((t, b));
                continue;
            }

            long methylated = (top is null ? 0 : MethylatedReads(top.Value)) + (bottom is null ? 0 : MethylatedReads(bottom.Value));
            long total = (top?.Coverage ?? 0L) + (bottom?.Coverage ?? 0L);
            if (total == 0)
                continue;

            string context = type == MethylationType.CpG
                ? "CG"
                : top?.Context ?? SequenceExtensions.ReverseComplementAcgt(bottom!.Value.Context, nonAcgt: null, foldCase: true);
            result.Add(new MethylationSite(
                Position: topPos,
                Type: type,
                Context: context,
                MethylationLevel: (double)methylated / total,
                Coverage: checked((int)total),
                ReverseStrand: false));
        }

        discordantPairs = discordant;
        return result.OrderBy(s => s.Position).ThenBy(s => s.ReverseStrand).ToList();
    }

    // Pools two measurements of the same cytosine (read counts add).
    private static MethylationSite PoolSites(MethylationSite? existing, MethylationSite added)
    {
        if (existing is not { } e)
            return added;
        long methylated = (long)MethylatedReads(e) + MethylatedReads(added);
        int coverage = checked(e.Coverage + added.Coverage);
        return e with { MethylationLevel = coverage == 0 ? 0.0 : (double)methylated / coverage, Coverage = coverage };
    }

    // coverage2cytosine: sprintf("%.6f", m / (m + u) * 100), compared as numbers (exact binary value, ties to even as in C).
    private static double RoundedPercent(MethylationSite s) =>
        double.Parse(PerlNumberFormat.Fixed((double)MethylatedReads(s) / s.Coverage * 100.0, 6), CultureInfo.InvariantCulture);

    #endregion

    #region Conversion simulation with incomplete conversion

    /// <summary>
    /// Simulates bisulfite conversion of the top strand (<paramref name="reverseStrand"/> = <c>false</c>, C→T) or of the bottom strand
    /// shown in forward-reference orientation (<paramref name="reverseStrand"/> = <c>true</c>, G→A — what a Bismark <c>GA</c>/OB read of
    /// the converted bottom strand looks like against the forward reference).
    /// </summary>
    /// <param name="sequence">Forward-strand DNA. Null or empty yields an empty string.</param>
    /// <param name="methylatedPositions">
    /// 0-based forward indices of protected (methylated) cytosines; for the bottom strand the index of the opposite <c>G</c>
    /// (the position convention of <see cref="MethylationSite.Position"/> with <see cref="MethylationSite.ReverseStrand"/>).
    /// </param>
    /// <param name="reverseStrand"><c>true</c> to convert the bottom strand (forward <c>G</c> → <c>A</c>).</param>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions,
        bool reverseStrand) =>
        ConvertStrand(sequence, methylatedPositions, reverseStrand, nonConversionRate: 0.0, methylatedConversionRate: 0.0, random: null);

    /// <summary>
    /// Seeded simulation of bisulfite conversion with <b>incomplete conversion</b>: every unprotected cytosine escapes conversion with
    /// probability <paramref name="nonConversionRate"/> and then reads as a methylated cytosine (the background that
    /// <see cref="EstimateNonConversionRate(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType})"/> measures on an unmethylated control).
    /// </summary>
    /// <param name="sequence">Forward-strand DNA.</param>
    /// <param name="methylatedPositions">Protected cytosines (see the strand overload).</param>
    /// <param name="nonConversionRate">Probability in [0, 1] that an unprotected cytosine stays a cytosine.</param>
    /// <param name="seed">Seed of the <see cref="Random"/> stream; see the determinism contract below.</param>
    /// <param name="reverseStrand"><c>true</c> to convert the bottom strand (G→A).</param>
    /// <remarks>
    /// <para>
    /// <b>Determinism contract.</b> The stream is <c>new Random(seed)</c>. Scanning the sequence from index 0, each <i>unprotected</i>
    /// cytosine (forward <c>C</c>/<c>c</c>, or <c>G</c>/<c>g</c> for the bottom strand) consumes exactly one <see cref="Random.NextDouble"/>
    /// <c>u</c> and escapes conversion iff <c>u &lt; nonConversionRate</c>; protected cytosines and other bases consume none, and with
    /// <paramref name="nonConversionRate"/> = 0 nothing is drawn. Equal arguments therefore always give the same string, and for a fixed seed
    /// the set of escaped cytosines grows monotonically with the rate (rate 0 = <see cref="SimulateBisulfiteConversion(string,IReadOnlySet{int})"/>,
    /// rate 1 = nothing converts).
    /// </para>
    /// <para>
    /// Chemistry: Frommer et al. (1992) — unmethylated C → U (read T), 5mC stays C; incomplete conversion of unmethylated
    /// cytosines is the background that lambda/chloroplast controls estimate (methylpy, Schultz 2012 Box 1). Over-conversion of
    /// 5-methylcytosine is modelled by the overload with <c>methylatedConversionRate</c>.
    /// </para>
    /// </remarks>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions,
        double nonConversionRate,
        int seed,
        bool reverseStrand = false) =>
        ConvertStrand(sequence, methylatedPositions, reverseStrand, nonConversionRate, 0.0, new Random(seed));

    /// <inheritdoc cref="SimulateBisulfiteConversion(string,IReadOnlySet{int},double,int,bool)"/>
    /// <param name="sequence">Forward-strand DNA.</param>
    /// <param name="methylatedPositions">Protected cytosines.</param>
    /// <param name="nonConversionRate">Probability in [0, 1] that an unprotected cytosine stays a cytosine.</param>
    /// <param name="random">Caller-owned random stream, consumed as in the seeded overload (one <see cref="Random.NextDouble"/> per unprotected cytosine).</param>
    /// <param name="reverseStrand"><c>true</c> to convert the bottom strand (G→A).</param>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions,
        double nonConversionRate,
        Random random,
        bool reverseStrand = false)
    {
        ArgumentNullException.ThrowIfNull(random);
        return ConvertStrand(sequence, methylatedPositions, reverseStrand, nonConversionRate, 0.0, random);
    }

    /// <summary>
    /// Seeded simulation with both conversion errors: unprotected cytosines escape conversion with probability
    /// <paramref name="nonConversionRate"/>, and protected (5-methyl)cytosines are over-converted — deaminated to read as T/A — with
    /// probability <paramref name="methylatedConversionRate"/>.
    /// </summary>
    /// <param name="sequence">Forward-strand DNA.</param>
    /// <param name="methylatedPositions">Protected cytosines (see the strand overload).</param>
    /// <param name="nonConversionRate">Probability in [0, 1] that an unprotected cytosine stays a cytosine.</param>
    /// <param name="methylatedConversionRate">Probability in [0, 1] that a methylated cytosine is converted. 5mC deamination by bisulfite is
    /// slow but not zero (Frommer et al. 1992; Clark et al. 1994); the rate depends on the protocol, so it is caller-supplied (no default).</param>
    /// <param name="seed">Seed of the <see cref="Random"/> stream.</param>
    /// <param name="reverseStrand"><c>true</c> to convert the bottom strand (G→A).</param>
    /// <remarks>
    /// <b>Determinism contract.</b> With <paramref name="methylatedConversionRate"/> = 0 the result is that of the overload without it.
    /// With a positive rate, scanning from index 0, <i>every</i> target cytosine (protected or not) consumes exactly one
    /// <see cref="Random.NextDouble"/> <c>u</c>: an unprotected one stays iff <c>u &lt; nonConversionRate</c>, a protected one converts iff
    /// <c>u &lt; methylatedConversionRate</c>. So for a fixed seed both sets grow monotonically with their rate, and changing one
    /// (positive) rate does not move the other set.
    /// </remarks>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions,
        double nonConversionRate,
        double methylatedConversionRate,
        int seed,
        bool reverseStrand = false) =>
        ConvertStrand(sequence, methylatedPositions, reverseStrand, nonConversionRate, methylatedConversionRate, new Random(seed));

    /// <inheritdoc cref="SimulateBisulfiteConversion(string,IReadOnlySet{int},double,double,int,bool)"/>
    /// <param name="sequence">Forward-strand DNA.</param>
    /// <param name="methylatedPositions">Protected cytosines.</param>
    /// <param name="nonConversionRate">Probability in [0, 1] that an unprotected cytosine stays a cytosine.</param>
    /// <param name="methylatedConversionRate">Probability in [0, 1] that a methylated cytosine is converted.</param>
    /// <param name="random">Caller-owned random stream.</param>
    /// <param name="reverseStrand"><c>true</c> to convert the bottom strand (G→A).</param>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions,
        double nonConversionRate,
        double methylatedConversionRate,
        Random random,
        bool reverseStrand = false)
    {
        ArgumentNullException.ThrowIfNull(random);
        return ConvertStrand(sequence, methylatedPositions, reverseStrand, nonConversionRate, methylatedConversionRate, random);
    }

    private static string ConvertStrand(
        string sequence,
        IReadOnlySet<int>? methylatedPositions,
        bool reverseStrand,
        double nonConversionRate,
        double methylatedConversionRate,
        Random? random)
    {
        ValidateRate(nonConversionRate);
        if (!(methylatedConversionRate >= 0.0 && methylatedConversionRate <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(methylatedConversionRate), methylatedConversionRate, "The 5mC conversion rate must be in [0, 1].");
        if (string.IsNullOrEmpty(sequence))
            return "";

        char upperTarget = reverseStrand ? 'G' : 'C';
        char lowerTarget = reverseStrand ? 'g' : 'c';
        char upperConverted = reverseStrand ? 'A' : 'T';
        char lowerConverted = reverseStrand ? 'a' : 't';

        return string.Create(sequence.Length, sequence, (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = source[i];
                span[i] = c;
                if (c != upperTarget && c != lowerTarget)
                    continue;
                bool isMethylated = methylatedPositions is not null && methylatedPositions.Contains(i);
                if (methylatedConversionRate > 0.0)
                {
                    double u = random!.NextDouble();
                    if (isMethylated ? !(u < methylatedConversionRate) : u < nonConversionRate)
                        continue; // 5mC kept, or unmethylated C escaped conversion
                }
                else
                {
                    if (isMethylated)
                        continue; // 5mC is non-reactive (Frommer 1992)
                    if (nonConversionRate > 0.0 && random!.NextDouble() < nonConversionRate)
                        continue; // escaped conversion
                }
                span[i] = c == upperTarget ? upperConverted : lowerConverted;
            }
        });
    }

    #endregion
}
