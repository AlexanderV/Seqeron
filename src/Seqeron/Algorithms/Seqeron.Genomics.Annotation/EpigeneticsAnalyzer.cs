using Seqeron.Genomics.Infrastructure;
using System.Text;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Provides algorithms for epigenetic analysis including methylation and chromatin state.
/// </summary>
public static partial class EpigeneticsAnalyzer
{
    #region Records and Types

    /// <summary>
    /// Represents a methylation site.
    /// </summary>
    /// <param name="Position">0-based position on the supplied (forward) sequence; for a reverse-strand site the position of the
    /// reference base opposite the cytosine (the <c>G</c> on the forward strand).</param>
    /// <param name="Type">Sequence context of the cytosine.</param>
    /// <param name="Context">The cytosine and up to two downstream bases, read 5'→3' on the strand that carries the cytosine.</param>
    /// <param name="MethylationLevel">Fraction of methylated reads, methylated / (methylated + unmethylated), in [0, 1].</param>
    /// <param name="Coverage">Number of informative (C or T) reads.</param>
    /// <param name="ReverseStrand"><c>true</c> when the cytosine is on the reverse (bottom) strand — the Bismark
    /// <c>GA</c>/OB orientation; <c>false</c> (default) for the supplied (top) strand.</param>
    public readonly record struct MethylationSite(
        int Position,
        MethylationType Type,
        string Context,
        double MethylationLevel,
        int Coverage,
        bool ReverseStrand = false);

    /// <summary>
    /// Type of DNA methylation.
    /// </summary>
    public enum MethylationType
    {
        CpG,      // CG context
        CHG,      // CHG context (H = A, C, or T)
        CHH,      // CHH context
        N6A,      // 6-methyladenine (bacterial)
        N4C       // 4-methylcytosine (bacterial)
    }

    /// <summary>
    /// Represents a differentially methylated region (a methylKit tiling window called differentially methylated).
    /// </summary>
    /// <param name="Start">0-based position of the first covered cytosine of the window.</param>
    /// <param name="End">0-based position of the last covered cytosine of the window.</param>
    /// <param name="MeanDifference">Window methylation difference, treatment − control, as a fraction in [−1, 1]:
    /// methylKit <c>meth.diff</c> = C₂/(C₂+T₂) − C₁/(C₁+T₁) of the window's pooled read counts (coverage-weighted).</param>
    /// <param name="PValue">Two-sided Fisher's exact test p-value of the pooled 2×2 table.</param>
    /// <param name="CpGCount">Number of distinct covered cytosine positions in the window (union of both samples).</param>
    /// <param name="Annotation">"Hypermethylated" / "Hypomethylated" (or a feature label after <see cref="AnnotateDMRs"/>).</param>
    /// <param name="QValue">Multiple-testing-adjusted p-value over all tested windows (methylKit <c>qvalue</c>);
    /// <see cref="double.NaN"/> when the region was constructed without one.</param>
    public readonly record struct DifferentiallyMethylatedRegion(
        int Start,
        int End,
        double MeanDifference,
        double PValue,
        int CpGCount,
        string Annotation,
        double QValue = double.NaN);

    /// <summary>
    /// Multiple-testing adjustment of the per-window Fisher p-values in <see cref="FindDMRs(IEnumerable{MethylationSite}, IEnumerable{MethylationSite}, int, double, int, double, DmrQValueMethod)"/>
    /// (methylKit <c>calculateDiffMeth(adjust = ...)</c>).
    /// </summary>
    public enum DmrQValueMethod
    {
        /// <summary>SLIM (Wang, Tuominen &amp; Tsai 2011) — the methylKit default.</summary>
        Slim,

        /// <summary>Benjamini–Hochberg FDR (methylKit <c>adjust = "BH"</c>).</summary>
        BenjaminiHochberg
    }

    /// <summary>
    /// Represents a methylation profile.
    /// </summary>
    public readonly record struct MethylationProfile(
        double GlobalMethylation,
        double CpGMethylation,
        double CHGMethylation,
        double CHHMethylation,
        int TotalCpGSites,
        int MethylatedCpGSites,
        IReadOnlyList<(int Position, double Level)> MethylationByPosition);

    /// <summary>
    /// Represents a chromatin state.
    /// </summary>
    /// <summary>
    /// Chromatin states inferred from combinatorial histone-mark signatures.
    /// Names follow the Roadmap Epigenomics core/expanded model mnemonics
    /// (TssA, Enh, Tx, ReprPC, Het, TssBiv, EnhBiv, Quies).
    /// </summary>
    /// <remarks>Roadmap Epigenomics chromatin state learning (15/18-state models).</remarks>
    public enum ChromatinState
    {
        /// <summary>Active TSS / promoter (Roadmap TssA) — H3K4me3 present.</summary>
        ActivePromoter,

        /// <summary>Active enhancer (Roadmap active Enh) — H3K4me1 + H3K27ac present.</summary>
        ActiveEnhancer,

        /// <summary>Weak / poised enhancer (Roadmap Enh) — H3K4me1 present without H3K27ac.</summary>
        WeakEnhancer,

        /// <summary>Transcribed gene body (Roadmap Tx) — H3K36me3 present.</summary>
        Transcribed,

        /// <summary>Polycomb-repressed (Roadmap ReprPC) — H3K27me3 present.</summary>
        Repressed,

        /// <summary>Constitutive heterochromatin (Roadmap Het) — H3K9me3 present.</summary>
        Heterochromatin,

        /// <summary>Bivalent / poised promoter (Roadmap TssBiv) — H3K4me3 + H3K27me3.</summary>
        BivalentPromoter,

        /// <summary>Bivalent enhancer (Roadmap EnhBiv) — H3K4me1 + H3K27me3.</summary>
        BivalentEnhancer,

        /// <summary>Quiescent / low signal (Roadmap Quies) — no mark present.</summary>
        LowSignal,

        /// <summary>
        /// ZNF genes &amp; repeats (Roadmap ZNF/Rpts) — H3K36me3 together with H3K9me3. Returned by
        /// <see cref="EpigeneticsAnalyzer.PredictRoadmapChromatinState"/>; appended so the existing ordinals are unchanged.
        /// </summary>
        ZnfRepeats
    }

    /// <summary>
    /// How a chromatin state is called from histone-mark signals by <see cref="EpigeneticsAnalyzer.PredictChromatinState"/> and
    /// <see cref="EpigeneticsAnalyzer.AnnotateHistoneModifications"/>.
    /// </summary>
    public enum ChromatinStateMethod
    {
        /// <summary>
        /// Bayesian decoding with the published Roadmap Epigenomics 18-state ChromHMM model
        /// (<see cref="EpigeneticsAnalyzer.ChromHmmModel.Roadmap18CoreK27ac"/>, stationary prior; Ernst &amp; Kellis 2012;
        /// Roadmap Epigenomics Consortium 2015), the state collapsed to <see cref="ChromatinState"/>. The default.
        /// </summary>
        Roadmap18,

        /// <summary>
        /// Bayesian decoding with the published Roadmap 15-state core-marks model
        /// (<see cref="EpigeneticsAnalyzer.ChromHmmModel.Roadmap15CoreMarks"/>; five marks, H3K27ac is not used).
        /// </summary>
        Roadmap15,

        /// <summary>
        /// Legacy nine-class mark-signature table (the collapse of the Roadmap mnemonics' characteristic marks). It is not a
        /// published decoder: it agrees with <see cref="Roadmap18"/> on 39 of the 64 six-mark presence patterns.
        /// </summary>
        SignatureTable
    }

    /// <summary>
    /// Represents a histone modification.
    /// </summary>
    public readonly record struct HistoneModification(
        int Start,
        int End,
        string Mark,
        double Signal,
        ChromatinState PredictedState);

    /// <summary>
    /// Represents a chromatin accessibility region.
    /// </summary>
    public readonly record struct AccessibilityRegion(
        int Start,
        int End,
        double AccessibilityScore,
        string PeakType,
        IReadOnlyList<string> NearbyGenes)
    {
        /// <summary>The <see cref="PeakType"/> of every region called by <see cref="EpigeneticsAnalyzer.FindAccessibleRegions(System.Collections.Generic.IEnumerable{ValueTuple{int, double}}, double, int, int)"/>: the output class of MACS <c>bdgpeakcall</c> (ENCODE narrowPeak). It is a provenance tag, not a strength grade.</summary>
        public const string NarrowPeak = "narrowPeak";

        /// <summary>Peak summit position (MACS3 convention: the middle bin among those tied for the maximum score).</summary>
        public int SummitPosition { get; init; }
    }

    /// <summary>
    /// Represents an imprinted gene prediction.
    /// </summary>
    public readonly record struct ImprintedGene(
        string GeneId,
        int Start,
        int End,
        double ImprintingScore,
        string ParentalOrigin,
        bool HasDMR)
    {
        /// <summary>Fisher exact p-value of the allelic difference (set by <see cref="EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts"/>).</summary>
        public double? PValue { get; init; }

        /// <summary>Benjamini–Hochberg adjusted p-value (set by <see cref="EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts"/>).</summary>
        public double? QValue { get; init; }
    }

    /// <summary>
    /// Represents a genomic feature annotation (e.g. a gene or regulatory element)
    /// used to label differentially methylated regions by genomic context.
    /// Coordinates are 0-based, half-open in the same coordinate space as the
    /// methylation site positions.
    /// </summary>
    public readonly record struct GeneAnnotation(
        string Feature,
        int Start,
        int End);

    #endregion

    #region CpG Site Detection

    /// <summary>
    /// Finds all CpG dinucleotides in a sequence.
    /// </summary>
    public static IEnumerable<int> FindCpGSites(string sequence)
    {
        if (string.IsNullOrEmpty(sequence))
            yield break;

        sequence = SequenceCase.ToUpperAscii(sequence);

        for (int i = 0; i < sequence.Length - 1; i++)
        {
            if (sequence[i] == 'C' && sequence[i + 1] == 'G')
            {
                yield return i;
            }
        }
    }

    /// <summary>
    /// Classifies the cytosine at <paramref name="index"/> into its DNA-methylation
    /// sequence context: CpG (C followed by G), CHG (C, H, G), or CHH (C, H, H),
    /// where H is the IUPAC ambiguity code for A, C, or T (i.e. "not G").
    /// </summary>
    /// <param name="sequence">DNA sequence (case-insensitive).</param>
    /// <param name="index">0-based position; must reference a cytosine.</param>
    /// <returns>
    /// The methylation context, or <c>null</c> when the base is not a cytosine,
    /// the downstream context is incomplete, or a context base is not in {A,C,G,T}.
    /// </returns>
    /// <remarks>
    /// Context definitions: Krueger &amp; Andrews (2011) Bismark; Lister et al. (2009).
    /// H = A, C, or T per IUPAC nucleotide nomenclature (Cornish-Bowden 1985).
    /// Equals the Bismark <c>methylation_call</c> classification (v0.24.2) for every cytosine whose two
    /// downstream bases are available, on genomes over {A,C,G,T,N}: an <c>N</c> in a context position gives
    /// Bismark's "unknown context" (<c>U</c>/<c>u</c>), reported here as <c>null</c>. Other IUPAC letters
    /// (R, Y, …) are also left unclassified (Bismark's genome preparation maps them to N).
    /// Only the supplied strand is examined; see <see cref="GetMethylationContext(string,int,bool)"/> for the
    /// opposite strand.
    /// </remarks>
    public static MethylationType? GetMethylationContext(string sequence, int index) =>
        GetMethylationContext(sequence, index, reverseStrand: false);

    /// <summary>
    /// Classifies the cytosine at <paramref name="index"/> on the supplied strand
    /// (<paramref name="reverseStrand"/> = <c>false</c>) or on the opposite strand
    /// (<paramref name="reverseStrand"/> = <c>true</c>).
    /// </summary>
    /// <param name="sequence">DNA sequence of the forward strand (case-insensitive).</param>
    /// <param name="index">
    /// 0-based position on the forward strand. For the reverse strand it must be the position of the
    /// <c>G</c> opposite the cytosine; the context is read from the complement of
    /// <c>sequence[index]</c>, <c>sequence[index-1]</c>, <c>sequence[index-2]</c> (5'→3' on the reverse strand).
    /// </param>
    /// <param name="reverseStrand"><c>true</c> to classify the cytosine on the complementary strand.</param>
    /// <returns>As <see cref="GetMethylationContext(string,int)"/>; <c>null</c> when not a cytosine / incomplete / non-ACGT.</returns>
    /// <remarks>
    /// Reverse-strand rule = Bismark <c>methylation_call</c>, <c>GA</c> branch (the cytosine of an OB/CTOB read is
    /// identified by a <c>G</c> in the forward reference and its context by the one or two upstream bases):
    /// upstream base <c>C</c> → CpG; else second upstream base <c>C</c> → CHG; else CHH.
    /// Equivalent to classifying the same base in the reverse complement of the sequence.
    /// </remarks>
    public static MethylationType? GetMethylationContext(string sequence, int index, bool reverseStrand)
    {
        if (string.IsNullOrEmpty(sequence) || index < 0 || index >= sequence.Length)
            return null;

        if (!reverseStrand)
        {
            return ClassifyContext(
                SequenceExtensions.ToUpperAscii(sequence[index]),
                index + 1 < sequence.Length ? SequenceExtensions.ToUpperAscii(sequence[index + 1]) : NoBase,
                index + 2 < sequence.Length ? SequenceExtensions.ToUpperAscii(sequence[index + 2]) : NoBase);
        }

        return ClassifyContext(
            ComplementOrOther(sequence[index]),
            index - 1 >= 0 ? ComplementOrOther(sequence[index - 1]) : NoBase,
            index - 2 >= 0 ? ComplementOrOther(sequence[index - 2]) : NoBase);
    }

    /// <summary>
    /// Finds all potential cytosine methylation sites with their sequence context.
    /// </summary>
    /// <remarks>
    /// Each classifiable cytosine (CpG, CHG, or CHH per
    /// <see cref="GetMethylationContext(string,int)"/>) is reported with its 0-based
    /// position. <see cref="MethylationSite.MethylationLevel"/> and
    /// <see cref="MethylationSite.Coverage"/> are 0 here because sequence-only input
    /// carries no bisulfite read evidence; measured levels come from
    /// <see cref="CalculateMethylationFromBisulfite(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType})"/> or caller-supplied sites.
    /// Only the supplied strand is scanned; use <see cref="FindMethylationSites(string,bool)"/> to include
    /// the cytosines of the complementary strand.
    /// </remarks>
    public static IEnumerable<MethylationSite> FindMethylationSites(string sequence) =>
        FindMethylationSites(sequence, includeReverseStrand: false);

    /// <summary>
    /// Finds all potential cytosine methylation sites on the supplied strand and, optionally, on the
    /// complementary strand (Lister et al. 2009 and Bismark report methylation on both strands).
    /// </summary>
    /// <param name="sequence">Forward-strand DNA sequence (case-insensitive).</param>
    /// <param name="includeReverseStrand">
    /// When <c>true</c>, every <c>G</c> of the forward strand whose complementary cytosine has a complete
    /// CpG/CHG/CHH context is also reported with <see cref="MethylationSite.ReverseStrand"/> = <c>true</c>,
    /// <see cref="MethylationSite.Position"/> = its forward coordinate and
    /// <see cref="MethylationSite.Context"/> = the context read 5'→3' on the reverse strand.
    /// </param>
    /// <returns>Sites in ascending forward position (a position is either a forward C or a reverse-strand C, never both).</returns>
    /// <remarks>
    /// See <see cref="GetMethylationContext(string,int,bool)"/> for the per-strand rule. Level and coverage are 0
    /// (sequence-only input).
    /// </remarks>
    public static IEnumerable<MethylationSite> FindMethylationSites(string sequence, bool includeReverseStrand)
    {
        if (string.IsNullOrEmpty(sequence))
            yield break;

        for (int i = 0; i < sequence.Length; i++)
        {
            MethylationType? context = GetMethylationContext(sequence, i, reverseStrand: false);
            if (context is not null)
            {
                yield return new MethylationSite(
                    Position: i,
                    Type: context.Value,
                    Context: ContextString(sequence, i, reverseStrand: false),
                    MethylationLevel: 0, // Unknown without bisulfite data
                    Coverage: 0);
                continue;
            }

            if (!includeReverseStrand)
                continue;

            context = GetMethylationContext(sequence, i, reverseStrand: true);
            if (context is null)
                continue;

            yield return new MethylationSite(
                Position: i,
                Type: context.Value,
                Context: ContextString(sequence, i, reverseStrand: true),
                MethylationLevel: 0,
                Coverage: 0,
                ReverseStrand: true);
        }
    }

    // CpG/CHG/CHH context spans the cytosine plus up to two downstream bases.
    private const int MethylationContextWindow = 3;

    // Context string of the cytosine at forward index i, read 5'→3' on the strand that carries it: the cytosine and up to two
    // downstream bases (the terminal CpG pair at the end of the sequence); for the bottom strand the reverse complement of the
    // forward G and its (up to) two upstream bases.
    private static string ContextString(string sequence, int i, bool reverseStrand)
    {
        if (!reverseStrand)
        {
            int windowSize = Math.Min(MethylationContextWindow, sequence.Length - i);
            return SequenceCase.ToUpperAscii(sequence.Substring(i, windowSize));
        }

        int start = Math.Max(0, i - (MethylationContextWindow - 1));
        return SequenceExtensions.ReverseComplementAcgt(
            sequence.AsSpan(start, i - start + 1), nonAcgt: null, foldCase: true);
    }

    // Marks a context position that lies beyond the end of the sequence.
    private const char NoBase = '\0';

    /// <summary>
    /// Bismark <c>methylation_call</c> decision on the cytosine and its two downstream bases (already on the
    /// strand that carries the cytosine, upper case; <see cref="NoBase"/> = past the end of the sequence):
    /// next base G → CpG; next base H and third base G → CHG; next and third base H → CHH; anything else
    /// (incomplete window, N, other IUPAC letter) → unclassified.
    /// </summary>
    private static MethylationType? ClassifyContext(char cytosine, char next, char third)
    {
        if (cytosine != 'C' || next == NoBase)
            return null;

        // CpG: cytosine immediately followed by guanine (Bismark; Lister 2009).
        if (next == 'G')
            return MethylationType.CpG;

        // Non-CpG contexts require the second base to be H (A, C, or T).
        if (!IsHBase(next) || third == NoBase)
            return null;

        // CHG: C, H, G (symmetric context).
        if (third == 'G')
            return MethylationType.CHG;

        // CHH: C, H, H (asymmetric context); third base must also be H.
        return IsHBase(third) ? MethylationType.CHH : null;
    }

    // IUPAC code H = A, C, or T ("not G") — Cornish-Bowden (1985), Nucleic Acids Res. 13:3021–3030.
    private static bool IsHBase(char upperBase) =>
        upperBase is 'A' or 'C' or 'T';

    // Strict A/C/G/T complement (canonical SequenceExtensions.ComplementAcgt); every other character maps to
    // '?' so it can never be classified as C, G or H.
    private static char ComplementOrOther(char c) =>
        SequenceExtensions.ComplementAcgt(c, nonAcgt: '?', foldCase: true);

    #endregion

    #region CpG Island Analysis

    /// <summary>
    /// Calculates the CpG observed/expected ratio of a sequence (Gardiner-Garden &amp; Frommer 1987).
    /// </summary>
    /// <remarks>
    /// <b>Formula</b> (Gardiner-Garden &amp; Frommer 1987, J Mol Biol 196:261; Takai &amp; Jones 2002, PNAS 99:3740
    /// "ObsCpG/ExpCpG"): <c>O/E = CpG · N / (C · G)</c>, where CpG is the number of <c>CG</c> dinucleotides,
    /// C and G are the base counts and <b>N is the full sequence (window) length including N / gap /
    /// ambiguity characters</b>. Case-insensitive. Returns 0 for null/empty/length &lt; 2 input and when
    /// C = 0 or G = 0 (expected = 0). Same formula as pycoMeth CGI_Finder
    /// <c>cg_count / (c_count * g_count / win_len)</c>.
    /// <para>
    /// This is the CpG-island criterion; it is <b>not</b> the dinucleotide relative abundance ρ_CG of
    /// <see cref="SequenceStatistics"/> (Karlin/seqinr <c>rho</c>: dinucleotide frequency over the product of
    /// base frequencies of the ACGT-only sequence, no N-length term). The two have different semantics and
    /// are deliberately not merged.
    /// </para>
    /// </remarks>
    public static double CalculateCpGObservedExpected(string sequence)
    {
        if (string.IsNullOrEmpty(sequence) || sequence.Length < 2)
            return 0;

        sequence = SequenceCase.ToUpperAscii(sequence);

        int c = 0, g = 0, cpg = 0;
        for (int i = 0; i < sequence.Length; i++)
        {
            if (sequence[i] == 'C')
            {
                c++;
                if (i + 1 < sequence.Length && sequence[i + 1] == 'G')
                    cpg++;
            }
            else if (sequence[i] == 'G')
                g++;
        }

        return ObservedExpected(cpg, c, g, sequence.Length);
    }

    // C×G is computed in double to avoid int overflow on long sequences (c, g near 10^5).
    private static double ObservedExpected(int cpg, int c, int g, int length)
    {
        double expected = ((double)c * g) / length;
        return expected > 0 ? cpg / expected : 0;
    }

    /// <summary>Default gap (bp) below which two neighbouring islands are joined (Takai &amp; Jones 2002, Fig. 1I).</summary>
    public const int TakaiJonesJoinGap = 100;

    /// <summary>Default window (bp) of the Takai &amp; Jones (2002) search (Fig. 1A–E).</summary>
    public const int TakaiJonesWindow = 200;

    /// <summary>
    /// Identifies CpG islands with the Takai &amp; Jones (2002) search algorithm (their Fig. 1) using the
    /// Gardiner-Garden &amp; Frommer (1987) criteria (length ≥ 200 bp, GC ≥ 50 %, O/E ≥ 0.6 by default).
    /// </summary>
    /// <remarks>
    /// Takai &amp; Jones 2002, PNAS 99:3740, Fig. 1 legend (PMC122594): (A) a 200-bp window is shifted 1 bp at a
    /// time until it meets the criteria; (B–D) a qualifying window is followed by the window 200 bp downstream,
    /// repeated until a window fails; (E) the failed window is shifted 1 bp toward the 5′ end until it qualifies
    /// again; (G) the total %GC and O/E of the resulting island are evaluated; (H) if it fails, 1 bp is trimmed
    /// from <i>each side</i> until it meets the criteria (an island that cannot keep the window length is
    /// dropped); (I) two islands separated by fewer than <paramref name="joinGap"/> (100) bp are connected;
    /// (J) the values are recomputed and the connected island is trimmed again so that it remains within the
    /// criteria (if it cannot, the two islands stay separate). The minimum island length
    /// <paramref name="minLength"/> is applied last, after joining (so two 300-bp islands 50 bp apart can
    /// form a 650-bp island that passes a 500-bp filter). The search resumes after the end of the
    /// <i>untrimmed</i> extended region (the paper does not say; Takai &amp; Jones do not describe this detail).
    /// <para>
    /// <b>Presets.</b> Default arguments = Gardiner-Garden &amp; Frommer thresholds. The stricter Takai &amp; Jones
    /// definition (&gt; 500 bp, GC ≥ 55 %, O/E ≥ 0.65) is <c>FindCpGIslands(seq, 500, 0.55, 0.65)</c> (thresholds
    /// applied at every step, length filter last, as in the independent TaJoCGI implementation). The paper's
    /// extra condition "at least seven CpGs in these 200 bp" (excluding "mathematical CpG islands") is available
    /// as <paramref name="minWindowCpGCount"/> (default 0 = off; it applies to windows only, never to the
    /// whole island).
    /// </para>
    /// GC fraction uses the canonical A/C/G/T/U denominator (<c>CalculateGcFractionFast</c>); O/E uses the full
    /// length (<see cref="CalculateCpGObservedExpected"/>). Criteria are inclusive (≥). <c>End</c> is exclusive.
    /// </remarks>
    /// <param name="sequence">DNA sequence (case-insensitive).</param>
    /// <param name="minLength">Minimum island length (default 200). Values &lt; 1 yield no islands.</param>
    /// <param name="minGc">Minimum GC fraction (default 0.5).</param>
    /// <param name="minCpGRatio">Minimum CpG O/E (default 0.6).</param>
    /// <param name="joinGap">Islands separated by fewer than this many bp are joined (default 100; 0 disables).</param>
    /// <param name="windowLength">
    /// Window of steps A–E (and lower bound of trimming). Default <c>null</c> = <c>min(minLength, 200)</c>, i.e.
    /// the paper's 200 bp (for <paramref name="minLength"/> &lt; 200 the window shrinks to it).
    /// </param>
    /// <param name="minWindowCpGCount">Minimum CpG count in every qualifying window (default 0 = off; Takai &amp; Jones: 7).</param>
    public static IEnumerable<(int Start, int End, double GcContent, double CpGRatio)>
        FindCpGIslands(
            string sequence,
            int minLength = 200,
            double minGc = 0.5,
            double minCpGRatio = 0.6,
            int joinGap = TakaiJonesJoinGap,
            int? windowLength = null,
            int minWindowCpGCount = 0)
    {
        int window = windowLength ?? Math.Min(minLength, TakaiJonesWindow);
        if (string.IsNullOrEmpty(sequence) || minLength < 1 || window < 1
            || sequence.Length < Math.Max(minLength, window))
            yield break;

        sequence = SequenceCase.ToUpperAscii(sequence);

        foreach (var (start, end) in FindCpGIslandRegions(
                     sequence, minLength, window, minGc, minCpGRatio, Math.Max(0, joinGap), minWindowCpGCount))
        {
            string island = sequence.Substring(start, end - start);
            yield return (start, end, CalculateGcContent(island), CalculateCpGObservedExpected(island));
        }
    }

    private static List<(int Start, int End)> FindCpGIslandRegions(
        string seq, int minLength, int window, double minGc, double minCpGRatio, int joinGap, int minWindowCpG)
    {
        int n = seq.Length;
        // Prefix counts: C, G, valid (A/C/G/T/U = canonical GC denominator) and CG starts.
        var pc = new int[n + 1];
        var pg = new int[n + 1];
        var pv = new int[n + 1];
        var pcg = new int[n + 1];
        for (int i = 0; i < n; i++)
        {
            char ch = seq[i];
            pc[i + 1] = pc[i] + (ch == 'C' ? 1 : 0);
            pg[i + 1] = pg[i] + (ch == 'G' ? 1 : 0);
            pv[i + 1] = pv[i] + (ch is 'A' or 'C' or 'G' or 'T' or 'U' ? 1 : 0);
            pcg[i + 1] = pcg[i] + (ch == 'C' && i + 1 < n && seq[i + 1] == 'G' ? 1 : 0);
        }

        bool MeetsRegion(int s, int e)
        {
            int c = pc[e] - pc[s], g = pg[e] - pg[s], valid = pv[e] - pv[s];
            double gc = valid == 0 ? 0 : (double)(c + g) / valid;
            if (gc < minGc) return false;
            return ObservedExpected(pcg[e - 1] - pcg[s], c, g, e - s) >= minCpGRatio;
        }

        // A window additionally needs the minimum CpG count (Takai & Jones: >= 7 CpGs in the 200 bp).
        bool MeetsWindow(int s) =>
            pcg[s + window - 1] - pcg[s] >= minWindowCpG && MeetsRegion(s, s + window);

        // Fig. 1 G/H/J: trim 1 bp from each side until the whole region meets the criteria.
        bool TryTrim(ref int s, ref int e)
        {
            while (e - s >= window)
            {
                if (MeetsRegion(s, e)) return true;
                s++;
                e--;
            }
            return false;
        }

        var islands = new List<(int Start, int End)>();
        int pos = 0;
        while (pos + window <= n)
        {
            int s = pos;                                           // A
            while (s + window <= n && !MeetsWindow(s)) s++;
            if (s + window > n) break;

            int last = s;
            while (true)                                           // B-E
            {
                int q = last + window;
                if (q + window <= n && MeetsWindow(q)) { last = q; continue; }
                q = Math.Min(q, n - window);
                while (q > last && !MeetsWindow(q)) q--;
                last = q;
                break;
            }

            int start = s, end = last + window;
            pos = end;
            if (TryTrim(ref start, ref end))                       // G, H
                islands.Add((start, end));
        }

        // I, J: connect islands closer than joinGap; keep them separate if the union cannot meet the criteria.
        var joined = new List<(int Start, int End)>();
        foreach (var island in islands)
        {
            if (joined.Count > 0 && island.Start - joined[^1].End < joinGap)
            {
                int ms = joined[^1].Start, me = island.End;
                if (TryTrim(ref ms, ref me))
                {
                    joined[^1] = (ms, me);
                    continue;
                }
            }
            joined.Add(island);
        }

        return joined.Where(r => r.End - r.Start >= minLength).ToList();
    }

    private static double CalculateGcContent(string sequence) =>
        string.IsNullOrEmpty(sequence) ? 0 : sequence.CalculateGcFractionFast();

    #endregion

    #region Methylation Analysis

    /// <summary>
    /// Simulates in-silico sodium-bisulfite conversion of a single DNA strand.
    /// </summary>
    /// <remarks>
    /// Per Frommer et al. (1992): bisulfite treatment converts unmethylated cytosine to
    /// uracil (which reads/amplifies as thymine), while 5-methylcytosine remains
    /// nonreactive and stays a cytosine. This method substitutes each unprotected
    /// cytosine with thymine (case preserved: <c>C</c>→<c>T</c>, <c>c</c>→<c>t</c>),
    /// leaves cytosines whose 0-based index is in <paramref name="methylatedPositions"/>
    /// as cytosines, and returns every non-cytosine base unchanged. Only the supplied
    /// strand is converted; the complementary strand is a separate molecule and is not
    /// synthesized or merged (Frommer's protocol is strand-specific). The bottom strand
    /// (<c>G</c>→<c>A</c> in forward orientation) and incomplete, seeded conversion are the additive overloads
    /// <see cref="SimulateBisulfiteConversion(string,IReadOnlySet{int},bool)"/> and
    /// <see cref="SimulateBisulfiteConversion(string,IReadOnlySet{int},double,int,bool)"/>.
    /// </remarks>
    /// <param name="sequence">DNA sequence to convert. Null or empty yields an empty string.</param>
    /// <param name="methylatedPositions">
    /// 0-based indices of protected (methylated) cytosines. Null means none are protected.
    /// </param>
    /// <returns>The bisulfite-converted strand; same length as <paramref name="sequence"/>.</returns>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions = null) =>
        ConvertStrand(sequence, methylatedPositions, reverseStrand: false, nonConversionRate: 0.0, random: null);

    /// <summary>
    /// Calls per-CpG methylation levels from aligned bisulfite reads against a reference.
    /// </summary>
    /// <remarks>
    /// Methylation call rule (Krueger &amp; Andrews 2011, Bismark): at a reference CpG
    /// cytosine, a read base of <c>C</c> indicates a methylated cytosine (protected from
    /// conversion) and a read base of <c>T</c> indicates an unmethylated cytosine
    /// (converted). Any other read base is not a valid bisulfite call and is ignored.
    /// The reported methylation level is the Bismark fraction
    /// <c>methylated / (methylated + unmethylated)</c> and <c>Coverage</c> is the number of
    /// valid C/T calls. CpG sites with zero coverage have an undefined percentage and are
    /// excluded from the result. Read bases falling outside the reference are ignored.
    /// Top-strand CpG only; every context on both strands is
    /// <see cref="CalculateMethylationFromBisulfite(string,IEnumerable{BisulfiteRead},IReadOnlySet{MethylationType})"/>
    /// (this method is its CpG / top-strand case). Case is folded with the ASCII rule
    /// (<see cref="SequenceCase.ToUpperAscii(string)"/>), so a non-ASCII letter is never read as a base; exceptions for null
    /// arguments are thrown eagerly.
    /// </remarks>
    /// <param name="referenceSequence">Reference DNA sequence (case-insensitive).</param>
    /// <param name="bisulfiteReads">Aligned reads as (read sequence, 0-based start position) pairs.</param>
    /// <returns>One <see cref="MethylationSite"/> per covered CpG site, in reference order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="bisulfiteReads"/> is null.</exception>
    /// <exception cref="ArgumentException">A read sequence is null.</exception>
    public static IEnumerable<MethylationSite> CalculateMethylationFromBisulfite(
        string referenceSequence,
        IEnumerable<(string ReadSequence, int StartPosition)> bisulfiteReads)
    {
        ArgumentNullException.ThrowIfNull(bisulfiteReads);
        return CalculateMethylationFromBisulfite(
            referenceSequence,
            bisulfiteReads.Select(r => new BisulfiteRead(r.ReadSequence, r.StartPosition)),
            CpGOnly);
    }

    private static readonly HashSet<MethylationType> CpGOnly = new() { MethylationType.CpG };

    /// <summary>
    /// Generates a methylation profile (per-context weighted methylation levels and
    /// CpG counts) from a set of measured methylation sites.
    /// </summary>
    /// <remarks>
    /// Per-context levels are <b>weighted methylation levels</b> per Schultz et al. (2012):
    /// the sum of methylated reads divided by the sum of total reads over all cytosines
    /// of that context, i.e. Σ(level·coverage) / Σ(coverage). When every site has equal
    /// coverage this equals the unweighted mean of per-site fractions; under unequal
    /// coverage the weighted level is the correct aggregate. Sites with zero coverage
    /// (e.g. sequence-only sites from <see cref="FindMethylationSites(string)"/>) fall back to an
    /// unweighted mean of per-site levels so they are not silently dropped.
    /// Every supplied site enters <see cref="MethylationProfile.GlobalMethylation"/> regardless of its type.
    /// <para>
    /// This overload applies no significance test: every site counts as methylated reads in proportion to its
    /// level (Schultz's formula with all indicator values M = 1), and <see cref="MethylationProfile.MethylatedCpGSites"/>
    /// is the descriptive count of CpG sites with level ≥ 0.5. Schultz et al. (2012, Box 1) recommend gating each
    /// site with a binomial test against the non-conversion/error rate; that is
    /// <see cref="GenerateMethylationProfile(IEnumerable{MethylationSite},double,double)"/>.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A site has a level that is NaN or outside [0, 1], or a negative coverage.
    /// </exception>
    public static MethylationProfile GenerateMethylationProfile(IEnumerable<MethylationSite> sites)
    {
        ArgumentNullException.ThrowIfNull(sites);
        var siteList = sites.ToList();
        ValidateProfileSites(siteList);

        if (siteList.Count == 0)
        {
            return new MethylationProfile(0, 0, 0, 0, 0, 0, new List<(int, double)>());
        }

        var cpgSites = siteList.Where(s => s.Type == MethylationType.CpG).ToList();
        var chgSites = siteList.Where(s => s.Type == MethylationType.CHG).ToList();
        var chhSites = siteList.Where(s => s.Type == MethylationType.CHH).ToList();

        double globalMeth = WeightedMethylationLevel(siteList);
        double cpgMeth = WeightedMethylationLevel(cpgSites);
        double chgMeth = WeightedMethylationLevel(chgSites);
        double chhMeth = WeightedMethylationLevel(chhSites);

        int totalCpG = cpgSites.Count;
        // Descriptive count of "methylated" CpG sites using a fractional cutoff.
        int methylatedCpG = cpgSites.Count(s => s.MethylationLevel >= MethylatedSiteThreshold);

        return new MethylationProfile(
            GlobalMethylation: globalMeth,
            CpGMethylation: cpgMeth,
            CHGMethylation: chgMeth,
            CHHMethylation: chhMeth,
            TotalCpGSites: totalCpG,
            MethylatedCpGSites: methylatedCpG,
            MethylationByPosition: MethylationByPositionOf(siteList));
    }

    /// <summary>
    /// Generates a methylation profile whose weighted methylation levels count only the methylated reads of sites
    /// that pass a binomial test against the background (non-conversion + sequencing error) rate, as recommended by
    /// Schultz et al. (2012, Box 1) and used for methylated-cytosine calling by Lister et al. (2009).
    /// </summary>
    /// <param name="sites">Measured sites; methylated reads of a site = round(level · coverage).</param>
    /// <param name="nonConversionRate">
    /// Background probability that a read at an unmethylated cytosine still reads C (bisulfite non-conversion and
    /// sequencing error; e.g. estimated from an unmethylated control such as chloroplast DNA), in [0, 1].
    /// </param>
    /// <param name="fdr">False-discovery-rate cutoff of the Benjamini–Hochberg correction, in (0, 1]; default 0.01 (Lister 2009).</param>
    /// <remarks>
    /// <para>
    /// For every site with at least one methylated read, p = P(X ≥ m), X ~ Binomial(n, <paramref name="nonConversionRate"/>)
    /// (m methylated reads of n). The p-values of each cytosine context (CpG, CHG, CHH, …) are corrected separately by the
    /// Benjamini–Hochberg procedure (<see cref="StatisticsHelper.BenjaminiHochbergAdjust"/>); a site is methylated when its
    /// adjusted p-value is ≤ <paramref name="fdr"/> (up to 1e-12 relative floating-point slack at the exact boundary). Sites without a methylated read, or without coverage, cannot be tested
    /// and count as unmethylated.
    /// </para>
    /// <para>
    /// Weighted methylation level of a context (Schultz 2012, Figure 1 / Box 1): Σ M<sub>i</sub>·m<sub>i</sub> / Σ n<sub>i</sub>, where
    /// M<sub>i</sub> = 1 when site i passed the test and 0 otherwise — sites that fail the test stay in the denominator but
    /// contribute no methylated reads. A context without any coverage has level 0 (there is no unweighted fallback here).
    /// <see cref="MethylationProfile.MethylatedCpGSites"/> is the number of CpG sites that passed the test;
    /// <see cref="MethylationProfile.MethylationByPosition"/> keeps the raw per-site level.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="nonConversionRate"/> outside [0, 1], <paramref name="fdr"/> outside (0, 1], or an invalid site (see the
    /// single-argument overload).
    /// </exception>
    public static MethylationProfile GenerateMethylationProfile(
        IEnumerable<MethylationSite> sites,
        double nonConversionRate,
        double fdr = DefaultMethylationFdr)
    {
        ArgumentNullException.ThrowIfNull(sites);
        if (!(nonConversionRate >= 0.0 && nonConversionRate <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(nonConversionRate), nonConversionRate, "Non-conversion rate must be in [0, 1].");
        if (!(fdr > 0.0 && fdr <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(fdr), fdr, "FDR cutoff must be in (0, 1].");

        var siteList = sites.ToList();
        ValidateProfileSites(siteList);

        if (siteList.Count == 0)
        {
            return new MethylationProfile(0, 0, 0, 0, 0, 0, new List<(int, double)>());
        }

        // Binomial test per testable site, BH-corrected within each context class.
        var significant = new bool[siteList.Count];
        foreach (var byType in Enumerable.Range(0, siteList.Count).GroupBy(i => siteList[i].Type))
        {
            var testable = byType
                .Where(i => siteList[i].Coverage > 0 && MethylatedReads(siteList[i]) > 0)
                .ToList();
            if (testable.Count == 0)
                continue;

            double[] p = testable
                .Select(i => StatisticsHelper.BinomialUpperTail(
                    MethylatedReads(siteList[i]), siteList[i].Coverage, nonConversionRate))
                .ToArray();
            double[] q = StatisticsHelper.BenjaminiHochbergAdjust(p);
            for (int k = 0; k < testable.Count; k++)
                significant[testable[k]] = q[k] <= fdr * (1.0 + SignificanceRoundingTolerance);
        }

        double Weighted(Func<MethylationSite, bool> inContext)
        {
            long total = 0;
            long methylated = 0;
            for (int i = 0; i < siteList.Count; i++)
            {
                if (!inContext(siteList[i]))
                    continue;
                total += siteList[i].Coverage;
                if (significant[i])
                    methylated += MethylatedReads(siteList[i]);
            }
            return total == 0 ? 0 : (double)methylated / total;
        }

        int totalCpG = siteList.Count(s => s.Type == MethylationType.CpG);
        int methylatedCpG = Enumerable.Range(0, siteList.Count)
            .Count(i => significant[i] && siteList[i].Type == MethylationType.CpG);

        return new MethylationProfile(
            GlobalMethylation: Weighted(_ => true),
            CpGMethylation: Weighted(s => s.Type == MethylationType.CpG),
            CHGMethylation: Weighted(s => s.Type == MethylationType.CHG),
            CHHMethylation: Weighted(s => s.Type == MethylationType.CHH),
            TotalCpGSites: totalCpG,
            MethylatedCpGSites: methylatedCpG,
            MethylationByPosition: MethylationByPositionOf(siteList));
    }

    // Lister et al. (2009): methylated cytosines are called at FDR < 1 %.
    private const double DefaultMethylationFdr = 0.01;

    // A p-value that equals the cutoff exactly in real arithmetic (e.g. 1 methylated read of 1 at background rate
    // 0.05 → p = 0.05 = FDR) can come out a few ulp above it; the 1e-12 relative slack keeps the exact-boundary
    // decision of the reference (scipy returns exactly 0.05 there).
    private const double SignificanceRoundingTolerance = 1e-12;

    // Number of methylated reads of a site: level = methylated / coverage.
    private static int MethylatedReads(MethylationSite s) =>
        (int)Math.Round(s.MethylationLevel * s.Coverage);

    private static List<(int Position, double Level)> MethylationByPositionOf(List<MethylationSite> siteList) =>
        siteList
            .Select(s => (s.Position, s.MethylationLevel))
            .OrderBy(x => x.Position)
            .ToList();

    // INV-04 (level ∈ [0,1], Schultz 2012) and coverage ≥ 0: other values would silently yield levels outside [0,1] or NaN.
    private static void ValidateProfileSites(List<MethylationSite> siteList)
    {
        foreach (var s in siteList)
        {
            if (!(s.MethylationLevel >= 0.0 && s.MethylationLevel <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(siteList), s.MethylationLevel,
                    $"Methylation level of the site at position {s.Position} must be in [0, 1].");
            if (s.Coverage < 0)
                throw new ArgumentOutOfRangeException(nameof(siteList), s.Coverage,
                    $"Coverage of the site at position {s.Position} must be non-negative.");
        }
    }

    // Fractional-methylation cutoff used only for the descriptive MethylatedCpGSites count of the
    // single-argument overload. 0.5 is a convenience threshold (not a statistical call; Schultz et al. 2012
    // recommend the binomial test of the three-argument overload) and does not affect the continuous
    // (weighted) methylation-level outputs.
    private const double MethylatedSiteThreshold = 0.5;

    /// <summary>
    /// Weighted methylation level per Schultz et al. (2012): Σ(methylated reads) / Σ(total reads).
    /// With per-site fraction = methylated/coverage, this is Σ(level·coverage) / Σ(coverage).
    /// Falls back to the unweighted mean of per-site levels when total coverage is zero.
    /// </summary>
    private static double WeightedMethylationLevel(IReadOnlyCollection<MethylationSite> sites)
    {
        if (sites.Count == 0)
            return 0;

        double totalCoverage = sites.Sum(s => (double)s.Coverage);
        if (totalCoverage <= 0)
            return sites.Average(s => s.MethylationLevel);

        double methylatedReads = sites.Sum(s => s.MethylationLevel * s.Coverage);
        return methylatedReads / totalCoverage;
    }

    #endregion

    #region Differentially Methylated Regions

    // methylKit default tiling window size in bp (tileMethylCounts win.size=1000).
    // Akalin et al. (2012) Genome Biology 13:R87; tileMethylCounts man page.
    private const int DefaultWindowSize = 1000;

    // methylKit default %methylation-difference cutoff = 25% = 0.25 as a fraction.
    // getMethylDiff difference=25; Akalin et al. (2012). The repository expresses
    // methylation as a fraction in [0,1], so 25 percentage points == 0.25.
    private const double DefaultMinDifference = 0.25;

    // A DMR is a region of *adjacent* CpG sites (Akalin et al. 2012); a single
    // site is not a region. Minimum number of covered cytosines per sample and window
    // (methylKit tileMethylCounts cov.bases, there default 0; the repository default is 3).
    private const int DefaultMinCpGCount = 3;

    // methylKit getMethylDiff default q-value cutoff (qvalue = 0.01).
    private const double DefaultMaxQValue = 0.01;

    /// <summary>
    /// Identifies differentially methylated regions (DMRs) between two single-sample methylation profiles
    /// with the methylKit pipeline (Akalin et al. 2012): <c>tileMethylCounts</c> → <c>unite</c> →
    /// <c>calculateDiffMeth</c> (Fisher's exact test, SLIM q-values) → <c>getMethylDiff</c>, with methylKit's
    /// defaults (q-value &lt; 0.01, |difference| &gt; 25 %). See the full overload for the exact rules.
    /// </summary>
    /// <param name="sample1">Control sample methylation sites (per-site level + coverage).</param>
    /// <param name="sample2">Treatment sample methylation sites.</param>
    /// <param name="windowSize">Tiling window width in bp (win.size = step.size). Default 1000.</param>
    /// <param name="minDifference">Minimum absolute window methylation difference, fraction in [0,1], strict. Default 0.25.</param>
    /// <param name="minCpGCount">Minimum covered cytosines per sample in a window. Default 3.</param>
    /// <returns>DMRs ordered by window position.</returns>
    /// <exception cref="ArgumentNullException">A sample enumerable is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range, or a site has a level outside [0,1] or negative coverage.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRs(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        int windowSize = DefaultWindowSize,
        double minDifference = DefaultMinDifference,
        int minCpGCount = DefaultMinCpGCount)
        => FindDMRs(sample1, sample2, windowSize, minDifference, minCpGCount, DefaultMaxQValue, DmrQValueMethod.Slim);

    /// <summary>
    /// Identifies differentially methylated regions (DMRs) between two single-sample methylation profiles with the
    /// methylKit pipeline (Akalin et al. 2012, Genome Biology 13:R87), reproduced rule by rule:
    /// <list type="number">
    /// <item><description><b>Tiling</b> (<c>tileMethylCounts</c>, win.size = step.size = <paramref name="windowSize"/>): fixed,
    /// non-overlapping genomic windows anchored at coordinate 0 — position p belongs to window ⌊p / windowSize⌋. Per sample
    /// the window's methylated reads C, unmethylated reads T and number of covered cytosines are summed over its sites
    /// (C = round(level · coverage); a site with coverage 0 is not covered). A window is kept for a sample when it has at
    /// least <paramref name="minCpGCount"/> covered cytosines (<c>cov.bases</c>).</description></item>
    /// <item><description><b>Unite</b>: only windows kept in <em>both</em> samples are tested; a window missing in one sample
    /// is not tested (no zero-fill).</description></item>
    /// <item><description><b>Test</b> (<c>calculateDiffMeth</c>, one sample per group): two-sided Fisher's exact test on the pooled
    /// 2×2 table [[C₁,T₁],[C₂,T₂]]; the window difference is <c>meth.diff</c> = C₂/(C₂+T₂) − C₁/(C₁+T₁) (treatment −
    /// control, coverage-weighted, as a fraction); q-values are computed over <em>all</em> tested windows
    /// (<paramref name="qValueMethod"/>).</description></item>
    /// <item><description><b>Select</b> (<c>getMethylDiff</c>): q-value &lt; <paramref name="maxQValue"/> and |meth.diff| &gt;
    /// <paramref name="minDifference"/> (both strict); hyper-methylated when meth.diff &gt; 0, hypo-methylated when &lt; 0.</description></item>
    /// </list>
    /// With ≥ 2 samples per group methylKit uses logistic regression instead; that regime is not covered here.
    /// </summary>
    /// <param name="sample1">Control sample methylation sites (per-site level + coverage; one record per position, the last wins).</param>
    /// <param name="sample2">Treatment sample methylation sites.</param>
    /// <param name="windowSize">Tiling window width in bp (&gt; 0).</param>
    /// <param name="minDifference">Minimum absolute window methylation difference, fraction in [0,1] (methylKit <c>difference</c>/100), strict.</param>
    /// <param name="minCpGCount">Minimum covered cytosines per sample in a window (≥ 1; methylKit <c>cov.bases</c>).</param>
    /// <param name="maxQValue">q-value cutoff in (0,1] (methylKit <c>qvalue</c>, strict <c>&lt;</c>).</param>
    /// <param name="qValueMethod">Adjustment of the Fisher p-values (methylKit <c>adjust</c>; default SLIM).</param>
    /// <returns>
    /// DMRs ordered by window position; <see cref="DifferentiallyMethylatedRegion.Start"/>/<see cref="DifferentiallyMethylatedRegion.End"/>
    /// are the first/last covered cytosine of the window.
    /// </returns>
    /// <exception cref="ArgumentNullException">A sample enumerable is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An argument is out of range, or a site has a level outside [0,1] or negative coverage.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRs(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        int windowSize,
        double minDifference,
        int minCpGCount,
        double maxQValue,
        DmrQValueMethod qValueMethod = DmrQValueMethod.Slim)
    {
        ArgumentNullException.ThrowIfNull(sample1);
        ArgumentNullException.ThrowIfNull(sample2);
        ArgumentOutOfRangeException.ThrowIfLessThan(windowSize, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(minCpGCount, 1);
        if (!(minDifference >= 0.0 && minDifference <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(minDifference), minDifference, "Minimum difference must be in [0, 1].");
        if (!(maxQValue > 0.0 && maxQValue <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(maxQValue), maxQValue, "q-value cutoff must be in (0, 1].");
        if (!Enum.IsDefined(qValueMethod))
            throw new ArgumentOutOfRangeException(nameof(qValueMethod), qValueMethod, "Unknown q-value method.");

        var list1 = sample1.ToList();
        var list2 = sample2.ToList();
        ValidateProfileSites(list1);
        ValidateProfileSites(list2);

        return FindDMRsIterator(list1, list2, windowSize, minDifference, minCpGCount, maxQValue, qValueMethod);
    }

    // Per-sample, per-window pooled counts (methylKit regionCounts: sum of numCs, numTs and the number of covered bases).
    private sealed class TileCounts
    {
        public long Methylated;
        public long Unmethylated;
        public readonly List<int> Positions = new();
        public int Covered => Positions.Count;
    }

    private static SortedDictionary<long, TileCounts> TileSample(
        Dictionary<int, MethylationSite> sites, int windowSize, int minCovered)
    {
        var tiles = new SortedDictionary<long, TileCounts>();
        foreach (var (position, site) in sites)
        {
            if (site.Coverage <= 0)
                continue; // not a covered base: methylKit input contains covered bases only

            long tile = FloorDiv(position, windowSize);
            if (!tiles.TryGetValue(tile, out var counts))
                tiles[tile] = counts = new TileCounts();

            long methylated = MethylatedReads(site);
            counts.Methylated += methylated;
            counts.Unmethylated += site.Coverage - methylated;
            counts.Positions.Add(position);
        }

        foreach (var key in tiles.Where(t => t.Value.Covered < minCovered).Select(t => t.Key).ToList())
            tiles.Remove(key); // regionCounts: sum.dt[covered >= cov.bases]

        return tiles;
    }

    private static long FloorDiv(int value, int divisor)
    {
        long q = value / divisor;
        return value % divisor < 0 ? q - 1 : q;
    }

    private static IEnumerable<DifferentiallyMethylatedRegion> FindDMRsIterator(
        List<MethylationSite> sample1,
        List<MethylationSite> sample2,
        int windowSize,
        double minDifference,
        int minCpGCount,
        double maxQValue,
        DmrQValueMethod qValueMethod)
    {
        var sites1 = new Dictionary<int, MethylationSite>();
        foreach (var s in sample1)
            sites1[s.Position] = s;

        var sites2 = new Dictionary<int, MethylationSite>();
        foreach (var s in sample2)
            sites2[s.Position] = s;

        var tiles1 = TileSample(sites1, windowSize, minCpGCount);
        var tiles2 = TileSample(sites2, windowSize, minCpGCount);

        // unite(): windows kept in both samples, in window order.
        var tested = tiles1.Keys.Where(tiles2.ContainsKey).ToList();
        if (tested.Count == 0)
            yield break;

        var pValues = new double[tested.Count];
        for (int i = 0; i < tested.Count; i++)
        {
            var t1 = tiles1[tested[i]];
            var t2 = tiles2[tested[i]];
            pValues[i] = StatisticsHelper.FisherExactTwoSidedPValue(t1.Methylated, t1.Unmethylated, t2.Methylated, t2.Unmethylated);
        }

        double[] qValues = qValueMethod == DmrQValueMethod.Slim
            ? StatisticsHelper.SlimQValues(pValues)
            : StatisticsHelper.BenjaminiHochbergAdjust(pValues);

        for (int i = 0; i < tested.Count; i++)
        {
            var t1 = tiles1[tested[i]];
            var t2 = tiles2[tested[i]];

            // meth.diff = 100 * C2/(C2+T2) - 100 * C1/(C1+T1), as a fraction.
            double meanDiff = (double)t2.Methylated / (t2.Methylated + t2.Unmethylated)
                            - (double)t1.Methylated / (t1.Methylated + t1.Unmethylated);

            // getMethylDiff: qvalue < qvalue.cutoff & |meth.diff| > difference (both strict).
            if (!(qValues[i] < maxQValue) || Math.Abs(meanDiff) <= minDifference)
                continue;

            var covered = new HashSet<int>(t1.Positions);
            covered.UnionWith(t2.Positions);

            yield return new DifferentiallyMethylatedRegion(
                Start: covered.Min(),
                End: covered.Max(),
                MeanDifference: meanDiff,
                PValue: pValues[i],
                CpGCount: covered.Count,
                // hyper = treatment higher than control; hypo = lower (Akalin et al. 2012).
                Annotation: meanDiff > 0 ? "Hypermethylated" : "Hypomethylated",
                QValue: qValues[i]);
        }
    }

    /// <summary>
    /// Annotates differentially methylated regions with overlapping genomic features.
    /// Each DMR is labelled with the <c>Feature</c> of the first annotation whose
    /// [Start,End) interval overlaps the DMR; DMRs with no overlap keep their methylation
    /// annotation ("Hypermethylated"/"Hypomethylated"). This is the genomic-context
    /// labelling step that follows DMR calling (Akalin et al. 2012, gene-region annotation).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="dmrs"/> or <paramref name="annotations"/> is null.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> AnnotateDMRs(
        IEnumerable<DifferentiallyMethylatedRegion> dmrs,
        IEnumerable<GeneAnnotation> annotations)
    {
        ArgumentNullException.ThrowIfNull(dmrs);
        ArgumentNullException.ThrowIfNull(annotations);

        var features = annotations.ToList();
        return AnnotateDMRsIterator(dmrs, features);
    }

    private static IEnumerable<DifferentiallyMethylatedRegion> AnnotateDMRsIterator(
        IEnumerable<DifferentiallyMethylatedRegion> dmrs,
        List<GeneAnnotation> features)
    {
        foreach (var dmr in dmrs)
        {
            string? label = null;
            foreach (var f in features)
            {
                // Half-open interval overlap: [dmr.Start, dmr.End] vs [f.Start, f.End).
                if (dmr.Start < f.End && f.Start <= dmr.End)
                {
                    label = f.Feature;
                    break;
                }
            }

            yield return label is null
                ? dmr
                : dmr with { Annotation = label };
        }
    }

    /// <summary>
    /// Probability of a single 2×2 contingency table under fixed margins
    /// (the hypergeometric probability that underlies Fisher's exact test):
    /// p = (a+b)!(c+d)!(a+c)!(b+d)! / (a! b! c! d! n!), with n = a+b+c+d.
    /// Delegates to <see cref="StatisticsHelper.FisherTableProbability"/>.
    /// </summary>
    /// <remarks>Fisher's exact test, hypergeometric form (Fisher 1922, 1935).</remarks>
    public static double FisherExactProbability(long a, long b, long c, long d)
        => StatisticsHelper.FisherTableProbability(a, b, c, d);

    #endregion

    #region Histone Modification Analysis

    // ChromHMM models each chromatin mark as present/absent (binarized) before
    // assigning a state (Ernst & Kellis 2012, Nat Methods 9:215-216; ChromHMM
    // BinarizeBed/BinarizeBam). For marks already normalized to [0,1] a mark is "present"
    // when its signal meets the presence call; the numeric call is a caller convention
    // (ChromHMM itself binarizes read COUNTS with a Poisson tail, BinarizeReadCounts), 0.5
    // being the midpoint of the normalized scale.
    private const double DefaultMarkPresenceThreshold = 0.5;

    /// <summary>
    /// Predicts the chromatin state at a locus from six histone-modification signals. By default
    /// (<see cref="ChromatinStateMethod.Roadmap18"/>) the state is the maximum-posterior state of the <b>published Roadmap
    /// Epigenomics 18-state ChromHMM model</b> for the binarized marks, collapsed to <see cref="ChromatinState"/>.
    /// </summary>
    /// <remarks>
    /// Each mark is binarized to present/absent at <paramref name="presenceThreshold"/> (ChromHMM binary model; Ernst &amp;
    /// Kellis 2012; for read counts use <see cref="BinarizeReadCounts"/> and <see cref="SegmentChromatinStates"/>). Then:
    /// <list type="bullet">
    /// <item><see cref="ChromatinStateMethod.Roadmap18"/> / <see cref="ChromatinStateMethod.Roadmap15"/> — the state
    /// maximizing prior(s)·Π P(mark | s) with the stationary prior of the embedded model
    /// (<see cref="PredictRoadmapChromatinState"/>, <see cref="PredictRoadmap15ChromatinState"/>); H3K27ac is ignored by the
    /// 15-state model.</item>
    /// <item><see cref="ChromatinStateMethod.SignatureTable"/> — the legacy table (not a published decoder; 39/64 agreement
    /// with Roadmap18): H3K4me3→active promoter; H3K4me1+H3K27ac→active enhancer; H3K4me1 alone→weak enhancer;
    /// H3K36me3→transcribed; H3K27me3→Polycomb-repressed; H3K9me3→heterochromatin; H3K4me3+H3K27me3→bivalent promoter;
    /// H3K4me1+H3K27me3→bivalent enhancer; no mark→quiescent/low.</item>
    /// </list>
    /// </remarks>
    /// <param name="h3k4me3">H3K4me3 signal (active-promoter mark).</param>
    /// <param name="h3k4me1">H3K4me1 signal (enhancer mark).</param>
    /// <param name="h3k27ac">H3K27ac signal (active-enhancer/active-regulatory mark).</param>
    /// <param name="h3k36me3">H3K36me3 signal (transcribed gene-body mark).</param>
    /// <param name="h3k27me3">H3K27me3 signal (Polycomb-repression mark).</param>
    /// <param name="h3k9me3">H3K9me3 signal (heterochromatin mark).</param>
    /// <param name="presenceThreshold">
    /// Inclusive presence call: a mark counts as present when its signal is
    /// &gt;= this value. Defaults to <see cref="DefaultMarkPresenceThreshold"/>.
    /// </param>
    /// <param name="method">How the state is called (default: the published Roadmap 18-state model).</param>
    /// <returns>The predicted <see cref="ChromatinState"/>.</returns>
    public static ChromatinState PredictChromatinState(
        double h3k4me3,
        double h3k4me1,
        double h3k27ac,
        double h3k36me3,
        double h3k27me3,
        double h3k9me3,
        double presenceThreshold = DefaultMarkPresenceThreshold,
        ChromatinStateMethod method = ChromatinStateMethod.Roadmap18)
        => method switch
        {
            ChromatinStateMethod.Roadmap18 => PredictRoadmapChromatinState(
                h3k4me3, h3k4me1, h3k27ac, h3k36me3, h3k27me3, h3k9me3, presenceThreshold).State,
            ChromatinStateMethod.Roadmap15 => PredictRoadmap15ChromatinState(
                h3k4me3, h3k4me1, h3k36me3, h3k27me3, h3k9me3, presenceThreshold).State,
            ChromatinStateMethod.SignatureTable => PredictChromatinStateFromSignatureTable(
                h3k4me3, h3k4me1, h3k27ac, h3k36me3, h3k27me3, h3k9me3, presenceThreshold),
            _ => throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown chromatin-state method.")
        };

    private static ChromatinState PredictChromatinStateFromSignatureTable(
        double h3k4me3,
        double h3k4me1,
        double h3k27ac,
        double h3k36me3,
        double h3k27me3,
        double h3k9me3,
        double presenceThreshold)
    {
        // Binarize each mark (ChromHMM present/absent model; Ernst & Kellis 2012).
        bool hasK4me3 = h3k4me3 >= presenceThreshold;
        bool hasK4me1 = h3k4me1 >= presenceThreshold;
        bool hasK27ac = h3k27ac >= presenceThreshold;
        bool hasK36me3 = h3k36me3 >= presenceThreshold;
        bool hasK27me3 = h3k27me3 >= presenceThreshold;
        bool hasK9me3 = h3k9me3 >= presenceThreshold;

        // Bivalent signatures: an active promoter/enhancer mark co-occurring with the
        // Polycomb mark H3K27me3 (Roadmap TssBiv / EnhBiv). Checked first because the
        // combination, not the active mark alone, defines the state.
        if (hasK4me3 && hasK27me3)
            return ChromatinState.BivalentPromoter;

        if (hasK4me1 && hasK27me3)
            return ChromatinState.BivalentEnhancer;

        // Active promoter (Roadmap TssA; Liang 2004). H3K4me3 dominates the enhancer
        // mark when both are present (TSS ranks above Enh in the Roadmap model).
        if (hasK4me3)
            return ChromatinState.ActivePromoter;

        // Enhancer: active when accompanied by H3K27ac (Creyghton 2010), otherwise
        // weak/poised (Roadmap Enh; Rada-Iglesias 2018).
        if (hasK4me1)
            return hasK27ac ? ChromatinState.ActiveEnhancer : ChromatinState.WeakEnhancer;

        // Transcribed gene body (Roadmap Tx).
        if (hasK36me3)
            return ChromatinState.Transcribed;

        // Polycomb-repressed (Roadmap ReprPC; Ferrari 2014).
        if (hasK27me3)
            return ChromatinState.Repressed;

        // Constitutive heterochromatin (Roadmap Het; Nicetto 2019).
        if (hasK9me3)
            return ChromatinState.Heterochromatin;

        // No mark present → quiescent/low (Roadmap Quies).
        return ChromatinState.LowSignal;
    }

    /// <summary>
    /// Annotates genomic regions with the chromatin state implied by their single histone mark.
    /// </summary>
    /// <remarks>
    /// A mark below <paramref name="presenceThreshold"/> (or NaN) yields <see cref="ChromatinState.LowSignal"/>. With the
    /// default <see cref="ChromatinStateMethod.Roadmap18"/> (or <see cref="ChromatinStateMethod.Roadmap15"/>) a present mark is
    /// decoded with the published Roadmap ChromHMM model: that mark observed present, the other marks <b>missing</b>
    /// (ChromHMM code 2, probability 1 — a single-mark region carries no information on them), the state maximizing
    /// prior(s)·P(mark present | s) (stationary prior), collapsed to <see cref="ChromatinState"/>
    /// (e.g. H3K9me3 alone → <see cref="ChromatinState.ZnfRepeats"/> in the 18-state model, posterior 0.459). A mark that is not a mark of the model (e.g. H3K9ac) yields
    /// <see cref="ChromatinState.LowSignal"/>. With <see cref="ChromatinStateMethod.SignatureTable"/> the legacy single-mark
    /// map applies (H3K4me3→promoter, H3K4me1→weak enhancer, H3K27ac→active enhancer, H3K36me3→transcribed,
    /// H3K27me3→Polycomb-repressed, H3K9me3→heterochromatin; H3K9 acetylation → promoter, Wang et al. 2008, Nat Genet 40:897-903).
    /// </remarks>
    /// <param name="modifications">(start, end, mark, normalized signal) regions.</param>
    /// <param name="presenceThreshold">Inclusive presence call on the normalized signal.</param>
    /// <param name="method">How the state is called (default: the published Roadmap 18-state model).</param>
    public static IEnumerable<HistoneModification> AnnotateHistoneModifications(
        IEnumerable<(int Start, int End, string Mark, double Signal)> modifications,
        double presenceThreshold = DefaultMarkPresenceThreshold,
        ChromatinStateMethod method = ChromatinStateMethod.Roadmap18)
    {
        ArgumentNullException.ThrowIfNull(modifications);
        if (!Enum.IsDefined(method))
            throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown chromatin-state method.");
        return AnnotateHistoneModificationsCore(modifications, presenceThreshold, method);
    }

    private static IEnumerable<HistoneModification> AnnotateHistoneModificationsCore(
        IEnumerable<(int Start, int End, string Mark, double Signal)> modifications, double presenceThreshold,
        ChromatinStateMethod method)
    {
        foreach (var (start, end, mark, signal) in modifications)
        {
            var state = method switch
            {
                ChromatinStateMethod.Roadmap18 => InferStateFromMarkModel(
                    ChromHmmModel.Roadmap18CoreK27ac, CollapseRoadmap18Mnemonic, mark, signal, presenceThreshold),
                ChromatinStateMethod.Roadmap15 => InferStateFromMarkModel(
                    ChromHmmModel.Roadmap15CoreMarks, CollapseRoadmap15Mnemonic, mark, signal, presenceThreshold),
                _ => InferStateFromMark(mark, signal, presenceThreshold)
            };

            yield return new HistoneModification(
                Start: start,
                End: end,
                Mark: mark,
                Signal: signal,
                PredictedState: state);
        }
    }

    private static ChromatinState InferStateFromMarkModel(
        ChromHmmModel model, Func<string, ChromatinState> collapse, string? mark, double signal, double presenceThreshold)
    {
        // Mark absent (below the presence call, or NaN) or null → no enrichment.
        if (!(signal >= presenceThreshold) || mark == null)
            return ChromatinState.LowSignal;

        int markIndex = -1;
        for (int k = 0; k < model.MarkNames.Count; k++)
        {
            if (string.Equals(model.MarkNames[k], mark, StringComparison.OrdinalIgnoreCase))
            {
                markIndex = k;
                break;
            }
        }

        if (markIndex < 0)
            return ChromatinState.LowSignal;   // not a mark of the model (e.g. H3K9ac, or H3K27ac for the 15-state model)

        var obs = new int[model.MarkNames.Count];
        Array.Fill(obs, ChromHmmModel.MissingObservation);
        obs[markIndex] = 1;
        double[] post = model.LocusPosterior(obs);
        int best = 0;
        for (int s = 1; s < post.Length; s++)
            if (post[s] > post[best]) best = s;
        return collapse(model.StateNames[best]);
    }

    private static ChromatinState InferStateFromMark(string? mark, double signal, double presenceThreshold)
    {
        // Mark not present (below the ChromHMM-style binarization call, or not a number) → no enrichment.
        // `!(signal >= t)` rather than `signal < t`: a NaN signal is absent, not present.
        if (!(signal >= presenceThreshold) || mark == null)
            return ChromatinState.LowSignal;

        // Single-mark Roadmap signature mapping (Roadmap Epigenomics 15/18-state models); ASCII case fold (mark names are ASCII).
        return SequenceCase.ToUpperAscii(mark) switch
        {
            "H3K4ME3" => ChromatinState.ActivePromoter,       // TssA (Liang 2004)
            "H3K4ME1" => ChromatinState.WeakEnhancer,         // Enh, weak without H3K27ac (Rada-Iglesias 2018)
            "H3K27AC" => ChromatinState.ActiveEnhancer,       // active enhancer mark (Creyghton 2010)
            "H3K36ME3" => ChromatinState.Transcribed,         // Tx (transcribed gene body)
            "H3K27ME3" => ChromatinState.Repressed,           // ReprPC (Ferrari 2014)
            "H3K9ME3" => ChromatinState.Heterochromatin,      // Het (Nicetto 2019)
            "H3K9AC" => ChromatinState.ActivePromoter,        // H3K9 acetylation → activation (Wang 2008)
            _ => ChromatinState.LowSignal
        };
    }

    #endregion

    #region Chromatin Accessibility

    /// <summary>
    /// Identifies accessible chromatin regions from a per-position accessibility score track (ATAC-/DNase-seq): the
    /// <b>MACS3 <c>bdgpeakcall</c></b> narrow-peak caller (Zhang et al. 2008, Genome Biol 9:R137; MACS3
    /// <c>BedGraph.call_peaks</c>) applied to a score track, each sample being a 1-bp bedGraph bin
    /// <c>[Position, Position + 1)</c>. For tracks binned wider than 1 bp use the overload with <c>binWidth</c>.
    /// </summary>
    /// <remarks>
    /// A sample is above the cutoff when <c>Signal &gt;= threshold</c> (MACS <c>-c</c>); successive above-cutoff bins are
    /// merged while the gap between them (next start − previous end, in bp) is <b>&lt;= maxGap</b> (MACS <c>-g</c>); a merged
    /// peak is kept when its length (last end − first start) is <b>&gt;= minWidth</b> (MACS <c>-l</c>). Unsampled positions
    /// count as below the cutoff. <see cref="AccessibilityRegion.Start"/> is the first bin's start and
    /// <see cref="AccessibilityRegion.End"/> the last covered base (inclusive; the MACS bed end is <c>End + 1</c>);
    /// <see cref="AccessibilityRegion.AccessibilityScore"/> is the maximum signal and
    /// <see cref="AccessibilityRegion.SummitPosition"/> the MACS summit (the middle one of the runs of equal-valued adjacent bins that tie for the maximum; a run's position is its midpoint).
    /// <see cref="AccessibilityRegion.PeakType"/> is the constant <see cref="AccessibilityRegion.NarrowPeak"/> (the MACS output class; the former
    /// unsourced Strong/Moderate/Weak score tiers were removed) and <see cref="AccessibilityRegion.NearbyGenes"/> is empty unless the
    /// overload taking gene intervals is used.
    /// Verified bin-for-bin against <c>macs3 bdgpeakcall</c> 3.1.0 (EPIGEN-CHROM-001 oracle).
    /// </remarks>
    /// <param name="accessibilitySignal">(position, score) samples; order is irrelevant, positions must be distinct.</param>
    /// <param name="threshold">Score cutoff (inclusive).</param>
    /// <param name="minWidth">Minimum peak length in bp (&gt;= 0).</param>
    /// <param name="maxGap">Maximum gap in bp between above-cutoff bins merged into one peak (&gt;= 0).</param>
    /// <exception cref="ArgumentException">A score is NaN or two samples share a position.</exception>
    public static IEnumerable<AccessibilityRegion> FindAccessibleRegions(
        IEnumerable<(int Position, double Signal)> accessibilitySignal,
        double threshold = 0.5,
        int minWidth = 100,
        int maxGap = 50)
        => FindAccessibleRegions(accessibilitySignal, threshold, minWidth, maxGap, binWidth: 1);

    /// <inheritdoc cref="FindAccessibleRegions(IEnumerable{ValueTuple{int, double}}, double, int, int)"/>
    /// <param name="accessibilitySignal">(bin start, score) samples; each covers <c>[Position, Position + binWidth)</c>.</param>
    /// <param name="threshold">Score cutoff (inclusive).</param>
    /// <param name="minWidth">Minimum peak length in bp (&gt;= 0).</param>
    /// <param name="maxGap">Maximum gap in bp between above-cutoff bins merged into one peak (&gt;= 0).</param>
    /// <param name="binWidth">Width of every sample's bin in bp (&gt;= 1). <see cref="AccessibilityRegion.End"/> is the
    /// last covered base, <c>lastBinStart + binWidth − 1</c>.</param>
    public static IEnumerable<AccessibilityRegion> FindAccessibleRegions(
        IEnumerable<(int Position, double Signal)> accessibilitySignal,
        double threshold,
        int minWidth,
        int maxGap,
        int binWidth)
    {
        ArgumentNullException.ThrowIfNull(accessibilitySignal);
        if (double.IsNaN(threshold))
            throw new ArgumentOutOfRangeException(nameof(threshold), "The threshold must not be NaN.");
        ArgumentOutOfRangeException.ThrowIfNegative(minWidth);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGap);
        ArgumentOutOfRangeException.ThrowIfLessThan(binWidth, 1);

        var signalList = accessibilitySignal.OrderBy(s => s.Position).ToList();
        for (int i = 0; i < signalList.Count; i++)
        {
            if (double.IsNaN(signalList[i].Signal))
                throw new ArgumentException($"The score at position {signalList[i].Position} is NaN.", nameof(accessibilitySignal));
            if (i > 0 && signalList[i].Position == signalList[i - 1].Position)
                throw new ArgumentException($"Position {signalList[i].Position} occurs more than once.", nameof(accessibilitySignal));
        }

        return CallAccessiblePeaks(signalList, threshold, minWidth, maxGap, binWidth);
    }

    // MACS3 BedGraph.call_peaks / __close_peak (v3.1.0) on one chromosome. MACS loads a bedGraph with add_loc, which merges
    // adjacent rows of equal value into one interval, so the summit candidates are runs of equal-valued contiguous bins.
    private static IEnumerable<AccessibilityRegion> CallAccessiblePeaks(
        List<(int Position, double Signal)> bins, double cutoff, int minLength, int maxGap, int binWidth)
    {
        var runs = new List<(int Start, int End, double Value)>();
        foreach (var (pos, value) in bins)
        {
            if (value < cutoff)
                continue;
            if (runs.Count > 0 && runs[^1].End == pos && runs[^1].Value == value)
                runs[^1] = (runs[^1].Start, pos + binWidth, value);
            else
                runs.Add((pos, pos + binWidth, value));
        }

        bool open = false;
        int peakStart = 0, lastEnd = 0;
        double summitValue = 0;
        var summits = new List<int>();

        foreach (var (start, end, value) in runs)
        {
            if (open && start - lastEnd > maxGap)
            {
                if (lastEnd - peakStart >= minLength)
                    yield return MakePeak(peakStart, lastEnd, summitValue, summits);
                open = false;
            }

            if (!open)
            {
                open = true;
                peakStart = start;
                summitValue = 0;
                summits.Clear();
            }

            // MACS: `if not summit_value or summit_value < tvalue` restarts the tie list; equal values extend it.
            int mid = (int)Math.Truncate((start + (double)end) / 2.0);
            if (summitValue == 0 || summitValue < value)
            {
                summits.Clear();
                summits.Add(mid);
                summitValue = value;
            }
            else if (summitValue == value)
            {
                summits.Add(mid);
            }

            lastEnd = end;
        }

        if (open && lastEnd - peakStart >= minLength)
            yield return MakePeak(peakStart, lastEnd, summitValue, summits);
    }

    private static AccessibilityRegion MakePeak(int start, int endExclusive, double score, List<int> summits) =>
        new(start, endExclusive - 1, score, AccessibilityRegion.NarrowPeak, new List<string>())
        {
            SummitPosition = summits[(int)((summits.Count + 1) / 2.0) - 1]   // MACS: tsummit[int((len+1)/2)-1]
        };

    /// <summary>
    /// <see cref="FindAccessibleRegions(IEnumerable{ValueTuple{int, double}}, double, int, int, int)"/> with
    /// <see cref="AccessibilityRegion.NearbyGenes"/> populated: the id of every feature of <paramref name="genes"/> that overlaps
    /// the peak, in input order. Overlap rule = <see cref="AnnotateDMRs"/>: peak <c>[Start, End]</c> (inclusive) against feature
    /// <c>[Start, End)</c> (half-open) — <c>peak.Start &lt; feature.End &amp;&amp; feature.Start &lt;= peak.End</c>.
    /// </summary>
    /// <param name="genes">Feature intervals (<see cref="GeneAnnotation.Feature"/> is the reported id) in the signal's coordinate space.</param>
    public static IEnumerable<AccessibilityRegion> FindAccessibleRegions(
        IEnumerable<(int Position, double Signal)> accessibilitySignal,
        double threshold,
        int minWidth,
        int maxGap,
        int binWidth,
        IEnumerable<GeneAnnotation> genes)
    {
        ArgumentNullException.ThrowIfNull(genes);
        var features = genes.ToList();
        return FindAccessibleRegions(accessibilitySignal, threshold, minWidth, maxGap, binWidth)
            .Select(r => r with
            {
                NearbyGenes = features
                    .Where(f => r.Start < f.End && f.Start <= r.End)
                    .Select(f => f.Feature)
                    .ToList()
            })
            .ToList();
    }

    #endregion

    #region Imprinting Analysis

    /// <summary>
    /// Flags candidate imprinted genes from allele-specific methylation: a gene is reported when its maternal-allele and
    /// paternal-allele methylation fractions differ by at least <paramref name="minDifference"/> — the allelic-DMR criterion
    /// of genome-wide imprinting screens (|Δ methylation| &gt; 0.30 over ≥ 3 probes, Court et al. 2014, Genome Res
    /// 24:554; |Δ| &gt; 0.20 with p &lt; 0.001, Akbari et al. 2022, eLife 11:e77898).
    /// </summary>
    /// <remarks>
    /// <b>Legacy overload.</b> For the sourced criteria use <see cref="PredictImprintedGenesByCriterion(IEnumerable{ValueTuple{string, int, int, double, double}}, ImprintingCriterion)"/>
    /// (Akbari 2022 Δ leg) or <see cref="PredictImprintedGenesByCriterion(IEnumerable{ValueTuple{string, int, int, double, double, int}}, ImprintingCriterion, IReadOnlyDictionary{string, double}?)"/>
    /// (Court 2014, ≥ 3 probes), whose <see cref="ImprintedGene.ImprintingScore"/> is |Δ| and whose <see cref="ImprintedGene.HasDMR"/> is the
    /// criterion outcome. <b>Declared policy, not a published predictor:</b> the default <paramref name="minDifference"/> 0.4 is a library choice
    /// stricter than both published values; <see cref="ImprintedGene.ImprintingScore"/> = min(1, |Δ| / (maternal + paternal +
    /// 0.01)) is a relative-difference score and <see cref="ImprintedGene.HasDMR"/> = (|Δ| &gt; 0.5) a convenience flag —
    /// neither is from a publication. <see cref="ImprintedGene.ParentalOrigin"/> names the parent whose allele is the
    /// hypermethylated one (the methylated parental allele of a germline DMR), not the expressed allele. For a statistical
    /// allele-specific test on read counts use <see cref="PredictImprintedGenesFromAlleleCounts"/>. Sequence/epigenomic-feature
    /// classifiers (Luedi et al. 2005/2007) are trained models whose parameters are not published, and are not implemented.
    /// </remarks>
    /// <param name="genes">(id, start, end, maternal methylation fraction, paternal methylation fraction), fractions in [0, 1].</param>
    /// <param name="minDifference">Minimum |maternal − paternal| in (0, 1] (inclusive).</param>
    /// <exception cref="ArgumentOutOfRangeException">A fraction is outside [0, 1] or not finite, or <paramref name="minDifference"/> is not in (0, 1].</exception>
    public static IEnumerable<ImprintedGene> PredictImprintedGenes(
        IEnumerable<(string GeneId, int Start, int End, double MaternalMethylation, double PaternalMethylation)> genes,
        double minDifference = 0.4)
    {
        ArgumentNullException.ThrowIfNull(genes);
        if (!(minDifference > 0 && minDifference <= 1))
            throw new ArgumentOutOfRangeException(nameof(minDifference), minDifference, "The minimum methylation difference must lie in (0, 1].");

        var list = genes.ToList();
        foreach (var (geneId, _, _, maternal, paternal) in list)
        {
            if (!(maternal >= 0 && maternal <= 1) || !(paternal >= 0 && paternal <= 1))
                throw new ArgumentOutOfRangeException(nameof(genes), $"Gene '{geneId}': allele methylation fractions must lie in [0, 1].");
        }

        return PredictImprintedGenesCore(list, minDifference);
    }

    /// <summary>Published allelic-DMR criterion used to call a gene imprinted from allele-specific methylation fractions.</summary>
    public enum ImprintingCriterion
    {
        /// <summary>Court et al. 2014 (Genome Res 24:554): three consecutive Infinium probes with an average |Δβ| &gt; 0.3 between the maternal and paternal genomes (reciprocal UPD), Limma P &lt; 0.05, and — when a normal-tissue β is supplied — that β lies between the two parental values and within 0.25–0.75. Requires the probe count.</summary>
        Court2014,

        /// <summary>Akbari et al. 2022 (eLife 11:e77898): allelic DMR at |Δ methylation| &gt; 0.20. Only the Δ leg is evaluable from fractions; the p &lt; 0.001 leg needs read counts (<see cref="EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts"/>).</summary>
        Akbari2022Delta
    }

    /// <summary>
    /// Flags imprinted-gene candidates by a <b>published</b> allelic-DMR criterion from maternal/paternal methylation fractions
    /// (Akbari 2022 Δ leg: |Δ| &gt; 0.20). <see cref="ImprintedGene.ImprintingScore"/> is |Δ| and <see cref="ImprintedGene.HasDMR"/> is
    /// <c>true</c> (the gene passed the criterion). <see cref="ImprintedGene.ParentalOrigin"/> is the more-methylated parent.
    /// </summary>
    /// <exception cref="ArgumentException"><paramref name="criterion"/> is <see cref="ImprintingCriterion.Court2014"/> (needs probe counts: use the overload with <c>ProbeCount</c>).</exception>
    /// <exception cref="ArgumentOutOfRangeException">A fraction is outside [0, 1] or not finite.</exception>
    public static IEnumerable<ImprintedGene> PredictImprintedGenesByCriterion(
        IEnumerable<(string GeneId, int Start, int End, double MaternalMethylation, double PaternalMethylation)> genes,
        ImprintingCriterion criterion)
    {
        ArgumentNullException.ThrowIfNull(genes);
        if (criterion != ImprintingCriterion.Akbari2022Delta)
            throw new ArgumentException("Court2014 needs the number of informative probes per gene; use the overload taking ProbeCount.", nameof(criterion));
        var list = genes.ToList();
        ValidateParentalFractions(list.Select(g => (g.GeneId, g.MaternalMethylation, g.PaternalMethylation)));
        return list
            .Where(g => Math.Abs(g.MaternalMethylation - g.PaternalMethylation) > AkbariMinDelta)
            .Select(g => SourcedImprintedGene(g.GeneId, g.Start, g.End, g.MaternalMethylation, g.PaternalMethylation))
            .ToList();
    }

    /// <summary>
    /// Flags imprinted-gene candidates by the Court et al. 2014 (Genome Res 24:554) allelic-DMR screen: a gene is reported when its
    /// region holds at least <see cref="CourtMinProbes"/> informative probes and the average |maternal − paternal| β is greater than
    /// 0.3; when <paramref name="normalMethylation"/> has an entry for the gene, the paper's further conditions apply (normal β
    /// between the two parental values, and within 0.25–0.75). <see cref="ImprintedGene.ImprintingScore"/> is |Δ|,
    /// <see cref="ImprintedGene.HasDMR"/> is <c>true</c>. The Limma P &lt; 0.05 leg needs per-probe data and is not evaluated.
    /// </summary>
    /// <param name="genes">(id, start, end, maternal fraction, paternal fraction, informative probe count), fractions in [0, 1].</param>
    /// <param name="criterion">Must be <see cref="ImprintingCriterion.Court2014"/> (Akbari2022Delta ignores the probe count).</param>
    /// <param name="normalMethylation">Optional gene id → normal-tissue β (Court's intermediate-methylation conditions).</param>
    public static IEnumerable<ImprintedGene> PredictImprintedGenesByCriterion(
        IEnumerable<(string GeneId, int Start, int End, double MaternalMethylation, double PaternalMethylation, int ProbeCount)> genes,
        ImprintingCriterion criterion = ImprintingCriterion.Court2014,
        IReadOnlyDictionary<string, double>? normalMethylation = null)
    {
        ArgumentNullException.ThrowIfNull(genes);
        if (!Enum.IsDefined(criterion))
            throw new ArgumentOutOfRangeException(nameof(criterion), criterion, "Unknown imprinting criterion.");
        var list = genes.ToList();
        ValidateParentalFractions(list.Select(g => (g.GeneId, g.MaternalMethylation, g.PaternalMethylation)));
        foreach (var g in list)
            ArgumentOutOfRangeException.ThrowIfNegative(g.ProbeCount);

        return list.Where(g =>
            {
                double diff = Math.Abs(g.MaternalMethylation - g.PaternalMethylation);
                if (criterion == ImprintingCriterion.Akbari2022Delta)
                    return diff > AkbariMinDelta;
                if (g.ProbeCount < CourtMinProbes || !(diff > CourtMinDelta))
                    return false;
                if (normalMethylation != null && normalMethylation.TryGetValue(g.GeneId, out double normal))
                {
                    double lo = Math.Min(g.MaternalMethylation, g.PaternalMethylation);
                    double hi = Math.Max(g.MaternalMethylation, g.PaternalMethylation);
                    return normal >= lo && normal <= hi && normal >= CourtNormalMin && normal <= CourtNormalMax;
                }
                return true;
            })
            .Select(g => SourcedImprintedGene(g.GeneId, g.Start, g.End, g.MaternalMethylation, g.PaternalMethylation))
            .ToList();
    }

    /// <summary>Court 2014: minimum informative probes in an allelic DMR (three consecutive Infinium probes).</summary>
    public const int CourtMinProbes = 3;
    private const double CourtMinDelta = 0.30;
    private const double CourtNormalMin = 0.25;
    private const double CourtNormalMax = 0.75;
    private const double AkbariMinDelta = 0.20;

    private static ImprintedGene SourcedImprintedGene(string id, int start, int end, double maternal, double paternal) =>
        new(id, start, end, Math.Abs(maternal - paternal), maternal > paternal ? "Maternal" : "Paternal", HasDMR: true);

    private static void ValidateParentalFractions(IEnumerable<(string GeneId, double Maternal, double Paternal)> values)
    {
        foreach (var (geneId, maternal, paternal) in values)
        {
            if (!(maternal >= 0 && maternal <= 1) || !(paternal >= 0 && paternal <= 1))
                throw new ArgumentOutOfRangeException(nameof(values), $"Gene '{geneId}': allele methylation fractions must lie in [0, 1].");
        }
    }

    private static IEnumerable<ImprintedGene> PredictImprintedGenesCore(
        List<(string GeneId, int Start, int End, double MaternalMethylation, double PaternalMethylation)> genes,
        double minDifference)
    {
        foreach (var (geneId, start, end, maternal, paternal) in genes)
        {
            double diff = Math.Abs(maternal - paternal);

            if (diff >= minDifference)
            {
                string origin = maternal > paternal ? "Maternal" : "Paternal";
                double score = diff / (maternal + paternal + 0.01);

                yield return new ImprintedGene(
                    GeneId: geneId,
                    Start: start,
                    End: end,
                    ImprintingScore: Math.Min(score, 1.0),
                    ParentalOrigin: origin,
                    HasDMR: diff > 0.5);
            }
        }
    }

    /// <summary>
    /// Allele-specific methylation test on read counts: per gene, a two-sided Fisher exact test of the 2×2 table
    /// (maternal methylated/unmethylated × paternal methylated/unmethylated) (<c>scipy.stats.fisher_exact</c>), Benjamini–Hochberg
    /// adjusted over all genes; a gene is reported when q &lt; <paramref name="maxQValue"/> and |Δ| &gt; <paramref name="minDifference"/>
    /// (Akbari et al. 2022, eLife 11:e77898: allelic DMRs at p &lt; 0.001 and |Δ methylation| &gt; 0.20 — defaults here;
    /// the BH adjustment of p is this library's addition).
    /// </summary>
    /// <remarks>
    /// <see cref="ImprintedGene.ImprintingScore"/> is |Δ| = |maternal fraction − paternal fraction|;
    /// <see cref="ImprintedGene.HasDMR"/> is <c>true</c> (the gene passed the allelic-DMR criterion);
    /// <see cref="ImprintedGene.PValue"/>/<see cref="ImprintedGene.QValue"/> are set. A gene with no informative reads on an
    /// allele cannot be tested (p = 1) and is never reported.
    /// </remarks>
    /// <param name="genes">(id, start, end, maternal methylated, maternal unmethylated, paternal methylated, paternal unmethylated) read counts.</param>
    /// <param name="maxQValue">Adjusted p-value cutoff in (0, 1] (strict).</param>
    /// <param name="minDifference">Minimum |Δ| in [0, 1] (strict).</param>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative or a cutoff is out of range.</exception>
    public static IEnumerable<ImprintedGene> PredictImprintedGenesFromAlleleCounts(
        IEnumerable<(string GeneId, int Start, int End, long MaternalMethylated, long MaternalUnmethylated, long PaternalMethylated, long PaternalUnmethylated)> genes,
        double maxQValue = 0.001,
        double minDifference = 0.20)
    {
        ArgumentNullException.ThrowIfNull(genes);
        if (!(maxQValue > 0 && maxQValue <= 1))
            throw new ArgumentOutOfRangeException(nameof(maxQValue), maxQValue, "The q-value cutoff must lie in (0, 1].");
        if (!(minDifference >= 0 && minDifference <= 1))
            throw new ArgumentOutOfRangeException(nameof(minDifference), minDifference, "The minimum methylation difference must lie in [0, 1].");

        var list = genes.ToList();
        var pValues = new double[list.Count];
        var delta = new double[list.Count];
        for (int i = 0; i < list.Count; i++)
        {
            var (id, _, _, mm, mu, pm, pu) = list[i];
            if (mm < 0 || mu < 0 || pm < 0 || pu < 0)
                throw new ArgumentOutOfRangeException(nameof(genes), $"Gene '{id}': read counts must be non-negative.");
            long mTotal = mm + mu, pTotal = pm + pu;
            if (mTotal == 0 || pTotal == 0)
            {
                pValues[i] = 1.0;
                continue;
            }

            delta[i] = (double)mm / mTotal - (double)pm / pTotal;
            pValues[i] = StatisticsHelper.FisherExactTwoSidedPValue(mm, mu, pm, pu);
        }

        double[] q = StatisticsHelper.BenjaminiHochbergAdjust(pValues);
        var result = new List<ImprintedGene>();
        for (int i = 0; i < list.Count; i++)
        {
            double abs = Math.Abs(delta[i]);
            if (q[i] < maxQValue && abs > minDifference)
            {
                var g = list[i];
                result.Add(new ImprintedGene(g.GeneId, g.Start, g.End, abs, delta[i] > 0 ? "Maternal" : "Paternal", HasDMR: true)
                {
                    PValue = pValues[i],
                    QValue = q[i]
                });
            }
        }

        return result;
    }

    #endregion

    #region DNA Methylation Age (Epigenetic Clock)

    // Adult-age constant of the Horvath (2013) calibration function F. The relationship
    // between chronological age and DNAm is logarithmic up to this age and linear after.
    // Source: Horvath S (2013), Genome Biology 14:R115, "A transformed version of age"
    // (Additional file 2); reference implementations use adult.age = 20.
    private const double HorvathAdultAge = 20.0;

    /// <summary>
    /// How a clock CpG that has no usable methylation value (absent from the supplied map, or
    /// <see cref="double.NaN"/>) is treated by the epigenetic-clock calculators.
    /// </summary>
    public enum ClockMissingCpGHandling
    {
        /// <summary>
        /// Replace the missing β by the CpG's reference mean (the "gold standard" of the Horvath 2013 clock,
        /// the Sesame 450K medians <see cref="Sesame450kClockMedians"/> of the skin &amp; blood / PhenoAge clocks as
        /// in biolearn, or the caller-supplied <c>referenceMeans</c>) — the NA procedure of Horvath's reference script
        /// (<c>StepwiseAnalysis.R</c>: <c>datMethUsed[i, NA] = probeAnnotation21kdatMethUsed$goldstandard2</c>).
        /// Throws <see cref="ArgumentException"/> if a missing CpG has no reference mean.
        /// </summary>
        ImputeReferenceMeans = 0,

        /// <summary>
        /// Throw <see cref="ArgumentException"/> naming the missing CpGs. The reference scripts stop with an
        /// error when clock CpGs are not in the input, and biolearn raises "Missing required CpG sites".
        /// </summary>
        Throw = 1,

        /// <summary>
        /// Skip missing CpGs: they contribute 0 to the linear predictor (a partial sum over the supplied
        /// CpGs). This is <b>not</b> a published procedure — it equals imputing β = 0 — and yields a
        /// meaningful age only for a complete profile or a deliberately sparse, caller-defined clock.
        /// </summary>
        Skip = 2,
    }

    /// <summary>
    /// Estimates DNA methylation (epigenetic) age from methylation β-values using the
    /// <b>published Horvath (2013) 353-CpG multi-tissue clock</b> embedded in this library.
    /// </summary>
    /// <remarks>
    /// Computes DNAmAge = anti.trafo(<see cref="HorvathMultiTissueIntercept"/> + Σ coef_i · β_i)
    /// over all 353 clock CpGs, using the built-in <see cref="HorvathMultiTissueCoefficients"/> table
    /// (intercept 0.695507258 and the 353 <c>CoefficientTraining</c> weights from Additional file 3 of the
    /// paper; Horvath 2013, <c>StepwiseAnalysis.R</c>). The inverse calibration F⁻¹ is
    /// <see cref="HorvathAntiTransform"/> with adult.age = 20. CpGs that are not in the clock are ignored.
    /// <para>
    /// <b>Missing CpGs.</b> A clock CpG that is absent from the map or NaN is "missing". By default
    /// (<see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/>) it takes the gold-standard mean β of
    /// <see cref="HorvathMultiTissueGoldStandard"/>, exactly as the reference script does for NA values
    /// (the script itself stops when a clock probe is not in the input at all; use
    /// <see cref="ClockMissingCpGHandling.Throw"/> for that behaviour). A sample with many missing CpGs is
    /// dominated by the gold-standard profile — check coverage before trusting the age.
    /// </para>
    /// <para>
    /// The reference web calculator may additionally BMIQ-normalise the whole 27K/450K array before
    /// prediction; that step needs the complete array and is not performed here — supply already
    /// normalised β-values.
    /// </para>
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs (default: gold-standard imputation).</param>
    /// <param name="referenceMeans">
    /// Reference mean β per CpG for <see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/>; default (null) is the
    /// clock's own <see cref="HorvathMultiTissueGoldStandard"/>. Pass <see cref="Sesame450kClockMedians"/> to impute
    /// the way biolearn does.
    /// </param>
    /// <returns>Estimated DNAm age in years from the built-in Horvath multi-tissue clock.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// <paramref name="missingHandling"/> is <see cref="ClockMissingCpGHandling.Throw"/> and a clock CpG is missing.
    /// </exception>
    public static double CalculateEpigeneticAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null)
    {
        return CalculateEpigeneticAge(
            methylationAtClockCpGs,
            HorvathMultiTissueCoefficientsTable,
            HorvathMultiTissueIntercept,
            missingHandling,
            referenceMeans ?? HorvathMultiTissueGoldStandardTable);
    }

    /// <summary>
    /// Estimates DNA methylation (epigenetic) age from methylation values at clock CpGs using a
    /// caller-supplied linear predictor (generalised Horvath-style epigenetic clock).
    /// </summary>
    /// <remarks>
    /// Computes the linear predictor Y = intercept + Σ(coefficient_i · β_i) over the CpGs present in
    /// both <paramref name="methylationAtClockCpGs"/> and <paramref name="coefficients"/> — a sparse dot
    /// product: clock CpGs without a value are skipped (<see cref="ClockMissingCpGHandling.Skip"/>), i.e.
    /// contribute 0. Use the overload with a <see cref="ClockMissingCpGHandling"/> argument to impute or
    /// reject missing CpGs. Y is mapped to age with the Horvath (2013) inverse calibration F⁻¹
    /// (<see cref="HorvathAntiTransform"/>). Published clock tables are available as the built-in clocks
    /// (<see cref="CalculateEpigeneticAge(IReadOnlyDictionary{string,double},ClockMissingCpGHandling)"/>,
    /// <see cref="CalculateSkinBloodAge"/>); for any other clock the caller supplies the table and intercept.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="coefficients">Clock coefficients keyed by CpG identifier. Required.</param>
    /// <param name="intercept">Model intercept added to the weighted sum before the inverse transform.</param>
    /// <returns>Estimated DNAm age in years.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> or <paramref name="coefficients"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="coefficients"/> is empty.</exception>
    public static double CalculateEpigeneticAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        IReadOnlyDictionary<string, double> coefficients,
        double intercept = 0.0)
    {
        return CalculateEpigeneticAge(
            methylationAtClockCpGs, coefficients, intercept, ClockMissingCpGHandling.Skip);
    }

    /// <summary>
    /// Epigenetic age from a caller-supplied clock with explicit treatment of missing clock CpGs.
    /// </summary>
    /// <remarks>
    /// Y = intercept + Σ coef_i · β_i over <b>all</b> CpGs of <paramref name="coefficients"/>, where a CpG
    /// absent from <paramref name="methylationAtClockCpGs"/> (or NaN) is handled per
    /// <paramref name="missingHandling"/>; then age = <see cref="HorvathAntiTransform"/>(Y).
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="coefficients">Clock coefficients keyed by CpG identifier. Required, non-empty.</param>
    /// <param name="intercept">Model intercept added before the inverse transform.</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs.</param>
    /// <param name="referenceMeans">
    /// Reference mean β per CpG, used by <see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/>
    /// (e.g. cohort means of the clock's training data).
    /// </param>
    /// <returns>Estimated DNAm age in years.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> or <paramref name="coefficients"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// <paramref name="coefficients"/> is empty, or a clock CpG is missing and cannot be imputed.
    /// </exception>
    public static double CalculateEpigeneticAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        IReadOnlyDictionary<string, double> coefficients,
        double intercept,
        ClockMissingCpGHandling missingHandling,
        IReadOnlyDictionary<string, double>? referenceMeans = null)
    {
        double linearPredictor = ClockLinearPredictor(
            methylationAtClockCpGs, coefficients, intercept, missingHandling, referenceMeans);
        return HorvathAntiTransform(linearPredictor);
    }

    // Linear predictor Y = intercept + Σ coef_i · β_i shared by every clock.
    // Source: Horvath (2013) reference R code — predictedAge = anti.trafo(
    //   CoefficientTraining[1] + datMethClock %*% CoefficientTraining[-1]).
    private static double ClockLinearPredictor(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        IReadOnlyDictionary<string, double> coefficients,
        double intercept,
        ClockMissingCpGHandling missingHandling,
        IReadOnlyDictionary<string, double>? referenceMeans)
    {
        ArgumentNullException.ThrowIfNull(methylationAtClockCpGs);
        ArgumentNullException.ThrowIfNull(coefficients);
        if (coefficients.Count == 0)
            throw new ArgumentException("Clock coefficient table cannot be empty.", nameof(coefficients));
        if (!Enum.IsDefined(missingHandling))
            throw new ArgumentOutOfRangeException(nameof(missingHandling), missingHandling, "Unknown missing-CpG handling.");

        double linearPredictor = intercept;

        if (missingHandling == ClockMissingCpGHandling.Skip)
        {
            foreach (var (cpg, beta) in methylationAtClockCpGs)
            {
                if (coefficients.TryGetValue(cpg, out double coef))
                    linearPredictor += coef * beta;
            }

            return linearPredictor;
        }

        List<string>? unresolved = null;
        foreach (var (cpg, coef) in coefficients)
        {
            double beta;
            if (methylationAtClockCpGs.TryGetValue(cpg, out beta) && !double.IsNaN(beta))
            {
                // measured value
            }
            else if (missingHandling == ClockMissingCpGHandling.ImputeReferenceMeans
                     && referenceMeans is not null
                     && referenceMeans.TryGetValue(cpg, out beta))
            {
                // imputed from the reference mean
            }
            else
            {
                (unresolved ??= []).Add(cpg);
                continue;
            }

            linearPredictor += coef * beta;
        }

        if (unresolved is not null)
        {
            string reason = missingHandling == ClockMissingCpGHandling.Throw
                ? "have no methylation value"
                : "have no methylation value and no reference mean to impute from (supply referenceMeans)";
            throw new ArgumentException(
                $"{unresolved.Count} of {coefficients.Count} clock CpGs {reason}, e.g. " +
                string.Join(", ", unresolved.Take(5)) + ".",
                nameof(methylationAtClockCpGs));
        }

        return linearPredictor;
    }

    /// <summary>
    /// Horvath (2013) inverse calibration F⁻¹ mapping a transformed-age linear predictor to years.
    /// </summary>
    /// <remarks>
    /// anti.trafo(x) = (1 + adult.age)·exp(x) − 1 for x &lt; 0; (1 + adult.age)·x + adult.age otherwise.
    /// Source: Horvath (2013) reference R code (anti.trafo), with adult.age = 20.
    /// </remarks>
    public static double HorvathAntiTransform(double transformedAge)
    {
        return transformedAge < 0
            ? (1 + HorvathAdultAge) * Math.Exp(transformedAge) - 1
            : (1 + HorvathAdultAge) * transformedAge + HorvathAdultAge;
    }

    /// <summary>
    /// Estimates DNA methylation (epigenetic) age from methylation β-values using the
    /// <b>published Horvath (2018) 391-CpG skin &amp; blood clock</b> embedded in this library.
    /// </summary>
    /// <remarks>
    /// Computes DNAmAge = anti.trafo(<see cref="HorvathSkinBloodIntercept"/> + Σ coef_i · β_i)
    /// over all 391 clock CpGs, using the built-in <see cref="HorvathSkinBloodCoefficients"/> table
    /// (intercept -0.447119319 and the 391 weights from Supplementary Dataset 2 of the paper). The skin
    /// &amp; blood clock uses the SAME inverse calibration F⁻¹ as the 2013 multi-tissue clock
    /// (<see cref="HorvathAntiTransform"/>, adult.age = 20). CpGs that are not in the clock are ignored.
    /// <para>
    /// <b>Missing CpGs.</b> The paper publishes no reference means for this clock, but the reference tool does:
    /// biolearn imputes every clock with the Sesame 450K per-probe medians (<see cref="Sesame450kClockMedians"/>,
    /// covering all 391 CpGs), so that is the default (<see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/>
    /// with <paramref name="referenceMeans"/> = null). Pass <paramref name="referenceMeans"/> (e.g. cohort means)
    /// to use another reference, <see cref="ClockMissingCpGHandling.Throw"/> to reject incomplete profiles, or
    /// <see cref="ClockMissingCpGHandling.Skip"/> for a partial sum. For a cohort matrix see
    /// <see cref="HybridImputeClockMatrix"/>. A sample dominated by imputed CpGs is dominated by the reference
    /// profile — check coverage before trusting the age.
    /// </para>
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs (default: impute reference means).</param>
    /// <param name="referenceMeans">Reference mean β per CpG for imputation; default (null) = <see cref="Sesame450kClockMedians"/>.</param>
    /// <returns>Estimated DNAm age in years from the built-in Horvath skin &amp; blood clock.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> is null.</exception>
    /// <exception cref="ArgumentException">A clock CpG is missing and cannot be imputed.</exception>
    public static double CalculateSkinBloodAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null)
    {
        return CalculateEpigeneticAge(
            methylationAtClockCpGs,
            HorvathSkinBloodCoefficientsTable,
            HorvathSkinBloodIntercept,
            missingHandling,
            referenceMeans ?? Sesame450kClockMediansTable.Value);
    }

    /// <summary>
    /// Estimates DNAm PhenoAge from methylation β-values using the <b>published Levine (2018)
    /// 513-CpG PhenoAge clock</b> embedded in this library.
    /// </summary>
    /// <remarks>
    /// Computes DNAm PhenoAge = <see cref="PhenoAgeIntercept"/> + Σ weight_i · β_i over all 513 clock CpGs,
    /// using the built-in <see cref="PhenoAgeCoefficients"/> table (intercept 60.664 and the 513 weights from
    /// Supplementary Dataset 2). Unlike the Horvath clocks, PhenoAge applies <b>no</b> log/anti-log
    /// transform — the linear predictor is already in years (Levine et al. 2018, Methods). CpGs that are
    /// not in the clock are ignored.
    /// <para>
    /// <b>Missing CpGs.</b> The paper publishes no reference means; the default is the reference tool's
    /// (biolearn): <see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/> with the Sesame 450K medians
    /// (<see cref="Sesame450kClockMedians"/>, covering all 513 CpGs); see <see cref="CalculateSkinBloodAge"/> for the options.
    /// This is the <i>DNA-methylation</i> estimator; the blood-chemistry Phenotypic Age it was trained to
    /// predict is <see cref="CalculatePhenotypicAge"/>.
    /// </para>
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs (default: impute reference means).</param>
    /// <param name="referenceMeans">Reference mean β per CpG for imputation; default (null) = <see cref="Sesame450kClockMedians"/>.</param>
    /// <returns>Estimated DNAm PhenoAge in years from the built-in Levine PhenoAge clock.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> is null.</exception>
    /// <exception cref="ArgumentException">A clock CpG is missing and cannot be imputed.</exception>
    public static double CalculatePhenoAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        ClockMissingCpGHandling missingHandling = ClockMissingCpGHandling.ImputeReferenceMeans,
        IReadOnlyDictionary<string, double>? referenceMeans = null)
    {
        return CalculatePhenoAge(
            methylationAtClockCpGs,
            PhenoAgeCoefficientsTable,
            PhenoAgeIntercept,
            missingHandling,
            referenceMeans ?? Sesame450kClockMediansTable.Value);
    }

    /// <summary>
    /// Estimates DNAm PhenoAge from methylation values at clock CpGs using a caller-supplied linear
    /// predictor with <b>no</b> inverse transform (PhenoAge-style clock).
    /// </summary>
    /// <remarks>
    /// Computes age = <paramref name="intercept"/> + Σ(coefficient_i · β_i) over the CpGs present in
    /// both <paramref name="methylationAtClockCpGs"/> and <paramref name="coefficients"/> (clock CpGs without
    /// a value are skipped — <see cref="ClockMissingCpGHandling.Skip"/>), and returns it
    /// directly (no anti.trafo). This matches the Levine et al. (2018) PhenoAge formula, where the
    /// linear predictor is already in years. For Horvath-style clocks that require the inverse log
    /// transform, use <see cref="CalculateEpigeneticAge(IReadOnlyDictionary{string,double},IReadOnlyDictionary{string,double},double)"/> instead.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="coefficients">Clock weights keyed by CpG identifier. Required.</param>
    /// <param name="intercept">Model intercept added to the weighted sum; the result is returned untransformed.</param>
    /// <returns>Estimated DNAm PhenoAge in years.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> or <paramref name="coefficients"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="coefficients"/> is empty.</exception>
    public static double CalculatePhenoAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        IReadOnlyDictionary<string, double> coefficients,
        double intercept = 0.0)
    {
        return CalculatePhenoAge(
            methylationAtClockCpGs, coefficients, intercept, ClockMissingCpGHandling.Skip);
    }

    /// <summary>
    /// DNAm PhenoAge-style linear clock (no transform) from a caller-supplied table with explicit
    /// treatment of missing clock CpGs.
    /// </summary>
    /// <remarks>
    /// age = intercept + Σ weight_i · β_i over <b>all</b> CpGs of <paramref name="coefficients"/>; a CpG that
    /// is absent from the map (or NaN) is handled per <paramref name="missingHandling"/>.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <param name="coefficients">Clock weights keyed by CpG identifier. Required, non-empty.</param>
    /// <param name="intercept">Model intercept; the result is returned untransformed.</param>
    /// <param name="missingHandling">Treatment of missing clock CpGs.</param>
    /// <param name="referenceMeans">Reference mean β per CpG for <see cref="ClockMissingCpGHandling.ImputeReferenceMeans"/>.</param>
    /// <returns>Estimated age in years.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> or <paramref name="coefficients"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// <paramref name="coefficients"/> is empty, or a clock CpG is missing and cannot be imputed.
    /// </exception>
    public static double CalculatePhenoAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs,
        IReadOnlyDictionary<string, double> coefficients,
        double intercept,
        ClockMissingCpGHandling missingHandling,
        IReadOnlyDictionary<string, double>? referenceMeans = null)
    {
        // Linear predictor in years (no transform): age = intercept + Σ weight_i · β_i.
        // Source: Levine et al. (2018) — "DNAm PhenoAge = intercept + CpG1×β1 + … CpG513×β513".
        return ClockLinearPredictor(
            methylationAtClockCpGs, coefficients, intercept, missingHandling, referenceMeans);
    }

    #endregion
}
