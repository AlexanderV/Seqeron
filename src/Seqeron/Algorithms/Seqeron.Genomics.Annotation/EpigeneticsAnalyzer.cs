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
    /// Represents a differentially methylated region.
    /// </summary>
    public readonly record struct DifferentiallyMethylatedRegion(
        int Start,
        int End,
        double MeanDifference,
        double PValue,
        int CpGCount,
        string Annotation);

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
        LowSignal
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
        IReadOnlyList<string> NearbyGenes);

    /// <summary>
    /// Represents an imprinted gene prediction.
    /// </summary>
    public readonly record struct ImprintedGene(
        string GeneId,
        int Start,
        int End,
        double ImprintingScore,
        string ParentalOrigin,
        bool HasDMR);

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
    /// <see cref="CalculateMethylationFromBisulfite"/> or caller-supplied sites.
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
                // Context window: 3 bases when available, otherwise the terminal CpG pair.
                int windowSize = Math.Min(MethylationContextWindow, sequence.Length - i);
                yield return new MethylationSite(
                    Position: i,
                    Type: context.Value,
                    Context: SequenceCase.ToUpperAscii(sequence.Substring(i, windowSize)),
                    MethylationLevel: 0, // Unknown without bisulfite data
                    Coverage: 0);
                continue;
            }

            if (!includeReverseStrand)
                continue;

            context = GetMethylationContext(sequence, i, reverseStrand: true);
            if (context is null)
                continue;

            int start = Math.Max(0, i - (MethylationContextWindow - 1));
            yield return new MethylationSite(
                Position: i,
                Type: context.Value,
                Context: SequenceExtensions.ReverseComplementAcgt(
                    sequence.AsSpan(start, i - start + 1), nonAcgt: null, foldCase: true),
                MethylationLevel: 0,
                Coverage: 0,
                ReverseStrand: true);
        }
    }

    // CpG/CHG/CHH context spans the cytosine plus up to two downstream bases.
    private const int MethylationContextWindow = 3;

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
    /// synthesized or merged (Frommer's protocol is strand-specific).
    /// </remarks>
    /// <param name="sequence">DNA sequence to convert. Null or empty yields an empty string.</param>
    /// <param name="methylatedPositions">
    /// 0-based indices of protected (methylated) cytosines. Null means none are protected.
    /// </param>
    /// <returns>The bisulfite-converted strand; same length as <paramref name="sequence"/>.</returns>
    public static string SimulateBisulfiteConversion(
        string sequence,
        IReadOnlySet<int>? methylatedPositions = null)
    {
        if (string.IsNullOrEmpty(sequence))
            return "";

        methylatedPositions ??= new HashSet<int>();
        var result = new StringBuilder(sequence.Length);

        for (int i = 0; i < sequence.Length; i++)
        {
            char c = sequence[i];

            if (c == 'C' || c == 'c')
            {
                // Methylated cytosines are protected from conversion
                if (methylatedPositions.Contains(i))
                {
                    result.Append(c);
                }
                else
                {
                    // Unmethylated C converts to T (U in bisulfite chemistry)
                    result.Append(c == 'C' ? 'T' : 't');
                }
            }
            else
            {
                result.Append(c);
            }
        }

        return result.ToString();
    }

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
    /// </remarks>
    /// <param name="referenceSequence">Reference DNA sequence (case-insensitive).</param>
    /// <param name="bisulfiteReads">Aligned reads as (read sequence, 0-based start position) pairs.</param>
    /// <returns>One <see cref="MethylationSite"/> per covered CpG site, in reference order.</returns>
    public static IEnumerable<MethylationSite> CalculateMethylationFromBisulfite(
        string referenceSequence,
        IEnumerable<(string ReadSequence, int StartPosition)> bisulfiteReads)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            yield break;

        referenceSequence = referenceSequence.ToUpperInvariant();

        // Find all CpG sites
        var cpgSites = FindCpGSites(referenceSequence).ToList();
        var siteData = cpgSites.ToDictionary(
            site => site,
            site => (Methylated: 0, Total: 0));

        foreach (var (readSeq, startPos) in bisulfiteReads)
        {
            string read = readSeq.ToUpperInvariant();

            for (int i = 0; i < read.Length && startPos + i < referenceSequence.Length - 1; i++)
            {
                int refPos = startPos + i;

                if (siteData.TryGetValue(refPos, out (int Methylated, int Total) value))
                {
                    var (meth, total) = value;

                    // C in read at CpG site means methylated (protected from conversion)
                    // T in read means unmethylated (C converted to T)
                    if (read[i] == 'C')
                    {
                        siteData[refPos] = (meth + 1, total + 1);
                    }
                    else if (read[i] == 'T')
                    {
                        siteData[refPos] = (meth, total + 1);
                    }
                }
            }
        }

        foreach (var site in cpgSites)
        {
            var (meth, total) = siteData[site];
            if (total == 0)
                continue;

            string context = site + 2 < referenceSequence.Length
                ? referenceSequence.Substring(site, 3)
                : referenceSequence.Substring(site);

            yield return new MethylationSite(
                Position: site,
                Type: MethylationType.CpG,
                Context: context,
                MethylationLevel: (double)meth / total,
                Coverage: total);
        }
    }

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
    // site is not a region. Minimum number of covered cytosines per reported region.
    private const int DefaultMinCpGCount = 3;

    /// <summary>
    /// Identifies differentially methylated regions (DMRs) between two single-sample
    /// methylation profiles using the methylKit tiling-window model: positions are
    /// grouped into fixed-size genomic windows; within each window the per-site
    /// methylation differences (sample2 − sample1, in fraction units) are averaged,
    /// and significance is assessed with a two-sided Fisher's exact test on the pooled
    /// methylated/unmethylated read counts of the window.
    /// </summary>
    /// <param name="sample1">Control sample methylation sites (per-site level + coverage).</param>
    /// <param name="sample2">Treatment sample methylation sites.</param>
    /// <param name="windowSize">Tiling window width in bp. Default 1000 (methylKit win.size).</param>
    /// <param name="minDifference">
    /// Minimum absolute mean methylation difference to report, as a fraction in [0,1].
    /// Default 0.25 (methylKit difference=25%). The cutoff is strict: |meanDiff| must be
    /// greater than this value (methylKit getMethylDiff uses <c>meth.diff &gt; difference</c>).
    /// </param>
    /// <param name="minCpGCount">Minimum number of covered cytosines for a window to be a region. Default 3.</param>
    /// <returns>
    /// DMRs ordered by start position. Each region is annotated "Hypermethylated" when the
    /// treatment has higher methylation than control (positive difference) and
    /// "Hypomethylated" when lower (negative difference), per methylKit getMethylDiff.
    /// </returns>
    /// <exception cref="ArgumentNullException">A sample enumerable is null.</exception>
    public static IEnumerable<DifferentiallyMethylatedRegion> FindDMRs(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        int windowSize = DefaultWindowSize,
        double minDifference = DefaultMinDifference,
        int minCpGCount = DefaultMinCpGCount)
    {
        ArgumentNullException.ThrowIfNull(sample1);
        ArgumentNullException.ThrowIfNull(sample2);

        return FindDMRsIterator(sample1, sample2, windowSize, minDifference, minCpGCount);
    }

    private static IEnumerable<DifferentiallyMethylatedRegion> FindDMRsIterator(
        IEnumerable<MethylationSite> sample1,
        IEnumerable<MethylationSite> sample2,
        int windowSize,
        double minDifference,
        int minCpGCount)
    {
        var sites1 = new Dictionary<int, MethylationSite>();
        foreach (var s in sample1)
            sites1[s.Position] = s;

        var sites2 = new Dictionary<int, MethylationSite>();
        foreach (var s in sample2)
            sites2[s.Position] = s;

        var allPositions = sites1.Keys.Union(sites2.Keys).OrderBy(p => p).ToList();
        if (allPositions.Count == 0)
            yield break;

        int start = allPositions[0];
        var window = new List<int>();

        foreach (var pos in allPositions)
        {
            // methylKit tiling: a window spans [start, start+windowSize). A position
            // at or beyond windowSize from the window start opens a new window.
            if (pos - start >= windowSize)
            {
                if (TryBuildRegion(window, sites1, sites2, start, minDifference, minCpGCount, out var dmr))
                    yield return dmr;

                start = pos;
                window.Clear();
            }

            window.Add(pos);
        }

        if (TryBuildRegion(window, sites1, sites2, start, minDifference, minCpGCount, out var lastDmr))
            yield return lastDmr;
    }

    private static bool TryBuildRegion(
        List<int> positions,
        IReadOnlyDictionary<int, MethylationSite> sites1,
        IReadOnlyDictionary<int, MethylationSite> sites2,
        int start,
        double minDifference,
        int minCpGCount,
        out DifferentiallyMethylatedRegion region)
    {
        region = default;

        if (positions.Count < minCpGCount)
            return false;

        double sumDiff = 0;
        // Pooled 2x2 contingency table for the window's Fisher's exact test:
        //              methylated      unmethylated
        //   sample1    numC1           numT1
        //   sample2    numC2           numT2
        long numC1 = 0, numT1 = 0, numC2 = 0, numT2 = 0;

        foreach (var pos in positions)
        {
            double level1 = sites1.TryGetValue(pos, out var s1) ? s1.MethylationLevel : 0;
            double level2 = sites2.TryGetValue(pos, out var s2) ? s2.MethylationLevel : 0;
            sumDiff += level2 - level1;

            // Reconstruct integer C/T read counts from fractional level x coverage.
            // methylKit operates on numCs/numTs directly (C/(C+T)); MethylationSite
            // stores a fraction + coverage, so counts are recovered by rounding.
            if (sites1.TryGetValue(pos, out var c1) && c1.Coverage > 0)
            {
                long meth = (long)Math.Round(c1.MethylationLevel * c1.Coverage);
                numC1 += meth;
                numT1 += c1.Coverage - meth;
            }

            if (sites2.TryGetValue(pos, out var c2) && c2.Coverage > 0)
            {
                long meth = (long)Math.Round(c2.MethylationLevel * c2.Coverage);
                numC2 += meth;
                numT2 += c2.Coverage - meth;
            }
        }

        double meanDiff = sumDiff / positions.Count;

        // methylKit getMethylDiff cutoff is STRICT: |meth.diff| > difference.
        if (Math.Abs(meanDiff) <= minDifference)
            return false;

        region = new DifferentiallyMethylatedRegion(
            Start: start,
            End: positions[^1],
            MeanDifference: meanDiff,
            PValue: FisherExactTwoSided(numC1, numT1, numC2, numT2),
            CpGCount: positions.Count,
            // hyper = treatment higher than control; hypo = lower (Akalin et al. 2012).
            Annotation: meanDiff > 0 ? "Hypermethylated" : "Hypomethylated");

        return true;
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
    /// </summary>
    /// <remarks>Fisher's exact test, hypergeometric form (Fisher 1922, 1935).</remarks>
    public static double FisherExactProbability(long a, long b, long c, long d)
    {
        if (a < 0 || b < 0 || c < 0 || d < 0)
            throw new ArgumentOutOfRangeException(nameof(a), "Contingency-table cells must be non-negative.");

        long n = a + b + c + d;
        if (n == 0)
            return 1.0;

        // Compute in log space to avoid factorial overflow, then exponentiate.
        double logP = LogFactorial(a + b) + LogFactorial(c + d)
                    + LogFactorial(a + c) + LogFactorial(b + d)
                    - LogFactorial(a) - LogFactorial(b)
                    - LogFactorial(c) - LogFactorial(d) - LogFactorial(n);

        return Math.Exp(logP);
    }

    /// <summary>
    /// Two-sided Fisher's exact test p-value for a 2×2 table: the sum of the
    /// probabilities of every table with the same margins whose hypergeometric
    /// probability is ≤ that of the observed table (Fisher's exact test, two-sided rule).
    /// </summary>
    private static double FisherExactTwoSided(long a, long b, long c, long d)
    {
        long n = a + b + c + d;
        if (n == 0)
            return 1.0;

        long row1 = a + b;          // sample1 total reads
        long colMeth = a + c;       // total methylated reads
        // Degenerate margins (a row or column total is 0) admit only one table → p = 1.
        if (row1 == 0 || (c + d) == 0 || colMeth == 0 || (b + d) == 0)
            return 1.0;

        double pObserved = FisherExactProbability(a, b, c, d);

        // Enumerate all tables sharing the fixed margins by varying the top-left cell x.
        // Constraints: x in [max(0, colMeth - (c+d)), min(row1, colMeth)].
        long xMin = Math.Max(0, colMeth - (c + d));
        long xMax = Math.Min(row1, colMeth);

        // Numerical tolerance so a table tied with the observed one is included.
        const double Tolerance = 1e-7;

        double pValue = 0;
        for (long x = xMin; x <= xMax; x++)
        {
            long xa = x;
            long xb = row1 - x;
            long xc = colMeth - x;
            long xd = (c + d) - (colMeth - x);

            double p = FisherExactProbability(xa, xb, xc, xd);
            if (p <= pObserved * (1 + Tolerance))
                pValue += p;
        }

        return Math.Min(1.0, pValue);
    }

    private static double LogFactorial(long k)
    {
        // log(k!) = lgamma(k+1). Math has no Lgamma; use the standard series via
        // sum of logs for the modest counts arising from read coverage.
        if (k < 2)
            return 0.0;

        double sum = 0;
        for (long i = 2; i <= k; i++)
            sum += Math.Log(i);

        return sum;
    }

    #endregion

    #region Histone Modification Analysis

    // ChromHMM models each chromatin mark as present/absent (binarized) before
    // assigning a state (Ernst & Kellis 2012, Nat Methods 9:215-216; ChromHMM
    // BinarizeBed/BinarizeBam). A mark is "present" when its (normalized [0,1])
    // enrichment signal meets the presence call. The exact numeric call is not
    // fixed by the sources; 0.5 is the default midpoint for a normalized signal.
    private const double DefaultMarkPresenceThreshold = 0.5;

    /// <summary>
    /// Predicts the chromatin state at a locus from six histone-modification signals,
    /// using the canonical Roadmap Epigenomics mark-combination signatures.
    /// </summary>
    /// <remarks>
    /// Each mark is binarized to present/absent at <paramref name="presenceThreshold"/>
    /// (ChromHMM binary model; Ernst &amp; Kellis 2012). The state is then assigned from the
    /// present-mark set per the Roadmap 15/18-state definitions:
    /// H3K4me3→active promoter (TssA; Liang 2004); H3K4me1+H3K27ac→active enhancer
    /// (active Enh; Creyghton 2010); H3K4me1 alone→weak/poised enhancer (Enh;
    /// Rada-Iglesias 2018); H3K36me3→transcribed (Tx); H3K27me3→Polycomb-repressed
    /// (ReprPC; Ferrari 2014); H3K9me3→heterochromatin (Het; Nicetto 2019);
    /// H3K4me3+H3K27me3→bivalent promoter (TssBiv); H3K4me1+H3K27me3→bivalent enhancer
    /// (EnhBiv); no mark present→quiescent/low (Quies). Active promoter signature takes
    /// precedence over the enhancer signature when both occur (TSS ranks above Enh).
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
    /// <returns>The predicted <see cref="ChromatinState"/>.</returns>
    public static ChromatinState PredictChromatinState(
        double h3k4me3,
        double h3k4me1,
        double h3k27ac,
        double h3k36me3,
        double h3k27me3,
        double h3k9me3,
        double presenceThreshold = DefaultMarkPresenceThreshold)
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
    /// Annotates genomic regions with the chromatin state implied by their single
    /// histone mark, labelling each region by that mark's canonical Roadmap state.
    /// </summary>
    /// <remarks>
    /// A region is labelled by the present-mark rule: a mark below
    /// <paramref name="presenceThreshold"/> yields <see cref="ChromatinState.LowSignal"/>;
    /// otherwise the mark maps to its canonical state per the Roadmap definitions
    /// (see <see cref="PredictChromatinState"/>). H3K27ac is an active-enhancer mark
    /// (Creyghton 2010); H3K9 acetylation is linked to transcriptional activation
    /// (Wang et al. 2008, Nat Genet 40:897-903).
    /// </remarks>
    public static IEnumerable<HistoneModification> AnnotateHistoneModifications(
        IEnumerable<(int Start, int End, string Mark, double Signal)> modifications,
        double presenceThreshold = DefaultMarkPresenceThreshold)
    {
        foreach (var (start, end, mark, signal) in modifications)
        {
            var state = InferStateFromMark(mark, signal, presenceThreshold);

            yield return new HistoneModification(
                Start: start,
                End: end,
                Mark: mark,
                Signal: signal,
                PredictedState: state);
        }
    }

    private static ChromatinState InferStateFromMark(string mark, double signal, double presenceThreshold)
    {
        // Mark not present (below the ChromHMM-style binarization call) → no enrichment.
        if (signal < presenceThreshold)
            return ChromatinState.LowSignal;

        // Single-mark Roadmap signature mapping (Roadmap Epigenomics 15/18-state models).
        return mark.ToUpperInvariant() switch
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
    /// Identifies accessible chromatin regions (ATAC-seq like analysis).
    /// </summary>
    public static IEnumerable<AccessibilityRegion> FindAccessibleRegions(
        IEnumerable<(int Position, double Signal)> accessibilitySignal,
        double threshold = 0.5,
        int minWidth = 100,
        int maxGap = 50)
    {
        var signalList = accessibilitySignal.OrderBy(s => s.Position).ToList();

        if (signalList.Count == 0)
            yield break;

        int? regionStart = null;
        int lastPosition = 0;
        double maxSignal = 0;

        foreach (var (pos, signal) in signalList)
        {
            if (signal >= threshold)
            {
                if (regionStart == null)
                {
                    regionStart = pos;
                    maxSignal = signal;
                }
                else if (pos - lastPosition > maxGap)
                {
                    // End previous region, start new one
                    if (lastPosition - regionStart.Value >= minWidth)
                    {
                        yield return new AccessibilityRegion(
                            Start: regionStart.Value,
                            End: lastPosition,
                            AccessibilityScore: maxSignal,
                            PeakType: ClassifyPeakType(maxSignal),
                            NearbyGenes: new List<string>());
                    }
                    regionStart = pos;
                    maxSignal = signal;
                }
                else
                {
                    maxSignal = Math.Max(maxSignal, signal);
                }

                lastPosition = pos;
            }
            else if (regionStart != null && pos - lastPosition > maxGap)
            {
                if (lastPosition - regionStart.Value >= minWidth)
                {
                    yield return new AccessibilityRegion(
                        Start: regionStart.Value,
                        End: lastPosition,
                        AccessibilityScore: maxSignal,
                        PeakType: ClassifyPeakType(maxSignal),
                        NearbyGenes: new List<string>());
                }
                regionStart = null;
                maxSignal = 0;
            }
        }

        // Handle final region
        if (regionStart != null && lastPosition - regionStart.Value >= minWidth)
        {
            yield return new AccessibilityRegion(
                Start: regionStart.Value,
                End: lastPosition,
                AccessibilityScore: maxSignal,
                PeakType: ClassifyPeakType(maxSignal),
                NearbyGenes: new List<string>());
        }
    }

    // Descriptive strength labels for an accessibility peak's normalized [0,1] score.
    // These cutoffs set only the cosmetic PeakType label; they do not affect which
    // regions are detected or returned (that is governed by the caller's threshold).
    private const double StrongPeakScoreCutoff = 0.8;
    private const double ModeratePeakScoreCutoff = 0.5;

    private static string ClassifyPeakType(double score)
    {
        return score switch
        {
            > StrongPeakScoreCutoff => "Strong",
            > ModeratePeakScoreCutoff => "Moderate",
            _ => "Weak"
        };
    }

    #endregion

    #region Imprinting Analysis

    /// <summary>
    /// Predicts imprinted genes based on allele-specific methylation.
    /// </summary>
    public static IEnumerable<ImprintedGene> PredictImprintedGenes(
        IEnumerable<(string GeneId, int Start, int End, double MaternalMethylation, double PaternalMethylation)> genes,
        double minDifference = 0.4)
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

    #endregion

    #region DNA Methylation Age (Epigenetic Clock)

    // Adult-age constant of the Horvath (2013) calibration function F. The relationship
    // between chronological age and DNAm is logarithmic up to this age and linear after.
    // Source: Horvath S (2013), Genome Biology 14:R115, "A transformed version of age"
    // (Additional file 2); reference implementations use adult.age = 20.
    private const double HorvathAdultAge = 20.0;

    /// <summary>
    /// Estimates DNA methylation (epigenetic) age from methylation β-values using the
    /// <b>published Horvath (2013) 353-CpG multi-tissue clock</b> embedded in this library.
    /// </summary>
    /// <remarks>
    /// Computes DNAmAge = anti.trafo(<see cref="HorvathMultiTissueIntercept"/> + Σ coef_i · β_i)
    /// over the clock CpGs present in <paramref name="methylationAtClockCpGs"/>, using the
    /// built-in <see cref="HorvathMultiTissueCoefficients"/> table (intercept 0.695507258 and the
    /// 353 <c>CoefficientTraining</c> weights from Additional file 3 of the paper). CpGs absent
    /// from the supplied map contribute nothing to the sum, exactly as in the reference R code
    /// where the clock vector is multiplied only by the methylation matrix columns provided
    /// (Horvath 2013, StepwiseAnalysis.R). The inverse calibration F⁻¹ is
    /// <see cref="HorvathAntiTransform"/> with adult.age = 20.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <returns>Estimated DNAm age in years from the built-in Horvath multi-tissue clock.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> is null.</exception>
    public static double CalculateEpigeneticAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs)
    {
        return CalculateEpigeneticAge(
            methylationAtClockCpGs,
            HorvathMultiTissueCoefficientsTable,
            HorvathMultiTissueIntercept);
    }

    /// <summary>
    /// Estimates DNA methylation (epigenetic) age from methylation values at clock CpGs using a
    /// caller-supplied linear predictor (generalised Horvath-style epigenetic clock).
    /// </summary>
    /// <remarks>
    /// Computes the linear predictor Y = intercept + Σ(coefficient_i · β_i) over the CpGs present in
    /// both <paramref name="methylationAtClockCpGs"/> and <paramref name="coefficients"/>, then maps it
    /// to age with the Horvath (2013) inverse calibration F⁻¹ (<see cref="HorvathAntiTransform"/>).
    /// Clock coefficients (e.g. the 353-CpG Horvath set) are large published tables and are NOT bundled;
    /// the caller MUST supply the coefficient table and intercept for the clock they intend to use.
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
        ArgumentNullException.ThrowIfNull(methylationAtClockCpGs);
        ArgumentNullException.ThrowIfNull(coefficients);
        if (coefficients.Count == 0)
            throw new ArgumentException("Clock coefficient table cannot be empty.", nameof(coefficients));

        // Linear predictor: Y = intercept + Σ coef_i · β_i over the clock CpGs.
        // Source: Horvath (2013) reference R code — predictedAge = anti.trafo(
        //   CoefficientTraining[1] + datMethClock %*% CoefficientTraining[-1]).
        double linearPredictor = intercept;

        foreach (var (cpg, methylation) in methylationAtClockCpGs)
        {
            if (coefficients.TryGetValue(cpg, out double coef))
            {
                linearPredictor += coef * methylation;
            }
        }

        return HorvathAntiTransform(linearPredictor);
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
    /// over the clock CpGs present in <paramref name="methylationAtClockCpGs"/>, using the built-in
    /// <see cref="HorvathSkinBloodCoefficients"/> table (intercept -0.447119319 and the 391 weights
    /// from Supplementary Dataset 2 of the paper). The skin &amp; blood clock uses the SAME inverse
    /// calibration F⁻¹ as the 2013 multi-tissue clock (<see cref="HorvathAntiTransform"/>, adult.age = 20).
    /// CpGs absent from the supplied map contribute nothing to the sum.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <returns>Estimated DNAm age in years from the built-in Horvath skin &amp; blood clock.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> is null.</exception>
    public static double CalculateSkinBloodAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs)
    {
        return CalculateEpigeneticAge(
            methylationAtClockCpGs,
            HorvathSkinBloodCoefficientsTable,
            HorvathSkinBloodIntercept);
    }

    /// <summary>
    /// Estimates DNAm PhenoAge from methylation β-values using the <b>published Levine (2018)
    /// 513-CpG PhenoAge clock</b> embedded in this library.
    /// </summary>
    /// <remarks>
    /// Computes DNAm PhenoAge = <see cref="PhenoAgeIntercept"/> + Σ weight_i · β_i over the clock CpGs
    /// present in <paramref name="methylationAtClockCpGs"/>, using the built-in
    /// <see cref="PhenoAgeCoefficients"/> table (intercept 60.664 and the 513 weights from
    /// Supplementary Dataset 2). Unlike the Horvath clocks, PhenoAge applies <b>no</b> log/anti-log
    /// transform — the linear predictor is already in years (Levine et al. 2018, Methods). CpGs absent
    /// from the supplied map contribute nothing to the sum.
    /// </remarks>
    /// <param name="methylationAtClockCpGs">Methylation β-values keyed by CpG identifier (0..1).</param>
    /// <returns>Estimated DNAm PhenoAge in years from the built-in Levine PhenoAge clock.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="methylationAtClockCpGs"/> is null.</exception>
    public static double CalculatePhenoAge(
        IReadOnlyDictionary<string, double> methylationAtClockCpGs)
    {
        return CalculatePhenoAge(
            methylationAtClockCpGs,
            PhenoAgeCoefficientsTable,
            PhenoAgeIntercept);
    }

    /// <summary>
    /// Estimates DNAm PhenoAge from methylation values at clock CpGs using a caller-supplied linear
    /// predictor with <b>no</b> inverse transform (PhenoAge-style clock).
    /// </summary>
    /// <remarks>
    /// Computes age = <paramref name="intercept"/> + Σ(coefficient_i · β_i) over the CpGs present in
    /// both <paramref name="methylationAtClockCpGs"/> and <paramref name="coefficients"/>, and returns it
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
        ArgumentNullException.ThrowIfNull(methylationAtClockCpGs);
        ArgumentNullException.ThrowIfNull(coefficients);
        if (coefficients.Count == 0)
            throw new ArgumentException("Clock coefficient table cannot be empty.", nameof(coefficients));

        // Linear predictor in years (no transform): age = intercept + Σ weight_i · β_i.
        // Source: Levine et al. (2018) — "DNAm PhenoAge = intercept + CpG1×β1 + … CpG513×β513".
        double age = intercept;

        foreach (var (cpg, methylation) in methylationAtClockCpGs)
        {
            if (coefficients.TryGetValue(cpg, out double coef))
            {
                age += coef * methylation;
            }
        }

        return age;
    }

    #endregion
}
