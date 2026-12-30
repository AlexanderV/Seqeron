using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

/// <summary>Expected-CpG model of the CpG observed/expected ratio.</summary>
public enum CpGExpectedModel
{
    /// <summary>Gardiner-Garden &amp; Frommer (1987): expected CpG = C · G / N, so O/E = CpG · N / (C · G).</summary>
    GardinerGardenFrommer,

    /// <summary>
    /// Saxonov, Berg &amp; Brutlag (2006, PNAS 103:1412): expected CpG fraction = (GC content / 2)², so
    /// O/E = 4 · CpG · N / (C + G)².
    /// </summary>
    Saxonov,
}

/// <summary>
/// Criteria of a CpG-island search (the Takai &amp; Jones 2002 window search of
/// <see cref="EpigeneticsAnalyzer.FindCpGIslands(string,CpGIslandCriteria)"/>), with the published presets.
/// </summary>
/// <param name="MinLength">Minimum island length (bp).</param>
/// <param name="MinGc">Minimum GC fraction.</param>
/// <param name="MinCpGRatio">Minimum CpG observed/expected ratio.</param>
/// <param name="JoinGap">Islands separated by fewer than this many bp are joined (0 disables).</param>
/// <param name="WindowLength">Search window; null = min(MinLength, 200).</param>
/// <param name="MinWindowCpGCount">Minimum CpG count in every qualifying window (0 = off).</param>
/// <param name="ExpectedModel">Expected-CpG model of the O/E criterion.</param>
public sealed record CpGIslandCriteria(
    int MinLength = 200,
    double MinGc = 0.5,
    double MinCpGRatio = 0.6,
    int JoinGap = EpigeneticsAnalyzer.TakaiJonesJoinGap,
    int? WindowLength = null,
    int MinWindowCpGCount = 0,
    CpGExpectedModel ExpectedModel = CpGExpectedModel.GardinerGardenFrommer)
{
    /// <summary>
    /// Gardiner-Garden &amp; Frommer (1987, J Mol Biol 196:261): length ≥ 200 bp, GC ≥ 50 %, O/E ≥ 0.6 with the
    /// G-G&amp;F expected value.
    /// </summary>
    public static CpGIslandCriteria GardinerGardenFrommer1987 { get; } = new();

    /// <summary>
    /// The stricter definition of Takai &amp; Jones (2002, PNAS 99:3740): length ≥ 500 bp, GC ≥ 55 %, O/E ≥ 0.65
    /// (G-G&amp;F expected value, thresholds applied at every step of the search, length filter last — the TaJoCGI
    /// convention). Add <see cref="MinWindowCpGCount"/> = 7 (<c>with { MinWindowCpGCount = 7 }</c>) for the paper's
    /// extra "at least seven CpGs in these 200 bp" condition.
    /// </summary>
    public static CpGIslandCriteria TakaiJones2002 { get; } = new(MinLength: 500, MinGc: 0.55, MinCpGRatio: 0.65);

    /// <summary>
    /// <see cref="TakaiJones2002"/> thresholds with the Saxonov et al. (2006) expected value, as in the
    /// independent TaJoCGI implementation (<c>obsExp = (CpG/n) / (gc/2)²</c>, formula cited from
    /// 10.1073/pnas.0510310103).
    /// </summary>
    public static CpGIslandCriteria TakaiJones2002Saxonov { get; } = TakaiJones2002 with { ExpectedModel = CpGExpectedModel.Saxonov };
}

public static partial class EpigeneticsAnalyzer
{
    #region CpG island variants (criteria presets, EMBOSS newcpgreport/cpgplot, UCSC cpgIslandExt)

    /// <summary>
    /// <see cref="FindCpGIslands(string,int,double,double,int,int?,int,CpGExpectedModel)"/> with a named
    /// <see cref="CpGIslandCriteria"/> (e.g. <see cref="CpGIslandCriteria.TakaiJones2002"/>).
    /// </summary>
    public static IEnumerable<(int Start, int End, double GcContent, double CpGRatio)> FindCpGIslands(
        string sequence, CpGIslandCriteria criteria)
    {
        ArgumentNullException.ThrowIfNull(criteria);
        return FindCpGIslands(
            sequence, criteria.MinLength, criteria.MinGc, criteria.MinCpGRatio, criteria.JoinGap,
            criteria.WindowLength, criteria.MinWindowCpGCount, criteria.ExpectedModel);
    }

    /// <summary>Default window (bases) of EMBOSS <c>newcpgreport</c> / <c>cpgplot</c>.</summary>
    public const int EmbossCpGWindow = 100;

    /// <summary>Number of consecutive window positions averaged by EMBOSS <c>newcpgreport</c> (hard-coded <c>avwindow</c>).</summary>
    private const int EmbossAveragingWindows = 10;

    /// <summary>
    /// CpG islands exactly as reported by EMBOSS <c>newcpgreport</c> (6.6.0; <c>cpgplot</c> uses the same core
    /// with shift 1): the Gardiner-Garden &amp; Frommer criteria applied to a 100-base sliding window, averaged over
    /// 10 window positions.
    /// </summary>
    /// <remarks>
    /// <b>Algorithm</b> (EMBOSS <c>newcpgreport.c</c>, functions <c>findbases</c>, <c>countbases</c>, <c>identify</c>,
    /// <c>reportislands</c>; single-precision arithmetic as in the C source). For each window start
    /// <c>i = 0, shift, 2·shift, …</c> (<c>i ≤ len − window</c>), at the window centre <c>j = i + window/2</c>:
    /// <c>cx</c> = C count, <c>cy</c> = G count, <c>cxpy</c> = C followed by G where the G may be the first base
    /// <i>after</i> the window; <c>obsexp[j] = cxpy / (cx·cy / window)</c> (0 if the expected value is 0) and
    /// <c>pc[j] = 100·cx/window + 100·cy/window</c> (note: this is the G-G&amp;F window formula with the window width
    /// as N). Then for every <c>pos</c> in <c>[0, len − 10·shift)</c> step <c>shift</c> the sums of
    /// <c>obsexp</c> and <c>pc</c> over the <b>eleven</b> positions <c>pos … pos + 10·shift</c> are divided by
    /// <b>ten</b> (EMBOSS quirk, reproduced); a position is a hit when <c>avObsExp &gt; minObsExp</c> and
    /// <c>avPc &gt; minPercent</c> (strict). A run of hits of total length ≥ <paramref name="minLength"/> flags
    /// positions <c>first … pos − shift</c> (or <c>first … len − 1</c> when the run reaches the end). Islands are the
    /// maximal flagged runs. Positions outside the window-centre range keep the value 0, hence islands begin about
    /// half a window inside the sequence.
    /// <para>
    /// <b>Reported coordinates.</b> <c>Start</c>/<c>End</c> are the 0-based half-open equivalent of the
    /// 1-based inclusive <c>FT   CpG island       a..b</c> lines of the EMBOSS report. EMBOSS reports a trailing
    /// island (still open at the end of the sequence) as ending at <c>len − 1</c>, i.e. without the last base;
    /// this is reproduced (<c>End = len − 1</c>). The GC fraction and O/E returned here are computed over
    /// the reported region with the library's standard G-G&amp;F formula (<see cref="CalculateCpGObservedExpected(string)"/>);
    /// the <c>/Percent CG</c> and <c>/ObsExp</c> lines of the EMBOSS report are computed over a region shifted by one
    /// base (the C code indexes the 0-based string with 1-based coordinates) and are not reproduced.
    /// </para>
    /// Case-insensitive; only <c>C</c> and <c>G</c> are counted (IUPAC ambiguity codes are not, as in EMBOSS
    /// <c>ajBaseAlphaToBin</c> subset test). Unlike <see cref="FindCpGIslands(string,int,double,double,int,int?,int,CpGExpectedModel)"/>
    /// this is not the Takai &amp; Jones search; the two differ by design (EMBOSS' own documentation: "average of 10 windows").
    /// </remarks>
    /// <param name="sequence">DNA sequence.</param>
    /// <param name="window">Window length (EMBOSS <c>-window</c>, default 100). Must be ≥ 1.</param>
    /// <param name="shift">Window step (EMBOSS <c>newcpgreport -shift</c>, default 1; <c>cpgplot</c> fixes it to 1 because "other values [are] broken"). Must be ≥ 1.</param>
    /// <param name="minLength">Minimum island length (EMBOSS <c>-minlen</c>, default 200).</param>
    /// <param name="minObsExp">Minimum averaged observed/expected (EMBOSS <c>-minoe</c>, default 0.6; strict &gt;, compared as float).</param>
    /// <param name="minPercent">Minimum averaged C+G percentage (EMBOSS <c>-minpc</c>, default 50; strict &gt;, compared as float).</param>
    /// <returns>Islands in sequence order.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="window"/> or <paramref name="shift"/> is &lt; 1.</exception>
    public static IReadOnlyList<(int Start, int End, double GcContent, double CpGRatio)> FindCpGIslandsEmboss(
        string sequence,
        int window = EmbossCpGWindow,
        int shift = 1,
        int minLength = 200,
        double minObsExp = 0.6,
        double minPercent = 50.0)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(window, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(shift, 1);
        ArgumentGuard.ThrowIfNotFinite(minObsExp);
        ArgumentGuard.ThrowIfNotFinite(minPercent);

        var result = new List<(int, int, double, double)>();
        if (string.IsNullOrEmpty(sequence))
            return result;

        string seq = SequenceCase.ToUpperAscii(sequence);
        int len = seq.Length;
        float minoe = (float)minObsExp;
        float minpc = (float)minPercent;

        // --- findbases / countbases (prefix sums replace the per-window recount) ---
        var pc = new int[len + 1];
        var pg = new int[len + 1];
        var pcg = new int[len + 1];   // C at k followed by G at k+1 (k+1 may be the base after the window)
        for (int k = 0; k < len; k++)
        {
            pc[k + 1] = pc[k] + (seq[k] == 'C' ? 1 : 0);
            pg[k + 1] = pg[k] + (seq[k] == 'G' ? 1 : 0);
            pcg[k + 1] = pcg[k] + (seq[k] == 'C' && k + 1 < len && seq[k + 1] == 'G' ? 1 : 0);
        }

        var obsexp = new float[len];
        var xypc = new float[len];
        float windowf = window;
        int offset = window / 2;
        for (int i = 0; i < len - window + 1; i += shift)
        {
            int j = i + offset;
            int cx = pc[i + window] - pc[i];
            int cy = pg[i + window] - pg[i];
            int cxpy = pcg[i + window] - pcg[i];
            float obs = cxpy;
            float expect = (float)((long)cx * cy) / windowf;
            if (expect != 0f)
                obsexp[j] = obs / expect;
            xypc[j] = ((float)cx / windowf) * 100.0f + ((float)cy / windowf) * 100.0f;
        }

        // --- identify: average over 10 windows, strict thresholds ---
        var thresh = new bool[len];
        int sumlen = 0, first = 0;
        for (int pos = 0; pos < len - EmbossAveragingWindows * shift; pos += shift)
        {
            float sumpc = 0f, sumobsexp = 0f;
            for (int i = pos; i <= pos + EmbossAveragingWindows * shift; ++i)
            {
                sumpc += xypc[i];
                sumobsexp += obsexp[i];
            }

            float avpc = sumpc / EmbossAveragingWindows;
            float avobsexp = sumobsexp / EmbossAveragingWindows;

            if (avobsexp > minoe && avpc > minpc)
            {
                if (sumlen == 0)
                    first = pos;
                sumlen += shift;
            }
            else
            {
                if (sumlen >= minLength)
                    for (int i = first; i <= pos - shift; ++i)
                        thresh[i] = true;
                sumlen = 0;
            }
        }

        if (sumlen >= minLength)
            for (int i = first; i < len; ++i)
                thresh[i] = true;

        // --- reportislands (0-based half-open view of the 1-based report) ---
        bool island = false;
        int startpos = 0;
        for (int i = 0; i < len; ++i)
        {
            if (island)
            {
                island = thresh[i];
                if (!island)
                    result.Add(IslandWithStats(seq, startpos, i));
            }
            else
            {
                island = thresh[i];
                if (island)
                    startpos = i;
            }
        }

        if (island)
            result.Add(IslandWithStats(seq, startpos, len - 1));   // EMBOSS reports "startpos+1 .. len-1"

        return result;

        static (int, int, double, double) IslandWithStats(string s, int start, int end)
        {
            string part = s.Substring(start, Math.Max(0, end - start));
            return (start, end, CalculateGcContent(part), CalculateCpGObservedExpected(part));
        }
    }

    /// <summary>Default running-score increment of a CpG in UCSC <c>cpg_lh</c> (<c>CPGSCORE</c>).</summary>
    public const int UcscCpGScore = 17;

    /// <summary>
    /// CpG islands of the UCSC Genome Browser <c>cpgIslandExt</c> track: the Larsen et al. (1992) running-score
    /// search of <c>cpg_lh</c> (Gos Micklem / LaDeana Hillier / Angie Hinrichs, UCSC kent source
    /// <c>src/utils/cpgIslandExt/cpg_lh.c</c>), ported statement by statement.
    /// </summary>
    /// <remarks>
    /// <b>Algorithm</b> (<c>findspans</c>/<c>getstats</c>). A running score <c>sc</c> is advanced along the sequence:
    /// at a <c>CG</c> start it increases by <paramref name="cpgScore"/> (17), anywhere else it decreases by
    /// <paramref name="penalty"/> (1), never below 0 (a CG that would end beyond the current span end does not
    /// count). When the score returns to 0 from a positive value (and at the end of the span), the stretch
    /// <c>[imn+1, imx+2)</c> — from the last position with score 0 up to the position of the maximum running score
    /// plus the C-G pair — is evaluated: it is an island if its length is &gt; <paramref name="minLength"/> (200),
    /// its GC fraction is &gt; <paramref name="minGc"/> (50 %) and its Gardiner-Garden &amp; Frommer O/E
    /// <c>CpG / (C·G / length)</c> (single precision, as in the C source) is &gt; <paramref name="minObsExp"/> (0.6).
    /// The search then recurses on the span from the end of that stretch to the current position. Overlapping
    /// reports do not occur because every recursion starts after the previous stretch. Output is sorted by start
    /// (the UCSC pipeline sorts the <c>cpg_lh</c> output with <c>sort -k1,1 -k2,2n</c>).
    /// <para>
    /// <c>Start</c>/<c>End</c> are the BED coordinates of the UCSC awk pipeline in the program's usage text
    /// (<c>start = $2 − 1</c>, <c>end = $3</c>): 0-based half-open <c>[imn+1, imx+2)</c>; the stretch starts and
    /// ends with a complete CG pair. GC fraction and O/E are those of the stretch (G-G&amp;F expected value).
    /// Input must be ACGTN: <c>cpg_lh</c>'s reader (<c>dna2textConv</c>) folds case of ACGTN and does not accept
    /// other letters; here every other character is treated as a base that is neither C nor G (like N).
    /// </para>
    /// </remarks>
    /// <param name="sequence">DNA sequence (case-insensitive).</param>
    /// <param name="minLength">Island length must exceed this (default 200).</param>
    /// <param name="minGc">GC fraction must exceed this (default 0.5).</param>
    /// <param name="minObsExp">Observed/expected must exceed this (default 0.6).</param>
    /// <param name="cpgScore">Score added by a CpG (default 17).</param>
    /// <param name="penalty">Score removed by any other position (default 1).</param>
    /// <returns>Islands sorted by start.</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="cpgScore"/> or <paramref name="penalty"/> is &lt; 1.</exception>
    public static IReadOnlyList<(int Start, int End, double GcContent, double CpGRatio)> FindCpGIslandsUcsc(
        string sequence,
        int minLength = 200,
        double minGc = 0.5,
        double minObsExp = 0.6,
        int cpgScore = UcscCpGScore,
        int penalty = 1)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(cpgScore, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(penalty, 1);
        ArgumentGuard.ThrowIfNotFinite(minGc);
        ArgumentGuard.ThrowIfNotFinite(minObsExp);

        var found = new List<(int Start, int End, double GcContent, double CpGRatio)>();
        if (string.IsNullOrEmpty(sequence))
            return found;

        string seq = SequenceCase.ToUpperAscii(sequence);
        UcscFindSpans(0, seq.Length, seq, minLength, minGc, minObsExp, cpgScore, penalty, found);
        found.Sort((a, b) => a.Start.CompareTo(b.Start));
        return found;
    }

    // Port of cpg_lh.c findspans(); indices as in the C source.
    private static void UcscFindSpans(
        int start, int end, string seq, int minLength, double minGc, double minObsExp, int cpgScore, int penalty,
        List<(int Start, int End, double GcContent, double CpGRatio)> found)
    {
        int sc = 0, imn = -1, imx = 0, mx = 0;
        int i = start;
        while (i < end)
        {
            int lsc = sc;
            sc += (end - 1 - i != 0 && seq[i] == 'C' && seq[i + 1] == 'G') ? cpgScore : -penalty;
            sc = sc < 0 ? 0 : sc;
            if (sc == 0 && lsc != 0)
            {
                UcscEvaluate(imn, imx, seq, minLength, minGc, minObsExp, found);
                UcscFindSpans(imx + 2, i, seq, minLength, minGc, minObsExp, cpgScore, penalty, found);
                sc = imn = imx = mx = 0;
            }

            imx = sc > mx ? i : imx;
            mx = sc > mx ? sc : mx;
            imn = sc == 0 ? i : imn;
            ++i;
        }

        if (sc != 0)
        {
            UcscEvaluate(imn, imx, seq, minLength, minGc, minObsExp, found);
            UcscFindSpans(imx + 2, end, seq, minLength, minGc, minObsExp, cpgScore, penalty, found);
        }
    }

    // Port of the evaluation in findspans() + getstats(): stretch [imn+1, imx+2).
    private static void UcscEvaluate(
        int imn, int imx, string seq, int minLength, double minGc, double minObsExp,
        List<(int Start, int End, double GcContent, double CpGRatio)> found)
    {
        int from = imn + 1, to = imx + 2;
        if (from < 0 || to > seq.Length || from >= to)
            return;

        int ncpg = 0, ng = 0, nc = 0;
        for (int k = from; k < to; ++k)
        {
            if (to - 1 - k != 0 && seq[k] == 'C' && seq[k + 1] == 'G') ++ncpg;
            if (seq[k] == 'G') ++ng;
            if (seq[k] == 'C') ++nc;
        }

        int ngc = ng + nc;
        int winlen = imx + 1 - imn;
        if ((imx + 2) - (imn + 2) > minLength - 1 && ngc * 100.0 / winlen > minGc * 100.0)
        {
            float expect = ((float)nc * (float)ng) / (float)winlen;
            float obsToExp = (float)ncpg / expect;
            if (obsToExp > minObsExp)
                found.Add((from, to, (double)ngc / winlen, (double)ncpg * winlen / ((double)nc * ng)));
        }
    }

    #endregion
}
