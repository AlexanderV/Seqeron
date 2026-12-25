using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

public static partial class MiRnaAnalyzer
{
    // Provenance, authors, checksums, licence status and removal path of the algorithm text, the window and the test rows:
    // docs/THIRD_PARTY_DATA.md section 6 (Roden et al. 2017 Genome Res 27:374; Auyeung et al. 2013 Cell 152:844). Seqeron claims no authorship.
    #region HairpIndex (Roden et al. 2017) — hairpin/stem-base detection, apical UGU/UGUG, basal UG, CNNC (MIRNA-CLEAVAGE-001 / F62)

    /// <summary>
    /// The seven tuning constants of the HairpIndex MATLAB pipeline (Roden et al. 2017, Genome Res 27:374,
    /// PMC5340965, Supplemental Material "Part 2: HairpIndex MiRNA Analyzer"). The defaults are the values
    /// the authors fixed "after evaluating multiple possible choices against a manually-curated set of 211
    /// human miRNAs" (<c>lrg_bub=5, cmbnd_bub=5, dtt=30, minLength=15, super_bub=12, close_dist=6,
    /// cactus_break=2</c>).
    /// </summary>
    /// <param name="LargeBubble">Bulge of at least this many unpaired bases on ONE side of the stem (<c>lrg_bub</c>) becomes single-stranded.</param>
    /// <param name="CombinedBubble">Bulge of at least this many unpaired bases on both sides combined (<c>cmbnd_bub</c>) becomes single-stranded.</param>
    /// <param name="DistanceToTop">Bulges closer than this many pairs to the apical loop are ignored unless they reach <paramref name="SuperBubble"/> (<c>dtt</c>).</param>
    /// <param name="MinStemLength">Minimum stem length (nt, the shorter arm) for a hairpin to be retained (<c>minLength</c>).</param>
    /// <param name="SuperBubble">Combined bulge size that is acted on regardless of its position (<c>super_bub</c>).</param>
    /// <param name="CloseDistance">Maximum number of non-G:U pairs between the apical loop and a bulge that may be broken (<c>close_dist</c>).</param>
    /// <param name="CactusBreak">A side-branch stem of at most this many pairs is dissolved (<c>cactus_break</c>).</param>
    public sealed record HairpIndexParameters(
        int LargeBubble = 5,
        int CombinedBubble = 5,
        int DistanceToTop = 30,
        int MinStemLength = 15,
        int SuperBubble = 12,
        int CloseDistance = 6,
        int CactusBreak = 2);

    /// <summary>
    /// One hairpin found by <see cref="AnalyzeHairpIndex"/>. All indices are 0-based into the analysed
    /// sequence (the MATLAB code is 1-based; the conversion is the only difference).
    /// </summary>
    /// <param name="ApicalLoopStart">5' base of the apical pair = the last paired base before the apical loop (<c>tll</c>; "loopIndexes" first value of Table S1). The apical UGU/UGUG motifs start here.</param>
    /// <param name="ApicalLoopEnd">3' base of the apical pair (<c>tlr</c>).</param>
    /// <param name="Stem5Length">Length (nt, paired and unpaired) of the 5' side of the stem, from the apical pair down to the stem base (<c>left_stem_length</c>).</param>
    /// <param name="Stem3Length">Length of the 3' side of the stem (<c>right_stem_length</c>).</param>
    /// <param name="BasalJunction5">5' base of the basal-most pair of the stem (<c>lBOT</c>): the 5' side of the HairpIndex basal junction.</param>
    /// <param name="BasalJunction3">3' partner of <paramref name="BasalJunction5"/> (<c>rBOT</c>).</param>
    /// <param name="HasApicalUgug">True iff U-G-U-G starts at <see cref="ApicalLoopStart"/> (Roden 2017: "apical UGUG ... right after the 5' paired stem sequence in the apical loop").</param>
    /// <param name="HasApicalUgu">True iff U-G-U starts at <see cref="ApicalLoopStart"/> (apical UGU).</param>
    /// <param name="BasalUgStart">0-based index of the U of a basal UG (U unpaired immediately 5' of <see cref="BasalJunction5"/>, G = the paired base <see cref="BasalJunction5"/>), or -1.</param>
    /// <param name="CnncDistances">Distances (nt) from <see cref="BasalJunction3"/> to the first C of every CNNC starting 3..12 nt 3' of the stem base (Roden's definition, "number of bases from the first non-stem-base to the first C of CNNC").</param>
    public sealed record HairpIndexHairpin(
        int ApicalLoopStart,
        int ApicalLoopEnd,
        int Stem5Length,
        int Stem3Length,
        int BasalJunction5,
        int BasalJunction3,
        bool HasApicalUgug,
        bool HasApicalUgu,
        int BasalUgStart,
        IReadOnlyList<int> CnncDistances)
    {
        /// <summary>Number of unpaired bases in the apical loop (<c>loopSizes</c>).</summary>
        public int LoopSize => ApicalLoopEnd - ApicalLoopStart - 1;

        /// <summary>HairpIndex stem length = the shorter of the two arms (<c>stemLengths</c> / <c>likelyStemLength</c>).</summary>
        public int StemLength => Math.Min(Stem5Length, Stem3Length);

        /// <summary>True iff a basal UG is present at the stem base.</summary>
        public bool HasBasalUg => BasalUgStart >= 0;
    }

    /// <summary>
    /// Finds the hairpins of a folded RNA with the HairpIndex algorithm of Roden et al. (2017) and annotates
    /// each with its stem base (the ssRNA–dsRNA "basal junction"), apical UGU/UGUG, basal UG and CNNC.
    /// This is a literal port of the authors' MATLAB code (Supplemental Material, Parts 2 and 3; verified
    /// against their Supplemental Table S1, see <c>docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md</c>):
    /// <list type="number">
    /// <item>apical loops = unpaired runs closed by a pair; the stem is walked down from the apical pair one base
    /// at a time until the basal end: an extended unpaired region (large bulge, <see cref="HairpIndexParameters.LargeBubble"/> /
    /// <see cref="HairpIndexParameters.CombinedBubble"/> / <see cref="HairpIndexParameters.SuperBubble"/>), a stable side branch, a
    /// base-pair-free junction between two stems, or the sequence end;</item>
    /// <item>before that, unstable pairs are forced open (an isolated base pair flanked by at least 3 unpaired
    /// bases; an isolated two-pair stack with a G:U flanked by 2 unpaired bases each side; short side branches of
    /// at most <see cref="HairpIndexParameters.CactusBreak"/> pairs), as proposed by Zhang and Zeng 2010;</item>
    /// <item>the stem length is the shorter arm; hairpins shorter than <see cref="HairpIndexParameters.MinStemLength"/> are dropped;</item>
    /// <item>apical UGUG / UGU must START at the 5' base of the apical pair; the basal UG is a U just 5' of the stem
    /// base that is unpaired followed by the paired G of the stem base; CNNC is searched 3..12 nt 3' of the stem base.</item>
    /// </list>
    /// The motif definitions are those of HairpIndex (a structural, fold-based annotation); the position-based
    /// Auyeung 2013 window relative to the Drosha cut is <see cref="FindApicalUguGugMotifs"/>.
    /// Folding: the supplied <paramref name="dotBracket"/> (RNAfold-style, only <c>(</c>, <c>)</c>, <c>.</c>) or,
    /// by default, the canonical MFE structure (Turner 2004, <see cref="RnaSecondaryStructure.CalculateMfeStructure(string, bool)"/>);
    /// the authors used the RNAfold 2.1.9 MFE structure of the miRBase hairpin with 30 nt genomic flanks.
    /// </summary>
    /// <param name="sequence">RNA or DNA (T read as U; case-insensitive); at least 8 nt (shorter input has no hairpin).</param>
    /// <param name="dotBracket">Optional structure, balanced, same length, only <c>().</c>; default = canonical MFE fold.</param>
    /// <param name="parameters">HairpIndex constants; default = the published values. All must be ≥ 1 except
    /// <see cref="HairpIndexParameters.CactusBreak"/> which may be 0.</param>
    /// <returns>The retained hairpins 5'→3' in the order the apical loops occur (possibly empty). Loops whose stem base
    /// cannot be resolved to a base pair (an inconsistent state in which the MATLAB code errors) are omitted.</returns>
    /// <exception cref="ArgumentException">The structure has the wrong length, is unbalanced or contains characters other than <c>().</c>; or a parameter is out of range.</exception>
    public static IReadOnlyList<HairpIndexHairpin> AnalyzeHairpIndex(
        string sequence, string? dotBracket = null, HairpIndexParameters? parameters = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var p = parameters ?? new HairpIndexParameters();
        if (p.LargeBubble < 1 || p.CombinedBubble < 1 || p.DistanceToTop < 1 || p.MinStemLength < 1 ||
            p.SuperBubble < 1 || p.CloseDistance < 1 || p.CactusBreak < 0)
            throw new ArgumentException("HairpIndex parameters must be >= 1 (CactusBreak >= 0).", nameof(parameters));
        if (sequence.Length == 0)
            return [];

        string upper = SequenceCase.ToUpperRna(sequence);
        if (dotBracket is not null &&
            (dotBracket.Length != upper.Length || !RnaSecondaryStructure.ValidateDotBracket(dotBracket) ||
             dotBracket.Any(c => c != '(' && c != ')' && c != '.')))
            throw new ArgumentException("Dot-bracket must be balanced, only '(' ')' '.', and as long as the sequence.", nameof(dotBracket));
        if (upper.Length < 8)
            return [];

        string fold = dotBracket ?? RnaSecondaryStructure.CalculateMfeStructure(upper).DotBracket;
        return HairpIndexEngine.Run(fold, upper, p);
    }

    /// <summary>
    /// Literal port of the HairpIndex MATLAB functions <c>miR_chars</c> (Part 2) and
    /// <c>Hairpindex_sequence_characteristics_v_1_1</c> (Part 3). Arrays are 1-based (index 0 unused) exactly as
    /// in MATLAB so that every statement maps to the source line it came from; MATLAB growth-on-assignment
    /// (<c>x(k)=v</c> beyond the end zero-fills) is <see cref="SetAt"/>.
    /// </summary>
    private static class HairpIndexEngine
    {
        private sealed class Pass
        {
            public int Tlc;
            public List<int> Tll = [], Tlr = [];
            public List<(int L, int R)> StemL = [];
            public List<(int Bottom, int Top)> LeftStemInd = [], RightStemInd = [];
            public int Lbc, Rbc;
            public List<int> Lbl = [], Lbr = [], Rbl = [], Rbr = [];
            public int Ssc;
            public List<int> Ssl = [], Ssr = [];
            public List<(int L, int R)> Pairs = [], PairsGu = [];
            public List<(int L, int R, int Loop)> StemPairs = [];
            public List<int> AllLBot = [], AllRBot = [];
            public int[] ANew = [];
        }

        public static IReadOnlyList<HairpIndexHairpin> Run(string fold, string seq, HairpIndexParameters prm)
        {
            int n = fold.Length;
            var a = new int[n + 2];
            for (int i = 1; i <= n; i++)
            {
                if (fold[i - 1] == '(') a[i] = -1;
                else if (fold[i - 1] == ')') a[i] = 1;
            }
            var fa = new char[n + 2];
            for (int i = 1; i <= n; i++)
                fa[i] = seq[i - 1];

            // Run 1: characterise the raw fold.
            var s = Characterise(a, n, fa, prm.CactusBreak, prm.MinStemLength, [], []);
            int[] aNew = (int[])s.ANew.Clone();
            var pairs = s.Pairs;

            // "Get rid of any single pair flanked on both sides by two unpaired bases" (conditions on the raw fold `a`).
            var toBreak = new List<int>();
            if (a[2] == -1 && a[1] == 0 && a[3] == 0 && a[4] == 0)
            {
                aNew[2] = 0;
                toBreak.Add(2);
            }
            for (int i = 3; i <= n - 2; i++)
            {
                bool paired = a[i] == -1 || a[i] == 1;
                if (paired &&
                    (a[i - 2] == 0 && a[i - 1] == 0 && a[i + 1] == 0 && a[i + 2] == 0 ||
                     a[i - 2] == 0 && a[i - 1] == 0 && a[i + 1] == 0 ||
                     a[i - 1] == 0 && a[i + 1] == 0 && a[i + 2] == 0))
                {
                    aNew[i] = 0;
                    toBreak.Add(i);
                }
            }
            if (a[n - 1] == 1 && a[n - 3] == 0 && a[n - 2] == 0 && a[n] == 0)
            {
                aNew[n - 1] = 0;
                toBreak.Add(n - 1);
            }
            if (toBreak.Count > 0)
            {
                var all = new SortedSet<int>();
                foreach (int idx in toBreak)
                    for (int k = 0; k < pairs.Count; k++)
                        if (pairs[k].L == idx || pairs[k].R == idx)
                            all.Add(k);
                foreach (int k in all)
                {
                    aNew[pairs[k].L] = 0;
                    aNew[pairs[k].R] = 0;
                }
            }

            // Run 2.
            s = Characterise(aNew, n, fa, prm.CactusBreak, prm.MinStemLength, [], []);
            aNew = (int[])s.ANew.Clone();
            pairs = s.Pairs;
            var pairsGu = s.PairsGu;

            // "Fix the bubbles that are in a series one after the other" (G:U pairs next to a bubble near the loop).
            if (s.Tlc > 1 && pairsGu.Count >= 1)
            {
                for (int k = 1; k < s.Tlc; k++)
                {
                    var lbub = new List<(int L, int R)>();
                    var rbub = new List<(int L, int R)>();
                    if (s.Lbc > 1)
                        for (int i = 0; i < s.Lbl.Count; i++)
                            if (s.Lbl[i] >= s.AllLBot[k - 1] && s.Lbr[i] <= s.Tll[k - 1] && Math.Abs(s.Lbr[i] - s.Lbl[i]) - 1 >= 2)
                                lbub.Add((s.Lbl[i], s.Lbr[i]));
                    if (s.Rbc > 1)
                        for (int i = 0; i < s.Rbl.Count; i++)
                            if (s.Rbl[i] >= s.Tlr[k - 1] && s.Rbr[i] <= s.AllRBot[k - 1] && Math.Abs(s.Rbr[i] - s.Rbl[i]) - 1 >= 2)
                                rbub.Add((s.Rbl[i], s.Rbr[i]));
                    var lsi = s.LeftStemInd[k - 1];
                    var rsi = s.RightStemInd[k - 1];

                    int GuCount(bool leftColumn, int v1, int v2) =>
                        pairsGu.Count(q => (leftColumn ? q.L : q.R) == v1) + pairsGu.Count(q => (leftColumn ? q.L : q.R) == v2);

                    // MATLAB: p=find(pairs(:,1)==v1); q=find(pairs(:,1)==v2); aNEW(pairs(p,2))=0; aNEW(pairs(q,2))=0; aNEW(pairs(q,1))=0; aNEW(pairs(p,1))=0.
                    // The right-side branches of the source look up right-arm indices in column 1, so they find nothing (kept literally).
                    void Break(int v1, int v2)
                    {
                        var ps = pairs.Where(q => q.L == v1).ToList();
                        var qs = pairs.Where(q => q.L == v2).ToList();
                        foreach (var q in ps) aNew[q.R] = 0;
                        foreach (var q in qs) aNew[q.R] = 0;
                        foreach (var q in qs) aNew[q.L] = 0;
                        foreach (var q in ps) aNew[q.L] = 0;
                    }

                    if (lbub.Count == 1)
                    {
                        if (Math.Abs(lsi.Top - lbub[0].R) < 2 && GuCount(true, lbub[0].R, lsi.Top) > 0)
                            Break(lbub[0].R, lsi.Top);
                    }
                    else if (lbub.Count >= 2)
                    {
                        for (int i = 0; i < lbub.Count - 1; i++)
                            if (Math.Abs(lbub[i + 1].L - lbub[i].R) < 2 && GuCount(true, lbub[i].R, lbub[i + 1].L) > 0)
                                Break(lbub[i].R, lbub[i + 1].L);
                        if (Math.Abs(lsi.Top - lbub[^1].R) < 2 && GuCount(true, lbub[^1].R, lsi.Top) > 0)
                            Break(lbub[^1].R, lsi.Top);
                    }
                    if (rbub.Count == 1)
                    {
                        if (Math.Abs(rsi.Bottom - rbub[0].L) < 2 && GuCount(false, rbub[0].L, rsi.Bottom) > 0)
                            Break(rbub[0].R, rsi.Bottom);
                    }
                    else if (rbub.Count >= 2)
                    {
                        for (int i = 0; i < rbub.Count - 1; i++)
                            if (rbub[i + 1].L - rbub[i].R >= 2 && GuCount(false, rbub[i].R, rbub[i + 1].L) > 0)
                                Break(rbub[i].R, rbub[i + 1].L);
                        if (Math.Abs(rsi.Bottom - rbub[^1].L) < 2 && GuCount(false, rbub[^1].L, rsi.Bottom) > 0)
                            Break(rbub[^1].R, rsi.Bottom);
                    }
                }
            }

            // Run 3.
            s = Characterise(aNew, n, fa, prm.CactusBreak, prm.MinStemLength, [], []);
            aNew = (int[])s.ANew.Clone();
            var ssl = new List<int>(s.Ssl);
            var ssr = new List<int>(s.Ssr);
            int ssc = s.Ssc;

            // "Remove the combined bubbles >= the specified size".
            if (s.Tlc > 1)
            {
                for (int i = 1; i < s.Tlc; i++)
                {
                    var msp = s.StemPairs.Where(q => q.Loop == i).OrderBy(q => q.R).ToList();
                    int myGu = 0;
                    var lsi = s.LeftStemInd[i - 1];
                    var rsi = s.RightStemInd[i - 1];
                    for (int j = 1; j <= msp.Count - 1; j++)
                    {
                        int check = 0;
                        var cj = msp[j - 1];
                        var cn = msp[j];
                        int lsz = Math.Abs(cn.L - cj.L) - 1;
                        int rsz = Math.Abs(cn.R - cj.R) - 1;
                        int comb = Math.Abs(cn.L - cj.L) + Math.Abs(cn.R - cj.R) - 2;
                        if (fa[cj.L] == 'G' && fa[cj.R] == 'U' || fa[cj.L] == 'U' && fa[cj.R] == 'G')
                            myGu++;
                        if (comb >= prm.SuperBubble)
                            check = j - myGu <= prm.CloseDistance ? 2 : 1;
                        else if (Math.Abs(lsi.Top - cj.L) + 1 >= prm.DistanceToTop && (comb >= prm.LargeBubble || comb >= prm.CombinedBubble))
                            check = 1;
                        else if (Math.Abs(rsi.Bottom - cj.R) + 1 >= prm.DistanceToTop && (comb >= prm.LargeBubble || comb >= prm.CombinedBubble))
                            check = 1;
                        else if (j - myGu <= prm.CloseDistance && (comb >= prm.LargeBubble || comb >= prm.CombinedBubble))
                            check = 2;

                        if (check == 1)
                        {
                            if (lsz > 0 && rsz > 0 && comb >= prm.CombinedBubble || lsz > 0 && comb >= prm.LargeBubble)
                            {
                                SetAt(ssr, ssc, cj.L - 1);
                                int k = cj.L - 1;
                                if (k <= 1)
                                    k = 1;
                                else
                                {
                                    while (aNew[k - 1] == 0)
                                    {
                                        if (k - 1 == 1)
                                        {
                                            k--;
                                            break;
                                        }
                                        else if (k - 1 == lsi.Bottom)
                                        {
                                            if (aNew[k - 1] == 0)
                                                k--;
                                            break;
                                        }
                                        k--;
                                    }
                                }
                                SetAt(ssl, ssc, k);
                                ssc++;
                                if (rsz < 1 && comb >= prm.LargeBubble)
                                {
                                    SetAt(ssl, ssc, cn.L); SetAt(ssr, ssc, cn.L); ssc++;
                                    SetAt(ssl, ssc, cn.R); SetAt(ssr, ssc, cn.R); ssc++;
                                }
                            }
                            if (lsz > 0 && rsz > 0 && comb >= prm.CombinedBubble || rsz > 0 && comb >= prm.LargeBubble)
                            {
                                SetAt(ssl, ssc, cj.R + 1);
                                int k = cj.R + 1;
                                // MATLAB would index past the end here (an error); stop at the last base instead.
                                while (k + 1 <= n && aNew[k + 1] == 0)
                                {
                                    if (k + 1 == rsi.Top)
                                    {
                                        if (aNew[k + 1] == 0)
                                            k++;
                                        break;
                                    }
                                    k++;
                                }
                                SetAt(ssr, ssc, k);
                                ssc++;
                                if (lsz < 1 && comb >= prm.LargeBubble)
                                {
                                    SetAt(ssl, ssc, cn.R); SetAt(ssr, ssc, cn.R); ssc++;
                                    SetAt(ssl, ssc, cn.L); SetAt(ssr, ssc, cn.L); ssc++;
                                }
                            }
                        }
                        else if (check == 2)
                        {
                            myGu = -prm.CloseDistance;
                            for (int m = 0; m < j; m++)
                            {
                                aNew[msp[m].L] = 0;
                                aNew[msp[m].R] = 0;
                            }
                        }
                    }
                }
            }

            // Run 4 (final) with the ssRNA regions found above.
            s = Characterise(aNew, n, fa, prm.CactusBreak, prm.MinStemLength, ssl, ssr);

            // Apical UGUG/UGU, basal UG, CNNC.
            var result = new List<HairpIndexHairpin>();
            var col1 = new HashSet<int>(s.Pairs.Select(q => q.L));
            for (int i = 1; i < s.Tlc; i++)
            {
                int t = s.Tll[i - 1];
                int lBot = s.AllLBot[i - 1];
                int rBot = s.AllRBot[i - 1];
                if (lBot <= 0 || rBot <= 0)
                    continue; // stem base not resolvable to a pair (MATLAB errors)

                bool ugug = t + 3 <= n && fa[t] == 'U' && fa[t + 1] == 'G' && fa[t + 2] == 'U' && fa[t + 3] == 'G';
                bool ugu = t + 2 <= n && fa[t] == 'U' && fa[t + 1] == 'G' && fa[t + 2] == 'U';

                int leftMost = lBot <= 1 ? 1 : lBot - 1;
                int basalUg = -1;
                if (fa[leftMost] == 'U' && !col1.Contains(leftMost) && leftMost + 1 <= n && fa[leftMost + 1] == 'G' && col1.Contains(leftMost + 1))
                    basalUg = leftMost - 1;

                var cnnc = new List<int>();
                int rightMin, rightMost;
                bool search = true;
                if (rBot >= n - 3 - 2)
                {
                    search = false;
                    rightMin = rightMost = 0;
                }
                else if (rBot >= n - 3 - 3)
                {
                    rightMin = rBot + 3;
                    rightMost = rBot + 3;
                }
                else if (rBot >= n - 12 - 3)
                {
                    rightMin = rBot + 3;
                    rightMost = n - 3;
                }
                else
                {
                    rightMin = rBot + 3;
                    rightMost = rBot + 12;
                }
                if (search)
                    for (int j = rightMin; j <= rightMost; j++)
                        if (fa[j] == 'C' && fa[j + 3] == 'C')
                            cnnc.Add(j - rBot);

                result.Add(new HairpIndexHairpin(
                    ApicalLoopStart: t - 1,
                    ApicalLoopEnd: s.Tlr[i - 1] - 1,
                    Stem5Length: s.StemL[i - 1].L,
                    Stem3Length: s.StemL[i - 1].R,
                    BasalJunction5: lBot - 1,
                    BasalJunction3: rBot - 1,
                    HasApicalUgug: ugug,
                    HasApicalUgu: ugu,
                    BasalUgStart: basalUg,
                    CnncDistances: cnnc));
            }
            return result;
        }

        /// <summary>MATLAB <c>x(k) = v</c>: assignment beyond the end grows the vector and zero-fills.</summary>
        private static void SetAt(List<int> list, int index1, int value)
        {
            while (list.Count < index1)
                list.Add(0);
            list[index1 - 1] = value;
        }

        /// <summary><c>Hairpindex_sequence_characteristics_v_1_1</c>.</summary>
        private static Pass Characterise(int[] a, int n, char[] fa, int cactusBreak, int minLength, List<int> sslIn, List<int> ssrIn)
        {
            var o = new Pass();
            var ssl = new List<int>(sslIn);
            var ssr = new List<int>(ssrIn);
            var unpaired = new List<int> { 0 };
            var left = new List<int>();
            var right = new List<int>();
            for (int i = 1; i <= n; i++)
            {
                if (a[i] == 0) unpaired.Add(i);
                else if (a[i] == -1) left.Add(i);
                else right.Add(i);
            }
            int nu = unpaired.Count - 1;
            var aNew = (int[])a.Clone();
            int tlc = 1, lbc = 1, rbc = 1;
            var tll = new List<int>();
            var tlr = new List<int>();
            var lbl = new List<int>();
            var lbr = new List<int>();
            var rbl = new List<int>();
            var rbr = new List<int>();
            int ssc = ssl.Count + 1;

            void AddSs(int l, int r)
            {
                SetAt(ssl, ssc, l);
                SetAt(ssr, ssc, r);
                ssc++;
            }

            // Single unpaired base handling shared by the "last unpaired" and "isolated base" cases.
            bool Single(int u)
            {
                if (u == 1 || u == n)
                    return false;
                if (a[u - 1] == 1 && a[u + 1] == -1)
                    AddSs(u, u);
                else if (a[u - 1] == 1 && a[u + 1] == 1)
                {
                    rbl.Add(u - 1);
                    rbr.Add(u + 1);
                    rbc++;
                }
                else if (a[u - 1] == -1 && a[u + 1] == -1)
                {
                    lbl.Add(u - 1);
                    lbr.Add(u + 1);
                    lbc++;
                }
                return true;
            }

            if (nu > 0)
            {
                if (nu == n)
                {
                    ssl = [1];
                    ssr = [n];
                    ssc++;
                }
                else
                {
                    int i = 1;
                    while (i <= nu)
                    {
                        if (i == nu)
                        {
                            if (!Single(unpaired[i]) && (nu == 1 || unpaired[i] - 1 != unpaired[i - 1]))
                                AddSs(unpaired[i], unpaired[i]);
                            break;
                        }
                        else if (unpaired[i + 1] == unpaired[i] + 1)
                        {
                            if (unpaired[i + 1] == 2)
                            {
                                int lTemp = unpaired[i];
                                while (a[unpaired[i] + 1] == 0)
                                {
                                    if (i + 1 == nu) break;
                                    if (unpaired[i] + 1 == n) break;
                                    i++;
                                }
                                AddSs(lTemp, unpaired[i]);
                            }
                            else if (a[unpaired[i] - 1] == -1)
                            {
                                int lTemp = unpaired[i] - 1;
                                while (unpaired[i] + 1 <= n && a[unpaired[i] + 1] == 0 && i < nu)
                                    i++;
                                if (unpaired[i] + 1 <= n)
                                {
                                    if (a[unpaired[i] + 1] == 1)
                                    {
                                        tll.Add(lTemp);
                                        tlr.Add(unpaired[i] + 1);
                                        tlc++;
                                    }
                                    else if (a[unpaired[i] + 1] == -1)
                                    {
                                        lbl.Add(lTemp);
                                        lbr.Add(unpaired[i] + 1);
                                        lbc++;
                                    }
                                }
                            }
                            else if (a[unpaired[i] - 1] == 1)
                            {
                                int lTemp = unpaired[i] - 1;
                                int check = 0;
                                while (a[unpaired[i] + 1] == 0)
                                {
                                    if (i + 1 == nu)
                                    {
                                        if (unpaired[i] + 1 == n) check = 1;
                                        break;
                                    }
                                    if (unpaired[i] + 1 == n)
                                    {
                                        check = 1;
                                        break;
                                    }
                                    i++;
                                }
                                if (a[unpaired[i] + 1] == -1)
                                    AddSs(lTemp + 1, unpaired[i]);
                                else if (check == 1 && a[unpaired[i] + 1] == 0)
                                    AddSs(lTemp + 1, unpaired[i] + 1);
                                else if (a[unpaired[i] + 1] == 1)
                                {
                                    rbl.Add(lTemp);
                                    rbr.Add(unpaired[i] + 1);
                                    rbc++;
                                }
                            }
                        }
                        else if (!Single(unpaired[i]))
                        {
                            AddSs(unpaired[i], unpaired[i]);
                        }
                        i++;
                    }
                }
            }

            ssl = ssl.Distinct().OrderBy(x => x).ToList();
            ssr = ssr.Distinct().OrderBy(x => x).ToList();
            ssc = ssl.Count + 1;

            // Remove bubbles that are really ssRNA regions.
            if (lbc > 1)
            {
                var remove = new HashSet<int>();
                for (int i = 0; i < lbl.Count; i++)
                    for (int j = 0; j < ssl.Count && j < ssr.Count; j++)
                        if (lbl[i] + 1 == ssl[j] && lbr[i] - 1 == ssr[j])
                            remove.Add(i);
                lbl = lbl.Where((_, k) => !remove.Contains(k)).ToList();
                lbr = lbr.Where((_, k) => !remove.Contains(k)).ToList();
                lbc = lbl.Count + 1;
            }
            else
            {
                lbl = [];
                lbr = [];
            }
            if (rbc > 1)
            {
                var remove = new HashSet<int>();
                for (int i = 0; i < rbr.Count; i++)
                    for (int j = 0; j < ssr.Count && j < ssl.Count; j++)
                        if (rbr[i] - 1 == ssr[j] && rbl[i] + 1 == ssl[j])
                            remove.Add(i);
                rbl = rbl.Where((_, k) => !remove.Contains(k)).ToList();
                rbr = rbr.Where((_, k) => !remove.Contains(k)).ToList();
                rbc = rbl.Count + 1;
            }
            else
            {
                rbl = [];
                rbr = [];
            }

            // Re-done pairing.
            int loopNum = tlc - 1;
            var pairs = new List<(int L, int R)>();
            var stemPairs = new List<(int L, int R, int Loop)>();
            var lrB = new Dictionary<int, (int L, int R)>();
            if (loopNum > 1)
            {
                var l = left.OrderByDescending(x => x).ToList();
                var r = right.OrderBy(x => x).ToList();
                for (int i = 1; i < loopNum; i++)
                {
                    int minLeftSide = i == 1 ? 0 : pairs.Max(q => q.R);
                    var myl = l.Where(x => x <= tll[i - 1]).ToList();
                    var myr = r.Where(x => x <= tll[i]).ToList();
                    if (myl.Count > myr.Count)
                        myl = myl.Take(myr.Count).ToList();
                    else if (myl.Count < myr.Count)
                        myr = myr.Skip(myr.Count - myl.Count).ToList();
                    var tmp = myl.Zip(myr, (x, y) => (L: x, R: y)).ToList();
                    pairs.AddRange(tmp);
                    var add = tmp.Where(q => q.L > minLeftSide).ToList();
                    var notAdd = tmp.Where(q => q.L <= minLeftSide).ToList();
                    stemPairs.AddRange(add.Select(q => (q.L, q.R, i)));
                    stemPairs.AddRange(notAdd.Select(q => (q.L, q.R, 0)));
                    if (add.Count > 0)
                    {
                        int mp = add.Min(q => q.L);
                        lrB[i] = add.First(q => q.L == mp);
                    }
                    if (myl.Count > 0)
                    {
                        int iLmin = l.IndexOf(myl.Min());
                        int iLmax = l.IndexOf(myl.Max());
                        int iRmin = r.IndexOf(myr.Min());
                        int iRmax = r.IndexOf(myr.Max());
                        l.RemoveRange(iLmax, iLmin - iLmax + 1);
                        r.RemoveRange(iRmin, iRmax - iRmin + 1);
                    }
                }
                int minLeft = pairs.Count > 0 ? pairs.Max(q => q.R) : 0;
                var rest = l.Zip(r, (x, y) => (L: x, R: y)).ToList();
                pairs.AddRange(rest);
                var addLast = rest.Where(q => q.L > minLeft).ToList();
                var notAddLast = rest.Where(q => q.L <= minLeft).ToList();
                stemPairs.AddRange(addLast.Select(q => (q.L, q.R, loopNum)));
                stemPairs.AddRange(notAddLast.Select(q => (q.L, q.R, 0)));
                if (addLast.Count > 0)
                {
                    int mp = addLast.Min(q => q.L);
                    lrB[loopNum] = addLast.First(q => q.L == mp);
                }
            }
            else if (left.Count > 0 && right.Count > 0)
            {
                var lft = left.OrderByDescending(x => x).ToList();
                var rgt = right.OrderBy(x => x).ToList();
                pairs = lft.Zip(rgt, (x, y) => (L: x, R: y)).ToList();
                stemPairs = pairs.Select(q => (q.L, q.R, 1)).ToList();
                int mp = pairs.Min(q => q.L);
                lrB[1] = pairs.First(q => q.L == mp);
            }

            var pairsGu = pairs.Where(q => fa[q.L] == 'G' && fa[q.R] == 'U' || fa[q.L] == 'U' && fa[q.R] == 'G').ToList();

            // Stem examination.
            var stemL = new List<(int L, int R)>();
            var leftStemInd = new List<(int Bottom, int Top)>();
            var rightStemInd = new List<(int Bottom, int Top)>();
            var allLBot = new List<int>();
            var allRBot = new List<int>();
            if (loopNum > 0)
            {
                var leftLen = new List<int>();
                var rightLen = new List<int>();
                for (int i = 1; i <= loopNum; i++)
                {
                    lrB.TryGetValue(i, out var lrBi); // missing = MATLAB error state; (0,0) never matches a base index
                    int leftTemp = tll[i - 1];
                    int breakTime = 0;
                    if (leftTemp != 1)
                    {
                        while (a[leftTemp - 1] != 1)
                        {
                            if (leftTemp - 1 == 1 || leftTemp - 1 == lrBi.L)
                            {
                                breakTime = 1;
                                if (a[leftTemp - 1] == -1)
                                    leftTemp--;
                            }
                            if (ssc > 1 && ssr.Contains(leftTemp - 1))
                                breakTime = 1;
                            if (breakTime == 1)
                                break;
                            leftTemp--;
                        }
                    }
                    leftStemInd.Add((leftTemp, tll[i - 1]));
                    leftLen.Add(tll[i - 1] - leftTemp + 1);

                    int rightTemp = tlr[i - 1];
                    breakTime = 0;
                    if (rightTemp != n)
                    {
                        while (a[rightTemp + 1] != -1)
                        {
                            if (rightTemp + 1 == n || rightTemp + 1 == lrBi.R)
                            {
                                breakTime = 1;
                                if (a[rightTemp + 1] == 1)
                                    rightTemp++;
                            }
                            if (ssc > 1 && ssl.Contains(rightTemp + 1))
                                breakTime = 1;
                            if (breakTime == 1)
                                break;
                            rightTemp++;
                        }
                    }
                    rightStemInd.Add((tlr[i - 1], rightTemp));
                    rightLen.Add(rightTemp - tlr[i - 1] + 1);
                }
                stemL = leftLen.Zip(rightLen, (x, y) => (x, y)).ToList();
                var likelyOfPair = stemL.Select(q => Math.Min(q.L, q.R)).ToList();
                var indexToRemove = new List<int>();
                for (int i = 1; i <= loopNum; i++)
                {
                    if (likelyOfPair[i - 1] < minLength)
                        indexToRemove.Add(i);
                    var msp = stemPairs.Where(q => q.Loop == i).ToList();
                    int nonGu = 0;
                    int pc = 1;
                    while (nonGu <= cactusBreak && pc <= msp.Count)
                    {
                        var q = msp[pc - 1];
                        // Literal (kept as published): (l != G && r != U) || (l != U && r != G) is true for every real pair.
                        if (fa[q.L] != 'G' && fa[q.R] != 'U' || fa[q.L] != 'U' && fa[q.R] != 'G')
                            nonGu++;
                        pc++;
                    }
                    if (nonGu <= cactusBreak && pc >= msp.Count)
                    {
                        foreach (var q in msp)
                        {
                            aNew[q.L] = 0;
                            aNew[q.R] = 0;
                        }
                    }
                }
                var stemLengths = likelyOfPair;
                for (int i = 1; i <= loopNum; i++)
                {
                    int lBot = 0, rBot = 0;
                    if (stemLengths[i - 1] == stemL[i - 1].L)
                    {
                        lBot = leftStemInd[i - 1].Bottom;
                        rBot = pairs.FirstOrDefault(q => q.L == lBot).R;
                    }
                    else if (stemLengths[i - 1] == stemL[i - 1].R)
                    {
                        rBot = rightStemInd[i - 1].Top;
                        lBot = pairs.FirstOrDefault(q => q.R == rBot).L;
                    }
                    allLBot.Add(lBot);
                    allRBot.Add(rBot);
                }
                int trueLc = 1;
                var remap = new Dictionary<int, int>();
                for (int i = 1; i <= loopNum; i++)
                    remap[i] = indexToRemove.Contains(i) ? 0 : trueLc++;
                stemPairs = stemPairs.Select(q => (q.L, q.R, q.Loop == 0 ? 0 : remap[q.Loop])).ToList();
                var keep = Enumerable.Range(0, loopNum).Where(i => !indexToRemove.Contains(i + 1)).ToList();
                stemL = keep.Select(i => stemL[i]).ToList();
                tlc -= indexToRemove.Count;
                tll = keep.Select(i => tll[i]).ToList();
                tlr = keep.Select(i => tlr[i]).ToList();
                leftStemInd = keep.Select(i => leftStemInd[i]).ToList();
                rightStemInd = keep.Select(i => rightStemInd[i]).ToList();
                allLBot = keep.Select(i => allLBot[i]).ToList();
                allRBot = keep.Select(i => allRBot[i]).ToList();
            }

            o.Tlc = tlc;
            o.Tll = tll;
            o.Tlr = tlr;
            o.StemL = stemL;
            o.LeftStemInd = leftStemInd;
            o.RightStemInd = rightStemInd;
            o.Lbc = lbc;
            o.Lbl = lbl;
            o.Lbr = lbr;
            o.Rbc = rbc;
            o.Rbl = rbl;
            o.Rbr = rbr;
            o.Ssc = ssc;
            o.Ssl = ssl;
            o.Ssr = ssr;
            o.Pairs = pairs;
            o.PairsGu = pairsGu;
            o.StemPairs = stemPairs;
            o.AllLBot = allLBot;
            o.AllRBot = allRBot;
            o.ANew = aNew;
            return o;
        }
    }


    // Apical UGU/GUG window (Auyeung et al. 2013, Cell 152:844, Supplemental Figure S7F "Human UGU/GUG window"):
    // "pri-miRNA sequences were aligned on the predicted Drosha cleavage site and occurrences of loop UGU or GUG
    // trinucleotides tabulated" for positions P20..P31 (P = nucleotide count from the 5' end of the pre-miRNA, P1 = first
    // nucleotide after the 5p cut); the bar marking the human window spans the P22, P23 and P24 columns. The mir-30a
    // UGUG of the main text starts at P24; the designed 35-bp-stem library of Fang & Bartel (2015) puts the first U of the
    // apical UGU at stem position 35 = P22 (stem position 1 = the G of the basal UG at -13, so P = position - 13).
    private const int ApicalUguGugFirstPosition = 22;
    private const int ApicalUguGugLastPosition = 24;
    private const int ApicalUguGugMotifLength = 3;

    /// <summary>First position P (1-based from the 5p Drosha cut) of the human apical UGU/GUG window (Auyeung 2013, Fig. S7F): 22.</summary>
    public const int ApicalUguGugWindowFirstPosition = ApicalUguGugFirstPosition;

    /// <summary>Last position P of the human apical UGU/GUG window (Auyeung 2013, Fig. S7F): 24.</summary>
    public const int ApicalUguGugWindowLastPosition = ApicalUguGugLastPosition;

    /// <summary>
    /// Finds the apical UGU/GUG motifs of a pri-miRNA with the positional definition of Auyeung et al. (2013,
    /// Cell 152:844, Fig. S7F): a UGU or GUG trinucleotide that STARTS at one of the positions P22, P23 or P24, where
    /// P is counted from the 5' end of the pre-miRNA (P1 = the nucleotide right after the 5p Drosha cut, i.e.
    /// <paramref name="droshaCut5Prime"/> is P1). The window is the human one of the figure; the paper tabulates the
    /// trinucleotide start per position and the empirical enrichment in the window (shuffled cohorts, p &lt; 1e-5 in
    /// human and zebrafish, absent in C. elegans) — see docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md. The definition is
    /// purely positional (no fold is consulted): the mir-30a UGUG of the paper starts at P24 and so lies in the window.
    /// Note: Roden et al. (2017) use a structural definition (UGU/UGUG starting at the 5' base of the apical pair), see
    /// <see cref="AnalyzeHairpIndex"/>; both coincide for a 35-bp stem (apical pair 5' base = P22, Fang &amp; Bartel 2015).
    /// </summary>
    /// <param name="sequence">pri-miRNA nucleotides (RNA or DNA; T read as U; case-insensitive).</param>
    /// <param name="droshaCut5Prime">0-based index of the 5p Drosha cut = the first nucleotide of the pre-miRNA (P1).</param>
    /// <returns>0-based start indices (ascending) of every UGU/GUG starting at P22..P24 and fitting in the sequence; empty if none.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="droshaCut5Prime"/> is outside the sequence.</exception>
    public static IReadOnlyList<int> FindApicalUguGugMotifs(string sequence, int droshaCut5Prime)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (droshaCut5Prime < 0 || droshaCut5Prime >= sequence.Length)
            throw new ArgumentOutOfRangeException(nameof(droshaCut5Prime), droshaCut5Prime,
                $"droshaCut5Prime must lie within the sequence (length {sequence.Length}).");

        string upper = SequenceCase.ToUpperRna(sequence);
        var starts = new List<int>();
        for (int position = ApicalUguGugFirstPosition; position <= ApicalUguGugLastPosition; position++)
        {
            int start = droshaCut5Prime + position - 1;
            if (start + ApicalUguGugMotifLength > upper.Length)
                break;
            string trinucleotide = upper.Substring(start, ApicalUguGugMotifLength);
            if (trinucleotide == "UGU" || trinucleotide == "GUG")
                starts.Add(start);
        }
        return starts;
    }

    #endregion
}
