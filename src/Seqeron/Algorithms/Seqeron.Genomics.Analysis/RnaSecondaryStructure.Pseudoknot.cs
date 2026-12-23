namespace Seqeron.Genomics.Analysis;

public static partial class RnaSecondaryStructure
{
    #region Pseudoknot Prediction (pknotsRG canonical simple recursive pseudoknots, exact O(n^4) DP)

    // The pknotsRG grammar (Reeder & Giegerich 2004, BMC Bioinformatics 5:104, PMC514697) over the shared Turner 2004
    // model. Pseudoknot-specific parameters are the published pknotsRG ones (Energy.lhs, github.com/jensreeder/pknotsRG):
    //   pkinit = 900 (new pseudoknot: 9.0 kcal/mol), npp = 30 (every unpaired nucleotide of a pseudoknot loop: 0.3),
    //   pbp = 0 (base pair inside the knot: 0.0), pkml = +600 (a knot used as a branch of a multiloop / of another
    //   knot's loop: 6.0, Algebras.lhs energyalgext). Loop, stack and junction energies are NOT re-tabulated: every
    //   nested term is the shared Turner 2004 (ViennaRNA d2) TurnerModel term, see KnotLayer.
    private const double Pseudoknot_InitiationPenalty = 9.0;       // pkinit
    private const double Pseudoknot_UnpairedLoopPenalty = 0.3;     // npp, per unpaired nucleotide of a knot loop
    private const double Pseudoknot_ComponentPenalty = 6.0;        // pkml, knot as a multiloop / knot-loop component
    private const int Pseudoknot_MinHelixPairs = 2;                // canonical helices need >= 2 stacked pairs
    private const int Pseudoknot_MinSpan = 11;                     // 2*(2+2) + 1 (explicit) + 0 (middle) + 2 (explicit)

    /// <summary>
    /// A pseudoknot prediction: the folded sequence, the dot-bracket annotation (nested pairs <c>()</c>, crossing
    /// helices on the further bracket families of <see cref="ToDotBracket"/>), the full base-pair set and the
    /// total free energy.
    /// </summary>
    /// <param name="Sequence">The folded sequence (upper-cased; T read as U).</param>
    /// <param name="DotBracket">
    /// Dot-bracket of the pair set as rendered by <see cref="ToDotBracket"/> (ViennaRNA <c>vrna_db_from_ptable</c>
    /// families). Without a pseudoknot this is the plain MFE dot-bracket (single bracket family).
    /// </param>
    /// <param name="BasePairs">All base pairs as 0-based (5' &lt; 3') tuples, sorted by 5' position.</param>
    /// <param name="FreeEnergy">ΔG° (kcal/mol) of the returned structure under the pknotsRG-over-Turner-2004 model.</param>
    /// <param name="HasPseudoknot">True iff the returned structure contains a crossing (pseudoknotted) helix.</param>
    public readonly record struct PseudoknotStructure(
        string Sequence,
        string DotBracket,
        IReadOnlyList<(int Position1, int Position2)> BasePairs,
        double FreeEnergy,
        bool HasPseudoknot);

    /// <summary>
    /// Minimum-free-energy structure that may contain AT MOST ONE canonical simple recursive H-type pseudoknot
    /// (Reeder &amp; Giegerich 2004, class csr-PK), the knot standing in the exterior loop and its three loops folding
    /// pseudoknot-free. This is the exact optimum of that search space (the pknotsRG O(n⁴) dynamic programme with the
    /// knot count limited to one), not a heuristic: the rest of the sequence (before, after and inside the knot loops)
    /// folds by the shared Turner 2004 engine. The result is never worse than <see cref="CalculateMfeStructure"/>.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Knot = a·u·b·v·a'·w·b' (5'→3'), helix a pairs a', b pairs b'. Canonization (the paper's rules): helices have
    /// equal strand lengths and no bulges (rule 1), a·a' is the maximal helix starting at its outer pair (rule 2),
    /// b·b' likewise but shortened where the maximal helices would compete for the bases of v (rule 3, boundary
    /// taken from b as in pknotsRG <c>getbeta</c>); each helix has ≥ 2 pairs; one nucleotide after a and two before b'
    /// stay unpaired (pknotsRG <c>front</c>/<c>back</c>), v may be empty.
    /// </para>
    /// <para>
    /// Energy: 9.0 (initiation) + Turner 2004 stacks of both helices (incl. the GGUC/CUGG three-stack) + 0.3 per
    /// unpaired nucleotide of u, v, w (the three bridging nucleotides included) + d2 mismatch/terminal-AU of the four
    /// helix ends + each stem component of a loop scored like an exterior-loop stem. See
    /// docs/algorithms/RnaStructure/Pseudoknot_Prediction.md for the full formula and the deviations from pknotsRG
    /// (Turner 1999 parameters, relaxed 1-nt-bulge helices, coaxial stacking).
    /// </para>
    /// <para>Time O(n⁴) (four free boundaries i, l, k, j), space O(n²).</para>
    /// </remarks>
    /// <param name="rnaSequence">RNA (or DNA; T read as U) sequence; case-insensitive.</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3; smaller is clamped to 3).</param>
    /// <param name="temperature">Folding temperature in kelvin for the Turner terms (default 310.15 = 37 °C).</param>
    /// <param name="relaxedHelices">
    /// true (default, as the pknotsRG-mfe program): the knot helices may also contain ONE unpaired nucleotide (a 1-nt
    /// bulge, "relaxed csr-PK"); false: strict class csr-PK (bulge-free helices only).
    /// </param>
    /// <param name="cancellationToken">
    /// Observed once per DP span and per knot cell (a knot cell costs O(n²), so the poll is far below 1 %); a cancelled token
    /// throws <see cref="OperationCanceledException"/> promptly.
    /// </param>
    /// <returns>
    /// The best structure; for null/empty/too-short input, an empty pseudoknot-free structure
    /// (no pairs, all dots, ΔG = 0).
    /// </returns>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static PseudoknotStructure PredictStructurePseudoknot(
        string rnaSequence, int minLoopSize = 3, double temperature = DefaultTemperatureKelvin, bool relaxedHelices = true,
        CancellationToken cancellationToken = default)
        => FoldWithKnots(rnaSequence, minLoopSize, temperature, nestedKnots: false, relaxedHelices, cancellationToken);

    /// <summary>
    /// Full pknotsRG grammar: MFE structure over ALL canonical simple recursive pseudoknots, including several knots
    /// side by side, knots as branches of multiloops and knots inside the loops u, v, w of other knots
    /// (Reeder &amp; Giegerich 2004: "the unpaired strands u, v, w … fold internally in an arbitrary way, including simple
    /// recursive pseudoknots"). Exact optimum of that space; never worse than <see cref="PredictStructurePseudoknot"/>
    /// or <see cref="CalculateMfeStructure"/>. A knot used as a multiloop branch or as a component of a knot loop pays
    /// the pknotsRG <c>pkml</c> penalty 6.0 (in place of the multiloop branch term).
    /// </summary>
    /// <remarks>Same energy model, canonization and complexity as <see cref="PredictStructurePseudoknot"/>.</remarks>
    /// <param name="rnaSequence">RNA (or DNA; T read as U) sequence; case-insensitive.</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3; smaller is clamped to 3).</param>
    /// <param name="temperature">Folding temperature in kelvin for the Turner terms (default 310.15 = 37 °C).</param>
    /// <param name="relaxedHelices">See <see cref="PredictStructurePseudoknot"/> (default true: one 1-nt bulge allowed per helix).</param>
    /// <param name="cancellationToken">Observed once per DP span and per knot cell; see <see cref="PredictStructurePseudoknot"/>.</param>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static PseudoknotStructure PredictStructurePseudoknotRecursive(
        string rnaSequence, int minLoopSize = 3, double temperature = DefaultTemperatureKelvin, bool relaxedHelices = true,
        CancellationToken cancellationToken = default)
        => FoldWithKnots(rnaSequence, minLoopSize, temperature, nestedKnots: true, relaxedHelices, cancellationToken);

    private static PseudoknotStructure FoldWithKnots(string rnaSequence, int minLoopSize, double temperature, bool nestedKnots,
        bool relaxedHelices, CancellationToken ct)
    {
        minLoopSize = ClampMinLoop(minLoopSize);
        var model = ModelFor(temperature);

        string seq = NormalizeRna(rnaSequence);
        int n = seq.Length;
        byte[] s = TurnerModel.Encode(seq);
        if (n < Pseudoknot_MinSpan || !HasPairablePositions(s, minLoopSize))
        {
            // Too short for a knot, or nothing can pair at all (no helix, hence no knot): the plain fold, which is the open chain.
            var plain = CalculateMfeStructure(seq, minLoopSize, temperature, ct);
            return new PseudoknotStructure(plain.Sequence, plain.DotBracket, plain.BasePairs, plain.FreeEnergy, HasPseudoknot: false);
        }

        double[] vBuf = new double[TableSize(n, n)];
        double[] wmBuf = new double[vBuf.Length];
        double[] w = new double[n];
        var knots = new KnotLayer(model, s, n, minLoopSize, nestedKnots, relaxedHelices, ct);

        FillDp(model, s, n, minLoopSize, vBuf, wmBuf, w, knots, ct);
        var pairs = TracebackMfe(model, s, n, minLoopSize, vBuf, wmBuf, w, knots);
        pairs.Sort((a, b) => a.Position1.CompareTo(b.Position1));

        double energy = RoundEnergy(model, nestedKnots ? w[n - 1] : knots.AtMostOneKnot[n - 1]);
        return new PseudoknotStructure(seq, ToDotBracket(n, pairs), pairs, energy, HasPseudoknot: knots.KnotsTraced > 0);
    }

    /// <summary>
    /// The pseudoknot layer of the Zuker–Stiegler fill (<see cref="FillDp"/>): per interval [i,j] the best canonical
    /// knot <c>K</c> spanning exactly [i,j] and the best fold <c>C</c> of a knot LOOP segment [i,j] (a sequence of stem
    /// components and unpaired nucleotides). Every nested energy is the shared <see cref="TurnerModel"/> term.
    /// </summary>
    /// <remarks>
    /// Helix choice follows the pknotsRG-mfe program (Foldingspace/Algebras.lhs <c>stack'</c>, <c>stack</c>, <c>getbeta</c>),
    /// not only the paper text: for the outer pair (p,q) of a knot helix the candidates are (1) <c>stack'</c>, the
    /// bulge-free helix of MINIMUM energy over all lengths ≥ 2 (ties: the longest; the paper's rule 2 says "maximal"),
    /// and, in the relaxed class, (2) <c>stack</c>, the minimum-energy helix with exactly one 1-nt bulge after ≥ 2 pairs
    /// and ≥ 2 pairs behind it (ties: bulge farther from the outer pair, then bulge on the 5' strand). Helix b is cut
    /// back by <c>getbeta</c> when it would overlap helix a' (rule 3 and its bulge cases).
    /// </remarks>
    private sealed class KnotLayer
    {
        private const double INF = TurnerModel.Inf;
        private const double TieEps = 1e-9;
        private readonly TurnerModel _m;
        private readonly byte[] _s;
        private readonly int _n;
        private readonly bool _relaxed;
        private readonly int[] _chain;          // consecutive pairs (p,q),(p+1,q-1),… that can pair
        private readonly int[] _gOff;           // offset of the prefix energies of the chain starting at (p,q) in _g
        private readonly double[] _g;           // _g[_gOff + t - 1] = Turner energy of the first t pairs of that chain (t ≥ 1)
        private readonly RawHelix[] _plain;     // pknotsRG stack': min-energy bulge-free helix at (p,q)
        private readonly RawHelix[] _bulged;    // pknotsRG stack : min-energy helix with one 1-nt bulge at (p,q) (relaxed only)
        // Exact sparsity lists (ascending). _aEnds[i]: the k with a valid helix a at outer pair (i,k); _bStarts[j]: the l with a valid
        // helix b at outer pair (l,j). The knot search visits only these (every other candidate is skipped by `!Valid`).
        // _vCols[i] / _kCols[i]: the columns q ≤ the current cell with V(i,q) / K(i,q) finite (filled cell by cell in span order).
        private readonly int[][] _aEnds;
        private readonly int[][] _bStarts;
        private readonly List<int>?[] _vCols;
        private readonly List<int>?[] _kCols;

        /// <summary>A helix as seen from its outer pair: Pre pairs, an optional bulge (Side 1 = on the 5' strand, 2 = on the 3' strand), Post pairs.</summary>
        private struct RawHelix
        {
            public double E;        // Turner energy of the helix incl. the bulge loop (not incl. the knot npp of the bulged nucleotide)
            public double BulgeE;   // energy of the bulge loop alone
            public int Pre, Post, Side;
            public readonly bool Valid => Pre > 0;
            public readonly int Len5 => Pre + (Side == 1 ? 1 : 0) + Post;
            public readonly int Len3 => Pre + (Side == 2 ? 1 : 0) + Post;
        }

        /// <summary>The chosen knot: boundaries and the two helices (outer pair, shape).</summary>
        private struct KnotChoice
        {
            public double E;
            public int K, L;
            public RawHelix A, B;       // shapes after getbeta (E = helix energy)
        }

        /// <summary>True: knots may sit in multiloops and in knot loops (full grammar); false: one knot, exterior loop.</summary>
        internal bool NestedKnots { get; }
        /// <summary>K(i,j): best knot spanning exactly [i,j] (INF if none), without the multiloop/loop component penalty.</summary>
        internal double[] K { get; }
        /// <summary>C(i,j): best knot-loop segment fold of [i,j]; C of an empty interval is 0.</summary>
        internal double[] C { get; }
        /// <summary>Single-knot mode: best prefix [0..j] fold with at most one knot.</summary>
        internal double[] AtMostOneKnot { get; }
        internal int KnotsTraced { get; private set; }

        internal KnotLayer(TurnerModel m, byte[] s, int n, int minLoop, bool nestedKnots, bool relaxedHelices,
            CancellationToken ct = default)
        {
            _m = m; _s = s; _n = n; NestedKnots = nestedKnots; _relaxed = relaxedHelices;
            K = new double[n * n];
            C = new double[n * n];
            AtMostOneKnot = new double[n];
            Array.Fill(K, INF);

            _chain = new int[n * n];
            for (int span = 2; span <= n; span++)
            {
                ct.ThrowIfCancellationRequested();
                for (int p = 0; p + span - 1 < n; p++)
                {
                    int q = p + span - 1;
                    if (!TurnerModel.CanPair(s[p], s[q])) continue;
                    _chain[p * n + q] = 1 + (p + 1 < q - 1 ? _chain[(p + 1) * n + (q - 1)] : 0);
                }
            }

            _gOff = new int[n * n];
            long total = 0;
            for (int ij = 0; ij < n * n; ij++)
            {
                _gOff[ij] = (int)total;
                total += _chain[ij];
            }
            TableSize(total, 1); // _gOff offsets and _g are int-indexed
            _g = new double[total];
            for (int p = 0; p < n; p++)
            {
                ct.ThrowIfCancellationRequested();
                for (int q = p + 1; q < n; q++)
                    if (_chain[p * n + q] > 0) FillPrefixEnergies(p, q);
            }

            _plain = new RawHelix[n * n];
            for (int p = 0; p < n; p++)
            {
                ct.ThrowIfCancellationRequested();
                for (int q = p + 1; q < n; q++)
                    if (_chain[p * n + q] >= Pseudoknot_MinHelixPairs) _plain[p * n + q] = BestPlainHelix(p, q);
            }

            _bulged = new RawHelix[relaxedHelices ? n * n : 0];
            if (relaxedHelices)
                for (int p = 0; p < n; p++)
                {
                    ct.ThrowIfCancellationRequested();
                    for (int q = p + 1; q < n; q++)
                        if (_chain[p * n + q] >= Pseudoknot_MinHelixPairs) _bulged[p * n + q] = BestBulgedHelix(p, q);
                }

            var aEnds = new List<int>[n];
            var bStarts = new List<int>[n];
            for (int p = 0; p < n; p++)
                for (int q = p + 1; q < n; q++)
                    if (_plain[p * n + q].Valid || (relaxedHelices && _bulged[p * n + q].Valid))
                    {
                        (aEnds[p] ??= new List<int>()).Add(q);
                        (bStarts[q] ??= new List<int>()).Add(p);
                    }
            _aEnds = new int[n][];
            _bStarts = new int[n][];
            for (int x = 0; x < n; x++)
            {
                _aEnds[x] = aEnds[x]?.ToArray() ?? Array.Empty<int>();
                _bStarts[x] = bStarts[x]?.ToArray() ?? Array.Empty<int>();
            }
            _vCols = new List<int>?[n];
            _kCols = new List<int>?[n];

            // Segments too short for any pair are all-unpaired (FillDp starts at span minLoop+2).
            for (int span = 1; span < minLoop + 2 && span <= n; span++)
                for (int i = 0; i + span - 1 < n; i++)
                    C[i * n + i + span - 1] = Pseudoknot_UnpairedLoopPenalty * span;
        }

        private double Cget(int i, int j) => j < i ? 0.0 : C[i * _n + j];

        // Turner 2004 energy of the first t pairs of the bulge-free chain at (p,q): consecutive stacks, with the special
        // GGUC/CUGG total replacing its three stacks (the same rule as the helix energy of V).
        private double G(int p, int q, int t) => _g[_gOff[p * _n + q] + t - 1];

        private void FillPrefixEnergies(int p, int q)
        {
            int len = _chain[p * _n + q], off = _gOff[p * _n + q];
            _g[off] = 0.0;
            for (int t = 2; t <= len; t++)
            {
                double best = _g[off + t - 2] + _m.InteriorTerm(_s, p + t - 2, q - t + 2, p + t - 1, q - t + 1);
                if (t >= 4 && TurnerModel.IsSpecialGgucCuggStack(_s, p + t - 4, q - t + 4))
                {
                    // The special total replaces the three stacks, so it is taken even where it is the less stable value.
                    double special = _g[off + t - 4] + _m.GgucCugg3Stack;
                    best = _m.SeparateGgucCuggStacksExcluded ? special : Math.Min(best, special);
                }
                _g[off + t - 1] = best;
            }
        }

        // pknotsRG stack': minimum-energy helix over all lengths L ≥ 2 whose innermost pair encloses ≥ 3 nucleotides
        // (count2: region of size ≥ 3); the first minimum of the enumeration is kept, i.e. the longest on ties.
        private RawHelix BestPlainHelix(int p, int q)
        {
            int maxLen = Math.Min(_chain[p * _n + q], (q - p - 2) / 2);
            var best = new RawHelix();
            for (int len = Pseudoknot_MinHelixPairs; len <= maxLen; len++)
            {
                double e = G(p, q, len);
                if (!best.Valid || e <= best.E + TieEps) best = new RawHelix { E = e, Pre = len };
            }
            return best;
        }

        // pknotsRG stack: minimum-energy helix with exactly one 1-nt bulge: Pre ≥ 2 pairs, the bulge, then a stack'
        // helix. Enumeration order of the source (countbp, countbl, countbr): larger Pre first, 5' bulge before 3'.
        private RawHelix BestBulgedHelix(int p, int q)
        {
            var best = new RawHelix();
            for (int pre = _chain[p * _n + q]; pre >= Pseudoknot_MinHelixPairs; pre--)
            {
                double pairsE = G(p, q, pre);
                for (int side = 1; side <= 2; side++)
                {
                    int ip = side == 1 ? p + pre + 1 : p + pre, iq = side == 1 ? q - pre : q - pre - 1;
                    if (ip >= iq || _plain[ip * _n + iq].Pre == 0) continue;
                    double bulge = _m.InteriorTerm(_s, p + pre - 1, q - pre + 1, ip, iq);
                    double e = pairsE + bulge + _plain[ip * _n + iq].E;
                    if (!best.Valid || e < best.E - TieEps)
                        best = new RawHelix { E = e, BulgeE = bulge, Pre = pre, Post = _plain[ip * _n + iq].Pre, Side = side };
                }
            }
            return best;
        }

        // Inner outer pair of the helix part behind the bulge.
        private static (int P, int Q) InnerStart(int p, int q, int pre, int side)
            => side == 1 ? (p + pre + 1, q - pre) : (p + pre, q - pre - 1);

        /// <summary>
        /// pknotsRG <c>getbeta</c>: cuts the candidate helix b (outer pair (l,j)) back so that its 5' strand ends before
        /// helix a' starts (<paramref name="aPrimeStart"/>). Bulge-free: shortened to newb pairs. Bulge inside the
        /// overlap: dropped, helix = the newb (5' bulge: newb for a bulge farther than the last allowed base, newb−1 when
        /// the bulge sits on it) bulge-free pairs before it. Bulge before the overlap: kept, the pairs behind it are cut.
        /// The energy is that of the resulting helix (Turner terms of exactly its pairs and bulge).
        /// </summary>
        private bool CutBack(in RawHelix raw, int l, int j, int aPrimeStart, out RawHelix cut)
        {
            cut = default;
            int newb = aPrimeStart - l;
            if (newb < Pseudoknot_MinHelixPairs) return false;
            if (raw.Len5 <= newb) { cut = raw; return true; }
            if (raw.Side == 0 || raw.Pre >= newb)
            {
                cut = new RawHelix { E = G(l, j, newb), Pre = newb };
            }
            else if (raw.Side == 1 && raw.Pre == newb - 1)
            {
                cut = new RawHelix { E = G(l, j, newb - 1), Pre = newb - 1 };
            }
            else
            {
                int post = raw.Side == 1 ? newb - 1 - raw.Pre : newb - raw.Pre;
                var (ip, iq) = InnerStart(l, j, raw.Pre, raw.Side);
                cut = new RawHelix { E = G(l, j, raw.Pre) + raw.BulgeE + G(ip, iq, post), BulgeE = raw.BulgeE, Pre = raw.Pre, Post = post, Side = raw.Side };
            }
            return true;
        }

        /// <summary>Fills K(i,j) and C(i,j) once V(i,j) is known (spans are visited in increasing order).</summary>
        internal void FillCell(int i, int j, double[] vBuf)
        {
            int n = _n, ij = i * n + j;
            if (j - i + 1 >= Pseudoknot_MinSpan) K[ij] = ComputeKnot(i, j, out _);

            // Only the columns q ≤ j where V(i,q) / K(i,q) is finite contribute (the min is order-independent).
            if (vBuf[ij] < INF) (_vCols[i] ??= new List<int>()).Add(j);
            if (NestedKnots && K[ij] < INF) (_kCols[i] ??= new List<int>()).Add(j);

            double best = Pseudoknot_UnpairedLoopPenalty + Cget(i + 1, j);
            if (_vCols[i] is { } vc)
                foreach (int q in vc)
                    best = Math.Min(best, vBuf[i * n + q] + _m.ExteriorStem(_s, i, q) + Cget(q + 1, j));
            if (_kCols[i] is { } kc)
                foreach (int q in kc)
                    best = Math.Min(best, K[i * n + q] + Pseudoknot_ComponentPenalty + Cget(q + 1, j));
            C[ij] = best;
        }

        /// <summary>min over p of W(p−1) + K(p,j): a knot closing the exterior prefix [0..j].</summary>
        internal double BestExteriorKnot(int j, double[] w)
        {
            double best = INF;
            for (int p = 0; p + Pseudoknot_MinSpan - 1 <= j; p++)
            {
                double k = K[p * _n + j];
                if (k < INF) best = Math.Min(best, (p > 0 ? w[p - 1] : 0.0) + k);
            }
            return best;
        }

        /// <summary>Single-knot mode: the prefix fold with at most one knot, AtMostOneKnot[j].</summary>
        internal void FillExterior(int j, double[] vBuf, double[] w)
        {
            if (NestedKnots) return;
            int n = _n;
            double best = w[j];
            if (j > 0) best = Math.Min(best, AtMostOneKnot[j - 1]);
            for (int p = 0; p <= j; p++)
            {
                double v = vBuf[p * n + j];
                if (v < INF)
                    best = Math.Min(best, (p > 0 ? AtMostOneKnot[p - 1] : 0.0) + v + _m.ExteriorStem(_s, p, j));
            }
            best = Math.Min(best, BestExteriorKnot(j, w));
            AtMostOneKnot[j] = best;
        }

        // The knot spanning [i,j]: a = [i..i+α−1] with a' = [k−α'+1..k] (helix of (i,k)), b = [l..l+β−1] with
        // b' = [j−β'+1..j] (helix of (l,j), cut back by getbeta so that b ends before a' starts); α/β are the 5' strand
        // lengths, α'/β' the 3' strand lengths (they differ by the bulged nucleotide).
        // Loops: u' = [i+α+1..l−1] after the explicit unpaired nt i+α, v = [l+β..k−α'], w' = [k+1..j−β'−2] before the
        // two explicit unpaired nts j−β'−1, j−β'. A candidate whose w' would be negative is discarded (as in pknotsRG).
        private double ComputeKnot(int i, int j, out KnotChoice choice)
        {
            int n = _n;
            choice = default;
            choice.E = INF;
            double constant = Pseudoknot_InitiationPenalty + 3 * Pseudoknot_UnpairedLoopPenalty;

            int[] ends = _aEnds[i];
            for (int ke = LowerBound(ends, i + 5); ke < ends.Length && ends[ke] <= j - 4; ke++)
            {
                int k = ends[ke];
                for (int ao = 0; ao < (_relaxed ? 2 : 1); ao++)
                {
                    var a = ao == 0 ? _plain[i * n + k] : _bulged[i * n + k];
                    if (!a.Valid) continue;
                    int alpha = a.Len5, alpha3 = a.Len3, aPrime = k - alpha3 + 1;
                    double eA = constant + a.E + Pseudoknot_UnpairedLoopPenalty * (alpha3 - alpha < 0 ? alpha - alpha3 : alpha3 - alpha)
                                + _m.ExteriorStem(_s, i, k) + _m.InnerStemEnd(_s, i + alpha - 1, aPrime);

                    int[] starts = _bStarts[j];
                    for (int le = LowerBound(starts, i + alpha + 1); le < starts.Length && starts[le] <= aPrime - Pseudoknot_MinHelixPairs; le++)
                    {
                        int l = starts[le];
                        for (int bo = 0; bo < (_relaxed ? 2 : 1); bo++)
                        {
                            var raw = bo == 0 ? _plain[l * n + j] : _bulged[l * n + j];
                            if (!raw.Valid || !CutBack(raw, l, j, aPrime, out var b)) continue;
                            int beta = b.Len5, beta3 = b.Len3;
                            if (j - beta3 - 2 < k) continue;     // w' (k+1 .. j-β'-2) must not be negative

                            double e = eA + b.E + Pseudoknot_UnpairedLoopPenalty * (beta3 - beta < 0 ? beta - beta3 : beta3 - beta)
                                       + _m.ExteriorStem(_s, l, j) + _m.InnerStemEnd(_s, l + beta - 1, j - beta3 + 1)
                                       + Cget(i + alpha + 1, l - 1) + Cget(l + beta, aPrime - 1) + Cget(k + 1, j - beta3 - 2);
                            if (e < choice.E) { choice.E = e; choice.K = k; choice.L = l; choice.A = a; choice.B = b; }
                        }
                    }
                }
            }
            return choice.E;
        }

        // Index of the first element of the ascending array that is ≥ value (Length when none).
        private static int LowerBound(int[] sorted, int value)
        {
            int lo = 0, hi = sorted.Length;
            while (lo < hi)
            {
                int mid = (lo + hi) >>> 1;
                if (sorted[mid] < value) lo = mid + 1; else hi = mid;
            }
            return lo;
        }

        // Adds the pairs of a helix with outer pair (p,q).
        private static void AddHelixPairs(List<(int Position1, int Position2)> pairs, int p, int q, in RawHelix h)
        {
            for (int t = 0; t < h.Pre; t++) pairs.Add((p + t, q - t));
            if (h.Side == 0) return;
            var (ip, iq) = InnerStart(p, q, h.Pre, h.Side);
            for (int t = 0; t < h.Post; t++) pairs.Add((ip + t, iq - t));
        }

        /// <summary>Traceback of the work items 'X' (prefix with ≤ 1 knot), 'K' (knot) and 'C' (knot-loop segment).</summary>
        internal void Trace(char kind, int i, int j, Stack<(char Kind, int I, int J)> stack,
            List<(int Position1, int Position2)> pairs, double[] vBuf, double[] w)
        {
            const double EPS = Dp_TraceEps;
            int n = _n;
            if (kind == 'X')
            {
                if (j < 0) return;
                double target = AtMostOneKnot[j];
                if (Math.Abs(target - w[j]) <= EPS) { stack.Push(('W', 0, j)); return; }
                if (j > 0 && Math.Abs(target - AtMostOneKnot[j - 1]) <= EPS) { stack.Push(('X', 0, j - 1)); return; }
                for (int p = 0; p <= j; p++)
                {
                    double v = vBuf[p * n + j];
                    if (v < INF && Math.Abs(target - ((p > 0 ? AtMostOneKnot[p - 1] : 0.0) + v + _m.ExteriorStem(_s, p, j))) <= EPS)
                    {
                        if (p > 0) stack.Push(('X', 0, p - 1));
                        stack.Push(('V', p, j));
                        return;
                    }
                }
                for (int p = 0; p + Pseudoknot_MinSpan - 1 <= j; p++)
                {
                    double k = K[p * n + j];
                    if (k < INF && Math.Abs(target - ((p > 0 ? w[p - 1] : 0.0) + k)) <= EPS)
                    {
                        if (p > 0) stack.Push(('W', 0, p - 1));
                        stack.Push(('K', p, j));
                        return;
                    }
                }
                return;
            }

            if (kind == 'C')
            {
                if (j < i) return;
                double target = C[i * n + j];
                if (Math.Abs(target - (Pseudoknot_UnpairedLoopPenalty + Cget(i + 1, j))) <= EPS)
                {
                    PushLoop(stack, i + 1, j);
                    return;
                }
                for (int q = i; q <= j; q++)
                {
                    double v = vBuf[i * n + q];
                    if (v < INF && Math.Abs(target - (v + _m.ExteriorStem(_s, i, q) + Cget(q + 1, j))) <= EPS)
                    {
                        stack.Push(('V', i, q));
                        PushLoop(stack, q + 1, j);
                        return;
                    }
                    if (NestedKnots && K[i * n + q] < INF
                        && Math.Abs(target - (K[i * n + q] + Pseudoknot_ComponentPenalty + Cget(q + 1, j))) <= EPS)
                    {
                        stack.Push(('K', i, q));
                        PushLoop(stack, q + 1, j);
                        return;
                    }
                }
                return;
            }

            // kind == 'K'
            {
                ComputeKnot(i, j, out var c);
                AddHelixPairs(pairs, i, c.K, c.A);
                AddHelixPairs(pairs, c.L, j, c.B);
                PushLoop(stack, i + c.A.Len5 + 1, c.L - 1);
                PushLoop(stack, c.L + c.B.Len5, c.K - c.A.Len3);
                PushLoop(stack, c.K + 1, j - c.B.Len3 - 2);
                KnotsTraced++;
            }
        }

        private static void PushLoop(Stack<(char Kind, int I, int J)> stack, int i, int j)
        {
            if (j >= i) stack.Push(('C', i, j));
        }
    }

    #endregion
}
