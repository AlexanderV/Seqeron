// RNA-PKPREDICT-001 — exhaustive reference for the single-knot search space (test-only, deliberately table-free).
//
// Enumerates EVERY nested pair set of the flanks and of the three knot loops and EVERY canonical knot
// (a·u·b·v·a'·w·b', Reeder & Giegerich 2004 rules 1-3) explicitly, scoring nested parts with the shared
// structure evaluator (`EvaluateStructureEnergy`, = ViennaRNA eval_structure + NNDB terms) and the knot with the
// documented formula. It shares no code with the dynamic programme (no chain / prefix-energy / option tables, no span order).

using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

internal sealed class PknotsRgBruteForce
{
    private const double PkInit = 9.0, Npp = 0.3;
    private readonly string _seq;
    private readonly int _n;
    private readonly byte[] _codes;
    private readonly Dictionary<(int, int), double> _flank = new();
    private readonly Dictionary<(int, int), double> _segment = new();

    internal PknotsRgBruteForce(string seq)
    {
        _seq = seq;
        _n = seq.Length;
        _codes = TurnerModel.Encode(seq);
    }

    /// <summary>
    /// Optimum of "at most one canonical H-type knot in the exterior loop, loops folded pseudoknot-free" under the
    /// pknotsRG-mfe helix rules: helix = the minimum-energy bulge-free helix of its outer pair (ties: longest;
    /// <c>stack'</c>) and, when <paramref name="relaxed"/>, also the minimum-energy helix with one 1-nt bulge
    /// (<c>stack</c>); helix b is cut back where it would overlap a' (<c>getbeta</c>); a candidate whose w' would be
    /// negative is discarded. Helices are enumerated as explicit pair lists and scored pair by pair.
    /// </summary>
    internal double SingleKnotOptimum(bool relaxed = true)
    {
        double best = FlankMin(0, _n - 1);
        var m = TurnerModel.At37;
        for (int i = 0; i < _n; i++)
            for (int j = i + 10; j < _n; j++)
                for (int k = i + 5; k < j - 3; k++)
                    foreach (var a in Options(i, k, relaxed))
                    {
                        int alpha = Len5(a), alpha3 = Len3(a), aPrime = k - alpha3 + 1;
                        for (int l = i + alpha + 1; l <= aPrime - 2; l++)
                            foreach (var braw in Options(l, j, relaxed))
                            {
                                var b = CutBack(l, j, aPrime, braw);
                                if (b == null) continue;
                                int beta = Len5(b.Value), beta3 = Len3(b.Value);
                                if (j - beta3 - 2 < k) continue;
                                double e = PkInit + 3 * Npp + Npp * (Math.Abs(alpha - alpha3) + Math.Abs(beta - beta3));
                                e += HelixEnergy(i, k, a) + HelixEnergy(l, j, b.Value);
                                e += m.ExteriorStem(_codes, i, k) + m.ExteriorStem(_codes, l, j)
                                   + m.InnerStemEnd(_codes, i + alpha - 1, aPrime)
                                   + m.InnerStemEnd(_codes, l + beta - 1, j - beta3 + 1);
                                e += Segment(i + alpha + 1, l - 1) + Segment(l + beta, aPrime - 1) + Segment(k + 1, j - beta3 - 2);
                                e += FlankMin(0, i - 1) + FlankMin(j + 1, _n - 1);
                                if (e < best) best = e;
                            }
                    }
        return best;
    }

    // helix shape: Pre pairs, optional 1-nt bulge (Side 1 = 5' strand, 2 = 3' strand), Post pairs
    internal readonly record struct Shape(int Pre, int Side, int Post);
    private static int Len5(Shape s) => s.Pre + (s.Side == 1 ? 1 : 0) + s.Post;
    private static int Len3(Shape s) => s.Pre + (s.Side == 2 ? 1 : 0) + s.Post;

    private static List<(int, int)> Pairs(int p, int q, Shape s)
    {
        var list = new List<(int, int)>();
        for (int t = 0; t < s.Pre; t++) list.Add((p + t, q - t));
        if (s.Side == 0) return list;
        int ip = s.Side == 1 ? p + s.Pre + 1 : p + s.Pre, iq = s.Side == 1 ? q - s.Pre : q - s.Pre - 1;
        for (int t = 0; t < s.Post; t++) list.Add((ip + t, iq - t));
        return list;
    }

    // Turner energy of a helix given as an explicit pair list: stack between adjacent pairs, 1-nt bulge loop otherwise.
    private double HelixEnergy(int p, int q, Shape s)
    {
        var list = Pairs(p, q, s);
        double e = 0;
        for (int t = 0; t + 1 < list.Count; t++)
            e += TurnerModel.At37.InteriorTerm(_codes, list[t].Item1, list[t].Item2, list[t + 1].Item1, list[t + 1].Item2);
        return e;
    }

    // stack': minimum-energy bulge-free helix (length >= 2, innermost pair encloses >= 3 nt); ties: the longest.
    private Shape? BestPlain(int p, int q)
    {
        Shape? best = null; double bestE = 0;
        for (int len = 2; len <= Chain(p, q); len++)
        {
            if (q - p - 2 * len + 1 < 3) continue;
            double e = HelixEnergy(p, q, new Shape(len, 0, 0));
            if (best == null || e <= bestE + 1e-9) { best = new Shape(len, 0, 0); bestE = e; }
        }
        return best;
    }

    // stack: minimum-energy helix with exactly one 1-nt bulge (>= 2 pairs before, a stack' helix behind);
    // ties: the bulge farther from the outer pair, then on the 5' strand.
    private Shape? BestBulged(int p, int q)
    {
        Shape? best = null; double bestE = 0;
        for (int pre = Chain(p, q); pre >= 2; pre--)
            for (int side = 1; side <= 2; side++)
            {
                int ip = side == 1 ? p + pre + 1 : p + pre, iq = side == 1 ? q - pre : q - pre - 1;
                if (ip >= iq || !TurnerModel.CanPair(_codes[ip], _codes[iq])) continue;
                var inner = BestPlain(ip, iq);
                if (inner == null) continue;
                var shape = new Shape(pre, side, inner.Value.Pre);
                double e = HelixEnergy(p, q, shape);
                if (best == null || e < bestE - 1e-9) { best = shape; bestE = e; }
            }
        return best;
    }

    private List<Shape> Options(int p, int q, bool relaxed)
    {
        var list = new List<Shape>();
        var plain = BestPlain(p, q);
        if (plain != null) list.Add(plain.Value);
        if (relaxed && BestBulged(p, q) is Shape bulged) list.Add(bulged);
        return list;
    }

    // getbeta: cut helix b back so that its 5' strand ends before a' starts (index aPrime); energy is re-derived from the cut pair list.
    private static Shape? CutBack(int l, int j, int aPrime, Shape raw)
    {
        int newb = aPrime - l;
        if (newb < 2) return null;
        if (Len5(raw) <= newb) return raw;
        if (raw.Side == 0 || raw.Pre >= newb) return new Shape(newb, 0, 0);
        if (raw.Side == 1 && raw.Pre == newb - 1) return new Shape(newb - 1, 0, 0);
        return raw.Side == 1 ? new Shape(raw.Pre, 1, newb - 1 - raw.Pre) : new Shape(raw.Pre, 2, newb - raw.Pre);
    }

    // number of consecutive pairs (p,q),(p+1,q-1),… (strands must not meet)
    private int Chain(int p, int q)
    {
        int t = 0;
        while (p + t < q - t && TurnerModel.CanPair(_codes[p + t], _codes[q - t])) t++;
        return t;
    }

    // min over all nested pair sets inside [lo,hi] of the structure energy (exterior loop, unpaired nucleotides free)
    private double FlankMin(int lo, int hi)
    {
        if (hi < lo) return 0.0;
        if (_flank.TryGetValue((lo, hi), out double v)) return v;
        double best = double.MaxValue;
        foreach (var set in AllNested(lo, hi))
            best = Math.Min(best, Evaluate(set));
        return _flank[(lo, hi)] = best;
    }

    // knot-loop segment: min over nested sets of structure energy + 0.3 per unpaired nucleotide
    private double Segment(int lo, int hi)
    {
        if (hi < lo) return 0.0;
        if (_segment.TryGetValue((lo, hi), out double v)) return v;
        double best = double.MaxValue;
        foreach (var set in AllNested(lo, hi))
            best = Math.Min(best, Evaluate(set) + Npp * (hi - lo + 1 - 2 * set.Count));
        return _segment[(lo, hi)] = best;
    }

    private double Evaluate(List<(int, int)> set)
    {
        var db = new char[_n];
        Array.Fill(db, '.');
        foreach (var (a, b) in set) { db[a] = '('; db[b] = ')'; }
        return RnaSecondaryStructure.EvaluateStructureEnergy(_seq, new string(db));
    }

    private IEnumerable<List<(int, int)>> AllNested(int lo, int hi)
    {
        if (hi < lo) { yield return new List<(int, int)>(); yield break; }
        foreach (var rest in AllNested(lo + 1, hi)) yield return rest;           // lo unpaired
        for (int q = lo + 4; q <= hi; q++)                                       // lo pairs with q (hairpin >= 3)
        {
            if (!TurnerModel.CanPair(_codes[lo], _codes[q])) continue;
            foreach (var inner in AllNested(lo + 1, q - 1))
                foreach (var after in AllNested(q + 1, hi))
                {
                    var set = new List<(int, int)>(inner.Count + after.Count + 1) { (lo, q) };
                    set.AddRange(inner);
                    set.AddRange(after);
                    yield return set;
                }
        }
    }
}
