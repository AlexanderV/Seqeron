using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.MolTools;

/// <summary>
/// Dangle-free Turner 2004 loop energies (ViennaRNA <c>dangles = 0</c>, 37 degrees C) as dense tables for the lattice folder of
/// <see cref="MrnaCodonStructure"/>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <para>
/// Zhang et al. (2023) Nature 621:396, Methods "Left-to-right dynamic programming": the Turner nearest-neighbour model of
/// LinearFold / ViennaRNA "except for the dangling ends, which do not contribute stability in LinearDesign".
/// </para>
/// <para>
/// Composition from public primitives only (no edit of <see cref="RnaSecondaryStructure"/> or the Turner parameter classes):
/// stack and bulge loops, the interior-loop size terms and the hairpin terms are read once from
/// <see cref="RnaSecondaryStructure.CalculateInternalLoopEnergy"/>, <see cref="RnaSecondaryStructure.LoopEvaluator"/> and
/// <see cref="RnaSecondaryStructure.CalculateMultibranchLoopEnergy(int, int, bool, double, double)"/>; the tabulated 1x1 / 1x2 / 2x2
/// and mismatch terms from <see cref="Turner2004InteriorLoopTables"/>; the terminal AU/GU penalty from
/// <see cref="Turner2004Parameters"/>. Four NNDB-only rules of the repository's loop evaluator that ViennaRNA does not apply
/// (special G.U hairpin closure, all-C hairpin loops, the single-nucleotide bulge degeneracy and special-C bulge bonus, the
/// special GGUC three-stack) are NOT part of this model: ViennaRNA <c>dangles = 0</c> is the oracle (assumption A2 of the TestSpec).
/// </para>
/// </remarks>
internal static class MrnaDanglefreeEnergy
                {
    /// <summary>Largest unpaired count of a bulge / interior loop (ViennaRNA <c>MAXLOOP</c>).</summary>
    internal const int MaxLoop = 30;

    private const string Letters = "ACGU";

    /// <summary>Pair type 1..6 (CG GC GU UG AU UA) of two letter codes (0..3), 0 when the bases cannot pair.</summary>
    internal static readonly byte[] PairTable = BuildPairTable();

    private static readonly double[] StackTable = new double[49];

    // Interior-loop mismatch terms (centi-kcal/mol) by class (0 generic, 1 = 1xn, 2 = 2x3), pair type 1..6, bases 1..4 (A C G U).
    // Read from Turner2004InteriorLoopTables and corrected at the entries where the repository's NNDB values differ from the
    // ViennaRNA 2.8.0 parameter file (mismatch_interior, mismatch_interior_23): the G.G and U.U first mismatches (TestSpec A2, oracle decides).
    private static readonly int[][] InteriorMismatch = BuildInteriorMismatch();

    private static int[][] BuildInteriorMismatch()
    {
        var t = new int[3][];
        for (int k = 0; k < 3; k++) t[k] = new int[7 * 25];
        for (int type = 1; type <= 6; type++)
            for (int x = 1; x <= 4; x++)
                for (int y = 1; y <= 4; y++)
                {
                    t[0][type * 25 + x * 5 + y] = Turner2004InteriorLoopTables.MismatchInterior(type, x, y);
                    t[1][type * 25 + x * 5 + y] = Turner2004InteriorLoopTables.Mismatch1nInterior(type, x, y);
                    t[2][type * 25 + x * 5 + y] = Turner2004InteriorLoopTables.Mismatch23Interior(type, x, y);
                }
        // (class, type, x, y, ViennaRNA value)
        int[][] patch =
        [
            [0, 1, 3, 3, -100], [2, 1, 3, 3, -70], [0, 1, 4, 4, -60], [2, 1, 4, 4, -30],
            [0, 2, 3, 3, -100], [2, 2, 3, 3, -70], [0, 2, 4, 4, -60], [2, 2, 4, 4, -30],
            [2, 3, 3, 1, -40], [0, 3, 3, 3, -30], [2, 3, 3, 3, 0], [0, 3, 4, 4, 10], [2, 3, 4, 4, 40],
            [0, 4, 3, 3, -30], [2, 4, 3, 3, 0], [0, 4, 4, 4, 10], [2, 4, 4, 4, 40],
            [2, 5, 3, 1, -40], [0, 5, 3, 3, -30], [2, 5, 3, 3, 0], [0, 5, 4, 4, 10], [2, 5, 4, 4, 40],
            [0, 6, 3, 3, -30], [2, 6, 3, 3, 0], [0, 6, 4, 4, 10], [2, 6, 4, 4, 40],
        ];
        foreach (int[] e in patch) t[e[0]][e[1] * 25 + e[2] * 5 + e[3]] = e[4];
        return t;
    }

    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static int Mm(int kind, int type, int x, int y) => InteriorMismatch[kind][type * 25 + x * 5 + y];
    private static readonly double[] BulgeTable = new double[(MaxLoop + 1) * 49];
    private static readonly double[] GenericSize = new double[(MaxLoop + 1) * (MaxLoop + 1)];
    // Special loops exist for m = 3, 4, 6 only: per m a table over the 2(m+2) bits of closing pair + loop.
    private static readonly double[][] HairpinSmall = BuildSmallTables();

    private static readonly char[] RepFive = ['\0', 'C', 'G', 'G', 'U', 'A', 'U'];
    private static readonly char[] RepThree = ['\0', 'G', 'C', 'U', 'G', 'U', 'A'];

    /// <summary>Multibranch closing constant a (kcal/mol).</summary>
    internal static readonly double MlClosing;

    /// <summary>Multibranch per-helix constant c (kcal/mol).</summary>
    internal static readonly double MlIntern;

    /// <summary>Terminal AU/GU penalty per helix end (kcal/mol): ViennaRNA 2.8.0 rna_turner2004.par Misc TerminalAU = 50 (the repository's NNDB constant is 0.45; the oracle decides, TestSpec A2).</summary>
    internal const double TerminalAu = 0.5;

    static MrnaDanglefreeEnergy()
    {
        double e3 = RnaSecondaryStructure.CalculateMultibranchLoopEnergy(3, 0);
        double e4 = RnaSecondaryStructure.CalculateMultibranchLoopEnergy(4, 0);
        MlIntern = Math.Round(e4 - e3, 2);
        MlClosing = Math.Round(e3 - 3 * MlIntern, 2);

        for (int t1 = 1; t1 <= 6; t1++)
        {
            for (int t2 = 1; t2 <= 6; t2++)
            {
                double rawStack = Loop(0, 0, t1, t2);
                // The repository carries the NNDB / RNAstructure stacks at 0.01 kcal/mol; the ViennaRNA 2.8.0 parameter file (the oracle)
                // carries the same values rounded to 0.1 (e.g. -3.26 -> -3.3, -0.55 -> -0.6): rounded here (TestSpec A2).
                double stack = Math.Round(rawStack, 1, MidpointRounding.AwayFromZero);
                StackTable[t1 * 7 + t2] = stack;
                for (int s = 1; s <= MaxLoop; s++)
                {
                    double e = Loop(s, 0, t1, t2);
                    if (s == 1) e += stack - rawStack; // single-nucleotide bulge: init + stacking as if absent
                    if (s > 1)
                    {
                        int auEnds = Convert.ToInt32(IsAuGu(t1)) + Convert.ToInt32(IsAuGu(t2));
                        e += (TerminalAu - Turner2004Parameters.TerminalAuGuPenalty) * auEnds;
                    }
                    BulgeTable[s * 49 + t1 * 7 + t2] = Math.Round(e, 2);
                }
            }
        }

        // R(n1, n2): size part of a generic interior loop = total - the two mismatch terms (reference bases A, A, A, A; outer CG, inner CG).
        for (int n1 = 1; n1 <= MaxLoop; n1++)
        {
            for (int n2 = 1; n1 + n2 <= MaxLoop; n2++)
            {
                if (IsTabulated(n1, n2)) continue;
                double total = Loop(n1, n2, 1, 1);
                int mm = MismatchOf(n1, n2, 1, 0, 0) + MismatchOf(n1, n2, 2, 0, 0); // outer type 1 (CG), inner read type 2 (GC)
                GenericSize[n1 * (MaxLoop + 1) + n2] = Math.Round(total - mm / 100.0, 2);
            }
        }
    }

    private static double[][] BuildSmallTables()
    {
        var t = new double[7][];
        foreach (int m in new[] { 3, 4, 6 })
        {
            t[m] = new double[1 << (2 * (m + 2))];
            Array.Fill(t[m], double.NaN);
        }
        return t;
    }

    private static byte[] BuildPairTable()
    {
        var t = new byte[16];
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++)
            {
                int pt = Turner2004InteriorLoopTables.PairType(Letters[a], Letters[b]);
                t[a * 4 + b] = (byte)(pt == 7 ? 0 : pt);
            }
        return t;
    }

    /// <summary>Type of the reversed pair (CG &lt;-&gt; GC, GU &lt;-&gt; UG, AU &lt;-&gt; UA).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static int Reverse(int type) => ((type - 1) ^ 1) + 1;

    /// <summary>True for the pair types carrying the terminal AU/GU penalty (GU, UG, AU, UA).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static bool IsAuGu(int type) => type >= 3;

    private static double Loop(int n1, int n2, int t1, int t2)
    {
        // Outer pair (i,j) of type t1, inner pair (p,q) written 5'->3' with forward type t2; every mismatch base is A (neutral: no special-C bulge).
        return RnaSecondaryStructure.CalculateInternalLoopEnergy(n1, n2, RepFive[t1], RepThree[t1], RepFive[t2], RepThree[t2], 'A', 'A', 'A', 'A');
    }

    private static bool IsTabulated(int n1, int n2)
    {
        int ns = Math.Min(n1, n2), nl = Math.Max(n1, n2);
        return ns == 1 && nl <= 2 || ns == 2 && nl == 2;
    }

    // Mismatch term (dcal) of one loop end in the class of the loop (1xn, 2x3 or generic); base codes 1..4.
    private static int MismatchOf(int n1, int n2, int type, int x, int y)
    {
        int ns = Math.Min(n1, n2), nl = Math.Max(n1, n2);
        x++;
        y++;
        if (ns == 1) return Mm(1, type, x, y);
        if (ns == 2 && nl == 3) return Mm(2, type, x, y);
        return Mm(0, type, x, y);
    }

    /// <summary>Stack of the pair of type <paramref name="t1"/> over the pair (p,q) of forward type <paramref name="tf2"/>.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static double Stack(int t1, int tf2) => StackTable[t1 * 7 + tf2];

    /// <summary>Bulge loop of <paramref name="size"/> unpaired bases between the pair of type t1 and the inner pair of forward type tf2.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static double Bulge(int size, int t1, int tf2) => BulgeTable[size * 49 + t1 * 7 + tf2];

    /// <summary>
    /// Interior loop with n1, n2 &gt;= 1 unpaired bases: t1 = type of (i,j), t2 = type of (q,p) (the inner pair read from the loop);
    /// f, g, h, l = letters at i+1, p-1, q+1, j-1.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static double Interior(int n1, int n2, int t1, int t2, int f, int g, int h, int l)
    {
        int ns = Math.Min(n1, n2), nl = Math.Max(n1, n2);
        int si1 = f + 1, sp1 = g + 1, sq1 = h + 1, sj1 = l + 1;
        if (ns == 1)
        {
            if (nl == 1) return Turner2004InteriorLoopTables.Int11(t1, t2, si1, sj1) / 100.0;
            if (nl == 2)
                return (n1 == 1
                    ? Turner2004InteriorLoopTables.Int21(t1, t2, si1, sq1, sj1)
                    : Turner2004InteriorLoopTables.Int21(t2, t1, sq1, si1, sp1)) / 100.0;
            return GenericSize[n1 * (MaxLoop + 1) + n2]
                + (Mm(1, t1, si1, sj1) + Mm(1, t2, sq1, sp1)) / 100.0;
        }
        if (ns == 2 && nl == 2) return Turner2004InteriorLoopTables.Int22(t1, t2, si1, sp1, sq1, sj1) / 100.0;
        if (ns == 2 && nl == 3)
            return GenericSize[n1 * (MaxLoop + 1) + n2]
                + (Mm(2, t1, si1, sj1) + Mm(2, t2, sq1, sp1)) / 100.0;
        return GenericSize[n1 * (MaxLoop + 1) + n2]
            + (Mm(0, t1, si1, sj1) + Mm(0, t2, sq1, sp1)) / 100.0;
    }

    /// <summary>Hairpin loop of m = 5 or m &gt;= 7 unpaired bases (no special tri/tetra/hexaloop) from the first and last loop base.</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static double HairpinGeneric(int t, int f, int l, int m)
        => HairpinInit(m) + HairpinMismatch[((t - 1) * 4 + f) * 4 + l] / 100.0;

    // ViennaRNA 2.8.0 rna_turner2004.par "mismatch_hairpin" (dangles-independent), centi-kcal/mol, for pair types CG GC GU UG AU UA and
    // first / last loop base A C G U. The repository's NNDB composition (terminal mismatch + hairpin bonuses + 0.45 AU/GU) differs from
    // it by +0.05 (AU/GU closing: 0.5 in the parameter file) and in one UA entry; the oracle decides (TestSpec A2).
    private static readonly int[] HairpinMismatch =
    [
        -150, -150, -140, -150, -100, -110, -100, -80, -230, -150, -240, -150, -100, -140, -100, -210,
        -110, -150, -130, -150, -110, -70, -110, -50, -250, -150, -220, -150, -110, -100, -110, -160,
        20, -50, -30, -50, -10, -20, -10, -20, -100, -50, -110, -50, -10, -30, -10, -100,
        -50, -30, -60, -30, -20, -10, -20, 0, -90, -30, -110, -30, -20, -10, -20, -90,
        -30, -50, -30, -50, -10, -20, -10, -20, -120, -50, -110, -50, -10, -30, -10, -120,
        -50, -30, -50, -30, -20, -10, -20, 0, -150, -30, -150, -30, -20, -10, -20, -90,
    ];

    // Hairpin initiation (Turner2004Parameters.HairpinLoopInitiation, 3..30); beyond 30 ViennaRNA extrapolates with lxc = 107.856
    // centi-kcal per ln unit, truncated to whole centi-kcal.
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    private static double HairpinInit(int m)
    {
        if (m <= 30) return Turner2004Parameters.HairpinLoopInitiation[m];
        return Turner2004Parameters.HairpinLoopInitiation[30] + Math.Truncate(107.856 * Math.Log(m / 30.0)) / 100.0;
    }

    /// <summary>Exact hairpin energy of a loop of m = 3, 4 or 6 unpaired bases (special tri/tetra/hexaloops depend on every loop base).</summary>
    [MethodImpl(MethodImplOptions.AggressiveOptimization)]
    internal static double HairpinSmallLoop(int c5, ReadOnlySpan<int> loop, int c3)
    {
        int m = loop.Length;
        int key = c5;
        foreach (int x in loop) key = key * 4 + x;
        key = key * 4 + c3;
        double[] table = HairpinSmall[m];
        double v = table[key];
        if (!double.IsNaN(v)) return v;
        var sb = new System.Text.StringBuilder(m + 2);
        sb.Append(Letters[c5]);
        foreach (int x in loop) sb.Append(Letters[x]);
        sb.Append(Letters[c3]);
        if (Turner2004Parameters.SpecialHairpinLoops.TryGetValue(sb.ToString(), out double special)) v = special;
        else if (m == 3) v = HairpinInit(3) + (IsAuGu(PairTable[c5 * 4 + c3]) ? TerminalAu : 0.0);
        else v = HairpinGeneric(PairTable[c5 * 4 + c3], loop[0], loop[m - 1], m);
        table[key] = v;
        return v;
    }
}
