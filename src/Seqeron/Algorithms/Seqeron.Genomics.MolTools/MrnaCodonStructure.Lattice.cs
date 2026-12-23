using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.MolTools;

/// <summary>
/// The design space of <see cref="MrnaCodonStructure"/>: a deterministic automaton over the nucleotides A, C, G, U whose
/// start-to-end paths are exactly the synonymous codings of a protein (Zhang et al. 2023, Methods "DFA representations ...":
/// D(p) = D(p0) o D(p1) o ... o D(STOP), at most two states per position). A fixed sequence is the one-path lattice.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Position k (0-based) has the edges <c>EdgeStart[k] .. EdgeStart[k+1]-1</c>; an edge leaves node <c>From</c> of boundary k and enters
/// node <c>To</c> of boundary k+1 with the nucleotide <c>Label</c> (0 A, 1 C, 2 G, 3 U). The nodes of a codon lattice are the codon
/// prefixes, so the codon of an edge at the third position is determined by (node, label); the codon cost
/// <c>-lambda ln w(codon)</c> sits on that edge (the telescoping edge weights of the paper, Methods eq. 7).
/// </remarks>
internal sealed class MrnaCodingLattice
{
    internal const double Inf = 1e18;

    private readonly bool _codon;
    private readonly byte[][] _nodeKey = [];       // per boundary: codon prefix key of each node
    private readonly double[][] _comp = [];        // per boundary: cheapest completion of the codon from each node
    private readonly double[] _cminPrefix = [];    // sum of the cheapest codon cost over codons 0..m-1

    internal int Length { get; }

    internal int[] EdgeStart { get; }

    internal byte[] Label { get; }

    internal byte[] From { get; }

    internal byte[] To { get; }

    internal double[] Weight { get; }

    internal byte[] NodeCount { get; }

    private MrnaCodingLattice(int length, bool codon, int edgeTotal)
    {
        Length = length;
        _codon = codon;
        EdgeStart = new int[length + 2];
        Label = new byte[edgeTotal];
        From = new byte[edgeTotal];
        To = new byte[edgeTotal];
        Weight = new double[edgeTotal];
        NodeCount = new byte[length + 1];
    }

    private MrnaCodingLattice(int length, byte[][] nodeKey, double[][] comp, double[] cminPrefix, int edgeTotal)
        : this(length, true, edgeTotal)
    {
        _nodeKey = nodeKey;
        _comp = comp;
        _cminPrefix = cminPrefix;
    }

    internal int EdgeCount(int k) => EdgeStart[k + 1] - EdgeStart[k];

    /// <summary>The one-path lattice of a fixed sequence (letter codes 0..3).</summary>
    internal static MrnaCodingLattice ForSequence(ReadOnlySpan<byte> letters)
    {
        int n = letters.Length;
        var lat = new MrnaCodingLattice(n, false, n);
        for (int k = 0; k < n; k++)
        {
            lat.EdgeStart[k] = k;
            lat.Label[k] = letters[k];
        }
        lat.EdgeStart[n] = n;
        lat.EdgeStart[n + 1] = n;
        Array.Fill(lat.NodeCount, (byte)1);
        return lat;
    }

    /// <summary>
    /// The lattice of all codings of a protein: <paramref name="families"/>[m] lists the allowed codons of residue m as letter triples with
    /// their costs.
    /// </summary>
    internal static MrnaCodingLattice ForCodons(IReadOnlyList<IReadOnlyList<(int B0, int B1, int B2, double Cost)>> families)
    {
        int codons = families.Count;
        int n = 3 * codons;
        var nodeKey = new byte[n + 1][];
        var comp = new double[n + 1][];
        var cmin = new double[codons + 1];
        int edgeTotal = 0;
        var perPosEdges = new List<(int From, int To, int Label, double W)>[n];

        for (int m = 0; m < codons; m++)
        {
            var fam = families[m];
            int[] firsts = fam.Select(c => c.B0).Distinct().OrderBy(x => x).ToArray();
            int[] seconds = fam.Select(c => c.B0 * 4 + c.B1).Distinct().OrderBy(x => x).ToArray();
            nodeKey[3 * m] = [0];
            nodeKey[3 * m + 1] = firsts.Select(x => (byte)x).ToArray();
            nodeKey[3 * m + 2] = seconds.Select(x => (byte)x).ToArray();
            comp[3 * m] = [fam.Min(c => c.Cost)];
            comp[3 * m + 1] = firsts.Select(f => fam.Where(c => c.B0 == f).Min(c => c.Cost)).ToArray();
            comp[3 * m + 2] = seconds.Select(s => fam.Where(c => c.B0 * 4 + c.B1 == s).Min(c => c.Cost)).ToArray();
            cmin[m + 1] = cmin[m] + comp[3 * m][0];

            perPosEdges[3 * m] = firsts.Select((f, idx) => (0, idx, f, 0.0)).ToList();
            perPosEdges[3 * m + 1] = seconds.Select(s => (Array.IndexOf(firsts, s / 4), Array.IndexOf(seconds, s), s % 4, 0.0)).ToList();
            perPosEdges[3 * m + 2] = fam
                .OrderBy(c => c.B0 * 4 + c.B1).ThenBy(c => c.B2)
                .Select(c => (Array.IndexOf(seconds, c.B0 * 4 + c.B1), 0, c.B2, c.Cost)).ToList();
        }
        nodeKey[n] = [0];
        comp[n] = [0.0];

        for (int k = 0; k < n; k++) edgeTotal += perPosEdges[k].Count;
        var lat = new MrnaCodingLattice(n, nodeKey, comp, cmin, edgeTotal);
        int e = 0;
        for (int k = 0; k < n; k++)
        {
            lat.EdgeStart[k] = e;
            foreach (var (from, to, label, w) in perPosEdges[k])
            {
                lat.From[e] = (byte)from;
                lat.To[e] = (byte)to;
                lat.Label[e] = (byte)label;
                lat.Weight[e] = w;
                e++;
            }
        }
        lat.EdgeStart[n] = e;
        lat.EdgeStart[n + 1] = e;
        for (int k = 0; k <= n; k++) lat.NodeCount[k] = (byte)nodeKey[k].Length;
        return lat;
    }

    /// <summary>
    /// Cheapest total weight of the positions u .. v-1 given that the path is at node <paramref name="a"/> of boundary u and at node
    /// <paramref name="b"/> of boundary v (infinite when no such path exists). Weights are placed on the third codon position, so a
    /// partly covered codon at the right end contributes nothing and one at the left end contributes its cheapest completion.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal double FreeCost(int u, int a, int v, int b)
    {
        if (u > v) return Inf;
        if (u == v) return a == b ? 0.0 : Inf;
        if (!_codon) return 0.0;
        int mu = u / 3, mv = v / 3;
        if (mu == mv)
        {
            // Same codon: node a must be a prefix of node b (keys: 1 letter at offset 1, 2 letters at offset 2).
            int tu = u - 3 * mu;
            if (tu == 0) return 0.0;
            int ka = _nodeKey[u][a], kb = _nodeKey[v][b];
            bool prefix = tu == 1 ? kb / 4 == ka : ka == kb;
            return prefix ? 0.0 : Inf;
        }
        return _comp[u][a] + (_cminPrefix[mv] - _cminPrefix[mu + 1]);
    }
}
