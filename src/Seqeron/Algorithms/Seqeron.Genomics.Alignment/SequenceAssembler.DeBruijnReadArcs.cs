namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    private static readonly char[] DnaBases = { 'A', 'C', 'G', 'T' };

    /// <summary>
    /// Read-consecutive arcs (Velvet): the set of (k+1)-mers of the reads (and, double-stranded, of their reverse
    /// complements). Velvet's pre-graph connects two k-mers by an arc only when they are consecutive k-mers of
    /// one read (<c>preGraphConstruction.c</c> <c>connectPreNodes</c> / <c>connectPreNodeToTheNext</c>:
    /// <c>createPreArc_pg(current, next)</c> along the read); a (k-1)-overlap of two k-mers that no read spans has
    /// no arc. A (k+1)-mer is exactly such a pair of consecutive k-mers.
    /// </summary>
    private static HashSet<string> CollectReadArcs(IReadOnlyList<string?> folded, int k, bool doubleStranded)
    {
        var arcs = new HashSet<string>(StringComparer.Ordinal);
        foreach (string? read in folded)
        {
            if (read == null || read.Length <= k)
                continue;
            foreach (string w in read.AsSpan().CountKmersSpan(k + 1).Keys)
            {
                arcs.Add(w);
                if (doubleStranded)
                    arcs.Add(ReverseComplement(w));
            }
        }

        return arcs;
    }

    /// <summary>
    /// Maximal non-branching chains of the k-mer graph whose arcs are <paramref name="arcs"/> (Velvet node
    /// concatenation: A and B are merged when A has one outgoing arc, to B, and B has one ingoing arc, from A).
    /// Both arc endpoints must be in <paramref name="kmers"/>. Returned in the vertex-path form of
    /// <see cref="FindMaximalNonBranchingPaths"/> (consecutive k-mers overlap by k-1, so a chain of m k-mers
    /// is m+1 (k-1)-mers), chains first in the ordinal order of their first k-mer, then the isolated cycles
    /// (rotated to start at their smallest k-mer; reported in <paramref name="cycles"/>).
    /// </summary>
    private static List<IReadOnlyList<string>> FindReadArcPaths(
        IReadOnlyCollection<string> kmers, int k, HashSet<string> arcs, out HashSet<IReadOnlyList<string>> cycles)
    {
        var present = kmers as HashSet<string> ?? new HashSet<string>(kmers, StringComparer.Ordinal);

        List<string> Out(string a)
        {
            var r = new List<string>(2);
            foreach (char c in DnaBases)
            {
                if (arcs.Contains(a + c) && present.Contains(string.Concat(a.AsSpan(1), c.ToString())))
                    r.Add(string.Concat(a.AsSpan(1), c.ToString()));
            }

            return r;
        }

        List<string> In(string b)
        {
            var r = new List<string>(2);
            foreach (char c in DnaBases)
            {
                if (arcs.Contains(c + b) && present.Contains(string.Concat(c.ToString(), b.AsSpan(0, k - 1))))
                    r.Add(string.Concat(c.ToString(), b.AsSpan(0, k - 1)));
            }

            return r;
        }

        // next(a) = the successor chained to a (a's only out-arc, whose target has a as its only in-arc).
        string? Next(string a)
        {
            var o = Out(a);
            return o.Count == 1 && In(o[0]).Count == 1 ? o[0] : null;
        }

        string? Previous(string b)
        {
            var i = In(b);
            return i.Count == 1 && Out(i[0]).Count == 1 ? i[0] : null;
        }

        var sorted = present.Order(StringComparer.Ordinal).ToList();
        var visited = new HashSet<string>(StringComparer.Ordinal);
        var paths = new List<IReadOnlyList<string>>();
        cycles = new HashSet<IReadOnlyList<string>>();

        foreach (string a in sorted)
        {
            if (Previous(a) != null)
                continue;
            paths.Add(Chain(a, visited, null));
        }

        foreach (string a in sorted)
        {
            if (visited.Contains(a))
                continue;
            var cycle = Chain(a, visited, a); // all members are chained: an isolated cycle; `a` is the smallest unvisited
            cycles.Add(cycle);
            paths.Add(cycle);
        }

        return paths;

        List<string> Chain(string first, HashSet<string> seen, string? cycleStart)
        {
            var path = new List<string> { first[..(k - 1)] };
            string cur = first;
            while (true)
            {
                seen.Add(cur);
                path.Add(cur[1..]);
                string? next = Next(cur);
                if (next == null || (cycleStart != null && next == cycleStart))
                    break;
                cur = next;
            }

            return path;
        }
    }
}
