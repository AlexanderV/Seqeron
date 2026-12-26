namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The HSP filters of NCBI BLAST+ 2.12 that <c>blastp</c> exposes as <c>-culling_limit</c> (<c>hspfilter_culling.c</c>), <c>-best_hit_overhang</c> /
/// <c>-best_hit_score_edge</c> (<c>hspfilter_besthit.c</c>) and <c>-subject_besthit</c> (<c>Blast_HSPListSubjectBestHit</c> of <c>blast_hits.c</c>),
/// ported line by line: the culling tree with its merit counters, the best-hit sorted list with the overhang and score-edge tests. The
/// filters run twice in a search (the preliminary stage on the score-only HSPs of every subject in scan order, and after the traceback on the
/// final HSPs ordered by E-value), exactly as <c>CSetupFactory::CreateHspWriter / CreateHspPipe</c> install them; <see cref="BlastProteinSearch"/>
/// calls them. All coordinates are 0-based query offsets, <c>End</c> exclusive.
/// </summary>
public static class BlastHspFilters
{
    /// <summary>One HSP as the filters see it.</summary>
    /// <param name="Payload">The caller's HSP object, returned unchanged for the survivors.</param>
    /// <param name="SubjectId">Ordinal id of the subject (<c>sid</c>).</param>
    /// <param name="Begin">Query offset of the HSP.</param>
    /// <param name="End">Query end of the HSP (exclusive).</param>
    /// <param name="Score">HSP score.</param>
    /// <param name="SubjectOffset">Subject offset (the last tie-break of the culling test).</param>
    /// <param name="EValue">HSP E-value (the best-hit test).</param>
    public sealed record Item<T>(T Payload, int SubjectId, int Begin, int End, int Score, int SubjectOffset, double EValue);

    /// <summary><c>kBestHit_OverhangDflt</c>.</summary>
    public const double BestHitOverhangDefault = 0.1;

    /// <summary><c>kBestHit_ScoreEdgeDflt</c>.</summary>
    public const double BestHitScoreEdgeDefault = 0.1;

    /// <summary><c>DEFAULT_SUBJECT_BESTHIT_PROT_MAX_RANGE_DIFF</c>.</summary>
    public const int SubjectBestHitRangeDifference = 3;

    // ------------------------------------------------------------------ culling (hspfilter_culling.c)

    private sealed class Linked<T>(Item<T> item, int merit)
    {
        public Item<T> Item { get; } = item;
        public int Merit { get; set; } = merit;
        public Linked<T>? Next { get; set; }
    }

    private sealed class CNode<T>
    {
        public int Begin;
        public int End;
        public CNode<T>? Left;
        public CNode<T>? Right;
        public Linked<T>? List;
    }

    // s_DominateTest: does p dominate y (is y enveloped by p to the culling criterion)
    private static bool Dominates<T>(Linked<T> p, Linked<T> y)
    {
        long b1 = p.Item.Begin, b2 = y.Item.Begin, e1 = p.Item.End, e2 = y.Item.End;
        long s1 = p.Item.Score, s2 = y.Item.Score;
        long l1 = e1 - b1, l2 = e2 - b2;
        long overlap = Math.Min(e1, e2) - Math.Max(b1, b2);
        if (2 * overlap < l2)
            return false;
        long d = (4 * s1 * l1) + (2 * s1 * l2) - (2 * s2 * l1) - (4 * s2 * l2);
        if ((s1 == s2 && b1 == b2 && l1 == l2) || d == 0)
        {
            if (s1 != s2)
                return s1 > s2;
            if (p.Item.SubjectId != y.Item.SubjectId)
                return p.Item.SubjectId < y.Item.SubjectId;
            return p.Item.SubjectOffset <= y.Item.SubjectOffset;
        }
        return d >= 0;
    }

    private static bool FullPass<T>(Linked<T>? list, Linked<T> y)
    {
        for (var p = list; p is not null; p = p.Next)
        {
            if (Dominates(p, y))
            {
                y.Merit--;
                if (y.Merit <= 0)
                    return false;
            }
        }
        return true;
    }

    private static int ProcessList<T>(ref Linked<T>? list, Linked<T> y)
    {
        int num = 0;
        var p = list;
        var q = p;
        while (p is not null)
        {
            ++num;
            var r = p;
            p = p.Next;
            if (!ReferenceEquals(r, y) && Dominates(y, r))
            {
                r.Merit--;
                if (r.Merit <= 0)
                {
                    if (ReferenceEquals(r, list))
                    {
                        list = p;
                        q = p;
                    }
                    else
                    {
                        q!.Next = p;
                    }
                    --num;
                }
                else
                {
                    q = r;
                }
            }
            else
            {
                q = r;
            }
        }
        return num;
    }

    private static int MarkDownList<T>(ref Linked<T>? list)
    {
        int num = 0;
        var p = list;
        var q = p;
        while (p is not null)
        {
            ++num;
            var r = p;
            p = p.Next;
            r.Merit--;
            if (r.Merit <= 0)
            {
                if (ReferenceEquals(r, list))
                {
                    list = p;
                    q = p;
                }
                else
                {
                    q!.Next = p;
                }
                --num;
            }
            else
            {
                q = r;
            }
        }
        return num;
    }

    private static void MarkDownTree<T>(ref CNode<T>? node)
    {
        if (node is null)
            return;
        MarkDownTree(ref node.Left);
        MarkDownTree(ref node.Right);
        if (MarkDownList(ref node.List) <= 0 && node.Left is null && node.Right is null)
            node = null;
    }

    private static void ProcessTree<T>(ref CNode<T>? node, Linked<T> x)
    {
        if (node is null)
            return;
        if (x.Item.Begin <= node.Begin && x.Item.End >= node.End)
        {
            MarkDownTree(ref node);
            return;
        }
        if (node.Left is null && node.Right is null)
        {
            if (ProcessList(ref node.List, x) <= 0)
                node = null;
            return;
        }
        int midpoint = (node.Begin + node.End) / 2;
        if (x.Item.End < midpoint)
        {
            ProcessTree(ref node.Left, x);
        }
        else if (x.Item.Begin > midpoint)
        {
            ProcessTree(ref node.Right, x);
        }
        else
        {
            ProcessTree(ref node.Left, x);
            ProcessTree(ref node.Right, x);
            if (ProcessList(ref node.List, x) <= 0 && node.Left is null && node.Right is null)
                node = null;
        }
    }

    private static void ForkChildren<T>(CNode<T> node)
    {
        var p = node.List;
        var q = p;
        int midpoint = (node.Begin + node.End) / 2;
        while (p is not null)
        {
            CNode<T>? child = null;
            var r = p;
            if (p.Item.End < midpoint)
            {
                node.Left ??= new CNode<T> { Begin = node.Begin, End = midpoint };
                child = node.Left;
            }
            else if (p.Item.Begin > midpoint)
            {
                node.Right ??= new CNode<T> { Begin = midpoint, End = node.End };
                child = node.Right;
            }
            p = p.Next;
            if (child is not null)
            {
                if (ReferenceEquals(r, node.List))
                {
                    node.List = p;
                    q = p;
                }
                else
                {
                    q!.Next = p;
                }
                r.Next = child.List;
                child.List = r;
            }
            else
            {
                q = r;
            }
        }
    }

    private static void SaveHsp<T>(CNode<T> tree, Item<T> a, int merit)
    {
        const int hspsToFork = 20;
        var candidate = new Linked<T>(a, merit);
        CNode<T>? current = tree;
        CNode<T> node = tree;
        while (current is not null)
        {
            if (!FullPass(current.List, candidate))
                return;
            int midpoint = (current.Begin + current.End) / 2;
            node = current;
            if (a.End < midpoint)
                current = current.Left;
            else if (a.Begin > midpoint)
                current = current.Right;
            else
                break;
        }
        var x = new Linked<T>(a, candidate.Merit) { Next = node.List };
        node.List = x;
        if (node.Left is null && node.Right is null)
        {
            if (ProcessList(ref node.List, x) >= hspsToFork)
                ForkChildren(node);
            return;
        }
        ProcessList(ref node.List, x);
        ProcessTree(ref node.Left, x);
        ProcessTree(ref node.Right, x);
        return;
    }

    private static void Rip<T>(CNode<T>? node, List<Item<T>> into)
    {
        if (node is null)
            return;
        for (var p = node.List; p is not null; p = p.Next)
            into.Add(p.Item);
        Rip(node.Left, into);
        Rip(node.Right, into);
    }

    /// <summary>
    /// <c>s_BlastHSPCullingRun</c> over a stream of HSPs (in the order the stream delivers them) of one query of length <paramref name="queryLength"/>:
    /// an HSP survives unless at least <paramref name="cullingMax"/> HSPs dominate it (<c>BlastHSPCullingParams.culling_max</c>; the preliminary
    /// writer raises a limit above 1 by 3, the post-traceback pipe uses the option itself). Returns the survivors in the order
    /// <c>s_RipHSPOffCTree</c> collects them.
    /// </summary>
    public static List<Item<T>> Culling<T>(IEnumerable<Item<T>> stream, int queryLength, int cullingMax)
    {
        var tree = new CNode<T> { Begin = 0, End = queryLength };
        foreach (var item in stream)
            SaveHsp(tree, item, cullingMax);
        var survivors = new List<Item<T>>();
        Rip(tree, survivors);
        return survivors;
    }

    // ------------------------------------------------------------------ best hit (hspfilter_besthit.c)

    private sealed class BestNode<T>(Item<T> item, int begin, int end, int length)
    {
        public Item<T> Item { get; } = item;
        public int Begin { get; } = begin;
        public int End { get; } = end;
        public int Length { get; } = length;
        public BestNode<T>? Next { get; set; }
    }

    /// <summary>
    /// <c>s_BlastHSPBestHitRun</c> over a stream of HSPs of one query of length <paramref name="queryLength"/> (protein, one strand): a new HSP A is dropped when an
    /// older HSP B covers A (to the <paramref name="overhang"/>, B.End &gt;= A.End and B.Begin &lt;= A.Begin), has an E-value not above A's and a score per
    /// column above A's by the <paramref name="scoreEdge"/>; otherwise it removes every older HSP that it covers in the same sense, and is inserted into the list
    /// sorted by begin. Returns the survivors in list order. (The program's periodic export / import of the list changes nothing observable.)
    /// </summary>
    public static List<Item<T>> BestHit<T>(IEnumerable<Item<T>> stream, int queryLength, double overhang, double scoreEdge)
    {
        BestNode<T>? best = null;
        double paramOverhang = overhang;
        double paramS = 1.0 - scoreEdge;
        foreach (var hit in stream)
        {
            int begin = hit.Begin;
            int lenA = hit.End - hit.Begin;
            int end = begin + lenA;
            int scoreA = hit.Score;
            double evalueA = hit.EValue;
            double denA = 1.0 * scoreA / lenA / paramS;

            bool bad = false;
            var p = best;
            while (p is not null && p.End < end)
                p = p.Next;
            for (; p is not null && p.Begin <= begin; p = p.Next)
            {
                if (p.End >= end && p.Item.EValue <= evalueA && 1.0 * p.Item.Score / p.Length > denA)
                {
                    bad = true;
                    break;
                }
            }
            if (bad)
                continue;

            int overhangColumns = (int)(2.0 * lenA * paramOverhang / (1.0 - (2.0 * paramOverhang)));
            int allowedBegin = begin - overhangColumns;
            int allowedEnd = end + overhangColumns;
            overhangColumns = (int)(lenA * paramOverhang);
            begin -= overhangColumns;
            end += overhangColumns;
            denA = 1.0 * scoreA / lenA * paramS;
            BestNode<T>? q = null;
            p = best;
            while (p is not null && p.Begin < allowedBegin)
            {
                q = p;
                p = p.Next;
            }
            while (p is not null && p.Begin < allowedEnd)
            {
                int lenB = p.Length;
                int overhangB = (p.End - p.Begin - lenB) / 2;
                if (p.Begin + overhangB >= begin && p.End - overhangB <= end && p.Item.EValue >= evalueA && 1.0 * p.Item.Score / lenB < denA)
                {
                    if (q is not null)
                        q.Next = p.Next;
                    else
                        best = p.Next;
                    p = p.Next;
                }
                else
                {
                    q = p;
                    p = p.Next;
                }
            }

            q = null;
            p = best;
            while (p is not null && p.Begin < begin)
            {
                q = p;
                p = p.Next;
            }
            var node = new BestNode<T>(hit, begin, end, lenA) { Next = p };
            if (q is not null)
                q.Next = node;
            else
                best = node;
        }
        var survivors = new List<Item<T>>();
        for (var n = best; n is not null; n = n.Next)
            survivors.Add(n.Item);
        return survivors;
    }

    // ------------------------------------------------------------------ subject best hit (blast_hits.c)

    /// <summary>
    /// <c>Blast_HSPListSubjectBestHit</c> for protein: the HSPs of one subject in list order (score order); an HSP is deleted when an earlier surviving HSP's
    /// query range, widened by <see cref="SubjectBestHitRangeDifference"/> on both sides, contains it. <paramref name="ranges"/> are (offset, end) pairs; returns the surviving indices.
    /// </summary>
    public static List<int> SubjectBestHit(IReadOnlyList<(int Offset, int End)> ranges)
    {
        int count = ranges.Count;
        var removed = new bool[count];
        for (int i = 0; i < count - 1; i++)
        {
            if (removed[i])
                continue;
            int o = ranges[i].Offset - SubjectBestHitRangeDifference;
            int e = ranges[i].End + SubjectBestHitRangeDifference;
            if (o < 0)
                o = 0;
            if (e < 0)
                e = ranges[i].End;
            for (int j = i + 1; j < count; j++)
            {
                if (!removed[j] && ranges[j].Offset >= o && ranges[j].End <= e)
                    removed[j] = true;
            }
        }
        var kept = new List<int>();
        for (int i = 0; i < count; i++)
            if (!removed[i])
                kept.Add(i);
        return kept;
    }
}
