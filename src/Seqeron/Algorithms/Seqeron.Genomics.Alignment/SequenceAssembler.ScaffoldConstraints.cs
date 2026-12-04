namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Huson, Reinert &amp; Myers (2002) §6 "Additional combinatorial constraints" for the placement of the active contig
    /// in Algorithm 5.2. When the guiding mate-edge has a large standard deviation and P2's contigs are small it is not
    /// clear between which two contigs of P2 the active contig goes, so the order of the contigs is taken from further
    /// mate-edges: (a) / (b) an unselected mate-edge between the active contig and a contig X of P2 says the active
    /// contig precedes / follows X (Fig. 4 a, b); (c) / (d) through a third path P3 — mate-edge c joins the active
    /// contig to a contig Y of P3 and mate-edge d joins X to a contig Z of P3: with Y on or before Z, "active before Y"
    /// and "Z before X" put the active contig before X, and symmetrically "X before Z", Z on or before Y and "Y before
    /// active" put it after X (Fig. 4 c, d). The paper's implementation hint is followed: every contig is labelled with
    /// its path number (<c>pathOf</c>, the union-find root) and the parity conditions are the orientation checks — the
    /// two ends of a mate-edge must be read in a common orientation of the layout (a contig end node is the colour of
    /// its parity), else the edge gives no constraint.
    /// <para>The constraints choose among the placements of P1 within the 3σ window of the guide (the same tolerance
    /// as the happy test): the placement satisfying the largest total weight of constraints (weight = mate-edge
    /// weight; min of both for a third-path pair) minus the weight of those it violates; ties go to the guide's exact
    /// distance. Without any constraint the placement is the guide's exact distance, i.e. no behaviour change.</para>
    /// </summary>
    private sealed class CombinatorialConstraints
    {
        private readonly IReadOnlyList<ScaffoldLink> _links;
        private readonly Func<int, int> _pathOf;
        private readonly int[] _partner;
        private readonly int[] _joinGap;

        public CombinatorialConstraints(IReadOnlyList<ScaffoldLink> links, Func<int, int> pathOf, int[] partner, int[] joinGap)
        {
            _links = links;
            _pathOf = pathOf;
            _partner = partner;
            _joinGap = joinGap;
        }

        private static bool FlagOf(ScaffoldLink l, int contig) => contig == l.Contig1 ? l.Contig1Reversed : l.Contig2Reversed;

        /// <summary>The end of <paramref name="l"/> lying on the path of <paramref name="onPath"/> (Contig1 preferred), −1 when neither is.</summary>
        private static int ActiveEnd(ScaffoldLink l, Dictionary<int, LayoutEntry> onPath)
        {
            if (onPath.ContainsKey(l.Contig1))
                return l.Contig1;
            return onPath.ContainsKey(l.Contig2) ? l.Contig2 : -1;
        }

        private static int Other(ScaffoldLink l, int contig) => contig == l.Contig1 ? l.Contig2 : l.Contig1;

        /// <summary>(first, second) = "first precedes second" in the layout frame, given the layout orientation of the known end.</summary>
        private static (int First, int Second) Order(ScaffoldLink l, int knownContig, bool knownReversedInLayout)
        {
            bool mirrored = knownReversedInLayout != FlagOf(l, knownContig);
            return mirrored ? (l.Contig2, l.Contig1) : (l.Contig1, l.Contig2);
        }

        /// <summary>Candidate absolute shifts of P1 (best first); the first element is the best placement.</summary>
        public List<long> CandidateShifts(
            List<LayoutEntry> l1, List<LayoutEntry> l2, ScaffoldLink guide, IReadOnlyList<string> contigs, long exactShift)
        {
            long window = (long)Math.Floor(SigmaTolerance * guide.StdDev);
            var e1 = l1.ToDictionary(e => e.Contig);
            var e2 = l2.ToDictionary(e => e.Contig);
            int path1 = _pathOf(guide.Contig1), path2 = _pathOf(guide.Contig2);

            var constraints = new List<(int First, int Second, long Weight)>();
            foreach (var l in _links)
            {
                if (l.Equals(guide))
                    continue;
                bool a1 = e1.ContainsKey(l.Contig1), b1 = e1.ContainsKey(l.Contig2);
                bool a2 = e2.ContainsKey(l.Contig1), b2 = e2.ContainsKey(l.Contig2);
                if ((a1 && b2) || (a2 && b1))
                {
                    // Fig. 4 (a), (b): a mate-edge between the active path and P2 (orientations must agree = parity).
                    bool r1 = (a1 ? e1 : e2)[l.Contig1].Reversed, r2 = (b1 ? e1 : e2)[l.Contig2].Reversed;
                    if (r1 == l.Contig1Reversed && r2 == l.Contig2Reversed)
                        constraints.Add((l.Contig1, l.Contig2, l.Weight));
                    else if (r1 != l.Contig1Reversed && r2 != l.Contig2Reversed)
                        constraints.Add((l.Contig2, l.Contig1, l.Weight));
                }
            }

            // Fig. 4 (c), (d): through a third path P3.
            foreach (var c in _links)
            {
                int a = ActiveEnd(c, e1);
                if (a < 0) continue;
                int y = Other(c, a);
                int path3 = _pathOf(y);
                if (path3 == path1 || path3 == path2) continue;

                var (cFirst, cSecond) = Order(c, a, e1[a].Reversed);
                bool yReversed = FlagOf(c, y) != (e1[a].Reversed != FlagOf(c, a));
                var p3 = ReadLayout(y, contigs, _partner, _joinGap);
                if (p3.First(e => e.Contig == y).Reversed != yReversed)
                    p3 = FlipLayout(p3, contigs);
                var index = new Dictionary<int, int>();
                for (int i = 0; i < p3.Count; i++) index[p3[i].Contig] = i;

                foreach (var d in _links)
                {
                    int x = ActiveEnd(d, e2);
                    if (x < 0 || d.Equals(c)) continue;
                    int z = Other(d, x);
                    if (!index.TryGetValue(z, out int zi)) continue;
                    bool zReversed = FlagOf(d, z) != (e2[x].Reversed != FlagOf(d, x));
                    if (p3[zi].Reversed != zReversed) continue;      // parity: c and d must read P3 in the same orientation

                    var (dFirst, dSecond) = Order(d, x, e2[x].Reversed);
                    long w = Math.Min(c.Weight, d.Weight);
                    int yi = index[y];
                    if (cFirst == a && dSecond == x && yi <= zi)
                        constraints.Add((a, x, w));              // a < y <= z < x  =>  a before x
                    else if (cSecond == a && dFirst == x && zi <= yi)
                        constraints.Add((x, a, w));              // x < z <= y < a  =>  x before a
                }
            }

            if (constraints.Count == 0)
                return new List<long> { exactShift };

            // every integer placement within the guide's 3σ window (the satisfied set only changes where a start crosses
            // another start, but whether a placement is feasible — overlaps — does not follow that grid)
            var candidates = new List<long>();
            for (long s = exactShift - window; s <= exactShift + window; s++)
                candidates.Add(s);

            long Score(long shift)
            {
                long score = 0;
                foreach (var (first, second, w) in constraints)
                {
                    long pf = e1.TryGetValue(first, out var f1) ? f1.Pos + shift : e2[first].Pos;
                    long ps = e1.TryGetValue(second, out var s1) ? s1.Pos + shift : e2[second].Pos;
                    score += pf < ps ? w : -w;
                }

                return score;
            }

            return candidates
                .OrderByDescending(Score)
                .ThenBy(s => Math.Abs(s - exactShift))
                .ThenBy(s => s)
                .ToList();
        }
    }
}
