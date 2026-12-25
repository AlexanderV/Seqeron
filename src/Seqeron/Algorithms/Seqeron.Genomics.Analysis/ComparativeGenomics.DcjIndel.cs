namespace Seqeron.Genomics.Analysis;

// DCJ-indel model for genomes with unequal gene content and no duplicated genes: Braga, Willing & Stoye,
// "Genomic distance with DCJ and indels" (WABI 2010, LNBI 6293:90-101) and "Double cut and join with insertions and
// deletions" (J. Comput. Biol. 18:1167-1184, 2011). Formulas, tables and algorithm numbers below are those of the
// restatement in M.D.V. Braga, habilitation thesis "Genome Comparison: Large-scale Rearrangements and Indels"
// (Bielefeld), chapter 5: relational graph (5.1), runs (5.2), indel-potential (Proposition 17), path recombinations
// (Tables 5.1-5.3), distance (Theorem 8), sorting with a minimum number of DCJs (Algorithm 5.1).
public static partial class ComparativeGenomics
{
    /// <summary>
    /// DCJ-indel distance between two genomes that may have different gene content: the minimum number of DCJ
    /// operations, insertions of a contiguous segment of genome-2-only genes and deletions of a contiguous segment of
    /// genome-1-only genes (each costs 1) that transform genome 1 into genome 2 (Braga, Willing &amp; Stoye 2010/2011):
    /// <c>d = d_DCJ + Σ λ(C) − (2P + 3Q + 2T + S + 2M + N)</c>, where <c>d_DCJ</c> is the DCJ distance on the common
    /// genes (<see cref="CalculateDcjDistance"/>), <c>λ(C) = ⌈(Λ(C)+1)/2⌉</c> is the indel-potential of a component
    /// with <c>Λ(C) ≥ 1</c> runs (0 without runs) and P, Q, T, S, M, N count the path recombinations of Table 5.3.
    /// </summary>
    /// <remarks>
    /// A gene is common if <paramref name="orthologMap"/> pairs it with a gene of the other genome; every other gene is
    /// unique to its genome (inserted or deleted as part of a segment, and never a common gene). Duplicated genes are
    /// not modelled. As in the published model, intermediate genomes may contain circular chromosomes. With equal gene
    /// content the value is the DCJ distance.
    /// </remarks>
    /// <inheritdoc cref="CalculateDcjDistance" path="/param"/>
    /// <returns>The minimum number of DCJ, insertion and deletion operations.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor.</exception>
    public static int CalculateDcjIndelDistance(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        var model = BuildIndelModel(genome1Genes, genome2Genes, orthologMap, circularChromosomes, withUniqueGenes: true);
        var graph = TraceRelationalGraph(model.Genomes);
        return graph.Total.Distance(model.CommonGenes);
    }

    /// <summary>
    /// An optimal DCJ-indel sorting scenario from genome 1 to genome 2: exactly
    /// <see cref="CalculateDcjIndelDistance"/> operations, by Algorithm 5.1 (sorting with a minimum number of DCJs):
    /// the path recombinations of Table 5.3, then in every component DCJs that keep its indel-potential, then the
    /// deletions. As in the algorithm, operations are found on both genomes; those on genome 2 are reported reversed
    /// (a deletion from genome 2 is an insertion). Every operation is checked to lower the distance formula by one.
    /// </summary>
    /// <remarks>
    /// Genes of a chromosome are named by the genome-2 gene id if common or unique to genome 2, and by their genome-1
    /// gene id if unique to genome 1. It is one of the optimal scenarios, not the only one. Cost is polynomial
    /// (quadratic per operation within a component, more for recombinations of long paths); the distance alone is linear.
    /// </remarks>
    /// <inheritdoc cref="CalculateDcjDistance" path="/param"/>
    /// <returns>The operations in order; the last <see cref="DcjOperation.Genome"/> is genome 2.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor.</exception>
    public static IReadOnlyList<DcjOperation> SortByDcjIndel(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        var model = BuildIndelModel(genome1Genes, genome2Genes, orthologMap, circularChromosomes, withUniqueGenes: true);
        var genomes = model.Genomes;

        // States of genome 1 and of genome 2; both end in the same intermediate genome.
        var states = new[] { new List<LabelledGenome> { genomes[0] }, new List<LabelledGenome> { genomes[1] } };
        while (NextIndelSortingStep(genomes, model.CommonGenes) is var (side, next))
        {
            genomes[side] = next;
            states[side].Add(next);
        }

        var path = states[0].Concat(states[1].AsEnumerable().Reverse().Skip(1)).ToList();
        var operations = new List<DcjOperation>(path.Count - 1);
        var before = ExpandGenome(path[0]);
        for (int i = 1; i < path.Count; i++)
        {
            var after = ExpandGenome(path[i]);
            operations.Add(DescribeStep(before, after, model.Names));
            before = after;
        }

        return operations;
    }

    /// <summary>A gene in reading direction.</summary>
    private readonly record struct OrientedGene(int Rank, bool Forward);

    /// <summary>
    /// An adjacency (two common-gene extremities), telomere (<see cref="B"/> null) or linear chromosome without common
    /// genes (both null), with the unique genes between its ends read from <see cref="A"/> to <see cref="B"/>.
    /// </summary>
    private sealed record Junction(Extremity? A, Extremity? B, OrientedGene[] Label);

    /// <summary>A genome as junctions over the common genes, plus its circular chromosomes without common genes.</summary>
    private sealed record LabelledGenome(IReadOnlyList<Junction> Junctions, IReadOnlyList<OrientedGene[]> Circles)
    {
        public Dictionary<Extremity, Junction> Index()
        {
            var index = new Dictionary<Extremity, Junction>(2 * Junctions.Count);
            foreach (var junction in Junctions)
            {
                if (junction.A is { } a)
                    index[a] = junction;
                if (junction.B is { } b)
                    index[b] = junction;
            }

            return index;
        }
    }

    private sealed record IndelModel(LabelledGenome[] Genomes, int CommonGenes, Dictionary<int, string> Names);

    /// <summary>
    /// The two genomes as labelled junctions. A common gene has rank = its genome-2 position (as in
    /// <see cref="CollectMarkers"/>), so has a gene unique to genome 2; a gene unique to genome 1 has a negative rank.
    /// </summary>
    private static IndelModel BuildIndelModel(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes,
        bool withUniqueGenes)
    {
        var (markers1, markers2) = CollectMarkers(genome1Genes, genome2Genes, orthologMap);
        var circular = circularChromosomes is null ? [] : new HashSet<string>(circularChromosomes);
        var names = new Dictionary<int, string>();

        LabelledGenome Build(IReadOnlyList<Gene> genes, List<Marker> markers, bool isGenome1)
        {
            // Markers are in gene order, so they can be matched to the genes in one pass.
            var common = new Queue<Marker>(markers);
            var sequence = new List<(Gene Gene, Marker? Marker, int Rank)>(genes.Count);
            for (int i = 0; i < genes.Count; i++)
            {
                var gene = genes[i];
                if (common.TryPeek(out var next) && next.Gene == gene && (isGenome1 || next.Rank == i + 1))
                {
                    common.Dequeue();
                    sequence.Add((gene, next, next.Rank));
                }
                else if (withUniqueGenes)
                {
                    sequence.Add((gene, null, isGenome1 ? -(i + 1) : i + 1));
                }
            }

            var junctions = new List<Junction>();
            var circles = new List<OrientedGene[]>();
            foreach (var chromosome in sequence.GroupBy(g => g.Gene.GenomeId))
            {
                var order = chromosome.ToList();
                bool isCircular = circular.Contains(chromosome.Key);
                foreach (var (gene, marker, rank) in order)
                {
                    if (!isGenome1 || marker is null)
                        names[rank] = gene.Id;
                }

                OrientedGene[] Segment(int from, int length) => Enumerable.Range(from, length)
                    .Select(i => order[i % order.Count])
                    .Select(g => new OrientedGene(g.Rank, g.Gene.Strand != '-'))
                    .ToArray();

                var anchors = Enumerable.Range(0, order.Count).Where(i => order[i].Marker is not null).ToList();
                if (anchors.Count == 0)
                {
                    if (isCircular)
                        circles.Add(Segment(0, order.Count));
                    else
                        junctions.Add(new Junction(null, null, Segment(0, order.Count)));
                    continue;
                }

                if (!isCircular)
                    junctions.Add(new Junction(LeftEnd(order[anchors[0]].Marker!.Value), null, Flip(Segment(0, anchors[0]))));

                for (int a = 0; a < anchors.Count; a++)
                {
                    int from = anchors[a];
                    var right = RightEnd(order[from].Marker!.Value);
                    if (a + 1 < anchors.Count)
                    {
                        int to = anchors[a + 1];
                        junctions.Add(new Junction(right, LeftEnd(order[to].Marker!.Value), Segment(from + 1, to - from - 1)));
                    }
                    else if (isCircular)
                    {
                        junctions.Add(new Junction(
                            right,
                            LeftEnd(order[anchors[0]].Marker!.Value),
                            Segment(from + 1, anchors[0] + order.Count - from - 1)));
                    }
                    else
                    {
                        junctions.Add(new Junction(right, null, Segment(from + 1, order.Count - from - 1)));
                    }
                }
            }

            return new LabelledGenome(junctions, circles);
        }

        var first = Build(genome1Genes, markers1, isGenome1: true);
        var second = Build(genome2Genes, markers2, isGenome1: false);
        return new IndelModel([first, second], markers1.Count, names);
    }

    private static OrientedGene[] Flip(IReadOnlyList<OrientedGene> segment)
    {
        var flipped = new OrientedGene[segment.Count];
        for (int i = 0; i < segment.Count; i++)
        {
            var gene = segment[segment.Count - 1 - i];
            flipped[i] = gene with { Forward = !gene.Forward };
        }

        return flipped;
    }

    // Path types that are sources of recombinations (Table 5.1): end genomes and run structure, the run structure of an
    // AB-path read from its genome-1 end.
    private const int AAa = 0, AAb = 1, AAab = 2, BBa = 3, BBb = 4, BBab = 5, ABab = 6, ABba = 7, NoSource = -1;

    /// <summary>Table 5.3: the recombination groups in order of application, with the distance each one saves.</summary>
    private static readonly (int Saving, int[] Sources)[] RecombinationGroups =
    [
        // RP
        (2, [AAab, BBab]),
        // RQ
        (3, [AAab, AAab, BBa, BBb]), (3, [BBab, BBab, AAa, AAb]),
        // RT
        (2, [AAab, BBa, ABab]), (2, [AAab, BBb, ABba]), (2, [BBab, AAa, ABba]), (2, [BBab, AAb, ABab]),
        (2, [AAab, AAab, BBa]), (2, [AAab, AAab, BBb]), (2, [BBab, BBab, AAa]), (2, [BBab, BBab, AAb]),
        // RS
        (1, [AAa, BBa]), (1, [AAb, BBb]), (1, [ABab, ABba]), (1, [AAab, BBa]), (1, [AAab, BBb]), (1, [BBab, AAa]),
        (1, [BBab, AAb]), (1, [AAab, ABab]), (1, [AAab, ABba]), (1, [BBab, ABab]), (1, [BBab, ABba]),
        (1, [AAab, AAab]), (1, [BBab, BBab]),
        // RM
        (2, [ABab, ABab, AAb, BBa]), (2, [ABba, ABba, AAa, BBb]),
        // RN
        (1, [ABab, AAb, BBa]), (1, [ABba, AAa, BBb]), (1, [ABab, ABab, AAb]), (1, [ABab, ABab, BBa]),
        (1, [ABba, ABba, AAa]), (1, [ABba, ABba, BBb]),
    ];

    /// <summary>A component of the relational graph.</summary>
    private sealed record Component(
        bool IsCycle, bool IsAbPath, int Potential, int SourceType,
        List<Extremity> Extremities, List<(int Side, Junction Junction)> Junctions);

    /// <summary>The counts the distance formula needs.</summary>
    private sealed record Tally(int Cycles, int AbPaths, int Potential, int[] Sources)
    {
        public Tally With(Component c, int sign)
        {
            var sources = (int[])Sources.Clone();
            if (c.SourceType != NoSource)
                sources[c.SourceType] += sign;
            return new Tally(
                Cycles + (c.IsCycle ? sign : 0), AbPaths + (c.IsAbPath ? sign : 0), Potential + sign * c.Potential, sources);
        }

        /// <summary>Total distance saved by the recombinations, applying each group of Table 5.3 as often as possible.</summary>
        public int Saving()
        {
            var left = (int[])Sources.Clone();
            int saving = 0;
            foreach (var (gain, group) in RecombinationGroups)
            {
                while (true)
                {
                    int taken = 0;
                    while (taken < group.Length && left[group[taken]] > 0)
                        left[group[taken++]]--;

                    if (taken < group.Length)
                    {
                        while (taken > 0)
                            left[group[--taken]]++;
                        break;
                    }

                    saving += gain;
                }
            }

            return saving;
        }

        /// <summary>Theorem 8.</summary>
        public int Distance(int commonGenes) => commonGenes - Cycles - AbPaths / 2 + Potential - Saving();
    }

    private sealed record RelationalGraph(List<Component> Components, Dictionary<Extremity, Component> ComponentOf, Tally Total);

    private static RelationalGraph TraceRelationalGraph(LabelledGenome[] genomes)
    {
        var index = new[] { genomes[0].Index(), genomes[1].Index() };
        var components = new List<Component>();
        var componentOf = new Dictionary<Extremity, Component>();
        foreach (var extremity in index[0].Keys)
        {
            if (componentOf.ContainsKey(extremity))
                continue;

            var component = TraceComponent((side, e) => index[side][e], extremity);
            components.Add(component);
            foreach (var member in component.Extremities)
                componentOf[member] = component;
        }

        // Linear chromosomes without common genes are paths without extremity edges.
        for (int side = 0; side < 2; side++)
        {
            foreach (var junction in genomes[side].Junctions)
            {
                if (junction.A is null)
                    components.Add(MakeComponent([], [(side, junction)], isCycle: false));
            }
        }

        // Circular chromosomes without common genes have one run each (indel-potential 1).
        var total = new Tally(0, 0, genomes[0].Circles.Count + genomes[1].Circles.Count, new int[8]);
        foreach (var component in components)
            total = total.With(component, +1);

        return new RelationalGraph(components, componentOf, total);
    }

    /// <summary>The component through an extremity: extremity edges alternate with junctions of genome 1 and 2.</summary>
    private static Component TraceComponent(Func<int, Extremity, Junction> at, Extremity start)
    {
        var extremities = new List<Extremity> { start };
        var junctions = new List<(int Side, Junction Junction)>();

        // Leaves `start` through its genome-1 junction; true if the walk comes back to it (a cycle).
        bool Walk(int side)
        {
            var current = start;
            while (true)
            {
                var junction = at(side, current);
                junctions.Add((side, junction));
                if ((junction.A == current ? junction.B : junction.A) is not { } next)
                    return false;

                side ^= 1;
                if (next == start && side == 0)
                    return true;

                if (next != start)
                    extremities.Add(next);
                current = next;
            }
        }

        bool isCycle = Walk(0);
        if (!isCycle)
        {
            junctions.Reverse();
            Walk(1);
        }

        return MakeComponent(extremities, junctions, isCycle);
    }

    private static Component MakeComponent(
        List<Extremity> extremities, List<(int Side, Junction Junction)> junctions, bool isCycle)
    {
        // Runs: maximal sequences of labelled junctions of one genome; unlabelled junctions do not break them.
        int runs = 0, first = -1, last = -1;
        foreach (var (side, junction) in junctions)
        {
            if (junction.Label.Length == 0 || side == last)
                continue;

            if (runs++ == 0)
                first = side;
            last = side;
        }

        if (isCycle && runs > 1 && first == last)
            runs--;

        int potential = runs == 0 ? 0 : runs / 2 + 1; // ceil((runs + 1) / 2), Proposition 17
        if (isCycle)
            return new Component(true, false, potential, NoSource, extremities, junctions);

        int end1 = junctions[0].Side, end2 = junctions[^1].Side;
        bool isAbPath = end1 != end2;
        int type = NoSource;
        if (runs > 0)
        {
            bool odd = runs % 2 == 1;
            if (!isAbPath)
                type = (end1 == 0 ? AAa : BBa) + (odd ? first : 2);
            else if (!odd)
            {
                int fromGenome1End = end1 == 0 ? first : last;
                type = fromGenome1End == 0 ? ABab : ABba;
            }
        }

        return new Component(false, isAbPath, potential, type, extremities, junctions);
    }

    private static bool IsAaBbPair(int type1, int type2) =>
        Math.Min(type1, type2) <= AAab && Math.Max(type1, type2) is >= BBa and <= BBab;

    /// <summary>The next operation of Algorithm 5.1 (genome changed and its new state), or null if both are equal.</summary>
    private static (int Side, LabelledGenome Genome)? NextIndelSortingStep(LabelledGenome[] genomes, int commonGenes)
    {
        var graph = TraceRelationalGraph(genomes);
        int distance = graph.Total.Distance(commonGenes);
        if (distance == 0)
            return null;

        var index = new[] { genomes[0].Index(), genomes[1].Index() };

        // Step 1: recombinations of two paths. Those of an AA-path with a BB-path are gaining (lower d_DCJ); the others
        // are neutral and are used only when no gaining one lowers the distance, to keep the number of DCJs minimal.
        if (graph.Total.Saving() > 0)
        {
            var sources = graph.Components.Where(c => c.SourceType != NoSource).ToList();
            var tried = new HashSet<(int, int)>();
            foreach (bool gaining in new[] { true, false })
            {
                for (int i = 0; i < sources.Count; i++)
                {
                    for (int j = i + 1; j < sources.Count; j++)
                    {
                        int t1 = sources[i].SourceType, t2 = sources[j].SourceType;
                        if (IsAaBbPair(t1, t2) != gaining || !tried.Add((t1, t2)))
                            continue;

                        foreach (var (side, first) in sources[i].Junctions)
                        {
                            foreach (var (otherSide, second) in sources[j].Junctions)
                            {
                                if (side == otherSide &&
                                    TryDcj(side, first, second, [sources[i], sources[j]], gaining) is { } step)
                                    return step;
                            }
                        }
                    }
                }
            }
        }

        // Step 2: in a component that is not DCJ-sorted, a gaining DCJ that creates an adjacency or telomere of the
        // other genome and keeps the indel-potential. A component is DCJ-sorted if it is a 2-cycle, a 1-path or a
        // linear chromosome without common genes.
        var unsorted = graph.Components
            .Where(c => c.Junctions.Count > 2 || (c.Junctions.Count == 2 && !c.IsCycle && !c.IsAbPath))
            .ToList();
        foreach (var component in unsorted)
        {
            foreach (var (otherSide, wanted) in component.Junctions)
            {
                if (wanted.A is not { } p)
                    continue;

                int side = otherSide ^ 1;
                var first = index[side][p];
                var second = wanted.B is { } q ? index[side][q] : null;
                if (ReferenceEquals(first, second) || second is null && (first.A is null || first.B is null))
                    continue;

                if (TryDcj(side, first, second, [component], gaining: true) is { } step)
                    return step;
            }
        }

        // Step 3: deletions in the sorted components (those of genome 2 are the insertions).
        for (int side = 0; side < 2 && unsorted.Count == 0; side++)
        {
            var genome = genomes[side];
            if (genome.Circles.Count > 0)
                return (side, genome with { Circles = genome.Circles.Skip(1).ToList() });

            var labelled = genome.Junctions.FirstOrDefault(j => j.Label.Length > 0);
            if (labelled is not null)
            {
                var junctions = genome.Junctions.Where(j => !ReferenceEquals(j, labelled)).ToList();
                if (labelled.A is not null)
                    junctions.Add(labelled with { Label = [] });
                return (side, genome with { Junctions = junctions });
            }
        }

        throw new InvalidOperationException("No operation lowers the DCJ-indel distance.");

        // A DCJ on two junctions of one genome (second null: one junction is cut into two telomeres) that lowers the
        // distance by one and, if gaining, also d_DCJ by one. A cut is made before or after a label, never inside it.
        (int, LabelledGenome)? TryDcj(
            int side, Junction first, Junction? second, IReadOnlyList<Component> affected, bool gaining)
        {
            var cut2 = second ?? new Junction(null, null, []);
            var tally = affected.Aggregate(graph.Total, (t, c) => t.With(c, -1));

            foreach (var (left1, right1) in Cuts(first))
            {
                foreach (var (left2, right2) in Cuts(cut2))
                {
                    for (int way = 0; way < 2; way++)
                    {
                        var joined = new List<Junction>(2);
                        Join(left1, way == 0 ? left2 : right2, joined);
                        Join(right1, way == 0 ? right2 : left2, joined);
                        var after = TallyAfter(side, joined, affected, tally);
                        if (after.Distance(commonGenes) != distance - 1 ||
                            (gaining && 2 * after.Cycles + after.AbPaths != 2 * graph.Total.Cycles + graph.Total.AbPaths + 2))
                        {
                            continue;
                        }

                        var junctions = genomes[side].Junctions
                            .Where(j => !ReferenceEquals(j, first) && !ReferenceEquals(j, second))
                            .Concat(joined)
                            .ToList();
                        return (side, genomes[side] with { Junctions = junctions });
                    }
                }
            }

            return null;
        }

        Tally TallyAfter(int side, List<Junction> joined, IReadOnlyList<Component> affected, Tally tally)
        {
            var changed = new Dictionary<Extremity, Junction>(4);
            foreach (var junction in joined)
            {
                if (junction.A is { } a)
                    changed[a] = junction;
                if (junction.B is { } b)
                    changed[b] = junction;
                if (junction.A is null)
                    tally = tally.With(MakeComponent([], [(side, junction)], isCycle: false), +1);
            }

            var seen = new HashSet<Extremity>();
            foreach (var extremity in affected.SelectMany(c => c.Extremities))
            {
                if (seen.Contains(extremity))
                    continue;

                var component = TraceComponent(
                    (s, e) => s == side && changed.TryGetValue(e, out var j) ? j : index[s][e], extremity);
                seen.UnionWith(component.Extremities);
                tally = tally.With(component, +1);
            }

            return tally;
        }
    }

    /// <summary>The two halves of a junction cut before or after its label, each read outwards from its end.</summary>
    private static IEnumerable<((Extremity? End, OrientedGene[] Label) Left, (Extremity? End, OrientedGene[] Label) Right)>
        Cuts(Junction junction)
    {
        yield return ((junction.A, []), (junction.B, Flip(junction.Label)));
        if (junction.Label.Length > 0)
            yield return ((junction.A, junction.Label), (junction.B, []));
    }

    private static void Join(
        (Extremity? End, OrientedGene[] Label) x, (Extremity? End, OrientedGene[] Label) y, List<Junction> into)
    {
        OrientedGene[] label = [.. x.Label, .. Flip(y.Label)];
        if (x.End is not null)
            into.Add(new Junction(x.End, y.End, label));
        else if (y.End is not null)
            into.Add(new Junction(y.End, null, Flip(label)));
        else if (label.Length > 0)
            into.Add(new Junction(null, null, label));
    }

    /// <summary>A labelled genome as extremity links over all its genes, with its chromosomes.</summary>
    private static (Dictionary<Extremity, Extremity?> Links, TracedGenome Traced) ExpandGenome(LabelledGenome genome)
    {
        var links = new Dictionary<Extremity, Extremity?>();

        void Link(Extremity? x, Extremity? y)
        {
            if (x is { } a)
                links[a] = y;
            if (y is { } b)
                links[b] = x;
        }

        foreach (var junction in genome.Junctions)
        {
            var open = junction.A;
            foreach (var gene in junction.Label)
            {
                Link(open, new Extremity(gene.Rank, !gene.Forward));
                open = new Extremity(gene.Rank, gene.Forward);
            }

            Link(open, junction.B);
        }

        foreach (var circle in genome.Circles)
        {
            for (int i = 0; i < circle.Length; i++)
            {
                var gene = circle[i];
                var next = circle[(i + 1) % circle.Length];
                Link(new Extremity(gene.Rank, gene.Forward), new Extremity(next.Rank, !next.Forward));
            }
        }

        var ranks = links.Keys.Select(e => e.Rank).Distinct().Order().ToList();
        return (links, TraceChromosomes(links, ranks));
    }

    private static DcjOperation DescribeStep(
        (Dictionary<Extremity, Extremity?> Links, TracedGenome Traced) before,
        (Dictionary<Extremity, Extremity?> Links, TracedGenome Traced) after,
        Dictionary<int, string> names)
    {
        string Name(Extremity x) => $"{names[x.Rank]}_{(x.Head ? 'h' : 't')}";
        DcjGene Named(int rank, bool forward) => new(names[rank], forward ? '+' : '-');

        // Adjacencies / telomeres of one genome that the other lacks, restricted to the genes present in both.
        List<(Extremity First, Extremity? Second)> Missing(
            Dictionary<Extremity, Extremity?> from, Dictionary<Extremity, Extremity?> other)
        {
            var links = new List<(Extremity, Extremity?)>(2);
            var done = new HashSet<Extremity>();
            foreach (var (end, mate) in from.OrderBy(l => l.Key.Rank).ThenBy(l => l.Key.Head))
            {
                if (done.Contains(end) || !other.TryGetValue(end, out var otherMate) || otherMate == mate)
                    continue;

                done.Add(end);
                if (mate is { } m && other.ContainsKey(m))
                    done.Add(m);
                links.Add((end, mate));
            }

            return links;
        }

        var cut = Missing(before.Links, after.Links);
        var joined = Missing(after.Links, before.Links);
        var genome = after.Traced.Chromosomes
            .Select(c => new DcjChromosome(c.Genes.Select(g => Named(g.Rank, g.Forward)).ToList(), c.IsCircular))
            .ToList();

        // A deletion / insertion is the difference of the gene sets: one contiguous segment.
        DcjOperationType type;
        IReadOnlyList<DcjGene>? segment = null;
        if (before.Links.Count != after.Links.Count)
        {
            bool isInsertion = after.Links.Count > before.Links.Count;
            var (longer, shorter) = isInsertion ? (after, before) : (before, after);
            type = isInsertion ? DcjOperationType.Insertion : DcjOperationType.Deletion;
            segment = SegmentInOrder(longer.Traced, r => !shorter.Traced.ChromosomeOf.ContainsKey(r))
                .Select(g => Named(g.Rank, g.Forward))
                .ToList();
        }
        else
        {
            var touched = cut.SelectMany(l => l.Second is { } s ? new[] { l.First, s } : [l.First])
                .Select(e => e.Rank)
                .ToList();
            type = ClassifyDcj(before.Traced, after.Traced, touched);
        }

        string Describe((Extremity First, Extremity? Second) link) =>
            $"{Name(link.First)}|{(link.Second is { } s ? Name(s) : "telomere")}";

        return new DcjOperation(type, cut.Select(Describe).ToList(), joined.Select(Describe).ToList(), genome)
        {
            Segment = segment,
        };
    }

    /// <summary>The genes of one chromosome selected by <paramref name="selected"/>, a contiguous block, in order.</summary>
    private static IReadOnlyList<(int Rank, bool Forward)> SegmentInOrder(
        TracedGenome traced, Func<int, bool> selected)
    {
        var chromosome = traced.Chromosomes.First(c => c.Genes.Any(g => selected(g.Rank)));
        var genes = chromosome.Genes;

        // On a circle the block may wrap around: start after an unselected gene.
        int start = chromosome.IsCircular ? genes.FindIndex(g => !selected(g.Rank)) + 1 : 0;
        return Enumerable.Range(start, genes.Count)
            .Select(i => genes[i % genes.Count])
            .Where(g => selected(g.Rank))
            .ToList();
    }
}
