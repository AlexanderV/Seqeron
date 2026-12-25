namespace Seqeron.Genomics.Analysis;

// Double cut and join (DCJ): Yancopoulos, Attie & Friedberg (2005), Bioinformatics 21:3340-3346 (the operation);
// Bergeron, Mixtacki & Stoye (2006), WABI, LNBI 4175:163-173 (adjacency graph, distance N - (C + I/2), Algorithm 2).
// Genomes are the adjacency / telomere sets already used for the breakpoint model (CollectMarkers, EnumerateLinks).
public static partial class ComparativeGenomics
{
    /// <summary>A gene of a chromosome in a <see cref="DcjOperation.Genome"/>: its genome-2 gene id and strand.</summary>
    public readonly record struct DcjGene(string GeneId, char Strand);

    /// <summary>
    /// A chromosome of an intermediate genome: genes in order. A linear chromosome may be read from either end and a
    /// circular one from any gene; the reading chosen here has no meaning.
    /// </summary>
    public sealed record DcjChromosome(IReadOnlyList<DcjGene> Genes, bool IsCircular);

    /// <summary>
    /// Effect of a DCJ operation on the chromosomes (Bergeron, Mixtacki &amp; Stoye 2006, section 2, figures 2-4).
    /// </summary>
    public enum DcjOperationType
    {
        /// <summary>A segment of one linear or circular chromosome is reversed.</summary>
        Inversion,

        /// <summary>Two linear chromosomes exchange ends.</summary>
        Translocation,

        /// <summary>Two linear chromosomes are joined into one.</summary>
        Fusion,

        /// <summary>A linear chromosome is cut into two linear chromosomes.</summary>
        Fission,

        /// <summary>The two ends of a linear chromosome are joined.</summary>
        Circularization,

        /// <summary>A circular chromosome is cut open.</summary>
        Linearization,

        /// <summary>A segment of a linear chromosome is spliced out as a circular chromosome.</summary>
        Excision,

        /// <summary>A circular chromosome is inserted into a linear chromosome.</summary>
        Integration,

        /// <summary>Two circular chromosomes are joined into one.</summary>
        CircularFusion,

        /// <summary>A circular chromosome is split into two circular chromosomes.</summary>
        CircularFission
    }

    /// <summary>
    /// One double cut and join: the adjacencies / telomeres taken apart, those formed, the effect on the chromosomes
    /// and the genome after the operation. Extremities are named by genome-2 gene ids as in
    /// <see cref="DetectRearrangements"/> (<c>"h1_h|h4_t"</c>; a telomere is <c>"h1_t|telomere"</c>).
    /// </summary>
    public sealed record DcjOperation(
        DcjOperationType Type,
        IReadOnlyList<string> Cut,
        IReadOnlyList<string> Joined,
        IReadOnlyList<DcjChromosome> Genome);

    /// <summary>
    /// Double-cut-and-join distance between two genomes, <c>d = N − (C + I/2)</c>, where <c>N</c> is the number of
    /// common genes, <c>C</c> the number of cycles and <c>I</c> the number of odd paths of the adjacency graph
    /// (Bergeron, Mixtacki &amp; Stoye 2006, Theorem 1; equal to <c>b − c</c> of Yancopoulos, Attie &amp; Friedberg 2005).
    /// Genomes are signed and may have any number of linear and circular chromosomes.
    /// </summary>
    /// <remarks>
    /// The model is defined on two genomes with the same genes, each once. Genes without an ortholog are removed first
    /// (the distance is that of the induced genomes on the common genes; a chromosome without a common gene disappears)
    /// and no insertion or deletion is counted: this is not the DCJ-indel distance. See
    /// <see cref="FindUnsharedGeneSegments"/> for the unshared genes.
    /// </remarks>
    /// <param name="genome1Genes">Genes of genome 1 in chromosomal order; <see cref="Gene.GenomeId"/> names the chromosome.</param>
    /// <param name="genome2Genes">Genes of genome 2 (same conventions).</param>
    /// <param name="orthologMap">Anchor map: genome-1 gene id → orthologous genome-2 gene id (one-to-one).</param>
    /// <param name="circularChromosomes">Chromosome ids that are circular (applied to both genomes); null or empty: all linear.</param>
    /// <returns>The minimum number of DCJ operations that transform genome 1 into genome 2.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor.</exception>
    public static int CalculateDcjDistance(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        var (markers1, markers2) = CollectMarkers(genome1Genes, genome2Genes, orthologMap);
        var links1 = BuildExtremityLinks(markers1, circularChromosomes);
        var links2 = BuildExtremityLinks(markers2, circularChromosomes);
        var visited = new HashSet<Extremity>();

        // Every extremity is one edge of the adjacency graph. Paths start at a telomere; walk them first, from
        // genome 1 and then from genome 2 (paths with both ends in genome 2). A path is odd iff it has an odd
        // number of edges.
        int oddPaths = 0;
        foreach (var (side, other) in new[] { (links1, links2), (links2, links1) })
        {
            foreach (var (end, partner) in side)
            {
                if (partner is not null || visited.Contains(end))
                    continue;

                int edges = 0;
                Extremity? current = end;
                var (next, previous) = (other, side);
                while (current is { } extremity)
                {
                    visited.Add(extremity);
                    edges++;
                    current = next[extremity];
                    (next, previous) = (previous, next);
                }

                if (edges % 2 == 1)
                    oddPaths++;
            }
        }

        // What remains are cycles.
        int cycles = 0;
        foreach (var extremity in links1.Keys)
        {
            if (visited.Contains(extremity))
                continue;

            cycles++;
            var current = extremity;
            do
            {
                var mate = links2[current]!.Value;
                visited.Add(current);
                visited.Add(mate);
                current = links1[mate]!.Value;
            }
            while (current != extremity);
        }

        return markers1.Count - cycles - oddPaths / 2;
    }

    /// <summary>
    /// An optimal DCJ sorting scenario from genome 1 to genome 2: exactly <see cref="CalculateDcjDistance"/>
    /// operations, by the greedy algorithm of Bergeron, Mixtacki &amp; Stoye (2006), Algorithm 2 (first create every
    /// adjacency of genome 2, then every telomere). It is one of the optimal scenarios, not the only one.
    /// </summary>
    /// <remarks>
    /// Intermediate genomes may contain circular chromosomes even when both input genomes are linear (the DCJ model
    /// allows it). Genes without an ortholog are not part of any genome of the scenario (see
    /// <see cref="CalculateDcjDistance"/>). Operations are produced on demand; each costs O(N).
    /// </remarks>
    /// <inheritdoc cref="CalculateDcjDistance" path="/param"/>
    /// <returns>The operations in order; the last <see cref="DcjOperation.Genome"/> is genome 2 on the common genes.</returns>
    /// <exception cref="ArgumentNullException">Any required argument is null.</exception>
    /// <exception cref="ArgumentException">A gene takes part in more than one anchor (thrown on enumeration).</exception>
    public static IEnumerable<DcjOperation> SortByDcj(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes = null)
    {
        ArgumentNullException.ThrowIfNull(genome1Genes);
        ArgumentNullException.ThrowIfNull(genome2Genes);
        ArgumentNullException.ThrowIfNull(orthologMap);

        return SortByDcjIterator(genome1Genes, genome2Genes, orthologMap, circularChromosomes);
    }

    private static IEnumerable<DcjOperation> SortByDcjIterator(
        IReadOnlyList<Gene> genome1Genes,
        IReadOnlyList<Gene> genome2Genes,
        IReadOnlyDictionary<string, string> orthologMap,
        IReadOnlyCollection<string>? circularChromosomes)
    {
        var (markers1, markers2) = CollectMarkers(genome1Genes, genome2Genes, orthologMap);
        var links = BuildExtremityLinks(markers1, circularChromosomes);
        var byRank2 = markers2.ToDictionary(m => m.Rank);
        var ranks = markers2.Select(m => m.Rank).ToList();
        var before = TraceChromosomes(links, ranks);

        // Adjacencies of genome 2 first, then its telomeres.
        var targets = EnumerateLinks(markers2, circularChromosomes).OrderBy(l => l.Second is null).ToList();
        foreach (var (p, q, _) in targets)
        {
            if (links[p] == q)
                continue;

            var cut = new List<(Extremity, Extremity?)>(2);
            var joined = new List<(Extremity, Extremity?)>(2);
            if (q is { } second)
            {
                // u = the element holding p, v = the element holding q: form {p,q} and (u \ {p}) ∪ (v \ {q}).
                Extremity? x = links[p], y = links[second];
                cut.Add((p, x));
                cut.Add((second, y));
                joined.Add((p, second));
                links[p] = second;
                links[second] = p;
                if (x is { } restX)
                {
                    links[restX] = y;
                    joined.Add((restX, y));
                }

                if (y is { } restY)
                {
                    links[restY] = x;
                    if (x is null)
                        joined.Add((restY, null));
                }
            }
            else
            {
                // {p} is a telomere of genome 2 but p is still in an adjacency: split it.
                var mate = links[p]!.Value;
                cut.Add((p, mate));
                joined.Add((p, null));
                joined.Add((mate, null));
                links[p] = null;
                links[mate] = null;
            }

            var after = TraceChromosomes(links, ranks);
            var touched = cut.SelectMany(l => l.Item2 is { } other ? new[] { l.Item1, other } : [l.Item1])
                .Select(e => e.Rank)
                .ToList();

            yield return new DcjOperation(
                ClassifyDcj(before, after, touched),
                cut.Select(Describe).ToList(),
                joined.Select(Describe).ToList(),
                after.Chromosomes
                    .Select(c => new DcjChromosome(
                        c.Genes.Select(g => new DcjGene(byRank2[g.Rank].Gene.Id, g.Forward ? '+' : '-')).ToList(),
                        c.IsCircular))
                    .ToList());

            before = after;
        }

        string Describe((Extremity First, Extremity? Second) link) =>
            $"{ExtremityName(link.First, byRank2)}|{(link.Second is { } s ? ExtremityName(s, byRank2) : "telomere")}";
    }

    /// <summary>Chromosomes of a genome given as extremity links, and the chromosome index of every marker.</summary>
    private sealed record TracedGenome(
        List<(List<(int Rank, bool Forward)> Genes, bool IsCircular)> Chromosomes,
        Dictionary<int, int> ChromosomeOf);

    private static TracedGenome TraceChromosomes(IReadOnlyDictionary<Extremity, Extremity?> links, IReadOnlyList<int> ranks)
    {
        var genome = new TracedGenome([], new Dictionary<int, int>(ranks.Count));

        // Linear chromosomes from their telomeres, then the circles.
        foreach (int rank in ranks)
        {
            foreach (var end in new[] { new Extremity(rank, false), new Extremity(rank, true) })
            {
                if (links[end] is null && !genome.ChromosomeOf.ContainsKey(rank))
                    Walk(end, isCircular: false);
            }
        }

        foreach (int rank in ranks)
        {
            if (!genome.ChromosomeOf.ContainsKey(rank))
                Walk(new Extremity(rank, false), isCircular: true);
        }

        return genome;

        void Walk(Extremity entry, bool isCircular)
        {
            var genes = new List<(int Rank, bool Forward)>();
            Extremity? current = entry;
            while (current is { } e && genome.ChromosomeOf.TryAdd(e.Rank, genome.Chromosomes.Count))
            {
                // A gene entered at its tail is read forward and left at its head.
                genes.Add((e.Rank, !e.Head));
                current = links[new Extremity(e.Rank, !e.Head)];
            }

            genome.Chromosomes.Add((genes, isCircular));
        }
    }

    private static DcjOperationType ClassifyDcj(TracedGenome before, TracedGenome after, IReadOnlyList<int> touched)
    {
        var old = touched.Select(r => before.ChromosomeOf[r]).Distinct().Select(i => before.Chromosomes[i].IsCircular).ToList();
        var made = touched.Select(r => after.ChromosomeOf[r]).Distinct().Select(i => after.Chromosomes[i].IsCircular).ToList();
        int oldCircles = old.Count(c => c), madeCircles = made.Count(c => c);

        return (old.Count, made.Count) switch
        {
            (1, 1) when oldCircles == madeCircles => DcjOperationType.Inversion,
            (1, 1) => oldCircles == 0 ? DcjOperationType.Circularization : DcjOperationType.Linearization,
            (2, 2) => DcjOperationType.Translocation,
            (2, 1) => oldCircles switch
            {
                0 => DcjOperationType.Fusion,
                1 => DcjOperationType.Integration,
                _ => DcjOperationType.CircularFusion,
            },
            _ => madeCircles switch
            {
                0 => DcjOperationType.Fission,
                1 => DcjOperationType.Excision,
                _ => DcjOperationType.CircularFission,
            },
        };
    }
}
