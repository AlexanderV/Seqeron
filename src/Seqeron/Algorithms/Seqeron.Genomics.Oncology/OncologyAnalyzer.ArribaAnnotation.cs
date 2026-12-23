namespace Seqeron.Genomics.Oncology;

/// <summary>
/// The gene annotation of a run as the Arriba stages read it, ported from <c>suhrig/arriba</c> v2.5.1 (<c>source/annotation.cpp</c>, <c>annotation.t.hpp</c>, <c>filter_end_to_end.cpp</c>, the exonic lengths of
/// <c>arriba.cpp</c>): genes and exons of a <see cref="FusionGeneAnnotation"/>, the coordinate indices (<c>make_annotation_index</c>, <c>get_annotation_by_coordinate</c>) and what is computed from them.
/// </summary>
/// <remarks>
/// Arriba keeps the genes and exons of a region in the order of their memory addresses, and that order decides in a few places (which of several dummy genes an alignment gets, whose exons
/// <c>get_spliced_distance</c> prefers in a tie, how often the exonic length counts a region when the exons of genes alternate in the file). Here the order is that of the annotation file, which is the
/// order of the addresses when the memory allocator hands out ascending ones.
/// </remarks>
public static partial class OncologyAnalyzer
{
    #region Arriba gene annotation (ONCO-FUSION-001, review 2026-09 B23 WP17 / A2-1, A2-7)

    /// <summary>One exon of the annotation (<c>exon_annotation_record_t</c>); splice sites are matched within <see cref="ArribaMaxSpliceSiteDistance"/> bases.</summary>
    public sealed class ArribaExon
    {
        /// <summary>The gene the exon belongs to (its contig is the exon's contig).</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required ArribaGene Gene { get; init => field = value ?? throw new ArgumentNullException(nameof(Gene)); }

        /// <summary>First base of the exon.</summary>
        public int Start { get; init; }

        /// <summary>Last base of the exon.</summary>
        public int End { get; init; }

        /// <summary><c>previous_exon != NULL</c>: the transcript has an exon before this one (in genome coordinates).</summary>
        public bool HasPreviousExon { get; init; }

        /// <summary><c>next_exon != NULL</c>; <c>true</c> as soon as <see cref="NextExonStart"/> is given.</summary>
        public bool HasNextExon { get => field || NextExonStart is not null; init; }

        /// <summary><c>next_exon-&gt;start</c>: first base of the next exon of the transcript (<c>null</c>: there is none or it is not known). Only <see cref="ArribaExonIndex.GetSplicedDistance"/> needs it.</summary>
        public int? NextExonStart { get; init; }

        /// <summary><c>coding_region_start</c> (-1 when the transcript is not coding).</summary>
        public int CodingRegionStart { get; init; } = -1;

        /// <summary><c>coding_region_end</c>.</summary>
        public int CodingRegionEnd { get; init; } = -1;

        /// <summary><c>transcript</c> and the position of the exon in <see cref="FusionTranscript.Exons"/>; <c>null</c> for exons made by the caller.</summary>
        internal (FusionTranscript Transcript, int Number)? Source { get; init; }
    }

    /// <summary>
    /// <c>annotation_index_t</c>: per contig an ordered map from a coordinate to the features that cover the interval up to it, built as <c>make_annotation_index</c> does. A feature is its position in the
    /// list of features, and every set is in ascending order (Arriba: pointers in ascending order).
    /// </summary>
    internal sealed class ArribaRegionIndex
    {
        private static readonly SortedList<int, List<int>> NoRegions = new();
        private readonly Dictionary<int, SortedList<int, List<int>>> _contigs = new();

        public ArribaRegionIndex(IEnumerable<(int Contig, int Start, int End)> features)
        {
            int feature = 0;
            foreach ((int contig, int start, int end) in features)
            {
                if (!_contigs.TryGetValue(contig, out SortedList<int, List<int>>? regions))
                {
                    _contigs[contig] = regions = new SortedList<int, List<int>>();
                }

                // `index[end] = lower_bound(end)->second` (or an empty set at the end of the map), then the same for start - 1.
                CopyOrCreate(regions, end);
                CopyOrCreate(regions, start - 1);

                // add the feature to all sets between start and end
                for (int i = LowerBound(regions, end); i >= 0 && regions.Keys[i] >= start; i--)
                {
                    regions.Values[i].Add(feature);
                }

                feature++;
            }
        }

        /// <summary>The regions of a contig: last coordinate and features (empty for a contig without features).</summary>
        public SortedList<int, List<int>> Regions(int contig) => _contigs.GetValueOrDefault(contig, NoRegions);

        public IEnumerable<SortedList<int, List<int>>> AllRegions => _contigs.Values;

        /// <summary><c>lower_bound</c>: index of the first region whose key is not less than <paramref name="key"/>; <c>Count</c> stands for <c>end()</c>.</summary>
        public static int LowerBound(SortedList<int, List<int>> regions, int key)
        {
            IList<int> keys = regions.Keys;
            int lo = 0, hi = keys.Count;
            while (lo < hi)
            {
                int mid = (lo + hi) >>> 1;
                if (keys[mid] < key)
                {
                    lo = mid + 1;
                }
                else
                {
                    hi = mid;
                }
            }

            return lo;
        }

        private static void CopyOrCreate(SortedList<int, List<int>> regions, int key)
        {
            int at = LowerBound(regions, key);
            if (at == regions.Count)
            {
                regions[key] = new List<int>();
            }
            else if (regions.Keys[at] != key)
            {
                regions[key] = new List<int>(regions.Values[at]);
            }
        }

        /// <summary>
        /// <c>get_annotation_by_coordinate</c>: for a single position the features of its region; for a range the intersection of the features at the start (its region and, within 2 bases, the next one) and
        /// at the end (its region and, within 2 bases, the previous one), or their union when the intersection is empty. Ascending; not to be changed by the caller.
        /// </summary>
        public IReadOnlyList<int> Find(int contig, int start, int end)
        {
            SortedList<int, List<int>> regions = Regions(contig);
            if (start == end)
            {
                int at = LowerBound(regions, start);
                return at != regions.Count ? regions.Values[at] : [];
            }

            if (start > end)
            {
                (start, end) = (end, start);
            }

            IReadOnlyList<int> atStart = [], atEnd = [];
            int ps = LowerBound(regions, start);
            if (ps != regions.Count)
            {
                atStart = regions.Values[ps];
                if (regions.Keys[ps] - start <= 2 && ps + 1 != regions.Count)
                {
                    atStart = UnionOf(atStart, regions.Values[ps + 1]);
                }
            }

            int pe = LowerBound(regions, end);
            if (pe != regions.Count)
            {
                atEnd = regions.Values[pe];
            }

            if (pe != 0 && end - regions.Keys[pe - 1] <= 2)
            {
                atEnd = UnionOf(atEnd, regions.Values[pe - 1]);
            }

            return CombineAnnotations(atStart, atEnd);
        }
    }

    // `set_union` of two ascending lists
    private static IReadOnlyList<int> UnionOf(IReadOnlyList<int> a, IReadOnlyList<int> b)
    {
        if (a.Count == 0)
        {
            return b;
        }

        return b.Count == 0 ? a : new SortedSet<int>(a.Concat(b)).ToArray();
    }

    // `combine_annotations(set1, set2, combined, make_union = true)`: the intersection of two ascending lists or, when it is empty, their union
    private static IReadOnlyList<int> CombineAnnotations(IReadOnlyList<int> set1, IReadOnlyList<int> set2)
    {
        var common = new List<int>();
        for (int i = 0, j = 0; i < set1.Count && j < set2.Count;)
        {
            if (set1[i] == set2[j])
            {
                common.Add(set1[i++]);
                j++;
            }
            else if (set1[i] < set2[j])
            {
                i++;
            }
            else
            {
                j++;
            }
        }

        return common.Count > 0 ? common : UnionOf(set1, set2);
    }

    /// <summary>
    /// Arriba's <c>exon_annotation_index_t</c>: per contig an ordered map from a coordinate to the exons covering the interval up to it
    /// (built exactly as <c>make_annotation_index</c> does), with the functions of Arriba that read it.
    /// </summary>
    public sealed class ArribaExonIndex
    {
        private readonly IReadOnlyList<ArribaExon> _exons;
        private readonly ArribaRegionIndex _index;

        /// <summary>Builds the index. The order of the exons is the order of the annotation file; it decides ties (see the remarks of the class).</summary>
        /// <exception cref="ArgumentException">An exon is <c>null</c>.</exception>
        public ArribaExonIndex(IEnumerable<ArribaExon> exons)
        {
            ArgumentNullException.ThrowIfNull(exons);
            _exons = exons.ToArray();
            if (_exons.Contains(null!))
            {
                throw new ArgumentException("An exon is null.", nameof(exons));
            }

            _index = new ArribaRegionIndex(_exons.Select(e => (e.Gene.Contig, e.Start, e.End)));
        }

        // For a caller that has the index of the same exons already.
        internal ArribaExonIndex(IReadOnlyList<ArribaExon> exons, ArribaRegionIndex index) => (_exons, _index) = (exons, index);

        /// <summary>The exons in the order of the annotation.</summary>
        public IReadOnlyList<ArribaExon> Exons => _exons;

        /// <summary><c>exon_annotation_index[contig]</c>: last position of a region and the numbers of its exons in <see cref="Exons"/>.</summary>
        internal SortedList<int, List<int>> Regions(int contig) => _index.Regions(contig);

        /// <summary>
        /// <c>get_annotation_by_coordinate</c> on the exon index: for a single position the exons of the index bucket; for a range the intersection of the exons
        /// at the start (bucket and, within 2 bases, the next one) and at the end (bucket and, within 2 bases, the previous one), or their union when the intersection is empty
        /// (<c>combine_annotations</c> is called with its default <c>make_union = true</c>).
        /// </summary>
        public HashSet<ArribaExon> GetExons(int contig, int start, int end) => _index.Find(contig, start, end).Select(i => _exons[i]).ToHashSet();

        /// <summary>The genes of <see cref="GetExons"/> as ascending <see cref="ArribaGene.Id"/>s.</summary>
        internal int[] GetGeneIds(int contig, int start, int end) => _index.Find(contig, start, end).Select(i => _exons[i].Gene.Id).Distinct().Order().ToArray();

        /// <summary><c>filter_exons_near_splice_site</c>.</summary>
        private bool NearSpliceSite(ArribaGene gene, BreakpointDirection direction, int breakpoint, List<int> exons)
        {
            foreach (int i in exons)
            {
                ArribaExon e = _exons[i];
                if (!ReferenceEquals(e.Gene, gene))
                {
                    continue;
                }

                bool only = !e.HasPreviousExon && !e.HasNextExon && e.CodingRegionStart != -1;
                if (direction == BreakpointDirection.Upstream
                        ? Math.Abs(e.Start - breakpoint) <= ArribaMaxSpliceSiteDistance && (e.HasPreviousExon || only || e.Start == e.CodingRegionStart)
                        : Math.Abs(e.End - breakpoint) <= ArribaMaxSpliceSiteDistance && (e.HasNextExon || only || e.End == e.CodingRegionEnd))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// <c>is_breakpoint_spliced</c>: the breakpoint is within <see cref="ArribaMaxSpliceSiteDistance"/> of an exon boundary of the gene
        /// (start for <see cref="BreakpointDirection.Upstream"/>, end for <see cref="BreakpointDirection.Downstream"/>) that is not a terminal one
        /// (unless the transcript has a single coding exon or the exon boundary is coding), looked up in the index bucket of the breakpoint and its two neighbours.
        /// </summary>
        public bool IsBreakpointSpliced(ArribaGene gene, BreakpointDirection direction, int breakpoint)
        {
            ArgumentNullException.ThrowIfNull(gene);
            SortedList<int, List<int>> regions = _index.Regions(gene.Contig);
            int at = ArribaRegionIndex.LowerBound(regions, breakpoint);
            for (int i = Math.Max(at - 1, 0); i <= at + 1 && i < regions.Count; i++)
            {
                if (NearSpliceSite(gene, direction, breakpoint, regions.Values[i]))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// <c>get_spliced_distance</c>: the distance between two positions without the introns of the gene. From the first position on, the exon whose transcript skips most is left at its end for the next
        /// exon of that transcript, unless the next exon lies beyond the second position. Contigs without exons give the plain distance.
        /// </summary>
        /// <param name="contig">Contig of both positions.</param>
        /// <param name="position1">One position.</param>
        /// <param name="position2">The other position (in any order).</param>
        /// <param name="gene">The gene whose introns are skipped.</param>
        /// <exception cref="InvalidOperationException">An exon of the gene in this range has a next exon (<see cref="ArribaExon.HasNextExon"/>), but <see cref="ArribaExon.NextExonStart"/> was not given.</exception>
        public int GetSplicedDistance(int contig, int position1, int position2, ArribaGene gene)
        {
            ArgumentNullException.ThrowIfNull(gene);
            if (position1 > position2)
            {
                (position1, position2) = (position2, position1);
            }

            SortedList<int, List<int>> regions = _index.Regions(contig);
            int distance = 0;
            int region = ArribaRegionIndex.LowerBound(regions, position1);
            if (region != regions.Count && regions.Keys[region] < position2)
            {
                distance += regions.Keys[region] - position1; // to the next exon boundary
                position1 = regions.Keys[region];
            }

            for (; region != regions.Count && regions.Keys[region] < position2; region++)
            {
                if (regions.Keys[region] < position1)
                {
                    continue;
                }

                // the transcript that skips the furthest from here towards position2, but not beyond it
                int furthestStart = -1, furthestEnd = -1, furthestSkip = -1;
                foreach (int i in regions.Values[region])
                {
                    ArribaExon exon = _exons[i];
                    if (!ReferenceEquals(exon.Gene, gene) || !exon.HasNextExon)
                    {
                        continue;
                    }

                    int next = exon.NextExonStart ?? throw new InvalidOperationException($"The exon {exon.Start}-{exon.End} of gene {gene.Name ?? gene.Id.ToString(System.Globalization.CultureInfo.InvariantCulture)} has no {nameof(ArribaExon.NextExonStart)}.");
                    if (next > position2)
                    {
                        continue;
                    }

                    int start = Math.Max(position1, exon.Start), end = Math.Min(position2, exon.End), skip = next - start + 1;
                    if (furthestStart == -1 || 1.0 * (end - start) / skip < 1.0 * (furthestEnd - furthestStart) / furthestSkip)
                    {
                        (furthestStart, furthestEnd, furthestSkip) = (start, end, skip);
                    }
                }

                if (furthestStart != -1)
                {
                    distance += furthestEnd - furthestStart + 1;
                    position1 = furthestStart + furthestSkip - 1;
                }
            }

            return distance + position2 - position1;
        }

        /// <summary><c>get_spliced_distance</c> between the breakpoints of an event, along gene1.</summary>
        internal int GetSplicedDistance(ArribaFusionEvent fusion) => GetSplicedDistance(fusion.Contig1, fusion.Breakpoint1, fusion.Breakpoint2, fusion.Gene1);

        /// <summary>
        /// <c>calculate_intronic_fraction</c>: the part of the gene that lies before or between its exons. As in Arriba the bases behind the last exon do not count, and a gene without exons has the fraction 0.
        /// </summary>
        public float GetIntronicFraction(ArribaGene gene)
        {
            ArgumentNullException.ThrowIfNull(gene);
            SortedList<int, List<int>> regions = _index.Regions(gene.Contig);
            int intronicBases = 0, previousPosition = gene.Start;
            for (int region = ArribaRegionIndex.LowerBound(regions, gene.Start); region != regions.Count && regions.Keys[region] <= gene.End; region++)
            {
                foreach (int i in regions.Values[region])
                {
                    ArribaExon exon = _exons[i];
                    if (ReferenceEquals(exon.Gene, gene))
                    {
                        if (previousPosition < exon.Start)
                        {
                            intronicBases += exon.Start - previousPosition;
                        }

                        if (previousPosition < exon.End)
                        {
                            previousPosition = exon.End + 1;
                        }

                        break;
                    }
                }
            }

            return (float)intronicBases / (gene.End - gene.Start + 1);
        }

        /// <summary><c>get_downstream_splice_sites</c> (<c>filter_mismappers.cpp</c>): ascending index coordinates within the gene that are exon ends used as splice-sites.</summary>
        internal int[] GetDownstreamSpliceSites(ArribaGene gene)
        {
            var sites = new List<int>();
            SortedList<int, List<int>> regions = _index.Regions(gene.Contig);
            for (int i = ArribaRegionIndex.LowerBound(regions, gene.Start); i < regions.Count && regions.Keys[i] <= gene.End; i++)
            {
                if (IsBreakpointSpliced(gene, BreakpointDirection.Downstream, regions.Keys[i]))
                {
                    sites.Add(regions.Keys[i]);
                }
            }

            return sites.ToArray();
        }

        /// <summary><c>is_gap_at_splice_site</c> (<c>filter_multimappers.cpp</c>): the breakpoint is spliced for any of the genes.</summary>
        internal bool IsGapAtSpliceSite(int position, BreakpointDirection direction, IReadOnlyList<ArribaGene> genes)
        {
            foreach (ArribaGene gene in genes)
            {
                if (IsBreakpointSpliced(gene, direction, position))
                {
                    return true;
                }
            }

            return false;
        }
    }

    /// <summary>Arriba's <c>gene_annotation_index_t</c>: the genes at a position or along an alignment (<c>get_annotation_by_coordinate</c>).</summary>
    public sealed class ArribaGeneIndex
    {
        private readonly IReadOnlyList<ArribaGene> _genes;
        private readonly ArribaRegionIndex _index;

        /// <summary>Builds the index; every query returns the genes in the given order.</summary>
        /// <exception cref="ArgumentException">A gene is <c>null</c>.</exception>
        public ArribaGeneIndex(IEnumerable<ArribaGene> genes)
        {
            ArgumentNullException.ThrowIfNull(genes);
            _genes = genes.ToArray();
            if (_genes.Contains(null!))
            {
                throw new ArgumentException("A gene is null.", nameof(genes));
            }

            _index = new ArribaRegionIndex(_genes.Select(g => (g.Contig, g.Start, g.End)));
        }

        /// <summary>The genes that contain a position; fits <see cref="ArribaGenesAt"/>.</summary>
        public IReadOnlyList<ArribaGene> GetGenes(int contig, int position) => GetGenes(contig, position, position);

        /// <summary>The genes of an alignment from <paramref name="start"/> to <paramref name="end"/>: those at both ends (within 2 bases) or, when no gene is at both, those at either end.</summary>
        public IReadOnlyList<ArribaGene> GetGenes(int contig, int start, int end) => _index.Find(contig, start, end).Select(i => _genes[i]).ToArray();

        /// <summary>Positions of the genes in the list instead of the genes.</summary>
        internal IReadOnlyList<int> Find(int contig, int start, int end) => _index.Find(contig, start, end);

        /// <summary><c>gene_annotation_index[contig]</c>: last position of a region and the genes there, as positions in the list of genes.</summary>
        internal SortedList<int, List<int>> Regions(int contig) => _index.Regions(contig);

        /// <summary><c>lower_bound(position)-&gt;first</c>: the next coordinate at which the set of genes changes, <c>null</c> at the end of the contig's index.</summary>
        internal int? NextBoundary(int contig, int position)
        {
            SortedList<int, List<int>> regions = _index.Regions(contig);
            int at = ArribaRegionIndex.LowerBound(regions, position);
            return at != regions.Count ? regions.Keys[at] : null;
        }
    }

    /// <summary>
    /// The annotation of a run: the genes (<c>gene_annotation</c>), their exons and the two coordinate indices. <see cref="BuildArribaGeneAnnotation"/> makes it from a GTF or GFF3 file;
    /// <see cref="AnnotateArribaFragments"/> returns it with the intergenic regions of the sample added.
    /// </summary>
    public sealed class ArribaGeneAnnotation
    {
        /// <summary>An annotation from genes and exons made by the caller.</summary>
        /// <param name="genes">Genes in the order of the annotation; <see cref="ArribaGene.Id"/> is the position in this list, as Arriba assigns it.</param>
        /// <param name="exons">Exons in the order of the annotation.</param>
        /// <param name="contigs">Contig names by id (optional).</param>
        /// <exception cref="ArgumentException">A gene or an exon is <c>null</c>, a gene has another id than its position, or an exon belongs to a gene that is not in the list.</exception>
        public ArribaGeneAnnotation(IEnumerable<ArribaGene> genes, IEnumerable<ArribaExon> exons, IReadOnlyList<string>? contigs = null)
            : this(CheckGenes(genes), new ArribaExonIndex(exons), contigs ?? [])
        {
            foreach (ArribaExon exon in ExonIndex.Exons)
            {
                if (exon.Gene.Id < 0 || exon.Gene.Id >= Genes.Count || !ReferenceEquals(Genes[exon.Gene.Id], exon.Gene))
                {
                    throw new ArgumentException($"The exon {exon.Start}-{exon.End} belongs to a gene that is not in the list of genes.", nameof(exons));
                }
            }
        }

        internal ArribaGeneAnnotation(IReadOnlyList<ArribaGene> genes, ArribaExonIndex exonIndex, IReadOnlyList<string> contigs) =>
            (Genes, ExonIndex, GeneIndex, Contigs) = (genes, exonIndex, new ArribaGeneIndex(genes), contigs);

        private static ArribaGene[] CheckGenes(IEnumerable<ArribaGene> genes)
        {
            ArgumentNullException.ThrowIfNull(genes);
            ArribaGene[] list = genes.ToArray();
            for (int i = 0; i < list.Length; i++)
            {
                if (list[i] is null || list[i].Id != i)
                {
                    throw new ArgumentException(list[i] is null ? $"Gene {i} is null." : $"Gene {i} has the id {list[i].Id}; the ids are the positions in the list.", nameof(genes));
                }
            }

            return list;
        }

        /// <summary>The genes; <see cref="ArribaGene.Id"/> is the position in this list.</summary>
        public IReadOnlyList<ArribaGene> Genes { get; }

        /// <summary><c>exon_annotation_index</c>.</summary>
        public ArribaExonIndex ExonIndex { get; }

        /// <summary><c>gene_annotation_index</c>.</summary>
        public ArribaGeneIndex GeneIndex { get; }

        /// <summary>Contig names by id, without the <c>chr</c> prefix (<c>contigs</c>); empty when the caller gave none.</summary>
        public IReadOnlyList<string> Contigs { get; }
    }

    /// <summary>
    /// Makes the annotation of the Arriba stages from loaded gene models, so that one GTF or GFF3 file (<see cref="BuildFusionGeneAnnotation"/>) serves both the stages and
    /// <see cref="ResolveFusionTranscripts"/>: 0-based coordinates, exons linked within their transcript, exonic lengths as computed in <c>main()</c> of Arriba, genes that reach beyond the end of their contig
    /// left out (<c>read_annotation_gtf</c>).
    /// </summary>
    /// <param name="annotation">Gene models.</param>
    /// <param name="contigNames">
    /// Contig names in the order of their ids, i.e. the order of the assembly (<c>chr1</c> and <c>1</c>, <c>chrM</c> and <c>MT</c> are the same contig). Contigs of genes that the list lacks get the next ids in
    /// the order of the genes and are added to <see cref="ArribaGeneAnnotation.Contigs"/>.
    /// </param>
    /// <param name="assembly">Contig id to reference sequence, to leave out genes beyond the end of a contig; <c>null</c>: no such check.</param>
    /// <exception cref="ArgumentException">A contig name is <c>null</c> or occurs twice, or a gene has a coordinate beyond the 32 bits of Arriba.</exception>
    public static ArribaGeneAnnotation BuildArribaGeneAnnotation(
        FusionGeneAnnotation annotation, IReadOnlyList<string> contigNames, IReadOnlyDictionary<int, string>? assembly = null)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        ArgumentNullException.ThrowIfNull(contigNames);
        var contigs = new List<string>();
        var contigIds = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string name in contigNames)
        {
            contigs.Add(NormalizeContig(name ?? throw new ArgumentException("A contig name is null.", nameof(contigNames))));
            if (!contigIds.TryAdd(contigs[^1], contigs.Count - 1))
            {
                throw new ArgumentException($"The contig {contigs[^1]} occurs twice.", nameof(contigNames));
            }
        }

        var models = new List<(FusionGene Gene, int Contig)>();
        foreach (FusionGene gene in annotation.Genes)
        {
            string name = NormalizeContig(gene.Chromosome);
            if (!contigIds.TryGetValue(name, out int contig))
            {
                contigIds[name] = contig = contigs.Count;
                contigs.Add(name);
            }

            if (gene.AnnotatedEnd > int.MaxValue || gene.Start < 1)
            {
                throw new ArgumentException($"Gene {gene.GeneId} has coordinates outside 1..{int.MaxValue}.", nameof(annotation));
            }

            if (assembly is null || !assembly.TryGetValue(contig, out string? sequence) || gene.AnnotatedEnd <= sequence.Length)
            {
                models.Add((gene, contig));
            }
        }

        // exons in the order of the file
        var records = new List<(int Order, int Gene, FusionTranscript Transcript, int Exon)>();
        for (int g = 0; g < models.Count; g++)
        {
            foreach (FusionTranscript transcript in models[g].Gene.Transcripts)
            {
                for (int e = 0; e < transcript.Exons.Count; e++)
                {
                    (int order, int owner) = transcript.ExonRecords[e];
                    if (owner == models[g].Gene.Order)
                    {
                        records.Add((order, g, transcript, e));
                    }
                }
            }
        }

        records = records.OrderBy(r => r.Order).ToList();
        var index = new ArribaRegionIndex(records.Select(r => (models[r.Gene].Contig, (int)r.Transcript.Exons[r.Exon].Start - 1, (int)r.Transcript.Exons[r.Exon].End - 1)));

        // main(): "calculate sum of the lengths of all exons for each gene"
        var exonicLengths = new int[models.Count];
        foreach (SortedList<int, List<int>> regions in index.AllRegions)
        {
            int regionStart = 0;
            foreach ((int regionEnd, List<int> exons) in regions)
            {
                int previousGene = -1;
                foreach (int gene in exons.Select(i => records[i].Gene))
                {
                    if (gene != previousGene)
                    {
                        exonicLengths[gene] += regionEnd - regionStart;
                        previousGene = gene;
                    }
                }

                regionStart = regionEnd;
            }
        }

        ArribaGene[] genes = models.Select((m, id) => new ArribaGene
        {
            Id = id, Contig = m.Contig, Start = (int)m.Gene.Start - 1, End = (int)m.Gene.End - 1, ForwardStrand = m.Gene.OnForwardStrand, IsProteinCoding = m.Gene.IsProteinCoding,
            ExonicLength = exonicLengths[id] != 0 ? exonicLengths[id] : (int)(m.Gene.End - m.Gene.Start), Name = m.Gene.GeneName, Source = m.Gene
        }).ToArray();
        ArribaExon[] exonRecords = records.Select(r =>
        {
            IReadOnlyList<FusionExon> exons = r.Transcript.Exons;
            FusionExon exon = exons[r.Exon];
            return new ArribaExon
            {
                Gene = genes[r.Gene], Start = (int)exon.Start - 1, End = (int)exon.End - 1, HasPreviousExon = r.Exon > 0,
                NextExonStart = r.Exon + 1 < exons.Count ? (int)exons[r.Exon + 1].Start - 1 : null, CodingRegionStart = (int)exon.CodingStart - 1, CodingRegionEnd = (int)exon.CodingEnd - 1, Source = (r.Transcript, r.Exon)
            };
        }).ToArray();
        return new ArribaGeneAnnotation(genes, new ArribaExonIndex(exonRecords, index), contigs);
    }

    #endregion
}
