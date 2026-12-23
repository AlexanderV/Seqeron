namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Arriba stages that use structural variants found by whole-genome sequencing, and the confidence score of an event, ported from <c>suhrig/arriba</c> v2.5.1
/// (<c>source/filter_genomic_support.cpp</c>): the parser of the <c>-d</c> file (four-column format or VCF, detected per line), <c>mark_genomic_support</c>,
/// <c>assign_confidence</c>, <c>filter_no_genomic_support</c> and <c>recover_genomic_support</c>.
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba genomic support and confidence (ONCO-FUSION-001, review 2026-09 B23 WP12 / A1-35)

    /// <summary>Arriba <c>confidence_t</c>: <c>CONFIDENCE_LOW</c> (0), <c>CONFIDENCE_MEDIUM</c> (1), <c>CONFIDENCE_HIGH</c> (2).</summary>
    public enum ArribaConfidence
    {
        Low = 0, Medium = 1, High = 2
    }

    /// <summary>
    /// One adjacency of a structural variant found by whole-genome sequencing: two breakpoints (contig ids, 0-based positions) and the side on which the partner is
    /// attached. The lower coordinate comes first (<see cref="Normalized"/>), as in Arriba's index and in <see cref="ArribaFusionEvent"/>.
    /// </summary>
    public readonly record struct ArribaGenomicBreakpoint(
        int Contig1, int Position1, BreakpointDirection Direction1, int Contig2, int Position2, BreakpointDirection Direction2)
    {
        /// <summary>The same adjacency with the lower (contig, position) first ("make sure we index by the smaller coordinate").</summary>
        public ArribaGenomicBreakpoint Normalized() => Contig2 < Contig1 || (Contig2 == Contig1 && Position2 < Position1)
            ? this with { Contig1 = Contig2, Position1 = Position2, Direction1 = Direction2, Contig2 = Contig1, Position2 = Position1, Direction2 = Direction1 }
            : this;
    }

    /// <summary>Arriba <c>-D</c> default (<c>options.max_genomic_breakpoint_distance = 100000</c>).</summary>
    public const int DefaultArribaMaxGenomicBreakpointDistance = 100000;

    // Genomic breakpoints may lie this many bases on the wrong side of the transcriptomic breakpoint ("allows for some alignment flexibility").
    private const int ArribaGenomicBreakpointTolerance = 5;

    // `parse_breakpoint`: contig:position (split at the last colon because contig names may contain colons), 1-based -> 0-based.
    private static bool ArribaParseBreakpoint(string breakpoint, IReadOnlyDictionary<string, int> contigs, out int contig, out int position)
    {
        contig = 0;
        position = 0;
        int separator = breakpoint.LastIndexOf(':');
        if (separator < 0 || !contigs.TryGetValue(ArribaRemoveChr(breakpoint[..separator]), out contig)
            || !ArribaStrToInt(breakpoint[(separator + 1)..], out position))
        {
            return false;
        }

        position = unchecked(position - 1);
        return true;
    }

    // `parse_direction`
    private static bool ArribaParseDirection(string text, out BreakpointDirection direction)
    {
        direction = text is "upstream" or "-" ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
        return text is "upstream" or "-" or "downstream" or "+";
    }

    // `parse_vcf_info`: value of `field=` in a semicolon-separated INFO column (first occurrence at the start or behind a semicolon); null when absent.
    private static string? ArribaParseVcfInfo(string info, string field)
    {
        int start;
        if (info.StartsWith(field + "=", StringComparison.Ordinal))
        {
            start = field.Length + 1;
        }
        else
        {
            start = info.IndexOf(";" + field + "=", StringComparison.Ordinal);
            if (start < 0)
            {
                return null;
            }

            start += field.Length + 2;
        }

        int end = info.IndexOf(';', start);
        return end < 0 ? info[start..] : info[start..end];
    }

    private enum ArribaBreakpointLine
    {
        Parsed, Ignored, Malformed
    }

    /// <summary>
    /// Parses the structural variants of Arriba's <c>-d</c> file. Every line is first read as Arriba's four-column format
    /// (<c>contig:position</c>, <c>contig:position</c>, direction, direction; 1-based; a direction is <c>upstream</c>/<c>-</c> or <c>downstream</c>/<c>+</c>; further
    /// columns are ignored) and, when that fails, as a VCF record with <c>SVTYPE</c> in INFO:
    /// <c>BND</c> (mate and orientation from the brackets of ALT), <c>DEL</c>, <c>DUP</c>, <c>INV</c> (<c>END</c> in INFO; <c>INV</c> yields two adjacencies).
    /// Empty lines and lines starting with <c>#</c> are skipped. <c>chr</c> is stripped from contig names and <c>M</c> becomes <c>MT</c>.
    /// </summary>
    /// <remarks>
    /// Behaviour of the reference that is easy to miss: (1) only VCF records whose FILTER is exactly <c>PASS</c> are used - records with <c>.</c> (no filter applied) are
    /// dropped without a warning; (2) single breakends (ALT without a bracket pair that starts or ends with <c>.</c>) are dropped without a warning;
    /// (3) other SV types (<c>INS</c>, <c>TRA</c>, <c>DUP:TANDEM</c> ...) and unknown contigs count as malformed.
    /// </remarks>
    /// <param name="lines">Lines of the file (a trailing carriage return is removed).</param>
    /// <param name="contigs">Contig name (without <c>chr</c>) to contig id.</param>
    /// <param name="malformedLines">Receives the lines for which Arriba prints "WARNING: failed to parse line"; may be null.</param>
    /// <returns>The adjacencies in file order, lower coordinate first.</returns>
    /// <exception cref="ArgumentException">A line is <c>null</c>.</exception>
    public static IReadOnlyList<ArribaGenomicBreakpoint> ParseArribaGenomicBreakpoints(
        IEnumerable<string> lines, IReadOnlyDictionary<string, int> contigs, ICollection<string>? malformedLines = null)
    {
        ArgumentNullException.ThrowIfNull(lines);
        ArgumentNullException.ThrowIfNull(contigs);
        var result = new List<ArribaGenomicBreakpoint>();
        foreach (string? rawLine in lines)
        {
            if (rawLine is null)
            {
                throw new ArgumentException("A line is null.", nameof(lines));
            }

            string line = rawLine.EndsWith('\r') ? rawLine[..^1] : rawLine;
            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            if (ParseArribaGenomicBreakpointLine(line, contigs, result) == ArribaBreakpointLine.Malformed)
            {
                malformedLines?.Add(line);
            }
        }

        return result;
    }

    private static ArribaBreakpointLine ParseArribaGenomicBreakpointLine(
        string line, IReadOnlyDictionary<string, int> contigs, List<ArribaGenomicBreakpoint> result)
    {
        string[] columns = line.Split('\t');
        string Column(int index) => index < columns.Length ? columns[index] : "";

        // Arriba's four-column format
        if (ArribaParseBreakpoint(Column(0), contigs, out int contig1, out int position1)
            && ArribaParseBreakpoint(Column(1), contigs, out int contig2, out int position2)
            && ArribaParseDirection(Column(2), out BreakpointDirection direction1)
            && ArribaParseDirection(Column(3), out BreakpointDirection direction2))
        {
            result.Add(new ArribaGenomicBreakpoint(contig1, position1, direction1, contig2, position2, direction2).Normalized());
            return ArribaBreakpointLine.Parsed;
        }

        // VCF: CHROM POS ID REF ALT QUAL FILTER INFO
        string chrom = Column(0), alt = Column(4), info = Column(7);
        string? svType = ArribaParseVcfInfo(info, "SVTYPE");
        string mate;
        if (svType == null)
        {
            return ArribaBreakpointLine.Malformed;
        }

        if (svType == "BND")
        {
            int first = alt.AsSpan().IndexOfAny('[', ']');
            int second = first < 0 ? -1 : alt.IndexOf(alt[first], first + 1);
            if (second < 0)
            {
                bool singleBreakend = alt.Length > 0 && (alt[0] == '.' || alt[^1] == '.');
                return singleBreakend ? ArribaBreakpointLine.Ignored : ArribaBreakpointLine.Malformed;
            }

            direction1 = first == 0 ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
            direction2 = alt[first] == '[' ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
            mate = alt[(first + 1)..second];
        }
        else
        {
            string? end = ArribaParseVcfInfo(info, "END");
            if (end == null)
            {
                return ArribaBreakpointLine.Malformed;
            }

            mate = chrom + ":" + end;
            switch (svType)
            {
                case "INV":
                    direction1 = direction2 = BreakpointDirection.Downstream;
                    break;
                case "DEL":
                    direction1 = BreakpointDirection.Downstream;
                    direction2 = BreakpointDirection.Upstream;
                    break;
                case "DUP":
                    direction1 = BreakpointDirection.Upstream;
                    direction2 = BreakpointDirection.Downstream;
                    break;
                default:
                    return ArribaBreakpointLine.Malformed;
            }
        }

        if (!ArribaParseBreakpoint(chrom + ":" + Column(1), contigs, out contig1, out position1)
            || !ArribaParseBreakpoint(mate, contigs, out contig2, out position2))
        {
            return ArribaBreakpointLine.Malformed;
        }

        if (Column(6) != "PASS")
        {
            return ArribaBreakpointLine.Ignored;
        }

        ArribaGenomicBreakpoint adjacency = new ArribaGenomicBreakpoint(contig1, position1, direction1, contig2, position2, direction2).Normalized();
        result.Add(adjacency);
        if (svType == "INV")
        {
            // SVTYPE=INV encodes two adjacencies
            result.Add(adjacency with { Direction1 = BreakpointDirection.Upstream, Direction2 = BreakpointDirection.Upstream });
        }

        return ArribaBreakpointLine.Parsed;
    }

    // `is_genomic_breakpoint_close_enough`: between 5 bases on the wrong side of the transcriptomic breakpoint and max_distance beyond the end of the gene
    // (beyond the breakpoint itself in intergenic regions).
    private static bool IsGenomicBreakpointCloseEnough(BreakpointDirection direction, int genomic, int transcriptomic, ArribaGene gene, int maxDistance)
    {
        if (direction == BreakpointDirection.Upstream)
        {
            long mostDistal = (long)(gene.IsDummy ? transcriptomic : gene.Start) - maxDistance;
            return genomic >= mostDistal && genomic <= (long)transcriptomic + ArribaGenomicBreakpointTolerance;
        }
        else
        {
            long mostDistal = (long)(gene.IsDummy ? transcriptomic : gene.End) + maxDistance;
            return genomic <= mostDistal && genomic >= (long)transcriptomic - ArribaGenomicBreakpointTolerance;
        }
    }

    // Extra checks of `mark_genomic_support` for two breakpoints on the same contig (avoid false associations).
    private static bool IsConsistentIntrachromosomalSupport(ArribaFusionEvent f, int genomic1, int genomic2, int maxItdLength)
    {
        if (f.Contig1 != f.Contig2)
        {
            return true;
        }

        bool upstream1 = f.Direction1 == BreakpointDirection.Upstream, upstream2 = f.Direction2 == BreakpointDirection.Upstream;
        return (upstream1, upstream2) switch
        {
            // duplications; for internal tandem duplications the distances must not exceed the ITD length
            (true, false) => !f.IsInternalTandemDuplication(maxItdLength)
                || ((long)f.Breakpoint1 - genomic1 < maxItdLength && (long)genomic2 - f.Breakpoint2 < maxItdLength),
            // deletions: both genomic breakpoints must be between the transcriptomic breakpoints
            (false, true) => genomic1 < f.Breakpoint2 && genomic2 > f.Breakpoint1,
            // inversions: one genomic breakpoint must be between the transcriptomic breakpoints
            (true, true) => genomic2 > f.Breakpoint1,
            (false, false) => genomic1 < f.Breakpoint2
        };
    }

    // `abs(genomic1 - breakpoint1) + abs(genomic2 - breakpoint2)`
    private static long GenomicBreakpointDistance(ArribaFusionEvent f, int genomic1, int genomic2) =>
        Math.Abs((long)f.Breakpoint1 - genomic1) + Math.Abs((long)f.Breakpoint2 - genomic2);

    /// <summary>
    /// Arriba <c>mark_genomic_support</c>: sets <see cref="ArribaFusionEvent.ClosestGenomicBreakpoint1"/> / <see cref="ArribaFusionEvent.ClosestGenomicBreakpoint2"/> of every event
    /// (discarded ones included) to the structural variant with the same contigs and directions whose summed distance to the two breakpoints is smallest. A genomic breakpoint
    /// supports a transcriptomic one when it lies on the side of the partner (5 bases of tolerance) at most <paramref name="maxDistance"/> bases beyond the end
    /// of the gene; in intergenic regions (<see cref="ArribaGene.IsDummy"/>) the distance counts from the breakpoint. Among equally distant variants the one with the
    /// higher first position wins, then the first in the list.
    /// </summary>
    /// <remarks>
    /// Two behaviours of the reference that look unintended are reproduced (both locked against the executed C++):
    /// <list type="bullet">
    /// <item>When <see cref="ArribaFusionEvent.Direction1"/> is downstream, only the genomic positions nearest to breakpoint 1 are examined: the search loop steps towards lower
    /// coordinates in both cases, so it ends immediately. If that nearest variant does not match breakpoint 2, a matching variant slightly farther away is not found and the event stays unmarked.</item>
    /// <item>The tolerance of an upstream breakpoint 1 is 4 bases, not 5 (<c>lower_bound(breakpoint1 + 5)</c> followed by a step back); breakpoint 2 and downstream breakpoints use 5.</item>
    /// </list>
    /// </remarks>
    /// <param name="events">Events; the first breakpoint has the lower coordinate, as in Arriba.</param>
    /// <param name="genomicBreakpoints">Structural variants, e.g. from <see cref="ParseArribaGenomicBreakpoints"/>.</param>
    /// <param name="maxDistance"><c>-D</c> (default <see cref="DefaultArribaMaxGenomicBreakpointDistance"/>, &gt;= 0).</param>
    /// <param name="maxItdLength"><c>-l</c> (default <see cref="DefaultArribaMaxItdLength"/>, &gt;= 1).</param>
    /// <returns>The number of events with genomic support.</returns>
    public static int MarkArribaGenomicSupport(
        IReadOnlyList<ArribaFusionEvent> events, IEnumerable<ArribaGenomicBreakpoint> genomicBreakpoints,
        int maxDistance = DefaultArribaMaxGenomicBreakpointDistance, int maxItdLength = DefaultArribaMaxItdLength)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(genomicBreakpoints);
        ArgumentOutOfRangeException.ThrowIfNegative(maxDistance);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxItdLength, 1);

        // (contigs, directions) -> first position -> second positions in input order
        var index = new Dictionary<(int, int, BreakpointDirection, BreakpointDirection), Dictionary<int, List<int>>>();
        foreach (ArribaGenomicBreakpoint raw in genomicBreakpoints)
        {
            ArribaGenomicBreakpoint b = raw.Normalized();
            var key = (b.Contig1, b.Contig2, b.Direction1, b.Direction2);
            if (!index.TryGetValue(key, out var byPosition))
            {
                index[key] = byPosition = new Dictionary<int, List<int>>();
            }

            if (!byPosition.TryGetValue(b.Position1, out List<int>? partners))
            {
                byPosition[b.Position1] = partners = new List<int>();
            }

            partners.Add(b.Position2);
        }

        var sortedPositions = new Dictionary<(int, int, BreakpointDirection, BreakpointDirection), int[]>();
        foreach (var (key, byPosition) in index)
        {
            int[] positions = byPosition.Keys.ToArray();
            Array.Sort(positions);
            sortedPositions[key] = positions;
        }

        int marked = 0;
        foreach (ArribaFusionEvent f in events)
        {
            var key = (f.Contig1, f.Contig2, f.Direction1, f.Direction2);
            if (index.TryGetValue(key, out var byPosition))
            {
                FindClosestGenomicBreakpoint(f, sortedPositions[key], byPosition, maxDistance, maxItdLength);
            }

            if (f.ClosestGenomicBreakpoint1 >= 0)
            {
                marked++;
            }
        }

        return marked;
    }

    private static void FindClosestGenomicBreakpoint(
        ArribaFusionEvent f, int[] positions, Dictionary<int, List<int>> partnersByPosition, int maxDistance, int maxItdLength)
    {
        bool upstream = f.Direction1 == BreakpointDirection.Upstream;
        int at = Array.BinarySearch(positions, unchecked(f.Breakpoint1 + (upstream ? ArribaGenomicBreakpointTolerance : -ArribaGenomicBreakpointTolerance)));
        if (at < 0)
        {
            at = ~at; // lower_bound
        }

        if (upstream)
        {
            at--; // lower_bound returns the next downstream position; -1 = nothing upstream of the fusion breakpoint
        }

        if (at < 0 || at == positions.Length)
        {
            return;
        }

        // The reference steps towards lower coordinates for both directions: for a downstream breakpoint the loop ends after the nearest position (see remarks).
        for (; at >= 0 && IsGenomicBreakpointCloseEnough(f.Direction1, positions[at], f.Breakpoint1, f.Gene1, maxDistance); at--)
        {
            int genomic1 = positions[at];
            foreach (int genomic2 in partnersByPosition[genomic1])
            {
                if (!IsGenomicBreakpointCloseEnough(f.Direction2, genomic2, f.Breakpoint2, f.Gene2, maxDistance)
                    || !IsConsistentIntrachromosomalSupport(f, genomic1, genomic2, maxItdLength))
                {
                    continue;
                }

                if (f.ClosestGenomicBreakpoint1 < 0 || f.ClosestGenomicBreakpoint2 < 0
                    || GenomicBreakpointDistance(f, f.ClosestGenomicBreakpoint1, f.ClosestGenomicBreakpoint2) > GenomicBreakpointDistance(f, genomic1, genomic2))
                {
                    f.ClosestGenomicBreakpoint1 = genomic1;
                    f.ClosestGenomicBreakpoint2 = genomic2;
                }
            }
        }
    }

    /// <summary>
    /// Arriba <c>assign_confidence</c>: sets <see cref="ArribaFusionEvent.Confidence"/> of every event. Discarded events are low. The others start high and are lowered or lifted by the
    /// e-value and the number of supporting reads, the kind of event (read-through, intragenic, internal tandem duplication), other events of the same genes (further
    /// deletions, further spliced breakpoints), splice-sites, the balance of split reads and discordant mates, the fraction of the coverage that supports the event, and a supporting structural
    /// variant (<see cref="MarkArribaGenomicSupport"/>).
    /// </summary>
    /// <remarks>
    /// The supporting fraction of the coverage counts all fragments of the event, duplicates and discarded ones included (<c>split_read1_list.size()</c> ...): supply the lists or
    /// <see cref="ArribaFusionEvent.SplitReadList1Count"/>, <see cref="ArribaFusionEvent.SplitReadList2Count"/> and <see cref="ArribaFusionEvent.DiscordantMateListCount"/>. As in the reference, the search for further
    /// spliced breakpoints of the same gene pair also counts events that were discarded.
    /// </remarks>
    public static void AssignArribaConfidence(IReadOnlyList<ArribaFusionEvent> events, IArribaCoverage coverage)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(coverage);

        var eventsByGene = new Dictionary<ArribaGene, List<ArribaFusionEvent>>(ReferenceEqualityComparer.Instance);
        foreach (ArribaFusionEvent f in events)
        {
            AddByGene(f.Gene1, f);
            if (!ReferenceEquals(f.Gene1, f.Gene2))
            {
                AddByGene(f.Gene2, f);
            }
        }

        void AddByGene(ArribaGene gene, ArribaFusionEvent f)
        {
            if (!eventsByGene.TryGetValue(gene, out List<ArribaFusionEvent>? list))
            {
                eventsByGene[gene] = list = new List<ArribaFusionEvent>();
            }

            list.Add(f);
        }

        // Arriba counts the matches in both lists but only tests whether there are any.
        bool AnyEventOfGenes(ArribaFusionEvent f, Func<ArribaFusionEvent, ArribaFusionEvent, bool> matches) =>
            eventsByGene[f.Gene1].Exists(other => matches(f, other)) || eventsByGene[f.Gene2].Exists(other => matches(f, other));

        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                f.Confidence = ArribaConfidence.Low; // discarded events get low confidence, no matter what
                continue;
            }

            int coverage1 = coverage.GetCoverage(f.Contig1, f.Breakpoint1, OppositeDirection(f.Direction1));
            int coverage2 = coverage.GetCoverage(f.Contig2, f.Breakpoint2, OppositeDirection(f.Direction2));
            int fragments = SplitListSize(f) + DiscordantMateListSize(f);
            float coverageFraction = (float)fragments / Math.Max(1, Math.Max(coverage1, coverage2));

            f.Confidence = ScoreArribaEvent(f, coverageFraction, AnyEventOfGenes);
        }
    }

    private static BreakpointDirection OppositeDirection(BreakpointDirection direction) =>
        direction == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream;

    // Another deletion-like event that shares exactly one gene with `f` and overlaps it (it may arise from the same genomic deletion).
    // (Coordinates are compared without looking at the contig of the partner: as in the reference.)
    private static bool IsOverlappingDeletionOfSameGene(ArribaFusionEvent f, ArribaFusionEvent other) =>
        other.Filter == ArribaFilter.None
        && other.SplitReads1 + other.SplitReads2 > 0
        && other.Direction1 == BreakpointDirection.Downstream && other.Direction2 == BreakpointDirection.Upstream
        && ReferenceEquals(other.Gene1, f.Gene1) != ReferenceEquals(other.Gene2, f.Gene2) // don't count different isoforms
        && (other.Breakpoint1 != f.Breakpoint1 || other.Breakpoint2 != f.Breakpoint2)
        && other.Breakpoint2 > f.Breakpoint1 && other.Breakpoint1 < f.Breakpoint2;

    // Another event of the same gene pair with two spliced breakpoints, at least one of them more than 2 bases away. (No test of the filter: as in the reference.)
    private static bool IsOtherSplicedBreakpointOfSameGenes(ArribaFusionEvent f, ArribaFusionEvent other) =>
        ReferenceEquals(other.Gene1, f.Gene1) && ReferenceEquals(other.Gene2, f.Gene2)
        && other.Spliced1 && other.Spliced2
        && (Math.Abs(other.Breakpoint1 - f.Breakpoint1) > 2 || Math.Abs(other.Breakpoint2 - f.Breakpoint2) > 2);

    private static ArribaConfidence ScoreArribaEvent(
        ArribaFusionEvent f, float coverageFraction, Func<ArribaFusionEvent, Func<ArribaFusionEvent, ArribaFusionEvent, bool>, bool> anyEventOfGenes)
    {
        bool sameGene = ReferenceEquals(f.Gene1, f.Gene2);
        int splitReads = f.SplitReads1 + f.SplitReads2;
        ArribaConfidence confidence = ArribaConfidence.High;

        // `evalue > 0.3` compares the single-precision e-value with a double literal, as in C++
        if (f.EValue > 0.3 || f.SupportingReads < 2)
        {
            confidence = ArribaConfidence.Low; // poor support, regardless of the location
        }
        else if (f.IsReadThrough)
        {
            confidence = ArribaConfidence.Low;
            int evidenceClasses = (f.SplitReads1 > 0 ? 1 : 0) + (f.SplitReads2 > 0 ? 1 : 0) + (f.DiscordantMates > 0 ? 1 : 0);
            if (evidenceClasses >= 2 && f.SupportingReads >= 10)
            {
                confidence = splitReads >= 10 && coverageFraction > 0.07 ? ArribaConfidence.High : ArribaConfidence.Medium;
            }
            else if (anyEventOfGenes(f, IsOverlappingDeletionOfSameGene))
            {
                confidence = ArribaConfidence.Medium;
            }
        }
        else if (f.BreakpointOverlapsBothGenes || sameGene)
        {
            // intragenic events are mostly artifacts, above all those with both breakpoints in exons
            confidence = ArribaConfidence.Low;
            if (splitReads > 0 && !(f.Exonic1 && f.Exonic2))
            {
                int required = !f.Exonic1 && !f.Exonic2 ? 0 : 3; // one exonic breakpoint: more than 3 split reads on both sides
                confidence = f.SplitReads1 > required && f.SplitReads2 > required ? ArribaConfidence.High : ArribaConfidence.Medium;
            }
        }

        // rescued internal tandem duplications
        if (confidence == ArribaConfidence.Low && sameGene && f.Exonic1 && f.Exonic2 && !f.Spliced1 && !f.Spliced2
            && f.Breakpoint2 - f.Breakpoint1 < 100 && f.SplitReads1 > 0 && f.SplitReads2 > 0 && splitReads >= 10 && coverageFraction > 0.15
            && f.Direction1 == BreakpointDirection.Upstream && f.Direction2 == BreakpointDirection.Downstream)
        {
            confidence = ArribaConfidence.Medium;
        }

        // several spliced events between the same pair of genes
        if (confidence < ArribaConfidence.High && f.Spliced1 && f.Spliced2 && !f.IsReadThrough && !sameGene
            && anyEventOfGenes(f, IsOtherSplicedBreakpointOfSameGenes))
        {
            confidence++;
        }

        // true events between different genes are likely to have at least one spliced breakpoint
        if (!sameGene && confidence > ArribaConfidence.Low && !f.Spliced1 && !f.Spliced2)
        {
            confidence--;
        }

        // excellent support, regardless of splicing
        if (f.SplitReads1 > 20 && f.SplitReads2 > 20 && f.SupportingReads > 60)
        {
            confidence = ArribaConfidence.High;
        }

        if (confidence > ArribaConfidence.Low)
        {
            // there should be supporting reads from both ends of the fusion, and split reads and discordant mates should be somewhat balanced
            if (splitReads == 0 || f.SplitReads1 + f.DiscordantMates == 0 || f.SplitReads2 + f.DiscordantMates == 0
                || splitReads * 20 < f.DiscordantMates)
            {
                confidence--;
            }
            else if (f.EValue > 0.2 || coverageFraction < 0.01)
            {
                confidence = ArribaConfidence.Medium; // not overwhelming compared to the coverage
            }
        }

        // a supporting structural variant
        if (confidence < ArribaConfidence.High && f.ClosestGenomicBreakpoint1 >= 0
            && ((f.EValue < 0.3 && f.SupportingReads >= 2)
                || (f.Spliced1 && f.Spliced2 && !sameGene)
                || GenomicBreakpointDistance(f, f.ClosestGenomicBreakpoint1, f.ClosestGenomicBreakpoint2) < 20000
                || f.Contig1 != f.Contig2
                || (Math.Abs(f.Breakpoint2 - f.Breakpoint1) > 1000000 && !sameGene)))
        {
            confidence++;
        }

        return confidence;
    }

    /// <summary>
    /// Arriba <c>filter_no_genomic_support</c>: low-confidence events (<see cref="AssignArribaConfidence"/> must have run) without a supporting structural variant are discarded, unless a breakpoint
    /// is on a viral contig. Arriba runs the stage only when a file with structural variants is given; it should not be used with exome data. Returns the number of remaining events.
    /// </summary>
    /// <param name="viralContigs">Contig ids of viral contigs; may be null.</param>
    public static int FilterArribaNoGenomicSupport(IReadOnlyList<ArribaFusionEvent> events, ISet<int>? viralContigs = null)
    {
        CheckArribaEvents(events);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (f.ClosestGenomicBreakpoint1 < 0 && f.Confidence == ArribaConfidence.Low
                && (viralContigs == null || (!viralContigs.Contains(f.Contig1) && !viralContigs.Contains(f.Contig2))))
            {
                f.Filter = ArribaFilter.NoGenomicSupport;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    /// <summary>
    /// Arriba <c>recover_genomic_support</c> (filter <c>genomic_support</c>): events with a supporting structural variant that were discarded by end_to_end, intronic, mismappers, no_coverage,
    /// in_vitro or relative_support are recovered. Returns the number of remaining events.
    /// </summary>
    public static int RecoverArribaGenomicSupport(IReadOnlyList<ArribaFusionEvent> events)
    {
        CheckArribaEvents(events);
        foreach (ArribaFusionEvent f in events)
        {
            if (f.ClosestGenomicBreakpoint1 >= 0
                && f.Filter is ArribaFilter.EndToEnd or ArribaFilter.Intronic or ArribaFilter.Mismappers or ArribaFilter.NoCoverage
                    or ArribaFilter.InVitro or ArribaFilter.RelativeSupport)
            {
                f.Filter = ArribaFilter.None;
            }
        }

        return CountRemaining(events);
    }

    #endregion
}
