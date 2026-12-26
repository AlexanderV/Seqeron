namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Arriba stages that read the coverage track (<c>coverage_t</c> of <c>read_stats.cpp</c>) and the viral-contig stages, ported from <c>suhrig/arriba</c> v2.5.1:
/// <c>filter_no_coverage.cpp</c>, <c>recover_internal_tandem_duplication.cpp</c>, <c>filter_viral_contigs.cpp</c>, <c>filter_top_expressed_viral_contigs.cpp</c>,
/// <c>filter_low_coverage_viral_contigs.cpp</c>. The BAM-derived inputs are caller-supplied: a coverage object (<see cref="IArribaCoverage"/>, either the
/// port <see cref="ArribaCoverage"/> of <c>coverage_t</c> or any callback implementation), per-contig mapped-read counts and contig sequences.
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba coverage-dependent stages (ONCO-FUSION-001, review 2026-09 B23 WP10 / A1-35, A1-36)

    /// <summary>
    /// The queries of Arriba's <c>coverage_t</c> that the event filters use. Mapping: <c>fragment_starts_here(contig, start, end)</c> and
    /// <c>fragment_ends_here</c> answer whether a non-chimeric fragment starts/ends in one of the 20-bp windows between the coordinates (see
    /// <see cref="ArribaCoverage"/> for the exact window arithmetic); <c>get_coverage(contig, position, direction)</c> returns the read coverage of the 20-bp window
    /// upstream (window index - 1) or downstream (window index + 1) of the position, 0 for upstream positions below 20, and -1 for a contig without coverage.
    /// </summary>
    public interface IArribaCoverage
    {
        /// <summary><c>coverage_t::fragment_starts_here</c>; 0-based positions.</summary>
        bool FragmentStartsHere(int contig, int start, int end);

        /// <summary><c>coverage_t::fragment_ends_here</c>; 0-based positions.</summary>
        bool FragmentEndsHere(int contig, int start, int end);

        /// <summary><c>coverage_t::get_coverage</c>; the position is 0-based.</summary>
        int GetCoverage(int contig, int position, BreakpointDirection direction);
    }

    /// <summary>The BAM fields of one mate that <c>coverage_t::add_fragment</c> reads (<c>core.tid</c>, <c>core.pos</c>, <c>core.flag</c> bits, CIGAR).</summary>
    public sealed class ArribaBamRecord
    {
        /// <summary><c>core.tid</c>.</summary>
        public int Contig { get; init; }

        /// <summary><c>core.pos</c> (0-based).</summary>
        public int Position { get; init; }

        /// <summary><c>BAM_FPAIRED</c>.</summary>
        public bool IsPaired { get; init; }

        /// <summary><c>BAM_FPROPER_PAIR</c>.</summary>
        public bool IsProperPair { get; init; }

        /// <summary><c>BAM_FREVERSE</c>.</summary>
        public bool IsReverse { get; init; }

        /// <summary>CIGAR (never empty).</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        /// <exception cref="ArgumentException">The CIGAR has no element, or an element with a negative length.</exception>
        public required IReadOnlyList<ArribaCigarElement> Cigar { get; init => field = CheckArribaCigar(value); }
    }

    /// <summary>
    /// Port of Arriba's <c>coverage_t</c>: per contig one entry per window of <see cref="Resolution"/> bp that records whether a non-chimeric fragment starts / ends
    /// there and the coverage (reads overlapping at least half of the window, saturating at 65 535). <see cref="FragmentStarts"/>, <see cref="FragmentEnds"/> and
    /// <see cref="Coverage"/> are public, so that a caller that has the tracks from another source can fill them directly.
    /// </summary>
    public sealed class ArribaCoverage : IArribaCoverage
    {
        /// <summary><c>COVERAGE_RESOLUTION</c>.</summary>
        public const int Resolution = 20;

        /// <summary>Per contig: a fragment starts in the window (<c>fragment_starts</c>).</summary>
        public bool[][] FragmentStarts { get; }

        /// <summary>Per contig: a fragment ends in the window (<c>fragment_ends</c>).</summary>
        public bool[][] FragmentEnds { get; }

        /// <summary>Per contig: coverage of the window (<c>coverage</c>).</summary>
        public ushort[][] Coverage { get; }

        /// <summary>
        /// <c>coverage_t::resize</c>: one track per contig; a contig whose sequence length is 0 (not in the assembly or empty) gets an empty track
        /// (reads on it are ignored), otherwise <c>length / 20 + 2</c> windows.
        /// </summary>
        public ArribaCoverage(IReadOnlyList<int> contigLengths)
        {
            ArgumentNullException.ThrowIfNull(contigLengths);
            int n = contigLengths.Count;
            FragmentStarts = new bool[n][];
            FragmentEnds = new bool[n][];
            Coverage = new ushort[n][];
            for (int c = 0; c < n; c++)
            {
                int windows = contigLengths[c] > 0 ? contigLengths[c] / Resolution + 2 : 0;
                FragmentStarts[c] = new bool[windows];
                FragmentEnds[c] = new bool[windows];
                Coverage[c] = new ushort[windows];
            }
        }

        // htslib BAM_CIGAR_TYPE 0x3C1A7: bit 0 = consumes query, bit 1 = consumes reference.
        internal static int CigarType(ArribaCigarOperation op) => (0x3C1A7 >> ((int)op << 1)) & 3;

        /// <summary>
        /// <c>coverage_t::add_fragment</c>. <paramref name="mate2"/> null = single-end data. Note a quirk reproduced from the source: the "clipped => likely split read" tests compare
        /// <c>bam_cigar_type(op)</c> (a 2-bit mask, soft clip = 1) with <c>BAM_CSOFT_CLIP</c> (= 4), which is never true, so a read is chimeric here only when the pair is not proper.
        /// </summary>
        /// <exception cref="ArgumentException">A mate starts before or ends beyond the track of its contig (the original has undefined behaviour); nothing is counted then.</exception>
        public void AddFragment(ArribaBamRecord mate1, ArribaBamRecord? mate2, bool isChimeric)
        {
            ArgumentNullException.ThrowIfNull(mate1);
            mate2 ??= mate1;
            if ((uint)mate1.Contig >= (uint)FragmentStarts.Length || FragmentStarts[mate1.Contig].Length == 0
                || (uint)mate2.Contig >= (uint)FragmentStarts.Length || FragmentStarts[mate2.Contig].Length == 0)
            {
                return;
            }

            CheckWithinTrack(mate1, nameof(mate1));
            CheckWithinTrack(mate2, nameof(mate2));
            const int SoftClipCode = (int)ArribaCigarOperation.SoftClip;
            if (mate1.IsPaired)
            {
                if (!mate1.IsProperPair
                    || (!mate1.IsReverse && CigarType(mate1.Cigar[0].Operation) == SoftClipCode)
                    || (!mate2.IsReverse && CigarType(mate2.Cigar[0].Operation) == SoftClipCode)
                    || (mate1.IsReverse && CigarType(mate1.Cigar[^1].Operation) == SoftClipCode)
                    || (mate2.IsReverse && CigarType(mate2.Cigar[^1].Operation) == SoftClipCode))
                {
                    isChimeric = true;
                }
            }
            else if (CigarType(mate1.Cigar[0].Operation) == SoftClipCode || CigarType(mate1.Cigar[^1].Operation) == SoftClipCode)
            {
                isChimeric = true;
            }

            if (!isChimeric)
            {
                if (!mate1.IsReverse || !mate1.IsPaired)
                {
                    FragmentStarts[mate1.Contig][mate1.Position / Resolution] = true;
                }
                else
                {
                    FragmentStarts[mate2.Contig][mate2.Position / Resolution] = true;
                }
            }

            int position1 = mate1.Position, position2 = mate2.Position;
            int position = Math.Min(position1, position2);
            int window = position / Resolution;
            int i1 = 0, i2 = 0;
            while (true)
            {
                ArribaCigarElement op1 = default, op2 = default;
                uint length1, length2;
                if (i1 < mate1.Cigar.Count)
                {
                    op1 = mate1.Cigar[i1];
                    length1 = (CigarType(op1.Operation) & 2) != 0 ? (uint)op1.Length : 0;
                }
                else
                {
                    length1 = 0;
                    window = Math.Max(window, position2 / Resolution);
                }

                if (i2 < mate2.Cigar.Count)
                {
                    op2 = mate2.Cigar[i2];
                    length2 = (CigarType(op2.Operation) & 2) != 0 ? (uint)op2.Length : 0;
                }
                else
                {
                    length2 = 0;
                    window = Math.Max(window, position1 / Resolution);
                }

                int contig;
                ArribaCigarElement op;
                if (i1 < mate1.Cigar.Count && (unchecked((uint)position1 + length1) < unchecked((uint)position2 + length2) || i2 >= mate2.Cigar.Count))
                {
                    i1++;
                    if (length1 == 0)
                    {
                        continue;
                    }

                    op = op1;
                    contig = mate1.Contig;
                    position1 += (int)length1;
                    position = position1;
                }
                else if (i2 < mate2.Cigar.Count)
                {
                    i2++;
                    if (length2 == 0)
                    {
                        continue;
                    }

                    op = op2;
                    contig = mate2.Contig;
                    position2 += (int)length2;
                    position = position2;
                }
                else
                {
                    break;
                }

                if ((CigarType(op.Operation) & 1) != 0)
                {
                    while (window <= position / Resolution)
                    {
                        if (Coverage[contig][window] < ushort.MaxValue && position - window * Resolution >= Resolution / 2)
                        {
                            Coverage[contig][window]++;
                        }

                        window++;
                    }
                }
                else
                {
                    window = position / Resolution;
                }
            }

            if (!isChimeric)
            {
                if (mate1.IsReverse || !mate1.IsPaired)
                {
                    FragmentEnds[mate1.Contig][(position1 - 1) / Resolution] = true;
                }
                else
                {
                    FragmentEnds[mate2.Contig][(position2 - 1) / Resolution] = true;
                }
            }
        }

        private void CheckWithinTrack(ArribaBamRecord mate, string parameter)
        {
            long end = mate.Position + mate.Cigar.Sum(e => (CigarType(e.Operation) & 2) != 0 ? (long)e.Length : 0);
            if (mate.Position < 0 || end / Resolution >= Coverage[mate.Contig].Length)
            {
                throw new ArgumentException($"The alignment covers {mate.Position}-{end}, which is not within contig {mate.Contig}.", parameter);
            }
        }

        /// <inheritdoc/>
        public bool FragmentStartsHere(int contig, int start, int end)
        {
            if ((uint)contig >= (uint)FragmentStarts.Length)
            {
                return false;
            }

            for (int window = start / Resolution + 1; window <= end / Resolution; ++window)
            {
                if ((uint)window >= (uint)FragmentStarts[contig].Length)
                {
                    return false;
                }

                if (FragmentStarts[contig][window])
                {
                    return true;
                }
            }

            return false;
        }

        /// <inheritdoc/>
        public bool FragmentEndsHere(int contig, int start, int end)
        {
            if ((uint)contig >= (uint)FragmentEnds.Length)
            {
                return false;
            }

            for (int window = start / Resolution; window < end / Resolution; ++window)
            {
                if ((uint)window >= (uint)FragmentEnds[contig].Length)
                {
                    return false;
                }

                if (FragmentEnds[contig][window])
                {
                    return true;
                }
            }

            return false;
        }

        /// <inheritdoc/>
        /// <exception cref="ArgumentOutOfRangeException">The window is outside the track, i.e. <paramref name="position"/> is not on the contig (the original has undefined behaviour).</exception>
        public int GetCoverage(int contig, int position, BreakpointDirection direction)
        {
            if ((uint)contig >= (uint)Coverage.Length || Coverage[contig].Length == 0)
            {
                return -1;
            }

            if (direction == BreakpointDirection.Upstream && position < Resolution)
            {
                return 0;
            }

            int window = position / Resolution + (direction == BreakpointDirection.Upstream ? -1 : 1);
            return window >= 0 && window < Coverage[contig].Length
                ? Coverage[contig][window]
                : throw new ArgumentOutOfRangeException(nameof(position), position, $"The position is not on contig {contig}.");
        }
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_no_coverage.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>filter_no_coverage</c>: an event that is neither well supported (both split-read and discordant evidence for both genes) nor at splice-sites
    /// (read-through: both) is discarded when there is no non-chimeric fragment start (upstream breakpoint) / end (downstream breakpoint) within 200 bp of a
    /// breakpoint that is not in a terminal exon of its gene. Returns the number of remaining events.
    /// </summary>
    public static int FilterArribaNoCoverage(IReadOnlyList<ArribaFusionEvent> events, IArribaCoverage coverage, ArribaExonIndex exonIndex)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(coverage);
        ArgumentNullException.ThrowIfNull(exonIndex);
        const int ScanRange = 200;
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (!f.IsReadThrough)
            {
                if (f.SplitReads1 + f.SplitReads2 != 0 && f.SplitReads1 + f.DiscordantMates != 0 && f.SplitReads2 + f.DiscordantMates != 0)
                {
                    remaining++;
                    continue;
                }

                if (f.Spliced1 || f.Spliced2)
                {
                    remaining++;
                    continue;
                }
            }
            else if (f.Spliced1 && f.Spliced2)
            {
                remaining++;
                continue;
            }

            if (NoCoverageAroundBreakpoint(f, 1, coverage, exonIndex, ScanRange) || NoCoverageAroundBreakpoint(f, 2, coverage, exonIndex, ScanRange))
            {
                f.Filter = ArribaFilter.NoCoverage;
                continue;
            }

            remaining++;
        }

        return remaining;
    }

    private static bool NoCoverageAroundBreakpoint(ArribaFusionEvent f, int which, IArribaCoverage coverage, ArribaExonIndex exonIndex, int scanRange)
    {
        int contig = which == 1 ? f.Contig1 : f.Contig2;
        int breakpoint = which == 1 ? f.Breakpoint1 : f.Breakpoint2;
        ArribaGene gene = which == 1 ? f.Gene1 : f.Gene2;
        BreakpointDirection direction = which == 1 ? f.Direction1 : f.Direction2;
        int anchorStart = which == 1 ? f.AnchorStart1 : f.AnchorStart2;
        foreach (ArribaExon exon in exonIndex.GetExons(contig, breakpoint, breakpoint))
        {
            if (ReferenceEquals(exon.Gene, gene) && (!exon.HasPreviousExon || !exon.HasNextExon))
            {
                return false; // breakpoint is in a terminal exon
            }
        }

        int start, end;
        if (direction == BreakpointDirection.Upstream)
        {
            start = breakpoint;
            if (f.SplitReads1 + f.SplitReads2 == 0)
            {
                start -= scanRange;
            }

            end = Math.Max(breakpoint + scanRange, anchorStart);
            return !coverage.FragmentStartsHere(contig, start, end);
        }

        start = Math.Min(breakpoint - scanRange, anchorStart);
        end = breakpoint;
        if (f.SplitReads1 + f.SplitReads2 == 0)
        {
            end += scanRange;
        }

        return !coverage.FragmentEndsHere(contig, start, end);
    }

    // ---------------------------------------------------------------------------------------------------------------
    // recover_internal_tandem_duplication.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Arriba <c>-Z</c> default (<c>options.min_itd_support</c>).</summary>
    public const int DefaultArribaMinItdSupport = 10;

    /// <summary>Arriba default <c>options.min_itd_allele_fraction</c>.</summary>
    public const float DefaultArribaMinItdAlleleFraction = 0.07f;

    /// <summary>Arriba default <c>options.subsampling_threshold</c>.</summary>
    public const int DefaultArribaSubsamplingThreshold = 300;

    /// <summary>
    /// Arriba <c>recover_internal_tandem_duplication</c>: events discarded by relative_support, intragenic_exonic, hairpin, inconsistently_clipped or mismatches
    /// are recovered when they are exonic internal tandem duplications of a protein-coding gene within one coding region (7 bases of intron protruding allowed),
    /// supported by at least <paramref name="minSupportingReads"/> split reads that make up more than <paramref name="minFractionOfCoverage"/> of the
    /// duplication-corrected coverage (or at least <paramref name="subsamplingThreshold"/> reads). Split reads discarded by hairpin / inconsistently_clipped /
    /// mismatches are restored and counted. <paramref name="allFragments"/> is all of <c>chimeric_alignments</c> (duplication rate estimate).
    /// </summary>
    public static int RecoverArribaInternalTandemDuplication(
        IReadOnlyList<ArribaFusionEvent> events, IReadOnlyCollection<ArribaFragment> allFragments, IArribaCoverage coverage, ArribaExonIndex exonIndex,
        int maxItdLength = DefaultArribaMaxItdLength, int minSupportingReads = DefaultArribaMinItdSupport,
        float minFractionOfCoverage = DefaultArribaMinItdAlleleFraction, int subsamplingThreshold = DefaultArribaSubsamplingThreshold)
    {
        CheckArribaEvents(events);
        CheckArribaFragments(allFragments, alignments: false);
        ArgumentNullException.ThrowIfNull(coverage);
        ArgumentNullException.ThrowIfNull(exonIndex);
        const int ProtrudeIntoIntrons = 7;
        uint duplicates = 0;
        foreach (ArribaFragment fragment in allFragments)
        {
            if (fragment.Filter == ArribaFilter.Duplicates)
            {
                duplicates++;
            }
        }

        float duplicationRate = (float)(1.0 * duplicates / allFragments.Count);
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter is not (ArribaFilter.RelativeSupport or ArribaFilter.IntragenicExonic or ArribaFilter.Hairpin
                or ArribaFilter.InconsistentlyClipped or ArribaFilter.Mismatches))
            {
                continue;
            }

            if (!(ReferenceEquals(f.Gene1, f.Gene2) && f.Exonic1 && f.Exonic2
                && f.Direction1 == BreakpointDirection.Upstream && f.Direction2 == BreakpointDirection.Downstream
                && f.Gene1.IsProteinCoding && unchecked((uint)(f.Breakpoint2 - f.Breakpoint1)) < (uint)maxItdLength))
            {
                continue;
            }

            bool inCodingRegion = false;
            foreach (ArribaExon exon in exonIndex.GetExons(f.Contig1, f.Breakpoint1, f.Breakpoint2))
            {
                if (ReferenceEquals(exon.Gene, f.Gene1)
                    && exon.CodingRegionStart <= f.Breakpoint1 + ProtrudeIntoIntrons && exon.CodingRegionEnd + ProtrudeIntoIntrons >= f.Breakpoint1
                    && exon.CodingRegionStart <= f.Breakpoint2 + ProtrudeIntoIntrons && exon.CodingRegionEnd + ProtrudeIntoIntrons >= f.Breakpoint2)
                {
                    inCodingRegion = true;
                }
            }

            if (!inCodingRegion)
            {
                continue;
            }

            int coverage1 = coverage.GetCoverage(f.Contig1, f.Breakpoint1, f.Direction1 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
            int coverage2 = coverage.GetCoverage(f.Contig2, f.Breakpoint2, f.Direction2 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
            uint splitReads = 0;
            foreach (ArribaFragment r in f.SplitReadList1)
            {
                if (r.Filter is ArribaFilter.None or ArribaFilter.Hairpin or ArribaFilter.InconsistentlyClipped or ArribaFilter.Mismatches)
                {
                    splitReads++;
                }
            }

            foreach (ArribaFragment r in f.SplitReadList2)
            {
                if (r.Filter is ArribaFilter.None or ArribaFilter.Hairpin or ArribaFilter.InconsistentlyClipped or ArribaFilter.Mismatches)
                {
                    splitReads++;
                }
            }

            // 1.0 * split_reads / max(coverage1, coverage2) / (1 - duplication_rate): the last divisor is a float expression.
            double fraction = 1.0 * splitReads / Math.Max(coverage1, coverage2) / (double)(1f - duplicationRate);
            if (splitReads >= (uint)minSupportingReads && (fraction > minFractionOfCoverage || splitReads >= (uint)subsamplingThreshold))
            {
                f.Filter = ArribaFilter.None;
                foreach (ArribaFragment r in f.SplitReadList1)
                {
                    if (r.Filter is ArribaFilter.Hairpin or ArribaFilter.InconsistentlyClipped or ArribaFilter.Mismatches)
                    {
                        r.Filter = ArribaFilter.None;
                        f.SplitReads1++;
                    }
                }

                foreach (ArribaFragment r in f.SplitReadList2)
                {
                    if (r.Filter is ArribaFilter.Hairpin or ArribaFilter.InconsistentlyClipped or ArribaFilter.Mismatches)
                    {
                        r.Filter = ArribaFilter.None;
                        f.SplitReads2++;
                    }
                }
            }
        }

        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter == ArribaFilter.None)
            {
                remaining++;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_viral_contigs.cpp, filter_top_expressed_viral_contigs.cpp, filter_low_coverage_viral_contigs.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Arriba <c>filter_viral_contigs</c>: fragments in which every alignment maps to a viral contig are discarded.</summary>
    /// <exception cref="ArgumentException">An alignment is on a contig outside <paramref name="viralContigs"/>.</exception>
    public static int FilterArribaViralContigs(IReadOnlyList<ArribaFragment> fragments, IReadOnlyList<bool> viralContigs)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(viralContigs);
        int remaining = 0;
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment.Filter != ArribaFilter.None)
            {
                continue;
            }

            bool hostMapped = false;
            foreach (ArribaAlignment a in fragment.Alignments)
            {
                if (!ArribaContigFlag(viralContigs, a.Contig))
                {
                    hostMapped = true;
                    break;
                }
            }

            if (hostMapped)
            {
                remaining++;
            }
            else
            {
                fragment.Filter = ArribaFilter.ViralContigs;
            }
        }

        return remaining;
    }

    // `related_viral_strains`: at least a tenth of the distinct 12-mers of the smaller genome occur in the bigger one.
    private static bool RelatedViralStrains(string virus1, string virus2)
    {
        string small = virus1, big = virus2;
        if (small.Length > big.Length)
        {
            (small, big) = (big, small);
        }

        const int K = 12;
        var smallKmers = new Dictionary<uint, uint>();
        for (int i = 0; i + K <= small.Length; i++)
        {
            smallKmers[ArribaKmerToInt(small, i, K)] = 0;
        }

        uint shared = 0;
        uint minShared = (uint)(smallKmers.Count / 10);
        for (int i = 0; i + K <= big.Length; i++)
        {
            uint key = ArribaKmerToInt(big, i, K);
            if (smallKmers.TryGetValue(key, out uint count))
            {
                smallKmers[key] = count + 1;
                if (count == 0 && ++shared >= minShared)
                {
                    return true;
                }
            }
        }

        return false;
    }

    /// <summary>
    /// Arriba <c>filter_top_expressed_viral_contigs</c>. Expression of a viral contig = mapped reads / contig length (single precision); the top
    /// <paramref name="topCount"/> contigs are kept, closely related strains (<c>related_viral_strains</c>: 12-mer sharing) counting as one; viruses whose host
    /// integration sites are mostly intergenic (>= 0.33) are spared if they are among the 50 most expressed. <paramref name="mappedViralReadsByContig"/>
    /// (<c>mapped_viral_reads_by_contig</c>) has one count per contig id, <paramref name="assembly"/> maps contig id to its sequence (only lengths and k-mers are used;
    /// contigs missing from it have expression 0), <paramref name="viralContigs"/> / <paramref name="interestingContigs"/> are the contig masks.
    /// </summary>
    /// <exception cref="ArgumentException">There is no contig, or an alignment is on a contig outside one of the lists.</exception>
    public static int FilterArribaTopExpressedViralContigs(
        IReadOnlyList<ArribaFragment> fragments, int topCount, IReadOnlyList<bool> viralContigs, IReadOnlyList<bool> interestingContigs,
        IReadOnlyList<ulong> mappedViralReadsByContig, IReadOnlyDictionary<int, string> assembly)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(viralContigs);
        ArgumentNullException.ThrowIfNull(interestingContigs);
        ArgumentNullException.ThrowIfNull(mappedViralReadsByContig);
        ArgumentNullException.ThrowIfNull(assembly);
        int n = mappedViralReadsByContig.Count;
        if (n == 0)
        {
            throw new ArgumentException("At least one contig is required (Arriba indexes the sorted contig list unconditionally).", nameof(mappedViralReadsByContig));
        }

        var expression = new float[n];
        for (int c = 0; c < n; c++)
        {
            expression[c] = assembly.GetValueOrDefault(c) is { } seq ? (float)(1.0 * mappedViralReadsByContig[c] / seq.Length) : 0f;
        }

        float ExpressionOf(int contig) => contig < n
            ? expression[contig]
            : throw new ArgumentException($"The list of mapped viral reads has {n} contigs, but an alignment is on the viral contig {contig}.");

        // sort by expression descending, ties by contig id descending (a strict total order, so the result does not depend on the sort algorithm)
        int[] sorted = Enumerable.Range(0, n).ToArray();
        Array.Sort(sorted, (x, y) =>
        {
            float ex = expression[x], ey = expression[y];
            if (ex != ey)
            {
                return ex > ey ? -1 : 1;
            }

            return y.CompareTo(x);
        });

        uint correctedTopCount = 0;
        uint remainingTop = (uint)Math.Max(topCount, 0);
        for (int i = 1; i < sorted.Length && expression[sorted[i]] > 0 && remainingTop > 0; ++i)
        {
            correctedTopCount++;
            if (assembly.GetValueOrDefault(sorted[i]) is not { } s1 || assembly.GetValueOrDefault(sorted[i - 1]) is not { } s0 || !RelatedViralStrains(s1, s0))
            {
                remainingTop--;
            }
        }

        if (correctedTopCount != 0)
        {
            correctedTopCount--;
        }

        float minExpression = expression[sorted[correctedTopCount]];

        const float MinFractionIntergenic = 0.33f;
        int sparedTop = Math.Min(50, n);
        sparedTop = n - sparedTop;
        float minExpressionSpared = expression[sorted[sparedTop]];

        var sites = new HashSet<ArribaGene>[viralContigs.Count];
        foreach (ArribaFragment fragment in fragments)
        {
            ArribaAlignment? viral = null, host = null;
            ArribaAlignment m1 = fragment.Alignments[0];
            if (ArribaContigFlag(viralContigs, m1.Contig))
            {
                viral = m1;
            }
            else if (ArribaContigFlag(interestingContigs, m1.Contig))
            {
                host = m1;
            }

            ArribaAlignment m2 = fragment.Alignments[fragment.Alignments.Count == 3 ? 2 : 1];
            if (ArribaContigFlag(viralContigs, m2.Contig))
            {
                viral = m2;
            }
            else if (ArribaContigFlag(interestingContigs, m2.Contig))
            {
                host = m2;
            }

            if (viral != null && host != null)
            {
                (sites[viral.Contig] ??= new HashSet<ArribaGene>()).UnionWith(host.Genes);
            }
        }

        var intergenicFraction = new float[viralContigs.Count];
        for (int c = 0; c < sites.Length; c++)
        {
            if (sites[c] == null)
            {
                continue;
            }

            uint intergenic = 0, genic = 0;
            foreach (ArribaGene g in sites[c])
            {
                if (g.IsDummy)
                {
                    intergenic++;
                }
                else
                {
                    genic++;
                }
            }

            if (intergenic > 0)
            {
                intergenicFraction[c] = (float)(1.0 * intergenic / (genic + intergenic));
            }
        }

        int remaining = 0;
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment.Filter != ArribaFilter.None)
            {
                continue;
            }

            bool discarded = false;
            foreach (ArribaAlignment mate in fragment.Alignments)
            {
                if (ArribaContigFlag(viralContigs, mate.Contig)
                    && ExpressionOf(mate.Contig) is var e && (e == 0 || e < minExpression)
                    && (intergenicFraction[mate.Contig] < MinFractionIntergenic || e == 0 || e < minExpressionSpared))
                {
                    fragment.Filter = ArribaFilter.TopExpressedViralContigs;
                    discarded = true;
                    break;
                }
            }

            if (!discarded)
            {
                remaining++;
            }
        }

        return remaining;
    }

    /// <summary>
    /// Arriba <c>filter_low_coverage_viral_contigs</c>: fragments mapping to a viral contig whose coverage is focal are discarded, i.e. the fraction of 20-bp windows
    /// with coverage above 5 % of the mean is below <paramref name="minCoveredFraction"/> or the covered length is at most <paramref name="minCoveredBases"/>.
    /// The windows are those of <see cref="ArribaCoverage.Coverage"/> (the pileup of the viral contigs of the BAM).
    /// </summary>
    /// <exception cref="ArgumentException"><paramref name="coverage"/> has fewer contigs than <paramref name="viralContigs"/>, or an alignment is on a contig outside <paramref name="viralContigs"/>.</exception>
    public static int FilterArribaLowCoverageViralContigs(
        IReadOnlyList<ArribaFragment> fragments, ArribaCoverage coverage, IReadOnlyList<bool> viralContigs, float minCoveredFraction, float minCoveredBases)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(coverage);
        ArgumentNullException.ThrowIfNull(viralContigs);
        int n = viralContigs.Count;
        if (coverage.Coverage.Length < n)
        {
            throw new ArgumentException($"The coverage has {coverage.Coverage.Length} contigs, but the list of viral contigs has {n}.", nameof(coverage));
        }

        var average = new float[n];
        for (int c = 0; c < n; c++)
        {
            foreach (ushort w in coverage.Coverage[c])
            {
                average[c] += w;
            }

            average[c] /= coverage.Coverage[c].Length;
        }

        var sufficient = new float[n];
        for (int c = 0; c < n; c++)
        {
            foreach (ushort w in coverage.Coverage[c])
            {
                if (w > 0.05 * average[c])
                {
                    sufficient[c]++;
                }
            }
        }

        int remaining = 0;
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment.Filter != ArribaFilter.None)
            {
                continue;
            }

            bool discarded = false;
            foreach (ArribaAlignment mate in fragment.Alignments)
            {
                if (ArribaContigFlag(viralContigs, mate.Contig)
                    && (sufficient[mate.Contig] / coverage.Coverage[mate.Contig].Length < minCoveredFraction
                        || ArribaCoverage.Resolution * sufficient[mate.Contig] <= minCoveredBases))
                {
                    fragment.Filter = ArribaFilter.LowCoverageViralContigs;
                    discarded = true;
                    break;
                }
            }

            if (!discarded)
            {
                remaining++;
            }
        }

        return remaining;
    }

    #endregion
}
