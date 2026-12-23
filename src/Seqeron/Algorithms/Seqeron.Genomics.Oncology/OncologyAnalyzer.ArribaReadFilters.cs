using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Record-level (read- and fragment-level) filters of Arriba (Uhrig et al. 2021, Genome Res 31:448), ported line by line from
/// <c>suhrig/arriba</c> v2.5.1 (<c>source/filter_duplicates.cpp</c>, <c>filter_uninteresting_contigs.cpp</c>, <c>filter_inconsistently_clipped.cpp</c>,
/// <c>filter_homopolymer.cpp</c>, <c>filter_small_insert_size.cpp</c>, <c>filter_long_gap.cpp</c>, <c>filter_same_gene.cpp</c>,
/// <c>filter_hairpin.cpp</c>, <c>filter_mismatches.cpp</c>, <c>filter_multimappers.cpp</c>, and the exon-index part of <c>annotation.cpp</c>:
/// <c>make_annotation_index</c>, <c>is_breakpoint_spliced</c>). A "fragment" is Arriba's <c>mates_t</c>: two alignments (discordant mates: MATE1, MATE2)
/// or three (split read: MATE1, SPLIT_READ, SUPPLEMENTARY). Each filter takes the fragments in the iteration order of Arriba's
/// <c>chimeric_alignments_t</c> (an ordered map keyed by read name: sort by <see cref="StringComparer.Ordinal"/> of <see cref="ArribaFragment.Name"/>),
/// skips fragments that are already discarded, sets <see cref="ArribaFragment.Filter"/> on the others and returns the number of remaining fragments.
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba record-level filters (ONCO-FUSION-001, review 2026-09 B23 WP9 / A1-34)

    /// <summary>BAM CIGAR operations with the numeric codes of htslib (<c>BAM_CMATCH</c> ... <c>BAM_CDIFF</c>).</summary>
    public enum ArribaCigarOperation
    {
        Match = 0, Insertion = 1, Deletion = 2, ReferenceSkip = 3, SoftClip = 4, HardClip = 5, Padding = 6, SequenceMatch = 7, SequenceMismatch = 8
    }

    /// <summary>One CIGAR element.</summary>
    public readonly record struct ArribaCigarElement(ArribaCigarOperation Operation, int Length);

    /// <summary>One alignment of a fragment (Arriba <c>alignment_t</c> restricted to what the record-level filters read).</summary>
    public sealed class ArribaAlignment
    {
        /// <summary>Contig id (<c>contig_t</c>).</summary>
        public int Contig { get; init; }

        /// <summary>First aligned reference base (<c>start</c>).</summary>
        public int Start { get; init; }

        /// <summary>Last aligned reference base (<c>end</c>).</summary>
        public int End { get; init; }

        /// <summary>The read aligns to the forward strand (<c>strand == FORWARD</c>).</summary>
        public bool ForwardStrand { get; init; }

        /// <summary>CIGAR (never empty).</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        /// <exception cref="ArgumentException">The CIGAR has no element, or an element with a negative length.</exception>
        public required IReadOnlyList<ArribaCigarElement> Cigar { get; init => field = CheckArribaCigar(value); }

        /// <summary>
        /// Read sequence as stored in the alignment, in the alphabet of a BAM record, which is where Arriba takes it from (<c>seq_nt16_str[bam_seqi(...)]</c> of htslib 1.22.1): the upper-case letters
        /// <c>ACGTN</c>, the other IUPAC codes and <c>=</c>. Other characters are converted on assignment as htslib does when a BAM record is made: lower-case letters to upper case, <c>U</c> to <c>T</c>,
        /// anything else to <c>N</c>.
        /// </summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public string Sequence { get; init => field = ArribaReadBases(value ?? throw new ArgumentNullException(nameof(Sequence))); } = "";

        /// <summary>Genes overlapped by the alignment (<c>genes</c>); compared by reference.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public IReadOnlyList<ArribaGene> Genes { get; init => field = value ?? throw new ArgumentNullException(nameof(Genes)); } = Array.Empty<ArribaGene>();

        /// <summary>
        /// <c>alignment_t::exonic</c>: the alignment overlaps an exon (Arriba sets it when the exon annotation gives the alignment a gene, before intronic and intergenic alignments get theirs).
        /// <c>null</c> (default) = not known; then <see cref="FilterArribaBothIntronic"/>, the only stage that reads it, uses the flags of the event.
        /// </summary>
        public bool? IsExonic { get; init; }

        /// <summary><c>alignment_t::preclipping()</c>: length of a leading soft or hard clip (0 otherwise).</summary>
        public int PreClipping => Cigar[0].Operation is ArribaCigarOperation.SoftClip or ArribaCigarOperation.HardClip ? Cigar[0].Length : 0;

        /// <summary><c>alignment_t::postclipping()</c>: length of a trailing soft or hard clip (0 otherwise).</summary>
        public int PostClipping => Cigar[^1].Operation is ArribaCigarOperation.SoftClip or ArribaCigarOperation.HardClip ? Cigar[^1].Length : 0;

        /// <summary>The alignment as the input of <see cref="IsLowEntropyFragment"/> (soft clips only; hard clips do not count there).</summary>
        public ArribaAlignedRead ToAlignedRead() => new(Sequence,
            Cigar[0].Operation == ArribaCigarOperation.SoftClip ? Cigar[0].Length : 0,
            Cigar[^1].Operation == ArribaCigarOperation.SoftClip ? Cigar[^1].Length : 0,
            ForwardStrand);

        /// <summary>
        /// Parses a SAM CIGAR string such as <c>20S60M1000N15M</c>: one or more operations, each a length followed by one of the letters <c>MIDNSHP=X</c>. As in htslib (<c>parse_cigar</c>, sam.c)
        /// a length may be 0 but must fit the 28 bits of the BAM format. <c>*</c> (no CIGAR) is not accepted: Arriba only looks at mapped reads.
        /// </summary>
        /// <exception cref="ArgumentException"><paramref name="cigar"/> is <c>null</c> (<see cref="ArgumentNullException"/>) or empty.</exception>
        /// <exception cref="FormatException">An operation is unknown, has no length or a length above 268435455, or digits at the end have no operation.</exception>
        public static IReadOnlyList<ArribaCigarElement> ParseCigar(string cigar)
        {
            ArgumentException.ThrowIfNullOrEmpty(cigar);
            const int maxLength = (1 << 28) - 1;
            var result = new List<ArribaCigarElement>();
            long length = -1; // no digit yet
            foreach (char c in cigar)
            {
                if (char.IsAsciiDigit(c))
                {
                    int digit = c - '0';
                    length = length < 0 ? digit : length * 10 + digit;
                    if (length > maxLength)
                    {
                        throw new FormatException($"A CIGAR operation in '{cigar}' is longer than {maxLength}.");
                    }

                    continue;
                }

                ArribaCigarOperation op = c switch
                {
                    'M' => ArribaCigarOperation.Match, 'I' => ArribaCigarOperation.Insertion, 'D' => ArribaCigarOperation.Deletion,
                    'N' => ArribaCigarOperation.ReferenceSkip, 'S' => ArribaCigarOperation.SoftClip, 'H' => ArribaCigarOperation.HardClip,
                    'P' => ArribaCigarOperation.Padding, '=' => ArribaCigarOperation.SequenceMatch, 'X' => ArribaCigarOperation.SequenceMismatch,
                    _ => throw new FormatException($"Unknown CIGAR operation '{c}'.")
                };
                if (length < 0)
                {
                    throw new FormatException($"The CIGAR operation '{c}' in '{cigar}' has no length.");
                }

                result.Add(new ArribaCigarElement(op, (int)length));
                length = -1;
            }

            return length < 0 ? result : throw new FormatException($"The CIGAR string '{cigar}' ends with a length without an operation.");
        }
    }

    private static IReadOnlyList<ArribaCigarElement> CheckArribaCigar(IReadOnlyList<ArribaCigarElement> cigar)
    {
        ArgumentNullException.ThrowIfNull(cigar);
        return cigar.Count > 0 && cigar.All(e => e.Length >= 0)
            ? cigar
            : throw new ArgumentException("A CIGAR needs at least one element, and no element may have a negative length.", nameof(cigar));
    }

    // What becomes of the letters of a read in a BAM record (`seq_nt16_str[seq_nt16_table[c]]`, htslib 1.22.1).
    private static string ArribaReadBases(string sequence)
    {
        static char Stored(char c) => ArribaUpper(c) switch
        {
            'U' => 'T',
            var b and ('=' or 'A' or 'C' or 'M' or 'G' or 'R' or 'S' or 'V' or 'T' or 'W' or 'Y' or 'H' or 'K' or 'D' or 'B' or 'N') => b,
            _ => 'N'
        };

        foreach (char c in sequence)
        {
            if (Stored(c) != c)
            {
                return string.Create(sequence.Length, sequence, static (bases, read) =>
                {
                    for (int i = 0; i < bases.Length; i++)
                    {
                        bases[i] = Stored(read[i]);
                    }
                });
            }
        }

        return sequence;
    }

    /// <summary>
    /// A fragment (Arriba <c>mates_t</c> with its name): <see cref="Alignments"/> holds MATE1 and MATE2 (discordant mates, 2 entries) or MATE1, SPLIT_READ
    /// and SUPPLEMENTARY (split read, 3 entries). <see cref="Filter"/> is set by the filters; instances are compared by reference.
    /// </summary>
    public sealed class ArribaFragment
    {
        /// <summary>Key in <c>chimeric_alignments_t</c>: the read name, with the <c>,HI</c> suffix that distinguishes multi-mapping alignments.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        public required string Name { get; init => field = value ?? throw new ArgumentNullException(nameof(Name)); }

        /// <summary>2 (discordant mates) or 3 (split read) alignments.</summary>
        /// <exception cref="ArgumentNullException">The value is <c>null</c>.</exception>
        /// <exception cref="ArgumentException">An alignment is <c>null</c>.</exception>
        public required IReadOnlyList<ArribaAlignment> Alignments
        {
            get;
            init
            {
                ArgumentNullException.ThrowIfNull(value);
                field = !value.Contains(null!) ? value : throw new ArgumentException("An alignment is null.", nameof(Alignments));
            }
        }

        /// <summary><c>mates_t::multimapper</c>.</summary>
        public bool IsMultimapper { get; init; }

        /// <summary><c>mates_t::duplicate</c> (BAM duplicate flag).</summary>
        public bool IsDuplicate { get; init; }

        /// <summary>The filter that discarded the fragment (<see cref="ArribaFilter.None"/> = kept).</summary>
        public ArribaFilter Filter { get; set; }

        /// <summary>Three alignments: a split read.</summary>
        public bool IsSplitRead => Alignments.Count == 3;

        internal ArribaAlignment Mate1 => Alignments[0];
        internal ArribaAlignment Mate2OrSplitRead => Alignments[1];
        internal ArribaAlignment Supplementary => Alignments[2];
    }

    // No null fragment and, for the stages that open the fragments (alignments), each one `mates_t` of two or three alignments.
    private static void CheckArribaFragments(
        IReadOnlyCollection<ArribaFragment> fragments, bool alignments = true, [CallerArgumentExpression(nameof(fragments))] string? parameter = null)
    {
        ArgumentNullException.ThrowIfNull(fragments, parameter);
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment is null)
            {
                throw new ArgumentException("A fragment is null.", parameter);
            }

            if (alignments && fragment.Alignments.Count is not (2 or 3))
            {
                throw new ArgumentException($"Fragment {fragment.Name} has {fragment.Alignments.Count} alignments instead of two (discordant mates) or three (split read).", parameter);
            }
        }
    }

    // `interesting_contigs[contig]`, `viral_contigs[contig]`
    private static bool ArribaContigFlag(IReadOnlyList<bool> flags, int contig, [CallerArgumentExpression(nameof(flags))] string? parameter = null) =>
        contig >= 0 && contig < flags.Count
            ? flags[contig]
            : throw new ArgumentException($"The list has {flags.Count} contigs, but an alignment is on contig {contig}.", parameter);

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

        /// <summary><c>previous_exon != NULL</c>: the transcript has an exon before this one.</summary>
        public bool HasPreviousExon { get; init; }

        /// <summary><c>next_exon != NULL</c>.</summary>
        public bool HasNextExon { get; init; }

        /// <summary><c>coding_region_start</c> (-1 when the transcript is not coding).</summary>
        public int CodingRegionStart { get; init; } = -1;

        /// <summary><c>coding_region_end</c>.</summary>
        public int CodingRegionEnd { get; init; } = -1;
    }

    /// <summary>
    /// Arriba's <c>exon_annotation_index_t</c>: per contig an ordered map from a coordinate to the exons covering the interval up to it
    /// (built exactly as <c>make_annotation_index</c> does), queried by <see cref="IsBreakpointSpliced"/> (<c>is_breakpoint_spliced</c>).
    /// </summary>
    public sealed class ArribaExonIndex
    {
        private readonly Dictionary<int, SortedList<int, HashSet<ArribaExon>>> _contigs = new();

        /// <summary>Builds the index; exons are inserted in the given order like Arriba does.</summary>
        /// <exception cref="ArgumentException">An exon is <c>null</c>.</exception>
        public ArribaExonIndex(IEnumerable<ArribaExon> exons)
        {
            ArgumentNullException.ThrowIfNull(exons);
            foreach (ArribaExon? feature in exons)
            {
                if (feature is null)
                {
                    throw new ArgumentException("An exon is null.", nameof(exons));
                }

                if (!_contigs.TryGetValue(feature.Gene.Contig, out var map))
                {
                    map = new SortedList<int, HashSet<ArribaExon>>();
                    _contigs[feature.Gene.Contig] = map;
                }

                // `index[end] = lower_bound(end)->second` (or an empty set at the end of the map), then the same for start - 1.
                CopyOrCreate(map, feature.End);
                CopyOrCreate(map, feature.Start - 1);

                // add the exon to all sets between start and end
                for (int i = LowerBound(map, feature.End); i >= 0 && map.Keys[i] >= feature.Start; i--)
                {
                    map.Values[i].Add(feature);
                }
            }
        }

        private static int LowerBound(SortedList<int, HashSet<ArribaExon>> map, int key)
        {
            IList<int> keys = map.Keys;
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

            return lo; // == Count: end()
        }

        private static void CopyOrCreate(SortedList<int, HashSet<ArribaExon>> map, int key)
        {
            int at = LowerBound(map, key);
            if (at == map.Count)
            {
                map[key] = new HashSet<ArribaExon>();
            }
            else if (map.Keys[at] != key)
            {
                map[key] = new HashSet<ArribaExon>(map.Values[at]);
            }
        }

        /// <summary>
        /// <c>get_annotation_by_coordinate</c> on the exon index: for a single position the exons of the index bucket; for a range the intersection of the exons
        /// at the start (bucket and, within 2 bases, the next one) and at the end (bucket and, within 2 bases, the previous one), or their union when the intersection is empty
        /// (<c>combine_annotations</c> is called with its default <c>make_union = true</c>).
        /// </summary>
        public HashSet<ArribaExon> GetExons(int contig, int start, int end)
        {
            var result = new HashSet<ArribaExon>();
            if (!_contigs.TryGetValue(contig, out var map))
            {
                return result;
            }

            if (start == end)
            {
                int at = LowerBound(map, start);
                if (at != map.Count)
                {
                    result.UnionWith(map.Values[at]);
                }

                return result;
            }

            if (start > end)
            {
                (start, end) = (end, start);
            }

            var atStart = new HashSet<ArribaExon>();
            int ps = LowerBound(map, start);
            if (ps != map.Count)
            {
                atStart.UnionWith(map.Values[ps]);
                if (map.Keys[ps] - start <= 2 && ps + 1 != map.Count)
                {
                    atStart.UnionWith(map.Values[ps + 1]);
                }
            }

            var atEnd = new HashSet<ArribaExon>();
            int pe = LowerBound(map, end);
            if (pe != map.Count)
            {
                atEnd.UnionWith(map.Values[pe]);
            }

            if (pe != 0 && map.Count > 0 && end - map.Keys[pe - 1] <= 2)
            {
                atEnd.UnionWith(map.Values[pe - 1]);
            }

            // combine_annotations(..., make_union = true) (default argument in annotation.hpp): the intersection, or the union when it is empty
            var common = new HashSet<ArribaExon>(atStart);
            common.IntersectWith(atEnd);
            if (common.Count == 0)
            {
                common.UnionWith(atStart);
                common.UnionWith(atEnd);
            }

            return common;
        }

        /// <summary><c>filter_exons_near_splice_site</c>.</summary>
        private static bool NearSpliceSite(ArribaGene gene, BreakpointDirection direction, int breakpoint, HashSet<ArribaExon> exons)
        {
            foreach (ArribaExon e in exons)
            {
                if (!ReferenceEquals(e.Gene, gene))
                {
                    continue;
                }

                if (direction == BreakpointDirection.Upstream
                    && Math.Abs(e.Start - breakpoint) <= ArribaMaxSpliceSiteDistance
                    && (e.HasPreviousExon
                        || (!e.HasPreviousExon && !e.HasNextExon && e.CodingRegionStart != -1)
                        || e.Start == e.CodingRegionStart))
                {
                    return true;
                }

                if (direction == BreakpointDirection.Downstream
                    && Math.Abs(e.End - breakpoint) <= ArribaMaxSpliceSiteDistance
                    && (e.HasNextExon
                        || (!e.HasPreviousExon && !e.HasNextExon && e.CodingRegionStart != -1)
                        || e.End == e.CodingRegionEnd))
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
            if (!_contigs.TryGetValue(gene.Contig, out var map) || map.Count == 0)
            {
                return false;
            }

            int at = LowerBound(map, breakpoint);
            if (at != map.Count)
            {
                if (NearSpliceSite(gene, direction, breakpoint, map.Values[at]))
                {
                    return true;
                }

                if (at + 1 != map.Count && NearSpliceSite(gene, direction, breakpoint, map.Values[at + 1]))
                {
                    return true;
                }
            }

            return at != 0 && NearSpliceSite(gene, direction, breakpoint, map.Values[at - 1]);
        }

        /// <summary><c>get_downstream_splice_sites</c> (<c>filter_mismappers.cpp</c>): ascending index coordinates within the gene that are exon ends used as splice-sites.</summary>
        internal int[] GetDownstreamSpliceSites(ArribaGene gene)
        {
            var sites = new List<int>();
            if (_contigs.TryGetValue(gene.Contig, out var map))
            {
                for (int i = LowerBound(map, gene.Start); i < map.Count && map.Keys[i] <= gene.End; i++)
                {
                    if (IsBreakpointSpliced(gene, BreakpointDirection.Downstream, map.Keys[i]))
                    {
                        sites.Add(map.Keys[i]);
                    }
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

    // `combine_annotations(genes1, genes2, common, make_union = false)`: the intersection of two gene sets is non-empty.
    private static bool ShareGene(IReadOnlyList<ArribaGene> genes1, IReadOnlyList<ArribaGene> genes2)
    {
        foreach (ArribaGene g in genes1)
        {
            foreach (ArribaGene h in genes2)
            {
                if (ReferenceEquals(g, h))
                {
                    return true;
                }
            }
        }

        return false;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_duplicates.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>filter_duplicates</c>: with <paramref name="externalDuplicateMarking"/> the BAM duplicate flag decides; otherwise the fragments
    /// whose pair of 5' read start coordinates (soft-clip included, lower coordinate first) and contigs was already seen are discarded
    /// (the first fragment in iteration order stays).
    /// </summary>
    public static int FilterArribaDuplicates(IReadOnlyList<ArribaFragment> fragments, bool externalDuplicateMarking = false)
    {
        CheckArribaFragments(fragments);
        int remaining = 0;
        var seen = new HashSet<(int, int, int, int)>();
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (externalDuplicateMarking)
            {
                if (fragment.IsDuplicate)
                {
                    fragment.Filter = ArribaFilter.Duplicates;
                }
                else
                {
                    remaining++;
                }

                continue;
            }

            ArribaAlignment m1 = fragment.Mate1;
            ArribaAlignment m2 = fragment.Alignments.Count == 2 ? fragment.Alignments[1] : fragment.Supplementary;
            int position1, position2;
            unchecked
            {
                position1 = m1.ForwardStrand ? m1.Start - m1.PreClipping : m1.End + m1.PostClipping;
                position2 = m2.ForwardStrand ? m2.Start - m2.PreClipping : m2.End + m2.PostClipping;
            }

            int contig1 = m1.Contig, contig2 = m2.Contig;

            // always put the mate with the lower coordinate in first position
            if (position1 > position2)
            {
                (position1, position2) = (position2, position1);
                (contig1, contig2) = (contig2, contig1);
            }

            if (!seen.Add((contig1, contig2, position1, position2)))
            {
                fragment.Filter = ArribaFilter.Duplicates;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_uninteresting_contigs.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Arriba <c>filter_uninteresting_contigs</c>: a fragment is discarded when any of its alignments is on a contig that is not interesting.</summary>
    /// <param name="fragments">Fragments in iteration order.</param>
    /// <param name="interestingContigs"><c>vector&lt;bool&gt;</c> indexed by contig id (<c>-i</c> patterns resolved by the caller).</param>
    /// <exception cref="ArgumentException">An alignment is on a contig outside <paramref name="interestingContigs"/>.</exception>
    public static int FilterArribaUninterestingContigs(IReadOnlyList<ArribaFragment> fragments, IReadOnlyList<bool> interestingContigs)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(interestingContigs);
        int remaining = 0;
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (fragment.Alignments.All(a => ArribaContigFlag(interestingContigs, a.Contig)))
            {
                remaining++;
            }
            else
            {
                fragment.Filter = ArribaFilter.UninterestingContigs;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_inconsistently_clipped.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>filter_inconsistently_clipped_mates</c>: for split reads, mate1 must not extend more than 3 bases beyond the split read
    /// (<c>mate1.end &gt; split.end + 3</c> on the forward strand, <c>mate1.start &lt; split.start - 3</c> on the reverse strand).
    /// </summary>
    public static int FilterArribaInconsistentlyClipped(IReadOnlyList<ArribaFragment> fragments)
    {
        CheckArribaFragments(fragments);
        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (f.IsSplitRead
                && ((f.Mate1.ForwardStrand && f.Mate1.End > f.Mate2OrSplitRead.End + 3)
                    || (!f.Mate1.ForwardStrand && f.Mate1.Start < f.Mate2OrSplitRead.Start - 3)))
            {
                f.Filter = ArribaFilter.InconsistentlyClipped;
                continue;
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_homopolymer.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Arriba <c>-H</c> default (<c>options.homopolymer_length</c>).</summary>
    public const int DefaultArribaHomopolymerLength = 6;

    /// <summary><c>is_split_read_spliced</c>: the split read's breakpoint (start on the forward strand, end on the reverse strand) is a splice site of one of its genes.</summary>
    private static bool IsSplitReadSpliced(ArribaAlignment splitRead, ArribaExonIndex exonIndex)
    {
        BreakpointDirection direction = splitRead.ForwardStrand ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
        int breakpoint = splitRead.ForwardStrand ? splitRead.Start : splitRead.End;
        return exonIndex.IsGapAtSpliceSite(breakpoint, direction, splitRead.Genes);
    }

    /// <summary>
    /// Arriba <c>filter_homopolymer</c>: a split read is discarded when the <paramref name="homopolymerLength"/> bases on either side of the breakpoint
    /// (as extracted from the read, separated by a space) contain a run of that length — including a run that continues over the junction when both
    /// sides are the same base — unless the breakpoint is at an annotated splice site.
    /// </summary>
    /// <exception cref="ArgumentException">The sequence of a split read is shorter than its clipped segment.</exception>
    public static int FilterArribaHomopolymer(
        IReadOnlyList<ArribaFragment> fragments, ArribaExonIndex exonIndex, int homopolymerLength = DefaultArribaHomopolymerLength)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(exonIndex);
        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (f.IsSplitRead)
            {
                ArribaAlignment split = f.Mate2OrSplitRead;
                string seq = split.Sequence;
                if ((split.ForwardStrand ? split.PreClipping : split.PostClipping) > seq.Length)
                {
                    throw new ArgumentException($"The clipped segment of the split read of {f.Name} is longer than its sequence.", nameof(fragments)); // std::out_of_range in Arriba
                }

                ulong length = (ulong)seq.Length, L = (ulong)homopolymerLength;
                var sequence = new System.Text.StringBuilder();
                if (split.ForwardStrand)
                {
                    ulong pre = (ulong)split.PreClipping;
                    if (pre >= L)
                    {
                        sequence.Append(seq, (int)(pre - L), homopolymerLength).Append(' ');
                    }

                    if (unchecked(length - pre) >= L)
                    {
                        sequence.Append(seq, (int)pre, homopolymerLength).Append(' ');
                    }
                }
                else
                {
                    ulong post = (ulong)split.PostClipping;
                    if (post >= L)
                    {
                        sequence.Append(seq, (int)(length - post), homopolymerLength).Append(' ');
                    }

                    if (unchecked(length - post) >= L)
                    {
                        sequence.Append(seq, (int)(length - post - L), homopolymerLength).Append(' ');
                    }
                }

                string s = sequence.ToString();
                int run = 1;
                bool discard = false;
                for (int c = 1; c < s.Length && !discard; c++)
                {
                    if (s[c - 1] == s[c])
                    {
                        run++;
                        if (run == homopolymerLength && !IsSplitReadSpliced(split, exonIndex))
                        {
                            discard = true;
                        }
                    }
                    else
                    {
                        run = 1;
                    }
                }

                if (discard)
                {
                    f.Filter = ArribaFilter.Homopolymer;
                    continue;
                }
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_small_insert_size.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Arriba's fixed argument of <c>filter_small_insert_size</c> in <c>main()</c>.</summary>
    public const int DefaultArribaMaxOverhang = 5;

    /// <summary>
    /// Arriba <c>filter_small_insert_size</c>: discordant mates on the same contig and opposite strands whose starts or ends are within
    /// <paramref name="maxOverhang"/> are overlapping mates of a tiny insert, not a discordant pair.
    /// </summary>
    public static int FilterArribaSmallInsertSize(IReadOnlyList<ArribaFragment> fragments, int maxOverhang = DefaultArribaMaxOverhang)
    {
        CheckArribaFragments(fragments);
        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (f.Alignments.Count == 2)
            {
                ArribaAlignment a = f.Alignments[0], b = f.Alignments[1];
                if (a.ForwardStrand != b.ForwardStrand && a.Contig == b.Contig
                    && (Math.Abs(a.Start - b.Start) <= maxOverhang || Math.Abs(a.End - b.End) <= maxOverhang))
                {
                    f.Filter = ArribaFilter.SmallInsertSize;
                    continue;
                }
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_long_gap.cpp
    // ---------------------------------------------------------------------------------------------------------------

    private static int MatchingSegmentLength(IReadOnlyList<ArribaCigarElement> cigar, int from, int step)
    {
        int total = 0;
        for (int j = from; j >= 0 && j < cigar.Count; j += step)
        {
            switch (cigar[j].Operation)
            {
                case ArribaCigarOperation.Match:
                case ArribaCigarOperation.SequenceMismatch:
                case ArribaCigarOperation.SequenceMatch:
                    total += cigar[j].Length; // sum up length of matching segment
                    break;
                case ArribaCigarOperation.Deletion:
                case ArribaCigarOperation.Insertion:
                case ArribaCigarOperation.Padding:
                    break; // ignore indels
                default:
                    return total; // end of matching segment
            }
        }

        return total;
    }

    /// <summary>
    /// Arriba <c>filter_long_gap</c>: an alignment with a reference skip of at least 700 000 bases (or a deletion of 700 000-1 500 000 bases between split read
    /// and supplementary alignment) flanked on both sides by matching segments of at most 15 bases is a chance match (STAR with a huge <c>alignIntronMax</c>).
    /// </summary>
    public static int FilterArribaLongGap(IReadOnlyList<ArribaFragment> fragments)
    {
        CheckArribaFragments(fragments);
        const int minLongGap = 700000, maxLongGap = 1500000, shortSegment = 15;
        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            int sizeOfDeletion = 0;
            if (f.IsSplitRead && f.Mate2OrSplitRead.Contig == f.Supplementary.Contig)
            {
                ArribaAlignment split = f.Mate2OrSplitRead, supp = f.Supplementary;
                if (!split.ForwardStrand && !supp.ForwardStrand)
                {
                    sizeOfDeletion = supp.Start - split.End;
                }
                else if (split.ForwardStrand && supp.ForwardStrand)
                {
                    sizeOfDeletion = split.Start - supp.End;
                }
            }

            bool discard = false;
            foreach (ArribaAlignment mate in f.Alignments)
            {
                for (int i = 1; i < mate.Cigar.Count - 1 && !discard; i++)
                {
                    if (mate.Cigar[i].Operation == ArribaCigarOperation.ReferenceSkip
                        && (mate.Cigar[i].Length >= minLongGap || (sizeOfDeletion >= minLongGap && sizeOfDeletion <= maxLongGap))
                        && MatchingSegmentLength(mate.Cigar, i - 1, -1) <= shortSegment
                        && MatchingSegmentLength(mate.Cigar, i + 1, 1) <= shortSegment)
                    {
                        discard = true;
                    }
                }
            }

            if (discard)
            {
                f.Filter = ArribaFilter.LongGap;
                continue;
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_same_gene.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>filter_same_gene</c>: when both alignments overlap a common gene, the fragment is discarded if it has the normal orientation
    /// (discordant mates: forward mate1 starting before the end of the reverse mate2, or reverse mate1 ending after the start of the forward mate2;
    /// split read: split read and supplementary on the same strand in the order of the reference) — it is an ordinary intragenic fragment.
    /// Fragments without a common gene are kept.
    /// </summary>
    public static int FilterArribaSameGene(IReadOnlyList<ArribaFragment> fragments)
    {
        CheckArribaFragments(fragments);
        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            bool common = f.Alignments.Count == 2
                ? ShareGene(f.Mate1.Genes, f.Alignments[1].Genes)
                : ShareGene(f.Mate2OrSplitRead.Genes, f.Supplementary.Genes);
            if (!common)
            {
                remaining++;
                continue;
            }

            if (f.Alignments.Count == 2)
            {
                ArribaAlignment m1 = f.Alignments[0], m2 = f.Alignments[1];
                if ((m1.ForwardStrand && !m2.ForwardStrand && m1.Start <= m2.End) || (!m1.ForwardStrand && m2.ForwardStrand && m1.End >= m2.Start))
                {
                    f.Filter = ArribaFilter.SameGene;
                    continue;
                }
            }
            else
            {
                ArribaAlignment split = f.Mate2OrSplitRead, supp = f.Supplementary;
                if ((split.ForwardStrand && supp.ForwardStrand && split.Start >= supp.End) || (!split.ForwardStrand && !supp.ForwardStrand && split.End <= supp.Start))
                {
                    f.Filter = ArribaFilter.SameGene;
                    continue;
                }
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_hairpin.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary><c>is_breakpoint_within_aligned_segment</c>: the breakpoint lies in (or at the end of) an aligned (M/=/X) CIGAR segment of the alignment.</summary>
    private static bool IsBreakpointWithinAlignedSegment(int breakpoint, ArribaAlignment alignment)
    {
        int referencePosition = alignment.Start;
        foreach (ArribaCigarElement e in alignment.Cigar)
        {
            switch (e.Operation)
            {
                case ArribaCigarOperation.ReferenceSkip:
                case ArribaCigarOperation.Deletion:
                    referencePosition += e.Length;
                    break;
                case ArribaCigarOperation.Match:
                case ArribaCigarOperation.SequenceMismatch:
                case ArribaCigarOperation.SequenceMatch:
                    if (breakpoint >= referencePosition && breakpoint <= referencePosition + e.Length)
                    {
                        return true;
                    }

                    referencePosition += e.Length;
                    break;
            }
        }

        return false;
    }

    /// <summary>
    /// Arriba <c>filter_hairpin</c>: for fragments whose alignments share a gene or lie on the same contig, the fragment is discarded when the breakpoint of
    /// one alignment lies within the aligned part of the other (the read folds back on itself). The <c>max_mate_gap</c> parameter of the C++ signature is unused there and omitted.
    /// </summary>
    public static int FilterArribaHairpin(IReadOnlyList<ArribaFragment> fragments)
    {
        CheckArribaFragments(fragments);
        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            // MATE1 and MATE2 for discordant mates; SPLIT_READ and SUPPLEMENTARY for split reads
            ArribaAlignment first = f.Alignments.Count == 2 ? f.Mate1 : f.Mate2OrSplitRead;
            ArribaAlignment partner = f.Alignments.Count == 2 ? f.Alignments[1] : f.Supplementary;
            if (!ShareGene(first.Genes, partner.Genes) && first.Contig != partner.Contig)
            {
                remaining++;
                continue; // we are only interested in intragenic events
            }

            if (f.Alignments.Count == 2)
            {
                int breakpoint1 = first.ForwardStrand ? first.End : first.Start;
                int breakpoint2 = partner.ForwardStrand ? partner.End : partner.Start;
                if (IsBreakpointWithinAlignedSegment(breakpoint1, partner) || IsBreakpointWithinAlignedSegment(breakpoint2, first))
                {
                    f.Filter = ArribaFilter.Hairpin;
                    continue;
                }
            }
            else
            {
                ArribaAlignment split = f.Mate2OrSplitRead, supp = f.Supplementary;
                int breakpointSplitRead = split.ForwardStrand ? split.Start : split.End;
                int breakpointSupplementary = supp.ForwardStrand ? supp.End : supp.Start;
                if (IsBreakpointWithinAlignedSegment(breakpointSplitRead, supp)
                    || IsBreakpointWithinAlignedSegment(breakpointSupplementary, split)
                    || IsBreakpointWithinAlignedSegment(breakpointSupplementary, f.Mate1))
                {
                    f.Filter = ArribaFilter.Hairpin;
                    continue;
                }
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_mismatches.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Arriba <c>filter_mismatches</c> is called with 0.01 as the per-base mismatch probability.</summary>
    public const float DefaultArribaMismatchProbability = 0.01f;

    /// <summary>Arriba <c>-z</c> default (<c>options.mismatch_pvalue_cutoff</c>).</summary>
    public const float DefaultArribaMismatchPvalueCutoff = 0.01f;

    private static string ArribaReverseComplement(string dna)
    {
        var rc = new char[dna.Length];
        for (int i = 0; i < dna.Length; i++)
        {
            rc[i] = ArribaComplement(dna[dna.Length - 1 - i]);
        }

        return new string(rc);
    }

    // C++ `string::operator[]` of a const string: the terminating NUL at index size() is readable; beyond it the original has undefined behaviour.
    private static char ArribaCharAt(string s, int index)
    {
        if (index < 0 || index > s.Length)
        {
            throw new ArgumentException($"An alignment refers to position {index} of a read or contig with {s.Length} bases.");
        }

        return index == s.Length ? '\0' : s[index];
    }

    /// <summary><c>count_mismatches</c>: mismatches (substitutions against the reference, indels, clips except the one at the breakpoint) and the aligned length (non-N bases).</summary>
    private static (uint Mismatches, uint AlignmentLength) CountMismatches(ArribaAlignment alignment, string sequence, string contigSequence)
    {
        uint mismatches = 0, alignmentLength = 0;
        int referencePosition = alignment.Start, readPosition = 0;
        int n = alignment.Cigar.Count;
        for (int i = 0; i < n; i++)
        {
            ArribaCigarElement e = alignment.Cigar[i];
            switch (e.Operation)
            {
                case ArribaCigarOperation.SoftClip:
                case ArribaCigarOperation.HardClip:
                    readPosition += e.Length;
                    // clipping which might result from overlapping with the breakpoint is not counted as mismatch
                    if (!((i == 0 && !alignment.ForwardStrand) || (i == n - 1 && alignment.ForwardStrand)))
                    {
                        mismatches++;
                    }

                    break;
                case ArribaCigarOperation.Deletion:
                    mismatches++;
                    referencePosition += e.Length;
                    break;
                case ArribaCigarOperation.ReferenceSkip:
                    referencePosition += e.Length;
                    break;
                case ArribaCigarOperation.Insertion:
                    mismatches++;
                    readPosition += e.Length;
                    break;
                case ArribaCigarOperation.Match:
                case ArribaCigarOperation.SequenceMatch:
                case ArribaCigarOperation.SequenceMismatch:
                    for (int k = 0; k < e.Length; k++)
                    {
                        char read = ArribaCharAt(sequence, readPosition);
                        if (read != 'N')
                        {
                            if (read != ArribaUpper(ArribaCharAt(contigSequence, referencePosition)))
                            {
                                mismatches++;
                            }

                            alignmentLength++;
                        }

                        referencePosition++;
                        readPosition++;
                    }

                    break;
            }
        }

        return (mismatches, alignmentLength);
    }

    // log(1 + x) and exp(x) - 1 without cancellation (Kahan's identities; System.Math has neither and double.LogP1/ExpM1 are the naive formulas).
    private static double ArribaLogP1(double x)
    {
        double u = 1 + x;
        return u == 1 ? x : Math.Log(u) * x / (u - 1);
    }

    private static double ArribaExpM1(double x)
    {
        double u = Math.Exp(x);
        if (u == 1)
        {
            return x;
        }

        double um1 = u - 1;
        return um1 == -1 ? -1 : um1 * x / Math.Log(u);
    }

    /// <summary><c>calculate_binomial_coefficient(k, n)</c> in the unsigned arithmetic of the original (k &gt; n wraps exactly as in C++).</summary>
    private static double ArribaBinomialCoefficient(uint k, uint n)
    {
        double result = 1;
        unchecked
        {
            for (uint i = n - k + 1; i <= n; ++i)
            {
                result *= i;
            }
        }

        for (uint i = 1; i <= k; ++i)
        {
            result /= i;
        }

        return result;
    }

    /// <summary>
    /// <c>test_mismatch_probability</c>: true when the read has significantly more mismatches than expected (binomial probability below
    /// <paramref name="pvalueCutoff"/>), or when a random sequence of its matching length would have &gt; 1 % chance of occurring somewhere in the genome.
    /// </summary>
    private static bool TestMismatchProbability(
        ArribaAlignment alignment, string sequence, IReadOnlyDictionary<int, string> assembly, float mismatchProbability, ulong genomeSize,
        float pvalueCutoff, bool isMultimapper)
    {
        (uint mismatches, uint alignmentLength) = CountMismatches(alignment, sequence, ArribaContigSequence(assembly, alignment.Contig));
        if (isMultimapper)
        {
            mismatches += 2; // +2 penalty for multi-mapping reads
        }

        // probability of the observed number of mismatches (single-precision result, double-precision intermediate as in C++ pow(float, unsigned))
        float binomial;
        unchecked
        {
            float oneMinusP = 1 - mismatchProbability;
            binomial = (float)(ArribaBinomialCoefficient(mismatches, alignmentLength) * Math.Pow(mismatchProbability, mismatches)
                * Math.Pow(oneMinusP, alignmentLength - mismatches));
        }

        if (binomial < pvalueCutoff)
        {
            return true;
        }

        if (mismatches > 0)
        {
            double permutations = Math.Pow(4, unchecked(alignmentLength - mismatches));
            if (genomeSize >= permutations)
            {
                return true; // short sequences are practically guaranteed to have a hit in the genome by random chance
            }

            // 1 - (1 - g/P)^c, evaluated as -expm1(c * log1p(-g/P)): the original uses long double, which this form matches to within double rounding
            double x = genomeSize / permutations;
            double c = ArribaBinomialCoefficient(mismatches, alignmentLength);
            return -ArribaExpM1(c * ArribaLogP1(-x)) > 0.01;
        }

        return false;
    }

    /// <summary>
    /// Arriba <c>filter_mismatches</c>: discards fragments with an alignment that has too many mismatches against the reference (see <see cref="TestMismatchProbability"/>).
    /// For split reads the supplementary alignment is tested with the split read's sequence (reverse-complemented when the strands differ); multi-mapping
    /// fragments get a +2 mismatch penalty unless the other alignment is on a viral contig.
    /// </summary>
    /// <param name="assembly">Contig id to reference sequence (all contigs the alignments lie on and all interesting ones; coordinates are 0-based as in Arriba). Soft-masked (lower-case) bases are ordinary bases.</param>
    /// <param name="interestingContigs"><c>vector&lt;bool&gt;</c> by contig id: the genome size is the summed length of the interesting contigs.</param>
    /// <param name="viralContigs">Contig ids of viral contigs (their alignments are not tested); may be null.</param>
    /// <exception cref="ArgumentException"><paramref name="assembly"/> lacks an interesting contig or the contig of a tested alignment, or an alignment reaches beyond the end of its contig or read.</exception>
    public static int FilterArribaMismatches(
        IReadOnlyList<ArribaFragment> fragments, IReadOnlyDictionary<int, string> assembly, IReadOnlyList<bool> interestingContigs,
        ISet<int>? viralContigs = null, float mismatchProbability = DefaultArribaMismatchProbability, float pvalueCutoff = DefaultArribaMismatchPvalueCutoff)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(interestingContigs);
        bool Viral(int contig) => viralContigs != null && viralContigs.Contains(contig);

        ulong genomeSize = 0;
        for (int contig = 0; contig < interestingContigs.Count; contig++)
        {
            if (interestingContigs[contig])
            {
                genomeSize += (ulong)ArribaContigSequence(assembly, contig).Length;
            }
        }

        int remaining = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            bool discard;
            ArribaAlignment mate1 = f.Mate1;
            if (f.Alignments.Count == 2)
            {
                ArribaAlignment mate2 = f.Alignments[1];
                discard = (!Viral(mate1.Contig)
                           && TestMismatchProbability(mate1, mate1.Sequence, assembly, mismatchProbability, genomeSize, pvalueCutoff, f.IsMultimapper && !Viral(mate2.Contig)))
                          || (!Viral(mate2.Contig)
                              && TestMismatchProbability(mate2, mate2.Sequence, assembly, mismatchProbability, genomeSize, pvalueCutoff, f.IsMultimapper && !Viral(mate1.Contig)));
            }
            else
            {
                ArribaAlignment split = f.Mate2OrSplitRead, supp = f.Supplementary;
                string suppSequence = supp.ForwardStrand == split.ForwardStrand ? split.Sequence : ArribaReverseComplement(split.Sequence);
                discard = (!Viral(mate1.Contig)
                           && TestMismatchProbability(mate1, mate1.Sequence, assembly, mismatchProbability, genomeSize, pvalueCutoff, f.IsMultimapper && !Viral(supp.Contig)))
                          || (!Viral(supp.Contig)
                              && TestMismatchProbability(supp, suppSequence, assembly, mismatchProbability, genomeSize, pvalueCutoff, f.IsMultimapper && !Viral(mate1.Contig)));
            }

            if (discard)
            {
                f.Filter = ArribaFilter.Mismatches;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_multimappers.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary><c>calculate_segment_score</c>: +1 per matching base (or CIGAR <c>=</c> base), -1 per indel and per reference skip that is not a splice junction.</summary>
    private static int CalculateSegmentScore(ArribaAlignment alignment, string sequence, ArribaExonIndex exonIndex, IReadOnlyDictionary<int, string> assembly)
    {
        if (!assembly.TryGetValue(alignment.Contig, out string? contigSequence) || contigSequence is null)
        {
            return 0;
        }

        int score = 0, referencePosition = alignment.Start, readPosition = 0;
        foreach (ArribaCigarElement e in alignment.Cigar)
        {
            switch (e.Operation)
            {
                case ArribaCigarOperation.SoftClip:
                case ArribaCigarOperation.HardClip:
                    readPosition += e.Length;
                    break;
                case ArribaCigarOperation.Deletion:
                    score--;
                    referencePosition += e.Length;
                    break;
                case ArribaCigarOperation.ReferenceSkip:
                    if (!exonIndex.IsGapAtSpliceSite(referencePosition, BreakpointDirection.Downstream, alignment.Genes)
                        || !exonIndex.IsGapAtSpliceSite(referencePosition + e.Length, BreakpointDirection.Upstream, alignment.Genes))
                    {
                        score--; // penalize reference skips except at splice sites
                    }

                    referencePosition += e.Length;
                    break;
                case ArribaCigarOperation.Insertion:
                    score--;
                    readPosition += e.Length;
                    break;
                case ArribaCigarOperation.SequenceMatch:
                    score += e.Length;
                    referencePosition += e.Length;
                    readPosition += e.Length;
                    break;
                case ArribaCigarOperation.SequenceMismatch:
                    referencePosition += e.Length;
                    readPosition += e.Length;
                    break;
                case ArribaCigarOperation.Match:
                    for (int k = 0; k < e.Length; k++)
                    {
                        if (ArribaCharAt(sequence, readPosition) == ArribaUpper(ArribaCharAt(contigSequence, referencePosition)))
                        {
                            score++;
                        }

                        referencePosition++;
                        readPosition++;
                    }

                    break;
            }
        }

        return score;
    }

    /// <summary><c>calculate_alignment_score</c>: sum of the segment scores of all alignments, minus 1 when a split read is not split at a splice site.</summary>
    private static int CalculateAlignmentScore(ArribaFragment f, ArribaExonIndex exonIndex, IReadOnlyDictionary<int, string> assembly)
    {
        int score = CalculateSegmentScore(f.Mate1, f.Mate1.Sequence, exonIndex, assembly)
            + CalculateSegmentScore(f.Alignments[1], f.Alignments[1].Sequence, exonIndex, assembly);
        if (f.IsSplitRead)
        {
            ArribaAlignment split = f.Mate2OrSplitRead, supp = f.Supplementary;
            score += CalculateSegmentScore(supp, supp.ForwardStrand == split.ForwardStrand ? split.Sequence : ArribaReverseComplement(split.Sequence), exonIndex, assembly);
            if (!exonIndex.IsGapAtSpliceSite(supp.ForwardStrand ? supp.End : supp.Start, supp.ForwardStrand ? BreakpointDirection.Downstream : BreakpointDirection.Upstream, supp.Genes)
                || !exonIndex.IsGapAtSpliceSite(split.ForwardStrand ? split.Start : split.End, split.ForwardStrand ? BreakpointDirection.Upstream : BreakpointDirection.Downstream, split.Genes))
            {
                score--;
            }
        }

        return score;
    }

    // `UPSTREAM` is `true` in Arriba, so it sorts after `DOWNSTREAM` in the direction tie-breakers.
    private static int ArribaDirectionValue(BreakpointDirection d) => d == BreakpointDirection.Upstream ? 1 : 0;

    /// <summary><c>fusion_has_more_support(fusion, current_best)</c>: deterministic total order on events (supporting reads, protein-coding genes, then technical tie-breakers).</summary>
    private static bool FusionHasMoreSupport(ArribaFusionEvent? fusion, ArribaFusionEvent? currentBest)
    {
        if (fusion == null)
        {
            return false;
        }

        if (currentBest == null)
        {
            return true;
        }

        if (currentBest.SupportingReads != fusion.SupportingReads)
        {
            return currentBest.SupportingReads < fusion.SupportingReads;
        }

        if (fusion.Gene1.IsProteinCoding != currentBest.Gene1.IsProteinCoding)
        {
            return fusion.Gene1.IsProteinCoding;
        }

        if (fusion.Gene2.IsProteinCoding != currentBest.Gene2.IsProteinCoding)
        {
            return fusion.Gene2.IsProteinCoding;
        }

        if (fusion.Contig1 != currentBest.Contig1)
        {
            return fusion.Contig1 < currentBest.Contig1;
        }

        if (fusion.Contig2 != currentBest.Contig2)
        {
            return fusion.Contig2 < currentBest.Contig2;
        }

        if (fusion.Breakpoint1 != currentBest.Breakpoint1)
        {
            return fusion.Breakpoint1 < currentBest.Breakpoint1;
        }

        if (fusion.Breakpoint2 != currentBest.Breakpoint2)
        {
            return fusion.Breakpoint2 < currentBest.Breakpoint2;
        }

        if (fusion.Direction1 != currentBest.Direction1)
        {
            return ArribaDirectionValue(fusion.Direction1) < ArribaDirectionValue(currentBest.Direction1);
        }

        if (fusion.Direction2 != currentBest.Direction2)
        {
            return ArribaDirectionValue(fusion.Direction2) < ArribaDirectionValue(currentBest.Direction2);
        }

        if (fusion.Gene1.Id != currentBest.Gene1.Id)
        {
            return fusion.Gene1.Id < currentBest.Gene1.Id;
        }

        return fusion.Gene2.Id < currentBest.Gene2.Id;
    }

    // `strip_hi_tag_from_read_name`: everything before the last comma (the whole name when there is none).
    private static string StripHiTag(string readName)
    {
        int comma = readName.LastIndexOf(',');
        return comma < 0 ? readName : readName[..comma];
    }

    /// <summary>
    /// Arriba <c>filter_multimappers</c>: of a group of alignments of the same read (names equal up to the <c>,HI</c> suffix) only the one with the highest
    /// alignment score survives; ties go to the alignment that belongs to the event with more supporting reads (<c>fusion_has_more_support</c>). The
    /// supporting-read counters of the events are decreased for each discarded alignment and events that lose all their reads are discarded
    /// (<see cref="ArribaFilter.Multimappers"/>). Returns the number of remaining events.
    /// </summary>
    /// <param name="fragmentsInNameOrder">All fragments sorted by <see cref="StringComparer.Ordinal"/> of the name (groups must be contiguous).</param>
    /// <param name="events">Events with their <see cref="ArribaFusionEvent.SplitReadList1"/>, <see cref="ArribaFusionEvent.SplitReadList2"/> and <see cref="ArribaFusionEvent.DiscordantMateList"/>; genes need unique <see cref="ArribaGene.Id"/>.</param>
    /// <param name="exonIndex">Exon index (splice-site test for reference skips and the breakpoint of split reads).</param>
    /// <param name="assembly">Contig id to reference sequence; alignments on contigs missing here score 0. Soft-masked (lower-case) bases are ordinary bases.</param>
    /// <exception cref="ArgumentException">An alignment of a multi-mapping read reaches beyond the end of its contig or read.</exception>
    public static int FilterArribaMultimappers(
        IReadOnlyList<ArribaFragment> fragmentsInNameOrder, IReadOnlyList<ArribaFusionEvent> events, ArribaExonIndex exonIndex,
        IReadOnlyDictionary<int, string> assembly)
    {
        CheckArribaFragments(fragmentsInNameOrder);
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(exonIndex);
        ArgumentNullException.ThrowIfNull(assembly);

        // for each fragment, the event with the most supporting reads (the order is total, so the iteration order does not matter)
        var mostSupported = new Dictionary<ArribaFragment, ArribaFusionEvent>(ReferenceEqualityComparer.Instance);
        void Offer(ArribaFragment fragment, ArribaFusionEvent fusion)
        {
            mostSupported.TryGetValue(fragment, out ArribaFusionEvent? best);
            if (FusionHasMoreSupport(fusion, best))
            {
                mostSupported[fragment] = fusion;
            }
        }

        foreach (ArribaFusionEvent e in events)
        {
            foreach (ArribaFragment x in e.SplitReadList1)
            {
                Offer(x, e);
            }

            foreach (ArribaFragment x in e.SplitReadList2)
            {
                Offer(x, e);
            }

            foreach (ArribaFragment x in e.DiscordantMateList)
            {
                Offer(x, e);
            }
        }

        ArribaFusionEvent? Support(ArribaFragment? fragment) => fragment != null && mostSupported.TryGetValue(fragment, out var v) ? v : null;

        // for each group of multi-mapping alignments, pick the one with the highest alignment score
        int n = fragmentsInNameOrder.Count;
        if (n > 0)
        {
            int startOfCluster = 0;
            string clusterName = StripHiTag(fragmentsInNameOrder[0].Name);
            string readName, nextReadName = clusterName;
            ArribaFragment? best = null;
            int bestScore = int.MinValue;
            for (int i = 0; i <= n; i++)
            {
                readName = nextReadName;
                if (clusterName != readName)
                {
                    // the next cluster: go back over the last cluster and discard all but the best multi-mapper
                    if (best != null)
                    {
                        for (int j = startOfCluster; j < i; j++)
                        {
                            ArribaFragment other = fragmentsInNameOrder[j];
                            if (!ReferenceEquals(other, best) && other.Filter == ArribaFilter.None)
                            {
                                other.Filter = ArribaFilter.Multimappers;
                            }
                        }
                    }

                    clusterName = readName;
                    startOfCluster = i;
                    best = null;
                    bestScore = int.MinValue;
                }

                if (i == n)
                {
                    break;
                }

                // peek into the next read; uniquely mapping reads need no score
                nextReadName = i + 1 < n ? StripHiTag(fragmentsInNameOrder[i + 1].Name) : "";
                if (startOfCluster == i && nextReadName != readName)
                {
                    continue;
                }

                ArribaFragment current = fragmentsInNameOrder[i];
                int score = CalculateAlignmentScore(current, exonIndex, assembly);
                if (bestScore < score)
                {
                    best = current;
                    bestScore = score;
                }
                else if (bestScore == score && FusionHasMoreSupport(Support(current), Support(best)))
                {
                    best = current;
                }
            }
        }

        // reduce the number of supporting reads if a read was discarded as a multi-mapper
        foreach (ArribaFusionEvent e in events)
        {
            if (e.Filter != ArribaFilter.None || e.SupportingReads == 0)
            {
                continue;
            }

            foreach (ArribaFragment x in e.SplitReadList1)
            {
                if (x.Filter == ArribaFilter.Multimappers && e.SplitReads1 > 0)
                {
                    e.SplitReads1--;
                }
            }

            foreach (ArribaFragment x in e.SplitReadList2)
            {
                if (x.Filter == ArribaFilter.Multimappers && e.SplitReads2 > 0)
                {
                    e.SplitReads2--;
                }
            }

            foreach (ArribaFragment x in e.DiscordantMateList)
            {
                if (x.Filter == ArribaFilter.Multimappers && e.DiscordantMates > 0)
                {
                    e.DiscordantMates--;
                }
            }

            if (e.SupportingReads == 0)
            {
                e.Filter = ArribaFilter.Multimappers;
            }
        }

        return CountRemaining(events);
    }

    #endregion
}
