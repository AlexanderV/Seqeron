namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Arriba's <c>mismappers</c> filter, ported from <c>suhrig/arriba</c> v2.5.1 (<c>source/filter_mismappers.cpp</c>): the k-mer index of the genes that take part in fusions
/// (<c>make_kmer_index</c>), the sensitive re-alignment of clipped segments and mates against the gene of the other segment (<c>align</c>, <c>align_both_strands</c>,
/// <c>extend_split_read</c>) and the event filter that discards events with mostly mis-mapped reads (<c>filter_mismappers</c>).
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba mismappers (ONCO-FUSION-001, review 2026-09 B23 WP12 / A1-35)

    /// <summary>Arriba <c>-m</c> default (<c>options.max_mismapper_fraction = 0.8</c>).</summary>
    public const float DefaultArribaMaxMismapperFraction = 0.8f;

    // `min_align_fraction`: allow ~1 mismatch for every 10 matches; `min_extended_align_fraction`: more lenient when an alignment is simply extended.
    private const float ArribaMinAlignFraction = 0.8f;
    private const float ArribaMinExtendedAlignFraction = 0.7f;

    /// <summary>
    /// Arriba's <c>kmer_indices_t</c> as built by <c>make_kmer_index</c>: for every contig the ascending positions of each k-mer within the genes that take part in events which are not
    /// discarded when the index is built (events within one gene excepted), including a flank on both sides. Positions whose first base is <c>N</c> are not indexed.
    /// Arriba builds the index once, <b>before</b> the <c>homologs</c> and <c>mismappers</c> filters.
    /// </summary>
    public sealed class ArribaKmerIndex
    {
        private readonly Dictionary<int, Dictionary<uint, List<int>>> _contigs = new();

        /// <summary>Builds the index.</summary>
        /// <param name="events">Events; those with <see cref="ArribaFusionEvent.Filter"/> other than <see cref="ArribaFilter.None"/> are skipped.</param>
        /// <param name="assembly">Contig id to reference sequence; soft-masked (lower-case) bases are ordinary bases.</param>
        /// <param name="padding">Flank in bases; Arriba uses <c>max_mate_gap + 2 * read_length_mean</c> (truncated). Negative values count as 0.</param>
        /// <param name="kmerLength">k (default <see cref="ArribaHomologKmerLength"/>, 1..16).</param>
        /// <exception cref="ArgumentException">An event is <c>null</c>, or <paramref name="assembly"/> lacks the contig of a gene that is indexed.</exception>
        public ArribaKmerIndex(
            IEnumerable<ArribaFusionEvent> events, IReadOnlyDictionary<int, string> assembly, int padding, int kmerLength = ArribaHomologKmerLength)
        {
            ArgumentNullException.ThrowIfNull(events);
            ArgumentNullException.ThrowIfNull(assembly);
            CheckArribaKmerLength(kmerLength);
            KmerLength = kmerLength;
            padding = Math.Max(padding, 0);
            var genes = new HashSet<ArribaGene>(ReferenceEqualityComparer.Instance);
            foreach (ArribaFusionEvent? f in events)
            {
                if (f is null)
                {
                    throw new ArgumentException("An event is null.", nameof(events));
                }

                if (f.Filter == ArribaFilter.None && !ReferenceEquals(f.Gene1, f.Gene2))
                {
                    genes.Add(f.Gene1);
                    genes.Add(f.Gene2);
                }
            }

            foreach (var contigGenes in genes.GroupBy(g => g.Contig))
            {
                string sequence = ArribaContigSequence(assembly, contigGenes.Key);
                var index = new Dictionary<uint, List<int>>();
                int next = 0; // first position that is not indexed yet: genes sorted by start, so every position is visited once and in ascending order
                foreach (ArribaGene gene in contigGenes.OrderBy(g => g.Start))
                {
                    int start = (int)Math.Max((long)gene.Start - padding, 0);
                    int end = (int)Math.Min((long)gene.End + padding, sequence.Length - 1);
                    next = AddArribaKmerPositions(index, sequence, Math.Max(start, next), end, kmerLength);
                }

                _contigs[contigGenes.Key] = index;
            }
        }

        /// <summary>k.</summary>
        public int KmerLength { get; }

        /// <summary>The indexed positions of a k-mer on a contig (0-based, ascending; empty when there are none). Every character other than <c>T</c>, <c>G</c>, <c>C</c> counts as <c>A</c>; case is ignored.</summary>
        public IReadOnlyList<int> GetPositions(int contig, string kmer)
        {
            ArgumentNullException.ThrowIfNull(kmer);
            if (kmer.Length != KmerLength)
            {
                throw new ArgumentException("The length of the k-mer differs from the k of the index.", nameof(kmer));
            }

            return Find(contig) is { } index && index.TryGetValue(ArribaKmerToInt(kmer, 0, KmerLength), out List<int>? positions)
                ? positions
                : Array.Empty<int>();
        }

        internal Dictionary<uint, List<int>>? Find(int contig) => _contigs.GetValueOrDefault(contig);
    }

    private static void CheckArribaKmerLength(int kmerLength)
    {
        if (kmerLength is < 1 or > 16)
        {
            throw new ArgumentOutOfRangeException(nameof(kmerLength), "The k-mer must fit a 32-bit integer (1..16).");
        }
    }

    // The innermost loop of `make_kmer_index`: adds the positions from `start` on whose k-mer ends before `end`; masked regions (N) would inflate the number of hits. Returns the first position not visited.
    private static int AddArribaKmerPositions(Dictionary<uint, List<int>> index, string sequence, int start, int end, int kmerLength)
    {
        int position = start;
        for (; position + kmerLength < end; position++)
        {
            if (sequence[position] is 'N' or 'n')
            {
                continue;
            }

            uint kmer = ArribaKmerToInt(sequence, position, kmerLength);
            if (!index.TryGetValue(kmer, out List<int>? positions))
            {
                index[kmer] = positions = new List<int>();
            }

            positions.Add(position);
        }

        return position;
    }

    // C++ `string::substr(position, count)`: a count beyond the end (also a negative one converted to size_t, such as npos) means "to the end"; a position beyond the end is std::out_of_range.
    private static string ArribaSubstr(string s, int position, int count = -1)
    {
        if (position < 0 || position > s.Length)
        {
            throw new ArgumentException($"An alignment refers to position {position} of a read or contig with {s.Length} bases.");
        }

        return count < 0 || count > s.Length - position ? s[position..] : s.Substring(position, count);
    }

    /// <summary>The window of a gene (with its flank) that a read is aligned to, in the orientation of the forward strand.</summary>
    private readonly record struct ArribaAlignmentTarget(
        string ContigSequence, int Start, int End, Dictionary<uint, List<int>> KmerHits, int KmerLength, int[] SpliceSites);

    /// <summary>
    /// <c>align</c>: seed-and-extend test whether <paramref name="read"/> reaches <paramref name="minScore"/> (match +1, mismatch and unaligned base -1, leading unaligned bases free).
    /// Seeds are k-mers; to the left one mismatch is tolerated, to the right three in a row; at splice-sites and (at most <paramref name="maxDeletions"/> times, reads of 30 bases or more) at the
    /// first mismatch the rest of the read may continue anywhere downstream in the gene.
    /// </summary>
    private static bool ArribaAlign(int score, string read, int readPosition, in ArribaAlignmentTarget target, int genePosition, int minScore, int maxDeletions)
    {
        string contig = target.ContigSequence;
        int k = target.KmerLength;
        int[] spliceSites = target.SpliceSites;
        int skippedBases = 0;

        // The second condition gives up when min_score is out of reach (2 k: the score can still improve by extending to the left).
        for (; readPosition + k < read.Length && readPosition + minScore <= read.Length + score + 2 * k; readPosition++, score--, skippedBases++)
        {
            if (!target.KmerHits.TryGetValue(ArribaKmerToInt(read, readPosition, k), out List<int>? hits))
            {
                continue;
            }

            bool onlyLeadingBasesSkipped = readPosition == skippedBases;
            int hitIndex = hits.BinarySearch(genePosition);
            for (hitIndex = hitIndex < 0 ? ~hitIndex : hitIndex; hitIndex < hits.Count && hits[hitIndex] < target.End; hitIndex++)
            {
                int hit = hits[hitIndex];
                int extendedScore = score + k + (onlyLeadingBasesSkipped ? skippedBases : 0); // leading skipped bases are not penalised (local alignment)
                if (extendedScore >= minScore)
                {
                    return true;
                }

                // extend to the left over the skipped bases
                int mismatches = 0;
                for (int r = readPosition - 1, g = hit - 1; r >= readPosition - skippedBases && g >= target.Start; r--, g--)
                {
                    if (read[r] == ArribaUpper(contig[g]))
                    {
                        extendedScore += onlyLeadingBasesSkipped ? 1 : 2; // 2: also undo the penalty of the skipped base
                        if (extendedScore >= minScore)
                        {
                            return true;
                        }
                    }
                    else if (++mismatches > 1)
                    {
                        break;
                    }
                }

                // extend to the right
                mismatches = 0;
                int consecutiveMismatches = 0;
                int nextSite = Array.BinarySearch(spliceSites, hit + k - 1);
                nextSite = nextSite < 0 ? ~nextSite : nextSite;
                for (int r = readPosition + k, g = hit + k; r < read.Length && g <= target.End; r++, g++)
                {
                    // spliced alignment
                    if (nextSite < spliceSites.Length && g - 1 > spliceSites[nextSite])
                    {
                        nextSite++;
                    }

                    if (nextSite < spliceSites.Length && g - 1 == spliceSites[nextSite]
                        && ArribaAlign(extendedScore, read, r, target, g, minScore, maxDeletions))
                    {
                        return true;
                    }

                    if (read[r] == ArribaUpper(contig[g]))
                    {
                        extendedScore++;
                        if (extendedScore >= minScore)
                        {
                            return true;
                        }

                        consecutiveMismatches = 0;
                    }
                    else
                    {
                        mismatches++;
                        if (mismatches == 1 && maxDeletions > 0 && read.Length >= 30
                            && ArribaAlign(extendedScore, read, r, target, g, minScore, maxDeletions - 1))
                        {
                            return true;
                        }

                        extendedScore--;
                        if (++consecutiveMismatches >= 4)
                        {
                            break;
                        }
                    }
                }
            }
        }

        return false;
    }

    /// <summary>
    /// <c>extend_split_read</c>: at least floor(0.7 * n) of the n clipped bases agree with the reference next to the alignment, i.e. the aligner clipped prematurely.
    /// </summary>
    private static bool ArribaExtendsIntoClippedSegment(ArribaAlignment splitRead, string contig)
    {
        string clipped, reference;
        if (splitRead.ForwardStrand)
        {
            int count = Math.Min(splitRead.PreClipping, splitRead.Start); // don't run over the contig boundary
            clipped = ArribaSubstr(splitRead.Sequence, splitRead.PreClipping - count, count);
            reference = ArribaSubstr(contig, splitRead.Start - count, count);
        }
        else
        {
            int count = Math.Min(splitRead.PostClipping, contig.Length - splitRead.End - 2);
            clipped = ArribaSubstr(splitRead.Sequence, splitRead.Sequence.Length - splitRead.PostClipping, count);
            reference = ArribaSubstr(contig, splitRead.End + 1, count);
        }

        int matching = 0;
        for (int i = 0; i < clipped.Length && i < reference.Length; i++)
        {
            if (clipped[i] == ArribaUpper(reference[i]))
            {
                matching++;
            }
        }

        return matching >= MathF.Floor(clipped.Length * ArribaMinExtendedAlignFraction);
    }

    /// <summary>State of one run of <c>filter_mismappers</c>: the references and the splice-sites of the genes seen so far.</summary>
    private sealed class ArribaMismapperAligner(
        ArribaKmerIndex kmerIndex, IReadOnlyDictionary<int, string> assembly, ArribaExonIndex exonIndex, int maxMateGap)
    {
        private readonly Dictionary<ArribaGene, int[]> _spliceSites = new(ReferenceEqualityComparer.Instance);

        /// <summary>
        /// <c>align_both_strands</c>: the sequence aligns to one of the genes (or their flanks of <c>max_mate_gap + read length</c>) on either strand. A gene whose window already contains the other alignment is
        /// not tested when both breakpoints are on the same contig: with overlapping genes that would always discard the read. Sequences of 300 bases or more are not aligned.
        /// </summary>
        private bool AlignsToAnyGene(
            string sequence, int readLength, bool sameContig, ArribaAlignment other, IReadOnlyList<ArribaGene> genes, float minAlignFraction)
        {
            if (sequence.Length >= 300)
            {
                return false;
            }

            float minBases = minAlignFraction * sequence.Length; // single precision; the sum below is in double precision, as in C++
            int minScore = (int)(minBases + 0.5);
            string? reverseComplement = null;
            foreach (ArribaGene gene in genes)
            {
                string contig = ArribaContigSequence(assembly, gene.Contig);
                int start = (int)Math.Max((long)gene.Start - maxMateGap - readLength, 0);
                int end = (int)Math.Min((long)gene.End + maxMateGap + readLength, contig.Length - 1);
                if (sameContig && ((other.Start >= start && other.Start <= end) || (other.End >= start && other.End <= end)))
                {
                    continue;
                }

                if (kmerIndex.Find(gene.Contig) is not { } kmerHits)
                {
                    continue;
                }

                if (!_spliceSites.TryGetValue(gene, out int[]? spliceSites))
                {
                    _spliceSites[gene] = spliceSites = exonIndex.GetDownstreamSpliceSites(gene);
                }

                var target = new ArribaAlignmentTarget(contig, start, end, kmerHits, kmerIndex.KmerLength, spliceSites);
                if (ArribaAlign(0, sequence, 0, target, start, minScore, 1)
                    || ArribaAlign(0, reverseComplement ??= ArribaReverseComplement(sequence), 0, target, start, minScore, 1))
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>The clipped segment of the split read fits the gene of origin, or the mate of the split read fits the gene of the supplementary alignment.</summary>
        public bool IsMismappedSplitRead(ArribaFragment fragment, bool sameContig)
        {
            ArribaAlignment mate1 = fragment.Mate1, splitRead = fragment.Mate2OrSplitRead, supplementary = fragment.Supplementary;
            if (ArribaExtendsIntoClippedSegment(splitRead, ArribaContigSequence(assembly, splitRead.Contig)))
            {
                return true;
            }

            string clippedSegment, mateSegment;
            if (splitRead.ForwardStrand)
            {
                clippedSegment = ArribaSubstr(splitRead.Sequence, 0, splitRead.PreClipping);
                mateSegment = ArribaSubstr(mate1.Sequence, mate1.PreClipping);
            }
            else
            {
                clippedSegment = ArribaSubstr(splitRead.Sequence, splitRead.Sequence.Length - splitRead.PostClipping);
                mateSegment = ArribaSubstr(mate1.Sequence, 0, mate1.Sequence.Length - mate1.PostClipping);
            }

            return AlignsToAnyGene(clippedSegment, splitRead.Sequence.Length, sameContig, supplementary, splitRead.Genes, ArribaMinAlignFraction)
                || AlignsToAnyGene(mateSegment, mate1.Sequence.Length, sameContig, mate1, supplementary.Genes, ArribaMinAlignFraction);
        }

        /// <summary>One of the discordant mates fits the gene of the other one (an alignment as long as the chimeric one suffices: clipped bases lower the required score).</summary>
        public bool IsMismappedDiscordantPair(ArribaFragment fragment, bool sameContig)
        {
            ArribaAlignment mate1 = fragment.Alignments[0], mate2 = fragment.Alignments[1];
            return AlignsToAnyGene(mate1.Sequence, mate1.Sequence.Length, sameContig, mate1, mate2.Genes, MinAlignFraction(mate1))
                || AlignsToAnyGene(mate2.Sequence, mate2.Sequence.Length, sameContig, mate2, mate1.Genes, MinAlignFraction(mate2));
        }

        private static float MinAlignFraction(ArribaAlignment mate)
        {
            float clippedFraction = ((float)mate.PreClipping + mate.PostClipping) / mate.Sequence.Length;
            float reduced = ArribaMinAlignFraction * (1 - clippedFraction);
            return reduced < ArribaMinAlignFraction ? reduced : ArribaMinAlignFraction;
        }
    }

    // `count_mismappers`: counts the kept and the mis-mapped reads of a list and lowers the number of supporting reads by the latter.
    private static int CountMismappers(List<ArribaFragment> fragments, ref int mismappers, ref int totalReads, int supportingReads)
    {
        foreach (ArribaFragment fragment in fragments)
        {
            if (fragment.Filter == ArribaFilter.None)
            {
                totalReads++;
            }
            else if (fragment.Filter == ArribaFilter.Mismappers)
            {
                totalReads++;
                mismappers++;
                if (supportingReads > 0)
                {
                    supportingReads--;
                }
            }
        }

        return supportingReads;
    }

    /// <summary>
    /// Arriba <c>filter_mismappers</c>: re-aligns the chimeric reads of every event with a sensitive aligner. A split read is mis-mapped when its clipped segment matches the reference next to the
    /// alignment (premature clipping), when the clipped segment aligns to the gene of the split read itself, or when the mate aligns to the gene of the supplementary alignment; a discordant pair when
    /// one mate aligns to the gene of the other. Mis-mapped fragments get <see cref="ArribaFilter.Mismappers"/> and no longer count as supporting reads; an event is discarded when at least
    /// floor(<paramref name="maxMismapperFraction"/> * reads) of its reads (and at least one) are mis-mapped. Returns the number of remaining events.
    /// </summary>
    /// <remarks>
    /// <list type="bullet">
    /// <item>Because of the rounding down, the effective threshold is lower than the option suggests for events with few reads: with the default of 0.8 one mis-mapped read of two is enough, two of three, three of four.</item>
    /// <item>A clipped segment of a single base always counts as premature clipping (floor(0.7) = 0), and so does a clip at the very start of a contig.</item>
    /// <item>A fragment shared by several events is judged once, for the first of them.</item>
    /// </list>
    /// </remarks>
    /// <param name="eventsInIterationOrder">Events with <see cref="ArribaFusionEvent.SplitReadList1"/>, <see cref="ArribaFusionEvent.SplitReadList2"/> (three alignments per fragment) and
    /// <see cref="ArribaFusionEvent.DiscordantMateList"/> (two alignments). The order matters only for fragments shared between events within one contig and across contigs.</param>
    /// <param name="kmerIndex">Index built before the <c>homologs</c> filter ran.</param>
    /// <param name="assembly">Contig id to reference sequence; soft-masked (lower-case) bases are ordinary bases.</param>
    /// <param name="exonIndex">Exon index (splice-sites of the genes).</param>
    /// <param name="maxMateGap">Arriba <c>max_mate_gap</c> (mean + 3 standard deviations of the mate gap; <c>-F</c> for single-end data).</param>
    /// <param name="maxMismapperFraction"><c>-m</c> (default <see cref="DefaultArribaMaxMismapperFraction"/>, 0..1).</param>
    /// <exception cref="ArgumentException"><paramref name="assembly"/> lacks the contig of a split read or of a gene of the reads, a fragment does not have the number of alignments of its list, or an alignment
    /// reaches beyond the end of its contig or read.</exception>
    public static int FilterArribaMismappers(
        IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder, ArribaKmerIndex kmerIndex, IReadOnlyDictionary<int, string> assembly,
        ArribaExonIndex exonIndex, int maxMateGap, float maxMismapperFraction = DefaultArribaMaxMismapperFraction)
    {
        CheckArribaEvents(eventsInIterationOrder, readLists: true);
        ArgumentNullException.ThrowIfNull(kmerIndex);
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(exonIndex);
        ArgumentOutOfRangeException.ThrowIfNegative(maxMateGap);
        if (!(maxMismapperFraction >= 0 && maxMismapperFraction <= 1))
        {
            throw new ArgumentOutOfRangeException(nameof(maxMismapperFraction), "The fraction must be between 0 and 1.");
        }

        var aligner = new ArribaMismapperAligner(kmerIndex, assembly, exonIndex, maxMateGap);
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            bool sameContig = f.Contig1 == f.Contig2;
            foreach (ArribaFragment fragment in f.SplitReadList1.Concat(f.SplitReadList2))
            {
                if (fragment.Filter == ArribaFilter.None && aligner.IsMismappedSplitRead(fragment, sameContig))
                {
                    fragment.Filter = ArribaFilter.Mismappers;
                }
            }

            foreach (ArribaFragment fragment in f.DiscordantMateList)
            {
                if (fragment.Filter == ArribaFilter.None && aligner.IsMismappedDiscordantPair(fragment, sameContig))
                {
                    fragment.Filter = ArribaFilter.Mismappers;
                }
            }
        }

        int remaining = 0;
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            int totalReads = 0, mismappers = 0;
            f.SplitReads1 = CountMismappers(f.SplitReadList1, ref mismappers, ref totalReads, f.SplitReads1);
            f.SplitReads2 = CountMismappers(f.SplitReadList2, ref mismappers, ref totalReads, f.SplitReads2);
            f.DiscordantMates = CountMismappers(f.DiscordantMateList, ref mismappers, ref totalReads, f.DiscordantMates);
            if (mismappers > 0 && mismappers >= MathF.Floor(maxMismapperFraction * totalReads))
            {
                f.Filter = ArribaFilter.Mismappers;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    #endregion
}
