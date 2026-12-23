using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// From chimeric alignments to fusion events, ported from <c>suhrig/arriba</c> v2.5.1: <c>mark_multimappers</c> and <c>assign_strands_from_strandedness</c> (<c>read_chimeric_alignments.cpp</c>),
/// <c>detect_strandedness</c> and <c>estimate_fragment_length</c> (<c>read_stats.cpp</c>), <c>annotate_alignments</c> (<c>annotation.cpp</c>) with the part of <c>main()</c> that adds intergenic regions as
/// dummy genes (<c>arriba.cpp</c>), <c>find_fusions</c>, <c>predict_fusion_strands</c> and <c>predict_transcript_start</c> (<c>fusions.cpp</c>).
/// </summary>
/// <remarks>
/// Order of <c>main()</c>: <see cref="MarkArribaMultimappers"/>, <see cref="DetectArribaStrandedness"/>, <see cref="AssignArribaStrands"/>, <see cref="AnnotateArribaFragments"/>, the duplicate and contig
/// filters, <see cref="EstimateArribaFragmentLength"/>, <see cref="FilterArribaReadThrough"/> and the other read filters up to <see cref="FilterArribaLowEntropy"/>, <see cref="FindArribaFusions"/>, then the event stages.
/// All functions take the fragments sorted by name (<see cref="StringComparer.Ordinal"/>), as Arriba's <c>chimeric_alignments_t</c> holds them, and change them in place.
/// </remarks>
public static partial class OncologyAnalyzer
{
    #region Arriba: chimeric alignments to events (ONCO-FUSION-001, review 2026-09 B23 WP17 / A2-1)

    /// <summary>Arriba default (<c>-F</c>, <c>options.fragment_length</c>): stands for the largest mate gap and the read length when <see cref="EstimateArribaFragmentLength"/> has too few reads.</summary>
    public const int DefaultArribaFragmentLength = 200;

    /// <summary>Distance up to which intergenic alignments share a dummy gene (<c>arriba.cpp</c>), also its nominal exonic length.</summary>
    private const int ArribaDummyGeneDistance = 10000;

    /// <summary>Arriba <c>strandedness_t</c>.</summary>
    public enum ArribaStrandedness
    {
        /// <summary>Unstranded library.</summary>
        No,

        /// <summary>Read 1 has the orientation of the transcript.</summary>
        Yes,

        /// <summary>Read 1 has the opposite orientation (e.g. dUTP libraries).</summary>
        Reverse
    }

    // `chimeric_alignments_t` is an ordered map: names ascend and are unique.
    private static void CheckArribaFragmentOrder(IReadOnlyList<ArribaFragment> fragments)
    {
        CheckArribaFragments(fragments);
        for (int i = 1; i < fragments.Count; i++)
        {
            if (string.CompareOrdinal(fragments[i - 1].Name, fragments[i].Name) >= 0)
            {
                throw new ArgumentException($"The fragments are not in ascending ordinal order of their names, or a name occurs twice: {fragments[i - 1].Name}, {fragments[i].Name}.", nameof(fragments));
            }
        }
    }

    /// <summary>
    /// Arriba <c>mark_multimappers</c>: marks the fragments of a read that has several alignments (names that differ only in the <c>,HI</c> suffix) as <see cref="ArribaFragment.IsMultimapper"/>.
    /// Returns Arriba's count: the number of neighbours with the same read name, i.e. alignments minus reads.
    /// </summary>
    /// <exception cref="ArgumentException">The fragments are not in ascending order of their names, a name occurs twice, or a fragment is malformed.</exception>
    public static int MarkArribaMultimappers(IReadOnlyList<ArribaFragment> fragments)
    {
        CheckArribaFragmentOrder(fragments);
        int count = 0;
        for (int i = 0; i + 1 < fragments.Count; i++)
        {
            if (StripHiTag(fragments[i].Name) == StripHiTag(fragments[i + 1].Name))
            {
                fragments[i].IsMultimapper = true;
                fragments[i + 1].IsMultimapper = true;
                count++;
            }
        }

        return count;
    }

    /// <summary>
    /// Arriba <c>detect_strandedness</c> (<c>-s auto</c>): looks at the first 100 split reads that lie in a single gene, are split at one of its splice sites and join two places of the same strand less than
    /// 400 kb apart. The library is stranded when the orientation of read 1 agrees with the gene in more than 95 % of them, reversely stranded when it does in less than 5 %; with fewer than 100 such reads
    /// the answer is <see cref="ArribaStrandedness.No"/>.
    /// </summary>
    /// <param name="fragments">All fragments, before <see cref="AnnotateArribaFragments"/>; <see cref="ArribaAlignment.IsFirstInPair"/> must be set.</param>
    /// <param name="annotation">The gene annotation.</param>
    /// <exception cref="ArgumentException">The fragments are not in ascending order of their names, a name occurs twice, or a fragment is malformed.</exception>
    public static ArribaStrandedness DetectArribaStrandedness(IReadOnlyList<ArribaFragment> fragments, ArribaGeneAnnotation annotation)
    {
        CheckArribaFragmentOrder(fragments);
        ArgumentNullException.ThrowIfNull(annotation);
        const uint sampleSize = 100;
        const float threshold = 0.95f;
        uint count = 0, matching = 0;
        foreach (ArribaFragment f in fragments)
        {
            if (!f.IsSplitRead)
            {
                continue;
            }

            ArribaAlignment mate1 = f.Mate1, split = f.Mate2OrSplitRead, supplementary = f.Supplementary;
            if (split.Contig != supplementary.Contig || split.ForwardStrand != supplementary.ForwardStrand || Math.Abs(split.Start - supplementary.Start) >= 400000)
            {
                continue; // with inversions and translocations it is not clear which strand the read comes from
            }

            if (annotation.GeneIndex.GetGenes(split.Contig, split.Start, split.End) is not [ArribaGene gene]
                || !annotation.ExonIndex.IsBreakpointSpliced(
                    gene, split.ForwardStrand ? BreakpointDirection.Upstream : BreakpointDirection.Downstream, split.ForwardStrand ? split.Start : split.End))
            {
                continue;
            }

            if ((split.IsFirstInPair && split.ForwardStrand == gene.ForwardStrand) || (mate1.IsFirstInPair && mate1.ForwardStrand == gene.ForwardStrand))
            {
                matching++;
            }

            if (++count >= sampleSize)
            {
                break;
            }
        }

        // unsigned * float and the comparisons are single precision, as in C++
        if (count >= sampleSize && matching < (1 - threshold) * count)
        {
            return ArribaStrandedness.Reverse;
        }

        return count >= sampleSize && matching > threshold * count ? ArribaStrandedness.Yes : ArribaStrandedness.No;
    }

    /// <summary>Arriba <c>assign_strands_from_strandedness</c>: sets <see cref="ArribaAlignment.PredictedStrandForward"/> of all alignments of a stranded library; does nothing for <see cref="ArribaStrandedness.No"/>.</summary>
    /// <param name="fragments">All fragments; <see cref="ArribaAlignment.IsFirstInPair"/> must be set.</param>
    /// <param name="strandedness">Result of <see cref="DetectArribaStrandedness"/> or the known type of the library (<c>-s</c>).</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="strandedness"/> is undefined.</exception>
    public static void AssignArribaStrands(IReadOnlyList<ArribaFragment> fragments, ArribaStrandedness strandedness)
    {
        CheckArribaFragments(fragments);
        if (!Enum.IsDefined(strandedness))
        {
            throw new ArgumentOutOfRangeException(nameof(strandedness));
        }

        if (strandedness == ArribaStrandedness.No)
        {
            return;
        }

        foreach (ArribaFragment f in fragments)
        {
            (ArribaAlignment first, ArribaAlignment second) = f.Mate1.IsFirstInPair ? (f.Mate1, f.Mate2OrSplitRead) : (f.Mate2OrSplitRead, f.Mate1);
            bool forward = first.ForwardStrand != (strandedness == ArribaStrandedness.Reverse);
            first.PredictedStrandForward = forward;
            second.PredictedStrandForward = ComplementIf(forward, first.ForwardStrand == second.ForwardStrand);
            if (f.IsSplitRead)
            {
                f.Supplementary.PredictedStrandForward = ComplementIf(f.Mate2OrSplitRead.PredictedStrandForward!.Value, f.Supplementary.ForwardStrand != f.Mate2OrSplitRead.ForwardStrand);
            }
        }
    }

    // `complement_strand_if`
    private static bool ComplementIf(bool forward, bool condition) => forward != condition;

    // ---------------------------------------------------------------------------------------------------------------
    // annotation of the alignments
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>annotate_alignments</c> and the rest of the annotation in <c>main()</c>: gives every alignment its genes (<see cref="ArribaAlignment.Genes"/>), tells whether it overlaps an exon
    /// (<see cref="ArribaAlignment.IsExonic"/>) and, where splice sites or the other alignments of the fragment show it, the transcribed strand (<see cref="ArribaAlignment.PredictedStrandForward"/>).
    /// <para>
    /// The genes are those of the exons at both ends of the alignment, narrowed to those whose splice sites match its introns and clipped ends; without an exon, the genes that contain it. Mate 1 and split
    /// read are narrowed to their common genes. Alignments without any gene get a dummy gene: one per group of intergenic breakpoints at most 10 kb apart that no gene separates.
    /// </para>
    /// </summary>
    /// <param name="fragments">All fragments. Genes and exonic flags they already have are replaced; predicted strands (<see cref="AssignArribaStrands"/>) are used and completed.</param>
    /// <param name="annotation">The gene annotation of the run, without dummy genes.</param>
    /// <returns>The annotation with the dummy genes of this sample at the end. The stages that follow take this one.</returns>
    /// <exception cref="ArgumentException">
    /// The fragments are not in ascending order of their names, a name occurs twice, a fragment is malformed, the same alignment object occurs twice, or the annotation has dummy genes already.
    /// </exception>
    public static ArribaGeneAnnotation AnnotateArribaFragments(IReadOnlyList<ArribaFragment> fragments, ArribaGeneAnnotation annotation)
    {
        CheckArribaFragmentOrder(fragments);
        ArgumentNullException.ThrowIfNull(annotation);
        if (annotation.Genes.Any(g => g.IsDummy))
        {
            throw new ArgumentException("The annotation contains dummy genes already.", nameof(annotation));
        }

        var alignments = new HashSet<ArribaAlignment>(ReferenceEqualityComparer.Instance);
        if (!fragments.All(f => f.Alignments.All(alignments.Add)))
        {
            throw new ArgumentException("The same alignment object occurs twice; every alignment of every fragment needs its own.", nameof(fragments));
        }

        // gene sets as ascending gene ids, one per alignment
        var genes = new IReadOnlyList<int>[fragments.Count][];
        for (int i = 0; i < fragments.Count; i++)
        {
            genes[i] = AnnotateWithExons(fragments[i], annotation);
        }

        // alignments that do not map to an exon: genes
        for (int i = 0; i < fragments.Count; i++)
        {
            IReadOnlyList<ArribaAlignment> mates = fragments[i].Alignments;
            for (int m = 0; m < mates.Count; m++)
            {
                if (genes[i][m].Count == 0)
                {
                    genes[i][m] = annotation.GeneIndex.Find(mates[m].Contig, mates[m].Start, mates[m].End);
                }
            }

            ShareGenesOfMateAndSplitRead(genes[i]);
        }

        // alignments that map neither to an exon nor to a gene: dummy genes
        var allGenes = new List<ArribaGene>(annotation.Genes);
        AddDummyGenes(fragments, genes, annotation.GeneIndex, allGenes);
        if (allGenes.Count > annotation.Genes.Count)
        {
            annotation = new ArribaGeneAnnotation(allGenes, annotation.ExonIndex, annotation.Contigs);
        }

        for (int i = 0; i < fragments.Count; i++)
        {
            ArribaFragment f = fragments[i];
            MapToDummyGenes(f, genes[i], annotation.GeneIndex);
            PickEncompassingDummyGene(f, genes[i], allGenes);
            for (int m = 0; m < genes[i].Length; m++)
            {
                f.Alignments[m].Genes = genes[i][m].Select(g => allGenes[g]).ToArray();
            }
        }

        return annotation;
    }

    // `annotate_alignments`
    private static IReadOnlyList<int>[] AnnotateWithExons(ArribaFragment f, ArribaGeneAnnotation annotation)
    {
        var genes = new IReadOnlyList<int>[f.Alignments.Count];
        for (int m = 0; m < genes.Length; m++)
        {
            genes[m] = AnnotateWithExons(f.Alignments[m], annotation);
            f.Alignments[m].IsExonic = genes[m].Count > 0;
        }

        // mate 1 and mate 2 (split read) come from the same transcript and face each other
        ArribaAlignment mate1 = f.Mate1, mate2 = f.Mate2OrSplitRead;
        bool sameStrand = mate1.ForwardStrand == mate2.ForwardStrand;
        switch (mate1.PredictedStrandForward, mate2.PredictedStrandForward)
        {
            case (null, { } known):
                mate1.PredictedStrandForward = ComplementIf(known, sameStrand);
                break;
            case ({ } known, null):
                mate2.PredictedStrandForward = ComplementIf(known, sameStrand);
                break;
            case ({ } strand1, { } strand2) when strand1 != strand2 != sameStrand: // contradiction
                mate1.PredictedStrandForward = mate2.PredictedStrandForward = null;
                break;
        }

        if (f.IsSplitRead)
        {
            ShareGenesOfMateAndSplitRead(genes);

            // split read and supplementary alignment are parts of one read
            ArribaAlignment split = mate2, supplementary = f.Supplementary;
            bool otherStrand = supplementary.ForwardStrand != split.ForwardStrand;
            switch (split.PredictedStrandForward, supplementary.PredictedStrandForward)
            {
                case (null, { } known):
                    mate1.PredictedStrandForward = split.PredictedStrandForward = ComplementIf(known, otherStrand);
                    break;
                case ({ } known, null):
                    supplementary.PredictedStrandForward = ComplementIf(known, otherStrand);
                    break;
                case ({ } strand1, { } strand2) when strand1 != strand2 != otherStrand: // contradiction
                    mate1.PredictedStrandForward = split.PredictedStrandForward = supplementary.PredictedStrandForward = null;
                    break;
            }
        }

        return genes;
    }

    // `annotate_alignment`: genes of the exons, narrowed by the first intron or clipped end that is at a splice site of one of them
    private static IReadOnlyList<int> AnnotateWithExons(ArribaAlignment a, ArribaGeneAnnotation annotation)
    {
        ArribaExonIndex exons = annotation.ExonIndex;
        IReadOnlyList<int> genes = exons.GetGeneIds(a.Contig, a.Start, a.End);
        if (a.Cigar.Count <= 1 || (genes.Count <= 1 && a.PredictedStrandForward is not null))
        {
            return genes;
        }

        int[] supported = [];
        int referencePosition = a.Start;
        for (int i = 0; i < a.Cigar.Count && supported.Length == 0; i++)
        {
            (ArribaCigarOperation operation, int length) = a.Cigar[i];
            switch (operation)
            {
                case ArribaCigarOperation.SoftClip or ArribaCigarOperation.HardClip:
                    BreakpointDirection side = i == 0 ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
                    supported = genes.Where(g => exons.IsBreakpointSpliced(annotation.Genes[g], side, referencePosition)).ToArray();
                    break;
                case ArribaCigarOperation.ReferenceSkip:
                    supported = genes.Where(g => exons.IsBreakpointSpliced(annotation.Genes[g], BreakpointDirection.Downstream, referencePosition)
                        || exons.IsBreakpointSpliced(annotation.Genes[g], BreakpointDirection.Upstream, referencePosition + length)).ToArray();
                    break;
            }

            if (operation is ArribaCigarOperation.ReferenceSkip or ArribaCigarOperation.Match or ArribaCigarOperation.SequenceMismatch or ArribaCigarOperation.SequenceMatch or ArribaCigarOperation.Deletion)
            {
                referencePosition += length;
            }
        }

        if (supported.Length == 0)
        {
            return genes;
        }

        bool strand = annotation.Genes[supported[0]].ForwardStrand;
        if (a.PredictedStrandForward is null && supported.All(g => annotation.Genes[g].ForwardStrand == strand))
        {
            a.PredictedStrandForward = strand;
        }

        return supported;
    }

    // mate 1 and split read overlap the same gene: keep the genes they have in common (all, when there is none)
    private static void ShareGenesOfMateAndSplitRead(IReadOnlyList<int>[] genes)
    {
        if (genes.Length != 3)
        {
            return;
        }

        IReadOnlyList<int> combined = CombineAnnotations(genes[1], genes[0]);
        for (int m = 0; m < 2; m++)
        {
            if (genes[m].Count == 0 || combined.Count < genes[m].Count)
            {
                genes[m] = combined;
            }
        }
    }

    // Coordinate of the breakpoint that an alignment supports: the clipped end of a split read (start on the forward strand), otherwise the end in reading direction.
    private static int BreakpointOf(ArribaFragment f, int mate)
    {
        ArribaAlignment a = f.Alignments[mate];
        return a.ForwardStrand == (f.IsSplitRead && mate == 1) ? a.Start : a.End;
    }

    // main(): "if the alignment maps neither to an exon nor to a gene, make a dummy gene which subsumes all alignments with a distance of 10kb"
    private static void AddDummyGenes(IReadOnlyList<ArribaFragment> fragments, IReadOnlyList<int>[][] genes, ArribaGeneIndex knownGenes, List<ArribaGene> allGenes)
    {
        var unmapped = new List<(int Contig, int Position)>();
        for (int i = 0; i < fragments.Count; i++)
        {
            for (int m = fragments[i].IsSplitRead ? 1 : 0; m < genes[i].Length; m++) // of a split read only the two sides of the junction
            {
                if (genes[i][m].Count == 0)
                {
                    unmapped.Add((fragments[i].Alignments[m].Contig, BreakpointOf(fragments[i], m)));
                }
            }
        }

        if (unmapped.Count == 0)
        {
            return;
        }

        unmapped.Sort();
        (int contig, int start) = unmapped[0];
        int end = start;
        int? nextKnownGene = knownGenes.NextBoundary(contig, end);
        foreach ((int nextContig, int position) in unmapped.Skip(1))
        {
            if (nextContig != contig || end + ArribaDummyGeneDistance < position || nextKnownGene <= position) // too far away, or a known gene is reached
            {
                AddDummyGene();
                (contig, start) = (nextContig, position);
                nextKnownGene = knownGenes.NextBoundary(contig, position);
            }

            end = position;
        }

        AddDummyGene();

        void AddDummyGene() => allGenes.Add(new ArribaGene
        {
            Id = allGenes.Count, Contig = contig, Start = start, End = end, ForwardStrand = true, ExonicLength = ArribaDummyGeneDistance, IsDummy = true
        });
    }

    // main(): "map yet unmapped alignments to the newly created dummy genes"
    private static void MapToDummyGenes(ArribaFragment f, IReadOnlyList<int>[] genes, ArribaGeneIndex index)
    {
        IReadOnlyList<int> At(int mate) => index.Find(f.Alignments[mate].Contig, BreakpointOf(f, mate), BreakpointOf(f, mate));
        if (f.IsSplitRead)
        {
            if (genes[0].Count == 0 || genes[1].Count == 0)
            {
                genes[0] = genes[1] = At(1);
            }

            if (genes[2].Count == 0)
            {
                genes[2] = At(2);
            }

            return;
        }

        for (int m = 0; m < 2; m++)
        {
            if (genes[m].Count == 0)
            {
                genes[m] = At(m);
            }
        }
    }

    // main(): "if an alignment was annotated with multiple dummy genes, because it spans a long distance and thus multiple dummy genes, pick the dummy gene which encompasses the breakpoint".
    // As in Arriba the coordinate that is tested is the start on the forward strand for every alignment, and the gene of mate 1 is taken when no dummy gene contains it.
    private static void PickEncompassingDummyGene(ArribaFragment f, IReadOnlyList<int>[] genes, List<ArribaGene> allGenes)
    {
        for (int m = 0; m < genes.Length; m++)
        {
            if (genes[m].Count > 1 && allGenes[genes[m][0]].IsDummy)
            {
                ArribaAlignment a = f.Alignments[m];
                genes[m] = [Encompassing(genes[m], a.ForwardStrand ? a.Start : a.End)];
            }
        }

        if (f.IsSplitRead && genes[0][0] != genes[1][0] && allGenes[genes[0][0]].IsDummy && allGenes[genes[1][0]].IsDummy)
        {
            genes[0] = genes[1] = [Encompassing(genes[0].Concat(genes[1]), BreakpointOf(f, 1))];
        }

        int Encompassing(IEnumerable<int> dummyGenes, int position)
        {
            int encompassing = genes[0][0];
            foreach (int g in dummyGenes)
            {
                if (allGenes[g].Start <= position && allGenes[g].End >= position)
                {
                    encompassing = g;
                }
            }

            return encompassing;
        }
    }

    // ---------------------------------------------------------------------------------------------------------------
    // read_stats.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>Result of <see cref="EstimateArribaFragmentLength"/>, in single precision as in Arriba.</summary>
    /// <param name="MateGapMean">Mean of the bases between the mates, without introns; negative when the mates overlap.</param>
    /// <param name="MateGapStandardDeviation">Standard deviation of the mate gap.</param>
    /// <param name="ReadLengthMean">Mean read length.</param>
    public readonly record struct ArribaFragmentLength(float MateGapMean, float MateGapStandardDeviation, float ReadLengthMean)
    {
        /// <summary><c>max_mate_gap</c> of the stages: mean plus three standard deviations, not below 0.</summary>
        public int MaxMateGap => Math.Max(0, (int)(MateGapMean + 3 * MateGapStandardDeviation));
    }

    /// <summary>
    /// Arriba <c>estimate_fragment_length</c>: mean and standard deviation of the gap between the mates of split reads (spliced distance in the first gene of the forward mate), without outliers beyond three
    /// standard deviations, and the mean read length. Fragments that are discarded or single-end count for the read length only. At most 100 001 gaps are used.
    /// </summary>
    /// <param name="fragments">All fragments after <see cref="AnnotateArribaFragments"/>.</param>
    /// <param name="exonIndex">Exons of the run.</param>
    /// <returns><c>null</c> with fewer than 10 000 gaps; Arriba then uses <c>-F</c> (<see cref="DefaultArribaFragmentLength"/>) for <c>max_mate_gap</c> and the read length.</returns>
    /// <remarks>Arriba repeats the removal of outliers until none is left; its test whether the distribution is normal by then never holds because of an <c>||</c>, which is kept.</remarks>
    /// <exception cref="ArgumentException">A fragment is malformed, or the forward mate of a split read has no gene.</exception>
    public static ArribaFragmentLength? EstimateArribaFragmentLength(IReadOnlyList<ArribaFragment> fragments, ArribaExonIndex exonIndex)
    {
        CheckArribaFragments(fragments);
        ArgumentNullException.ThrowIfNull(exonIndex);
        var gaps = new List<int>();
        float readLengthMean = 0;
        uint readLengthCount = 0;
        foreach (ArribaFragment f in fragments)
        {
            int readLength = (f.Mate1.Sequence.Length + f.Mate2OrSplitRead.Sequence.Length) / 2; // integer division, as in Arriba
            readLengthMean += readLength;
            readLengthCount++;
            if (f.Filter != ArribaFilter.None || f.IsSingleEnd || !f.IsSplitRead)
            {
                continue;
            }

            (ArribaAlignment forward, ArribaAlignment reverse) = f.Mate1.ForwardStrand ? (f.Mate1, f.Mate2OrSplitRead) : (f.Mate2OrSplitRead, f.Mate1);
            if (forward.Genes.Count == 0)
            {
                throw new ArgumentException($"Fragment {f.Name} has no genes; run {nameof(AnnotateArribaFragments)} first.", nameof(fragments));
            }

            int distance = exonIndex.GetSplicedDistance(forward.Contig, forward.End, reverse.Start, forward.Genes[0]);
            if (forward.End > reverse.Start)
            {
                distance = -distance;
            }

            distance = Math.Max(Math.Max(distance, -forward.Sequence.Length), -reverse.Sequence.Length);
            gaps.Add(distance);
            if (gaps.Count > 100000)
            {
                break;
            }
        }

        if (gaps.Count < 10000)
        {
            return null;
        }

        readLengthMean /= readLengthCount;
        for (bool noMoreOutliers = false; ;)
        {
            float mean = 0;
            foreach (int gap in gaps)
            {
                mean += gap;
            }

            mean /= gaps.Count;
            float deviation = 0;
            foreach (int gap in gaps)
            {
                deviation += (gap - mean) * (gap - mean);
            }

            deviation = (float)Math.Sqrt(1.0 / (gaps.Count - 1) * deviation);
            int withinRange = gaps.Count(gap => gap > mean - deviation || gap < mean + deviation);
            if (1.0 * withinRange / gaps.Count < 0.683 || noMoreOutliers)
            {
                return new ArribaFragmentLength(mean, deviation, readLengthMean);
            }

            noMoreOutliers = gaps.RemoveAll(gap => gap < mean - (3 * deviation) || gap > mean + (3 * deviation)) == 0;
        }
    }

    // ---------------------------------------------------------------------------------------------------------------
    // fusions.cpp
    // ---------------------------------------------------------------------------------------------------------------

    // Key of `fusions_t`; the hash is that of the tuple in common.hpp.
    private readonly record struct ArribaFusionKey(int Gene1, int Gene2, int Contig1, int Contig2, int Breakpoint1, int Breakpoint2, BreakpointDirection Direction1, BreakpointDirection Direction2)
    {
        public ulong Hash
        {
            get
            {
                ulong hash = 0;
                foreach (long element in (ReadOnlySpan<long>)[Up(Direction2), Up(Direction1), Breakpoint2, Breakpoint1, (ushort)Contig2, (ushort)Contig1, (uint)Gene2, (uint)Gene1])
                {
                    hash = unchecked((ulong)element) ^ (hash << 4);
                }

                return hash;

                static long Up(BreakpointDirection direction) => direction == BreakpointDirection.Upstream ? 1 : 0;
            }
        }
    }

    // `fusion_t` while find_fusions collects its reads
    private sealed class ArribaFusionReads(ArribaGene gene1, ArribaGene gene2, ArribaFusionKey key)
    {
        public readonly ArribaGene Gene1 = gene1, Gene2 = gene2;
        public readonly ArribaFusionKey Key = key;
        public readonly List<ArribaFragment> SplitReadList1 = new(), SplitReadList2 = new(), DiscordantMateList = new();
        public int SplitReads1, SplitReads2, DiscordantMates, AnchorStart1, AnchorStart2;
        public bool Exonic1, Exonic2;
        public ArribaFilter Filter;

        // "expand the size of the anchor"; 0 = not set
        public void ExpandAnchors(int start1, int end1, int start2, int end2)
        {
            Expand(ref AnchorStart1, Key.Direction1, start1, end1);
            Expand(ref AnchorStart2, Key.Direction2, start2, end2);

            static void Expand(ref int anchor, BreakpointDirection direction, int start, int end)
            {
                if (direction == BreakpointDirection.Downstream)
                {
                    anchor = anchor == 0 ? start : Math.Min(anchor, start);
                }
                else
                {
                    anchor = anchor == 0 ? end : Math.Max(anchor, end);
                }
            }
        }
    }

    /// <summary>
    /// Arriba <c>find_fusions</c>: makes an event for every pair of genes and breakpoints that a fragment supports, with its reads, their numbers and anchors, assigns to every event that is not discarded the
    /// discordant mates that fit its breakpoints, and predicts for every event the transcribed strands (<c>predict_fusion_strands</c>), whether its breakpoints are at splice sites and which gene makes the
    /// 5' end (<c>predict_transcript_start</c>). An event has the filter of its reads when all of them are discarded.
    /// </summary>
    /// <param name="fragments">All fragments after the read-level filters, discarded ones included. The mates of discordant pairs that support an event are put in the order of their breakpoints.</param>
    /// <param name="exonIndex">Exons of the run.</param>
    /// <param name="maxMateGap"><c>max_mate_gap</c>: <see cref="ArribaFragmentLength.MaxMateGap"/> or, without an estimate, <see cref="DefaultArribaFragmentLength"/>.</param>
    /// <param name="subsamplingThreshold"><c>-U</c>: no more than this many reads of a kind are kept per event (1 to 32 767, default 300).</param>
    /// <returns>
    /// The events in the iteration order of Arriba's <c>fusions_t</c>, an <c>unordered_map</c>, as the C++ library of GCC gives it (builds with g++; other C++ libraries order it differently). The order decides
    /// ties in some of the following stages.
    /// </returns>
    /// <exception cref="ArgumentException">
    /// The fragments are not in ascending order of their names, a name occurs twice, a fragment is malformed or not annotated (<see cref="AnnotateArribaFragments"/>), or two genes have the same id.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxMateGap"/> is negative or <paramref name="subsamplingThreshold"/> is outside 1 to 32 767.</exception>
    public static IReadOnlyList<ArribaFusionEvent> FindArribaFusions(
        IReadOnlyList<ArribaFragment> fragments, ArribaExonIndex exonIndex, int maxMateGap, int subsamplingThreshold = DefaultArribaSubsamplingThreshold)
    {
        CheckArribaFragmentOrder(fragments);
        ArgumentNullException.ThrowIfNull(exonIndex);
        ArgumentOutOfRangeException.ThrowIfNegative(maxMateGap);
        ArgumentOutOfRangeException.ThrowIfLessThan(subsamplingThreshold, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(subsamplingThreshold, short.MaxValue);
        CheckAnnotated(fragments);

        var fusions = new List<ArribaFusionReads>();
        var fusionByKey = new Dictionary<ArribaFusionKey, ArribaFusionReads>();
        var matesByGenePair = new Dictionary<(int, int, BreakpointDirection, BreakpointDirection), List<(int Breakpoint1, int Breakpoint2, ArribaFragment Fragment)>>();
        foreach (ArribaFragment f in fragments)
        {
            // the two sides of the junction; the anchor of a split read is mate 1
            (int side1, int side2, int anchor1) = f.IsSplitRead ? (1, 2, 0) : (0, 1, 0);
            int breakpoint1 = BreakpointOf(f, side1), breakpoint2 = BreakpointOf(f, side2);
            bool swapped = f.Alignments[side1].Contig > f.Alignments[side2].Contig || (f.Alignments[side1].Contig == f.Alignments[side2].Contig && breakpoint1 > breakpoint2);
            int anchor2 = side2;
            if (swapped) // the breakpoint with the lower coordinate is always the first
            {
                (side1, side2, anchor1, anchor2, breakpoint1, breakpoint2) = (side2, side1, anchor2, anchor1, breakpoint2, breakpoint1);
            }

            ArribaAlignment a1 = f.Alignments[side1], a2 = f.Alignments[side2];
            BreakpointDirection direction1 = DirectionOf(f, side1), direction2 = DirectionOf(f, side2);
            int anchorStart1 = AnchorStartOf(f.Alignments[anchor1]), anchorStart2 = AnchorStartOf(f.Alignments[anchor2]);
            foreach (ArribaGene gene1 in a1.Genes)
            {
                foreach (ArribaGene gene2 in a2.Genes)
                {
                    var key = new ArribaFusionKey(gene1.Id, gene2.Id, a1.Contig, a2.Contig, breakpoint1, breakpoint2, direction1, direction2);
                    ref ArribaFusionReads? fusion = ref CollectionsMarshal.GetValueRefOrAddDefault(fusionByKey, key, out bool exists);
                    if (!exists)
                    {
                        fusion = new ArribaFusionReads(gene1, gene2, key);
                        fusions.Add(fusion);
                    }

                    fusion!.Exonic1 |= a1.IsExonic!.Value;
                    fusion.Exonic2 |= a2.IsExonic!.Value;
                    if (!exists || f.Filter == ArribaFilter.None || fusion.Filter == ArribaFilter.Duplicates)
                    {
                        fusion.Filter = f.Filter;
                    }

                    if (f.IsSplitRead)
                    {
                        List<ArribaFragment> list = swapped ? fusion.SplitReadList2 : fusion.SplitReadList1;
                        ref int splitReads = ref swapped ? ref fusion.SplitReads2 : ref fusion.SplitReads1;
                        if (splitReads >= subsamplingThreshold || (f.Filter != ArribaFilter.None && list.Count >= subsamplingThreshold))
                        {
                            continue;
                        }

                        list.Add(f);
                        if (f.Filter == ArribaFilter.None)
                        {
                            splitReads++;
                        }
                    }
                    else
                    {
                        ref var mates = ref CollectionsMarshal.GetValueRefOrAddDefault(matesByGenePair, (gene1.Id, gene2.Id, direction1, direction2), out _);
                        mates ??= new();
                        mates.Add((breakpoint1, breakpoint2, f));
                    }

                    fusion.ExpandAnchors(anchorStart1, anchorStart1, anchorStart2, anchorStart2);
                }
            }
        }

        var events = new ArribaFusionEvent[fusions.Count];
        int position = 0;
        foreach (int i in UnorderedMapOrder(fusions.ConvertAll(x => x.Key.Hash)))
        {
            ArribaFusionReads fusion = fusions[i];
            ArribaFusionKey key = fusion.Key;
            if (fusion.Filter == ArribaFilter.None && matesByGenePair.TryGetValue((key.Gene1, key.Gene2, key.Direction1, key.Direction2), out var mates))
            {
                AssignDiscordantMates(fusion, mates, maxMateGap, subsamplingThreshold);
            }

            events[position++] = CompleteFusion(fusion, exonIndex);
        }

        return events;

        static BreakpointDirection DirectionOf(ArribaFragment f, int side) =>
            f.Alignments[side].ForwardStrand == (f.IsSplitRead && side == 1) ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;

        static int AnchorStartOf(ArribaAlignment a) => a.ForwardStrand ? a.Start : a.End;
    }

    // Every alignment went through AnnotateArribaFragments (or has the same information), and an id stands for one gene.
    private static void CheckAnnotated(IReadOnlyList<ArribaFragment> fragments)
    {
        var geneById = new Dictionary<int, ArribaGene>();
        foreach (ArribaFragment f in fragments)
        {
            foreach (ArribaAlignment a in f.Alignments)
            {
                if (a.IsExonic is null)
                {
                    throw new ArgumentException($"Fragment {f.Name} is not annotated; run {nameof(AnnotateArribaFragments)} first.", nameof(fragments));
                }

                foreach (ArribaGene gene in a.Genes)
                {
                    if (gene is null || (!geneById.TryAdd(gene.Id, gene) && !ReferenceEquals(geneById[gene.Id], gene)))
                    {
                        throw new ArgumentException(gene is null ? $"Fragment {f.Name} has a gene that is null." : $"Two genes have the id {gene.Id}.", nameof(fragments));
                    }
                }
            }
        }
    }

    // find_fusions: "for each fusion, count the supporting discordant mates"
    private static void AssignDiscordantMates(
        ArribaFusionReads fusion, List<(int Breakpoint1, int Breakpoint2, ArribaFragment Fragment)> mates, int maxMateGap, int subsamplingThreshold)
    {
        ArribaFusionKey key = fusion.Key;
        ArribaGene gene1 = fusion.Gene1, gene2 = fusion.Gene2;

        // With split reads the breakpoint is known, and the mates must not run over it (by more than 2 bases).
        int overlap = fusion.SplitReadList1.Count + fusion.SplitReadList2.Count > 0 ? 2 : maxMateGap;
        bool intragenic = ArribaFusionEvent.LooksIntragenic(gene1, gene2, key.Breakpoint1, key.Breakpoint2);
        foreach ((int breakpoint1, int breakpoint2, ArribaFragment f) in mates)
        {
            bool before1 = key.Direction1 == BreakpointDirection.Downstream ? breakpoint1 <= key.Breakpoint1 + overlap : breakpoint1 >= key.Breakpoint1 - overlap;
            bool before2 = key.Direction2 == BreakpointDirection.Downstream ? breakpoint2 <= key.Breakpoint2 + overlap : breakpoint2 >= key.Breakpoint2 - overlap;
            bool matching = before1 && before2
                && ((!intragenic && !(breakpoint1 >= gene2.Start && breakpoint1 <= gene2.End) && !(breakpoint2 >= gene1.Start && breakpoint2 <= gene1.End))
                    || (Math.Abs(key.Breakpoint1 - breakpoint1) <= maxMateGap && Math.Abs(key.Breakpoint2 - breakpoint2) <= maxMateGap));
            if (!matching || (f.Filter != ArribaFilter.None && fusion.DiscordantMateList.Count >= subsamplingThreshold))
            {
                continue;
            }

            if (fusion.DiscordantMates >= subsamplingThreshold)
            {
                break;
            }

            fusion.DiscordantMateList.Add(f);
            if (f.Filter == ArribaFilter.None)
            {
                fusion.DiscordantMates++;
            }

            int mate1Breakpoint = BreakpointOf(f, 0), mate2Breakpoint = BreakpointOf(f, 1);
            if (f.Mate1.Contig > f.Mate2OrSplitRead.Contig || (f.Mate1.Contig == f.Mate2OrSplitRead.Contig && mate1Breakpoint > mate2Breakpoint))
            {
                f.SwapMates();
            }

            fusion.ExpandAnchors(f.Mate1.Start, f.Mate1.End, f.Mate2OrSplitRead.Start, f.Mate2OrSplitRead.End);
        }
    }

    // find_fusions, last loop: strands, splice sites, transcript start
    private static ArribaFusionEvent CompleteFusion(ArribaFusionReads fusion, ArribaExonIndex exonIndex)
    {
        (ArribaGene gene1, ArribaGene gene2, ArribaFusionKey key) = (fusion.Gene1, fusion.Gene2, fusion.Key);
        bool? strand1 = PredictFusionStrand1(fusion);
        bool? strand2 = strand1 is { } s ? ComplementIf(s, key.Direction1 == key.Direction2) : null;
        bool hasSplitReads = fusion.SplitReadList1.Count + fusion.SplitReadList2.Count > 0;
        bool spliced1 = hasSplitReads && fusion.Exonic1 && gene1.ForwardStrand == strand1 && exonIndex.IsBreakpointSpliced(gene1, key.Direction1, key.Breakpoint1);
        bool spliced2 = hasSplitReads && fusion.Exonic2 && gene2.ForwardStrand == strand2 && exonIndex.IsBreakpointSpliced(gene2, key.Direction2, key.Breakpoint2);
        bool? startsInGene1 = PredictTranscriptStart(fusion, strand1, strand2, spliced1, spliced2);
        if (startsInGene1 is not null && strand1 is null)
        {
            // "predict strands from gene orientations, if they could not be predicted from splice patterns"
            strand1 = startsInGene1.Value ? gene1.ForwardStrand : ComplementIf(gene2.ForwardStrand, key.Direction1 == key.Direction2);
            strand2 = ComplementIf(strand1.Value, key.Direction1 == key.Direction2);
        }

        var result = new ArribaFusionEvent
        {
            Gene1 = gene1, Gene2 = gene2, Contig1 = key.Contig1, Contig2 = key.Contig2, Breakpoint1 = key.Breakpoint1, Breakpoint2 = key.Breakpoint2, Direction1 = key.Direction1, Direction2 = key.Direction2,
            SplitReads1 = fusion.SplitReads1, SplitReads2 = fusion.SplitReads2, DiscordantMates = fusion.DiscordantMates, Spliced1 = spliced1, Spliced2 = spliced2, Exonic1 = fusion.Exonic1, Exonic2 = fusion.Exonic2,
            AnchorStart1 = fusion.AnchorStart1, AnchorStart2 = fusion.AnchorStart2, Filter = fusion.Filter, TranscriptStartsInGene1 = startsInGene1 ?? true, TranscriptStartAmbiguous = startsInGene1 is null,
            PredictedStrand1Forward = strand1 ?? true, PredictedStrand2Forward = strand2 ?? true, PredictedStrandsAmbiguous = strand1 is null
        };
        result.SplitReadList1.AddRange(fusion.SplitReadList1);
        result.SplitReadList2.AddRange(fusion.SplitReadList2);
        result.DiscordantMateList.AddRange(fusion.DiscordantMateList);
        return result;
    }

    // `predict_fusion_strands`: majority of the reads for the strand of breakpoint 1 (true = forward); null when it is a tie
    private static bool? PredictFusionStrand1(ArribaFusionReads fusion)
    {
        ArribaFusionKey key = fusion.Key;
        int forward = 0, reverse = 0;
        fusion.SplitReadList1.ForEach(f => Count(f.Mate2OrSplitRead.PredictedStrandForward));
        fusion.SplitReadList2.ForEach(f => Count(f.Supplementary.PredictedStrandForward));
        foreach (ArribaFragment f in fusion.DiscordantMateList)
        {
            ArribaAlignment mate1 = f.Mate1, mate2 = f.Mate2OrSplitRead;
            if (mate1.PredictedStrandForward is null || f.Filter == ArribaFilter.Hairpin) // hairpins are usually ambiguous
            {
                continue;
            }

            // which mate supports breakpoint 1?
            if (mate1.Contig != key.Contig1 || mate1.ForwardStrand != (key.Direction1 == BreakpointDirection.Downstream))
            {
                mate1 = mate2;
            }
            else if (mate1.ForwardStrand == mate2.ForwardStrand)
            {
                // same contig, same direction: the nearer one
                bool downstream = key.Direction1 == BreakpointDirection.Downstream;
                int end1 = downstream ? mate1.End : mate1.Start, end2 = downstream ? mate2.End : mate2.Start;
                int distance1 = Math.Abs(key.Breakpoint1 - end1) + Math.Abs(key.Breakpoint2 - end2);
                int distance2 = Math.Abs(key.Breakpoint2 - end1) + Math.Abs(key.Breakpoint1 - end2);
                if (distance1 == distance2)
                {
                    continue;
                }

                mate1 = distance2 < distance1 ? mate2 : mate1;
            }

            Count(mate1.PredictedStrandForward);
        }

        return forward == reverse ? null : forward > reverse;

        void Count(bool? strand)
        {
            forward += strand == true ? 1 : 0;
            reverse += strand == false ? 1 : 0;
        }
    }

    // `predict_transcript_start`: does the transcript start in gene 1? null = ambiguous
    private static bool? PredictTranscriptStart(ArribaFusionReads fusion, bool? strand1, bool? strand2, bool spliced1, bool spliced2)
    {
        (ArribaGene gene1, ArribaGene gene2, ArribaFusionKey key) = (fusion.Gene1, fusion.Gene2, fusion.Key);

        // A gene (or strand) is the 5' part when the junction is at its downstream end: forward and direction downstream, or reverse and direction upstream.
        static bool IsFivePrime(bool forward, BreakpointDirection direction) => forward == (direction == BreakpointDirection.Downstream);
        bool gene1IsFivePrime = IsFivePrime(gene1.ForwardStrand, key.Direction1), gene2IsFivePrime = IsFivePrime(gene2.ForwardStrand, key.Direction2);

        if (spliced1 || (!gene1.IsDummy && strand1 == gene1.ForwardStrand))
        {
            return gene1IsFivePrime;
        }

        if (spliced2 || (!gene2.IsDummy && strand2 == gene2.ForwardStrand))
        {
            return !gene2IsFivePrime;
        }

        if (strand1 is not null) // both strands are opposite to the genes
        {
            bool strand1IsFivePrime = IsFivePrime(strand1.Value, key.Direction1);
            return strand1IsFivePrime != IsFivePrime(strand2!.Value, key.Direction2) ? strand1IsFivePrime : null;
        }

        // strands unknown: an educated guess from the genes, where an exonic breakpoint has priority
        if (fusion.Exonic1 != fusion.Exonic2)
        {
            if (fusion.Exonic1 ? gene1IsFivePrime : gene2IsFivePrime)
            {
                return fusion.Exonic1;
            }

            // no split reads: the breakpoint is not exact and could be spliced. Arriba answers gene 1 in both cases.
            return fusion.SplitReads1 + fusion.SplitReads2 == 0
                && ArribaFusionEvent.LooksLikeReadThrough(key.Contig1, key.Contig2, key.Breakpoint1, key.Breakpoint2, key.Direction1, key.Direction2) ? true : null;
        }

        if (!fusion.Exonic1)
        {
            return null;
        }

        // C++: `!is_dummy && FORWARD && DOWNSTREAM || REVERSE && UPSTREAM`; dummy genes are on the forward strand
        if (!gene1.IsDummy && gene1IsFivePrime)
        {
            return true;
        }

        return !gene2.IsDummy && gene2IsFivePrime ? false : null;
    }

    // Numbers of buckets that a std::unordered_map of the C++ library of GCC takes one after another when elements are inserted one by one (_Prime_rehash_policy; printed by a compiled program, g++ 13.3).
    private static ReadOnlySpan<int> UnorderedMapBuckets =>
    [
        13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229, 172933, 351061, 712697, 1447153, 2938679, 5967347, 12117689, 24607243, 49969847, 101473717, 206062531, 418451333, 849749479,
        1725587117
    ];

    /// <summary>
    /// The iteration order of a <c>std::unordered_map</c> of the C++ library of GCC after inserting elements with these hashes one by one: indices of the elements. All elements are in one list; a new element
    /// goes to the front of its bucket, or to the front of the list when its bucket is empty; more elements than buckets lead to a larger table that is filled in the order of the list (<c>bits/hashtable.h</c>:
    /// <c>_M_insert_bucket_begin</c>, <c>_M_rehash_aux</c>).
    /// </summary>
    internal static int[] UnorderedMapOrder(IReadOnlyList<ulong> hashes)
    {
        const int end = -1, empty = -2, beforeBegin = -1; // links and the element before the first one of a bucket
        var next = new int[hashes.Count];
        int first = end, size = 0;
        int[] before = [];
        for (int element = 0; element < next.Length; element++)
        {
            if (element + 1 > before.Length)
            {
                before = new int[UnorderedMapBuckets[size++]];
                Array.Fill(before, empty);
                int moved = first, lastBucket = 0;
                first = end;
                while (moved != end)
                {
                    int following = next[moved], bucket = (int)(hashes[moved] % (ulong)before.Length);
                    if (before[bucket] == empty)
                    {
                        next[moved] = first;
                        first = moved;
                        before[bucket] = beforeBegin;
                        if (next[moved] != end)
                        {
                            before[lastBucket] = moved;
                        }

                        lastBucket = bucket;
                    }
                    else
                    {
                        InsertAfter(before[bucket], moved);
                    }

                    moved = following;
                }
            }

            int target = (int)(hashes[element] % (ulong)before.Length);
            if (before[target] != empty)
            {
                InsertAfter(before[target], element);
                continue;
            }

            next[element] = first;
            first = element;
            if (next[element] != end)
            {
                before[(int)(hashes[next[element]] % (ulong)before.Length)] = element;
            }

            before[target] = beforeBegin;
        }

        var order = new int[next.Length];
        for (int i = 0, element = first; element != end; element = next[element])
        {
            order[i++] = element;
        }

        return order;

        void InsertAfter(int predecessor, int element)
        {
            ref int link = ref predecessor == beforeBegin ? ref first : ref next[predecessor];
            next[element] = link;
            link = element;
        }
    }

    #endregion
}
