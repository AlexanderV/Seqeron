namespace Seqeron.Genomics.Chromosome;

// MUMmer 4 nucmer anchor extension (postnuc) and delta-filter, ported from mummer4/mummer master:
//   include/mummer/postnuc.hh, src/tigr/postnuc.cc   (extendClusters, extendBackward, extendForward,
//                                                      getForwardTargetCluster, getReverseTargetAlignment,
//                                                      isShadowedCluster, parseDelta, printDeltaAlignments)
//   include/mummer/sw_align.hh, src/tigr/sw_align.cc, include/mummer/sw_alignscore.hh  (anti-diagonal affine-gap
//                                                      aligner with break-length trimming, nucleotide matrix)
//   include/mummer/nucmer.hpp (Options, FileAligner::thread_align_file / append_cluster)
//   src/tigr/delta-filter.cc, src/tigr/delta.cc, include/mummer/delta.hh (DeltaGraph_t::flag*)
// Marçais et al. 2018, PLoS Comput Biol 14:e1005944; Delcher et al. 2002, NAR 30:2478.
public static partial class GenomeAssemblyAnalyzer
{
    #region Public records

    /// <summary>
    /// A nucmer alignment record (one alignment of a MUMmer <c>.delta</c> file): 1-based inclusive coordinates;
    /// <c>QueryStart &gt; QueryEnd</c> for a reverse-complement alignment (delta convention).
    /// </summary>
    /// <param name="Reference">Reference record id.</param>
    /// <param name="Query">Query record id.</param>
    /// <param name="ReferenceLength">Reference record length (delta record header).</param>
    /// <param name="QueryLength">Query record length.</param>
    /// <param name="ReferenceStart">First reference base (<c>sR</c>).</param>
    /// <param name="ReferenceEnd">Last reference base (<c>eR</c>).</param>
    /// <param name="QueryStart">Query base aligned to <c>ReferenceStart</c> (<c>sQ</c>, forward-strand coordinate).</param>
    /// <param name="QueryEnd">Query base aligned to <c>ReferenceEnd</c> (<c>eQ</c>).</param>
    /// <param name="Errors">Mismatches + indel positions (delta header column 5, <c>idyc</c>).</param>
    /// <param name="SimilarityErrors">Substitutions scoring below 1 in the nucleotide matrix plus indels (<c>simc</c>).</param>
    /// <param name="NonAlphas">Non-alphabetic characters met in the alignment (<c>stpc</c>).</param>
    /// <param name="Delta">Delta-encoded indel positions (without the terminating 0): +k = insertion in the reference
    /// (extra reference base) after k-1 aligned bases, -k = deletion (extra query base).</param>
    public sealed record NucmerAlignment(
        string Reference, string Query, int ReferenceLength, int QueryLength,
        int ReferenceStart, int ReferenceEnd, int QueryStart, int QueryEnd,
        int Errors, int SimilarityErrors, int NonAlphas, IReadOnlyList<int> Delta)
    {
        /// <summary>Reverse-complement alignment (delta coordinates <c>sQ &gt; eQ</c>).</summary>
        public bool IsReverse => QueryStart > QueryEnd;

        /// <summary>
        /// Alignment length of delta-filter / show-coords: |eR − sR| + 1 plus the number of negative deltas
        /// (<c>DeltaAlignment_t::read</c> <c>total</c>).
        /// </summary>
        public int AlignmentLength => Math.Abs(ReferenceEnd - ReferenceStart) + 1 + Delta.Count(d => d < 0);

        /// <summary>Percent identity (<c>idy</c> = (total − Errors) / total · 100, float arithmetic as MUMmer).</summary>
        public double Identity
        {
            get
            {
                float t = AlignmentLength;
                return (float)((t - Errors) / t * 100.0);
            }
        }

        /// <summary>Percent similarity ((total − SimilarityErrors) / total · 100).</summary>
        public double Similarity
        {
            get
            {
                float t = AlignmentLength;
                return (float)((t - SimilarityErrors) / t * 100.0);
            }
        }
    }

    /// <summary>nucmer options (defaults of <c>nucmer_cmdline.yaggo</c> / <c>nucmer.hpp</c> <c>Options</c>).</summary>
    public sealed record NucmerOptions
    {
        /// <summary><c>-l</c> minimum exact match length (20).</summary>
        public int MinMatch { get; init; } = 20;
        /// <summary><c>-c</c> minimum cluster length (65).</summary>
        public int MinCluster { get; init; } = 65;
        /// <summary><c>-g</c> maximum gap between adjacent matches of a cluster (90).</summary>
        public int MaxGap { get; init; } = 90;
        /// <summary><c>-d</c> diagonal factor (0.12).</summary>
        public double DiagonalFactor { get; init; } = 0.12;
        /// <summary><c>-D</c> diagonal difference (5).</summary>
        public int DiagonalDifference { get; init; } = 5;
        /// <summary><c>-b</c> break length of the alignment extension (200; 1..10000).</summary>
        public int BreakLength { get; init; } = 200;
        /// <summary><c>--banded</c>: hard banding of the DP matrix (banding = 1).</summary>
        public bool Banded { get; init; }
        /// <summary>false = <c>--noextend</c>: only connect the matches inside each cluster.</summary>
        public bool Extend { get; init; } = true;
        /// <summary>false = <c>--nooptimize</c>: an extension reaching a sequence end stops at that end.</summary>
        public bool Optimize { get; init; } = true;
        /// <summary>false = <c>--nosimplify</c>: keep alignments shadowed by earlier alignments.</summary>
        public bool Simplify { get; init; } = true;
        /// <summary><c>-L</c> minimum alignment length after clustering and extension (0).</summary>
        public int MinAlignment { get; init; }
        /// <summary><c>--mum</c>: anchors unique in both sequences instead of unique in the reference (<c>--mumreference</c>).</summary>
        public bool UniqueInBoth { get; init; }
        /// <summary><c>-f</c> / <c>--forward</c>: use only the forward strand of the query sequences (no reverse-complement anchors). Conflicts with <see cref="ReverseOnly"/>.</summary>
        public bool ForwardOnly { get; init; }
        /// <summary><c>-r</c> / <c>--reverse</c>: use only the reverse complement of the query sequences. Conflicts with <see cref="ForwardOnly"/>.</summary>
        public bool ReverseOnly { get; init; }
    }

    /// <summary><c>delta-filter</c> options (<c>-i -l -u -q -r -g -m -1 -o -e</c>).</summary>
    public sealed record DeltaFilterOptions
    {
        /// <summary><c>-i</c> minimum alignment identity, percent [0, 100] (0 = off).</summary>
        public double MinIdentity { get; init; }
        /// <summary><c>-l</c> minimum alignment length (reference and query span) (0 = off).</summary>
        public int MinLength { get; init; }
        /// <summary><c>-u</c> minimum uniqueness: percent of the alignment on reference AND query bases covered once [0, 100].</summary>
        public double MinUnique { get; init; }
        /// <summary><c>-q</c> query-based LIS: best hit of every query position (reference overlaps allowed).</summary>
        public bool QueryLis { get; init; }
        /// <summary><c>-r</c> reference-based LIS: best hit of every reference position (query overlaps allowed).</summary>
        public bool ReferenceLis { get; init; }
        /// <summary><c>-g</c> global LIS: mutually consistent alignments, no rearrangements.</summary>
        public bool GlobalLis { get; init; }
        /// <summary><c>-m</c> many-to-many: union of <c>-r</c> and <c>-q</c>.</summary>
        public bool ManyToMany { get; init; }
        /// <summary><c>-1</c> one-to-one: intersection of <c>-r</c> and <c>-q</c>.</summary>
        public bool OneToOne { get; init; }
        /// <summary><c>-o</c> maximum overlap of <c>-r</c>/<c>-q</c> as percent of alignment length [0, 100] (100).</summary>
        public double MaxOverlap { get; init; } = 100.0;
        /// <summary><c>-e</c> epsilon: keep repeat alignments within this percent of the best (negative = pick one).</summary>
        public double Epsilon { get; init; } = -1.0;
    }

    #endregion

    #region nucmer extension (public API)

    /// <summary>
    /// nucmer alignment: MUM anchors → mgaps clusters (<see cref="FindSyntenicBlocks"/> model) → postnuc
    /// extension producing delta alignments with real identity / similarity counts.
    /// </summary>
    /// <remarks>
    /// <para>Per query record, the clusters of every reference record (forward strand clusters first, then reverse
    /// strand) are sorted by their first reference start and extended as <c>merge_syntenys::extendClusters</c>:
    /// consecutive matches of a cluster are joined by the anti-diagonal affine-gap aligner of <c>sw_align</c>
    /// (match +3, mismatch −7, gap open −10, gap extend −7, break length <see cref="NucmerOptions.BreakLength"/>);
    /// each cluster end is extended towards the closest/best following (preceding) cluster or, if none, as far as
    /// the score allows (optionally to the sequence end); alignments reaching the neighbouring cluster are fused;
    /// shadowed clusters are dropped; finally the mismatch / similarity / non-alpha counts are derived from the
    /// delta encoding (<c>parseDelta</c>). The anti-diagonal engine is a literal port: it is the heuristic of
    /// MUMmer (hopeless nodes are trimmed), not a full Smith–Waterman, so alignments equal those of nucmer.</para>
    /// <para>Differences from the nucmer binary (documented): non-ACGT symbols never seed anchors (as in
    /// <see cref="FindSyntenicBlocks"/>; nucmer 4 replaces reference <c>N</c> by random bases), <c>--maxmatch</c>
    /// anchors are not offered (<c>-f</c>/<c>-r</c> are <see cref="NucmerOptions.ForwardOnly"/>/<see cref="NucmerOptions.ReverseOnly"/>), alignment length is capped like
    /// MUMmer by 10000 per extension step.</para>
    /// </remarks>
    public static IReadOnlyList<NucmerAlignment> NucmerAlign(
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> assembly,
        NucmerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var o = options ?? new NucmerOptions();
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.MinCluster);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.MinMatch);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MaxGap);
        ArgumentOutOfRangeException.ThrowIfNegative(o.DiagonalDifference);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MinAlignment);
        if (!(o.DiagonalFactor >= 0))
            throw new ArgumentOutOfRangeException(nameof(options), o.DiagonalFactor, "DiagonalFactor must be non-negative.");
        if (o.ForwardOnly && o.ReverseOnly)
            throw new ArgumentException("ForwardOnly and ReverseOnly conflict (nucmer: -r conflicts with -f).", nameof(options));
        if (o.BreakLength < 1 || o.BreakLength > SwAligner.MaxAlignmentLength)
            throw new ArgumentOutOfRangeException(nameof(options), o.BreakLength, "BreakLength must be 1..10000.");

        var refList = reference.ToList();
        var queryList = assembly.ToList();
        var queries = queryList.Select(q => (q.Id, Forward: NormalizeForMatching(q.Sequence, '$'))).ToList();
        var uniqueness = o.UniqueInBoth ? global::SuffixTree.MumUniqueness.Both : global::SuffixTree.MumUniqueness.Reference;
        var (refIds, clusters) = FindNucmerClusters(refList, queries, o.MinCluster, o.MinMatch, o.MaxGap,
            o.DiagonalFactor, o.DiagonalDifference, uniqueness, o.ForwardOnly, o.ReverseOnly);

        var refSeqs = refList.Select(r => PostnucSeq.From(r.Sequence)).ToList();
        var result = new List<NucmerAlignment>();
        var merger = new PostnucMerger(o);
        for (int q = 0; q < queryList.Count; q++)
        {
            var qSeq = PostnucSeq.From(queryList[q].Sequence);
            var qRev = qSeq.ReverseComplement();
            // Syntenys: reference records in order of first cluster, clusters in mgaps order (forward, then reverse).
            foreach (var group in clusters.Where(c => c.Query == q).GroupBy(c => c.Record))
            {
                var pcs = group.Select(c => new PostnucCluster(c.Inverted,
                    c.Matches.Select(m => new PostnucMatch(m.Start1 + 1, m.Start2 + 1, m.Len)).ToList())).ToList();
                var refSeq = refSeqs[group.Key];
                var alignments = merger.ExtendClusters(pcs, refSeq, qSeq, qRev);
                foreach (var a in alignments)
                {
                    if (Math.Abs(a.EA - a.SA) + 1 < o.MinAlignment && Math.Abs(a.EB - a.SB) + 1 < o.MinAlignment)
                        continue;
                    bool fwd = a.DirB > 0;
                    int sB = (int)(fwd ? a.SB : qSeq.Length - a.SB + 1);
                    int eB = (int)(fwd ? a.EB : qSeq.Length - a.EB + 1);
                    result.Add(new NucmerAlignment(refIds[group.Key], queryList[q].Id, refSeq.Length, qSeq.Length,
                        (int)a.SA, (int)a.EA, sB, eB, (int)a.Errors, (int)a.SimErrors, (int)a.NonAlphas,
                        a.Delta.Select(d => (int)d).ToArray()));
                }
            }
        }
        return result;
    }

    #endregion

    #region postnuc port

    private readonly record struct PostnucMatch(long SA, long SB, long Len);

    private sealed class PostnucCluster
    {
        public readonly sbyte DirB;
        public readonly List<PostnucMatch> Matches;
        public bool WasFused;
        public PostnucCluster(bool inverted, List<PostnucMatch> matches)
        {
            DirB = inverted ? (sbyte)-1 : (sbyte)1;
            Matches = matches;
        }
    }

    private sealed class PostnucAlignment
    {
        public sbyte DirB;
        public long SA, SB, EA, EB;
        public List<long> Delta = new();
        public long DeltaApos, Errors, SimErrors, NonAlphas;
    }

    /// <summary>1-based sequence (index 0 and Length+1 are '\0'), lower-case letters as nucmer reads them.</summary>
    private sealed class PostnucSeq
    {
        public readonly char[] C;
        public int Length => C.Length - 2;
        private PostnucSeq(char[] c) => C = c;

        public static PostnucSeq From(string? s)
        {
            s ??= string.Empty;
            var c = new char[s.Length + 2];
            for (int i = 0; i < s.Length; i++)
            {
                char ch = s[i];
                c[i + 1] = ch is >= 'A' and <= 'Z' ? (char)(ch | 0x20) : ch;
            }
            return new PostnucSeq(c);
        }

        /// <summary><c>Reverse_Complement</c> of tigrinc.cc (IUPAC complement, other symbols lower-cased).</summary>
        public PostnucSeq ReverseComplement()
        {
            int n = Length;
            var r = new char[n + 2];
            for (int i = 1; i <= n; i++)
                r[i] = Complement(C[n - i + 1]);
            return new PostnucSeq(r);
        }

        private static char Complement(char ch) => IupacComplementLower(ch);
    }

    private sealed class PostnucMerger
    {
        private readonly bool _extend, _toSeqEnd, _shadows;
        private readonly SwAligner _aligner;

        public PostnucMerger(NucmerOptions o)
        {
            _extend = o.Extend;
            _toSeqEnd = !o.Optimize;
            _shadows = !o.Simplify;
            _aligner = new SwAligner(o.BreakLength, o.Banded ? 1 : 0);
        }

        /// <summary><c>merge_syntenys::extendClusters</c> (DO_DELTA = true).</summary>
        public List<PostnucAlignment> ExtendClusters(List<PostnucCluster> clusters, PostnucSeq aSeq, PostnucSeq bSeq, PostnucSeq bRev)
        {
            var alignments = new List<PostnucAlignment>();
            long aLen = aSeq.Length;
            long bLen = bSeq.Length;
            // std::sort by first sA (stable here; the C++ sort is unstable for equal keys).
            var sorted = clusters.Select((c, i) => (c, i)).OrderBy(t => t.c.Matches[0].SA).ThenBy(t => t.i).Select(t => t.c).ToList();
            clusters.Clear();
            clusters.AddRange(sorted);

            bool targetReached = false;
            char[] a = aSeq.C;
            long m_o;
            long targetA, targetB;
            int currAp = 0; // alignments.begin()
            int targetCp = clusters.Count;
            int prevCp = 0, currCp = 0;

            while (currCp < clusters.Count)
            {
                var cur = clusters[currCp];
                if (_extend && !targetReached
                    && (cur.WasFused || (!_shadows && IsShadowedCluster(cur, alignments, currAp))))
                {
                    cur.WasFused = true;
                    currCp = ++prevCp;
                    continue;
                }

                char[] b = cur.DirB == 1 ? bSeq.C : bRev.C;

                for (int mp = 0; mp < cur.Matches.Count; mp++)
                {
                    var m = cur.Matches[mp];
                    if (targetReached)
                    {
                        var ca = alignments[currAp];
                        if (ca.EA != m.SA || ca.EB != m.SB)
                        {
                            if (mp >= cur.Matches.Count - 1)
                                throw new InvalidOperationException("nucmer: target match does not exist.");
                            continue;
                        }
                        ca.EA += m.Len - 1;
                        ca.EB += m.Len - 1;
                    }
                    else
                    {
                        alignments.Add(new PostnucAlignment
                        {
                            DirB = cur.DirB, SA = m.SA, SB = m.SB, EA = m.SA + m.Len - 1, EB = m.SB + m.Len - 1,
                        });
                        currAp = alignments.Count - 1;

                        if (_extend || mp != 0)
                        {
                            int targetAp = GetReverseTargetAlignment(alignments, currAp);
                            if (ExtendBackward(alignments, currAp, targetAp, a, b))
                                currAp = targetAp;
                        }
                    }

                    m_o = SwAligner.ForwardAlign;
                    if (mp < cur.Matches.Count - 1)
                    {
                        targetA = cur.Matches[mp + 1].SA;
                        targetB = cur.Matches[mp + 1].SB;
                        targetReached = ExtendForward(alignments[currAp], a, targetA, b, targetB, (uint)m_o);
                    }
                    else if (_extend)
                    {
                        targetA = aLen;
                        targetB = bLen;
                        targetCp = GetForwardTargetCluster(clusters, currCp, ref targetA, ref targetB);
                        if (targetCp == clusters.Count)
                        {
                            m_o |= SwAligner.OptimalBit;
                            if (_toSeqEnd)
                                m_o |= SwAligner.SeqEndBit;
                        }
                        targetReached = ExtendForward(alignments[currAp], a, targetA, b, targetB, (uint)m_o);
                    }
                }

                if (targetCp == clusters.Count)
                    targetReached = false;

                cur.WasFused = true;
                if (!targetReached)
                    currCp = ++prevCp;
                else
                    currCp = targetCp;
            }

            ParseDelta(alignments, aSeq, bSeq, bRev);
            return alignments;
        }

        /// <summary><c>isShadowedCluster</c>: scans alignments Ap, Ap-1, … 1 (the C++ loop never visits index 0).</summary>
        private static bool IsShadowedCluster(PostnucCluster cc, List<PostnucAlignment> alignments, int ap)
        {
            long sA = cc.Matches[0].SA;
            long eA = cc.Matches[^1].SA + cc.Matches[^1].Len - 1;
            long sB = cc.Matches[0].SB;
            long eB = cc.Matches[^1].SB + cc.Matches[^1].Len - 1;
            if (alignments.Count > 0)
            {
                for (int i = ap; i != 0; i--)
                {
                    var al = alignments[i];
                    if (al.DirB == cc.DirB && al.EA >= eA && al.EB >= eB && al.SA <= sA && al.SB <= sB)
                        return true;
                }
            }
            return false;
        }

        private bool ExtendBackward(List<PostnucAlignment> alignments, int currAp, int targetAp, char[] a, char[] b)
        {
            bool targetReached;
            bool overflow = false, dbl = false;
            uint m_o = SwAligner.BackwardSearch;
            long targetA, targetB;
            var cur = alignments[currAp];

            if (targetAp != alignments.Count)
            {
                targetA = alignments[targetAp].EA;
                targetB = alignments[targetAp].EB;
            }
            else
            {
                targetA = 1;
                targetB = 1;
                m_o |= SwAligner.OptimalBit;
            }

            if (cur.SA - targetA + 1 > SwAligner.MaxAlignmentLength)
            {
                targetA = cur.SA - SwAligner.MaxAlignmentLength + 1;
                overflow = true;
                m_o |= SwAligner.OptimalBit;
            }
            if (cur.SB - targetB + 1 > SwAligner.MaxAlignmentLength)
            {
                targetB = cur.SB - SwAligner.MaxAlignmentLength + 1;
                if (overflow)
                    dbl = true;
                else
                    overflow = true;
                m_o |= SwAligner.OptimalBit;
            }

            if (_toSeqEnd && !dbl)
                m_o |= SwAligner.SeqEndBit;

            targetReached = _aligner.Engine(a, cur.SA, ref targetA, b, cur.SB, ref targetB, null, m_o);

            if (overflow || targetAp == alignments.Count)
                targetReached = false;

            if (targetReached)
            {
                ExtendForward(alignments[targetAp], a, cur.SA, b, cur.SB, SwAligner.ForcedForwardAlign);
                alignments[targetAp].EA = cur.EA;
                alignments[targetAp].EB = cur.EB;
                alignments.RemoveAt(alignments.Count - 1);
            }
            else
            {
                long endA = cur.SA, endB = cur.SB;
                _aligner.Engine(a, targetA, ref endA, b, targetB, ref endB, cur.Delta, SwAligner.ForcedForwardAlign);
                cur.SA = targetA;
                cur.SB = targetB;
                foreach (long d in cur.Delta)
                    cur.DeltaApos += d > 0 ? d : Math.Abs(d) - 1;
            }
            return targetReached;
        }

        private bool ExtendForward(PostnucAlignment cur, char[] a, long targetA, char[] b, long targetB, uint m_o)
        {
            bool overflow = false, dbl = false;
            int di = cur.Delta.Count;

            long valA = targetA - cur.EA + 1;
            long valB = targetB - cur.EB + 1;

            if (valA > SwAligner.MaxAlignmentLength)
            {
                targetA = cur.EA + SwAligner.MaxAlignmentLength - 1;
                overflow = true;
                m_o |= SwAligner.OptimalBit;
            }
            if (valB > SwAligner.MaxAlignmentLength)
            {
                targetB = cur.EB + SwAligner.MaxAlignmentLength - 1;
                if (overflow)
                    dbl = true;
                else
                    overflow = true;
                m_o |= SwAligner.OptimalBit;
            }

            if (dbl)
                m_o &= ~SwAligner.SeqEndBit;

            bool targetReached = _aligner.Engine(a, cur.EA, ref targetA, b, cur.EB, ref targetB, cur.Delta, m_o);

            if (targetReached && overflow)
                targetReached = false;

            if (di < cur.Delta.Count)
            {
                valA = (cur.EA - cur.SA + 1) - cur.DeltaApos - 1;
                cur.Delta[di] += cur.Delta[di] > 0 ? valA : -valA;
                if (cur.Delta[di] == 0 || valA < 0)
                    throw new InvalidOperationException($"nucmer: failed to merge alignments at position {cur.EA}.");
                for (int k = di; k < cur.Delta.Count; k++)
                    cur.DeltaApos += cur.Delta[k] > 0 ? cur.Delta[k] : Math.Abs(cur.Delta[k]) - 1;
            }

            cur.EA = targetA;
            cur.EB = targetB;
            return targetReached;
        }

        /// <summary><c>getForwardTargetCluster</c>; returns clusters.Count (= end()) when none; updates the targets.</summary>
        private int GetForwardTargetCluster(List<PostnucCluster> clusters, int currCp, ref long targetA, ref long targetB)
        {
            var cc = clusters[currCp];
            long sA = cc.Matches[^1].SA + cc.Matches[^1].Len - 1;
            long sB = cc.Matches[^1].SB + cc.Matches[^1].Len - 1;
            long dist = Math.Min(targetA - sA, targetB - sB);
            int cp = clusters.Count;

            for (int cip = currCp + 1; cip < clusters.Count; cip++)
            {
                var ci = clusters[cip];
                if (cc.DirB != ci.DirB)
                    continue;
                long eA = ci.Matches[0].SA;
                long eB = ci.Matches[0].SB;

                if ((eA < sA || eB < sB) && ci.Matches[^1].SA >= sA && ci.Matches[^1].SB >= sB)
                {
                    for (int mip = 0; mip < ci.Matches.Count && (eA < sA || eB < sB); mip++)
                    {
                        eA = ci.Matches[mip].SA;
                        eB = ci.Matches[mip].SB;
                    }
                }

                if (eA >= sA && eB >= sB)
                {
                    long greater, lesser;
                    if (eA - sA > eB - sB)
                    {
                        greater = eA - sA;
                        lesser = eB - sB;
                    }
                    else
                    {
                        lesser = eA - sA;
                        greater = eB - sB;
                    }

                    if (greater < _aligner.BreakLength || lesser * SwAligner.GoodScore + (greater - lesser) * SwAligner.ContGapScore >= 0)
                    {
                        cp = cip;
                        targetA = eA;
                        targetB = eB;
                        break;
                    }
                    else if ((greater << 1) - lesser < dist)
                    {
                        cp = cip;
                        targetA = eA;
                        targetB = eB;
                        dist = (greater << 1) - lesser;
                    }
                }
            }
            return cp;
        }

        /// <summary><c>getReverseTargetAlignment</c>; returns alignments.Count (= end()) when none.</summary>
        private int GetReverseTargetAlignment(List<PostnucAlignment> alignments, int currAp)
        {
            var cur = alignments[currAp];
            long sA = cur.SA, sB = cur.SB;
            long dist = Math.Min(sA, sB);
            int ap = alignments.Count;

            for (int aip = currAp - 1; aip >= 0; aip--)
            {
                var al = alignments[aip];
                if (cur.DirB != al.DirB)
                    continue;
                long eA = al.EA, eB = al.EB;
                if (eA <= sA && eB <= sB)
                {
                    long greater, lesser;
                    if (sA - eA > sB - eB)
                    {
                        greater = sA - eA;
                        lesser = sB - eB;
                    }
                    else
                    {
                        lesser = sA - eA;
                        greater = sB - eB;
                    }

                    if (greater < _aligner.BreakLength || lesser * SwAligner.GoodScore + (greater - lesser) * SwAligner.ContGapScore >= 0)
                    {
                        ap = aip;
                        break;
                    }
                    else if ((greater << 1) - lesser < dist)
                    {
                        ap = aip;
                        dist = (greater << 1) - lesser;
                    }
                }
            }
            return ap;
        }

        /// <summary><c>parseDelta</c>: error / similarity-error / non-alpha counts from the delta encoding.</summary>
        private static void ParseDelta(List<PostnucAlignment> alignments, PostnucSeq aSeq, PostnucSeq bSeq, PostnucSeq bRev)
        {
            char[] a = aSeq.C;
            foreach (var al in alignments)
            {
                char[] b = al.DirB == -1 ? bRev.C : bSeq.C;
                long apos = al.SA, bpos = al.SB;
                long errors = 0, simErrors = 0, nonAlphas = 0;
                long remain = al.EA - al.SA + 1;

                void Score(char c1, char c2)
                {
                    if (!SwAligner.IsAlpha(c1))
                    {
                        c1 = SwAligner.StopChar;
                        nonAlphas++;
                    }
                    if (!SwAligner.IsAlpha(c2))
                    {
                        c2 = SwAligner.StopChar;
                        nonAlphas++;
                    }
                    c1 = SequenceCase.ToUpperAscii(c1);
                    c2 = SequenceCase.ToUpperAscii(c2);
                    if (1 > SwAligner.MatchScore(c1, c2))
                        simErrors++;
                    if (c1 != c2)
                        errors++;
                }

                foreach (long raw in al.Delta)
                {
                    int sign = raw > 0 ? 1 : -1;
                    long delta = Math.Abs(raw);
                    long i;
                    for (i = 1; i < delta; i++)
                        Score(a[apos++], b[bpos++]);

                    remain -= i - 1;
                    errors++;
                    simErrors++;
                    if (sign == 1)
                    {
                        apos++;
                        remain--;
                    }
                    else
                    {
                        bpos++;
                    }
                }

                for (long i = 0; i < remain; i++)
                    Score(a[apos++], b[bpos++]);

                al.Errors = errors;
                al.SimErrors = simErrors;
                al.NonAlphas = nonAlphas;
            }
        }
    }

    #endregion

    #region sw_align port

    /// <summary>
    /// Literal port of <c>sw_align::aligner::_alignEngine</c> with the NUCLEOTIDE matrix: the edit matrix is
    /// computed by anti-diagonals; nodes more than <c>good_score · break_len</c> below the best are trimmed and the
    /// search ends when the best score has not improved for <c>break_len</c> diagonals.
    /// </summary>
    private sealed class SwAligner
    {
        public const uint DirectionBit = 0x1, SearchBit = 0x2, ForcedBit = 0x4, OptimalBit = 0x8, SeqEndBit = 0x10;
        public const uint ForwardAlign = 0x1, ForcedForwardAlign = 0x5, BackwardSearch = 0x2;
        public const long MaxAlignmentLength = 10000;
        public const char StopChar = 'O';
        public const int GoodScore = 3, OpenGapScore = -10, ContGapScore = -7, MismatchScore = -7;

        private const int Delete = 0, Insert = 1, Match = 2, Start = 3, None = 4;

        private sealed class Node
        {
            public readonly long[] V = new long[3];
            public readonly int[] U = new int[3];
            public int MaxIdx;
            public long Max => V[MaxIdx];
        }

        private sealed class Diagonal
        {
            public long LBound, RBound;
            public Node[] I = [];
        }

        private readonly int _breakLen;
        private readonly int _banding;

        public int BreakLength => _breakLen;

        public SwAligner(int breakLen, int banding)
        {
            _breakLen = breakLen;
            _banding = banding;
        }

        public static bool IsAlpha(char c) => (c | 0x20) is >= 'a' and <= 'z';

        /// <summary>sw_alignscore.hh NUCLEOTIDE matrix: +3 on the A/C/G/T diagonal, −7 elsewhere.</summary>
        public static int MatchScore(char upperA, char upperB)
            => upperA == upperB && upperA is 'A' or 'C' or 'G' or 'T' ? GoodScore : MismatchScore;

        private static int MaxScore(Node n)
        {
            var v = n.V;
            if (v[Delete] > v[Insert])
                return v[Delete] > v[Match] ? Delete : Match;
            return v[Insert] > v[Match] ? Insert : Match;
        }

        private static (long, int) ScoreEdit(long del, long ins, long mat)
        {
            if (del > ins)
                return del > mat ? (del, Delete) : (mat, Match);
            if (ins > mat)
                return (ins, Insert);
            return (mat, Match);
        }

        private static long ScoreMatch(long dct, long cdi, char[] a0, long aBase, char[] b0, long bBase, long n, uint mo)
        {
            int dir = (mo & DirectionBit) != 0 ? 1 : -1;
            char ac, bc;
            if (dct <= n)
            {
                ac = a0[aBase + (dct - cdi) * dir];
                bc = b0[bBase + cdi * dir];
            }
            else
            {
                ac = a0[aBase + (n - cdi) * dir];
                bc = b0[bBase + (dct - n + cdi) * dir];
            }
            if (!IsAlpha(ac))
                ac = StopChar;
            if (!IsAlpha(bc))
                bc = StopChar;
            return MatchScore(SequenceCase.ToUpperAscii(ac), SequenceCase.ToUpperAscii(bc));
        }

        /// <summary>alignSearch (delta == null, search bit set) / alignTarget (delta given, forward align).</summary>
        public bool Engine(char[] a0, long aStart, ref long aEnd, char[] b0, long bStart, ref long bEnd,
            List<long>? delta, uint mo)
        {
            const long minScore = long.MinValue;
            long highScore = minScore;
            long xhighScore = minScore;
            long maxDiff = (long)GoodScore * _breakLen;

            long dct;
            long dl = 2, lbound = 0, rbound = 0;
            long finishCt = 0, finishCDi = 0, xFinishCt = 0, xFinishCDi = 0;
            long n, m, l;
            double dband = _banding / 2.0;

            long aBase, bBase;
            if ((mo & DirectionBit) != 0)
            {
                aBase = aStart - 1;
                bBase = bStart - 1;
                n = aEnd - aStart + 1;
                m = bEnd - bStart + 1;
            }
            else
            {
                aBase = aStart + 1;
                bBase = bStart + 1;
                n = aStart - aEnd + 1;
                m = bStart - bEnd + 1;
            }

            var diag = new List<Diagonal>();
            {
                var d0 = new Diagonal { LBound = lbound, RBound = rbound++ };
                var i0 = new Node();
                i0.V[Delete] = minScore;
                i0.V[Insert] = minScore;
                i0.V[Match] = 0;
                i0.MaxIdx = Match;
                i0.U[Delete] = None;
                i0.U[Insert] = None;
                i0.U[Match] = Start;
                d0.I = [i0];
                diag.Add(d0);
            }

            l = Math.Min(n, m);

            for (dct = 1; dct <= n + m && (dct - finishCt) <= _breakLen && lbound <= rbound; dct++)
            {
                var curD = new Diagonal { LBound = lbound, RBound = rbound };
                diag.Add(curD);
                long ds = rbound - lbound + 1;
                curD.I = new Node[ds];
                for (long k = 0; k < ds; k++)
                    curD.I[k] = new Node();

                long iadj, madj;
                if (dct <= n)
                {
                    iadj = 0;
                    madj = -1;
                }
                else
                {
                    iadj = 1;
                    madj = dct == n + 1 ? 0 : 1;
                }
                long dadj = iadj - 1;

                var prevD = diag[(int)(dct - 1)];
                long pds = prevD.RBound - prevD.LBound + 1;
                long pdi = lbound + dadj;
                pdi -= prevD.LBound;

                long ppdct = dct - 2;
                var pprevD = diag[(int)Math.Max(0, ppdct)];
                long ppds, ppdi;
                if (ppdct >= 0)
                {
                    ppds = pprevD.RBound - pprevD.LBound + 1;
                    ppdi = lbound + madj;
                    ppdi -= pprevD.LBound;
                }
                else
                {
                    ppdi = ppds = 0;
                }

                if ((mo & ForcedBit) != 0)
                    highScore = minScore;

                for (long cdi = lbound; cdi <= rbound; cdi++)
                {
                    var cur = curD.I[cdi - curD.LBound];

                    if (pdi >= 0 && pdi < pds)
                    {
                        var p = prevD.I[pdi];
                        var (v, u) = ScoreEdit(
                            unchecked(p.V[Delete] + (p.U[Delete] == None ? 0 : ContGapScore)),
                            unchecked(p.V[Insert] + (p.U[Insert] == None ? 0 : OpenGapScore)),
                            unchecked(p.V[Match] + (p.U[Match] == None ? 0 : OpenGapScore)));
                        cur.V[Delete] = v;
                        cur.U[Delete] = u;
                    }
                    else
                    {
                        cur.V[Delete] = minScore;
                        cur.U[Delete] = None;
                    }

                    pdi++;

                    if (pdi >= 0 && pdi < pds)
                    {
                        var p = prevD.I[pdi];
                        var (v, u) = ScoreEdit(
                            unchecked(p.V[Delete] + (p.U[Delete] == None ? 0 : OpenGapScore)),
                            unchecked(p.V[Insert] + (p.U[Insert] == None ? 0 : ContGapScore)),
                            unchecked(p.V[Match] + (p.U[Match] == None ? 0 : OpenGapScore)));
                        cur.V[Insert] = v;
                        cur.U[Insert] = u;
                    }
                    else
                    {
                        cur.V[Insert] = minScore;
                        cur.U[Insert] = None;
                    }

                    if (ppdi >= 0 && ppdi < ppds)
                    {
                        var pp = pprevD.I[ppdi];
                        var (v, u) = ScoreEdit(pp.V[Delete], pp.V[Insert], pp.V[Match]);
                        cur.V[Match] = unchecked(v + ScoreMatch(dct, cdi, a0, aBase, b0, bBase, n, mo));
                        cur.U[Match] = u;
                        // C++: values[MATCH] = dummy.first; values[MATCH] += scoreMatch (no special min_score case).
                    }
                    else
                    {
                        cur.V[Match] = minScore;
                        cur.U[Match] = None;
                    }

                    ppdi++;

                    cur.MaxIdx = MaxScore(cur);

                    if (cur.Max >= highScore)
                    {
                        highScore = cur.Max;
                        finishCt = dct;
                        finishCDi = cdi;
                    }
                }

                if ((mo & SeqEndBit) != 0 && dct >= l)
                {
                    if (l == n)
                    {
                        if (lbound == 0 && curD.I[0].Max >= xhighScore)
                        {
                            xhighScore = curD.I[0].Max;
                            xFinishCt = dct;
                            xFinishCDi = 0;
                        }
                    }
                    else
                    {
                        if (rbound == m && curD.I[m - curD.LBound].Max >= xhighScore)
                        {
                            xhighScore = curD.I[m - curD.LBound].Max;
                            xFinishCt = dct;
                            xFinishCDi = m;
                        }
                    }
                }

                // Trim hopeless diagonal nodes.
                for (long k = 0; k < ds; k++)
                {
                    if (unchecked(highScore - curD.I[k].Max) > maxDiff)
                        lbound++;
                    else
                        break;
                }
                for (long k = ds - 1; k >= 0; k--)
                {
                    if (unchecked(highScore - curD.I[k].Max) > maxDiff)
                        rbound--;
                    else
                        break;
                }

                double dmid;
                if (dct < n && dct < m)
                {
                    dl++;
                    rbound++;
                    dmid = (dct + 1) / 2.0;
                }
                else if (dct >= n && dct >= m)
                {
                    dl--;
                    lbound--;
                    dmid = n - (dct + 1) / 2.0;
                }
                else if (dct >= n)
                {
                    lbound--;
                    dmid = n - (dct + 1) / 2.0;
                }
                else
                {
                    rbound++;
                    dmid = (dct + 1) / 2.0;
                }

                if (dband > 0)
                {
                    long tlb = (long)Math.Ceiling(dmid - dband);
                    if (lbound < tlb)
                        lbound = tlb;
                    long trb = (long)Math.Floor(dmid + dband);
                    if (rbound > trb)
                        rbound = trb;
                }

                if (lbound < 0)
                    lbound = 0;
                if (rbound >= dl)
                    rbound = dl - 1;
            }
            dct--;

            bool targetReached = false;
            if (dct == n + m)
            {
                if ((mo & OptimalBit) == 0 || (mo & SeqEndBit) != 0)
                {
                    targetReached = true;
                    finishCt = n + m;
                    finishCDi = 0;
                }
                else if (finishCt == dct)
                {
                    targetReached = true;
                }
            }
            else if ((mo & SeqEndBit) != 0 && xFinishCt != 0)
            {
                finishCt = xFinishCt;
                finishCDi = xFinishCDi;
            }

            long aadj = finishCt <= n ? finishCt - finishCDi - 1 : n - finishCDi - 1;
            long badj = finishCt <= n ? finishCDi - 1 : finishCt - n + finishCDi - 1;
            if ((mo & DirectionBit) == 0)
            {
                aadj *= -1;
                badj *= -1;
            }
            aEnd = aStart + aadj;
            bEnd = bStart + badj;

            if ((mo & SearchBit) == 0)
                GenerateDelta(diag, finishCt, finishCDi, n, delta!);

            return targetReached;
        }

        private static void GenerateDelta(List<Diagonal> diag, long finishCt, long finishCDi, long n, List<long> delta)
        {
            long dct = finishCt;
            long cdi = finishCDi;
            var path = new List<int>();

            long di = cdi - diag[(int)dct].LBound;
            int edit = diag[(int)dct].I[di].MaxIdx;

            while (dct >= 0)
            {
                di = cdi - diag[(int)dct].LBound;
                int used = diag[(int)dct].I[di].U[edit];
                path.Add(edit);
                switch (edit)
                {
                    case Delete:
                        cdi = dct-- <= n ? cdi - 1 : cdi;
                        break;
                    case Insert:
                        cdi = dct-- <= n ? cdi : cdi + 1;
                        break;
                    case Match:
                        if (dct <= n)
                            cdi--;
                        else if (dct != n + 1)
                            cdi++;
                        dct -= 2;
                        break;
                    case Start:
                        dct = -1;
                        break;
                    default:
                        throw new InvalidOperationException("nucmer: invalid edit matrix entry.");
                }
                edit = used;
            }

            long count = 1;
            for (int pi = path.Count - 2; pi >= 0; pi--)
            {
                switch (path[pi])
                {
                    case Delete:
                        delta.Add(-count);
                        count = 1;
                        break;
                    case Insert:
                        delta.Add(count);
                        count = 1;
                        break;
                    case Match:
                        count++;
                        break;
                    case Start:
                        break;
                    default:
                        throw new InvalidOperationException("nucmer: invalid path matrix entry.");
                }
            }
        }
    }

    #endregion

    #region delta-filter

    /// <summary>
    /// MUMmer <c>delta-filter</c> on nucmer alignments: <c>-i -l</c> (streamed), then <c>-u -q -r -g -m -1</c> on the
    /// delta graph in MUMmer's order of operations (<c>-i -l -u -q -r -g -m -1</c>; an alignment excluded by an
    /// earlier operation is ignored by later ones).
    /// </summary>
    /// <remarks>
    /// Port of <c>delta-filter.cc</c> and <c>DeltaGraph_t</c> of <c>delta.cc</c> (<c>flagScore</c>, <c>flagUNIQ</c>,
    /// <c>flagQLIS</c>, <c>flagRLIS</c>, <c>flagGLIS</c>, <c>flagMtoM</c>, <c>flag1to1</c>): the LIS scores are
    /// length·identity² weighted, ties are decided by the alignment distance, and with the default epsilon (&lt; 0)
    /// one of several equally good repeats is picked with the C library <c>rand()</c> (<c>srand(1)</c> as in
    /// delta-filter; glibc generator reproduced). Output order is MUMmer's: with only <c>-i/-l</c> the input
    /// order, otherwise queries in ordinal id order, then their records, then their alignments.
    /// std::sort of the LIS edgelets is not stable in C++; equal keys keep input order here.
    /// </remarks>
    public static IReadOnlyList<NucmerAlignment> DeltaFilter(
        IEnumerable<NucmerAlignment> alignments, DeltaFilterOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        var o = options ?? new DeltaFilterOptions();
        if (o.MinIdentity < 0 || o.MinIdentity > 100)
            throw new ArgumentOutOfRangeException(nameof(options), o.MinIdentity, "MinIdentity must be within [0, 100].");
        if (o.MinLength < 0)
            throw new ArgumentOutOfRangeException(nameof(options), o.MinLength, "MinLength must be >= 0.");
        if (o.MinUnique < 0 || o.MinUnique > 100)
            throw new ArgumentOutOfRangeException(nameof(options), o.MinUnique, "MinUnique must be within [0, 100].");
        if (o.MaxOverlap < 0 || o.MaxOverlap > 100)
            throw new ArgumentOutOfRangeException(nameof(options), o.MaxOverlap, "MaxOverlap must be within [0, 100].");

        var list = alignments.ToList();
        float minIdy = (float)o.MinIdentity;
        bool stream = !(o.MinUnique > 0) && !o.QueryLis && !o.ReferenceLis && !o.GlobalLis && !o.ManyToMany && !o.OneToOne;
        if (stream)
        {
            // FilterDelta: per alignment, float idy against float min, spans against min length.
            return list.Where(a =>
                !((float)a.Identity < minIdy
                  || Math.Abs(a.ReferenceEnd - a.ReferenceStart) + 1 < o.MinLength
                  || Math.Abs(a.QueryEnd - a.QueryStart) + 1 < o.MinLength)).ToList();
        }

        var g = new DeltaGraph(list);
        float epsilon = (float)o.Epsilon, maxOlap = (float)o.MaxOverlap;
        if (o.MinIdentity > 0 || o.MinLength > 0)
            g.FlagScore(o.MinLength, minIdy);
        if (o.MinUnique > 0)
            g.FlagUnique((float)o.MinUnique);
        if (o.QueryLis)
            g.FlagQLis(epsilon, maxOlap, true);
        if (o.ReferenceLis)
            g.FlagRLis(epsilon, maxOlap, true);
        if (o.GlobalLis)
            g.FlagGLis(epsilon);
        if (o.ManyToMany)
            g.FlagMtoM(epsilon, maxOlap);
        if (o.OneToOne)
            g.Flag1to1(epsilon, maxOlap);
        return g.Output();
    }

    /// <summary>glibc <c>srand(seed)</c>/<c>rand()</c> (TYPE_3 additive feedback generator).</summary>
    private sealed class GlibcRandom
    {
        private readonly List<uint> _r = new(344);

        public GlibcRandom(uint seed)
        {
            int s = seed == 0 ? 1 : (int)seed;
            _r.Add((uint)s);
            for (int i = 1; i < 31; i++)
            {
                long hi = (int)_r[i - 1] / 127773, lo = (int)_r[i - 1] % 127773;
                long word = 16807 * lo - 2836 * hi;
                if (word < 0)
                    word += 2147483647;
                _r.Add((uint)word);
            }
            for (int i = 31; i < 34; i++)
                _r.Add(_r[i - 31]);
            for (int i = 34; i < 344; i++)
                _r.Add(unchecked(_r[i - 31] + _r[i - 3]));
        }

        public int Next()
        {
            int i = _r.Count;
            _r.Add(unchecked(_r[i - 31] + _r[i - 3]));
            return (int)(_r[i] >> 1);
        }
    }

    private sealed class DeltaEdgelet
    {
        public NucmerAlignment Source = null!;
        public DeltaEdge Edge = null!;
        public bool IsGood = true, IsQLis, IsRLis, IsGLis;
        public bool DirR, DirQ; // true = reverse
        public float Idy;       // [0, 1]
        public long LoQ, HiQ, LoR, HiR;
    }

    private sealed class DeltaEdge
    {
        public DeltaNode QryNode = null!;
        public readonly List<DeltaEdgelet> Edgelets = new();
    }

    private sealed class DeltaNode
    {
        public string Id = "";
        public long Len;
        public readonly List<DeltaEdge> Edges = new();
    }

    private struct LisEntry
    {
        public DeltaEdgelet A;
        public long Score, Diff, From;
        public bool Used;
    }

    /// <summary><c>DeltaGraph_t</c> restricted to the nucmer (non-protein) case.</summary>
    private sealed class DeltaGraph
    {
        private readonly SortedDictionary<string, DeltaNode> _refNodes = new(StringComparer.Ordinal);
        private readonly SortedDictionary<string, DeltaNode> _qryNodes = new(StringComparer.Ordinal);
        private readonly GlibcRandom _rand = new(1);

        public DeltaGraph(List<NucmerAlignment> alignments)
        {
            DeltaEdge? edge = null;
            NucmerAlignment? prev = null;
            foreach (var a in alignments)
            {
                if (edge == null || prev!.Reference != a.Reference || prev.Query != a.Query)
                {
                    edge = new DeltaEdge();
                    if (!_refNodes.TryGetValue(a.Reference, out var rn))
                        _refNodes[a.Reference] = rn = new DeltaNode { Id = a.Reference, Len = a.ReferenceLength };
                    if (!_qryNodes.TryGetValue(a.Query, out var qn))
                        _qryNodes[a.Query] = qn = new DeltaNode { Id = a.Query, Len = a.QueryLength };
                    edge.QryNode = qn;
                    rn.Edges.Add(edge);
                    qn.Edges.Add(edge);
                }
                prev = a;
                var e = new DeltaEdgelet
                {
                    Source = a, Edge = edge,
                    Idy = (float)(a.Identity / 100.0), // DeltaEdge_t::build: p->idy = i->idy / 100.0
                    LoR = a.ReferenceStart, HiR = a.ReferenceEnd, LoQ = a.QueryStart, HiQ = a.QueryEnd,
                };
                e.DirR = e.HiR < e.LoR;
                e.DirQ = e.HiQ < e.LoQ;
                if (e.DirR)
                    (e.LoR, e.HiR) = (e.HiR, e.LoR);
                if (e.DirQ)
                    (e.LoQ, e.HiQ) = (e.HiQ, e.LoQ);
                edge.Edgelets.Add(e);
            }
        }

        public IReadOnlyList<NucmerAlignment> Output()
        {
            var res = new List<NucmerAlignment>();
            foreach (var qn in _qryNodes.Values)
                foreach (var edge in qn.Edges)
                    foreach (var e in edge.Edgelets)
                        if (e.IsGood)
                            res.Add(e.Source);
            return res;
        }

        private IEnumerable<DeltaEdgelet> AllEdgelets()
        {
            foreach (var rn in _refNodes.Values)
                foreach (var edge in rn.Edges)
                    foreach (var e in edge.Edgelets)
                        yield return e;
        }

        public void FlagScore(long minLen, float minIdy)
        {
            foreach (var e in AllEdgelets())
            {
                if (!e.IsGood)
                    continue;
                if (e.Idy * 100.0 < minIdy)
                    e.IsGood = false;
                if (e.HiR - e.LoR + 1 < minLen || e.HiQ - e.LoQ + 1 < minLen)
                    e.IsGood = false;
            }
        }

        public void FlagUnique(float minUniq)
        {
            foreach (var rn in _refNodes.Values)
                Uniq(rn, e => (e.LoR, e.HiR), minUniq);
            foreach (var qn in _qryNodes.Values)
                Uniq(qn, e => (e.LoQ, e.HiQ), minUniq);
        }

        private static void Uniq(DeltaNode node, Func<DeltaEdgelet, (long Lo, long Hi)> span, float minUniq)
        {
            var cov = new byte[node.Len + 2];
            var good = new List<DeltaEdgelet>();
            foreach (var edge in node.Edges)
                foreach (var e in edge.Edgelets)
                    if (e.IsGood)
                    {
                        good.Add(e);
                        var (lo, hi) = span(e);
                        for (long i = lo; i <= hi; i++)
                            if (cov[i] < byte.MaxValue)
                                cov[i]++;
                    }
            foreach (var e in good)
            {
                var (lo, hi) = span(e);
                long uniq = 0, len = hi - lo + 1;
                for (long i = lo; i <= hi; i++)
                    if (cov[i] == 1)
                        uniq++;
                if ((float)uniq / (float)len * 100.0 < minUniq)
                    e.IsGood = false;
            }
        }

        public void Flag1to1(float epsilon, float maxOlap)
        {
            FlagRLis(epsilon, maxOlap, false);
            FlagQLis(epsilon, maxOlap, false);
            foreach (var e in AllEdgelets())
                if (!e.IsRLis || !e.IsQLis)
                    e.IsGood = false;
        }

        public void FlagMtoM(float epsilon, float maxOlap)
        {
            FlagRLis(epsilon, maxOlap, false);
            FlagQLis(epsilon, maxOlap, false);
            foreach (var e in AllEdgelets())
                if (!e.IsRLis && !e.IsQLis)
                    e.IsGood = false;
        }

        // ---- LIS machinery -------------------------------------------------------------------------------

        private static long ScoreLocal(long scoreJ, long lenI, long lenJ, long olap, float idyI, float maxOlap)
        {
            if (olap > 0 && ((float)olap / (float)lenI * 100.0 > maxOlap || (float)olap / (float)lenJ * 100.0 > maxOlap))
                return -1;
            return scoreJ + (long)((lenI - olap) * Math.Pow(idyI, 2));
        }

        private static long ScoreGlobal(long scoreJ, long lenI, long olap, float idyI)
            => scoreJ + (long)((lenI - olap) * Math.Pow(idyI, 2));

        private static long DiffAligns(DeltaEdgelet i, DeltaEdgelet j)
            => (j.LoR < i.LoR ? Math.Abs(j.HiR - i.LoR) : Math.Abs(i.HiR - j.LoR))
               + (j.LoQ < i.LoQ ? Math.Abs(j.HiQ - i.LoQ) : Math.Abs(i.HiQ - j.LoQ));

        private static List<DeltaEdgelet> SortBy(List<DeltaEdgelet> list, Func<DeltaEdgelet, long> lo, Func<DeltaEdgelet, long> hi)
        {
            // EdgeletQCmp_t / EdgeletRCmp_t: by lo, then by descending ScoreLocal(len, idy); stable for full ties.
            return list.Select((e, i) => (e, i))
                .OrderBy(t => lo(t.e))
                .ThenByDescending(t => ScoreLocal(0, hi(t.e) - lo(t.e) + 1, 0, 0, t.e.Idy, 0))
                .ThenBy(t => t.i).Select(t => t.e).ToList();
        }

        private static bool UpdateBest(LisEntry[] lis, int size, List<int> allBest, float epsilon)
        {
            if (size == 0)
                return false;
            int best;
            for (best = 0; best < size; best++)
                if (!lis[best].Used)
                    break;
            for (int i = best + 1; i < size; i++)
                if (!lis[i].Used && (lis[i].Score > lis[best].Score || (lis[i].Score == lis[best].Score && lis[i].Diff < lis[best].Diff)))
                    best = i;

            if (allBest.Count > 0
                && (best == size
                    || (epsilon < 0 && lis[best].Score < lis[allBest[0]].Score)
                    || (epsilon >= 0 && (float)(lis[allBest[0]].Score - lis[best].Score) / (float)lis[allBest[0]].Score * 100.0 > epsilon)))
                return false;

            allBest.Add(best);
            for (long i = best; i >= 0 && i < size; i = lis[i].From)
                lis[i].Used = true;
            return true;
        }

        private int PickBest(LisEntry[] lis, List<int> allBest, float epsilon)
        {
            int size = allBest.Count;
            if (epsilon < 0 && size != 0)
            {
                int eqc = 0;
                for (; eqc < size; eqc++)
                    if (lis[allBest[eqc]].Diff != lis[allBest[0]].Diff)
                        break;
                return (int)((double)eqc * _rand.Next() / (2147483647 + 1.0));
            }
            return size;
        }

        private void FlagLisSide(DeltaNode node, bool query, float epsilon, float maxOlap, bool flagBad)
        {
            Func<DeltaEdgelet, long> lo = query ? e => e.LoQ : e => e.LoR;
            Func<DeltaEdgelet, long> hi = query ? e => e.HiQ : e => e.HiR;
            var edgelets = new List<DeltaEdgelet>();
            foreach (var edge in node.Edges)
                foreach (var e in edge.Edgelets)
                    if (e.IsGood)
                        edgelets.Add(e);
            int n = edgelets.Count;
            var lis = new LisEntry[n];
            edgelets = SortBy(edgelets, lo, hi);
            var allBest = new List<int>();
            do
            {
                for (int i = 0; i < n; i++)
                {
                    if (lis[i].Used)
                        continue;
                    lis[i].A = edgelets[i];
                    long leni = hi(lis[i].A) - lo(lis[i].A) + 1;
                    lis[i].Score = ScoreLocal(0, leni, 0, 0, lis[i].A.Idy, 0);
                    lis[i].From = -1;
                    lis[i].Diff = 0;
                    for (int j = 0; j < i; j++)
                    {
                        if (lis[j].Used)
                            continue;
                        if (lis[j].From >= 0 && hi(lis[lis[j].From].A) >= lo(lis[i].A))
                            continue;
                        leni = hi(lis[i].A) - lo(lis[i].A) + 1;
                        long lenj = hi(lis[j].A) - lo(lis[j].A) + 1;
                        long olap = hi(lis[j].A) - lo(lis[i].A) + 1;
                        if (olap < 0)
                            olap = 0;
                        long diff = lis[j].Diff + DiffAligns(lis[i].A, lis[j].A);
                        long score = ScoreLocal(lis[j].Score, leni, lenj, olap, lis[i].A.Idy, maxOlap);
                        if (score > lis[i].Score || (score == lis[i].Score && diff < lis[i].Diff))
                        {
                            lis[i].From = j;
                            lis[i].Score = score;
                            lis[i].Diff = diff;
                        }
                    }
                }
            } while (UpdateBest(lis, n, allBest, epsilon));

            int beg = PickBest(lis, allBest, epsilon);
            int end = allBest.Count;
            if (beg == end)
                beg = 0;
            else
                end = beg + 1;
            for (; beg < end; beg++)
                for (long i = allBest[beg]; i >= 0 && i < n; i = lis[i].From)
                    if (query)
                        lis[i].A.IsQLis = true;
                    else
                        lis[i].A.IsRLis = true;

            if (flagBad)
                foreach (var e in edgelets)
                    if (query ? !e.IsQLis : !e.IsRLis)
                        e.IsGood = false;
        }

        public void FlagQLis(float epsilon, float maxOlap, bool flagBad)
        {
            foreach (var qn in _qryNodes.Values)
                FlagLisSide(qn, true, epsilon, maxOlap, flagBad);
        }

        public void FlagRLis(float epsilon, float maxOlap, bool flagBad)
        {
            foreach (var rn in _refNodes.Values)
                FlagLisSide(rn, false, epsilon, maxOlap, flagBad);
        }

        public void FlagGLis(float epsilon)
        {
            foreach (var rn in _refNodes.Values)
            {
                foreach (var edge in rn.Edges)
                {
                    var edgelets = new List<DeltaEdgelet>();
                    foreach (var e in edge.Edgelets)
                    {
                        if (!e.IsGood)
                            continue;
                        edgelets.Add(e);
                        // Fix the coordinates to make the global LIS work.
                        if (e.DirR == e.DirQ)
                        {
                            e.DirQ = false;
                        }
                        else
                        {
                            if (e.DirQ)
                                (e.LoQ, e.HiQ) = (e.HiQ, e.LoQ);
                            e.LoQ = edge.QryNode.Len - e.LoQ + 1;
                            e.HiQ = edge.QryNode.Len - e.HiQ + 1;
                            e.DirQ = true;
                        }
                    }

                    int n = edgelets.Count;
                    var lis = new LisEntry[n];
                    edgelets = SortBy(edgelets, e => e.LoQ, e => e.HiQ);
                    var allBest = new List<int>();
                    do
                    {
                        for (int i = 0; i < n; i++)
                        {
                            if (lis[i].Used)
                                continue;
                            lis[i].A = edgelets[i];
                            long lenR = lis[i].A.HiR - lis[i].A.LoR + 1;
                            long lenQ = lis[i].A.HiQ - lis[i].A.LoQ + 1;
                            long len = lenR > lenQ ? lenQ : lenR;
                            lis[i].Score = ScoreGlobal(0, len, 0, lis[i].A.Idy);
                            lis[i].From = -1;
                            lis[i].Diff = 0;
                            for (int j = 0; j < i; j++)
                            {
                                if (lis[j].Used)
                                    continue;
                                if (lis[i].A.DirQ != lis[j].A.DirQ)
                                    continue;
                                lenR = lis[i].A.HiR - lis[i].A.LoR + 1;
                                lenQ = lis[i].A.HiQ - lis[i].A.LoQ + 1;
                                len = lenR > lenQ ? lenQ : lenR;
                                long olapR = lis[j].A.HiR - lis[i].A.LoR + 1;
                                long olapQ = lis[j].A.HiQ - lis[i].A.LoQ + 1;
                                long olap = olapR > olapQ ? olapR : olapQ;
                                if (olap < 0)
                                    olap = 0;
                                long diff = lis[j].Diff + DiffAligns(lis[i].A, lis[j].A);
                                long score = ScoreGlobal(lis[j].Score, len, olap, lis[i].A.Idy);
                                if (score > lis[i].Score || (score == lis[i].Score && diff < lis[i].Diff))
                                {
                                    lis[i].From = j;
                                    lis[i].Score = score;
                                    lis[i].Diff = diff;
                                }
                            }
                        }
                    } while (UpdateBest(lis, n, allBest, epsilon));

                    int beg = PickBest(lis, allBest, epsilon);
                    int end = allBest.Count;
                    if (beg == end)
                        beg = 0;
                    else
                        end = beg + 1;
                    for (; beg < end; beg++)
                        for (long i = allBest[beg]; i >= 0 && i < n; i = lis[i].From)
                            lis[i].A.IsGLis = true;

                    // Repair the coordinates.
                    foreach (var e in edgelets)
                    {
                        if (!e.IsGLis)
                            e.IsGood = false;
                        if (!e.DirQ)
                        {
                            e.DirQ = e.DirR;
                        }
                        else
                        {
                            if (!e.DirR)
                                (e.LoQ, e.HiQ) = (e.HiQ, e.LoQ);
                            e.LoQ = edge.QryNode.Len - e.LoQ + 1;
                            e.HiQ = edge.QryNode.Len - e.HiQ + 1;
                            e.DirQ = !e.DirR;
                        }
                    }
                }
            }
        }
    }

    #endregion
}
