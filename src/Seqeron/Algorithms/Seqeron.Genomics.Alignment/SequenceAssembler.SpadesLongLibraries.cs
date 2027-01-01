using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeExtend;

namespace Seqeron.Genomics.Alignment;

/// <summary>The kind of a contig or long-read library of <c>spades.py</c>.</summary>
public enum SpadesContigLibraryType
{
    /// <summary><c>--trusted-contigs</c> (<c>io::LibraryType::TrustedContigs</c>): the contigs add their k-mers to the graph of every k (without coverage), are mapped on the final graph by <c>BasicSequenceMapper</c> (<c>LongReadMapper</c>,
    /// <c>GappedPathExtractorForTrustedContigs</c>) and drive a <c>SimpleExtender</c> with the <c>TrustedContigsExtensionChooser</c> and a long-read scaffolding extender.</summary>
    Trusted = 0,

    /// <summary><c>--untrusted-contigs</c>: aligned by the BWA-mem based <c>sensitive_aligner::GAligner</c> (<c>Ont2D</c> options), gaps closed with the gap sequence of the first contig (<c>TrivialConsenus</c>),
    /// then a <c>LongReadsExtensionChooser</c> extender (after the paired-end ones) and a long-read scaffolding extender.</summary>
    Untrusted = 1,

    /// <summary><c>--pacbio</c>: long reads aligned by <c>GAligner</c>, gaps closed with the partial-order-alignment consensus of at least two reads (<c>ConsensusCore::PoaConsensus</c>).</summary>
    PacBio = 2,

    /// <summary><c>--nanopore</c>: as <see cref="PacBio"/> (<c>spades-core</c> 3.15.5 runs the same code and the same option values for both).</summary>
    Nanopore = 3,

    /// <summary><c>--sanger</c>: as <see cref="PacBio"/>.</summary>
    Sanger = 4,

    /// <summary><c>--fl-rna</c> (<c>--rna</c> only): PacBio / Nanopore reads or contigs that capture full-length transcripts: aligned by the <c>GAligner</c>, gaps closed (<c>enable_fl_gap_closing</c>), used like a long-read
    /// library and every aligned path is also added to the transcripts.</summary>
    FlRna = 5,

    /// <summary>A <c>type: "tslr"</c> library of a <c>--dataset</c> YAML file (<c>io::LibraryType::TSLReads</c>, TruSeq synthetic long reads): a long-read library that is not aligned by the <c>GAligner</c>: the reads are
    /// mapped like short reads (<c>BasicSequenceMapper</c>, <c>GappedPathExtractor</c>), gaps between tips are closed with the partial-order-alignment consensus of at least two reads, then a
    /// <c>LongReadsExtensionChooser</c> extender with the <c>pacbio_reads</c> parameters (after the paired-end ones) and a long-read scaffolding extender. BayesHammer corrects the reads
    /// (<see cref="SpadesContigLibrary.Qualities"/>). Refused in <c>--rna</c> mode.</summary>
    Tslr = 6,

    /// <summary>A <c>type: "path-extend-contigs"</c> library of a <c>--dataset</c> YAML file (<c>io::LibraryType::PathExtendContigs</c>, the kind <c>--meta</c> also adds for its first-phase contigs): not used for gap closing;
    /// mapped on the final graph with the paired reads (<c>GappedPathExtractor</c>), a <c>LongReadsExtensionChooser</c> extender with the <c>meta_untrusted_contigs</c> parameters (after the paired-end ones),
    /// no scaffolding extender. <c>spades.py</c> accepts it without read error correction only (a contig file must be FASTA, BayesHammer needs FASTQ). Refused in <c>--rna</c> mode.</summary>
    PathExtendContigs = 7,
}

/// <summary>A contig or long-read library (<c>--trusted-contigs</c> / <c>--untrusted-contigs</c> / <c>--pacbio</c> / <c>--nanopore</c> / <c>--sanger</c> / <c>--fl-rna</c>, and <c>tslr</c> / <c>path-extend-contigs</c> of a dataset YAML file): a set of sequences that is not part of the k-mer counting, the insert size
/// estimation or the read-length based parameters. <c>spades.py</c> refuses a dataset of such libraries alone.</summary>
/// <param name="Contigs">The sequences (contigs or long reads). <c>spades.py</c> splits a contig at runs of at least 10 N and turns every other N into A (<c>PreprocessContig</c>); in a long read a non-nucleotide at position i becomes "ACGT"[i mod 4] (<c>FixingWrapper</c>).</param>
/// <param name="Type">Library kind.</param>
public sealed record SpadesContigLibrary(IReadOnlyList<string> Contigs, SpadesContigLibraryType Type = SpadesContigLibraryType.Trusted)
{
    /// <summary>FASTQ qualities of the reads of a <see cref="SpadesContigLibraryType.Tslr"/> library, used by BayesHammer only (the entry points that correct the reads); null = no qualities, as for the other reads.</summary>
    public IReadOnlyList<string?>? Qualities { get; init; }
}

/// <summary>A contig mapped on the final graph (<c>GappedPathStorage</c> element of <c>LongReadMapper::ProcessSingleRead</c>): the edges, the gap before each edge and the sequence that fills a gap (<c>Gap::gap_seq</c>).</summary>
/// <param name="Edges">Edge ids of <see cref="SpadesGraphEdge"/>.</param>
/// <param name="Gaps">Gap before each edge (<c>Gap::gap</c>; 0 for adjacent edges and for the first edge).</param>
/// <param name="GapSequences">Filling sequence of the gap before each edge or null.</param>
public sealed record SpadesContigPath(IReadOnlyList<int> Edges, IReadOnlyList<int> Gaps, IReadOnlyList<string?> GapSequences)
{
    /// <summary>Weight of the path: 1 for a gapped contig path of a trusted library, the number of alignments with these edges for a library of the <c>GAligner</c> (<c>PathInfo::weight</c>).</summary>
    public long Weight { get; init; } = 1;
}

/// <summary>The paths of one contig library on the final graph, in the order of the contigs.</summary>
/// <param name="Library">Index of the library in the list that was passed.</param>
/// <param name="Type">Library kind.</param>
/// <param name="Paths">Mapped paths (a contig gives one path per run of edges it could not connect).</param>
public sealed record SpadesContigLibraryPaths(int Library, SpadesContigLibraryType Type, IReadOnlyList<SpadesContigPath> Paths)
{
    /// <summary>The paths of the first-phase contigs of the two-step repeat resolution of <c>--meta</c>, added by the assembly itself (not a user library);
    /// <see cref="Type"/> is then <see cref="SpadesContigLibraryType.PathExtendContigs"/>.</summary>
    public bool FirstPhaseContigs { get; init; }
}

public static partial class SequenceAssembler
{
    /// <summary><c>config.info</c> <c>ha.trusted_aligner</c> (used by <c>GappedPathExtractorForTrustedContigs::IsGoodMapping</c>).</summary>
    private const int TrustedLongReadThreshold = 1000;
    private const double TrustedLongReadFuzzyCoverage = 0.95;
    private const double TrustedShortReadFuzzyCoverage = 0.90;

    /// <summary>The runs of <c>N</c> of at least this length split a contig (<c>options_storage.THRESHOLD_FOR_BREAKING_ADDITIONAL_CONTIGS</c>).</summary>
    private const int ContigBreakingThreshold = 10;

    /// <summary>
    /// <c>spades.py</c> preprocessing of the contig libraries (<c>PreprocessContigs</c>, <c>scripts/preprocess_contigs.py</c> → <c>support.break_scaffolds(file, 10, replace_char='A')</c>): a contig is split at every run of at
    /// least 10 <c>N</c> (the pieces are the contigs spades-core sees, a piece is dropped when empty), the remaining <c>N</c> become <c>A</c>; any other character that is not ACGT is also folded to <c>A</c>.
    /// </summary>
    internal static List<string> PreprocessContig(string? contig)
    {
        var pieces = new List<string>();
        string seq = (contig ?? string.Empty).ToUpperInvariant();
        int i = 0, start0 = 0;
        while (i < seq.Length && seq.IndexOf('N', i) != -1)
        {
            int start = seq.IndexOf('N', i);
            int end = start + 1;
            while (end != seq.Length && seq[end] == 'N') end++;
            i = end + 1;
            if (end - start >= ContigBreakingThreshold)
            {
                if (start0 != start) pieces.Add(FoldToAcgt(seq[start0..start]));
                start0 = end;
            }
        }

        if (start0 < seq.Length) pieces.Add(FoldToAcgt(seq[start0..]));
        return pieces;
    }

    /// <summary>Validates the contig libraries of a driver call and returns the trusted contigs (folded to ACGT) that every k iteration adds to its graph (<c>Construction::init</c>: <c>add_trusted_contigs</c>).</summary>
    private static List<string> ValidateContigLibraries(IReadOnlyList<SpadesContigLibrary>? contigLibraries)
    {
        var trusted = new List<string>();
        if (contigLibraries == null) return trusted;
        foreach (var lib in contigLibraries)
        {
            ArgumentNullException.ThrowIfNull(lib);
            ArgumentNullException.ThrowIfNull(lib.Contigs);
            if (!Enum.IsDefined(lib.Type)) throw new ArgumentOutOfRangeException(nameof(contigLibraries), lib.Type, "Unknown contig library type.");
            if (lib.Type != SpadesContigLibraryType.Trusted) continue;        // only trusted contigs take part in the graph construction
            foreach (string c in lib.Contigs)
                trusted.AddRange(PreprocessContig(c));
        }

        return trusted;
    }

    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// <c>HybridLibrariesAligning</c> for a <c>--trusted-contigs</c> library: every contig is mapped by <c>BasicSequenceMapper::MapRead</c> (N splits the contig, the pieces are joined), the mapping goes through
        /// <c>GappedPathExtractorForTrustedContigs</c> (<c>DeleteSameEdges</c>, <c>FilterBadMappings</c>: an edge needs a mapped share in [0.3, 1.3] of its length, consecutive pieces of one edge are merged, then
        /// <c>RemoveMappingsWithBadTotalLength</c>: the mapped range must cover at least <c>ha.trusted_aligner</c> 0.95 (edges longer than 1000) / 0.90 of the edge, <c>FindReadPathWithGaps</c>: gaps between the mapped edges are closed by
        /// <c>MappingPathFixer::TryCloseGap</c> (first path of at most 70 bases)) and <c>MergePaths</c> joins the remaining pieces into gapped paths whose gaps carry the contig substring between the pieces.
        /// </summary>
        public List<SpadesContigPath> MapTrustedContigs(IReadOnlyList<string> contigs)
        {
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            if (_edges.Count == 0) return new List<SpadesContigPath>();        // nothing to map on (--plasmid can remove every edge)
            var deGraph = new SpadesDeGraph(PairInfoEdges());
            var result = new List<SpadesContigPath>();
            foreach (string contig in contigs)
            {
                // the contigs reach spades-core without N (PreprocessContig), so MapRead maps the whole contig
                var mapping = new List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)>(MapSequence(contig, k1, index));

                var pieces = ExtractTrustedPaths(deGraph, mapping);
                if (pieces.Count == 0) continue;
                result.AddRange(MergeTrustedPaths(deGraph, pieces, contig));
            }

            DetachEdgeIndex();        // HybridLibrariesAligning detaches the index after a library mapped by BasicSequenceMapper
            return result;
        }

        private sealed record PathPiece(List<int> Path, int InitStart, int InitEnd, int MapStart, int MapEnd);

        /// <summary><c>GappedPathExtractor::operator()</c> for trusted contigs.</summary>
        private static List<PathPiece> ExtractTrustedPaths(SpadesDeGraph g, List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> mapping)
        {
            var corrected = new List<int>();
            foreach (var m in mapping)
                if (corrected.Count == 0 || corrected[^1] != m.edge) corrected.Add(m.edge);

            // FilterBadMappings
            var filtered = new List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)>();
            int mappingIndex = 0;
            foreach (int edge in corrected)
            {
                while (mapping[mappingIndex].edge != edge) mappingIndex++;
                int startIdx = mappingIndex;
                while (mapping[mappingIndex].edge == edge)
                {
                    mappingIndex++;
                    if (mappingIndex >= mapping.Count) break;
                }

                int endIdx = mappingIndex;
                long total = 0;
                for (int i = startIdx; i < endIdx; i++) total += mapping[i].initEnd - mapping[i].initStart;
                var range = (edge, initStart: mapping[startIdx].initStart, initEnd: mapping[endIdx - 1].initEnd, mapStart: mapping[startIdx].mapStart, mapEnd: mapping[endIdx - 1].mapEnd);
                double ratio = (double)total / (double)g.Length(edge);
                if (XMath.Ls(0.3, ratio) && XMath.Ls(ratio, 1.3))
                {
                    if (filtered.Count > 0 && filtered[^1].edge == edge && filtered[^1].mapEnd <= range.mapStart)
                    {
                        range.mapStart = filtered[^1].mapStart;
                        filtered.RemoveAt(filtered.Count - 1);
                    }

                    filtered.Add(range);
                }
            }

            // RemoveMappingsWithBadTotalLength
            int bad = -1;
            for (int i = 0; i < filtered.Count; i++)
            {
                if (!IsGoodTrustedMapping(g, filtered[i].mapEnd - filtered[i].mapStart, filtered[i].edge)) { bad = i; break; }
            }

            if (bad >= 0)
            {
                int free = bad;
                for (int i = bad + 1; i < filtered.Count; i++)
                    if (IsGoodTrustedMapping(g, filtered[i].mapEnd - filtered[i].mapStart, filtered[i].edge)) filtered[free++] = filtered[i];
                filtered.RemoveRange(free, filtered.Count - free);
            }

            // FindReadPathWithGaps
            var pieces = new List<PathPiece>();
            if (filtered.Count == 0) return pieces;
            var cur = new List<int> { filtered[0].edge };
            int iStart = filtered[0].initStart, mStart = filtered[0].mapStart, iEnd = 0, mEnd = 0;
            for (int i = 1; i < filtered.Count; i++)
            {
                string left = g.End(filtered[i - 1].edge), right = g.Start(filtered[i].edge);
                if (left != right)
                {
                    var closure = TryCloseGap(g, left, right);
                    if (closure.Count > 0)
                    {
                        cur.AddRange(closure);
                    }
                    else
                    {
                        iEnd = filtered[i - 1].initEnd;
                        mEnd = filtered[i - 1].mapEnd;
                        pieces.Add(new PathPiece(cur, iStart, iEnd, mStart, mEnd));
                        cur = new List<int>();
                        iStart = filtered[i].initStart;
                        mStart = filtered[i].mapStart;
                    }
                }

                cur.Add(filtered[i].edge);
            }

            pieces.Add(new PathPiece(cur, iStart, filtered[^1].initEnd, mStart, filtered[^1].mapEnd));
            return pieces;
        }

        private static bool IsGoodTrustedMapping(SpadesDeGraph g, int mappedLength, int edge)
        {
            double len = g.Length(edge);
            double fuzzy = len > TrustedLongReadThreshold ? TrustedLongReadFuzzyCoverage : TrustedShortReadFuzzyCoverage;
            double ratio = mappedLength / len;
            return XMath.Ls(fuzzy, ratio) && XMath.Ls(ratio, 2 - fuzzy);
        }

        /// <summary><c>MappingPathFixer::TryCloseGap(v1, v2, 70)</c>: the first path (<c>PathStorageCallback</c>) of at most 70 bases from v1 to v2 (empty when none).</summary>
        private static List<int> TryCloseGap(SpadesDeGraph g, string v1, string v2)
        {
            if (v1 == v2) return new List<int>();
            const int lengthBound = 70;
            var dj = new SpadesDistanceEstimation.Dijkstra(g, lengthBound, 3000);
            dj.Run(v1);
            var paths = new List<List<int>>();
            SpadesDistanceEstimation.ProcessPaths(g, dj, v1, v2, 0, lengthBound, p => paths.Add(new List<int>(p)));
            return paths.Count == 0 ? new List<int>() : paths[0];
        }

        /// <summary><c>MergePaths</c> (long_read_mapper.cpp): the pieces of a contig become gapped paths; the gap between two pieces holds the contig substring between them.</summary>
        private List<SpadesContigPath> MergeTrustedPaths(SpadesDeGraph g, List<PathPiece> pieces, string contig)
        {
            var merged = new List<(List<int> Edges, List<int> Gaps, List<string?> Seqs)>();
            merged.Add((new List<int>(pieces[0].Path), pieces[0].Path.Select(_ => 0).ToList(), pieces[0].Path.Select(_ => (string?)null).ToList()));
            for (int i = 1; i < pieces.Count; i++)
            {
                var prev = pieces[i - 1];
                ulong startPos = (ulong)prev.InitEnd;
                startPos += (ulong)(long)(g.Length(prev.Path[^1]) - prev.MapEnd);
                ulong endPos = 0;
                var cur = pieces[i];
                if (cur.InitStart >= cur.MapStart) endPos = (ulong)(cur.InitStart - cur.MapStart);
                else startPos = 0;
                string? gapSeq = endPos > startPos ? contig.Substring((int)startPos, (int)(endPos - startPos)) : null;       // Gap::MakeGapSeq: an empty sequence is no sequence
                if ((ulong)_k + endPos < startPos)
                {
                    merged.Add((new List<int>(cur.Path), cur.Path.Select(_ => 0).ToList(), cur.Path.Select(_ => (string?)null).ToList()));
                }
                else
                {
                    var last = merged[^1];
                    last.Edges.AddRange(cur.Path);
                    last.Gaps.Add((int)((ulong)_k + endPos - startPos));
                    last.Seqs.Add(gapSeq);
                    for (int j = 1; j < cur.Path.Count; j++) { last.Gaps.Add(0); last.Seqs.Add(null); }
                }
            }

            return merged.Select(m => new SpadesContigPath(m.Edges, m.Gaps, m.Seqs)).ToList();
        }
    }

    /// <summary>
    /// The trusted-contig / long-read part of the SPAdes PathExtend stage (ablab/spades v3.15.5 <c>modules/path_extend/{extension_chooser.hpp,path_extenders.cpp,scaffolder2015/connection_condition2015.cpp,pipeline/extenders_logic.cpp}</c>,
    /// <c>assembly_graph/paths/bidirectional_path.hpp</c>): the coverage map of the contig paths, <c>LongReadsUniqueEdgeAnalyzer</c>, <c>TrustedContigsExtensionChooser</c>, the long-read <c>SimpleExtender</c> and
    /// <c>LongReadsLibConnectionCondition</c>.
    /// </summary>
    internal static class PeLong
    {
        // ------------------------------------------------------------------ path comparison helpers (bidirectional_path.hpp, use_gaps = false)
        /// <summary><c>FirstNotEqualPosition(path1, pos1, path2, pos2, false)</c>: the position in path1 where the two paths, compared backwards from pos1 / pos2, first differ; -1 when one of them is exhausted without a difference.</summary>
        internal static int FirstNotEqualPosition(PePath left, int leftPos, PePath right, int rightPos)
        {
            int cur1 = leftPos, cur2 = rightPos;
            while (cur1 >= 0 && cur2 >= 0)
            {
                if (left.At(cur1) == right.At(cur2)) { cur1--; cur2--; }
                else return cur1;
            }

            return -1;
        }

        /// <summary><c>LastNotEqualPosition(path1, pos1, path2, pos2, false)</c>.</summary>
        internal static int LastNotEqualPosition(PePath left, int leftPos, PePath right, int rightPos)
        {
            int cur1 = leftPos, cur2 = rightPos;
            while (cur1 < left.Size && cur2 < right.Size)
            {
                if (left.At(cur1) == right.At(cur2)) { cur1++; cur2++; }
                else return cur1;
            }

            return -1;
        }

        // ------------------------------------------------------------------ contig paths as long-read paths
        /// <summary><c>FillPathContainer</c> for a trusted-contigs library: every gapped path becomes a path pair of a container (weight 1) and the coverage map of the library is filled (<c>long_reads_cov_map_[lib]</c>).</summary>
        internal static (PeContainer Paths, PeCoverMap Map) BuildLibrary(PeGraph g, SpadesContigLibraryPaths lib)
        {
            var container = new PeContainer();
            foreach (var cp in lib.Paths)
            {
                var path = new PePath(g);
                for (int i = 0; i < cp.Edges.Count; i++)
                {
                    var gap = new Gap(cp.Gaps[i], 0, 0, true, cp.GapSequences[i]);
                    path.PushBack(cp.Edges[i], i == 0 ? new Gap() : gap);
                }

                container.Add(path);
            }

            var map = new PeCoverMap();
            map.AddPaths(container, false);
            return (container, map);
        }

        // ------------------------------------------------------------------ LongReadsUniqueEdgeAnalyzer
        /// <summary><c>LongReadsUniqueEdgeAnalyzer</c>: an edge is unique when it is longer than <c>max_repeat_length</c>, or when all contig paths over it are consistent (or the diverging branches have clearly different weights), or by coverage.</summary>
        internal sealed class UniqueEdgeAnalyzer
        {
            private readonly PeGraph _g;
            private readonly PeCoverMap _cov;
            private readonly double _filter, _prior;
            private readonly long _maxRepeat;
            private readonly HashSet<int> _unique = new();

            public UniqueEdgeAnalyzer(PeGraph g, PeCoverMap cov, double filterThreshold, double priorThreshold, long maxRepeatLength, bool unevenDepth)
            {
                _g = g; _cov = cov; _filter = filterThreshold; _prior = priorThreshold; _maxRepeat = maxRepeatLength;
                foreach (int e in g.Edges)
                {
                    if (!UniqueEdge(e)) continue;
                    _unique.Add(e);
                    _unique.Add(g.Conj(e));
                }

                if (!unevenDepth) FindAllUniqueCoverageEdges();
            }

            public bool IsUnique(int e) => _unique.Contains(e);

            private bool UniqueEdge(int e)
            {
                if (_g.Length(e) > _maxRepeat) return true;
                if (_cov.EdgeCount == 0) return false;
                var covPaths = _cov.Covering(e);
                for (int i1 = 0; i1 < covPaths.Count; i1++)
                {
                    var p1 = covPaths[i1];
                    var pos1 = p1.FindAll(e);
                    if (pos1.Count > 1) return false;
                    for (int i2 = i1; i2 < covPaths.Count; i2++)
                    {
                        var p2 = covPaths[i2];
                        var pos2 = p2.FindAll(e);
                        if (pos2.Count > 1) return false;
                        bool consistent = FirstNotEqualPosition(p1, pos1[0], p2, pos2[0]) == -1 && LastNotEqualPosition(p1, pos1[0], p2, pos2[0]) == -1;
                        if (!consistent && CheckInconsistence(p1, pos1[0], p2, pos2[0], covPaths)) return false;
                    }
                }

                return true;
            }

            private bool SignificantlyDiffWeights(double w1, double w2)
            {
                if (w1 > _filter && w2 > _filter) return w1 > w2 * _prior || w2 > w1 * _prior;
                return true;
            }

            private bool CheckInconsistence(PePath path1, int pos1, PePath path2, int pos2, List<PePath> covPaths)
            {
                int first1 = FirstNotEqualPosition(path1, pos1, path2, pos2);
                int first2 = FirstNotEqualPosition(path2, pos2, path1, pos1);
                if (first1 != -1 && first2 != -1)
                {
                    var cand1 = path1.SubPath(first1, pos1 + 1);
                    var cand2 = path2.SubPath(first2, pos2 + 1);
                    var (w1, w2) = SubPathsWeights(cand1, cand2, covPaths);
                    if (!SignificantlyDiffWeights(w1, w2)) return true;
                }

                int last1 = LastNotEqualPosition(path1, pos1, path2, pos2);
                int last2 = LastNotEqualPosition(path2, pos2, path1, pos1);
                if (last1 != -1)
                {
                    var cand1 = path1.SubPath(pos1, last1 + 1);
                    var cand2 = path2.SubPath(pos2, last2 + 1);
                    var (w1, w2) = SubPathsWeights(cand1, cand2, covPaths);
                    if (!SignificantlyDiffWeights(w1, w2)) return true;
                }

                return false;
            }

            private static (double, double) SubPathsWeights(PePath cand1, PePath cand2, List<PePath> covPaths)
            {
                double w1 = 0, w2 = 0;
                foreach (var path in covPaths)
                {
                    if (Contains(path, cand1)) w1 += path.Weight;
                    else if (Contains(path, cand2)) w2 += path.Weight;
                }

                return (w1, w2);
            }

            private static bool Contains(PePath path, PePath sub)
            {
                for (int i = 0; i < path.Size; i++) if (path.CompareFrom(i, sub)) return true;
                return false;
            }

            private void FindAllUniqueCoverageEdges()
            {
                double sumCov = 0;
                long sumLen = 0, totalLen = 0;
                foreach (int e in _g.Edges)
                {
                    totalLen += _g.Length(e);
                    if (_g.Length(e) >= _maxRepeat)
                    {
                        sumCov += _g.Coverage(e) * _g.Length(e);
                        sumLen += _g.Length(e);
                    }
                }

                if (sumLen * 4 < totalLen) return;
                sumCov /= sumLen;
                foreach (int e in _g.Edges)
                {
                    if (_g.Length(e) > 500 && _g.Coverage(e) < 1.2 * sumCov)
                    {
                        _unique.Add(e);
                        _unique.Add(_g.Conj(e));
                    }
                }
            }
        }

        // ------------------------------------------------------------------ TrustedContigsExtensionChooser + extender
        /// <summary><c>TrustedContigsExtensionChooser</c> (high-quality matching only; <c>use_low_quality_matching</c> is false in the launcher).</summary>
        internal sealed class TrustedContigsChooser
        {
            private readonly PeGraph _g;
            private readonly PeCoverMap _cov;
            private readonly double _filtering, _priority;
            private readonly long _minSignificantOverlap;
            private readonly UniqueEdgeAnalyzer _unique;

            public TrustedContigsChooser(PeGraph g, PeCoverMap cov, double filtering, double weightPriority, double uniqueEdgePriority, long minSignificantOverlap, long maxRepeatLength, bool unevenDepth)
            {
                _g = g; _cov = cov; _filtering = filtering; _priority = weightPriority; _minSignificantOverlap = minSignificantOverlap;
                _unique = new UniqueEdgeAnalyzer(g, cov, filtering, uniqueEdgePriority, maxRepeatLength, unevenDepth);
            }

            private bool IsUniqueEdge(int e) => _unique.IsUnique(e) && _g.Length(e) >= _minSignificantOverlap;

            private bool HasUniqueEdge(PePath path, int from, int len)
            {
                for (int i = 0; i < len; i++) if (IsUniqueEdge(path.At(from + i))) return true;
                return false;
            }

            /// <summary><c>Filter</c>: the candidates (edge, gap, gap sequence) that survive the weight rules; ordered by (edge, gap) as the reference's <c>std::set</c>.</summary>
            public List<(int Edge, int Distance, string? Sequence)> Filter(PePath path)
            {
                // weights_cands: std::map<EdgeWithDistance, double> ordered by (edge, distance); filtered_cands: std::set with the same order, the first inserted sequence of a key stays
                var weights = new SortedDictionary<(int Edge, int Distance), double>();
                var filtered = new SortedDictionary<(int Edge, int Distance), string?>();
                int start = path.Size - 1;
                foreach (var support in _cov.Covering(path.At(start)))
                {
                    foreach (int pos in support.FindAll(path.At(start)))
                    {
                        if (pos + 1 >= support.Size) continue;
                        bool good = FirstNotEqualPosition(path, start, support, pos) == -1;
                        int matched = start + 1;
                        int privilege = HasUniqueEdge(path, 0, matched) ? 3 : 1;
                        if (!good) continue;
                        var gap = support.Gaps[pos + 1];
                        var key = (support.At(pos + 1), gap.Value);
                        weights[key] = weights.GetValueOrDefault(key) + (double)(matched * privilege) * support.Weight;
                        filtered.TryAdd(key, gap.Sequence);
                    }
                }

                // MapToSortVector: std::sort by weight, descending
                var sorted = weights.ToList();
                sorted.Sort(static (a, b) => b.Value.CompareTo(a.Value));
                if (sorted.Count == 0 || sorted[0].Value < _filtering)
                {
                    filtered.Clear();
                }
                else if (sorted.Count > 1)
                {
                    if (sorted[0].Value > _priority * sorted[1].Value)
                    {
                        string? seq = filtered.GetValueOrDefault(sorted[0].Key);
                        filtered.Clear();
                        filtered[sorted[0].Key] = seq;
                    }
                    else
                    {
                        foreach (var item in sorted)
                            if (item.Value * _priority < sorted[0].Value) filtered.Remove(item.Key);
                    }
                }

                return filtered.Select(kv => (kv.Key.Edge, kv.Key.Distance, kv.Value)).ToList();
            }
        }

        /// <summary>The <c>SimpleExtender</c> of a trusted-contigs library (<c>MakeLongReadsExtender</c>): the candidates are those of the contig paths (<c>FilterCandidates</c> + <c>AddCandidates</c>); the extension chooser is not weight-counter based, so short loops are never resolved by it.</summary>
        internal sealed class TrustedContigsExtender : LoopDetectingExtender
        {
            private readonly TrustedContigsChooser _chooser;

            public TrustedContigsExtender(PeGraph g, PeCoverMap map, TrustedContigsChooser chooser, bool investigateShortLoops, long isz)
                : base(g, map, investigateShortLoops, isz) { _chooser = chooser; }

            protected override bool CanInvestigateShortLoop => false;
            protected override bool ResolveShortLoop(PePath path) => false;

            protected override bool SimpleStep(PePath path)
            {
                if (path.Size == 0) return false;
                var cands = _chooser.Filter(path);
                if (cands.Count != 1) return false;
                var (e, d, seq) = cands[0];
                return TryUseEdge(path, e, new Gap(d, 0, 0, true, seq));
            }
        }

        // ------------------------------------------------------------------ LongReadsLibConnectionCondition
        /// <summary><c>LongReadsLibConnectionCondition(graph, lib_index, min_read_count = 2, cov_map)</c>: two unique edges are connected when contig paths pass through both with no other unique edge between them.</summary>
        internal sealed class LongReadsLibConnectionCondition : PeMate.IConnectionCondition
        {
            private readonly PeCoverMap _cov;
            private readonly double _minReadCount;

            public LongReadsLibConnectionCondition(int minReadCount, PeCoverMap cov) { _minReadCount = minReadCount; _cov = cov; }

            private static bool CheckPath(PePath path, int e1, int e2)
            {
                var pos1 = path.FindAll(e1);
                if (pos1.Count != 1) return false;
                var pos2 = path.FindAll(e2);
                if (pos2.Count != 1) return false;
                return pos1[0] != path.Size - 1;
            }

            public SortedDictionary<int, double> ConnectedWith(int e, PeMate.UniqueStorage storage)
            {
                var res = new SortedDictionary<int, double>();
                foreach (var path in _cov.Covering(e))
                {
                    var pos1 = path.FindAll(e);
                    if (pos1.Count != 1) continue;
                    int pos = pos1[0] + 1;
                    while (pos < path.Size)
                    {
                        if (storage.IsUnique(path.At(pos)))
                        {
                            if (CheckPath(path, path.At(pos1[0]), path.At(pos)))
                                res[path.At(pos)] = res.GetValueOrDefault(path.At(pos)) + path.Weight;
                            break;
                        }

                        pos++;
                    }
                }

                foreach (int key in res.Where(kv => kv.Value < _minReadCount).Select(kv => kv.Key).ToList()) res.Remove(key);
                return res;
            }

            public int GetMedianGap(int e1, int e2)
            {
                var h = new List<(int D, double W)>();
                foreach (var path in _cov.Covering(e1))
                {
                    if (!CheckPath(path, e1, e2)) continue;
                    int p1 = path.FindAll(e1)[0], p2 = path.FindAll(e2)[0];
                    h.Add(((int)(path.LengthAt(p1 + 1) - path.LengthAt(p2)), path.Weight));
                }

                h.Sort(static (a, b) => a.D != b.D ? a.D.CompareTo(b.D) : a.W.CompareTo(b.W));
                double sum = 0, sum2 = 0;
                foreach (var x in h) sum += x.W;
                int i = 0;
                for (; i < h.Count; i++)
                {
                    sum2 += h[i].W;
                    if (sum2 * 2 > sum) break;
                }

                return h.Count == 0 ? 0 : h[Math.Min(i, h.Count - 1)].D;
            }
        }
    }
}
