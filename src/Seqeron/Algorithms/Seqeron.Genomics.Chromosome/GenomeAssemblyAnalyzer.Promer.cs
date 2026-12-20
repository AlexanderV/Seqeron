using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Chromosome;

// promer (MUMmer 4) stages 2-4: protein match finder, mgaps clustering in amino-acid space, postpro extension. Sources opened as text
// (raw.githubusercontent.com, nothing built or run): scripts/promer.pl (driver and defaults), src/essaMEM/mummer.cpp + fasta.cpp +
// include/mummer/sparseSA.hpp (mummer: lower-cases both inputs, no -n, one reference record = 3-column output), src/tigr/mgaps_main.cc +
// mgaps.cc + include/mummer/mgaps.hh (mgaps -l -s -f; default -d 5), src/tigr/postpro.cc (main, extendClusters, extendBackward/Forward,
// getForwardTargetCluster, getReverseTargetAlignment, isShadowedCluster, parseDelta, flushAlignments, flushSyntenys, transC, refLen),
// include/mummer/sw_align.hh + src/tigr/sw_align.cc + include/mummer/sw_alignscore.hh (BLOSUM45/62/80, GOOD/OPEN/CONT scores),
// src/tigr/show-coords.cc (frame recovery from PROMER delta coordinates).
public static partial class GenomeAssemblyAnalyzer
{
    #region Public records

    /// <summary>promer options (defaults of <c>promer.pl</c> <c>%DEFAULT_PARAMETERS</c>).</summary>
    public sealed record PromerOptions
    {
        /// <summary><c>-l</c> minimum length of a single match, amino acids (6). At least 2 (postpro ignores matches of length 1).</summary>
        public int MinMatch { get; init; } = 6;
        /// <summary><c>-c</c> minimum cluster length, amino acids (20).</summary>
        public int MinCluster { get; init; } = 20;
        /// <summary><c>-g</c> maximum gap between two adjacent matches of a cluster, amino acids (30; <c>mgaps -s</c>).</summary>
        public int MaxGap { get; init; } = 30;
        /// <summary><c>-d</c> diagonal difference separation factor (0.11; <c>mgaps -f</c>).</summary>
        public double DiagonalFactor { get; init; } = 0.11;
        /// <summary>Fixed diagonal difference of <c>mgaps -d</c>; <c>promer.pl</c> does not pass it, so the <c>mgaps</c> default 5 applies (no promer option).</summary>
        public int DiagonalDifference { get; init; } = 5;
        /// <summary><c>-b</c> break length of the extension, amino acids (60; 1..10000).</summary>
        public int BreakLength { get; init; } = 60;
        /// <summary><c>-x</c> alignment matrix: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80.</summary>
        public int Matrix { get; init; } = 2;
        /// <summary><c>-m</c> maximum bookend masking length, amino acids (8).</summary>
        public int MaskLength { get; init; } = 8;
        /// <summary><c>--mum</c>: anchors unique in both the reference and the query frame instead of unique in the reference (<c>--mumreference</c>, default). Conflicts with <see cref="MaxMatch"/>.</summary>
        public bool UniqueInBoth { get; init; }
        /// <summary><c>--maxmatch</c>: all maximal exact matches regardless of uniqueness. Conflicts with <see cref="UniqueInBoth"/>.</summary>
        public bool MaxMatch { get; init; }
        /// <summary>false = <c>--noextend</c> (<c>postpro -e</c>): only connect the matches inside each cluster.</summary>
        public bool Extend { get; init; } = true;
        /// <summary>false = <c>--nooptimize</c> (<c>postpro -t</c>): an extension reaching a sequence end stops at that end.</summary>
        public bool Optimize { get; init; } = true;
    }

    /// <summary>
    /// A match of the protein <c>mummer</c> run (one line of its output) between the translated, masked reference (all frames of all records
    /// concatenated, the <c>aaref</c> file) and one frame of a query (<c>aaqry</c> record <c>id.frame</c>).
    /// </summary>
    /// <param name="Query">Query record id.</param>
    /// <param name="QueryFrame">Query frame 1..6 (4..6 are the reverse strand).</param>
    /// <param name="ReferenceStart">1-based start in the concatenated reference translation.</param>
    /// <param name="QueryStart">1-based start in the masked query frame.</param>
    /// <param name="Length">Length in amino acids.</param>
    public sealed record PromerAnchor(string Query, int QueryFrame, int ReferenceStart, int QueryStart, int Length);

    /// <summary>One amino-acid match of a <see cref="PromerCluster"/>: starts are 1-based positions in the translation of the frame.</summary>
    public readonly record struct PromerClusterMatch(int ReferenceStart, int QueryStart, int Length);

    /// <summary>
    /// A cluster of <c>postpro</c> (<c>-d</c> output, the <c>.cluster</c> file): the matches of one mgaps cluster that lie in one reference record
    /// and one pair of frames. Frames are signed as in the cluster file: +1..+3 forward, −1..−3 reverse (frame 4..6).
    /// </summary>
    public sealed record PromerCluster(string Reference, string Query, int ReferenceLength, int QueryLength,
        int ReferenceFrame, int QueryFrame, IReadOnlyList<PromerClusterMatch> Matches);

    /// <summary>
    /// A promer alignment (one alignment of a PROMER <c>.delta</c> file): coordinates in DNA (1-based, inclusive, <c>start &gt; end</c> on the
    /// reverse strand of either sequence), delta values in amino acids (1 delta step = 3 nucleotides).
    /// </summary>
    /// <param name="Reference">Reference record id.</param>
    /// <param name="Query">Query record id.</param>
    /// <param name="ReferenceLength">Reference record length in nucleotides.</param>
    /// <param name="QueryLength">Query record length in nucleotides.</param>
    /// <param name="ReferenceStart">First reference nucleotide (<c>sR</c>); on a reverse frame the larger coordinate.</param>
    /// <param name="ReferenceEnd">Last reference nucleotide (<c>eR</c>, the last base of the end codon).</param>
    /// <param name="QueryStart">First query nucleotide.</param>
    /// <param name="QueryEnd">Last query nucleotide.</param>
    /// <param name="Errors">Amino-acid mismatches plus indels (column 5).</param>
    /// <param name="SimilarityErrors">Positions scoring below 1 in the matrix plus indels (column 6).</param>
    /// <param name="NonAlphas">Stop / non-letter symbols met (column 7).</param>
    /// <param name="Delta">Delta values without the terminating 0 (as <see cref="NucmerAlignment.Delta"/>, in amino acids).</param>
    public sealed record PromerAlignment(
        string Reference, string Query, int ReferenceLength, int QueryLength,
        int ReferenceStart, int ReferenceEnd, int QueryStart, int QueryEnd,
        int Errors, int SimilarityErrors, int NonAlphas, IReadOnlyList<int> Delta)
    {
        /// <summary>Reference frame as <c>show-coords</c> recovers it from the coordinates: +1..+3, or −1..−3 when <c>ReferenceStart &gt; ReferenceEnd</c>.</summary>
        public int ReferenceFrame => PromerFrame(ReferenceStart, ReferenceEnd, ReferenceLength);

        /// <summary>Query frame (+1..+3 / −1..−3), see <see cref="ReferenceFrame"/>.</summary>
        public int QueryFrame => PromerFrame(QueryStart, QueryEnd, QueryLength);
    }

    /// <summary><c>show-coords</c> frame of a PROMER alignment: a reversed pair is reverse-complemented back (<c>revC</c>), the frame is <c>1 + (s + 2) % 3</c>.</summary>
    private static int PromerFrame(int start, int end, int length)
    {
        bool reverse = start > end;
        int s = reverse ? length - start + 1 : start;
        int f = 1 + (s + 2) % 3;
        return reverse ? -f : f;
    }

    #endregion

    #region promer public API

    /// <summary>
    /// The matches of the protein <c>mummer</c> run of <c>promer</c>: <c>mummer -mumreference|-mum|-maxmatch -l MinMatch aaref aaqry</c> where
    /// <c>aaref</c> is <see cref="FormatPromerPrepro"/> of the reference and every query frame is a record. Both texts are lower-cased by
    /// <c>mummer</c>; every symbol takes part in matching (the masks <c>X</c>/<c>O</c> are chosen so that they never match across the two files).
    /// </summary>
    /// <param name="reference">Reference records.</param>
    /// <param name="assembly">Query records.</param>
    /// <param name="options">promer options (<c>MinMatch</c>, match type, <c>MaskLength</c>).</param>
    /// <returns>Matches per query record in order, frames 1..6, each frame ordered by query position then reference position.</returns>
    public static IReadOnlyList<PromerAnchor> FindPromerAnchors(
        IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> assembly, PromerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var o = options ?? new PromerOptions();
        ValidatePromerOptions(o, options);
        var run = new PromerRun(reference, assembly, o);
        var result = new List<PromerAnchor>();
        run.EachFrame((q, frame, matches) =>
        {
            foreach (var m in matches)
                result.Add(new PromerAnchor(run.QueryIds[q], frame, m.Ref, m.Query, m.Len));
        });
        return result;
    }

    /// <summary>
    /// promer stages 1-3 and the cluster half of 4 (<c>promer --nodelta</c>, <c>postpro -d</c>): the mgaps clusters (<c>-l MinCluster -s MaxGap -f
    /// DiagonalFactor</c>, amino-acid space) split per reference record and frame pair, grouped per (reference, query) synteny and sorted by the
    /// first reference start (<c>extendClusters</c> sorts before it returns when no delta is wanted).
    /// </summary>
    public static IReadOnlyList<PromerCluster> FindPromerClusters(
        IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> assembly, PromerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var o = options ?? new PromerOptions();
        ValidatePromerOptions(o, options);
        var run = new PromerRun(reference, assembly, o);
        var result = new List<PromerCluster>();
        foreach (var syn in run.Syntenys())
        {
            foreach (var c in PromerSortClusters(syn.Clusters))
                result.Add(new PromerCluster(run.RefIds[syn.RefIdx], run.QueryIds[syn.QueryIdx], run.RefNtLen[syn.RefIdx], run.QueryNtLen[syn.QueryIdx],
                    PromerSignedFrame(c.FrameA), PromerSignedFrame(c.FrameB),
                    c.Matches.Select(m => new PromerClusterMatch((int)m.SA, (int)m.SB, (int)m.Len)).ToList()));
        }
        return result;
    }

    /// <summary>
    /// promer: translation, protein match finder, mgaps clustering and <c>postpro</c> extension; the alignments of the <c>.delta</c> file in file
    /// order (per query record, per reference record in order of first cluster, in cluster order).
    /// </summary>
    /// <remarks>
    /// <para>Every cluster is extended like <c>nucmer</c> clusters, but in amino-acid space with a BLOSUM matrix (<see cref="PromerOptions.Matrix"/>);
    /// the match gap test of <c>postpro</c> is <c>greater ≤ break_len || lesser·good + (greater − lesser)·cont_gap &gt; 0</c> (<c>postnuc</c> uses
    /// <c>&lt;</c> and <c>≥ 0</c>), and the shadow scan includes the first alignment. Clusters of different frames never fuse.</para>
    /// <para>Differences from the binary (documented): <c>std::sort</c> of the clusters is the libstdc++ introsort (<see cref="LibstdcxxSort"/>), so equal first reference starts
    /// order as in the binary. Ids are the first white-space delimited token (<c>Read_String</c>) and must be non-empty and unique.</para>
    /// </remarks>
    public static IReadOnlyList<PromerAlignment> PromerAlign(
        IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> assembly, PromerOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var o = options ?? new PromerOptions();
        ValidatePromerOptions(o, options);
        var run = new PromerRun(reference, assembly, o);
        var merger = new PromerMerger(o);
        var result = new List<PromerAlignment>();
        foreach (var syn in run.Syntenys())
        {
            var aligns = merger.ExtendClusters(syn.Clusters, run.RefSeq[syn.RefIdx], run.QuerySeq[syn.QueryIdx]);
            int refLen = run.RefNtLen[syn.RefIdx], qryLen = run.QueryNtLen[syn.QueryIdx];
            foreach (var a in aligns)
            {
                result.Add(new PromerAlignment(run.RefIds[syn.RefIdx], run.QueryIds[syn.QueryIdx], refLen, qryLen,
                    (int)PromerTransC(a.SA, a.FrameA, refLen), (int)PromerTransC(a.EA, a.FrameA, refLen) + (a.FrameA > 3 ? -2 : 2),
                    (int)PromerTransC(a.SB, a.FrameB, qryLen), (int)PromerTransC(a.EB, a.FrameB, qryLen) + (a.FrameB > 3 ? -2 : 2),
                    (int)a.Errors, (int)a.SimErrors, (int)a.NonAlphas, a.Delta.Select(d => (int)d).ToArray()));
            }
        }
        return result;
    }

    /// <summary>
    /// The <c>.delta</c> text of promer (<c>postpro</c> <c>flushAlignments</c>): <c>reference query</c> path line, the type line <c>PROMER</c>, one
    /// <c>&gt;ref qry lenR lenQ</c> record per (reference, query) synteny and the 7-column alignment lines with their delta lines ended by 0.
    /// </summary>
    public static string FormatPromerDelta(IEnumerable<PromerAlignment> alignments, string referencePath = "reference.fa", string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(alignments);
        var sb = new StringBuilder();
        sb.Append(referencePath).Append(' ').Append(queryPath).Append('\n').Append("PROMER\n");
        PromerAlignment? prev = null;
        foreach (var a in alignments)
        {
            if (prev == null || prev.Reference != a.Reference || prev.Query != a.Query)
                sb.Append('>').Append(a.Reference).Append(' ').Append(a.Query).Append(' ')
                  .Append(a.ReferenceLength.ToString(CultureInfo.InvariantCulture)).Append(' ')
                  .Append(a.QueryLength.ToString(CultureInfo.InvariantCulture)).Append('\n');
            prev = a;
            sb.Append(string.Join(' ', a.ReferenceStart, a.ReferenceEnd, a.QueryStart, a.QueryEnd, a.Errors, a.SimilarityErrors, a.NonAlphas)).Append('\n');
            foreach (var d in a.Delta)
                sb.Append(d.ToString(CultureInfo.InvariantCulture)).Append('\n');
            sb.Append("0\n");
        }

        return sb.ToString();
    }

    /// <summary>
    /// The <c>.cluster</c> text of promer <c>--nodelta</c> (<c>postpro -d</c> <c>flushSyntenys</c>): header lines, one <c>&gt;ref qry lenR lenQ</c> per
    /// synteny, one <c>%2d %2d</c> frame line per cluster (+1..+3 / −1..−3) and per match the DNA start in both sequences, the length in nucleotides
    /// (<c>len · 3</c>) and the gaps to the previous match (<c>-</c> for the first).
    /// </summary>
    public static string FormatPromerClusters(IEnumerable<PromerCluster> clusters, string referencePath = "reference.fa", string queryPath = "query.fa")
    {
        ArgumentNullException.ThrowIfNull(clusters);
        var sb = new StringBuilder();
        sb.Append(referencePath).Append(' ').Append(queryPath).Append('\n').Append("PROMER\n");
        PromerCluster? prev = null;
        foreach (var c in clusters)
        {
            if (prev == null || prev.Reference != c.Reference || prev.Query != c.Query)
                sb.Append('>').Append(c.Reference).Append(' ').Append(c.Query).Append(' ')
                  .Append(c.ReferenceLength.ToString(CultureInfo.InvariantCulture)).Append(' ')
                  .Append(c.QueryLength.ToString(CultureInfo.InvariantCulture)).Append('\n');
            prev = c;
            sb.Append(c.ReferenceFrame.ToString(CultureInfo.InvariantCulture).PadLeft(2)).Append(' ').Append(c.QueryFrame.ToString(CultureInfo.InvariantCulture).PadLeft(2)).Append('\n');
            int fa = c.ReferenceFrame > 0 ? c.ReferenceFrame : 3 - c.ReferenceFrame;
            int fb = c.QueryFrame > 0 ? c.QueryFrame : 3 - c.QueryFrame;
            for (int i = 0; i < c.Matches.Count; i++)
            {
                var m = c.Matches[i];
                sb.Append(PromerTransC(m.ReferenceStart, fa, c.ReferenceLength).ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append(' ')
                  .Append(PromerTransC(m.QueryStart, fb, c.QueryLength).ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append(' ')
                  .Append((m.Length * 3L).ToString(CultureInfo.InvariantCulture).PadLeft(6));
                if (i > 0)
                {
                    var p = c.Matches[i - 1];
                    sb.Append(' ').Append(((m.ReferenceStart - p.ReferenceStart - (long)p.Length) * 3).ToString(CultureInfo.InvariantCulture).PadLeft(6)).Append(' ')
                      .Append(((m.QueryStart - p.QueryStart - (long)p.Length) * 3).ToString(CultureInfo.InvariantCulture).PadLeft(6)).Append('\n');
                }
                else
                    sb.Append(' ').Append("-".PadLeft(6)).Append(' ').Append("-".PadLeft(6)).Append('\n');
            }
        }

        return sb.ToString();
    }

    #endregion

    #region promer internals

    private static int PromerSignedFrame(int frame) => frame > 3 ? -(frame - 3) : frame;

    /// <summary><c>transC</c>: amino-acid coordinate of frame <paramref name="frame"/> (1..6) to the nucleotide coordinate on the forward strand.</summary>
    private static long PromerTransC(long coord, int frame, long len)
        => frame > 3 ? len - (coord * 3 - (3 - (frame - 3))) + 1 : coord * 3 - (3 - frame);

    /// <summary><c>refLen</c>: length of the concatenated six frames of a record (with the appended X of each frame).</summary>
    private static long PromerRefLen(long ntLen) => (ntLen + 1) << 1;

    private static void ValidatePromerOptions(PromerOptions o, PromerOptions? options)
    {
        if (o.MinMatch < 2)
            throw new ArgumentOutOfRangeException(nameof(options), o.MinMatch, "MinMatch must be >= 2 (postpro ignores matches of length 1).");
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(o.MinCluster);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MaxGap);
        ArgumentOutOfRangeException.ThrowIfNegative(o.DiagonalDifference);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MaskLength);
        if (!(o.DiagonalFactor >= 0))
            throw new ArgumentOutOfRangeException(nameof(options), o.DiagonalFactor, "DiagonalFactor must be non-negative.");
        if (o.MaxMatch && o.UniqueInBoth)
            throw new ArgumentException("MaxMatch and UniqueInBoth conflict (promer: multiple matching algorithms selected).", nameof(options));
        if (o.Matrix is < 1 or > 3)
            throw new ArgumentOutOfRangeException(nameof(options), o.Matrix, "Matrix must be 1 (BLOSUM45), 2 (BLOSUM62) or 3 (BLOSUM80).");
        if (o.BreakLength < 1 || o.BreakLength > SwAligner.MaxAlignmentLength)
            throw new ArgumentOutOfRangeException(nameof(options), o.BreakLength, "BreakLength must be 1..10000.");
    }

    private sealed class PromerCl
    {
        public int FrameA, FrameB;
        public bool WasFused;
        public List<PostnucMatch> Matches = new();
    }

    private sealed class PromerAl
    {
        public int FrameA, FrameB;
        public long SA, SB, EA, EB;
        public List<long> Delta = new();
        public long DeltaApos, Errors, SimErrors, NonAlphas;
    }

    private sealed class PromerSyn
    {
        public int RefIdx, QueryIdx;
        public List<PromerCl> Clusters = new();
    }

    /// <summary>First white-space delimited token of a record id (<c>Read_String</c> <c>strtok</c>).</summary>
    private static string PromerId(string? id)
    {
        id ??= string.Empty;
        int i = 0;
        while (i < id.Length && char.IsWhiteSpace(id[i])) i++;
        int j = i;
        while (j < id.Length && !char.IsWhiteSpace(id[j])) j++;
        return id[i..j];
    }

    /// <summary>1-based amino-acid array of a translated frame (index 0 and Length + 1 are <c>'\0'</c>).</summary>
    private static char[] PromerFrameArray(string normalizedDna, int frame)
    {
        string aa = PromerTranslate(normalizedDna, frame);
        var c = new char[aa.Length + 2];
        aa.CopyTo(0, c, 1, aa.Length);
        return c;
    }

    /// <summary><c>sort (Clusters.begin( ), Clusters.end( ), AscendingClusterSort( ))</c> of <c>postpro.cc</c>: libstdc++ introsort on the first <c>sA</c> (ties as in a gcc build).</summary>
    private static List<PromerCl> PromerSortClusters(List<PromerCl> clusters)
    {
        var sorted = new List<PromerCl>(clusters);
        LibstdcxxSort.Sort(sorted, (x, y) => x.Matches[0].SA < y.Matches[0].SA);
        return sorted;
    }

    /// <summary>The first three promer stages for one reference set and query set.</summary>
    private sealed class PromerRun
    {
        public readonly List<string> RefIds = new(), QueryIds = new();
        public readonly List<string> RefNorm = new(), QueryNorm = new();
        public readonly List<int> RefNtLen = new(), QueryNtLen = new();
        public readonly List<string> RefSeq = new(), QuerySeq = new();
        private readonly PromerOptions _o;
        private readonly string _refText;

        public PromerRun(IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> assembly, PromerOptions o)
        {
            _o = o;
            Load(reference, RefIds, RefNorm, RefNtLen, "reference");
            Load(assembly, QueryIds, QueryNorm, QueryNtLen, "query");
            RefSeq.AddRange(RefNorm);
            QuerySeq.AddRange(QueryNorm);
            // prepro -r: every frame of every record translated and masked (X terminator), concatenated; mummer lower-cases.
            var sb = new StringBuilder();
            foreach (string seq in RefNorm)
                for (int f = 1; f <= 6; f++)
                    sb.Append(PromerMaskFrame(PromerTranslate(seq, f), true, o.MaskLength));
            _refText = SequenceCase.ToLowerAscii(sb.ToString());
        }

        private static void Load(IEnumerable<(string Id, string Sequence)> records, List<string> ids, List<string> norm, List<int> lens, string what)
        {
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (rawId, seq) in records)
            {
                string id = PromerId(rawId);
                if (id.Length == 0)
                    throw new ArgumentException($"A {what} record has an empty id.");
                if (!seen.Add(id))
                    throw new ArgumentException($"Duplicate {what} record id '{id}'.");
                string n = PromerReadString(seq);
                ids.Add(id);
                norm.Add(n);
                lens.Add(n.Length);
            }
        }

        /// <summary>Runs mummer for every query frame and passes the raw matches (reference start, query start, length), 1-based.</summary>
        public void EachFrame(Action<int, int, List<(int Ref, int Query, int Len)>> action)
        {
            if (RefIds.Count == 0)
                return;
            var tree = global::SuffixTree.SuffixTree.Build(_refText);
            var uniqueness = _o.UniqueInBoth ? global::SuffixTree.MumUniqueness.Both : global::SuffixTree.MumUniqueness.Reference;
            for (int q = 0; q < QueryIds.Count; q++)
            {
                for (int frame = 1; frame <= 6; frame++)
                {
                    string text = SequenceCase.ToLowerAscii(PromerMaskFrame(PromerTranslate(QueryNorm[q], frame), false, _o.MaskLength));
                    IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> ms = [];
                    if (_refText.Length >= _o.MinMatch && text.Length >= _o.MinMatch)
                        ms = _o.MaxMatch ? tree.FindMaximalExactMatches(text, _o.MinMatch) : tree.FindMaximalUniqueMatches(text, _o.MinMatch, uniqueness);
                    action(q, frame, ms.Select(m => (m.PositionInText + 1, m.PositionInQuery + 1, m.Length)).ToList());
                }
            }
        }

        /// <summary>
        /// mgaps over every query frame record, then <c>postpro</c> <c>main</c>: each match is mapped back to (reference record, frame, position),
        /// a new cluster starts whenever the reference record or either frame changes or mgaps starts a new cluster (<c>#</c> line); clusters are
        /// collected per (reference record, query record) synteny in order of first appearance.
        /// </summary>
        public List<PromerSyn> Syntenys()
        {
            var all = new List<PromerSyn>();
            var clusterer = new MgapsClusterer(_o.DiagonalDifference, _o.MaxGap, _o.MinCluster, _o.DiagonalFactor);
            var perQuery = new Dictionary<int, List<(int Frame, List<List<(int Start1, int Start2, int Len)>> Chains)>>();
            EachFrame((q, frame, matches) =>
            {
                if (!perQuery.TryGetValue(q, out var list))
                    perQuery[q] = list = new();
                list.Add((frame, clusterer.Cluster(matches)));
            });

            for (int q = 0; q < QueryIds.Count; q++)
            {
                if (!perQuery.TryGetValue(q, out var frames))
                    continue;
                var syntenys = new List<PromerSyn>();
                PromerSyn? cur = null;
                int idA = -1, frameA = 0, frameB = 0;
                bool prevWasHeader;
                foreach (var (fB, chains) in frames)
                {
                    foreach (var chain in chains)
                    {
                        prevWasHeader = true; // '#' (or the header line for the first cluster)
                        foreach (var (s1, s2, len) in chain)
                        {
                            if (!Locate(s1, len, out int seqi, out int fA, out long sA))
                                continue; // "A MUM was found extending beyond the boundry": postpro warns and skips the match
                            if (cur == null || idA != seqi || frameA != fA || frameB != fB)
                            {
                                cur = syntenys.Find(s => s.RefIdx == seqi);
                                if (cur == null)
                                {
                                    cur = new PromerSyn { RefIdx = seqi, QueryIdx = q };
                                    syntenys.Add(cur);
                                }

                                idA = seqi;
                                frameA = fA;
                                frameB = fB;
                                cur.Clusters.Add(new PromerCl { FrameA = fA, FrameB = fB });
                            }
                            else if (prevWasHeader)
                                cur.Clusters.Add(new PromerCl { FrameA = fA, FrameB = fB });

                            if (len > 1)
                                cur.Clusters[^1].Matches.Add(new PostnucMatch(sA, s2, len));
                            prevWasHeader = false;
                        }
                    }
                }

                all.AddRange(syntenys.Where(s => s.Clusters.Count > 0));
            }

            return all;
        }

        /// <summary>The coordinate remapping of <c>postpro</c> <c>main</c>; false when the match crosses a frame or record boundary.</summary>
        private bool Locate(long pooledStart, long len, out int seqi, out int frame, out long sA)
        {
            seqi = 0;
            frame = 0;
            sA = pooledStart;
            while (seqi < RefNtLen.Count && sA > PromerRefLen(RefNtLen[seqi]))
            {
                sA -= PromerRefLen(RefNtLen[seqi]);
                seqi++;
            }

            if (seqi >= RefNtLen.Count)
                return false;
            long n = RefNtLen[seqi];
            int i = 0;
            while (i < 6 && sA > (n - (i % 3)) / 3 + 1)
            {
                sA -= (n - (i % 3)) / 3 + 1;
                i++;
            }

            if (i >= 6)
                return false;
            frame = i + 1;
            if (sA + len - 1 > (n - ((frame - 1) % 3)) / 3 + 1 || sA <= 0)
                return false;
            return sA + len - 1 <= PromerRefLen(n);
        }
    }

    /// <summary>Port of <c>postpro</c> <c>extendClusters</c> and its helpers (<c>DO_DELTA</c> = true).</summary>
    private sealed class PromerMerger
    {
        private readonly bool _extend, _toSeqEnd;
        private readonly SwAligner _aligner;

        public PromerMerger(PromerOptions o)
        {
            _extend = o.Extend;
            _toSeqEnd = !o.Optimize;
            _aligner = new SwAligner(o.BreakLength, 0, o.Matrix);
        }

        public List<PromerAl> ExtendClusters(List<PromerCl> unsorted, string aDna, string bDna)
        {
            var clusters = PromerSortClusters(unsorted);
            unsorted.Clear();
            unsorted.AddRange(clusters);
            var alignments = new List<PromerAl>();
            var aArr = new char[7][];
            var bArr = new char[7][];
            var aLen = new long[7];
            var bLen = new long[7];
            for (int i = 0; i < 6; i++)
            {
                aLen[i + 1] = (aDna.Length - (i % 3)) / 3;
                bLen[i + 1] = (bDna.Length - (i % 3)) / 3;
            }

            bool targetReached = false;
            int currAp = 0;
            int targetCp = clusters.Count;
            int prevCp = 0, currCp = 0;

            while (currCp < clusters.Count)
            {
                var cur = clusters[currCp];
                if (_extend && !targetReached && (cur.WasFused || IsShadowedCluster(cur, alignments, currAp)))
                {
                    cur.WasFused = true;
                    currCp = ++prevCp;
                    continue;
                }

                if (aArr[cur.FrameA] == null)
                {
                    aArr[cur.FrameA] = PromerFrameArray(aDna, cur.FrameA);
                    aLen[cur.FrameA] = aArr[cur.FrameA].Length - 2;
                }

                if (bArr[cur.FrameB] == null)
                {
                    bArr[cur.FrameB] = PromerFrameArray(bDna, cur.FrameB);
                    bLen[cur.FrameB] = bArr[cur.FrameB].Length - 2;
                }

                char[] a = aArr[cur.FrameA], b = bArr[cur.FrameB];
                for (int mp = 0; mp < cur.Matches.Count; mp++)
                {
                    var m = cur.Matches[mp];
                    if (targetReached)
                    {
                        var ca = alignments[currAp];
                        if (ca.EA != m.SA || ca.EB != m.SB)
                        {
                            if (mp >= cur.Matches.Count - 1)
                                throw new InvalidOperationException("promer: target match does not exist.");
                            continue;
                        }

                        ca.EA += m.Len - 1;
                        ca.EB += m.Len - 1;
                    }
                    else
                    {
                        alignments.Add(new PromerAl
                        {
                            FrameA = cur.FrameA, FrameB = cur.FrameB, SA = m.SA, SB = m.SB, EA = m.SA + m.Len - 1, EB = m.SB + m.Len - 1,
                        });
                        currAp = alignments.Count - 1;
                        if (_extend || mp != 0)
                        {
                            int targetAp = GetReverseTargetAlignment(alignments, currAp);
                            if (ExtendBackward(alignments, currAp, targetAp, a, b))
                                currAp = targetAp;
                        }
                    }

                    uint m_o = SwAligner.ForwardAlign;
                    if (mp < cur.Matches.Count - 1)
                    {
                        targetReached = ExtendForward(alignments[currAp], a, cur.Matches[mp + 1].SA, b, cur.Matches[mp + 1].SB, m_o);
                    }
                    else if (_extend)
                    {
                        long targetA = aLen[cur.FrameA], targetB = bLen[cur.FrameB];
                        targetCp = GetForwardTargetCluster(clusters, currCp, ref targetA, ref targetB);
                        if (targetCp == clusters.Count)
                        {
                            m_o |= SwAligner.OptimalBit;
                            if (_toSeqEnd)
                                m_o |= SwAligner.SeqEndBit;
                        }

                        targetReached = ExtendForward(alignments[currAp], a, targetA, b, targetB, m_o);
                    }
                }

                if (targetCp == clusters.Count)
                    targetReached = false;
                cur.WasFused = true;
                currCp = targetReached ? targetCp : ++prevCp;
            }

            ParseDelta(alignments, aArr, bArr, aDna, bDna);
            return alignments;
        }

        /// <summary><c>isShadowedCluster</c>: scans alignments Ap, Ap-1, ... 0 (postpro includes the first alignment).</summary>
        private static bool IsShadowedCluster(PromerCl cc, List<PromerAl> alignments, int ap)
        {
            long sA = cc.Matches[0].SA;
            long eA = cc.Matches[^1].SA + cc.Matches[^1].Len - 1;
            long sB = cc.Matches[0].SB;
            long eB = cc.Matches[^1].SB + cc.Matches[^1].Len - 1;
            if (alignments.Count > 0)
            {
                for (int i = ap; i >= 0; i--)
                {
                    var al = alignments[i];
                    if (al.FrameA == cc.FrameA && al.FrameB == cc.FrameB && al.EA >= eA && al.EB >= eB && al.SA <= sA && al.SB <= sB)
                        return true;
                }
            }

            return false;
        }

        private bool ExtendBackward(List<PromerAl> alignments, int currAp, int targetAp, char[] a, char[] b)
        {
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

            bool targetReached = _aligner.Engine(a, cur.SA, ref targetA, b, cur.SB, ref targetB, null, m_o);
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

        private bool ExtendForward(PromerAl cur, char[] a, long targetA, char[] b, long targetB, uint m_o)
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
                    throw new InvalidOperationException($"promer: failed to merge alignments at position {cur.EA}.");
                for (int k = di; k < cur.Delta.Count; k++)
                    cur.DeltaApos += cur.Delta[k] > 0 ? cur.Delta[k] : Math.Abs(cur.Delta[k]) - 1;
            }

            cur.EA = targetA;
            cur.EB = targetB;
            return targetReached;
        }

        /// <summary><c>getForwardTargetCluster</c> of postpro: same frames, <c>greater ≤ break_len || lesser·good + (greater − lesser)·cont &gt; 0</c>.</summary>
        private int GetForwardTargetCluster(List<PromerCl> clusters, int currCp, ref long targetA, ref long targetB)
        {
            var cc = clusters[currCp];
            long sA = cc.Matches[^1].SA + cc.Matches[^1].Len - 1;
            long sB = cc.Matches[^1].SB + cc.Matches[^1].Len - 1;
            long dist = Math.Min(targetA - sA, targetB - sB);
            int cp = clusters.Count;
            for (int cip = currCp + 1; cip < clusters.Count; cip++)
            {
                var ci = clusters[cip];
                if (cc.FrameA != ci.FrameA || cc.FrameB != ci.FrameB)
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

                    if (greater <= _aligner.BreakLength || lesser * _aligner.Good + (greater - lesser) * _aligner.ContGap > 0)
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

        /// <summary><c>getReverseTargetAlignment</c> of postpro; returns alignments.Count when none.</summary>
        private int GetReverseTargetAlignment(List<PromerAl> alignments, int currAp)
        {
            var cur = alignments[currAp];
            long sA = cur.SA, sB = cur.SB;
            long dist = Math.Min(sA, sB);
            int ap = alignments.Count;
            for (int aip = currAp - 1; aip >= 0; aip--)
            {
                var al = alignments[aip];
                if (cur.FrameA != al.FrameA || cur.FrameB != al.FrameB)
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

                    if (greater <= _aligner.BreakLength || lesser * _aligner.Good + (greater - lesser) * _aligner.ContGap > 0)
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

        /// <summary><c>parseDelta</c> of postpro (matrix scores through <c>aligner.match_score</c>).</summary>
        private void ParseDelta(List<PromerAl> alignments, char[][] aArr, char[][] bArr, string aDna, string bDna)
        {
            foreach (var al in alignments)
            {
                char[] a = aArr[al.FrameA] ??= PromerFrameArray(aDna, al.FrameA);
                char[] b = bArr[al.FrameB] ??= PromerFrameArray(bDna, al.FrameB);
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
                    if (1 > _aligner.Score(c1, c2))
                        simErrors++;
                    if (c1 != c2)
                        errors++;
                }

                foreach (long raw in al.Delta)
                {
                    long delta = Math.Abs(raw);
                    long i;
                    for (i = 1; i < delta; i++)
                        Score(a[apos++], b[bpos++]);
                    remain -= i - 1;
                    errors++;
                    simErrors++;
                    if (raw > 0)
                    {
                        if (!SwAligner.IsAlpha(a[apos++]))
                            nonAlphas++;
                        remain--;
                    }
                    else
                    {
                        if (!SwAligner.IsAlpha(b[bpos++]))
                            nonAlphas++;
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

    #region promer scoring (sw_alignscore.hh)

    private static readonly int[] PromerGoodScore = [3, 10, 8, 8];
    private static readonly int[] PromerContGapScore = [-7, -1, -1, -1];

    /// <summary><c>MATCH_SCORE[matrix][26][26]</c> of sw_alignscore.hh, row-major, letters A..Z (index 0 unused: the nucleotide matrix lives in <see cref="SwAligner.MatchScore"/>).</summary>
    private static readonly int[][] PromerMatrices =
    [
        [],
        [ // BLOSUM45
            5, -1, -1, -2, -1, -2, 0, -2, -1, 0, -1, -1, -1, -1, -5, -1, -1, -2, 1, 0, 0, 0, -2, 0, -2, -1,
            -1, 4, -2, 5, 1, -3, -1, 0, -3, -1, 0, -3, -2, 4, -5, -2, 0, -1, 0, 0, -1, -3, -4, -1, -2, 2,
            -1, -2, 12, -3, -3, -2, -3, -3, -3, -2, -3, -2, -2, -2, -5, -4, -3, -3, -1, -1, -2, -1, -5, -2, -3, -3,
            -2, 5, -3, 7, 2, -4, -1, 0, -4, -1, 0, -3, -3, 2, -5, -1, 0, -1, 0, -1, -1, -3, -4, -1, -2, 1,
            -1, 1, -3, 2, 6, -3, -2, 0, -3, -1, 1, -2, -2, 0, -5, 0, 2, 0, 0, -1, -1, -3, -3, -1, -2, 4,
            -2, -3, -2, -4, -3, 8, -3, -2, 0, -1, -3, 1, 0, -2, -5, -3, -4, -2, -2, -1, -1, 0, 1, -1, 3, -3,
            0, -1, -3, -1, -2, -3, 7, -2, -4, -1, -2, -3, -2, 0, -5, -2, -2, -2, 0, -2, -1, -3, -2, -1, -3, -2,
            -2, 0, -3, 0, 0, -2, -2, 10, -3, -1, -1, -2, 0, 1, -5, -2, 1, 0, -1, -2, -1, -3, -3, -1, 2, 0,
            -1, -3, -3, -4, -3, 0, -4, -3, 5, -1, -3, 2, 2, -2, -5, -2, -2, -3, -2, -1, -1, 3, -2, -1, 0, -3,
            0, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -5, -1, -1, -1, 0, 0, -1, -1, -2, -1, -1, -1,
            -1, 0, -3, 0, 1, -3, -2, -1, -3, -1, 5, -3, -1, 0, -5, -1, 1, 3, -1, -1, -1, -2, -2, -1, -1, 1,
            -1, -3, -2, -3, -2, 1, -3, -2, 2, -1, -3, 5, 2, -3, -5, -3, -2, -2, -3, -1, -1, 1, -2, -1, 0, -2,
            -1, -2, -2, -3, -2, 0, -2, 0, 2, -1, -1, 2, 6, -2, -5, -2, 0, -1, -2, -1, -1, 1, -2, -1, 0, -1,
            -1, 4, -2, 2, 0, -2, 0, 1, -2, -1, 0, -3, -2, 6, -5, -2, 0, 0, 1, 0, -1, -3, -4, -1, -2, 0,
            -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, 4, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5,
            -1, -2, -4, -1, 0, -3, -2, -2, -2, -1, -1, -3, -2, -2, -5, 9, -1, -2, -1, -1, -1, -3, -3, -1, -3, -1,
            -1, 0, -3, 0, 2, -4, -2, 1, -2, -1, 1, -2, 0, 0, -5, -1, 6, 1, 0, -1, -1, -3, -2, -1, -1, 4,
            -2, -1, -3, -1, 0, -2, -2, 0, -3, -1, 3, -2, -1, 0, -5, -2, 1, 7, -1, -1, -1, -2, -2, -1, -1, 0,
            1, 0, -1, 0, 0, -2, 0, -1, -2, 0, -1, -3, -2, 1, -5, -1, 0, -1, 4, 2, 0, -1, -4, 0, -2, 0,
            0, 0, -1, -1, -1, -1, -2, -2, -1, 0, -1, -1, -1, 0, -5, -1, -1, -1, 2, 5, 0, 0, -3, 0, -1, -1,
            0, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -5, -1, -1, -1, 0, 0, -1, -1, -2, -1, -1, -1,
            0, -3, -1, -3, -3, 0, -3, -3, 3, -1, -2, 1, 1, -3, -5, -3, -3, -2, -1, 0, -1, 5, -3, -1, -1, -3,
            -2, -4, -5, -4, -3, 1, -2, -3, -2, -2, -2, -2, -2, -4, -5, -3, -2, -2, -4, -3, -2, -3, 15, -2, 3, -2,
            0, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -5, -1, -1, -1, 0, 0, -1, -1, -2, -1, -1, -1,
            -2, -2, -3, -2, -2, 3, -3, 2, 0, -1, -1, 0, 0, -2, -5, -3, -1, -1, -2, -1, -1, -1, 3, -1, 8, -2,
            -1, 2, -3, 1, 4, -3, -2, 0, -3, -1, 1, -2, -1, 0, -5, -1, 4, 0, 0, -1, -1, -3, -2, -1, -2, 4
        ],
        [ // BLOSUM62
            4, -2, 0, -2, -1, -2, 0, -2, -1, 0, -1, -1, -1, -2, -4, -1, -1, -1, 1, 0, 0, 0, -3, 0, -2, -1,
            -2, 4, -3, 4, 1, -3, -1, 0, -3, -1, 0, -4, -3, 3, -4, -2, 0, -1, 0, -1, -1, -3, -4, -1, -3, 1,
            0, -3, 9, -3, -4, -2, -3, -3, -1, -2, -3, -1, -1, -3, -4, -3, -3, -3, -1, -1, -2, -1, -2, -2, -2, -3,
            -2, 4, -3, 6, 2, -3, -1, -1, -3, -1, -1, -4, -3, 1, -4, -1, 0, -2, 0, -1, -1, -3, -4, -1, -3, 1,
            -1, 1, -4, 2, 5, -3, -2, 0, -3, -1, 1, -3, -2, 0, -4, -1, 2, 0, 0, -1, -1, -2, -3, -1, -2, 4,
            -2, -3, -2, -3, -3, 6, -3, -1, 0, -1, -3, 0, 0, -3, -4, -4, -3, -3, -2, -2, -1, -1, 1, -1, 3, -3,
            0, -1, -3, -1, -2, -3, 6, -2, -4, -1, -2, -4, -3, 0, -4, -2, -2, -2, 0, -2, -1, -3, -2, -1, -3, -2,
            -2, 0, -3, -1, 0, -1, -2, 8, -3, -1, -1, -3, -2, 1, -4, -2, 0, 0, -1, -2, -1, -3, -2, -1, 2, 0,
            -1, -3, -1, -3, -3, 0, -4, -3, 4, -1, -3, 2, 1, -3, -4, -3, -3, -3, -2, -1, -1, 3, -3, -1, -1, -3,
            0, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -4, -2, -1, -1, 0, 0, -1, -1, -2, -1, -1, -1,
            -1, 0, -3, -1, 1, -3, -2, -1, -3, -1, 5, -2, -1, 0, -4, -1, 1, 2, 0, -1, -1, -2, -3, -1, -2, 1,
            -1, -4, -1, -4, -3, 0, -4, -3, 2, -1, -2, 4, 2, -3, -4, -3, -2, -2, -2, -1, -1, 1, -2, -1, -1, -3,
            -1, -3, -1, -3, -2, 0, -3, -2, 1, -1, -1, 2, 5, -2, -4, -2, 0, -1, -1, -1, -1, 1, -1, -1, -1, -1,
            -2, 3, -3, 1, 0, -3, 0, 1, -3, -1, 0, -3, -2, 6, -4, -2, 0, 0, 1, 0, -1, -3, -4, -1, -2, 0,
            -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,
            -1, -2, -3, -1, -1, -4, -2, -2, -3, -2, -1, -3, -2, -2, -4, 7, -1, -2, -1, -1, -2, -2, -4, -2, -3, -1,
            -1, 0, -3, 0, 2, -3, -2, 0, -3, -1, 1, -2, 0, 0, -4, -1, 5, 1, 0, -1, -1, -2, -2, -1, -1, 3,
            -1, -1, -3, -2, 0, -3, -2, 0, -3, -1, 2, -2, -1, 0, -4, -2, 1, 5, -1, -1, -1, -3, -3, -1, -2, 0,
            1, 0, -1, 0, 0, -2, 0, -1, -2, 0, 0, -2, -1, 1, -4, -1, 0, -1, 4, 1, 0, -2, -3, 0, -2, 0,
            0, -1, -1, -1, -1, -2, -2, -2, -1, 0, -1, -1, -1, 0, -4, -1, -1, -1, 1, 5, 0, 0, -2, 0, -2, -1,
            0, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -4, -2, -1, -1, 0, 0, -1, -1, -2, -1, -1, -1,
            0, -3, -1, -3, -2, -1, -3, -3, 3, -1, -2, 1, 1, -3, -4, -2, -2, -3, -2, 0, -1, 4, -3, -1, -1, -2,
            -3, -4, -2, -4, -3, 1, -2, -2, -3, -2, -3, -2, -1, -4, -4, -4, -2, -3, -3, -2, -2, -3, 11, -2, 2, -3,
            0, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -4, -2, -1, -1, 0, 0, -1, -1, -2, -1, -1, -1,
            -2, -3, -2, -3, -2, 3, -3, 2, -1, -1, -2, -1, -1, -2, -4, -3, -1, -2, -2, -2, -1, -1, 2, -1, 7, -2,
            -1, 1, -3, 1, 4, -3, -2, 0, -3, -1, 1, -3, -1, 0, -4, -1, 3, 0, 0, -1, -1, -2, -3, -1, -2, 4
        ],
        [ // BLOSUM80
            5, -2, -1, -2, -1, -3, 0, -2, -2, -1, -1, -2, -1, -2, -6, -1, -1, -2, 1, 0, -1, 0, -3, -1, -2, -1,
            -2, 4, -4, 4, 1, -4, -1, -1, -4, -2, -1, -4, -3, 4, -6, -2, 0, -2, 0, -1, -2, -4, -5, -2, -3, 0,
            -1, -4, 9, -4, -5, -3, -4, -4, -2, -3, -4, -2, -2, -3, -6, -4, -4, -4, -2, -1, -3, -1, -3, -3, -3, -4,
            -2, 4, -4, 6, 1, -4, -2, -2, -4, -2, -1, -5, -4, 1, -6, -2, -1, -2, -1, -1, -2, -4, -6, -2, -4, 1,
            -1, 1, -5, 1, 6, -4, -3, 0, -4, -1, 1, -4, -2, -1, -6, -2, 2, -1, 0, -1, -1, -3, -4, -1, -3, 4,
            -3, -4, -3, -4, -4, 6, -4, -2, -1, -2, -4, 0, 0, -4, -6, -4, -4, -4, -3, -2, -2, -1, 0, -2, 3, -4,
            0, -1, -4, -2, -3, -4, 6, -3, -5, -2, -2, -4, -4, -1, -6, -3, -2, -3, -1, -2, -2, -4, -4, -2, -4, -3,
            -2, -1, -4, -2, 0, -2, -3, 8, -4, -2, -1, -3, -2, 0, -6, -3, 1, 0, -1, -2, -2, -4, -3, -2, 2, 0,
            -2, -4, -2, -4, -4, -1, -5, -4, 5, -2, -3, 1, 1, -4, -6, -4, -3, -3, -3, -1, -2, 3, -3, -2, -2, -4,
            -1, -2, -3, -2, -1, -2, -2, -2, -2, -1, -1, -2, -1, -1, -6, -2, -1, -1, -1, -1, -1, -1, -3, -1, -2, -1,
            -1, -1, -4, -1, 1, -4, -2, -1, -3, -1, 5, -3, -2, 0, -6, -1, 1, 2, -1, -1, -1, -3, -4, -1, -3, 1,
            -2, -4, -2, -5, -4, 0, -4, -3, 1, -2, -3, 4, 2, -4, -6, -3, -3, -3, -3, -2, -2, 1, -2, -2, -2, -3,
            -1, -3, -2, -4, -2, 0, -4, -2, 1, -1, -2, 2, 6, -3, -6, -3, 0, -2, -2, -1, -1, 1, -2, -1, -2, -2,
            -2, 4, -3, 1, -1, -4, -1, 0, -4, -1, 0, -4, -3, 6, -6, -3, 0, -1, 0, 0, -1, -4, -4, -1, -3, 0,
            -6, -6, -6, -6, -6, -6, -6, -6, -6, -6, -6, -6, -6, -6, 4, -6, -6, -6, -6, -6, -6, -6, -6, -6, -6, -6,
            -1, -2, -4, -2, -2, -4, -3, -3, -4, -2, -1, -3, -3, -3, -6, 8, -2, -2, -1, -2, -2, -3, -5, -2, -4, -2,
            -1, 0, -4, -1, 2, -4, -2, 1, -3, -1, 1, -3, 0, 0, -6, -2, 6, 1, 0, -1, -1, -3, -3, -1, -2, 3,
            -2, -2, -4, -2, -1, -4, -3, 0, -3, -1, 2, -3, -2, -1, -6, -2, 1, 6, -1, -1, -1, -3, -4, -1, -3, 0,
            1, 0, -2, -1, 0, -3, -1, -1, -3, -1, -1, -3, -2, 0, -6, -1, 0, -1, 5, 1, -1, -2, -4, -1, -2, 0,
            0, -1, -1, -1, -1, -2, -2, -2, -1, -1, -1, -2, -1, 0, -6, -2, -1, -1, 1, 5, -1, 0, -4, -1, -2, -1,
            -1, -2, -3, -2, -1, -2, -2, -2, -2, -1, -1, -2, -1, -1, -6, -2, -1, -1, -1, -1, -1, -1, -3, -1, -2, -1,
            0, -4, -1, -4, -3, -1, -4, -4, 3, -1, -3, 1, 1, -4, -6, -3, -3, -3, -2, 0, -1, 4, -3, -1, -2, -3,
            -3, -5, -3, -6, -4, 0, -4, -3, -3, -3, -4, -2, -2, -4, -6, -5, -3, -4, -4, -4, -3, -3, 11, -3, 2, -4,
            -1, -2, -3, -2, -1, -2, -2, -2, -2, -1, -1, -2, -1, -1, -6, -2, -1, -1, -1, -1, -1, -1, -3, -1, -2, -1,
            -2, -3, -3, -4, -3, 3, -4, 2, -2, -2, -3, -2, -2, -3, -6, -4, -2, -3, -2, -2, -2, -2, 2, -2, 7, -3,
            -1, 0, -4, 1, 4, -4, -3, 0, -4, -1, 1, -3, -2, 0, -6, -2, 3, 0, 0, -1, -1, -3, -4, -1, -3, 4
        ]
    ];

    #endregion
}
