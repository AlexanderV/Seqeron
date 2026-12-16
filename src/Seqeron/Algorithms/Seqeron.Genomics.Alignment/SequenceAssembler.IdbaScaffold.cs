namespace Seqeron.Genomics.Alignment;

/// <summary>Parameters of IDBA-UD's scaffolding stage (<c>idba_ud.cpp Scaffold</c>).</summary>
/// <param name="MinPairs">IDBA <c>--min_pairs</c> (default 3): an edge needs at least this many read pairs (<c>FilterEdges(min_pairs, sd × 4)</c>).</param>
/// <param name="MinContigLength">IDBA <c>--min_contig</c> (default 200): the read aligner indexes only contigs of at least this length and a pair is used only when both contigs are longer than it (<c>r.ref_length &gt; min_contig</c>).</param>
/// <param name="Alignment">Aligner parameters (<c>--similar</c>, <c>--seed_kmer</c>); null = IDBA defaults. Only <see cref="IdbaCorrectionOptions.Similar"/> and <see cref="IdbaCorrectionOptions.SeedKmerSize"/> are used.</param>
/// <param name="MinPairs"><c>--min_pairs</c>.</param>
/// <param name="MinContigLength"><c>--min_contig</c>.</param>
/// <param name="Alignment">Read-to-contig alignment options (null = IDBA defaults).</param>
/// <param name="ThrowOnReferenceUndefinedNormalCdf">
/// false (default) = a normal-CDF argument that is NaN/±∞/huge (insert-size sd = 0, or |x| &gt; 2.1e6) evaluates to its mathematical limit. true = reproduce the reference's observable
/// outcome: <c>NormalCDF</c> of <c>basic/math.cpp</c> computes <c>int(x * 1000 + 0.5)</c>, which on x86 is INT_MIN for NaN / out-of-range values, and then reads
/// <c>normal_cdf_table[INT_MIN]</c> (out of bounds); real <c>idba_ud</c> 1.1.3 ends with a segmentation fault there (6001 error-free pairs of one fixed insert size, sd = 0,
/// two contigs: crash after "expected coverage"). The scaffolding then throws <see cref="InvalidOperationException"/> instead of returning a result the reference never produces.
/// </param>
public sealed record IdbaScaffoldOptions(int MinPairs = 3, int MinContigLength = SequenceAssembler.IdbaDefaultMinContigLength, IdbaCorrectionOptions? Alignment = null,
    bool ThrowOnReferenceUndefinedNormalCdf = false)
{
    internal void Validate()
    {
        ArgumentOutOfRangeException.ThrowIfNegative(MinPairs);
        ArgumentOutOfRangeException.ThrowIfNegative(MinContigLength);
        Alignment?.Validate();
    }
}

/// <summary>One scaffolding level (<c>scaffold.fa</c>, <c>scaffold-level-2.fa</c>, …).</summary>
/// <param name="Scaffolds">Scaffold sequences in IDBA's order (first unused vertex, extended to the right then to the left); gaps are runs of <c>N</c>, negative gaps overlap the previous contig.</param>
/// <param name="Library">Insert-size estimate of this level's library (<c>EstimateDistance</c>); null when the library was rejected (<c>invalid insert distance</c>) — then no pair of the level is used.</param>
/// <param name="Edges">Number of live edges of the level after <c>ParseEdges</c> (the <c>edgs</c> line of idba_ud).</param>
public sealed record IdbaScaffoldLevel(IReadOnlyList<string> Scaffolds, IdbaInsertDistance? Library, int Edges);

/// <summary>Result of <see cref="SequenceAssembler.ScaffoldIdba"/>; <see cref="Scaffolds"/> is the last level (the file idba_ud writes last).</summary>
public sealed record IdbaScaffoldResult(IReadOnlyList<IdbaScaffoldLevel> Levels)
{
    /// <summary>Scaffolds of the highest level.</summary>
    public IReadOnlyList<string> Scaffolds => Levels.Count == 0 ? Array.Empty<string>() : Levels[^1].Scaffolds;
}

/// <summary>Result of <see cref="SequenceAssembler.AssembleIdbaUd"/>: <c>contig.fa</c> (<see cref="Assembly"/>) and, with scaffolding, the scaffold levels.</summary>
public sealed record IdbaUdResult(SequenceAssembler.AssemblyResult Assembly, IdbaScaffoldResult? Scaffolds);

public static partial class SequenceAssembler
{
    #region IDBA-UD scaffolding (ScaffoldGraph)

    /// <summary>
    /// The whole <c>idba_ud</c> program on in-memory reads: the contig-graph multi-k assembly of <see cref="AssembleDeBruijnMultiK"/> (with <c>--pre_correction</c> through
    /// <see cref="IdbaContigGraphOptions.PreCorrection"/>) followed by <c>Scaffold</c> (<see cref="ScaffoldIdba"/>) on the contigs of the largest k (all lengths, <c>contig-maxk.fa</c>) with the
    /// original (uncorrected) reads as level 0 and <paramref name="extraLibraries"/> as the levels 2–5 (<c>--read_level_2…5</c>). As in idba_ud the extra libraries' reads are also
    /// assembly input, as uncorrected long reads, together with <paramref name="longReads"/> (<c>--long_read</c>): their k-mers enter every hash graph but they are neither aligned, corrected nor used by the local assembler.
    /// </summary>
    /// <param name="reads">Paired reads (mates adjacent), the input of <c>--read</c>.</param>
    /// <param name="kSizes">Strictly increasing k sizes (<c>--mink</c>, <c>--step</c>, <c>--maxk</c> series).</param>
    /// <param name="scaffold">Scaffolding parameters; null = skip the scaffolding stage (contigs only).</param>
    /// <param name="extraLibraries">Libraries of <c>--read_level_2…5</c> (max 4); null/empty = none.</param>
    /// <param name="longReads"><c>--long_read</c> reads (all lengths); null = none.</param>
    /// <param name="contigGraph">Contig-graph options; null = <c>new IdbaContigGraphOptions()</c> (idba_ud defaults: bubble, coverage, local assembly on).</param>
    public static IdbaUdResult AssembleIdbaUd(
        IReadOnlyList<string> reads, IReadOnlyList<int> kSizes, int minContigLength = IdbaDefaultMinContigLength, int minSupport = 1, int minCount = 2,
        bool correctReads = true, IdbaCorrectionOptions? correctionOptions = null, IdbaContigGraphOptions? contigGraph = null,
        IdbaScaffoldOptions? scaffold = null, IReadOnlyList<IReadOnlyList<string>>? extraLibraries = null, IReadOnlyList<string>? longReads = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(kSizes);
        if (kSizes.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(kSizes), "At least one k size is required.");
        for (int i = 0; i < kSizes.Count; i++)
        {
            ValidateDeBruijnK(kSizes[i]);
            if (i > 0 && kSizes[i] <= kSizes[i - 1])
                throw new ArgumentOutOfRangeException(nameof(kSizes), "k sizes must be strictly increasing.");
        }

        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(minSupport, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(minCount, 1);
        if (extraLibraries != null && extraLibraries.Count > 4)
            throw new ArgumentOutOfRangeException(nameof(extraLibraries), "idba_ud has at most four extra levels (--read_level_2…5).");
        correctionOptions?.Validate();
        contigGraph ??= new IdbaContigGraphOptions();
        contigGraph.Validate();
        scaffold?.Validate();

        if (reads.Count == 0)
            return new IdbaUdResult(new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), null);

        var folded = reads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToList();
        // idba_ud inserts --long_read first (ReadInput), then the extra levels
        var longOrdered = new List<string>();
        if (longReads != null)
            longOrdered.AddRange(longReads);
        if (extraLibraries != null)
            foreach (var lib in extraLibraries)
                longOrdered.AddRange(lib ?? Array.Empty<string>());

        var (contigs, trace) = AssembleIdbaContigGraphMultiK(folded, kSizes, minContigLength, minSupport, minCount, correctReads, correctionOptions, contigGraph, longOrdered);
        var assembly = CalculateStats(contigs, reads.Count, CountReadsInContigs(folded, contigs, kSizes[^1], true));
        IdbaScaffoldResult? scaffolds = null;
        if (scaffold != null)
        {
            var libs = new List<IReadOnlyList<string>> { reads };
            if (extraLibraries != null)
                libs.AddRange(extraLibraries.Where(l => l != null && l.Count > 0));
            scaffolds = ScaffoldIdba(trace[^1].Contigs, kSizes[^1], libs, scaffold);
        }

        return new IdbaUdResult(assembly, scaffolds);
    }

    /// <summary>
    /// IDBA-UD scaffolding (<c>idba_ud.cpp Scaffold</c>/<c>AddPairs</c>, <c>graph/scaffold_graph.cpp</c>, <c>scaffold_graph_path.h</c>, <c>scaffold_graph_vertex.h</c>, <c>contig_graph_path.h</c>,
    /// <c>contig_builder.h</c>, <c>basic/math.cpp</c>, opened as text). Per library (level) the reads (mates adjacent: 2i, 2i + 1; trailing N trimmed as <c>ReadLibrary</c> does) are aligned to the contigs
    /// (<see cref="CorrectReadsIdba"/>'s aligner, unique placements), the library's insert size is estimated (<c>EstimateDistance</c>, rejected when <c>median &lt; 0 || sd &gt; 2 × median</c>) and every pair of two different
    /// contigs longer than <c>min_contig</c> with <c>ref_from₁ − query_from₁ &gt; len₁ − median − 3 sd</c> and <c>ref_to₂' &lt; median + 3 sd</c> becomes a pair record with distance
    /// <c>d = (int)(median − (len₁ − ref_from₁) − ref_to₂')</c> between the contig strands <c>2·id + is_reverse</c>. Then for every level: <c>BuildEdges</c> (pairs → edges between scaffold vertices, the distance corrected by the
    /// positions in the scaffold paths), <c>FilterEdges(min_pairs, ⌊sd × 4⌋)</c>, <c>ParseEdges</c> (median distance; an edge is dropped when it has fewer than 0.3 × the expected number of pairs
    /// (<c>ExpectedEdges</c>, normal CDF table of <c>math.cpp</c>), a distance &gt; 0.75 × median or &lt; −2 sd − k), <c>RemoveTransitiveConnections</c> (breadth-first search limited to 499 steps) and <c>Assemble</c>
    /// (a vertex is extended while it has exactly one edge and the next vertex has exactly one back edge); the paths of a level are the vertices of the next.
    /// <b>Not modelled:</b> <c>ParseEdges(is_uneven = true)</c>, <c>AssembleMulti</c>/<c>ExtendPathMulti</c> (never called by <c>idba_ud</c>). A trailing odd read of a library is ignored exactly as in the reference (<c>AddPairs</c> declares <c>records2</c> inside the loop, the read past the end of the alignment file leaves it empty; opened as text, R10-WP18);
    /// a normal-CDF argument that is NaN/∞ (sd = 0: the reference reads <c>normal_cdf_table[INT_MIN]</c> and crashes) evaluates to its limit unless <see cref="IdbaScaffoldOptions.ThrowOnReferenceUndefinedNormalCdf"/> is set.
    /// </summary>
    /// <param name="contigs">Contigs of the largest k (<c>contig-maxk.fa</c>, all lengths, in IDBA's output order).</param>
    /// <param name="maxK">The largest k (<c>--maxk</c>): the <c>ScaffoldGraph</c> k-mer size, used only for the <c>−2 sd − k</c> distance bound.</param>
    /// <param name="libraries">Paired-end read libraries, level 0 first (idba_ud: <c>--read</c>, then <c>--read_level_2…5</c>); reads of a pair are adjacent.</param>
    /// <param name="options">Null = IDBA defaults.</param>
    public static IdbaScaffoldResult ScaffoldIdba(
        IReadOnlyList<string> contigs, int maxK, IReadOnlyList<IReadOnlyList<string>> libraries, IdbaScaffoldOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxK, 1);
        options ??= new IdbaScaffoldOptions();
        options.Validate();

        var fc = contigs.Select(c => c == null ? string.Empty : FoldToAcgt(c)).ToArray();
        var libs = libraries.Select(l => (l ?? Array.Empty<string>()).Select(r => FoldToAcgt(TrimTrailingNonAcgt(r ?? string.Empty))).ToArray()).ToArray();
        return new IdbaScaffoldGraph(fc, maxK, options).Run(libs);
    }

    private static string TrimTrailingNonAcgt(string read)
    {
        int len = read.Length;
        while (len > 0 && "ACGTacgt".IndexOf(read[len - 1]) < 0)
            len--;
        return read.Substring(0, len);
    }

    /// <summary><c>NormalCDF</c> of <c>basic/math.cpp</c>: <c>1 − CDF(−x)</c> for x &lt; 0, <c>table[(int)(x × 1000 + 0.5)]</c> below 5, else 1.</summary>
    internal static double IdbaNormalCdf(double x, bool throwOnUndefined = false)
    {
        if (throwOnUndefined && !(Math.Abs(x) * 1000 + 0.5 < int.MaxValue))
            throw new InvalidOperationException(
                "IDBA NormalCDF argument is NaN or out of range: the reference computes int(x*1000+0.5) = INT_MIN (x86) and reads normal_cdf_table[INT_MIN] (idba_ud 1.1.3 segfaults).");
        if (double.IsNaN(x))
            return 0.5;
        if (x < 0)
            return 1 - IdbaNormalCdf(-x);
        double scaled = x * 1000 + 0.5;
        if (scaled >= 5000)
            return 1;
        return IdbaNormalCdfTable[(int)scaled];
    }

    private readonly record struct IdbaCvAdaptor(int Id, bool Rev)
    {
        public IdbaCvAdaptor Rc() => new(Id, !Rev);
    }

    private sealed class IdbaContigPath
    {
        public readonly List<IdbaCvAdaptor> Nodes = new();
        public readonly List<int> Distances = new();

        public IdbaContigPath Clone()
        {
            var p = new IdbaContigPath();
            p.Nodes.AddRange(Nodes);
            p.Distances.AddRange(Distances);
            return p;
        }

        public void Append(IdbaCvAdaptor v, int d)
        {
            Nodes.Add(v);
            if (Nodes.Count > 1)
                Distances.Add(d);
        }

        public void Append(IdbaContigPath path, int d)
        {
            for (int i = 0; i < path.Nodes.Count; i++)
                Append(path.Nodes[i], i == 0 ? d : path.Distances[i - 1]);
        }

        /// <summary><c>ContigGraphPath::ReverseComplement</c>.</summary>
        public IdbaContigPath ReverseComplement()
        {
            Nodes.Reverse();
            for (int i = 0; i < Nodes.Count; i++)
                Nodes[i] = Nodes[i].Rc();
            Distances.Reverse();
            return this;
        }
    }

    private sealed class IdbaScaffoldVertex
    {
        public int Id;
        public IdbaContigPath Path = new();
        public bool Used;
    }

    private readonly record struct IdbaSvAdaptor(IdbaScaffoldVertex V, bool Rev)
    {
        public IdbaSvAdaptor Rc() => new(V, !Rev);
        public IdbaContigPath OrientedPath() => Rev ? V.Path.Clone().ReverseComplement() : V.Path;
    }

    private sealed class IdbaScaffoldEdge
    {
        public IdbaSvAdaptor From, To;
        public List<int> Values = new();
        public int Distance;
        public int Level;
        public bool Dead;

        public void Parse()
        {
            Values.Sort();
            Distance = Values.Count == 0 ? 1 << 30 : Values[Values.Count / 2];
        }
    }

    private readonly record struct IdbaSeAdaptor(IdbaScaffoldEdge E, bool Rev)
    {
        public IdbaSvAdaptor From => Rev ? E.To.Rc() : E.From;
        public IdbaSvAdaptor To => Rev ? E.From.Rc() : E.To;
        public IdbaSeAdaptor Rc() => new(E, !Rev);
    }

    /// <summary>The <c>ScaffoldGraph</c> of idba_ud with its pair list and the per-level <c>Scaffold</c> loop.</summary>
    private sealed class IdbaScaffoldGraph
    {
        private const int TimeLimit = 500;
        private readonly string[] _contigs;
        private readonly int _k;
        private readonly IdbaScaffoldOptions _o;
        private readonly IdbaCorrectionOptions _align;
        private List<IdbaScaffoldVertex> _vertices = new();
        private readonly List<(int Level, int From, int To, int D)> _pairs = new();
        private List<List<IdbaSeAdaptor>> _in = new();
        private List<List<IdbaSeAdaptor>> _out = new();
        private List<IdbaScaffoldEdge> _edges = new();
        private readonly Dictionary<IdbaCvAdaptor, (IdbaSvAdaptor? V, int Pos)> _contigToScaffold = new();
        private readonly List<(int ReadLength, double Coverage, double Mean, double Sd)> _info = new();

        public IdbaScaffoldGraph(string[] contigs, int k, IdbaScaffoldOptions o)
        {
            _contigs = contigs;
            _k = k;
            _o = o;
            _align = o.Alignment ?? new IdbaCorrectionOptions();
            for (int i = 0; i < contigs.Length; i++)
            {
                var v = new IdbaScaffoldVertex { Id = i };
                v.Path.Append(new IdbaCvAdaptor(i, false), 0);
                _vertices.Add(v);
            }
        }

        private int ContigSize(IdbaCvAdaptor a) => _contigs[a.Id].Length;

        /// <summary><c>ContigGraphPath::size()</c> (uint32 arithmetic) of a scaffold vertex.</summary>
        private uint PathSize(IdbaContigPath p)
        {
            uint size = 0;
            foreach (var n in p.Nodes)
                size += (uint)ContigSize(n);
            foreach (int d in p.Distances)
                size = unchecked(size + (uint)d);
            return size;
        }

        public IdbaScaffoldResult Run(string[][] libraries)
        {
            int readLength = 0;
            var libInfo = new IdbaInsertDistance?[libraries.Length];
            var mainLib = libraries.Length > 0 ? libraries[0] : Array.Empty<string>();
            if (mainLib.Length > 0)
                readLength = mainLib.Select(r => r.Length).Order().ElementAt(mainLib.Length / 2);
            for (int level = 0; level < libraries.Length; level++)
                libInfo[level] = AddPairs(level, libraries[level], readLength);

            var levels = new List<IdbaScaffoldLevel>();
            for (int level = 0; level < libraries.Length; level++)
            {
                BuildEdges();
                var (_, _, _, sd) = level < _info.Count ? _info[level] : default;
                FilterEdges(_o.MinPairs, (int)(sd * 4));
                ParseEdges();
                int edges = _edges.Count(e => !e.Dead && e.Level == level);
                RemoveTransitiveConnections(level);
                var paths = Assemble(level);
                levels.Add(new IdbaScaffoldLevel(paths.Select(AssemblePath).ToList(), libInfo[level], edges));
                _vertices = paths.Select((p, i) => new IdbaScaffoldVertex { Id = i, Path = p }).ToList();
            }

            return new IdbaScaffoldResult(levels);
        }

        /// <summary><c>idba_ud.cpp AddPairs</c>; returns the library's insert-size estimate or null when rejected.</summary>
        private IdbaInsertDistance? AddPairs(int level, string[] reads, int readLength)
        {
            var alignments = AlignReadsIdba(reads, _contigs, _o.MinContigLength, _align);
            var insert = IdbaInsertDistanceFromAlignments(reads, alignments);
            if (!insert.IsValid)
                return null;

            double median = insert.Mean, sd = insert.StdDev;
            var aligned = new int[_contigs.Length];
            foreach (var a in alignments)
                if (a is { } r)
                    aligned[r.ContigId]++;

            double sumCoverage = 0, sumLength = 0;
            for (int i = 0; i < _contigs.Length; i++)
            {
                if (_contigs[i].Length > _o.MinContigLength)
                {
                    sumCoverage += aligned[i];
                    sumLength += _contigs[i].Length - readLength + 1;
                }
            }

            double meanCoverage = sumCoverage / sumLength;

            for (int i = 0; i + 1 < reads.Length; i += 2)
            {
                if (alignments[i] is not { } r1 || alignments[i + 1] is not { } r2)
                    continue;
                // record2.ReverseComplement(): ref_to' = ref_length - ref_from, query_to' - query_from' terms cancel, strand flips
                int refTo2 = r2.ContigLength - r2.RefFrom;
                bool rev2 = !r2.IsReverse;
                if (r1.ContigLength > _o.MinContigLength && r2.ContigLength > _o.MinContigLength
                    && r1.RefFrom > r1.ContigLength - median - 3 * sd
                    && refTo2 < median + 3 * sd
                    && r1.ContigId != r2.ContigId)
                {
                    int d = (int)(median - (r1.ContigLength - r1.RefFrom) - refTo2);
                    _pairs.Add((level, r1.ContigId * 2 + (r1.IsReverse ? 1 : 0), r2.ContigId * 2 + (rev2 ? 1 : 0), d));
                }
            }

            while (_info.Count < level + 1)
                _info.Add(default);
            _info[level] = (readLength, meanCoverage, median, sd);
            return insert;
        }

        private List<IdbaSeAdaptor> GetEdges(IdbaSvAdaptor current) => !current.Rev ? _out[current.V.Id] : _in[current.V.Id];

        private List<IdbaSeAdaptor> GetEdges(int level, IdbaSvAdaptor current) =>
            GetEdges(current).Where(e => e.E.Level == level && !e.E.Dead).ToList();

        private void BuildContigToScaffoldMap()
        {
            _contigToScaffold.Clear();
            foreach (var v in _vertices)
            {
                for (int strand = 0; strand < 2; strand++)
                {
                    var current = new IdbaSvAdaptor(v, strand == 1);
                    var path = current.OrientedPath();
                    int d = 0;
                    for (int j = 0; j < path.Nodes.Count; j++)
                    {
                        if (_contigToScaffold.ContainsKey(path.Nodes[j]))
                            _contigToScaffold[path.Nodes[j]] = (null, -1);
                        else
                            _contigToScaffold[path.Nodes[j]] = (current, d);
                        if (j + 1 < path.Nodes.Count)
                        {
                            d += ContigSize(path.Nodes[j]);
                            d += path.Distances[j];
                        }
                    }
                }
            }
        }

        private void BuildEdges()
        {
            BuildContigToScaffoldMap();
            _in = _vertices.Select(_ => new List<IdbaSeAdaptor>()).ToList();
            _out = _vertices.Select(_ => new List<IdbaSeAdaptor>()).ToList();
            _edges = new List<IdbaScaffoldEdge>();
            foreach (var (level, pf, pt, pd) in _pairs)
            {
                var contigFrom = new IdbaCvAdaptor(pf >> 1, (pf & 1) == 1);
                var contigTo = new IdbaCvAdaptor(pt >> 1, (pt & 1) == 1);
                var (from, posFrom) = _contigToScaffold.GetValueOrDefault(contigFrom);
                var (to, posTo) = _contigToScaffold.GetValueOrDefault(contigTo);
                if (from is not { } f || to is not { } t || f.V.Id == t.V.Id)
                    continue;
                int distance = unchecked(pd - (int)(PathSize(f.OrientedPath()) - (uint)(posFrom + ContigSize(contigFrom))) - posTo);
                AddEdge(level, f, t, distance);
            }
        }

        private void AddEdge(int level, IdbaSvAdaptor from, IdbaSvAdaptor to, int d)
        {
            foreach (var e in GetEdges(from))
            {
                if (e.E.Level == level && e.To == to)
                {
                    e.E.Values.Add(d);
                    return;
                }
            }

            var edge = new IdbaScaffoldEdge { From = from, To = to, Level = level };
            edge.Values.Add(d);
            _edges.Add(edge);
            var adp = new IdbaSeAdaptor(edge, false);
            GetEdges(adp.From).Add(adp);
            adp = adp.Rc();
            GetEdges(adp.From).Add(adp);
        }

        private void RefreshEdges()
        {
            foreach (var v in _vertices)
            {
                for (int strand = 0; strand < 2; strand++)
                {
                    var edges = GetEdges(new IdbaSvAdaptor(v, strand == 1));
                    edges.RemoveAll(e => e.E.Dead);
                }
            }
        }

        private void FilterEdges(int minPairs, int minLength)
        {
            foreach (var v in _vertices)
            {
                for (int strand = 0; strand < 2; strand++)
                {
                    foreach (var e in GetEdges(new IdbaSvAdaptor(v, strand == 1)))
                    {
                        if (e.E.Dead)
                            continue;
                        if (e.E.Values.Count < minPairs || (int)PathSize(e.From.V.Path) < minLength || (int)PathSize(e.To.V.Path) < minLength)
                            e.E.Dead = true;
                    }
                }
            }

            RefreshEdges();
        }

        private void ParseEdges()
        {
            foreach (var v in _vertices)
            {
                for (int strand = 0; strand < 2; strand++)
                {
                    foreach (var e in GetEdges(new IdbaSvAdaptor(v, strand == 1)))
                    {
                        if (e.E.Dead)
                            continue;
                        e.E.Parse();
                        int level = e.E.Level;
                        double expected = ExpectedEdges(level, (int)PathSize(e.From.V.Path), (int)PathSize(e.To.V.Path), e.E.Distance);
                        var (_, _, mean, sd) = _info[level];
                        if (e.E.Values.Count < expected * 0.3 || e.E.Distance > 0.75 * mean || e.E.Distance < -2 * sd - _k)
                            e.E.Dead = true;
                    }
                }
            }

            RefreshEdges();
        }

        private double ExpectedEdges(int level, int len1, int len2, int distance)
        {
            var (readLength, coverage, mean, sd) = _info[level];
            int from = Math.Max(0, (int)(len1 - mean - 2 * sd));
            int to = Math.Max(0, len1 - readLength);
            from = from - len1 - distance;
            to = to - len1 - distance;
            double sum = 0;
            for (int i = from; i < to; i++)
            {
                double expected = i + mean;
                double left = readLength - expected;
                double right = Math.Min(len2, (int)(mean + 2 * sd)) - expected;
                sum += IdbaNormalCdf(right / sd, _o.ThrowOnReferenceUndefinedNormalCdf) - IdbaNormalCdf(left / sd, _o.ThrowOnReferenceUndefinedNormalCdf);
            }

            double p = sum / (to - from);
            return p * (to - from) * coverage / 2;
        }

        private bool IsConnected(int level, IdbaSvAdaptor from, IdbaSvAdaptor to)
        {
            var qu = new List<IdbaSvAdaptor> { from };
            from.V.Used = true;
            int time = 0, index = 0;
            bool found = false;
            while (++time < TimeLimit && index < qu.Count && !found)
            {
                var current = qu[index++];
                foreach (var e in GetEdges(level, current))
                {
                    if (e.To == to)
                    {
                        found = true;
                        break;
                    }

                    if (!e.To.V.Used)
                    {
                        qu.Add(e.To);
                        e.To.V.Used = true;
                    }
                }
            }

            foreach (var q in qu)
                q.V.Used = false;
            return found;
        }

        private void RemoveTransitiveConnections(int level)
        {
            foreach (var v in _vertices)
            {
                for (int strand = 0; strand < 2; strand++)
                {
                    var current = new IdbaSvAdaptor(v, strand == 1);
                    var edges = GetEdges(level, current);
                    if (edges.Count < 2)
                        continue;
                    foreach (var e in edges)
                    {
                        e.E.Dead = true;
                        if (!IsConnected(level, current, e.To))
                            e.E.Dead = false;
                    }
                }
            }
        }

        private List<IdbaContigPath> Assemble(int level)
        {
            var paths = new List<IdbaContigPath>();
            foreach (var v in _vertices)
            {
                if (v.Used)
                    continue;
                var current = new IdbaSvAdaptor(v, false);
                var nodes = new List<IdbaSvAdaptor> { current };
                var dist = new List<int>();
                v.Used = true;
                for (int strand = 0; strand < 2; strand++)
                {
                    bool extended;
                    do
                    {
                        extended = ExtendPath(level, nodes, dist);
                    }
                    while (extended);

                    // ScaffoldGraphPath::ReverseComplement
                    nodes.Reverse();
                    for (int i = 0; i < nodes.Count; i++)
                        nodes[i] = nodes[i].Rc();
                    dist.Reverse();
                }

                var path = new IdbaContigPath();
                for (int i = 0; i < nodes.Count; i++)
                    path.Append(nodes[i].OrientedPath(), i == 0 ? 0 : dist[i - 1]);
                paths.Add(path);
            }

            foreach (var v in _vertices)
                v.Used = false;
            return paths;
        }

        private bool ExtendPath(int level, List<IdbaSvAdaptor> nodes, List<int> dist)
        {
            var current = nodes[^1];
            var edges = GetEdges(level, current);
            if (edges.Count != 1)
                return false;
            var next = edges[0].To;
            if (GetEdges(level, next.Rc()).Count != 1)
                return false;
            if (next.V.Used)
                return false;
            next.V.Used = true;
            nodes.Add(next);
            dist.Add(edges[0].E.Distance);
            return true;
        }

        /// <summary><c>ContigGraphPath::Assemble</c> with <c>ContigBuilder::Append(vertex, d)</c>: d ≤ 0 skips min(−d, |contig|) bases of the next contig, d &gt; 0 inserts d N.</summary>
        private string AssemblePath(IdbaContigPath path)
        {
            var sb = new System.Text.StringBuilder();
            for (int i = 0; i < path.Nodes.Count; i++)
            {
                string c = _contigs[path.Nodes[i].Id];
                if (path.Nodes[i].Rev)
                    c = ReverseComplement(c);
                if (i == 0)
                {
                    sb.Append(c);
                    continue;
                }

                int d = path.Distances[i - 1];
                if (d <= 0)
                    sb.Append(c, Math.Min(-d, c.Length), c.Length - Math.Min(-d, c.Length));
                else
                    sb.Append('N', d).Append(c);
            }

            return sb.ToString();
        }
    }

    #endregion
}
