using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Chromosome;

// Reference-based assembly evaluation of QUAST (Gurevich et al. 2013, Bioinformatics 29:1072; Mikheenko et al. 2018):
// misassembly classes, NA50/NGA50/LA50/LGA50, genome fraction, duplication ratio.
// Ported from ablab/quast (quast_libs/ca_utils/analyze_contigs.py, analyze_misassemblies.py, best_set_selection.py,
// contigs_analyzer.py, save_results.py, aligned_stats.py, N50.py).
public static partial class GenomeAssemblyAnalyzer
{
    #region Reference alignment records

    /// <summary>
    /// One aligned block of a contig against a reference sequence (a row of QUAST's <c>.coords</c>).
    /// Coordinates are 1-based inclusive; <c>ReferenceStart ≤ ReferenceEnd</c>; the contig interval is
    /// reported in alignment direction, so <c>ContigStart &gt; ContigEnd</c> is a reverse-strand block
    /// (QUAST <c>Mapping.pos_strand()</c> = <c>s2 &lt; e2</c>).
    /// </summary>
    /// <param name="Reference">Reference sequence id.</param>
    /// <param name="Contig">Contig id.</param>
    /// <param name="ReferenceStart">First reference base (QUAST <c>s1</c>).</param>
    /// <param name="ReferenceEnd">Last reference base (<c>e1</c>).</param>
    /// <param name="ContigStart">Contig base aligned to <c>ReferenceStart</c> (<c>s2</c>).</param>
    /// <param name="ContigEnd">Contig base aligned to <c>ReferenceEnd</c> (<c>e2</c>).</param>
    /// <param name="Identity">Percent identity in (0, 100] (QUAST <c>idy</c>).</param>
    public readonly record struct ReferenceAlignment(
        string Reference, string Contig, int ReferenceStart, int ReferenceEnd, int ContigStart, int ContigEnd, double Identity);

    /// <summary>QUAST <c>--ambiguity-usage</c>: handling of contigs with several equally good alignments (<c>analyze_contigs.py</c>).</summary>
    public enum QuastAmbiguityUsage
    {
        /// <summary><c>none</c>: skip all alignments of an ambiguous contig (it is neither aligned nor unaligned).</summary>
        None,
        /// <summary><c>one</c> (QUAST default): use only the very best alignment / set of alignments.</summary>
        One,
        /// <summary><c>all</c>: use all equally good alignments / sets (reference coverage, "extra" aligned bases).</summary>
        All,
    }

    /// <summary>
    /// QUAST options of the reference-based analysis (defaults of <c>quast_libs/qconfig.py</c>, small-genome
    /// prokaryote mode).
    /// </summary>
    public sealed record QuastOptions
    {
        /// <summary><c>--extensive-mis-size</c> (<c>DEFAULT_EXT_MIS_SIZE</c> = 1000): larger inconsistencies are relocations.</summary>
        public int ExtensiveMisassemblySize { get; init; } = 1000;
        /// <summary><c>--local-mis-size</c> (<c>local_misassembly_min_length</c> = 200): smaller inconsistencies are indels.</summary>
        public int LocalMisassemblySize { get; init; } = 200;
        /// <summary><c>--scaffold-gap-max-size</c> (<c>scaffolds_gap_threshold</c> = 10000 in qconfig.py).</summary>
        public int ScaffoldGapMaxSize { get; init; } = 10000;
        /// <summary><c>--min-alignment</c> (<c>DEFAULT_MIN_ALIGNMENT</c> = 65).</summary>
        public int MinAlignment { get; init; } = 65;
        /// <summary><c>--min-identity</c> (<c>DEFAULT_MIN_IDY</c> = 95.0).</summary>
        public double MinIdentity { get; init; } = 95.0;
        /// <summary><c>--ambiguity-score</c> (0.99): alignments scoring at least this fraction of the best one are equally good.</summary>
        public double AmbiguityScore { get; init; } = 0.99;
        /// <summary>
        /// <c>--ambiguity-usage</c> (QUAST default <see cref="QuastAmbiguityUsage.One"/>): which alignments of an ambiguously mapped contig
        /// are used — none (the contig is skipped), the best one / best set, or all of them (extra aligned bases are counted).
        /// </summary>
        public QuastAmbiguityUsage AmbiguityUsage { get; init; } = QuastAmbiguityUsage.One;
        /// <summary><c>--unaligned-part-size</c> (<c>unaligned_part_size</c> = 500).</summary>
        public int UnalignedPartSize { get; init; } = 500;
        /// <summary><c>unaligned_mis_threshold</c> (0.5): a misassembled contig aligned below this fraction counts as unaligned, not misassembled.</summary>
        public double UnalignedMisassemblyThreshold { get; init; } = 0.5;
        /// <summary><c>Ns_break_threshold</c> (10): an N run this long is a scaffold gap.</summary>
        public int NsBreakThreshold { get; init; } = 10;
        /// <summary>Circular references (QUAST <c>is_cyclic</c> = prokaryote default, true); false = <c>--eukaryote</c>-like linear mode.</summary>
        public bool CircularReference { get; init; } = true;
        /// <summary><c>--strict-NA</c>: local misassemblies also break aligned blocks (NA50).</summary>
        public bool StrictNA { get; init; }
    }

    /// <summary>
    /// QUAST reference-based result: misassembly classes, aligned-block N50 family, genome fraction, duplication ratio.
    /// </summary>
    /// <param name="Relocations">Extensive misassemblies of class relocation (same reference, |inconsistency| &gt; extensive size).</param>
    /// <param name="Translocations">Extensive misassemblies whose blocks lie on different reference sequences.</param>
    /// <param name="Inversions">Extensive misassemblies with opposite strands (and |inconsistency| ≤ extensive size).</param>
    /// <param name="LocalMisassemblies">Local misassemblies (QUAST "# local misassemblies").</param>
    /// <param name="ScaffoldGapsExtensive">Scaffold-gap size errors with |inconsistency| above the extensive size (not misassemblies).</param>
    /// <param name="ScaffoldGapsLocal">Other scaffold-gap size errors (not misassemblies).</param>
    /// <param name="ScaffoldRelocations">Relocations whose gap is a run of ≥ NsBreakThreshold Ns (QUAST "scaffold misassemblies").</param>
    /// <param name="ScaffoldTranslocations">Same for translocations.</param>
    /// <param name="ScaffoldInversions">Same for inversions.</param>
    /// <param name="MisassembledContigs">Contigs with at least one extensive misassembly.</param>
    /// <param name="MisassembledContigsLength">Total length of the misassembled contigs.</param>
    /// <param name="MisassemblyInternalOverlap">QUAST "Misassembled contigs internal overlap" (bases).</param>
    /// <param name="UnalignedContigs">Contigs without any alignment passing the filters.</param>
    /// <param name="PartiallyUnalignedContigs">Contigs with an unaligned part of ≥ UnalignedPartSize non-N bases.</param>
    /// <param name="UnalignedBases">Fully + partially unaligned non-N bases.</param>
    /// <param name="AmbiguousContigs">Contigs with several equally good alignments/sets.</param>
    /// <param name="AlignedBlockLengths">Lengths of the aligned blocks (contigs cut at extensive misassemblies), descending.</param>
    /// <param name="AlignedAssemblyBases">Aligned bases of all contigs (QUAST <c>aligned_assembly_bases</c>).</param>
    /// <param name="AlignedReferenceBases">Reference bases covered by the used alignments, N excluded.</param>
    /// <param name="GenomeSize">Reference length without N (QUAST <c>get_genome_stats(skip_ns=True)</c>).</param>
    /// <param name="GenomeFraction">AlignedReferenceBases · 100 / GenomeSize (percent; 0 if nothing aligned).</param>
    /// <param name="DuplicationRatio">(aligned + internal overlap + ambiguous extra bases) / AlignedReferenceBases (0 if nothing aligned).</param>
    /// <param name="NA50">N50 of AlignedBlockLengths against the total assembly length.</param>
    /// <param name="LA50">Number of blocks reaching NA50.</param>
    /// <param name="NGA50">N50 of AlignedBlockLengths against the total reference length (incl. N).</param>
    /// <param name="LGA50">Number of blocks reaching NGA50.</param>
    /// <param name="AmbiguousContigsLength">Total length of the ambiguously mapped contigs (QUAST <c>ambiguous_contigs_len</c>).</param>
    /// <param name="AmbiguousExtraBases">QUAST <c>ambiguous_contigs_extra_bases</c>: extra aligned bases of the additional alignments with <c>--ambiguity-usage all</c>; negative (the skipped bases) with <c>none</c>; 0 with <c>one</c>.</param>
    public sealed record ReferenceMisassemblyReport(
        int Relocations, int Translocations, int Inversions, int LocalMisassemblies,
        int ScaffoldGapsExtensive, int ScaffoldGapsLocal,
        int ScaffoldRelocations, int ScaffoldTranslocations, int ScaffoldInversions,
        int MisassembledContigs, long MisassembledContigsLength, long MisassemblyInternalOverlap,
        int UnalignedContigs, int PartiallyUnalignedContigs, long UnalignedBases, int AmbiguousContigs,
        IReadOnlyList<int> AlignedBlockLengths, long AlignedAssemblyBases, long AlignedReferenceBases,
        long GenomeSize, double GenomeFraction, double DuplicationRatio,
        int NA50, int LA50, int NGA50, int LGA50,
        long AmbiguousContigsLength = 0, long AmbiguousExtraBases = 0)
    {
        /// <summary>Relocations + translocations + inversions (QUAST "# misassemblies").</summary>
        public int ExtensiveMisassemblies => Relocations + Translocations + Inversions;
    }

    #endregion

    #region Public API

    /// <summary>
    /// Converts nucmer-model blocks (<see cref="FindSyntenicBlocks"/>) into QUAST aligned blocks.
    /// </summary>
    /// <remarks>
    /// 0-based inclusive blocks become 1-based; a block matching the reverse strand gets
    /// <c>ContigStart &gt; ContigEnd</c>. <b>Default (<paramref name="extend"/> = true): QUAST's alignments carry real identity</b> (QUAST ≤ 4.x runs
    /// nucmer with extension, QUAST ≥ 5 minimap2; <c>quast_4.6.3 align_contigs.py:75-89</c>), so the full nucmer pipeline is run (<see cref="NucmerAlign"/>: MUM clusters + anchor
    /// extension) and every alignment carries its REAL percent identity (<see cref="NucmerAlignment.Identity"/>, which
    /// makes <c>--min-identity 95</c> effective); <paramref name="identity"/> is then ignored. With
    /// <paramref name="extend"/> = false (explicit <c>nucmer --noextend</c> mode) MUM-cluster blocks carry no extension
    /// and therefore no percent identity; they get <paramref name="identity"/> (default 100, i.e. they pass
    /// <c>--min-identity</c>).
    /// <paramref name="nucmer"/> (anchor and extension parameters; <c>MinMatch</c>/<c>MinCluster</c> default to
    /// <paramref name="kmerSize"/>/<paramref name="minBlockSize"/> when it is null) and
    /// <paramref name="deltaFilter"/> (e.g. <c>-q</c>/<c>-1</c> before QUAST) are only used with
    /// <paramref name="extend"/>.
    /// </remarks>
    public static IReadOnlyList<ReferenceAlignment> FindReferenceAlignments(
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> assembly,
        int minBlockSize = NucmerMinCluster,
        int kmerSize = NucmerMinMatch,
        double identity = 100.0,
        bool extend = true,
        NucmerOptions? nucmer = null,
        DeltaFilterOptions? deltaFilter = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        if (!(identity > 0 && identity <= 100))
            throw new ArgumentOutOfRangeException(nameof(identity), identity, "Must be in (0, 100].");
        if (extend)
        {
            IReadOnlyList<NucmerAlignment> aligned = NucmerAlign(reference, assembly,
                nucmer ?? new NucmerOptions { MinCluster = minBlockSize, MinMatch = kmerSize });
            if (deltaFilter != null)
                aligned = DeltaFilter(aligned, deltaFilter);
            return aligned.Select(a => new ReferenceAlignment(a.Reference, a.Query, a.ReferenceStart, a.ReferenceEnd,
                a.QueryStart, a.QueryEnd, a.Identity)).ToList();
        }

        var list = new List<ReferenceAlignment>();
        foreach (var b in FindSyntenicBlocks(reference, assembly, minBlockSize, kmerSize))
        {
            list.Add(new ReferenceAlignment(b.Seq1, b.Seq2, b.Start1 + 1, b.End1 + 1,
                b.IsInverted ? b.End2 + 1 : b.Start2 + 1, b.IsInverted ? b.Start2 + 1 : b.End2 + 1, identity));
        }
        return list;
    }

    /// <summary>
    /// QUAST evaluation of an assembly against a reference using nucmer-model blocks as alignments
    /// (<see cref="FindReferenceAlignments"/> + <see cref="AnalyzeReferenceAlignments"/>). <paramref name="extend"/> =
    /// true uses nucmer anchor extension (real block identity, so <c>MinIdentity</c> is effective) and optionally
    /// <paramref name="deltaFilter"/>; the default keeps MUM-cluster blocks with identity 100.
    /// </summary>
    public static ReferenceMisassemblyReport AnalyzeAssemblyAgainstReference(
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> assembly,
        QuastOptions? options = null,
        bool extend = true,
        DeltaFilterOptions? deltaFilter = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        var refList = reference.ToList();
        var asmList = assembly.ToList();
        return AnalyzeReferenceAlignments(refList, asmList,
            FindReferenceAlignments(refList, asmList, extend: extend, deltaFilter: deltaFilter), options);
    }

    /// <summary>
    /// Port of QUAST's reference-based contig analysis for caller-supplied alignments: alignment filtering
    /// (<c>--min-alignment</c>, <c>--min-identity</c>), best-set selection, misassembly classification
    /// (relocation / translocation / inversion / local / scaffold gap), aligned blocks, NA50/NGA50/LA50/LGA50,
    /// genome fraction and duplication ratio.
    /// </summary>
    /// <remarks>
    /// Sources (ablab/quast master): <c>ca_utils/analyze_contigs.py</c>, <c>analyze_misassemblies.py</c>
    /// (<c>is_misassembly</c>, <c>process_misassembled_contig</c>), <c>best_set_selection.py</c>
    /// (<c>get_best_aligns_sets</c>: dynamic programme over alignments sorted by contig end, then the
    /// <c>heapq</c> search of almost-equally-good sets; <c>--ambiguity-usage one</c>), <c>contigs_analyzer.py</c>
    /// (<c>analyze_coverage</c>), <c>save_results.py</c>, <c>aligned_stats.py</c>, <c>N50.py</c>. An extensive
    /// misassembly is: different reference sequences (translocation), |inconsistency| &gt; extensive size
    /// (relocation) or different strands (inversion), where inconsistency = reference distance − contig distance
    /// (circular references use the shorter wrap-around distance); a gap of ≥ 10 Ns with
    /// |inconsistency| ≤ scaffold-gap size is a scaffold gap, not a misassembly. NA50 is the N50 of the aligned
    /// blocks relative to the total assembly length, NGA50 relative to the reference length.
    /// <para><c>--ambiguity-usage none/one/all</c> (<see cref="QuastOptions.AmbiguityUsage"/>) and the speed-up for contigs with more than
    /// <c>BSS_critical_number_of_aligns</c> = 100 alignments are ported as the source defines them: solid alignments (PSA) prune
    /// redundant alignments and the DP, and the ambiguity search is skipped unless usage is <c>all</c>; at or below 100 alignments
    /// the search is exact.</para>
    /// <para>Not ported (QUAST options off by default): structural-variation
    /// BED, <c>--large</c> mobile-element rule, fragmented-reference and combined-reference (metaQUAST) modes, and per-base
    /// mismatch/indel counting (needs the alignment CIGAR; overlap trimming therefore assumes no indels, as QUAST does
    /// when no CIGAR is present).</para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Duplicate ids, an alignment naming an unknown reference/contig or
    /// outside the sequences, a reference start after its end, or an identity outside (0, 100].</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static ReferenceMisassemblyReport AnalyzeReferenceAlignments(
        IEnumerable<(string Id, string Sequence)> reference,
        IEnumerable<(string Id, string Sequence)> assembly,
        IEnumerable<ReferenceAlignment> alignments,
        QuastOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(alignments);
        var o = options ?? new QuastOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(o.ExtensiveMisassemblySize);
        ArgumentOutOfRangeException.ThrowIfNegative(o.LocalMisassemblySize);
        ArgumentOutOfRangeException.ThrowIfNegative(o.ScaffoldGapMaxSize);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MinAlignment);
        ArgumentOutOfRangeException.ThrowIfNegative(o.UnalignedPartSize);
        ArgumentOutOfRangeException.ThrowIfNegative(o.NsBreakThreshold);
        if (!(o.AmbiguityScore >= 0 && o.AmbiguityScore <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), o.AmbiguityScore, "AmbiguityScore must be in [0, 1].");
        if (!(o.UnalignedMisassemblyThreshold >= 0 && o.UnalignedMisassemblyThreshold <= 1))
            throw new ArgumentOutOfRangeException(nameof(options), o.UnalignedMisassemblyThreshold, "UnalignedMisassemblyThreshold must be in [0, 1].");
        if (double.IsNaN(o.MinIdentity))
            throw new ArgumentOutOfRangeException(nameof(options), o.MinIdentity, "MinIdentity must not be NaN.");

        var refLens = new Dictionary<string, int>(StringComparer.Ordinal);
        var refNs = new Dictionary<string, HashSet<int>>(StringComparer.Ordinal);
        foreach (var entry in reference)
        {
            string seq = RequireSequence(entry, nameof(reference));
            if (!refLens.TryAdd(entry.Id, seq.Length))
                throw new ArgumentException($"Duplicate reference id '{entry.Id}'.", nameof(reference));
            var ns = new HashSet<int>();
            for (int i = 0; i < seq.Length; i++)
                if (seq[i] == 'N' || seq[i] == 'n')
                    ns.Add(i + 1);
            refNs[entry.Id] = ns;
        }
        var contigs = new List<(string Id, string Sequence)>();
        var contigIds = new HashSet<string>(StringComparer.Ordinal);
        foreach (var entry in assembly)
        {
            string seq = SequenceCase.ToUpperAscii(RequireSequence(entry, nameof(assembly)));
            if (!contigIds.Add(entry.Id))
                throw new ArgumentException($"Duplicate contig id '{entry.Id}'.", nameof(assembly));
            contigs.Add((entry.Id, seq));
        }
        var contigLen = contigs.ToDictionary(c => c.Id, c => c.Sequence.Length, StringComparer.Ordinal);

        var byContig = new Dictionary<string, List<QuastMapping>>(StringComparer.Ordinal);
        foreach (var a in alignments)
        {
            if (!refLens.TryGetValue(a.Reference ?? string.Empty, out int rl))
                throw new ArgumentException($"Alignment names unknown reference '{a.Reference}'.", nameof(alignments));
            if (!contigLen.TryGetValue(a.Contig ?? string.Empty, out int cl))
                throw new ArgumentException($"Alignment names unknown contig '{a.Contig}'.", nameof(alignments));
            if (a.ReferenceStart < 1 || a.ReferenceEnd < a.ReferenceStart || a.ReferenceEnd > rl)
                throw new ArgumentException("Reference interval must satisfy 1 ≤ start ≤ end ≤ reference length.", nameof(alignments));
            if (a.ContigStart < 1 || a.ContigEnd < 1 || a.ContigStart > cl || a.ContigEnd > cl)
                throw new ArgumentException("Contig interval must lie within the contig.", nameof(alignments));
            if (!(a.Identity > 0 && a.Identity <= 100))
                throw new ArgumentException("Identity must be in (0, 100].", nameof(alignments));
            if (!byContig.TryGetValue(a.Contig!, out var list))
                byContig[a.Contig!] = list = new List<QuastMapping>();
            list.Add(new QuastMapping(a.Reference!, a.Contig!, a.ReferenceStart, a.ReferenceEnd, a.ContigStart, a.ContigEnd, a.Identity));
        }

        return new QuastAnalysis(o, refLens, refNs, contigs, byContig).Run();
    }

    #endregion

    #region QUAST engine

    /// <summary>QUAST <c>Mapping</c>: mutable because overlap trimming shifts coordinates.</summary>
    private sealed class QuastMapping
    {
        public string Ref, Contig;
        public int S1, E1, S2, E2, Len2;
        public double Idy;

        public QuastMapping(string r, string c, int s1, int e1, int s2, int e2, double idy)
        {
            Ref = r; Contig = c; S1 = s1; E1 = e1; S2 = s2; E2 = e2; Idy = idy;
            Len2 = Math.Abs(e2 - s2) + 1;
        }

        public QuastMapping Clone() => new(Ref, Contig, S1, E1, S2, E2, Idy);
        public int Start => Math.Min(S2, E2);
        public int End => Math.Max(S2, E2);
        public bool PosStrand => S2 < E2;
    }

    private readonly record struct MisAux(long Inconsistency, int DistanceOnContig, int InternalOverlap, bool CyclicMoment, bool IsScaffoldGap);

    private sealed class QuastAnalysis
    {
        private readonly QuastOptions _o;
        private readonly Dictionary<string, int> _refLens;
        private readonly Dictionary<string, HashSet<int>> _refNs;
        private readonly List<(string Id, string Sequence)> _contigs;
        private readonly Dictionary<string, List<QuastMapping>> _byContig;

        private int _local, _reloc, _inv, _trans, _scfExt, _scfLoc, _scfReloc, _scfInv, _scfTrans;
        private int _misContigs, _unaligned, _partial, _amb;
        private long _ambLen, _ambExtra;
        private long _misBases, _mio, _partialBases, _fullBases, _ctgAligned;
        private readonly List<int> _alignedLengths = new();
        private readonly List<QuastMapping> _refAligns = new();

        public QuastAnalysis(QuastOptions o, Dictionary<string, int> refLens, Dictionary<string, HashSet<int>> refNs,
            List<(string Id, string Sequence)> contigs, Dictionary<string, List<QuastMapping>> byContig)
        {
            _o = o; _refLens = refLens; _refNs = refNs; _contigs = contigs; _byContig = byContig;
        }

        private static double ScoreSingle(QuastMapping a, long? len = null) => (len ?? a.Len2) * a.Idy / 100.0;

        public ReferenceMisassemblyReport Run()
        {
            foreach (var (name, seq) in _contigs)
                AnalyzeContig(name, seq);

            // analyze_coverage: genome_mapping (1-based), N positions cleared.
            var map = _refLens.ToDictionary(kv => kv.Key, kv => new bool[kv.Value + 1], StringComparer.Ordinal);
            foreach (var a in _refAligns)
            {
                var m = map[a.Ref];
                if (a.S1 < a.E1)
                {
                    for (int p = a.S1; p <= a.E1; p++) m[p] = true;
                }
                else
                {
                    for (int p = a.S1; p < m.Length; p++) m[p] = true;
                    for (int p = 1; p <= a.E1; p++) m[p] = true;
                }
            }
            long covered = 0;
            foreach (var kv in map)
            {
                foreach (int n in _refNs[kv.Key])
                    kv.Value[n] = false;
                foreach (bool b in kv.Value)
                    if (b) covered++;
            }

            long refTotal = _refLens.Values.Sum(l => (long)l);
            long genomeSize = refTotal - _refNs.Values.Sum(s => (long)s.Count);
            long asmTotal = _contigs.Sum(c => (long)c.Sequence.Length);
            var sorted = _alignedLengths.OrderByDescending(l => l).ToList();
            var (na50, la50, _) = SequenceAssembler.CalculateNx(sorted, asmTotal, 50);
            var (nga50, lga50, _) = SequenceAssembler.CalculateNx(sorted, refTotal, 50);

            return new ReferenceMisassemblyReport(
                _reloc, _trans, _inv, _local, _scfExt, _scfLoc, _scfReloc, _scfTrans, _scfInv,
                _misContigs, _misBases, _mio, _unaligned, _partial, _fullBases + _partialBases, _amb,
                sorted, _ctgAligned, covered, genomeSize,
                covered > 0 ? covered * 100.0 / genomeSize : 0.0,
                covered > 0 ? (_ctgAligned + _mio + _ambExtra) / (double)covered : 0.0,
                na50, la50, nga50, lga50, _ambLen, _ambExtra);
        }

        private static int CountN(string s, int from, int to)
        {
            // s[from..to) clamped like a Python slice
            from = Math.Max(0, from); to = Math.Min(s.Length, to);
            int n = 0;
            for (int i = from; i < to; i++) if (s[i] == 'N') n++;
            return n;
        }

        private bool IsPartiallyUnaligned(string seq, List<QuastMapping> sorted)
        {
            int prevEnd = 0;
            foreach (var a in sorted)
            {
                if (a.Start - prevEnd - 1 - CountN(seq, prevEnd, a.Start) >= _o.UnalignedPartSize) return true;
                prevEnd = a.End;
            }
            return seq.Length - prevEnd - 1 - CountN(seq, prevEnd, seq.Length) >= _o.UnalignedPartSize;
        }

        private void AnalyzeContig(string name, string seq)
        {
            int ctgLen = seq.Length;
            var filtered = _byContig.TryGetValue(name, out var all)
                ? all.Where(a => a.Len2 >= _o.MinAlignment && a.Idy >= _o.MinIdentity).ToList()
                : new List<QuastMapping>();
            if (filtered.Count == 0)
            {
                _unaligned++;
                _fullBases += ctgLen - CountN(seq, 0, ctgLen);
                return;
            }

            var sorted = filtered.OrderByDescending(a => ScoreSingle(a)).ThenByDescending(a => a.Len2).ToList();
            int topLen = sorted[0].Len2;
            double topScore = ScoreSingle(sorted[0]);
            if (topLen > ctgLen * 0.99 || ctgLen - topLen < 10)
            {
                int tops = 1, idx = 1;
                while (idx < sorted.Count && ScoreSingle(sorted[idx]) >= _o.AmbiguityScore * topScore) { tops++; idx++; }
                if (tops > 1)
                {
                    _amb++;
                    _ambLen += ctgLen;
                    if (_o.AmbiguityUsage == QuastAmbiguityUsage.None)
                        return; // QUAST: all equally good alignments skipped
                    if (_o.AmbiguityUsage == QuastAmbiguityUsage.All)
                    {
                        // "extra" bases: all alignments but the first
                        for (int t = 1; t < tops; t++)
                        {
                            _refAligns.Add(sorted[t]);
                            _ambExtra += sorted[t].Len2;
                        }
                    }
                }
                _refAligns.Add(sorted[0]);
                _alignedLengths.Add(sorted[0].Len2);
                _ctgAligned += sorted[0].Len2;
                return;
            }

            var (ambiguous, tooManySets, ordered, bestSets) = BestSets(sorted, ctgLen, seq);
            var best = bestSets[0];
            if (ambiguous)
            {
                _amb++;
                _ambLen += ctgLen;
                if (_o.AmbiguityUsage == QuastAmbiguityUsage.None)
                {
                    _ambExtra -= ctgLen - best.Uncovered;
                    return;
                }
                if (_o.AmbiguityUsage == QuastAmbiguityUsage.All)
                {
                    // alignments used by the other equally good sets but not by the best one
                    var used = tooManySets ? Enumerable.Range(0, ordered.Count).ToHashSet() : bestSets.SelectMany(b => b.Indexes).ToHashSet();
                    foreach (int i in used.Except(best.Indexes).OrderBy(i => i))
                    {
                        _refAligns.Add(ordered[i]);
                        _ambExtra += ordered[i].Len2;
                    }
                }
            }
            var real = best.Indexes.Select(i => ordered[i]).ToList();

            if (real.Count == 1)
            {
                var a = real[0];
                _alignedLengths.Add(a.Len2);
                _ctgAligned += a.Len2;
                int begin = a.Start, end = a.End;
                long unalignedBases = (begin - 1) + (ctgLen - end);
                int nUnal = CountN(seq, 0, begin - 1) + CountN(seq, end, ctgLen);
                if (IsPartiallyUnaligned(seq, real))
                {
                    _partial++;
                    _partialBases += unalignedBases - nUnal;
                }
                _refAligns.Add(a);
                return;
            }

            var srt = real.OrderBy(a => a.End).ThenBy(a => a.Start).ToList();
            long unaligned = best.Uncovered;
            int nsUnal = 0, prevPos = 0;
            foreach (var a in srt)
            {
                nsUnal += CountN(seq, prevPos, a.Start - 1);
                prevPos = a.End;
            }
            nsUnal += CountN(seq, prevPos, ctgLen);
            long alignedInContig = ctgLen - unaligned;
            int acgt = ctgLen - CountN(seq, 0, ctgLen);
            if (IsPartiallyUnaligned(seq, srt))
            {
                _partial++;
                _partialBases += unaligned - nsUnal;
            }
            if (alignedInContig < _o.UnalignedMisassemblyThreshold * acgt)
            {
                _ctgAligned += srt.Sum(a => (long)a.Len2);
                foreach (var a in srt)
                {
                    _alignedLengths.Add(a.Len2);
                    _refAligns.Add(a);
                }
                return;
            }

            ProcessMisassembledContig(srt, seq);
        }

        // ---- is_misassembly & helpers -------------------------------------------------------

        private (long Distance, bool Cyclic) DistanceBetween(QuastMapping a1, QuastMapping a2, int? cyclicLen = null)
        {
            long d12 = a2.S1 - a1.E1 - 1, d21 = a1.S1 - a2.E1 - 1, d;
            if (a1.PosStrand && a2.PosStrand) d = d12;
            else if (!a1.PosStrand && !a2.PosStrand) d = d21;
            else d = a2.S1 > a1.S1 ? d12 : d21;

            bool cyclic = false;
            if (cyclicLen is int cl)
            {
                long cd = d;
                if (a1.E1 < a2.E1 && cl + d21 < _o.ExtensiveMisassemblySize) cd = cl + d21;
                else if (a1.E1 >= a2.E1 && cl + d12 < _o.ExtensiveMisassemblySize) cd = cl + d12;
                if (Math.Abs(cd) < Math.Abs(d)) { d = cd; cyclic = true; }
            }
            return (d, cyclic);
        }

        private static long CyclicBackEndsOverlap(QuastMapping a1, QuastMapping a2)
        {
            long d12 = a2.S1 - a1.E1 - 1, d21 = a1.S1 - a2.E1 - 1;
            return a2.S1 > a1.S1 ? Math.Max(0, -d12) : Math.Max(0, -d21);
        }

        private bool IsGapFilledNs(string seq, QuastMapping a1, QuastMapping a2)
        {
            int from = Math.Min(a1.End, seq.Length), to = Math.Min(Math.Max(a2.Start - 1, 0), seq.Length);
            if (to <= from || _o.NsBreakThreshold > to - from)
                return _o.NsBreakThreshold == 0;
            int run = 0;
            for (int i = from; i < to; i++)
            {
                run = seq[i] == 'N' ? run + 1 : 0;
                if (run >= _o.NsBreakThreshold) return true;
            }
            return _o.NsBreakThreshold == 0;
        }

        private bool IsMisassembly(QuastMapping a1, QuastMapping a2, string seq, out MisAux aux, bool cyclicContig = false)
        {
            long dc = a2.Start - a1.End - 1;
            if (cyclicContig) dc += seq.Length;
            long dr; bool cm;
            if (_o.CircularReference && a1.Ref == a2.Ref)
                (dr, cm) = DistanceBetween(a1, a2, _refLens[a1.Ref]);
            else
                (dr, cm) = DistanceBetween(a1, a2);

            long mio = 0;
            if (dc < 0)
            {
                if (dr >= 0) mio = -dc;
                else if (-dr < -dc) mio = dr - dc;
            }
            bool strand1 = a1.S2 <= a1.E2, strand2 = a2.S2 <= a2.E2;
            long inc = dr - dc;
            aux = new MisAux(inc, (int)dc, (int)mio, cm, false);

            if (seq.Length > 0 && Math.Abs(inc) <= _o.ScaffoldGapMaxSize && a1.Ref == a2.Ref
                && a1.PosStrand == a2.PosStrand && a1.PosStrand == (a1.S1 < a2.S1) && IsGapFilledNs(seq, a1, a2))
            {
                aux = aux with { IsScaffoldGap = true };
                return false;
            }
            if (cm && CyclicBackEndsOverlap(a1, a2) > Math.Abs(inc))
                aux = aux with { Inconsistency = -CyclicBackEndsOverlap(a1, a2) };
            return a1.Ref != a2.Ref || Math.Abs(aux.Inconsistency) > _o.ExtensiveMisassemblySize || strand1 != strand2;
        }

        /// <summary>exclude_internal_overlaps without CIGAR: returns the decrease of a1.Len2.</summary>
        private static int ExcludeInternalOverlaps(QuastMapping a1, QuastMapping a2)
        {
            int dc = a2.Start - a1.End - 1;
            if (dc >= 0) return 0;
            int prev = a1.Len2;
            if (a1.Len2 >= a2.Len2)
            {
                int ns = a1.End + 1;
                if (a2.S2 < a2.E2) { a2.S1 += ns - a2.S2; a2.S2 = ns; a2.Len2 = a2.E2 - a2.S2 + 1; }
                else { a2.E1 -= ns - a2.E2; a2.E2 = ns; a2.Len2 = a2.S2 - a2.E2 + 1; }
            }
            else
            {
                int ne = a2.Start - 1;
                if (a1.S2 < a1.E2) { a1.E1 -= a1.E2 - ne; a1.E2 = ne; a1.Len2 = a1.E2 - a1.S2 + 1; }
                else { a1.S1 += a1.S2 - ne; a1.S2 = ne; a1.Len2 = a1.S2 - a1.E2 + 1; }
            }
            return prev - a1.Len2;
        }

        private void ProcessMisassembledContig(List<QuastMapping> sorted, string seq)
        {
            var prev = sorted[0];
            long curLen = prev.Len2;
            bool misassembled = false;
            var info = new List<(int Overlap, bool Extensive, MisAux Aux, char Type)>();
            for (int i = 0; i < sorted.Count - 1; i++)
            {
                var next = sorted[i + 1];
                int overlap = ExcludeInternalOverlaps(prev, next);
                bool ext = IsMisassembly(prev, next, seq, out var aux);
                char type = '\0';
                if (ext)
                {
                    if (prev.Ref != next.Ref) type = 'T';
                    else type = Math.Abs(aux.Inconsistency) > _o.ExtensiveMisassemblySize ? 'R' : 'I';
                }
                info.Add((overlap, ext, aux, type));
                prev = next;
            }

            prev = sorted[0];
            var blocks = new List<long>();
            QuastMapping last = prev;
            for (int i = 0; i < sorted.Count - 1; i++)
            {
                var next = sorted[i + 1];
                var (overlap, ext, aux, type) = info[i];
                curLen -= overlap;
                long inc = aux.Inconsistency;
                int dc = aux.DistanceOnContig;
                _mio += aux.InternalOverlap;
                _refAligns.Add(prev);

                if (aux.IsScaffoldGap)
                {
                    if (Math.Abs(inc) > _o.ExtensiveMisassemblySize) _scfExt++; else _scfLoc++;
                }
                else if (ext)
                {
                    misassembled = true;
                    blocks.Add(curLen);
                    curLen = 0;
                    bool gap = IsGapFilledNs(seq, prev, next);
                    switch (type)
                    {
                        case 'T':
                            _trans++;
                            if (gap) _scfTrans++;
                            break;
                        case 'R':
                            _reloc++;
                            if (gap) _scfReloc++;
                            break;
                        default:
                            _inv++;
                            if (gap) _scfInv++;
                            break;
                    }
                }
                else if (inc == 0 && aux.CyclicMoment)
                {
                    // not a misassembly (linear representation of a circular genome)
                }
                else
                {
                    int from = Math.Min(prev.End, seq.Length), to = Math.Max(from, Math.Min(next.Start - 1, seq.Length));
                    int nonN = (to - from) - CountN(seq, from, to);
                    if (Math.Abs(inc) < _o.LocalMisassemblySize && nonN <= Math.Max(_o.MinAlignment, _o.LocalMisassemblySize - 1))
                    {
                        // stretch of mismatches / indel: not a misassembly
                    }
                    else
                    {
                        if (_o.StrictNA) { blocks.Add(curLen); curLen = 0; }
                        _local++;
                    }
                }

                prev = next;
                last = next;
                curLen += prev.Len2 - (dc < 0 ? -dc : 0);
            }

            _refAligns.Add(last);
            blocks.Add(curLen);
            long contigAligned = blocks.Sum();

            if (_o.CircularReference && blocks.Count > 1 && sorted[^1].Ref == sorted[0].Ref
                && contigAligned >= 0.95 * _refLens[sorted[0].Ref])
            {
                bool ext = IsMisassembly(sorted[^1], sorted[0], seq, out var aux, cyclicContig: true);
                if (!ext && !aux.IsScaffoldGap
                    && (!_o.StrictNA || Math.Abs(aux.Inconsistency) < _o.LocalMisassemblySize))
                {
                    blocks[0] += blocks[^1];
                    blocks.RemoveAt(blocks.Count - 1);
                }
            }

            foreach (long b in blocks) _alignedLengths.Add((int)b);
            _ctgAligned += contigAligned;
            if (misassembled)
            {
                _misContigs++;
                _misBases += seq.Length;
            }
        }

        // ---- best_set_selection ----------------------------------------------------------------

        private sealed record ScoredSet(double Score, List<int> Indexes, long Uncovered);

        private sealed class PutativeSet
        {
            public List<int> Indexes; public double Drop; public long Uncovered;
            public PutativeSet(List<int> i, double d, long u) { Indexes = i; Drop = d; Uncovered = u; }
            public static bool Less(PutativeSet a, PutativeSet b) => a.Drop < b.Drop || (a.Drop == b.Drop && a.Uncovered < b.Uncovered);
        }

        // CPython heapq (heappush/heappop with _siftdown/_siftup): identical tie behaviour.
        private static void HeapPush(List<PutativeSet> heap, PutativeSet item)
        {
            heap.Add(item);
            SiftDown(heap, 0, heap.Count - 1);
        }

        private static PutativeSet HeapPop(List<PutativeSet> heap)
        {
            var last = heap[^1];
            heap.RemoveAt(heap.Count - 1);
            if (heap.Count == 0) return last;
            var result = heap[0];
            heap[0] = last;
            SiftUp(heap, 0);
            return result;
        }

        private static void SiftDown(List<PutativeSet> heap, int start, int pos)
        {
            var item = heap[pos];
            while (pos > start)
            {
                int parentPos = (pos - 1) >> 1;
                var parent = heap[parentPos];
                if (PutativeSet.Less(item, parent)) { heap[pos] = parent; pos = parentPos; continue; }
                break;
            }
            heap[pos] = item;
        }

        private static void SiftUp(List<PutativeSet> heap, int pos)
        {
            int end = heap.Count, start = pos;
            var item = heap[pos];
            int child = 2 * pos + 1;
            while (child < end)
            {
                int right = child + 1;
                if (right < end && !PutativeSet.Less(heap[child], heap[right])) child = right;
                heap[pos] = heap[child];
                pos = child;
                child = 2 * pos + 1;
            }
            heap[pos] = item;
            SiftDown(heap, start, pos);
        }

        /// <summary>QUAST <c>BSS_critical_number_of_aligns</c>: above this many alignments the speed-up heuristics apply.</summary>
        private const int BssCriticalNumberOfAligns = 100;
        /// <summary>QUAST <c>BSS_MAX_SETS_NUMBER</c>: at most this many almost equally good sets are collected.</summary>
        private const int BssMaxSetsNumber = 10;

        /// <summary>QUAST <c>PSA</c> (possibly solid alignment): an alignment with a long enough unique stretch is surely in the best set.</summary>
        private sealed class Psa
        {
            private readonly int MaxSingleSidePenalty, MinUniqueLen;
            private readonly double OverlapPenaltyCoeff;
            public readonly QuastMapping Align;
            public int NumSides, Start, UniqueEnd, TotalUniqueLen;
            private readonly double _endOverlapPenalty;
            private double _startOverlapPenalty;

            public Psa(int maxSingleSidePenalty, double overlapPenaltyCoeff, int minUniqueLen,
                QuastMapping align, int? ctgUniqueEnd = null, int numSides = 2)
            {
                MaxSingleSidePenalty = maxSingleSidePenalty; OverlapPenaltyCoeff = overlapPenaltyCoeff; MinUniqueLen = minUniqueLen;
                Align = align; NumSides = numSides; Start = align.Start;
                UniqueEnd = ctgUniqueEnd is int u ? Math.Min(align.End, u) : align.End;
                int endOverlap = ctgUniqueEnd is int u2 ? Math.Max(0, align.End - u2) : 0;
                _endOverlapPenalty = Math.Min(endOverlap * OverlapPenaltyCoeff, MaxSingleSidePenalty);
                _startOverlapPenalty = MaxSingleSidePenalty;
            }

            public void SetLastPsa() { NumSides = 1; _startOverlapPenalty = 0; }

            public bool IsSolid() => TotalUniqueLen > Math.Max(MinUniqueLen - 1,
                NumSides * MaxSingleSidePenalty + _startOverlapPenalty + _endOverlapPenalty);

            public bool CouldBeSolid() => (UniqueEnd - Start + 1) + TotalUniqueLen
                > NumSides * MaxSingleSidePenalty + _startOverlapPenalty + _endOverlapPenalty;

            public void Intersect(QuastMapping other)
            {
                TotalUniqueLen += Math.Max(0, UniqueEnd - Math.Max(other.End, Start - 1));
                UniqueEnd = Math.Max(Start - 1, Math.Min(UniqueEnd, other.Start - 1));
                if (other.Start < Start)
                {
                    int startOverlap = Math.Max(0, other.End - Start + 1);
                    _startOverlapPenalty = Math.Min(startOverlap * OverlapPenaltyCoeff, MaxSingleSidePenalty);
                }
            }
        }

        /// <summary>
        /// QUAST <c>get_best_aligns_sets</c>: returns (is ambiguous, too many best sets, alignments sorted by contig end, best sets
        /// with the very best first). With more than 100 alignments the solid-alignment pruning is applied and, unless
        /// <c>--ambiguity-usage all</c>, the ambiguity check is skipped (one set, not ambiguous).
        /// </summary>
        private (bool Ambiguous, bool TooManySets, List<QuastMapping> Ordered, List<ScoredSet> Best) BestSets(List<QuastMapping> input, int ctgLen, string seq)
        {
            int extPen = Math.Max(50, Math.Min(250, (int)Math.Round(ctgLen * 0.05, MidpointRounding.ToEven))) - 1;
            int locPen = Math.Max(2, Math.Min(25, (int)Math.Round(ctgLen * 0.01, MidpointRounding.ToEven))) - 1;
            var aligns = input.OrderBy(a => a.End).ThenBy(a => a.Len2).ToList();
            var solids = new List<QuastMapping>();
            if (aligns.Count > BssCriticalNumberOfAligns)
            {
                aligns = PruneBySolidAlignments(aligns, solids, extPen, 0.5, _o.MinAlignment);
            }

            var sets = new List<ScoredSet> { new(0, new List<int>(), ctgLen) };
            double max = 0;
            int curSolid = -1, nextSolid = -1;
            solids = solids.OrderByDescending(a => a.End).ThenByDescending(a => a.Len2).ToList();
            for (int idx = 0; idx < aligns.Count; idx++)
            {
                double localMax = 0;
                ScoredSet? created = null;
                if (solids.Count > 0 && ReferenceEquals(aligns[idx], solids[^1]))
                {
                    nextSolid = idx;
                    solids.RemoveAt(solids.Count - 1);
                }
                for (int s = sets.Count - 1; s >= 0; s--)
                {
                    if (sets[s].Indexes.Count > 0 && sets[s].Indexes[^1] < curSolid) break;
                    var cur = sets[s].Indexes.Select(i => aligns[i]).Append(aligns[idx]).ToList();
                    var (score, unc) = GetScore(sets[s].Score, cur, sets[s].Uncovered, seq, extPen, locPen);
                    if (score is not double sc) continue;
                    if (sc > localMax)
                    {
                        localMax = sc;
                        created = new ScoredSet(sc, new List<int>(sets[s].Indexes) { idx }, unc);
                    }
                }
                if (created is not null)
                {
                    sets.Add(created);
                    if (localMax > max) max = localMax;
                }
                if (nextSolid != curSolid) curSolid = nextSolid;
            }

            // best_set_selection.py tests the (possibly solid-pruned) list again, not the original count
            if (aligns.Count > BssCriticalNumberOfAligns && _o.AmbiguityUsage != QuastAmbiguityUsage.All)
            {
                // speed-up: ambiguity not checked; the last set reaching the maximal score
                int k = sets.Count - 1;
                while (sets[k].Score != max) k--;
                return (false, false, aligns, new List<ScoredSet> { sets[k] });
            }

            double allowed = max - max * _o.AmbiguityScore;
            var putative = new List<PutativeSet>();
            var best = new List<ScoredSet>();
            foreach (var set in sets)
            {
                double drop = max - set.Score;
                if (drop <= allowed)
                    HeapPush(putative, new PutativeSet(new List<int> { set.Indexes[^1] }, drop, set.Uncovered));
            }

            bool ambiguityCheckIsNeeded = true, tooMuch = false;
            while (putative.Count > 0)
            {
                var p = HeapPop(putative);
                if (p.Indexes[0] == -1)
                {
                    best.Add(new ScoredSet(max - p.Drop, p.Indexes.Skip(1).ToList(), p.Uncovered));
                    if (ambiguityCheckIsNeeded && best.Count == 1)
                    {
                        if (putative.Count == 0) return (false, tooMuch, aligns, best);
                        if (_o.AmbiguityUsage != QuastAmbiguityUsage.All) return (true, tooMuch, aligns, best);
                        ambiguityCheckIsNeeded = false;
                    }
                    if (best.Count >= BssMaxSetsNumber)
                    {
                        tooMuch = putative.Count > 0;
                        break;
                    }
                    continue;
                }

                var align = aligns[p.Indexes[0]];
                double localMax = 0;
                long localUnc = p.Uncovered;
                var preds = new List<(int Set, double Score, long Unc)>();
                for (int s = 0; s < sets.Count; s++)
                {
                    var ix = sets[s].Indexes;
                    if (ix.Count > 0 && ix[^1] >= p.Indexes[0]) break;
                    var cur = ix.Select(i => aligns[i]).Append(align).ToList();
                    var (score, unc) = GetScore(sets[s].Score, cur, sets[s].Uncovered, seq, extPen, locPen);
                    if (score is double sc)
                    {
                        preds.Add((s, sc, unc));
                        if (sc > localMax) { localMax = sc; localUnc = unc; }
                        else if (sc == localMax && unc < localUnc) localUnc = unc;
                    }
                }
                foreach (var (s, sc, unc) in preds)
                {
                    double drop = localMax - sc + p.Drop;
                    if (drop > allowed) continue;
                    int newIndex = sets[s].Indexes.Count > 0 ? sets[s].Indexes[^1] : -1;
                    var idxs = new List<int> { newIndex };
                    idxs.AddRange(p.Indexes);
                    HeapPush(putative, new PutativeSet(idxs, drop, unc + (p.Uncovered - localUnc)));
                }
            }
            return (true, tooMuch, aligns, best);
        }

        /// <summary>QUAST first step of the speed-up: collect solid alignments, drop the alignments inside solid regions.</summary>
        private static List<QuastMapping> PruneBySolidAlignments(List<QuastMapping> sortedAligns, List<QuastMapping> solids,
            int maxSingleSidePenalty, double overlapPenaltyCoeff, int minUniqueLen)
        {
            var cur = new Psa(maxSingleSidePenalty, overlapPenaltyCoeff, minUniqueLen, sortedAligns[^1], numSides: 1);
            int ctgUniqueEnd = cur.Start;
            Psa? curPsa = cur;
            for (int i = sortedAligns.Count - 2; i >= 0; i--)
            {
                var align = sortedAligns[i];
                if (curPsa is null || !curPsa.CouldBeSolid())
                {
                    if (align.Start < ctgUniqueEnd)
                    {
                        curPsa = new Psa(maxSingleSidePenalty, overlapPenaltyCoeff, minUniqueLen, align, ctgUniqueEnd);
                        ctgUniqueEnd = curPsa.Start;
                    }
                    continue;
                }
                curPsa.Intersect(align);
                if (curPsa.IsSolid())
                {
                    solids.Add(curPsa.Align);
                    curPsa = null;
                }
                if (align.Start < ctgUniqueEnd)
                {
                    curPsa = new Psa(maxSingleSidePenalty, overlapPenaltyCoeff, minUniqueLen, align, ctgUniqueEnd);
                    ctgUniqueEnd = curPsa.Start;
                }
            }
            if (curPsa is not null)
            {
                curPsa.SetLastPsa();
                if (curPsa.CouldBeSolid())
                    solids.Add(curPsa.Align);
            }
            if (solids.Count == 0)
                return sortedAligns;

            var regions = new List<(int Start, int End)>();
            var region = (Start: solids[0].Start, End: solids[0].End);
            foreach (var align in solids.Skip(1))
            {
                if (align.End + 1 < region.Start)
                {
                    regions.Add(region);
                    region = (align.Start, align.End);
                }
                else
                    region.Start = align.Start;
            }
            regions.Add(region);

            var filtered = new List<QuastMapping>(solids);
            int idx = 0;
            bool exhausted = false;
            region = regions[^1];
            regions.RemoveAt(regions.Count - 1);
            for (idx = 0; idx < sortedAligns.Count && !exhausted; idx++)
            {
                var align = sortedAligns[idx];
                if (solids.Any(x => ReferenceEquals(x, align))) continue;
                while (!(region.Start <= align.Start && align.End <= region.End))
                {
                    if (align.Start > region.End)
                    {
                        if (regions.Count == 0) { exhausted = true; break; } // Python: pop from empty list -> IndexError
                        region = regions[^1];
                        regions.RemoveAt(regions.Count - 1);
                        continue;
                    }
                    filtered.Add(align);
                    break;
                }
            }
            if (exhausted)
                filtered.AddRange(sortedAligns.Skip(idx - 1)); // Python: filtered_aligns += sorted_aligns[idx:] (idx of the failing alignment)
            return filtered.OrderBy(a => a.End).ThenBy(a => a.Len2).ToList();
        }

        private (double? Score, long Uncovered) GetScore(double score, List<QuastMapping> aligns, long uncovered,
            string seq, int extPen, int locPen)
        {
            if (aligns.Count > 1)
            {
                var a1 = aligns[^2] = aligns[^2].Clone();
                var a2 = aligns[^1] = aligns[^1].Clone();
                int overlapped = Math.Max(0, a1.End - a2.Start + 1);
                if (aligns.Count > 2)
                {
                    aligns[^3] = aligns[^3].Clone();
                    ExcludeInternalOverlaps(aligns[^3], a1);
                }
                int reduced = ExcludeInternalOverlaps(a1, a2);
                if (Math.Min(a1.Len2, a2.Len2) < _o.MinAlignment) return (null, 0);

                long added = AddedLength(aligns, aligns[^1]);
                uncovered -= added - reduced;
                score += ScoreSingle(a2, added) - ScoreSingle(a1, reduced);
                bool ext = IsMisassembly(a1, a2, seq, out var aux);
                double penalty;
                if (ext)
                {
                    penalty = extPen;
                    int mis;
                    if (a1.Ref != a2.Ref) mis = 3;
                    else if (Math.Abs(aux.Inconsistency) > _o.ExtensiveMisassemblySize)
                    {
                        mis = 2;
                        score -= Math.Abs((double)aux.Inconsistency) / _refLens[a1.Ref];
                    }
                    else mis = 1;
                    score -= mis - 1;
                }
                else if (Math.Abs(aux.Inconsistency) >= _o.LocalMisassemblySize && !aux.IsScaffoldGap) penalty = locPen;
                else if (aux.IsScaffoldGap) penalty = 5;
                else penalty = 0;
                score -= penalty + Math.Min(overlapped * 0.5, penalty);
            }
            else
            {
                score += ScoreSingle(aligns[^1]);
                uncovered -= aligns[^1].Len2;
            }
            return (score, uncovered);
        }

        private static long AddedLength(List<QuastMapping> setAligns, QuastMapping cur)
        {
            int idx = setAligns.Count - 2;
            var last = setAligns[idx];
            long right = cur.End - Math.Max(cur.Start - 1, last.End);
            long left = 0;
            while (cur.Start < last.Start)
            {
                left += last.Start - cur.Start;
                idx--;
                if (idx >= 0)
                {
                    int prevStart = last.Start;
                    last = setAligns[idx];
                    left -= Math.Max(0, Math.Min(prevStart, last.End) - cur.Start + 1);
                }
                else break;
            }
            return right + left;
        }
    }

    #endregion
}
