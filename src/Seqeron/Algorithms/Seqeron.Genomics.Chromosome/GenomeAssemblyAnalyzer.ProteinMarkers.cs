using Seqeron.Genomics.Alignment;
namespace Seqeron.Genomics.Chromosome;

// Translated protein marker search (tblastn; A11-2 of the B10 audit): protein markers against the six-frame translation
// of the assembly, classified with the compleasm rules shared with the nucleotide marker search. The tblastn pipeline
// (translation, word lookup, extension, composition-based statistics, E-values) is BlastTranslatedSearch of the Alignment
// project; this file holds the -db statistics, the explicit exhaustive engine and the marker-level results.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>BLAST+ <c>tblastn</c> word size (protein words are 3 residues).</summary>
    public const int ProteinSeedWordSize = 3;

    /// <summary>BLAST+ tblastn neighbourhood word score threshold T (<c>-threshold</c>, default 13 for BLOSUM62).</summary>
    public const int ProteinNeighborhoodThreshold = 13;

    /// <summary>BLAST+ tblastn two-hit window A (<c>-window_size</c>, default 40).</summary>
    public const int ProteinTwoHitWindow = 40;

    /// <summary>
    /// Default E-value cut-off of the protein marker search: 1e-3, BUSCO's <c>tblastn -evalue</c> (BUSCO 5
    /// <c>tblastn.py</c>); the BLAST+ default is 10. Without a cut-off, chance alignments with identity above
    /// compleasm's 0.4 would classify absent markers as Fragmented.
    /// </summary>
    public const double DefaultProteinMaxEValue = 1e-3;

    /// <summary>How candidate protein HSPs are produced from the seeded diagonals.</summary>
    public enum ProteinExtension
    {
        /// <summary>One exhaustive Smith-Waterman-Gotoh alignment per seeded cluster (explicit mode; the pre-R3-WP11 default).</summary>
        Exhaustive,
        /// <summary>
        /// The BLAST+ tblastn pipeline: two-hit ungapped X-drop extension, preliminary gapped X-drop extension (15 bits),
        /// traceback with the final X-drop (25 bits), common-endpoint purge, re-evaluation and containment
        /// (<see cref="BlastProteinExtension"/>).
        /// </summary>
        BlastXDrop
    }

    /// <summary>tblastn <c>-comp_based_stats</c>: composition-based statistics of the protein marker search.</summary>
    public enum CompositionBasedStatistics
    {
        /// <summary><c>-comp_based_stats 0</c>: the plain BLOSUM62 matrix (F460-F464 reproduce it).</summary>
        None = 0,
        /// <summary><c>-comp_based_stats 1</c>: Composition-based statistics (Schaffer 2001): the matrix is rescaled to the λ of the pair's composition, then every HSP is realigned.</summary>
        Mode1 = 1,
        /// <summary><c>-comp_based_stats 2</c>: conditional compositional score matrix adjustment (Altschul 2005; tblastn default).</summary>
        Mode2 = 2,
        /// <summary><c>-comp_based_stats 3</c>: unconditional compositional score matrix adjustment.</summary>
        Mode3 = 3,
    }

    /// <summary>compleasm <c>--min_identity</c> default for protein markers (0.4).</summary>
    public const double DefaultProteinIdentityThreshold = 0.4;

    /// <summary>
    /// Assesses assembly completeness with protein marker genes searched by translated alignment
    /// (tblastn-style): every marker is classified Complete single-copy, Complete duplicated, Fragmented or Missing.
    /// </summary>
    /// <remarks>
    /// Hits come from <see cref="FindProteinMarkerHits"/>; classification, thresholds and percentages are those of
    /// <see cref="AssessCompleteness"/> (compleasm <c>record_1st_gene_label</c>, BUSCO percentages) with compleasm's
    /// protein default identity 0.4. The search is the tblastn pipeline of <see cref="FindProteinMarkerHits"/> (default
    /// <see cref="ProteinExtension.BlastXDrop"/>: two-hit seeding, gapped X-drop extension, composition-based statistics Mode2 and
    /// HSP sum statistics; zero, one or many HSPs per diagonal). Frame-shifts and introns are not modelled within one HSP (tblastn
    /// has none either; BUSCO/compleasm splice by miniprot, a separate item).
    /// </remarks>
    /// <param name="assembly">Assembly sequences (id, nucleotide sequence).</param>
    /// <param name="proteinMarkers">Marker proteins (id, amino-acid sequence).</param>
    /// <param name="identityThreshold">compleasm <c>min_identity</c> in [0, 1] (default 0.4).</param>
    /// <param name="coverageThreshold">compleasm <c>min_complete</c> in [0, 1] (default 0.9).</param>
    /// <param name="minLengthFraction">compleasm <c>min_length_percent</c> in [0, 1] (default 0.6).</param>
    /// <param name="neighborhoodThreshold">BLAST word score threshold T (default 13), at least 1.</param>
    /// <param name="twoHitWindow">Two-hit window A in residues (default 40); 0 = one-hit seeding.</param>
    /// <param name="maxEValue">E-value cut-off (&gt; 0, default <see cref="DefaultProteinMaxEValue"/>); null = no filter.</param>
    /// <param name="geneticCode">Genetic code of the six-frame translation (default Standard = NCBI table 1; tblastn <c>-db_gencode</c>).</param>
    /// <param name="compositionBasedStatistics">tblastn <c>-comp_based_stats</c>; null (default) = the tblastn default <see cref="CompositionBasedStatistics.Mode2"/> with the
    /// BLAST X-drop extension and the plain matrix with the exhaustive engine; an explicit mode other than None needs the BLAST X-drop extension.</param>
    /// <param name="segCompatibility">SEG filter of composition-based statistics, see <see cref="FindProteinMarkerHits"/> (default <see cref="SegCompatibility.BlastPlus"/>).</param>
    public static CompletenessResult AssessProteinCompleteness(
        IEnumerable<(string Id, string Sequence)> assembly,
        IEnumerable<(string GeneId, string Sequence)> proteinMarkers,
        double identityThreshold = DefaultProteinIdentityThreshold,
        double coverageThreshold = 0.9,
        double minLengthFraction = DefaultMarkerMinLengthFraction,
        int neighborhoodThreshold = ProteinNeighborhoodThreshold,
        int twoHitWindow = ProteinTwoHitWindow,
        double? maxEValue = DefaultProteinMaxEValue,
        GeneticCode? geneticCode = null,
        bool sumStatistics = true,
        ProteinExtension extension = ProteinExtension.BlastXDrop,
        CompositionBasedStatistics? compositionBasedStatistics = null,
        SegCompatibility segCompatibility = SegCompatibility.BlastPlus)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(proteinMarkers);
        ValidateFraction(identityThreshold, nameof(identityThreshold));
        ValidateFraction(coverageThreshold, nameof(coverageThreshold));
        ValidateFraction(minLengthFraction, nameof(minLengthFraction));
        ValidateProteinSearchOptions(neighborhoodThreshold, twoHitWindow, maxEValue);

        var assemblySeqs = MaterializeAssembly(assembly, nameof(assembly));
        var markers = proteinMarkers.Select(g => RequireProteinMarker(g.GeneId, g.Sequence, nameof(proteinMarkers))).ToList();
        if (markers.Count == 0)
            return new CompletenessResult(0, 0, 0, 0, 0, 0, 0, 0);

        var frames = TranslateAssembly(assemblySeqs, geneticCode);
        long totalNucleotides = assemblySeqs.Sum(s => (long)s.Sequence.Length);
        int single = 0, duplicated = 0, fragmented = 0, missing = 0;
        foreach (string marker in markers)
        {
            var hits = FindProteinHitsCore(marker, assemblySeqs, frames, totalNucleotides, neighborhoodThreshold, twoHitWindow, maxEValue, sumStatistics, extension,
                ResolveCompositionBasedStatistics(compositionBasedStatistics, extension, twoHitWindow), segCompatibility);
            switch (ClassifyMarker(hits, identityThreshold, coverageThreshold, minLengthFraction))
            {
                case MarkerClass.Single: single++; break;
                case MarkerClass.Duplicated: duplicated++; break;
                case MarkerClass.Fragmented: fragmented++; break;
                default: missing++; break;
            }
        }

        int n = markers.Count;
        int complete = single + duplicated;
        return new CompletenessResult(n, complete, single, duplicated, fragmented, missing,
            complete / (double)n * 100, duplicated / (double)n * 100);
    }

    /// <summary>
    /// Finds the local protein alignments of one marker to the six-frame translation of the assembly (tblastn).
    /// </summary>
    /// <remarks>
    /// <para><b>Seeding</b> (BLAST+ tblastn): every marker 3-mer's neighbourhood (all words over the 28 NCBIstdaa letters, J, U, O, B, Z, X and '*' included,
    /// scoring ≥ <paramref name="neighborhoodThreshold"/> with the BLAST+ toolkit BLOSUM62, in which
    /// J has its own row, U scores as C, O as X and X scores −1) is looked up in each translated frame; a pair of non-overlapping
    /// word hits on one diagonal within <paramref name="twoHitWindow"/> residues triggers the diagonal (two-hit method; 0 = one-hit).
    /// The word finder and the preliminary extension of the X-drop pipeline read the translation of the 2-bit packed contig (every
    /// ambiguity code replaced by the pseudo-random base that <c>makeblastdb</c> stores); the traceback and composition-based
    /// statistics read the contig as given, with every ambiguous codon that has no single residue as X.
    /// With the default <see cref="ProteinExtension.BlastXDrop"/> every trigger is extended by the BLAST+ ungapped and gapped X-drop
    /// engine (<see cref="BlastProteinExtension"/>; BLOSUM62, gap 11 + k·1), which yields any number of HSPs per diagonal. With
    /// <see cref="ProteinExtension.Exhaustive"/> the triggered diagonals are clustered (split where they differ by more than half the
    /// marker length) and each cluster is aligned once by Smith-Waterman-Gotoh under the same matrix (<see cref="BlastProteinExtension.LocalAlign"/>) against its frame window.</para>
    /// <para><b>Statistics</b>: bit score from BLOSUM62 11/1 (λ 0.267, K 0.041); E-value by Spouge's finite-size correction
    /// as BLAST+ 2.x reports gapped protein hits (<see cref="BlastStatistics.SpougeEValue"/>): m = marker length, n = length of
    /// the translated frame, scaled to the database by (total assembly length / 3) / n (BLAST <c>BLAST_SpougeStoE</c>,
    /// <c>Blast_HSPListGetEvalues</c>). Composition-based statistics (<paramref name="compositionBasedStatistics"/>, tblastn <c>-comp_based_stats</c>, default 2 with the BLAST X-drop extension): the preliminary HSPs are realigned with the composition-adjusted, x32 scaled matrix on the SEG-filtered subject window (<see cref="BlastCompositionRedo"/>); HSP sum statistics follow <paramref name="sumStatistics"/>.</para>
    /// <para><b>Coordinates</b>: <c>Start</c>/<c>End</c> are 0-based inclusive nucleotide positions on the forward strand
    /// (the codons of the aligned residues), <c>Strand</c> '+' for frames +1..+3 and '-' for −1..−3;
    /// <c>MarkerStart</c>/<c>MarkerEnd</c> are 0-based protein positions.</para>
    /// </remarks>
    /// <param name="geneticCode">Genetic code of the six-frame translation (default Standard = NCBI table 1; tblastn <c>-db_gencode</c>).</param>
    /// <param name="compositionBasedStatistics">tblastn <c>-comp_based_stats</c>; null (default) = <see cref="CompositionBasedStatistics.Mode2"/> with the BLAST X-drop
    /// extension, the plain matrix with the exhaustive engine; an explicit mode other than None needs the BLAST X-drop extension.</param>
    /// <param name="segCompatibility">SEG filter of the subject window used by composition-based statistics: <see cref="SegCompatibility.BlastPlus"/> (default, what
    /// <c>tblastn</c> masks) or <see cref="SegCompatibility.None"/> (every segment of a left trim kept, the earlier behaviour).</param>
    /// <returns>Hits ordered by strand ('+' first), sequence order, then start.</returns>
    public static IReadOnlyList<MarkerHit> FindProteinMarkerHits(
        string proteinMarker,
        IEnumerable<(string Id, string Sequence)> assembly,
        int neighborhoodThreshold = ProteinNeighborhoodThreshold,
        int twoHitWindow = ProteinTwoHitWindow,
        double? maxEValue = DefaultProteinMaxEValue,
        GeneticCode? geneticCode = null,
        bool sumStatistics = true,
        ProteinExtension extension = ProteinExtension.BlastXDrop,
        CompositionBasedStatistics? compositionBasedStatistics = null,
        SegCompatibility segCompatibility = SegCompatibility.BlastPlus)
    {
        ArgumentNullException.ThrowIfNull(proteinMarker);
        ArgumentNullException.ThrowIfNull(assembly);
        ValidateProteinSearchOptions(neighborhoodThreshold, twoHitWindow, maxEValue);
        string marker = RequireProteinMarker("marker", proteinMarker, nameof(proteinMarker));
        var seqs = MaterializeAssembly(assembly, nameof(assembly));
        return FindProteinHitsCore(marker, seqs, TranslateAssembly(seqs, geneticCode), seqs.Sum(s => (long)s.Sequence.Length),
            neighborhoodThreshold, twoHitWindow, maxEValue, sumStatistics, extension,
                ResolveCompositionBasedStatistics(compositionBasedStatistics, extension, twoHitWindow), segCompatibility);
    }

    // tblastn runs -comp_based_stats 2 unless told otherwise; the exhaustive engine (and one-hit seeding, which has no tblastn counterpart) keeps the plain matrix
    private static CompositionBasedStatistics ResolveCompositionBasedStatistics(CompositionBasedStatistics? requested, ProteinExtension extension, int twoHitWindow)
    {
        if (!Enum.IsDefined(requested ?? CompositionBasedStatistics.None))
            throw new ArgumentOutOfRangeException(nameof(requested), requested, "Unknown composition-based statistics mode.");
        return requested ?? (extension == ProteinExtension.BlastXDrop && twoHitWindow > 0 ? CompositionBasedStatistics.Mode2 : CompositionBasedStatistics.None);
    }

    private static void ValidateProteinSearchOptions(int neighborhoodThreshold, int twoHitWindow, double? maxEValue)
    {
        if (neighborhoodThreshold < 1)
            throw new ArgumentOutOfRangeException(nameof(neighborhoodThreshold), neighborhoodThreshold, "The word score threshold must be at least 1.");
        if (twoHitWindow < 0)
            throw new ArgumentOutOfRangeException(nameof(twoHitWindow), twoHitWindow, "The two-hit window must be non-negative (0 = one-hit).");
        if (maxEValue is { } e && !(e > 0))
            throw new ArgumentOutOfRangeException(nameof(maxEValue), maxEValue, "The E-value cut-off must be positive.");
    }

    private static string RequireProteinMarker(string id, string? sequence, string paramName)
    {
        string marker = RequireMarker(id, sequence, paramName);
        foreach (char c in marker)
        {
            if (c is < 'A' or > 'Z')
                throw new ArgumentException($"Marker '{id}' contains '{c}', which is not an amino-acid letter.", paramName);
        }
        return marker;
    }

    private static List<BlastTranslatedSearch.TranslatedSubject> TranslateAssembly(List<(string Id, string Sequence)> assembly, GeneticCode? geneticCode)
        => [.. assembly.Select(a => BlastTranslatedSearch.Translate(a.Sequence, geneticCode ?? GeneticCode.Standard))];

    // tblastn of one marker against the assembly as a BLAST database (-db statistics): the pipeline itself is
    // BlastTranslatedSearch (shared with the -subject search); here are the statistics of the database, the exhaustive engine
    // and the conversion of the HSPs to nucleotide coordinates.
    private static List<MarkerHit> FindProteinHitsCore(
        string marker,
        List<(string Id, string Sequence)> assembly,
        List<BlastTranslatedSearch.TranslatedSubject> translated,
        long totalNucleotides,
        int threshold,
        int window,
        double? maxEValue,
        bool sumStatistics,
        ProteinExtension extension = ProteinExtension.Exhaustive,
        CompositionBasedStatistics cbs = CompositionBasedStatistics.None,
        SegCompatibility segCompatibility = SegCompatibility.BlastPlus)
    {
        // BLAST+ refuses an empty database (makeblastdb: "File ... is empty"), as BUSCO refuses an empty assembly file
        if (assembly.Count == 0)
            throw new ArgumentException("The assembly has no sequences.", nameof(assembly));
        int m = marker.Length;
        bool blast = extension == ProteinExtension.BlastXDrop && window > 0;
        if (cbs != CompositionBasedStatistics.None && !blast)
            throw new ArgumentException("Composition-based statistics need the BLAST X-drop extension (tblastn pipeline).", nameof(cbs));
        var mode = (BlastCompositionAdjustment.Mode)(int)cbs;
        var words = new BlastTranslatedSearch.QueryWords([marker], ProteinSeedWordSize, threshold);
        long dbLength = Math.Max(totalNucleotides / 3, 1);
        var stats = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, ProteinAligner.DefaultGapExtend);

        // The X-drop pipeline runs at the requested E-value as tblastn -evalue does (the cut-off scores, the preliminary reap and the final
        // reap all depend on it: weak HSPs and, through the HSP tree, their neighbours differ between -evalue 1 and 10); without a cut-off the
        // BLAST+ default 10 is used.
        double cutoff = maxEValue ?? 10.0;
        long minSubjectAa = Math.Max(assembly.Min(a => (long)a.Sequence.Length) / 3, 1);
        var settings = new BlastTranslatedSearch.SubjectSettings
        {
            Extension = BlastProteinExtension.ComputeParameters(m, minSubjectAa, dbLength, cutoff, sumStatistics,
                BlastUngappedKarlin.Compute(marker), BlastTranslatedSearch.SubjectSettings.PreliminaryStretch(mode)),
            DatabaseLength = dbLength,
            DatabaseSequences = assembly.Count,
            TwoHitWindow = window,
            MaxEValue = cutoff,
            SumStatistics = sumStatistics,
            CompositionBasedStatistics = mode,
            SegCompatibility = segCompatibility,
        };

        var found = new List<(int SeqIndex, int Frame, MarkerHit Hit)>();
        var seen = new HashSet<(int, int, int, int, int, int)>();
        for (int s = 0; s < assembly.Count; s++)
        {
            int nucLength = assembly[s].Sequence.Length;
            // BLAST+ seeds on the packed translation; the exhaustive engine aligns the sequence as given
            var frames = blast ? translated[s].PackedFrames : translated[s].Frames;
            if (!words.Hits(frames).TryGetValue(0, out var wordHits))
                continue;
            var hsps = blast
                ? BlastTranslatedSearch.SearchFrames(marker, translated[s], wordHits, settings)
                : ExhaustiveHsps(marker, translated[s].Frames, wordHits, window, maxEValue, settings);

            foreach (var (h, eValue, count) in hsps)
            {
                int offset = Math.Abs(h.Frame) - 1;
                int sStart = h.SStart, sEnd = h.SEnd; // end exclusive
                int nucStart = h.Frame > 0 ? offset + 3 * sStart : nucLength - offset - 3 * sEnd;
                int nucEnd = h.Frame > 0 ? offset + 3 * sEnd - 1 : nucLength - 1 - (offset + 3 * sStart);
                if (!seen.Add((s, h.Frame, nucStart, nucEnd, h.QStart, h.QEnd)))
                    continue;
                found.Add((s, h.Frame, new MarkerHit(
                    assembly[s].Id, h.Frame > 0 ? '+' : '-', nucStart, nucEnd, h.QStart, h.QEnd - 1,
                    h.Columns == 0 ? 0 : h.Identities / (double)h.Columns, (h.QEnd - h.QStart) / (double)m,
                    BlastStatistics.BitScore(h.Score, stats), eValue, count)));
            }
        }
        return [.. found
            .OrderBy(f => f.Hit.Strand == '+' ? 0 : 1)
            .ThenBy(f => f.SeqIndex)
            .ThenBy(f => f.Hit.Start)
            .Select(f => f.Hit)];
    }

    // The explicit exhaustive engine (no BLAST+ counterpart): one Smith-Waterman-Gotoh alignment per cluster of triggered
    // diagonals, with the E-values of the shared pipeline.
    private static List<BlastTranslatedSearch.SubjectHsp> ExhaustiveHsps(string marker, (int Frame, string Protein)[] frames,
        List<(int S, int Q)>?[] wordHits, int window, double? maxEValue, BlastTranslatedSearch.SubjectSettings settings)
    {
        int m = marker.Length;
        var candidates = new List<BlastProteinExtension.Hsp>();
        for (int f = 0; f < frames.Length; f++)
        {
            var (frame, protein) = frames[f];
            if (wordHits[f] is not { } hits)
                continue;
            var triggers = CollectProteinTriggers(hits, protein.Length, m, window);
            if (triggers.Count == 0)
                continue;
            triggers.Sort();
            byte[] codes = BlastProteinExtension.Codes(protein);
            int clusterStart = 0;
            for (int t = 1; t <= triggers.Count; t++)
            {
                if (t < triggers.Count && triggers[t] - triggers[t - 1] <= Math.Max(m / 2, 1))
                    continue;
                int dMin = triggers[clusterStart], dMax = triggers[t - 1];
                clusterStart = t;
                int pad = 20 + m / 4;
                int from = Math.Max(0, dMin - pad);
                int to = Math.Min(protein.Length, dMax + m + pad);
                if (to - from < 1)
                    continue;
                var aln = BlastProteinExtension.LocalAlign(marker, protein.Substring(from, to - from));
                if (aln.Score <= 0 || aln.QueryStart < 0)
                    continue;
                candidates.Add(new BlastProteinExtension.Hsp
                {
                    Score = aln.Score,
                    QStart = aln.QueryStart,
                    QEnd = aln.QueryEnd + 1,
                    SStart = from + aln.SubjectStart,
                    SEnd = from + aln.SubjectEnd + 1,
                    Frame = frame,
                    Subject = codes,
                    Identities = aln.Identities,
                    Positives = aln.Positives,
                    Columns = aln.Columns,
                });
            }
        }

        if (candidates.Count == 0)
            return [];
        var (eValues, counts) = BlastTranslatedSearch.TracebackEValues(candidates,
            BlastTranslatedSearch.LastProcessed(candidates).Subject.Length, m, settings);
        var result = new List<BlastTranslatedSearch.SubjectHsp>();
        for (int i = 0; i < candidates.Count; i++)
        {
            if (maxEValue is not { } cut || eValues[i] <= cut)
                result.Add(new BlastTranslatedSearch.SubjectHsp(candidates[i], eValues[i], counts[i]));
        }
        return result;
    }

    // BLAST two-hit seeding: word hits (neighbourhood words) per diagonal; a hit that does not overlap the previous hit of
    // its diagonal and lies within `window` of it triggers the diagonal (window 0 = every word hit triggers).
    private static List<int> CollectProteinTriggers(List<(int S, int Q)> wordHits, int proteinLength, int m, int window)
    {
        var triggers = new List<int>();
        var last = new int[proteinLength + m];
        Array.Fill(last, int.MinValue);
        foreach (var (j, i) in wordHits)
        {
            int diagonal = j - i; // subject position of marker residue 0
            int slot = diagonal + m;
            int previous = last[slot];
            if (window == 0)
            {
                triggers.Add(diagonal);
                continue;
            }
            if (previous != int.MinValue && j - previous < ProteinSeedWordSize)
                continue; // overlapping hit: keep the earlier one
            if (previous != int.MinValue && j - previous <= window)
                triggers.Add(diagonal);
            last[slot] = j;
        }
        return triggers;
    }
}
