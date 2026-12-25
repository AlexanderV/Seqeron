using Seqeron.Genomics.Alignment;
namespace Seqeron.Genomics.Chromosome;

// Translated protein marker search (tblastn-style; A11-2 of the B10 audit): protein markers against the six-frame
// translation of the assembly with the BLAST+ neighbourhood-word two-hit seeding, BLOSUM62 affine local alignment
// (ProteinAligner) and Karlin-Altschul statistics (BlastStatistics.GetBlosum62GappedParameters), classified with the
// compleasm rules shared with the nucleotide marker search.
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
    /// <para><b>Seeding</b> (BLAST+ tblastn): every marker 3-mer's neighbourhood (all 20³ words with BLOSUM62 score ≥
    /// <paramref name="neighborhoodThreshold"/>) is looked up in each translated frame; a pair of non-overlapping word hits
    /// on one diagonal within <paramref name="twoHitWindow"/> residues triggers the diagonal (two-hit method; 0 = one-hit).
    /// With the default <see cref="ProteinExtension.BlastXDrop"/> every trigger is extended by the BLAST+ ungapped and gapped X-drop
    /// engine (<see cref="BlastProteinExtension"/>; BLOSUM62, gap 11 + k·1), which yields any number of HSPs per diagonal. With
    /// <see cref="ProteinExtension.Exhaustive"/> the triggered diagonals are clustered (split where they differ by more than half the
    /// marker length) and each cluster is aligned once with <see cref="ProteinAligner.LocalAlignAffine"/> against its frame window.</para>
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

    private static List<(int Frame, string Protein)[]> TranslateAssembly(List<(string Id, string Sequence)> assembly, GeneticCode? geneticCode)
    {
        var result = new List<(int Frame, string Protein)[]>(assembly.Count);
        foreach (var (_, sequence) in assembly)
        {
            var frames = Translator.TranslateSixFrames(sequence, geneticCode);
            result.Add([.. frames.OrderByDescending(f => f.Key).Select(f => (f.Key, f.Value.Sequence))]);
        }
        return result;
    }

    private const int ProteinAlphabet = 20; // ARNDCQEGHILKMFPSTWYV: the letters of a marker word

    // BLAST+ neighbouring words (blast_aalookup.c s_AddWordHitsCore) run over the whole subject alphabet, so a translated word
    // with a stop ('*') or an ambiguous residue (X from an N codon) is a hit when its matrix score reaches T
    // (e.g. query WWW against W-W-'*': 11 + 11 - 4 = 18 >= 13). Subject letters: ARNDCQEGHILKMFPSTWYVBZX*.
    private const int SubjectAlphabet = 24;

    private static int SubjectCode(char c)
    {
        int i = ProteinAligner.Labels.IndexOf(c);
        return i is >= 0 and < SubjectAlphabet ? i : -1;
    }

    private static int ProteinCode(char c)
    {
        int i = ProteinAligner.Labels.IndexOf(c);
        return i is >= 0 and < ProteinAlphabet ? i : -1;
    }

    private static List<int>?[] BuildNeighborhoodIndex(string marker, int threshold)
    {
        var index = new List<int>?[SubjectAlphabet * SubjectAlphabet * SubjectAlphabet];
        for (int i = 0; i + ProteinSeedWordSize <= marker.Length; i++)
        {
            int a = ProteinCode(marker[i]), b = ProteinCode(marker[i + 1]), c = ProteinCode(marker[i + 2]);
            if (a < 0 || b < 0 || c < 0)
                continue; // words with B/Z/X/U/O... are not seeded (BLAST masks X)
            // blast_aalookup.c s_AddWordHits: a query word whose self-score is below T is not a neighbour of itself, but its exact
            // matches are always added to the lookup table ("all of these exact matches must be explicitly added").
            if (ProteinAligner.Score(marker[i], marker[i]) + ProteinAligner.Score(marker[i + 1], marker[i + 1])
                + ProteinAligner.Score(marker[i + 2], marker[i + 2]) < threshold)
                (index[(a * SubjectAlphabet + b) * SubjectAlphabet + c] ??= []).Add(i);
            for (int x = 0; x < SubjectAlphabet; x++)
            {
                int sx = ProteinAligner.Score(marker[i], ProteinAligner.Labels[x]);
                for (int y = 0; y < SubjectAlphabet; y++)
                {
                    int sxy = sx + ProteinAligner.Score(marker[i + 1], ProteinAligner.Labels[y]);
                    for (int z = 0; z < SubjectAlphabet; z++)
                    {
                        if (sxy + ProteinAligner.Score(marker[i + 2], ProteinAligner.Labels[z]) >= threshold)
                        {
                            int code = (x * SubjectAlphabet + y) * SubjectAlphabet + z;
                            (index[code] ??= []).Add(i);
                        }
                    }
                }
            }
        }
        return index;
    }

    private static List<MarkerHit> FindProteinHitsCore(
        string marker,
        List<(string Id, string Sequence)> assembly,
        List<(int Frame, string Protein)[]> translated,
        long totalNucleotides,
        int threshold,
        int window,
        double? maxEValue,
        bool sumStatistics,
        ProteinExtension extension = ProteinExtension.Exhaustive,
        CompositionBasedStatistics cbs = CompositionBasedStatistics.None,
        SegCompatibility segCompatibility = SegCompatibility.BlastPlus)
    {
        int m = marker.Length;
        bool blast = extension == ProteinExtension.BlastXDrop && window > 0;
        if (cbs != CompositionBasedStatistics.None && !blast)
            throw new ArgumentException("Composition-based statistics need the BLAST X-drop extension (tblastn pipeline).", nameof(cbs));
        // BlastHitSavingParametersUpdate: comp_based_stats 2/3 stretch the E-value of the cut-off score and of the preliminary reap by 5
        double cbsStretch = cbs is CompositionBasedStatistics.Mode2 or CompositionBasedStatistics.Mode3 ? 5.0 : 1.0;
        var index = BuildNeighborhoodIndex(marker, threshold);
        var stats = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, ProteinAligner.DefaultGapExtend);
        var spouge = BlastStatistics.GetBlosum62SpougeParameters(ProteinAligner.DefaultGapOpen, ProteinAligner.DefaultGapExtend);
        long dbLength = Math.Max(totalNucleotides / 3, 1);

        var found = new List<(int SeqIndex, int Frame, MarkerHit Hit)>();
        var seen = new HashSet<(int, int, int, int, int, int)>();
        long dbAa = dbLength;
        int lengthAdjustment = 0;
        long searchSpaceEff = 0;
        if (sumStatistics)
        {
            lengthAdjustment = BlastStatistics.ComputeLengthAdjustment(stats, m, dbAa, assembly.Count);
            searchSpaceEff = (long)Math.Max(m - lengthAdjustment, 1) * Math.Max(dbAa - (long)assembly.Count * lengthAdjustment, 1);
        }
        // The X-drop pipeline runs at the requested E-value as tblastn -evalue does (the cut-off scores, the preliminary reap and the final
        // reap all depend on it: weak HSPs and, through the HSP tree, their neighbours differ between -evalue 1 and 10); without a cut-off the
        // BLAST+ default 10 is used. The exhaustive engine collects candidates at max(E, 10) and filters afterwards.
        double candidateCutoff = blast ? maxEValue ?? 10.0 : Math.Max(maxEValue ?? 10.0, 10.0);
        BlastProteinExtension.Parameters blastParams = default;
        if (blast)
        {
            long minSubjectAa = Math.Max(assembly.Min(a => (long)a.Sequence.Length) / 3, 1);
            blastParams = BlastProteinExtension.ComputeParameters(m, minSubjectAa, dbLength, candidateCutoff, sumStatistics, BlastUngappedKarlin.Compute(marker), cbsStretch);
        }

        for (int s = 0; s < assembly.Count; s++)
        {
            int nucLength = assembly[s].Sequence.Length;
            var candidates = new List<(int Frame, int FrameLength, int SStart, int SEnd, ProteinAlignment Aln)>();
            var precomputed = new List<(double EValue, int Count)>();
            if (blast)
            {
                var prelim = new List<BlastProteinExtension.Hsp>();
                foreach (var (frame, protein) in translated[s])
                {
                    if (protein.Length < ProteinSeedWordSize)
                        continue;
                    prelim.AddRange(BlastProteinExtension.PreliminaryFrame(marker, protein, frame, ProteinWordHits(protein, index), window, blastParams));
                }
                prelim = PreliminaryReap(prelim, translated[s], nucLength, m, stats, spouge, dbLength, sumStatistics,
                    lengthAdjustment, searchSpaceEff, candidateCutoff * cbsStretch);
                if (cbs != CompositionBasedStatistics.None)
                {
                    foreach (var r in RedoUnderCompositionStatistics(marker, prelim, translated[s], nucLength, stats, spouge, dbLength, sumStatistics,
                                 lengthAdjustment, searchSpaceEff, candidateCutoff, blastParams, cbs, segCompatibility))
                    {
                        candidates.Add((r.Hsp.Frame, r.Hsp.Subject.Length, r.Hsp.SStart, r.Hsp.SEnd - 1,
                            new ProteinAlignment(r.Hsp.Score, r.Hsp.QStart, r.Hsp.QEnd - 1, r.Hsp.SStart, r.Hsp.SEnd - 1, r.Hsp.Identities, r.Hsp.Positives, r.Hsp.Columns)));
                        precomputed.Add((r.EValue, r.Count));
                    }
                    prelim = [];
                }
                foreach (var h in BlastProteinExtension.Traceback(marker, prelim, blastParams))
                {
                    var aln = new ProteinAlignment(h.Score, h.QStart, h.QEnd - 1, h.SStart, h.SEnd - 1, h.Identities, h.Positives, h.Columns);
                    if (!sumStatistics)
                    {
                        double ev = BlastStatistics.SpougeEValue(aln.Score, spouge, m, h.Subject.Length, dbLength);
                        if (maxEValue is { } cut && ev > cut)
                            continue;
                    }
                    candidates.Add((h.Frame, h.Subject.Length, h.SStart, h.SEnd - 1, aln));
                }
            }
            foreach (var (frame, protein) in blast ? Array.Empty<(int Frame, string Protein)>() : translated[s])
            {
                if (protein.Length < ProteinSeedWordSize)
                    continue;
                var triggers = CollectProteinTriggers(protein, index, m, window);
                if (triggers.Count == 0)
                    continue;
                triggers.Sort();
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
                    var aln = ProteinAligner.LocalAlignAffine(marker, protein.Substring(from, to - from));
                    if (aln.Score <= 0 || aln.QueryStart < 0)
                        continue;
                    int sStart = from + aln.SubjectStart, sEnd = from + aln.SubjectEnd;
                    if (!sumStatistics)
                    {
                        double eValue = BlastStatistics.SpougeEValue(aln.Score, spouge, m, protein.Length, dbLength);
                        if (maxEValue is { } cutoff && eValue > cutoff)
                            continue;
                    }
                    candidates.Add((frame, protein.Length, sStart, sEnd, aln));
                }
            }
            if (candidates.Count == 0)
                continue;

            double[] eValues = new double[candidates.Count];
            int[] counts = new int[candidates.Count];
            if (precomputed.Count > 0)
            {
                for (int i = 0; i < precomputed.Count; i++) { eValues[i] = precomputed[i].EValue; counts[i] = precomputed[i].Count; }
            }
            else if (!sumStatistics)
            {
                for (int i = 0; i < candidates.Count; i++)
                {
                    eValues[i] = BlastStatistics.SpougeEValue(candidates[i].Aln.Score, spouge, m, candidates[i].FrameLength, dbLength);
                    counts[i] = 1;
                }
            }
            else
            {
                // tblastn with -sum_stats true: individual HSP E-values are Spouge's with the subject length divided by 3 a
                // second time (BLAST_LinkHsps passes subject_length / CODON_LENGTH, where the traceback's stat_length is already
                // the translated frame length) and by the gap decay divisor, then BLAST_UnevenGapSumE links consistent HSPs.
                var kept = new List<int>();
                var hsps = new List<BlastSumStatistics.LinkableHsp>();
                double decay = BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);
                for (int i = 0; i < candidates.Count; i++)
                {
                    var c = candidates[i];
                    double e = BlastStatistics.SpougeEValue(c.Aln.Score, spouge, m, Math.Max(c.FrameLength / 3, 1), dbLength) / decay;
                    if (e > Math.Max(candidateCutoff, 10.0))
                        continue; // pre-link filter at the BLAST+ default E-value: the final reap below uses the linked E-value and the requested cut-off
                    kept.Add(i);
                    hsps.Add(new BlastSumStatistics.LinkableHsp(c.Aln.QueryStart, c.Aln.QueryEnd + 1, c.SStart, c.SEnd + 1, c.Aln.Score, c.Frame, e));
                }
                // The traceback's stat_length is the translated length of the last HSP processed (lowest score first-come order).
                if (kept.Count > 0)
                {
                    int last = kept.OrderBy(i => candidates[i].Aln.Score, Comparer<int>.Create((x, y) => y.CompareTo(x)))
                        .ThenBy(i => candidates[i].SStart).ThenByDescending(i => candidates[i].SEnd)
                        .ThenBy(i => candidates[i].Aln.QueryStart).ThenByDescending(i => candidates[i].Aln.QueryEnd).Last();
                    int statLength = candidates[last].FrameLength;
                    for (int k = 0; k < kept.Count; k++)
                    {
                        var c = candidates[kept[k]];
                        double e = BlastStatistics.SpougeEValue(c.Aln.Score, spouge, m, Math.Max(statLength / 3, 1), dbLength) / decay;
                        hsps[k] = hsps[k] with { EValue = e };
                    }
                    var linked = BlastSumStatistics.LinkUnevenGap(hsps, stats.Lambda, Math.Log(stats.K), m, statLength, lengthAdjustment, searchSpaceEff);
                    for (int k = 0; k < kept.Count; k++)
                    {
                        eValues[kept[k]] = linked[k].EValue;
                        counts[kept[k]] = linked[k].Count;
                    }
                }
                for (int i = 0; i < candidates.Count; i++)
                    if (counts[i] == 0)
                        eValues[i] = double.PositiveInfinity;
            }

            for (int i = 0; i < candidates.Count; i++)
            {
                var (frame, _, sStart, sEnd, aln) = candidates[i];
                double eValue = eValues[i];
                if (counts[i] == 0 || (maxEValue is { } cutoff && eValue > cutoff))
                    continue;
                int offset = Math.Abs(frame) - 1;
                int nucStart, nucEnd;
                if (frame > 0)
                {
                    nucStart = offset + 3 * sStart;
                    nucEnd = offset + 3 * (sEnd + 1) - 1;
                }
                else
                {
                    nucStart = nucLength - 1 - (offset + 3 * (sEnd + 1) - 1);
                    nucEnd = nucLength - 1 - (offset + 3 * sStart);
                }
                if (!seen.Add((s, frame, nucStart, nucEnd, aln.QueryStart, aln.QueryEnd)))
                    continue;
                found.Add((s, frame, new MarkerHit(
                    assembly[s].Id, frame > 0 ? '+' : '-', nucStart, nucEnd, aln.QueryStart, aln.QueryEnd,
                    aln.Identity, (aln.QueryEnd - aln.QueryStart + 1) / (double)m,
                    BlastStatistics.BitScore(aln.Score, stats), eValue, counts[i])));
            }
        }
        return [.. found
            .OrderBy(f => f.Hit.Strand == '+' ? 0 : 1)
            .ThenBy(f => f.SeqIndex)
            .ThenBy(f => f.Hit.Start)
            .Select(f => f.Hit)];
    }

    private readonly record struct CbsHit(BlastProteinExtension.Hsp Hsp, double EValue, int Count);

    // Blast_RedoAlignmentCore for one subject (blast_kappa.c): realign every preliminary HSP with the composition-adjusted scaled matrix,
    // remove contained HSPs, give E-values from the scaled scores (BLAST_LinkHsps / Blast_HSPListGetEvalues with the nucleotide subject
    // length), keep those at or below the E-value cut-off and normalise the scores (round(score / 32)).
    private static List<CbsHit> RedoUnderCompositionStatistics(string marker, List<BlastProteinExtension.Hsp> prelim,
        (int Frame, string Protein)[] frames, int nucLength, BlastStatistics.Parameters stats, BlastStatistics.SpougeParameters spouge,
        long dbLength, bool sumStatistics, int lengthAdjustment, long searchSpaceEff, double expect,
        BlastProteinExtension.Parameters blastParams, CompositionBasedStatistics cbs, SegCompatibility segCompatibility)
    {
        var result = new List<CbsHit>();
        if (prelim.Count == 0)
            return result;
        int m = marker.Length;
        int scale = BlastCompositionRedo.ScalingFactor;
        var proteins = new Dictionary<int, string>();
        foreach (var (frame, protein) in frames)
            proteins[frame] = protein;
        var settings = new BlastCompositionRedo.Settings((BlastCompositionAdjustment.Mode)(int)cbs, stats.Lambda, blastParams.GappedCutoff, sumStatistics) { SegCompatibility = segCompatibility };
        var aligned = BlastCompositionRedo.RedoOneMatch(marker, prelim, proteins, settings);
        if (aligned.Count == 0)
            return result;
        aligned.Sort((x, y) =>
        {
            int c = y.ScaledScore.CompareTo(x.ScaledScore);
            if (c != 0) return c;
            c = x.Hsp.SStart.CompareTo(y.Hsp.SStart);
            if (c != 0) return c;
            c = y.Hsp.SEnd.CompareTo(x.Hsp.SEnd);
            if (c != 0) return c;
            c = x.Hsp.QStart.CompareTo(y.Hsp.QStart);
            return c != 0 ? c : y.Hsp.QEnd.CompareTo(x.Hsp.QEnd);
        });
        if (aligned.Count > 1)
            BlastCompositionRedo.ReapContained(aligned);

        var eValues = new double[aligned.Count];
        var counts = new int[aligned.Count];
        if (sumStatistics)
        {
            double decay = BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);
            var hsps = new List<BlastSumStatistics.LinkableHsp>();
            for (int i = 0; i < aligned.Count; i++)
            {
                var a = aligned[i];
                double e = BlastStatistics.SpougeEValue(a.ScaledScore / (double)scale, spouge, m, Math.Max(nucLength / 3, 1), dbLength) / decay;
                hsps.Add(new BlastSumStatistics.LinkableHsp(a.Hsp.QStart, a.Hsp.QEnd, a.Hsp.SStart, a.Hsp.SEnd, a.ScaledScore, a.Frame, e));
            }
            var linked = BlastSumStatistics.LinkUnevenGap(hsps, stats.Lambda / scale, Math.Log(stats.K), m, nucLength, lengthAdjustment, searchSpaceEff);
            for (int i = 0; i < aligned.Count; i++) { eValues[i] = linked[i].EValue; counts[i] = linked[i].Count; }
        }
        else
        {
            for (int i = 0; i < aligned.Count; i++)
            {
                eValues[i] = BlastStatistics.SpougeEValue(aligned[i].ScaledScore / (double)scale, spouge, m, nucLength, dbLength);
                counts[i] = 1;
            }
        }
        double best = eValues.Min();
        if (best > expect)
            return result;
        byte[] q = BlastProteinExtension.Codes(marker);
        for (int i = 0; i < aligned.Count; i++)
        {
            if (eValues[i] > expect)
                continue;
            var h = aligned[i].Hsp;
            double x = aligned[i].ScaledScore / (double)scale;
            h.Score = (int)(x + (x >= 0 ? 0.5 : -0.5));
            BlastProteinExtension.Tally(h, q);
            result.Add(new CbsHit(h, eValues[i], counts[i]));
        }
        return result;
    }

    // s_BlastSearchEngineCore after the preliminary gapped search: the HSPs of all six frames are linked (sum statistics: BLAST_LinkHsps
    // with the NUCLEOTIDE subject length, divided by 3 inside) or given plain E-values (stat_length = the length of the last frame
    // searched, -3), and every HSP whose E-value exceeds prelim_evalue (= -evalue unless composition-based statistics 2/3 stretch it x5)
    // is dropped before the traceback (s_Blast_HSPListReapByPrelimEvalue).
    private static List<BlastProteinExtension.Hsp> PreliminaryReap(List<BlastProteinExtension.Hsp> prelim,
        (int Frame, string Protein)[] frames, int nucLength, int m, BlastStatistics.Parameters stats,
        BlastStatistics.SpougeParameters spouge, long dbLength, bool sumStatistics, int lengthAdjustment, long searchSpaceEff,
        double prelimEValue)
    {
        if (prelim.Count == 0)
            return prelim;
        var kept = new List<BlastProteinExtension.Hsp>();
        if (!sumStatistics)
        {
            int statLength = frames[^1].Protein.Length > 0 ? frames[^1].Protein.Length : 1;
            foreach (var h in prelim)
                if (BlastStatistics.SpougeEValue(h.Score, spouge, m, statLength, dbLength) <= prelimEValue)
                    kept.Add(h);
            return kept;
        }
        double decay = BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);
        var idx = new List<int>();
        var linkable = new List<BlastSumStatistics.LinkableHsp>();
        for (int i = 0; i < prelim.Count; i++)
        {
            var h = prelim[i];
            double e = BlastStatistics.SpougeEValue(h.Score, spouge, m, Math.Max(nucLength / 3, 1), dbLength) / decay;
            if (e > prelimEValue)
                continue;
            idx.Add(i);
            linkable.Add(new BlastSumStatistics.LinkableHsp(h.QStart, h.QEnd, h.SStart, h.SEnd, h.Score, h.Frame, e));
        }
        if (idx.Count == 0)
            return kept;
        var linked = BlastSumStatistics.LinkUnevenGap(linkable, stats.Lambda, Math.Log(stats.K), m, nucLength, lengthAdjustment, searchSpaceEff);
        for (int k = 0; k < idx.Count; k++)
            if (linked[k].EValue <= prelimEValue)
                kept.Add(prelim[idx[k]]);
        return kept;
    }

    // Word hits of one translated frame in subject-scan order (subject offset ascending, then query offset ascending).
    private static IEnumerable<(int S, int Q)> ProteinWordHits(string protein, List<int>?[] index)
    {
        for (int j = 0; j + ProteinSeedWordSize <= protein.Length; j++)
        {
            int a = SubjectCode(protein[j]), b = SubjectCode(protein[j + 1]), c = SubjectCode(protein[j + 2]);
            if (a < 0 || b < 0 || c < 0)
                continue;
            var positions = index[(a * SubjectAlphabet + b) * SubjectAlphabet + c];
            if (positions is null)
                continue;
            foreach (int i in positions)
                yield return (j, i);
        }
    }

    // BLAST two-hit seeding: word hits (neighbourhood words) per diagonal; a hit that does not overlap the previous hit of
    // its diagonal and lies within `window` of it triggers the diagonal (window 0 = every word hit triggers).
    private static List<int> CollectProteinTriggers(string protein, List<int>?[] index, int m, int window)
    {
        var triggers = new List<int>();
        var last = new int[protein.Length + m];
        Array.Fill(last, int.MinValue);
        for (int j = 0; j + ProteinSeedWordSize <= protein.Length; j++)
        {
            int a = SubjectCode(protein[j]), b = SubjectCode(protein[j + 1]), c = SubjectCode(protein[j + 2]);
            if (a < 0 || b < 0 || c < 0)
                continue;
            var positions = index[(a * SubjectAlphabet + b) * SubjectAlphabet + c];
            if (positions is null)
                continue;
            foreach (int i in positions)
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
        }
        return triggers;
    }
}
