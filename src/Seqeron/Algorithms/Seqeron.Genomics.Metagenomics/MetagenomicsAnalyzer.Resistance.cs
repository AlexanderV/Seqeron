using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Antibiotic-resistance detection (META-RESIST-001): the ResFinder acquired-gene search (nucleotide, BLASTn-like)
/// and the CARD RGI protein homolog model (protein, bit-score cut-offs).
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    #region Antibiotic Resistance Gene Detection (ResFinder)

    /// <summary>Default minimum percent identity (0–1): the ResFinder web-service operating point
    /// (the ResFinder 4 command line defaults to 0.80).</summary>
    public const double DefaultResistanceIdentityThreshold = 0.90;

    /// <summary>Default minimum coverage (0–1) of the reference gene length (ResFinder <c>min_cov</c>).</summary>
    public const double DefaultResistanceCoverageThreshold = 0.60;

    /// <summary>Default exact-seed length: the word size of BLASTn's default task, megablast, which ResFinder runs.</summary>
    public const int DefaultResistanceWordSize = 28;

    /// <summary>ResFinder <c>acq_overlap</c> default: two hits on a contig compete only when they overlap by at
    /// least this many positions.</summary>
    public const int DefaultResistanceAllowedOverlap = 30;

    // Hits covering no more than this fraction of the reference are discarded before hit selection
    // (cgecore blaster.py: `cut_off and perc_coverage > 20`).
    private const double ResistancePreFilterPercentCoverage = 20.0;

    // megablast reward 1, penalty -2, non-affine gap cost per position reward/2 - penalty = 2.5
    // (Zhang et al. 2000), all doubled to stay integral.
    // Bound of the equal-score end extension, in the doubled score units.
    private const int MegablastXDrop = 40;

    private static readonly ScoringMatrix MegablastScoring = new(Match: 2, Mismatch: -4, GapOpen: 0, GapExtend: -5);

    /// <summary>A detected acquired resistance gene.</summary>
    /// <param name="ContigId">Contig carrying the hit.</param>
    /// <param name="ResistanceGene">Name of the matched reference gene.</param>
    /// <param name="AntibioticClass">Antibiotic class of the matched gene.</param>
    /// <param name="PercentIdentity">BLAST identity (0–1): identical columns / alignment columns.</param>
    /// <param name="Coverage">(alignment columns − gap columns) / reference length; for a gene split over several
    /// hits (<see cref="IsSplit"/>) the combined coverage, as ResFinder computes it.</param>
    public readonly record struct ResistanceHit(
        string ContigId,
        string ResistanceGene,
        string AntibioticClass,
        double PercentIdentity,
        double Coverage)
    {
        /// <summary>Identifier of the reference database entry.</summary>
        public string ReferenceId { get; init; } = string.Empty;

        /// <summary>1-based inclusive start on the contig.</summary>
        public int QueryStart { get; init; }

        /// <summary>1-based inclusive end on the contig.</summary>
        public int QueryEnd { get; init; }

        /// <summary>1-based inclusive start on the reference gene.</summary>
        public int ReferenceStart { get; init; }

        /// <summary>1-based inclusive end on the reference gene.</summary>
        public int ReferenceEnd { get; init; }

        /// <summary>True when the reference aligns to the reverse complement of the contig.</summary>
        public bool IsReverseStrand { get; init; }

        /// <summary>Alignment columns, gap columns included (BLAST HSP length).</summary>
        public int AlignmentLength { get; init; }

        /// <summary>Gap columns.</summary>
        public int Gaps { get; init; }

        /// <summary>True when the gene was found in several pieces and <see cref="Coverage"/> is their combination.</summary>
        public bool IsSplit { get; init; }
    }

    /// <summary>
    /// Detects acquired antibiotic-resistance genes in assembled contigs with the ResFinder method
    /// (BLASTn database gene vs contig, then <c>cgecore</c> <c>Blaster</c> hit selection).
    /// </summary>
    /// <remarks>
    /// <para>Alignment: both strands; candidate regions need an exact word of <paramref name="wordSize"/> A/C/G/T
    /// (megablast seeding); each region is aligned by the canonical Smith-Waterman
    /// (<see cref="SequenceAligner.LocalAlign(string, string, ScoringMatrix?)"/>) under the megablast scores
    /// (reward 1, penalty −2, linear gap 2.5). Ambiguous bases never match. Comparison is case-insensitive.</para>
    /// <para>Selection (cgecore 2.0.1 <c>blaster.py</c>): HSPs below the identity threshold or covering ≤ 20 % of the
    /// reference are dropped; among hits of one contig overlapping by at least <paramref name="allowedOverlap"/>
    /// the higher identity × coverage wins (same interval: higher identity; ties are all kept); extra pieces of an
    /// already hit gene are combined (split genes); finally the coverage threshold applies. A contig can therefore
    /// report several genes, one per locus.</para>
    /// <para>Differences from running ResFinder: BLAST's X-drop heuristic and E-value report cut-off are not
    /// applied, so a gene interrupted by a long insertion may be reported as one gapped alignment where BLAST
    /// reports two pieces.</para>
    /// </remarks>
    /// <param name="contigs">Assembled contigs (id, nucleotide sequence).</param>
    /// <param name="referenceGenes">Caller-supplied resistance genes (id, nucleotide sequence, gene name, class),
    /// e.g. from the ResFinder database.</param>
    /// <param name="identityThreshold">Minimum identity (0–1).</param>
    /// <param name="coverageThreshold">Minimum reference coverage (0–1).</param>
    /// <param name="wordSize">Exact-seed length (≥ 1); references shorter than it cannot be hit.</param>
    /// <param name="allowedOverlap">ResFinder <c>acq_overlap</c> (≥ 0).</param>
    /// <returns>Hits ordered by contig (input order), contig position and database order.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="contigs"/> or <paramref name="referenceGenes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a threshold is outside [0, 1], <paramref name="wordSize"/> &lt; 1
    /// or <paramref name="allowedOverlap"/> &lt; 0.</exception>
    public static IEnumerable<ResistanceHit> FindAntibioticResistanceGenes(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        IEnumerable<(string GeneId, string Sequence, string Name, string AntibioticClass)> referenceGenes,
        double identityThreshold = DefaultResistanceIdentityThreshold,
        double coverageThreshold = DefaultResistanceCoverageThreshold,
        int wordSize = DefaultResistanceWordSize,
        int allowedOverlap = DefaultResistanceAllowedOverlap)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(referenceGenes);
        if (!(identityThreshold >= 0.0 && identityThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(identityThreshold), identityThreshold, "Identity threshold must be in [0, 1].");
        if (!(coverageThreshold >= 0.0 && coverageThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(coverageThreshold), coverageThreshold, "Coverage threshold must be in [0, 1].");
        if (wordSize < 1)
            throw new ArgumentOutOfRangeException(nameof(wordSize), wordSize, "Word size must be positive.");
        if (allowedOverlap < 0)
            throw new ArgumentOutOfRangeException(nameof(allowedOverlap), allowedOverlap, "Allowed overlap cannot be negative.");

        return Iterate();

        IEnumerable<ResistanceHit> Iterate()
        {
            var references = referenceGenes.Where(r => !string.IsNullOrEmpty(r.Sequence)).ToList();
            var strands = new List<(int Reference, bool Reverse, string Sequence)>(references.Count * 2);
            for (int r = 0; r < references.Count; r++)
            {
                string forward = MaskAmbiguous(references[r].Sequence, 'X');
                strands.Add((r, false, forward));
                strands.Add((r, true, MaskAmbiguous(DnaSequence.GetReverseComplementString(
                    SequenceCase.ToUpperAscii(references[r].Sequence)), 'X')));
            }

            var words = new Dictionary<string, List<(int Strand, int Position)>>(StringComparer.Ordinal);
            var lookup = words.GetAlternateLookup<ReadOnlySpan<char>>();
            for (int s = 0; s < strands.Count; s++)
            {
                string sequence = strands[s].Sequence;
                for (int i = 0; i + wordSize <= sequence.Length; i++)
                {
                    ReadOnlySpan<char> word = sequence.AsSpan(i, wordSize);
                    if (word.Contains('X'))
                        continue;
                    if (!lookup.TryGetValue(word, out var list))
                        lookup[word] = list = new List<(int, int)>();
                    list.Add((s, i));
                }
            }

            var selection = new ResFinderSelection(allowedOverlap);
            var contigIds = new List<string>();
            foreach (var (contigId, sequence) in contigs)
            {
                if (string.IsNullOrEmpty(sequence))
                    continue;

                int contig = contigIds.Count;
                contigIds.Add(contigId);

                var hsps = FindContigHsps(contig, MaskAmbiguous(sequence, 'N'), strands, lookup, wordSize)
                    .Where(h => h.Identities * 100.0 / h.Length >= 100.0 * identityThreshold)
                    .ToList();
                foreach (var h in hsps)
                    h.Coverage = (h.Length - h.Gaps) / (double)references[h.Reference].Sequence.Length;

                // blaster.py: database genes by their largest number of identities (BLAST order breaks ties),
                // the HSPs of one gene in BLAST (score) order.
                foreach (var gene in hsps.GroupBy(h => h.Reference)
                             .OrderByDescending(g => g.Max(h => h.Identities))
                             .ThenByDescending(g => g.Max(h => h.Score))
                             .ThenBy(g => g.Key))
                {
                    foreach (var h in gene.OrderByDescending(h => h.Score).ThenBy(h => h.QueryStart))
                    {
                        if (h.Coverage * 100 > ResistancePreFilterPercentCoverage)
                            selection.Add(h);
                    }
                }
            }

            foreach (var (h, coverage, split) in selection
                         .Finish(100.0 * coverageThreshold, r => references[r].Sequence.Length)
                         .OrderBy(x => x.Hsp.Contig).ThenBy(x => x.Hsp.QueryStart).ThenBy(x => x.Hsp.Reference))
            {
                var reference = references[h.Reference];
                yield return new ResistanceHit(
                    contigIds[h.Contig], reference.Name, reference.AntibioticClass,
                    h.Identities / (double)h.Length, coverage)
                {
                    ReferenceId = reference.GeneId,
                    QueryStart = h.QueryStart,
                    QueryEnd = h.QueryEnd,
                    ReferenceStart = h.SubjectStart,
                    ReferenceEnd = h.SubjectEnd,
                    IsReverseStrand = h.Reverse,
                    AlignmentLength = h.Length,
                    Gaps = h.Gaps,
                    IsSplit = split,
                };
            }
        }
    }

    /// <summary>
    /// Exact-marker search: reports every database motif that occurs completely and without differences in a
    /// gene, on either strand. It is <see cref="FindAntibioticResistanceGenes"/> with identity and coverage 1 and
    /// the whole motif as seed, one motif at a time, so overlapping motifs are all reported. For homology-based
    /// detection with full reference genes use <see cref="FindAntibioticResistanceGenes"/>.
    /// </summary>
    /// <returns>(gene id, hit name, antibiotic class, BLAST identity of the match = 1).</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static IEnumerable<(string GeneId, string ResistanceGene, string AntibioticClass, double Identity)>
        FindResistanceGenes(
            IEnumerable<(string GeneId, string Sequence)> genes,
            IReadOnlyDictionary<string, (string Name, string AntibioticClass)> resistanceDatabase)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(resistanceDatabase);

        return Iterate();

        IEnumerable<(string, string, string, double)> Iterate()
        {
            foreach (var gene in genes)
            {
                foreach (var entry in resistanceDatabase)
                {
                    if (string.IsNullOrEmpty(entry.Key))
                        continue;

                    var hits = FindAntibioticResistanceGenes(
                        new[] { gene },
                        new[] { (entry.Key, entry.Key, entry.Value.Name, entry.Value.AntibioticClass) },
                        identityThreshold: 1.0, coverageThreshold: 1.0, wordSize: entry.Key.Length);
                    foreach (var hit in hits.Take(1))
                        yield return (hit.ContigId, hit.ResistanceGene, hit.AntibioticClass, hit.PercentIdentity);
                }
            }
        }
    }

    /// <summary>Upper-cases a nucleotide sequence (U read as T) and replaces every other symbol by <paramref name="mask"/>.</summary>
    private static string MaskAmbiguous(string sequence, char mask)
        => string.Create(sequence.Length, (sequence, mask), static (span, state) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = SequenceCase.ToUpperAscii(state.sequence[i]);
                if (c == 'U')
                    c = 'T';
                span[i] = c is 'A' or 'C' or 'G' or 'T' ? c : state.mask;
            }
        });

    private sealed class ResistanceHsp
    {
        public int Contig, Reference, Score, Identities, Gaps, Length;
        public int QueryStart, QueryEnd, SubjectStart, SubjectEnd;   // 1-based inclusive
        public bool Reverse;
        public double Coverage;
    }

    /// <summary>Seeded search of all reference strands in one contig; the alignment itself is the canonical aligner's.</summary>
    private static List<ResistanceHsp> FindContigHsps(
        int contigIndex, string contig,
        List<(int Reference, bool Reverse, string Sequence)> strands,
        Dictionary<string, List<(int Strand, int Position)>>.AlternateLookup<ReadOnlySpan<char>> words,
        int wordSize)
    {
        var seeds = new List<(int Strand, int Contig, int Reference)>();
        for (int i = 0; i + wordSize <= contig.Length; i++)
        {
            if (words.TryGetValue(contig.AsSpan(i, wordSize), out var list))
            {
                foreach (var (strand, position) in list)
                    seeds.Add((strand, i, position));
            }
        }

        var results = new List<ResistanceHsp>();
        foreach (var group in seeds.GroupBy(s => s.Strand).OrderBy(g => g.Key))
        {
            var (referenceIndex, reverse, reference) = strands[group.Key];
            int m = reference.Length;
            var rectangles = new List<(int CStart, int CEnd, int RStart, int REnd)>(); // 0-based, end exclusive

            foreach (var seed in group.OrderBy(s => s.Contig).ThenBy(s => s.Reference))
            {
                bool Covered() => rectangles.Any(r =>
                    seed.Contig >= r.CStart && seed.Contig + wordSize <= r.CEnd
                    && seed.Reference >= r.RStart && seed.Reference + wordSize <= r.REnd);
                if (Covered())
                    continue;

                int diagonal = seed.Contig - seed.Reference;
                int padding = m / 4 + 50;
                int floor = 0, ceiling = contig.Length;
                while (true)
                {
                    int low = Math.Max(floor, diagonal - padding);
                    int high = Math.Min(ceiling, diagonal + m + padding);
                    var alignment = SequenceAligner.LocalAlign(contig.Substring(low, high - low), reference, MegablastScoring);
                    if (alignment.Score <= 0)
                        break;

                    int cStart = low + alignment.StartPosition1, cEnd = low + alignment.EndPosition1 + 1;
                    // An alignment reaching a window edge that is not a contig end may continue beyond it.
                    if ((cStart == low && low > floor) || (cEnd == high && high < ceiling))
                    {
                        padding *= 2;
                        continue;
                    }

                    // Equal-score extension towards the gene start (see ZeroScoreExtension).
                    int rStart = alignment.StartPosition2, rEnd = alignment.EndPosition2 + 1;
                    int left = reverse ? 0 : ZeroScoreExtension(contig, cStart - 1, reference, rStart - 1, -1);
                    int right = reverse ? ZeroScoreExtension(contig, cEnd, reference, rEnd, 1) : 0;
                    int extensionMatches = CountMatches(contig, cStart - left, reference, rStart - left, left)
                        + CountMatches(contig, cEnd, reference, rEnd, right);
                    cStart -= left;
                    rStart -= left;
                    cEnd += right;
                    rEnd += right;

                    var rectangle = (cStart, cEnd, rStart, rEnd);
                    if (!rectangles.Contains(rectangle))
                    {
                        rectangles.Add(rectangle);
                        var statistics = SequenceAligner.CalculateStatistics(alignment, MegablastScoring);
                        results.Add(new ResistanceHsp
                        {
                            Contig = contigIndex,
                            Reference = referenceIndex,
                            Reverse = reverse,
                            Score = alignment.Score,
                            Identities = statistics.Matches + extensionMatches,
                            Gaps = statistics.Gaps,
                            Length = statistics.AlignmentLength + left + right,
                            QueryStart = cStart + 1,
                            QueryEnd = cEnd,
                            SubjectStart = reverse ? m - rEnd + 1 : rStart + 1,
                            SubjectEnd = reverse ? m - rStart : rEnd,
                        });
                    }

                    // The window's best alignment lies beside the seed (another copy): cut it off and realign.
                    if (cEnd <= seed.Contig)
                        floor = cEnd;
                    else if (cStart >= seed.Contig + wordSize)
                        ceiling = cStart;
                    else
                        break;
                }
            }
        }

        return results;
    }

    /// <summary>Length of the longest gapless extension from (<paramref name="i"/>, <paramref name="j"/>) in
    /// direction <paramref name="step"/> that leaves the score unchanged (a higher one cannot follow a local
    /// maximum). Of equally scoring alignments megablast reports the longer one at the gene's start and the
    /// shorter one at its end; Smith-Waterman reports the shorter one at both.</summary>
    private static int ZeroScoreExtension(string contig, int i, string reference, int j, int step)
    {
        int score = 0, best = 0;
        for (int length = 1;
             i >= 0 && i < contig.Length && j >= 0 && j < reference.Length && score > -MegablastXDrop;
             length++, i += step, j += step)
        {
            score += contig[i] == reference[j] ? MegablastScoring.Match : MegablastScoring.Mismatch;
            if (score == 0)
                best = length;
        }

        return best;
    }

    private static int CountMatches(string contig, int i, string reference, int j, int length)
    {
        int matches = 0;
        for (int k = 0; k < length; k++)
        {
            if (contig[i + k] == reference[j + k])
                matches++;
        }

        return matches;
    }

    /// <summary>Port of the hit selection of cgecore <c>Blaster</c> (<c>compare_results</c>,
    /// <c>calculate_new_length</c> and the final coverage filter).</summary>
    private sealed class ResFinderSelection(int allowedOverlap)
    {
        private readonly List<ResistanceHsp> _results = new();                  // insertion-ordered gene_results
        private readonly Dictionary<int, List<ResistanceHsp>> _split = new();   // gene_split

        public void Add(ResistanceHsp hit)
        {
            bool save = true;
            foreach (var old in _results.ToArray())
            {
                bool removeOld = false;
                if (hit.Reference == old.Reference)
                {
                    if (old.Contig != hit.Contig)
                    {
                        if (_split.ContainsKey(hit.Reference))
                            AddSplit(hit.Reference, hit);
                    }
                    else if (hit.SubjectStart < old.SubjectStart || hit.SubjectEnd > old.SubjectEnd)
                    {
                        AddSplit(old.Reference, hit);
                        AddSplit(old.Reference, old);
                    }
                }

                if (hit.Contig == old.Contig)
                {
                    int union = Math.Max(old.QueryEnd, hit.QueryEnd) - Math.Min(old.QueryStart, hit.QueryStart);
                    int lengths = (old.QueryEnd - old.QueryStart) + (hit.QueryEnd - hit.QueryStart);
                    if (lengths - union < allowedOverlap)
                        continue;

                    double newScore = 100.0 * hit.Identities / hit.Length * hit.Coverage;
                    double oldScore = 100.0 * old.Identities / old.Length * old.Coverage;

                    if (old.QueryStart == hit.QueryStart && old.QueryEnd == hit.QueryEnd)
                    {
                        double newIdentity = 100.0 * hit.Identities / hit.Length;
                        double oldIdentity = 100.0 * old.Identities / old.Length;
                        if (newIdentity > oldIdentity)
                        {
                            removeOld = true;
                            if (_split.ContainsKey(hit.Reference))
                                AddSplit(hit.Reference, hit);
                        }
                        else if (newIdentity == oldIdentity)
                        {
                            if (_split.ContainsKey(hit.Reference))
                                AddSplit(hit.Reference, hit);
                        }
                        else
                        {
                            save = false;
                            RemoveSplit(hit.Reference, hit);
                            break;
                        }
                    }
                    else if (union <= lengths)
                    {
                        if (newScore > oldScore)
                        {
                            removeOld = true;
                            if (_split.ContainsKey(hit.Reference))
                                AddSplit(hit.Reference, hit);
                        }
                        else if (newScore == oldScore)
                        {
                            if ((int)(hit.Coverage * 100) == (int)(old.Coverage * 100))
                            {
                                if (hit.Length > old.Length)
                                    removeOld = true;
                                else if (old.Length > hit.Length)
                                    save = false;
                            }

                            if (_split.ContainsKey(hit.Reference))
                                AddSplit(hit.Reference, hit);
                        }
                        else
                        {
                            RemoveSplit(hit.Reference, hit);
                            save = false;
                            break;
                        }
                    }
                }

                if (removeOld)
                {
                    _results.Remove(old);
                    RemoveSplit(old.Reference, old);
                }
            }

            if (save)
                _results.Add(hit);
            else
                RemoveSplit(hit.Reference, hit);
        }

        public List<(ResistanceHsp Hsp, double Coverage, bool Split)> Finish(double minPercentCoverage, Func<int, int> referenceLength)
        {
            var kept = new List<(ResistanceHsp, double, bool)>();
            foreach (var hit in _results.ToArray())
            {
                double coverage = hit.Coverage;
                bool split = false;
                if (_split.TryGetValue(hit.Reference, out var pieces) && pieces.Count > 1)
                {
                    int length = 0, start = 0, end = 0;
                    bool first = true;
                    foreach (var piece in pieces.Where(_results.Contains))
                    {
                        if (first)
                        {
                            (length, start, end) = (piece.Length, piece.SubjectStart, piece.SubjectEnd);
                            first = false;
                            continue;
                        }

                        if (piece.SubjectStart < start)
                        {
                            length += start - piece.SubjectStart;
                            start = piece.SubjectStart;
                        }

                        if (piece.SubjectEnd > end)
                        {
                            length += piece.SubjectEnd - end;
                            end = piece.SubjectEnd;
                        }
                    }

                    if (!first)
                    {
                        coverage = length / (double)referenceLength(hit.Reference);
                        split = true;
                    }
                }

                if (coverage * 100 >= minPercentCoverage)
                {
                    kept.Add((hit, coverage, split));
                }
                else
                {
                    _results.Remove(hit);
                    _split.Remove(hit.Reference);
                }
            }

            return kept;
        }

        private void AddSplit(int reference, ResistanceHsp hit)
        {
            if (!_split.TryGetValue(reference, out var list))
                _split[reference] = list = new List<ResistanceHsp>();
            if (!list.Contains(hit))
                list.Add(hit);
        }

        private void RemoveSplit(int reference, ResistanceHsp hit)
        {
            if (_split.TryGetValue(reference, out var list))
                list.Remove(hit);
        }
    }

    #endregion

    #region Antibiotic Resistance Detection (CARD RGI protein homolog model)

    /// <summary>A CARD-style protein homolog model.</summary>
    /// <param name="Id">Model identifier.</param>
    /// <param name="ProteinSequence">Reference protein.</param>
    /// <param name="Name">Gene (ARO) name.</param>
    /// <param name="AntibioticClass">Antibiotic class.</param>
    /// <param name="BitScoreCutoff">Curated BLASTP bit-score cut-off of the model (<c>blastp_bit_score</c>).</param>
    public readonly record struct ResistanceModel(
        string Id, string ProteinSequence, string Name, string AntibioticClass, double BitScoreCutoff);

    /// <summary>RGI detection paradigm category.</summary>
    public enum RgiCategory
    {
        /// <summary>Identical to the reference along its whole length.</summary>
        Perfect,

        /// <summary>Bit score at or above the model's cut-off.</summary>
        Strict,

        /// <summary>Reported hit below the cut-off.</summary>
        Loose,
    }

    /// <summary>A hit (one HSP) of a protein against a <see cref="ResistanceModel"/>.</summary>
    /// <param name="GeneId">Query protein.</param>
    /// <param name="ModelId">Matched model.</param>
    /// <param name="ResistanceGene">Model gene name.</param>
    /// <param name="AntibioticClass">Model antibiotic class.</param>
    /// <param name="Category">Perfect / Strict / Loose.</param>
    /// <param name="BitScore">BLASTP bit score.</param>
    /// <param name="EValue">E-value over all model sequences.</param>
    /// <param name="PercentIdentity">Identical columns / alignment columns (0–1).</param>
    /// <param name="Coverage">Aligned reference span / reference length (0–1).</param>
    public readonly record struct RgiHit(
        string GeneId, string ModelId, string ResistanceGene, string AntibioticClass, RgiCategory Category,
        double BitScore, double EValue, double PercentIdentity, double Coverage)
    {
        /// <summary>1-based inclusive start of the HSP on the query protein.</summary>
        public int QueryStart { get; init; }

        /// <summary>1-based inclusive end of the HSP on the query protein.</summary>
        public int QueryEnd { get; init; }

        /// <summary>1-based inclusive start of the HSP on the model protein.</summary>
        public int SubjectStart { get; init; }

        /// <summary>1-based inclusive end of the HSP on the model protein.</summary>
        public int SubjectEnd { get; init; }
    }

    /// <summary>
    /// CARD Resistance Gene Identifier protein homolog model (RGI <c>-t protein -a BLAST</c>): every protein is
    /// searched against the model proteins as <c>blastp</c> does with its default settings, which RGI uses, and every
    /// HSP is classified: Perfect when the protein, or the aligned region, is identical to the whole reference,
    /// Strict when its bit score reaches the model cut-off, else Loose. Per protein only the best category present
    /// is returned (all its HSPs, several per model included); Loose hits only with <paramref name="includeLoose"/>
    /// (RGI <c>--include_loose</c>).
    /// </summary>
    /// <remarks>
    /// The search is <see cref="BlastProteinSearch"/> (composition-based statistics <c>-comp_based_stats 2</c>,
    /// no SEG filtering, up to 500 models per protein). ORF prediction from contigs and the optional
    /// <c>--include_nudge</c> rules are not part of this method.
    /// </remarks>
    /// <param name="proteins">Query proteins; a trailing stop '*' is ignored.</param>
    /// <param name="models">Protein homolog models; those with an empty sequence are ignored.</param>
    /// <param name="includeLoose">Report Loose hits.</param>
    /// <param name="maxEValue">Largest E-value reported (<c>blastp</c> default 10).</param>
    /// <returns>Hits per protein (input order), by descending bit score.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="proteins"/> or <paramref name="models"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If <paramref name="maxEValue"/> is not positive.</exception>
    public static IEnumerable<RgiHit> FindResistanceGenesByProteinHomology(
        IEnumerable<(string GeneId, string ProteinSequence)> proteins,
        IReadOnlyList<ResistanceModel> models,
        bool includeLoose = false,
        double maxEValue = DefaultFunctionalMaxEValue)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(models);
        if (!(maxEValue > 0))
            throw new ArgumentOutOfRangeException(nameof(maxEValue), maxEValue, "The E-value threshold must be positive.");

        return Iterate();

        IEnumerable<RgiHit> Iterate()
        {
            var usable = models.Where(m => !string.IsNullOrEmpty(m.ProteinSequence)).ToList();
            var database = new BlastProteinSearch.Database(usable.Select(m => m.ProteinSequence).ToList());
            var options = new BlastProteinSearch.Options { MaxEValue = maxEValue };

            foreach (var (geneId, sequence) in proteins)
            {
                string query = SequenceCase.ToUpperAscii(sequence ?? string.Empty).Trim().TrimEnd('*');
                if (query.Length == 0)
                    continue;

                var hits = new List<RgiHit>();
                foreach (var hsp in database.Search(query, options))
                {
                    var model = usable[hsp.SubjectIndex];
                    int length = model.ProteinSequence.Length;
                    bool perfect = string.Equals(query, model.ProteinSequence, StringComparison.OrdinalIgnoreCase)
                        || (hsp.Identities == hsp.Columns && hsp.Columns == length);
                    var category = hsp.BitScore >= model.BitScoreCutoff ? RgiCategory.Strict : RgiCategory.Loose;
                    if (perfect)
                        category = RgiCategory.Perfect;

                    hits.Add(new RgiHit(geneId, model.Id, model.Name, model.AntibioticClass, category,
                        hsp.BitScore, hsp.EValue, hsp.Identities / (double)hsp.Columns,
                        (hsp.SubjectEnd - hsp.SubjectStart + 1) / (double)length)
                    {
                        QueryStart = hsp.QueryStart + 1,
                        QueryEnd = hsp.QueryEnd + 1,
                        SubjectStart = hsp.SubjectStart + 1,
                        SubjectEnd = hsp.SubjectEnd + 1,
                    });
                }

                if (hits.Count == 0)
                    continue;

                var best = hits.Min(h => h.Category);
                if (best == RgiCategory.Loose && !includeLoose)
                    continue;

                foreach (var hit in hits.Where(h => h.Category == best).OrderByDescending(h => h.BitScore))
                    yield return hit;
            }
        }
    }

    #endregion
}
