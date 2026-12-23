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
    /// <para>Alignment: <see cref="BlastNucleotideSearch"/>, the megablast task of <c>blastn</c> that ResFinder runs
    /// (genes as the subject database, both strands of every contig, ungapped and gapped X-drop, percent-identity
    /// filter, E-value ≤ 10, no DUST). A gene interrupted by a long insertion is therefore reported in the pieces
    /// BLAST reports. Comparison is case-insensitive; an ambiguous base is never an identity.</para>
    /// <para>Selection (cgecore 2.0.1 <c>blaster.py</c>): HSPs covering ≤ 20 % of the reference are dropped (the
    /// identity threshold is applied by the alignment search); among hits of one contig overlapping by at least
    /// <paramref name="allowedOverlap"/> the higher identity × coverage wins (same interval: higher identity; ties
    /// are all kept); extra pieces of an already hit gene are combined (split genes); finally the coverage threshold
    /// applies. A contig can therefore report several genes, one per locus.</para>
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
            var database = new BlastNucleotideSearch.Database(references.Select(r => r.Sequence).ToList(), wordSize);
            var options = new BlastNucleotideSearch.Options { PercentIdentity = 100.0 * identityThreshold };

            var selection = new ResFinderSelection(allowedOverlap);
            var contigIds = new List<string>();
            foreach (var (contigId, sequence) in contigs)
            {
                if (string.IsNullOrEmpty(sequence))
                    continue;

                int contig = contigIds.Count;
                contigIds.Add(contigId);

                var hsps = database.Search(sequence, options).Select(h => new ResistanceHsp
                {
                    Contig = contig,
                    Reference = h.SubjectIndex,
                    Reverse = h.IsReverseStrand,
                    Identities = h.Identities,
                    Gaps = h.Gaps,
                    Length = h.Columns,
                    QueryStart = h.QueryStart + 1,
                    QueryEnd = h.QueryEnd + 1,
                    SubjectStart = h.SubjectStart + 1,
                    SubjectEnd = h.SubjectEnd + 1,
                    Coverage = (h.Columns - h.Gaps) / (double)references[h.SubjectIndex].Sequence.Length,
                });

                // blaster.py: database genes by their largest number of identities (the stable sort keeps BLAST order
                // for ties), the HSPs of one gene in BLAST order.
                foreach (var gene in hsps.GroupBy(h => h.Reference).OrderByDescending(g => g.Max(h => h.Identities)))
                {
                    foreach (var h in gene)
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
    /// gene, on either strand (case-insensitive, U read as T, ambiguous bases never match). Overlapping motifs are
    /// all reported. For homology-based detection with full reference genes use
    /// <see cref="FindAntibioticResistanceGenes"/>.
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
            var motifs = resistanceDatabase
                .Where(entry => !string.IsNullOrEmpty(entry.Key))
                .Select(entry => (
                    Forward: MaskAmbiguous(entry.Key, 'X'),
                    Reverse: MaskAmbiguous(DnaSequence.GetReverseComplementString(SequenceCase.ToUpperAscii(entry.Key)), 'X'),
                    entry.Value.Name,
                    entry.Value.AntibioticClass))
                .ToList();

            foreach (var (geneId, sequence) in genes)
            {
                if (string.IsNullOrEmpty(sequence))
                    continue;

                string gene = MaskAmbiguous(sequence, 'N');
                foreach (var (forward, reverse, name, antibioticClass) in motifs)
                {
                    if (gene.Contains(forward, StringComparison.Ordinal) || gene.Contains(reverse, StringComparison.Ordinal))
                        yield return (geneId, name, antibioticClass, 1.0);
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
        public int Contig, Reference, Identities, Gaps, Length;
        public int QueryStart, QueryEnd, SubjectStart, SubjectEnd;   // 1-based inclusive
        public bool Reverse;
        public double Coverage;
    }

    /// <summary>Port of the hit selection of cgecore <c>Blaster</c> (<c>compare_results</c>,
    /// <c>calculate_new_length</c> and the final coverage filter).</summary>
    private sealed class ResFinderSelection(int allowedOverlap)
    {
        // blaster.py hit_id "contig:qstart..qend:gene:score%f": HSPs sharing it are one entry, and the later one
        // replaces the earlier in place (megablast reports such copies for repeated gene segments).
        private readonly record struct HitId(int Contig, int QueryStart, int QueryEnd, int Reference, string Score);

        private readonly OrderedDictionary<HitId, ResistanceHsp> _results = new();   // gene_results
        private readonly Dictionary<int, List<HitId>> _split = new();                // gene_split

        private static double PercentIdentityOf(ResistanceHsp hit) => 100.0 * hit.Identities / hit.Length;

        private static double ScoreOf(ResistanceHsp hit) => PercentIdentityOf(hit) * hit.Coverage;

        public void Add(ResistanceHsp hit)
        {
            var id = new HitId(hit.Contig, hit.QueryStart, hit.QueryEnd, hit.Reference,
                ScoreOf(hit).ToString("F6", System.Globalization.CultureInfo.InvariantCulture));
            bool save = true;
            foreach (var (oldId, old) in _results.ToArray())
            {
                bool removeOld = false;
                if (hit.Reference == old.Reference)
                {
                    if (old.Contig != hit.Contig)
                    {
                        ExtendSplit(hit.Reference, id);
                    }
                    else if (hit.SubjectStart < old.SubjectStart || hit.SubjectEnd > old.SubjectEnd)
                    {
                        if (!_split.TryGetValue(old.Reference, out var pieces))
                            _split[old.Reference] = pieces = new List<HitId>();
                        AddOnce(pieces, id);
                        AddOnce(pieces, oldId);
                    }
                }

                if (hit.Contig == old.Contig)
                {
                    int union = Math.Max(old.QueryEnd, hit.QueryEnd) - Math.Min(old.QueryStart, hit.QueryStart);
                    int lengths = (old.QueryEnd - old.QueryStart) + (hit.QueryEnd - hit.QueryStart);
                    if (lengths - union < allowedOverlap)
                        continue;

                    if (old.QueryStart == hit.QueryStart && old.QueryEnd == hit.QueryEnd)
                    {
                        if (PercentIdentityOf(hit) < PercentIdentityOf(old))
                        {
                            save = false;
                            RemoveSplit(hit.Reference, id);
                            break;
                        }

                        removeOld = PercentIdentityOf(hit) > PercentIdentityOf(old);
                        ExtendSplit(hit.Reference, id);
                    }
                    else if (union <= lengths)
                    {
                        if (ScoreOf(hit) < ScoreOf(old))
                        {
                            RemoveSplit(hit.Reference, id);
                            save = false;
                            break;
                        }

                        bool sameCoverage = (int)(hit.Coverage * 100) == (int)(old.Coverage * 100);
                        if (ScoreOf(hit) > ScoreOf(old) || (sameCoverage && hit.Length > old.Length))
                            removeOld = true;
                        else if (sameCoverage && old.Length > hit.Length)
                            save = false;
                        ExtendSplit(hit.Reference, id);
                    }
                }

                if (removeOld)
                {
                    _results.Remove(oldId);
                    RemoveSplit(old.Reference, oldId);
                }
            }

            if (save)
                _results[id] = hit;
            else
                RemoveSplit(hit.Reference, id);
        }

        public List<(ResistanceHsp Hsp, double Coverage, bool Split)> Finish(double minPercentCoverage, Func<int, int> referenceLength)
        {
            var kept = new List<(ResistanceHsp, double, bool)>();
            foreach (var (id, hit) in _results.ToArray())
            {
                double coverage = hit.Coverage;
                bool split = false;
                if (_split.TryGetValue(hit.Reference, out var pieces) && pieces.Count > 1)
                {
                    int length = 0, start = 0, end = 0;
                    bool first = true;
                    foreach (var pieceId in pieces)
                    {
                        if (!_results.TryGetValue(pieceId, out var piece))
                            continue;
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
                    _results.Remove(id);
                    _split.Remove(hit.Reference);
                }
            }

            return kept;
        }

        // A gene already recorded as split gains this piece.
        private void ExtendSplit(int reference, HitId id)
        {
            if (_split.TryGetValue(reference, out var list))
                AddOnce(list, id);
        }

        private static void AddOnce(List<HitId> list, HitId id)
        {
            if (!list.Contains(id))
                list.Add(id);
        }

        private void RemoveSplit(int reference, HitId id)
        {
            if (_split.TryGetValue(reference, out var list))
                list.Remove(id);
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
