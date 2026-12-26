using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// The model types of the CARD Resistance Gene Identifier beyond the protein homolog search: protein variant,
/// protein overexpression and rRNA gene variant models, and <c>--include_nudge</c>. Port of arpcard/rgi
/// <c>app/{Database,HomologModel,VariantModel,OverexpressionModel,RrnaModel,Base}.py</c>.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    #region Antibiotic Resistance Detection (CARD RGI variant, overexpression and rRNA models)

    /// <summary>CARD detection model type (value = CARD <c>model_type_id</c>).</summary>
    public enum RgiModelType
    {
        /// <summary>Protein homolog model: presence of a homologous protein.</summary>
        ProteinHomolog = 40292,

        /// <summary>Protein variant model: homologous protein carrying a curated resistance SNP.</summary>
        ProteinVariant = 40293,

        /// <summary>Protein overexpression model: homologous protein, its curated SNPs reported when present.</summary>
        ProteinOverexpression = 41091,

        /// <summary>rRNA gene variant model: rRNA carrying a curated resistance SNP (nucleotide search).</summary>
        RrnaGeneVariant = 40295,
    }

    /// <summary>A CARD detection model (one reference sequence; repeat the id for further sequences).</summary>
    /// <param name="ModelType">Model type.</param>
    /// <param name="Id">Model identifier.</param>
    /// <param name="Sequence">Reference protein; for <see cref="RgiModelType.RrnaGeneVariant"/> the reference rRNA gene
    /// as RGI searches it (<c>dna_sequence</c>, complemented by RGI when the CARD strand is "-").</param>
    /// <param name="Name">Gene (ARO) name.</param>
    /// <param name="AntibioticClass">Antibiotic class.</param>
    /// <param name="BitScoreCutoff">Curated bit-score cut-off (<c>blastp_bit_score</c> / <c>blastn_bit_score</c>).</param>
    public sealed record RgiModel(
        RgiModelType ModelType, string Id, string Sequence, string Name, string AntibioticClass, double BitScoreCutoff)
    {
        /// <summary>Curated SNPs (<c>snp</c> parameter), e.g. <c>S83L</c>: reference residue, 1-based reference
        /// position, variant residue; <c>Var</c> as variant means any change (protein variant models). Variant,
        /// overexpression and rRNA models without SNPs take no part in the search, as in RGI.</summary>
        public IReadOnlyList<string> Snps { get; init; } = [];

        /// <summary>CARD <c>dna_sequence</c> of the reference protein (coding strand, stop codon included). Used only by
        /// contig input (<see cref="FindResistanceGenesInContigs"/>): a Strict homolog hit whose ORF contains the whole
        /// reference protein can be promoted to Perfect only when this gene starts with a start codon and ends with a
        /// stop codon.</summary>
        public string? DnaSequence { get; init; }

        /// <summary>CARD <c>dna_sequence.partial</c> is not "0": the reference gene is partial, so no hit is promoted to
        /// Perfect through a longer ORF (contig input only).</summary>
        public bool IsPartial { get; init; }
    }

    /// <summary>A curated SNP found in a hit (RGI <c>snp</c> / <c>query_snp</c>).</summary>
    /// <param name="Original">Reference residue of the model SNP.</param>
    /// <param name="Change">Variant residue found.</param>
    /// <param name="ReferencePosition">1-based position on the model sequence.</param>
    public sealed record RgiMutation(string Original, string Change, int ReferencePosition)
    {
        /// <summary>RGI's <c>query_snp.position</c> (protein variant and rRNA models): the position counted from the
        /// start of the alignment row (not of the whole query), corrected for gaps as RGI does; null for
        /// overexpression models, where RGI reports none.</summary>
        public int? QueryPosition { get; init; }

        /// <summary>The query residue at <see cref="QueryPosition"/> as RGI reports it (rRNA: the reference rRNA
        /// residue, which is the blastn query).</summary>
        public string? QueryOriginal { get; init; }

        /// <summary>RGI's <c>query_snp.change</c> at <see cref="QueryPosition"/>.</summary>
        public string? QueryChange { get; init; }
    }

    /// <summary>A hit (one HSP, and one SNP for variant models) of a query against an <see cref="RgiModel"/>.</summary>
    /// <param name="QueryId">Query protein, or contig for rRNA models.</param>
    /// <param name="ModelId">Matched model.</param>
    /// <param name="ResistanceGene">Model gene name.</param>
    /// <param name="AntibioticClass">Model antibiotic class.</param>
    /// <param name="ModelType">Model type.</param>
    /// <param name="Category">Perfect / Strict / Loose.</param>
    /// <param name="BitScore">BLAST bit score.</param>
    /// <param name="EValue">E-value over the searched database.</param>
    /// <param name="PercentIdentity">Identical columns / alignment columns (0–1).</param>
    /// <param name="Coverage">Aligned reference span / reference length (0–1).</param>
    public sealed record RgiModelHit(
        string QueryId, string ModelId, string ResistanceGene, string AntibioticClass, RgiModelType ModelType,
        RgiCategory Category, double BitScore, double EValue, double PercentIdentity, double Coverage)
    {
        /// <summary>1-based inclusive start of the HSP on the query protein or contig.</summary>
        public int QueryStart { get; init; }

        /// <summary>1-based inclusive end of the HSP on the query protein or contig.</summary>
        public int QueryEnd { get; init; }

        /// <summary>1-based inclusive start of the HSP on the model sequence.</summary>
        public int SubjectStart { get; init; }

        /// <summary>1-based inclusive end of the HSP on the model sequence.</summary>
        public int SubjectEnd { get; init; }

        /// <summary>rRNA models: the contig aligns as its reverse complement.</summary>
        public bool IsReverseStrand { get; init; }

        /// <summary>The curated SNP of the hit (null when the hit carries none).</summary>
        public RgiMutation? Mutation { get; init; }

        /// <summary>A Loose hit of at least 95 % identity promoted to Strict (<c>--include_nudge</c>).</summary>
        public bool Nudged { get; init; }
    }

    // A hit while RGI's per-record dictionaries are filled: nudging changes the shared entry.
    private sealed class RgiEntry
    {
        public required RgiModelHit Hit;
        public RgiCategory Category;
        public bool Nudged;
        public int Identities, Columns;
    }

    /// <summary>
    /// CARD RGI protein search (<c>rgi main -t protein -a BLAST</c>) over protein homolog, protein variant and protein
    /// overexpression models: one <c>blastp</c> search (default settings, as <see cref="BlastProteinSearch"/>) against
    /// all of them, then each model type is classified on its own:
    /// <list type="bullet">
    /// <item>homolog: Perfect (identical to the whole reference), Strict (bit score at or above the cut-off), Loose;</item>
    /// <item>variant: only HSPs carrying a curated SNP, Strict or Loose by the cut-off (one hit per SNP);</item>
    /// <item>overexpression: Strict (cut-off; one hit per curated SNP found, or one without SNP), else Loose. RGI 6.0.8
    /// never reports Perfect for this type (its identity test compares against an empty string), and neither does this
    /// method.</item>
    /// </list>
    /// Per protein and model type only the best category present is returned; Loose hits only with
    /// <paramref name="includeLoose"/>. With <paramref name="includeNudge"/> (RGI <c>--include_nudge</c>), a protein with
    /// Loose hits only, one of them ≥ 95 % identical, keeps them all, those ≥ 95 % as Strict.
    /// </summary>
    /// <remarks>
    /// SNP positions are tested with RGI's own bounds: strictly after the first aligned reference residue. The
    /// Strict-to-Perfect nudge of RGI applies to contig input only (<see cref="FindResistanceGenesInContigs"/>).
    /// </remarks>
    /// <param name="proteins">Query proteins, searched as given: as in <c>rgi main -t protein</c>, a trailing stop '*'
    /// is part of the BLAST query (it never aligns but counts in the query length, hence in the E-value).</param>
    /// <param name="models">Protein models; those with an empty sequence, and variant / overexpression models
    /// without SNPs, are ignored.</param>
    /// <param name="includeLoose">Report Loose hits.</param>
    /// <param name="includeNudge">Apply <c>--include_nudge</c>.</param>
    /// <param name="maxEValue">Largest E-value reported (<c>blastp</c> default 10).</param>
    /// <returns>Hits per protein (input order), by model type (homolog, variant, overexpression) and bit score.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">An rRNA model or an unreadable SNP is passed.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If <paramref name="maxEValue"/> is not positive.</exception>
    public static IEnumerable<RgiModelHit> FindResistanceGenesByProteinModels(
        IEnumerable<(string GeneId, string ProteinSequence)> proteins,
        IReadOnlyList<RgiModel> models,
        bool includeLoose = false,
        bool includeNudge = false,
        double maxEValue = DefaultFunctionalMaxEValue)
    {
        ArgumentNullException.ThrowIfNull(proteins);
        ArgumentNullException.ThrowIfNull(models);
        if (!(maxEValue > 0))
            throw new ArgumentOutOfRangeException(nameof(maxEValue), maxEValue, "The E-value threshold must be positive.");
        if (models.Any(m => m.ModelType is not (RgiModelType.ProteinHomolog or RgiModelType.ProteinVariant
                or RgiModelType.ProteinOverexpression)))
        {
            throw new ArgumentException("Only protein homolog, variant and overexpression models are searched with blastp.",
                nameof(models));
        }

        var usable = UsableModels(models);
        return Iterate();

        IEnumerable<RgiModelHit> Iterate()
        {
            var database = new BlastProteinSearch.Database(usable.Select(m => m.Model.Sequence).ToList());
            var options = new BlastProteinSearch.Options { MaxEValue = maxEValue };

            foreach (var (geneId, sequence) in proteins)
            {
                string query = SequenceCase.ToUpperAscii(sequence ?? string.Empty).Trim();
                if (query.AsSpan().TrimEnd('*').IsEmpty)
                    continue;

                foreach (var (_, entries) in SearchProteinQuery(geneId, query, database, options, usable, includeLoose, includeNudge))
                {
                    foreach (var hit in entries.Select(e => ToHit(e.Entry)).OrderByDescending(h => h.BitScore))
                        yield return hit;
                }
            }
        }
    }

    // One blastp query against all protein models: the selected entries per model type, with their models.
    private static IEnumerable<(RgiModelType Type, List<(RgiEntry Entry, RgiModel Model)> Entries)> SearchProteinQuery(
        string queryId, string query, BlastProteinSearch.Database database, BlastProteinSearch.Options options,
        List<(RgiModel Model, List<RgiMutation> Snps)> usable, bool includeLoose, bool includeNudge)
    {
        // BLAST's alignments: the HSPs of one reference together, in output order.
        var records = database.Search(query, options).GroupBy(h => h.SubjectIndex).ToList();
        foreach (var type in new[]
                 {
                     RgiModelType.ProteinHomolog, RgiModelType.ProteinVariant, RgiModelType.ProteinOverexpression,
                 })
        {
            var entries = new List<RgiEntry>();
            var models = new Dictionary<RgiEntry, RgiModel>(ReferenceEqualityComparer.Instance);
            foreach (var record in records.Where(r => usable[r.Key].Model.ModelType == type))
            {
                int before = entries.Count;
                ClassifyProteinAlignment(queryId, query, usable[record.Key], record, entries);
                for (int i = before; i < entries.Count; i++)
                    models[entries[i]] = usable[record.Key].Model;
            }

            yield return (type, SelectRgiHits(entries, includeLoose, includeNudge).Select(e => (e, models[e])).ToList());
        }
    }

    /// <summary>
    /// CARD RGI rRNA gene variant models: each model's rRNA gene is searched in the contigs as <c>blastn</c> does
    /// (megablast, DUST soft filtering, <c>-perc_identity 95</c>, both strands, at most 500 contigs), and every HSP that
    /// carries a curated SNP (the contig shows the variant base at the reference position) is Strict when its bit
    /// score reaches the cut-off, else Loose. Per model and contig only the best category is returned, Loose only with
    /// <paramref name="includeLoose"/>; <paramref name="includeNudge"/> promotes Loose hits ≥ 95 % identical to Strict
    /// (every reported HSP is, by the identity filter).
    /// </summary>
    /// <remarks>
    /// RGI keeps one result list per model over all contigs (in <c>blastn</c> order) and files the list itself under each
    /// contig, so which Loose hits appear depends on that order (e.g. Loose hits found after a Strict one are reported
    /// only if an earlier record still holds the loose list); this is reproduced. RGI repeats hits of one contig under
    /// other contig keys of its JSON; each hit is returned once here.
    /// </remarks>
    /// <param name="contigs">Contigs to search.</param>
    /// <param name="models">rRNA gene variant models; those without sequence or SNPs are ignored.</param>
    /// <param name="includeLoose">Report Loose hits.</param>
    /// <param name="includeNudge">Apply <c>--include_nudge</c>.</param>
    /// <returns>Hits per model (input order), by contig in <c>blastn</c> order. <c>QueryStart/End</c> are on the contig,
    /// <c>SubjectStart/End</c> on the model gene.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A protein model or an unreadable SNP is passed.</exception>
    public static IEnumerable<RgiModelHit> FindResistanceGenesByRrnaModels(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        IReadOnlyList<RgiModel> models,
        bool includeLoose = false,
        bool includeNudge = false)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(models);
        if (models.Any(m => m.ModelType != RgiModelType.RrnaGeneVariant))
            throw new ArgumentException("Only rRNA gene variant models are searched with blastn.", nameof(models));

        var usable = UsableModels(models);
        return Iterate();

        IEnumerable<RgiModelHit> Iterate()
        {
            var sequences = contigs.Where(c => !string.IsNullOrEmpty(c.Sequence)).ToList();
            var database = new BlastNucleotideSearch.Database(sequences.Select(c => c.Sequence).ToList());

            foreach (var (model, snps) in usable)
            {
                string gene = DnaSequenceText(model.Sequence);
                var options = new BlastNucleotideSearch.Options
                {
                    MaxEValue = 10,
                    PercentIdentity = 95,
                    // blastn -dust "20 64 1" (the application default).
                    QueryMask = SequenceComplexity.FindLowComplexityIntervals(
                        gene, engine: DustEngine.Dustmasker),
                };

                // RrnaModel.py keeps one perfect/strict/loose dictionary per model over all contigs and stores the
                // dictionary itself (not a copy) under "model | contig" after every SNP hit.
                var entries = new List<RgiEntry>();
                var records = new Dictionary<int, bool>(); // contig -> its record holds the strict (true) or loose list
                foreach (var record in database.Search(gene, options).GroupBy(h => h.SubjectIndex).Take(500))
                {
                    var (contigId, _) = sequences[record.Key];
                    foreach (var entry in record.SelectMany(hsp => RrnaHits(contigId, model, snps, hsp)))
                    {
                        entries.Add(entry);
                        var selected = SelectRgiHits(entries, includeLoose, includeNudge).ToList();
                        if (selected.Count > 0)
                            records[record.Key] = selected.Exists(e => e.Category == RgiCategory.Strict && !e.Nudged);
                    }
                }

                // Every Strict hit is reported; Loose ones when some record still holds the (growing) loose list.
                bool looseReported = records.ContainsValue(false);
                foreach (var entry in entries.Where(e => (e.Category == RgiCategory.Strict && !e.Nudged) || looseReported))
                    yield return ToHit(entry);
            }
        }
    }

    private static string DnaSequenceText(string sequence) =>
        SequenceCase.ToUpperAscii(sequence).Replace('U', 'T');

    private static RgiModelHit ToHit(RgiEntry entry) =>
        entry.Hit with { Category = entry.Category, Nudged = entry.Nudged };

    /// <summary>The models RGI writes to its BLAST database, with their parsed SNPs.</summary>
    private static List<(RgiModel Model, List<RgiMutation> Snps)> UsableModels(IReadOnlyList<RgiModel> models) =>
        models.Where(m => !string.IsNullOrEmpty(m.Sequence)
                && (m.ModelType == RgiModelType.ProteinHomolog || m.Snps.Count > 0))
            .Select(m => (m, ParseSnps(m)))
            .ToList();

    private static List<RgiMutation> ParseSnps(RgiModel model) =>
        model.ModelType == RgiModelType.ProteinHomolog ? [] : model.Snps.Select(s => ParseSnp(s, model)).ToList();

    // VariantModel.py takes all digits of the parameter as the position; the other two the text between the first and
    // last symbol.
    private static RgiMutation ParseSnp(string snp, RgiModel model)
    {
        string digits = string.Empty;
        if (model.ModelType == RgiModelType.ProteinVariant)
            digits = string.Concat(snp.Where(char.IsAsciiDigit));
        else if (snp.Length > 2)
            digits = snp[1..^1];

        if (!int.TryParse(digits, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int position))
            throw new ArgumentException($"Model {model.Id}: SNP '{snp}' is not of the form S83L.", nameof(model));

        if (model.ModelType != RgiModelType.ProteinVariant)
            return new RgiMutation(snp[..1], snp[^1..], position);

        string[] parts = snp.Split(digits);
        return new RgiMutation(parts[0], parts[^1], position);
    }

    // Base.py results(): the best category of one result record.
    private static IEnumerable<RgiEntry> SelectRgiHits(List<RgiEntry> entries, bool includeLoose, bool includeNudge)
    {
        foreach (var category in new[] { RgiCategory.Perfect, RgiCategory.Strict })
        {
            var best = entries.Where(e => e.Category == category && !e.Nudged).ToList();
            if (best.Count > 0)
                return best;
        }

        bool nudged = false;
        if (includeNudge)
        {
            // nudge_loose_to_strict: 95 <= int(perc_identity) <= 100, perc_identity rounded to two decimals.
            foreach (var entry in entries.Where(e => Math.Round(e.Identities * 100.0 / e.Columns, 2) >= 95))
            {
                entry.Category = RgiCategory.Strict;
                entry.Nudged = true;
                nudged = true;
            }
        }

        return nudged || includeLoose ? entries : [];
    }

    // find_num_dash: the gaps before the index-th residue of an alignment row.
    private static int DashesBefore(string row, int index)
    {
        int dashes = 0, residues = 0;
        foreach (char c in row)
        {
            if (c == '-')
                dashes++;
            else
                residues++;
            if (residues == index)
                break;
        }

        return dashes;
    }

    private static void ClassifyProteinAlignment(
        string geneId, string query, (RgiModel Model, List<RgiMutation> Snps) target,
        IEnumerable<BlastProteinSearch.Hit> hsps, List<RgiEntry> entries)
    {
        var (model, modelSnps) = target;
        string reference = SequenceCase.ToUpperAscii(model.Sequence);
        var snps = modelSnps.ToList(); // "Var" is replaced for the rest of the alignment once seen

        foreach (var hsp in hsps)
        {
            var category = hsp.BitScore >= model.BitScoreCutoff ? RgiCategory.Strict : RgiCategory.Loose;
            int subjectStart = hsp.SubjectStart + 1;

            void Add(RgiCategory hitCategory, RgiMutation? mutation) => entries.Add(new RgiEntry
            {
                Category = hitCategory,
                Identities = hsp.Identities,
                Columns = hsp.Columns,
                Hit = new RgiModelHit(geneId, model.Id, model.Name, model.AntibioticClass, model.ModelType, hitCategory,
                    hsp.BitScore, hsp.EValue, hsp.Identities / (double)hsp.Columns,
                    (hsp.SubjectEnd - hsp.SubjectStart + 1) / (double)reference.Length)
                {
                    QueryStart = hsp.QueryStart + 1,
                    QueryEnd = hsp.QueryEnd + 1,
                    SubjectStart = subjectStart,
                    SubjectEnd = hsp.SubjectEnd + 1,
                    Mutation = mutation,
                },
            });

            switch (model.ModelType)
            {
                case RgiModelType.ProteinHomolog:
                    // card_sequence == query, or the alignment midline equals the card sequence.
                    bool perfect = query.AsSpan().TrimEnd('*').SequenceEqual(reference)
                        || (hsp.Identities == hsp.Columns && hsp.Columns == reference.Length);
                    Add(perfect ? RgiCategory.Perfect : category, null);
                    break;

                case RgiModelType.ProteinVariant:
                    VariantSnps(hsp, snps, category, Add);
                    break;

                default:
                    OverexpressionSnps(hsp, snps, category, Add);
                    break;
            }
        }
    }

    // VariantModel.py: the SNP must lie after the first aligned reference residue; "Var" accepts any change.
    private static void VariantSnps(
        BlastProteinSearch.Hit hsp, List<RgiMutation> snps, RgiCategory category,
        Action<RgiCategory, RgiMutation?> add)
    {
        int start = hsp.SubjectStart + 1, referenceResidues = hsp.SubjectEnd - hsp.SubjectStart + 1;
        for (int i = 0; i < snps.Count; i++)
        {
            var snp = snps[i];
            int position = snp.ReferencePosition;
            if (!(start < position && start + referenceResidues > position))
                continue;

            int offset = position - start;
            int column = offset + DashesBefore(hsp.AlignedSubject, offset);
            string change = snp.Change;
            if (change == "Var")
            {
                change = hsp.AlignedQuery[column].ToString();
                if (hsp.AlignedQuery[column] != hsp.AlignedSubject[column])
                    snps[i] = snp = snp with { Change = change };
                else
                    change = string.Empty;
            }

            if (change.Length != 1 || hsp.AlignedQuery[column] != change[0])
                continue;

            int queryOffset = offset - DashesBefore(hsp.AlignedQuery, offset);
            add(category, snp with
            {
                QueryPosition = queryOffset + 1,
                QueryOriginal = snp.Original,
                QueryChange = change,
            });
        }
    }

    // OverexpressionModel.py: a Strict HSP lists each SNP found (bounds on the aligned query residues), or none. Its
    // Perfect branch never fires: the reference sequence it compares with is always reset to "" (try / else).
    private static void OverexpressionSnps(
        BlastProteinSearch.Hit hsp, List<RgiMutation> snps, RgiCategory category,
        Action<RgiCategory, RgiMutation?> add)
    {
        if (category == RgiCategory.Loose)
        {
            add(category, null);
            return;
        }

        int start = hsp.SubjectStart + 1, queryResidues = hsp.QueryEnd - hsp.QueryStart + 1;
        int found = 0;
        foreach (var snp in snps)
        {
            int position = snp.ReferencePosition;
            if (!(start < position && start + queryResidues > position))
                continue;

            int column = position - start + DashesBefore(hsp.AlignedSubject, position - start);
            if (column >= hsp.AlignedQuery.Length)
                return; // RGI's IndexError: the rest of this HSP is skipped
            if (snp.Change.Length == 1 && hsp.AlignedQuery[column] == snp.Change[0])
            {
                found++;
                add(category, snp);
            }
        }

        if (found == 0)
            add(category, null);
    }

    // RrnaModel.py: the model gene is the blastn query, the contig the subject.
    private static IEnumerable<RgiEntry> RrnaHits(
        string contigId, RgiModel model, List<RgiMutation> snps, BlastNucleotideSearch.Hit hsp)
    {
        string gene = hsp.AlignedQuery, contig = hsp.AlignedSubject;
        int start = hsp.QueryStart + 1, geneResidues = hsp.QueryEnd - hsp.QueryStart + 1;
        foreach (var snp in snps)
        {
            int position = snp.ReferencePosition;
            if (!(start < position && start + geneResidues > position))
                continue;

            int offset = position - start;
            int column = offset + DashesBefore(gene, offset);
            if (snp.Change.Length != 1 || char.ToUpperInvariant(contig[column]) != char.ToUpperInvariant(snp.Change[0]))
                continue;

            int d = offset - DashesBefore(contig, offset);
            int index = d < 0 ? gene.Length + d : d; // Python indexing
            var category = hsp.BitScore >= model.BitScoreCutoff ? RgiCategory.Strict : RgiCategory.Loose;
            yield return new RgiEntry
            {
                Category = category,
                Identities = hsp.Identities,
                Columns = hsp.Columns,
                Hit = new RgiModelHit(contigId, model.Id, model.Name, model.AntibioticClass, model.ModelType, category,
                    hsp.BitScore, hsp.EValue, hsp.Identities / (double)hsp.Columns,
                    (hsp.QueryEnd - hsp.QueryStart + 1) / (double)model.Sequence.Length)
                {
                    QueryStart = hsp.SubjectStart + 1,
                    QueryEnd = hsp.SubjectEnd + 1,
                    SubjectStart = hsp.QueryStart + 1,
                    SubjectEnd = hsp.QueryEnd + 1,
                    IsReverseStrand = hsp.IsReverseStrand,
                    Mutation = snp with
                    {
                        QueryPosition = d + 1,
                        QueryOriginal = gene[index].ToString(),
                        QueryChange = contig[index].ToString(),
                    },
                },
            };
        }
    }

    #endregion
}
