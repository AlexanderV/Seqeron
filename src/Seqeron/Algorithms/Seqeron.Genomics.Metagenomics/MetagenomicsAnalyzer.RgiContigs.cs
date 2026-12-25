using System.Buffers;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// CARD RGI on contigs (<c>rgi main -t contig</c>): open reading frames are called as RGI calls Prodigal, their
/// proteins go through the protein models, the contigs through the rRNA models. Port of arpcard/rgi 6.0.8
/// <c>app/{ORF,RGI,Filter,HomologModel,Base}.py</c>; the gene caller is <see cref="GenomeAnnotator"/>'s Prodigal port.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    #region Antibiotic Resistance Detection (CARD RGI contig input)

    /// <summary>RGI's limit for single-genome ORF calling: a shorter contig switches Prodigal to <c>-p meta</c>.</summary>
    public const int RgiSingleGenomeMinContigLength = 20000;

    private static readonly SearchValues<char> IupacNucleotides = SearchValues.Create("ACGTUNRYSWKMBDHVacgtunryswkmbdhv");

    /// <summary>Options of <see cref="FindResistanceGenesInContigs"/> (<c>rgi main</c> options).</summary>
    public sealed record RgiContigOptions
    {
        /// <summary><c>--low_quality</c>: call ORFs in metagenomic mode whatever the contig lengths.</summary>
        public bool LowQuality { get; init; }

        /// <summary><c>--include_loose</c>.</summary>
        public bool IncludeLoose { get; init; }

        /// <summary><c>--include_nudge</c>: promote Loose hits of at least 95 % identity (the Strict-to-Perfect nudge of
        /// contig input is applied with or without it, as in RGI).</summary>
        public bool IncludeNudge { get; init; }

        /// <summary>Largest E-value of the protein search (<c>blastp</c> default 10).</summary>
        public double MaxEValue { get; init; } = DefaultFunctionalMaxEValue;

        /// <summary>Models of the metagenomic mode (default <see cref="GenomeAnnotator.BuiltInMetagenomicModels"/>;
        /// Prodigal's own pre-trained models are GPL-licensed and not bundled, see the class remarks of the method).</summary>
        public IReadOnlyList<RbsModel>? MetagenomicModels { get; init; }
    }

    /// <summary>An open reading frame called on a contig (a record of Prodigal's <c>-a</c> / <c>-d</c> files).</summary>
    /// <param name="OrfId"><c>{contig}_{n}</c>, n counting the contig's genes from 1.</param>
    /// <param name="ContigId">First word of the contig name.</param>
    /// <param name="Start">1-based start on the contig (the lower coordinate on both strands).</param>
    /// <param name="End">1-based inclusive end.</param>
    /// <param name="Strand">'+' or '-'.</param>
    /// <param name="Partial">Prodigal's partial flags ("00" complete; first digit left end, second right end).</param>
    /// <param name="DnaSequence">Coding strand (non-ACGT symbols as N).</param>
    /// <param name="ProteinSequence">Translation without the stop.</param>
    public sealed record RgiOrf(
        string OrfId, string ContigId, int Start, int End, char Strand, string Partial, string DnaSequence, string ProteinSequence);

    /// <summary>A protein-model hit of an ORF, with the contig columns RGI adds for contig input.</summary>
    /// <param name="Hit">The protein-model hit (<c>QueryId</c> = <see cref="RgiOrf.OrfId"/>; query and subject
    /// coordinates in amino acids).</param>
    /// <param name="Orf">The ORF.</param>
    public sealed record RgiContigHit(RgiModelHit Hit, RgiOrf Orf)
    {
        /// <summary>RGI <c>orf_prot_sequence</c>: Prodigal's protein, except for overexpression models, where RGI
        /// translates the ORF DNA itself (table 11: GTG and TTG starts read V and L).</summary>
        public string OrfProteinSequence { get; init; } = Orf.ProteinSequence;

        /// <summary>RGI <c>query_start</c>: ORF start + 3·(protein HSP start − 1), counted forward on both strands.</summary>
        public int ContigQueryStart => Orf.Start + 3 * (Hit.QueryStart - 1);

        /// <summary>RGI <c>query_end</c> (same convention).</summary>
        public int ContigQueryEnd { get; init; }

        /// <summary>RGI <c>hit_start</c>: 3·(HSP start on the reference − 1).</summary>
        public int HitStart => 3 * (Hit.SubjectStart - 1);

        /// <summary>RGI <c>hit_end</c>: 3·HSP end on the reference.</summary>
        public int HitEnd => 3 * Hit.SubjectEnd;

        /// <summary>RGI <c>note</c> of a nudged hit.</summary>
        public string? Note { get; init; }

        /// <summary>RGI <c>orf_start_possible</c>: start of the gene proposed by the Strict-to-Perfect nudge.</summary>
        public int? PossibleStart { get; init; }

        /// <summary>RGI <c>orf_end_possible</c>.</summary>
        public int? PossibleEnd { get; init; }

        /// <summary>RGI <c>orf_dna_sequence_possible</c>.</summary>
        public string? PossibleDnaSequence { get; init; }

        /// <summary>RGI <c>orf_prot_sequence_possible</c>.</summary>
        public string? PossibleProteinSequence { get; init; }

        /// <summary>RGI <c>missed_bases_by_prodigal</c>: contig bases added before the ORF start (forward strand of the
        /// contig, as given).</summary>
        public string? MissedBases { get; init; }

        /// <summary>The start RGI reports in its table: <see cref="PossibleStart"/> for a nudged Perfect hit, else the
        /// ORF start.</summary>
        public int ReportedStart => Hit.Nudged && Hit.Category == RgiCategory.Perfect && PossibleStart is int s ? s : Orf.Start;

        /// <summary>The reported end (see <see cref="ReportedStart"/>).</summary>
        public int ReportedEnd => Hit.Nudged && Hit.Category == RgiCategory.Perfect && PossibleEnd is int e ? e : Orf.End;
    }

    /// <summary>Outcome of <see cref="FindResistanceGenesInContigs"/>.</summary>
    /// <param name="Metagenomic">ORFs were called in metagenomic mode (<c>-p meta</c>).</param>
    /// <param name="Orfs">All ORFs, by contig and position.</param>
    /// <param name="ProteinHits">Hits of the protein models, by ORF, model type and bit score.</param>
    /// <param name="RrnaHits">Hits of the rRNA gene variant models on the contigs.</param>
    public sealed record RgiContigAnalysis(
        bool Metagenomic, IReadOnlyList<RgiOrf> Orfs, IReadOnlyList<RgiContigHit> ProteinHits,
        IReadOnlyList<RgiModelHit> RrnaHits);

    /// <summary>
    /// CARD RGI on contigs (<c>rgi main -t contig -a BLAST</c>, ORF finder Prodigal, its default):
    /// <list type="number">
    /// <item>ORF calling: <c>prodigal -m -n -p single</c> (one model trained on all contigs, motif start trainer, runs of
    /// N masked) when every contig has at least 20 000 nt and <see cref="RgiContigOptions.LowQuality"/> is off, else
    /// <c>prodigal -m -p meta</c>. Genes running off a contig end are kept (partial).</item>
    /// <item>Protein models (homolog, variant, overexpression) on the ORF proteins, each with its stop '*' as Prodigal
    /// writes it, as <see cref="FindResistanceGenesByProteinModels"/>.</item>
    /// <item>Strict-to-Perfect nudge of homolog hits of 100 % identity (always, not only with <c>--include_nudge</c>):
    /// an ORF shorter than the reference is extended upstream on the contig when the added residues (first one L, M, I or
    /// V read as M) complete it; an ORF longer than a complete reference gene is trimmed at its 3' end to the gene's
    /// length when that translation is the reference.</item>
    /// <item>rRNA gene variant models on the contigs, as <see cref="FindResistanceGenesByRrnaModels"/>.</item>
    /// </list>
    /// </summary>
    /// <remarks>
    /// Metagenomic mode runs the Prodigal procedure with the library's own models (Prodigal's 50 pre-trained models are
    /// GPL-3.0); pass those (or others) in <see cref="RgiContigOptions.MetagenomicModels"/> to reproduce Prodigal's
    /// gene calls exactly. As in RGI, when no ORF is found on any contig nothing is reported, rRNA hits included.
    /// </remarks>
    /// <param name="contigs">Contigs; the first word of each id names it and must be unique.</param>
    /// <param name="models">CARD models of any type (rRNA models included).</param>
    /// <param name="options">Options.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">No contig, an empty contig, a symbol that is not an IUPAC nucleotide, a
    /// repeated name, or an unreadable SNP.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If <see cref="RgiContigOptions.MaxEValue"/> is not positive.</exception>
    public static RgiContigAnalysis FindResistanceGenesInContigs(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        IReadOnlyList<RgiModel> models,
        RgiContigOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(models);
        options ??= new RgiContigOptions();
        if (!(options.MaxEValue > 0))
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxEValue, "The E-value threshold must be positive.");

        var records = RgiContigRecords(contigs);
        var rrnaModels = models.Where(m => m.ModelType == RgiModelType.RrnaGeneVariant).ToList();
        var usable = UsableModels(models.Where(m => m.ModelType != RgiModelType.RrnaGeneVariant).ToList());

        bool meta = options.LowQuality || records.Min(r => r.Sequence.Length) < RgiSingleGenomeMinContigLength;
        var orfs = CallRgiOrfs(records, meta, options.MetagenomicModels);
        if (orfs.Count == 0)
            return new RgiContigAnalysis(meta, orfs, [], []);

        var hits = new List<RgiContigHit>();
        if (usable.Count > 0)
        {
            var database = new BlastProteinSearch.Database(usable.Select(m => m.Model.Sequence).ToList());
            var search = new BlastProteinSearch.Options { MaxEValue = options.MaxEValue };
            var sequences = records.ToDictionary(r => r.Id, r => r.Sequence, StringComparer.Ordinal);
            foreach (var orf in orfs)
            {
                // The query is the record of Prodigal's protein file: the stop, when the ORF has one, is its '*'.
                bool stop = orf.Strand == '+' ? orf.Partial[1] == '0' : orf.Partial[0] == '0';
                string query = stop ? orf.ProteinSequence + "*" : orf.ProteinSequence;
                foreach (var (type, entries) in SearchProteinQuery(orf.OrfId, query, database, search, usable,
                             options.IncludeLoose, options.IncludeNudge))
                {
                    var selected = type == RgiModelType.ProteinHomolog
                        ? NudgeStrictToPerfect(entries, orf, sequences[orf.ContigId])
                        : entries.Select(e => ContigHit(e.Entry, orf)).ToList();
                    if (type == RgiModelType.ProteinOverexpression && selected.Count > 0)
                    {
                        string translated = TranslateBacterial(orf.DnaSequence).Trim('*');
                        selected = selected.ConvertAll(h => h with { OrfProteinSequence = translated });
                    }

                    hits.AddRange(selected
                        .Select(h => h with { ContigQueryEnd = h.ContigQueryStart + 3 * (h.Hit.QueryEnd - h.Hit.QueryStart + 1) - 1 })
                        .OrderByDescending(h => h.Hit.BitScore));
                }
            }
        }

        var rrnaHits = rrnaModels.Count == 0
            ? []
            : FindResistanceGenesByRrnaModels(records.Select(r => (r.Id, r.Sequence)), rrnaModels,
                options.IncludeLoose, options.IncludeNudge).ToList();
        return new RgiContigAnalysis(meta, orfs, hits, rrnaHits);
    }

    private static List<(string Id, string Sequence)> RgiContigRecords(IEnumerable<(string ContigId, string Sequence)> contigs)
    {
        var records = new List<(string Id, string Sequence)>();
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (contigId, sequence) in contigs)
        {
            string id = (contigId ?? string.Empty).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries).FirstOrDefault()
                ?? throw new ArgumentException("A contig has no name.", nameof(contigs));
            if (string.IsNullOrEmpty(sequence))
                throw new ArgumentException($"Contig '{id}' is empty.", nameof(contigs));
            int bad = sequence.AsSpan().IndexOfAnyExcept(IupacNucleotides);
            if (bad >= 0)
                throw new ArgumentException($"Contig '{id}': '{sequence[bad]}' is not a nucleotide symbol.", nameof(contigs));
            if (!names.Add(id))
                throw new ArgumentException($"Contig name '{id}' occurs twice.", nameof(contigs));
            records.Add((id, sequence));
        }

        return records.Count > 0 ? records : throw new ArgumentException("At least one contig is required.", nameof(contigs));
    }

    // ORF.py orf_prodigal.
    private static List<RgiOrf> CallRgiOrfs(
        List<(string Id, string Sequence)> records, bool meta, IReadOnlyList<RbsModel>? metagenomicModels)
    {
        // Prodigal reads U as an unknown symbol (not as N, which -m would mask).
        var sequences = records.Select(r => r.Sequence.Replace('U', 'R').Replace('u', 'r')).ToList();
        var model = meta ? null : GenomeAnnotator.TrainRbsModel(sequences, forceNonShineDalgarno: true, maskNRuns: true);

        var orfs = new List<RgiOrf>();
        for (int i = 0; i < records.Count; i++)
        {
            var genes = model is null
                ? GenomeAnnotator.PredictGenesMetagenomic(sequences[i], maskNRuns: true, models: metagenomicModels).Genes
                : GenomeAnnotator.PredictGenesProdigal(sequences[i], model, maskNRuns: true);
            int number = 0;
            foreach (var gene in genes)
            {
                number++;
                string dna = sequences[i][gene.Start..gene.End];
                if (gene.Strand == '-')
                    dna = DnaSequence.GetReverseComplementString(dna);
                orfs.Add(new RgiOrf($"{records[i].Id}_{number}", records[i].Id, gene.Start + 1, gene.End, gene.Strand,
                    gene.Attributes["partial"], ProdigalNucleotides(dna), gene.Attributes["translation"].TrimEnd('*')));
            }
        }

        return orfs;
    }

    // gene.c write_nucleotide_seqs: upper case, every symbol other than A, C, G, T as N.
    private static string ProdigalNucleotides(string dna) =>
        string.Create(dna.Length, dna, static (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = char.ToUpperInvariant(source[i]);
                span[i] = c is 'A' or 'C' or 'G' or 'T' ? c : 'N';
            }
        });

    // Base.py nudge_strict_to_perfect on the homolog hits kept for one ORF.
    private static List<RgiContigHit> NudgeStrictToPerfect(
        List<(RgiEntry Entry, RgiModel Model)> entries, RgiOrf orf, string contig)
    {
        var hits = new List<RgiContigHit>(entries.Count);
        bool nudged = false; // one flag for all entries of the ORF, as in RGI
        foreach (var (entry, model) in entries)
        {
            var hit = ContigHit(entry, orf);
            // int(perc_identity) == 100, the identity rounded to two decimals.
            if (entry.Category != RgiCategory.Strict || entry.Nudged
                || Math.Round(entry.Identities * 100.0 / entry.Columns, 2) < 100)
            {
                hits.Add(hit);
                continue;
            }

            string reference = SequenceCase.ToUpperAscii(model.Sequence);
            string query = orf.ProteinSequence;
            if (query.Length < reference.Length && reference.Contains(query, StringComparison.Ordinal))
            {
                hit = ExtendUpstream(hit, reference, contig, ref nudged);
            }
            else if (query.Length > reference.Length && query.Contains(reference, StringComparison.Ordinal)
                     && !model.IsPartial && IsCompleteGene(model.DnaSequence))
            {
                hit = TrimToReference(hit, reference, model.DnaSequence!.Length, contig, ref nudged);
            }

            hits.Add(hit);
        }

        return hits;
    }

    private static RgiContigHit ContigHit(RgiEntry entry, RgiOrf orf) => new(ToHit(entry), orf)
    {
        Note = entry.Nudged ? "loose hit with at least 95 percent identity pushed strict" : null,
    };

    private static bool IsCompleteGene(string? dna) =>
        dna is { Length: >= 3 }
        && SequenceCase.ToUpperAscii(dna[..3]) is "TTG" or "CTG" or "ATT" or "ATC" or "ATA" or "ATG" or "GTG"
        && SequenceCase.ToUpperAscii(dna[^3..]) is "TAA" or "TAG" or "TGA";

    // pyfaidx get_spliced_seq with one 1-based inclusive interval: out-of-range positions are dropped.
    private static string ContigSlice(string contig, int start, int end)
    {
        int from = Math.Max(start, 1) - 1, to = Math.Min(end, contig.Length);
        return to > from ? contig[from..to] : string.Empty;
    }

    private static string TranslateBacterial(string dna) =>
        Translator.Translate(dna, GeneticCode.GetByTableNumber(11), 0, false, false).Sequence;

    // "Missing n-terminus": the residues the reference has beyond the alignment are taken from the contig upstream of
    // the ORF (past its end for the reverse strand).
    private static RgiContigHit ExtendUpstream(RgiContigHit hit, string reference, string contig, ref bool nudged)
    {
        var orf = hit.Orf;
        int length = hit.Hit.SubjectEnd - hit.Hit.SubjectStart + 1; // len(match): a gapless alignment at 100 % identity
        int missing = (reference.Length - length) * 3;
        int start, end;
        if (orf.Strand == '-')
            (start, end) = missing == 0 ? (orf.Start, orf.End) : (orf.End + 1, orf.End + missing);
        else if (missing == 0)
            (start, end) = (orf.Start, orf.End);
        else
            (start, end) = (Math.Max(orf.Start - missing, 1), Math.Max(orf.Start - 1, 1));

        string bases = ContigSlice(contig, start, end);
        if (bases.Length % 3 != 0)
            return hit;

        string coding = orf.Strand == '-' ? DnaSequence.GetReverseComplementString(bases) : bases;
        string added = TranslateBacterial(coding);
        if (orf.Strand == '+')
            added = added.Trim('*');
        // RGI: an initiating L, I or V is read as M and the added peptide kept; otherwise only its first residue is.
        string head = added;
        if (added.Length > 0)
            head = added[0] is 'L' or 'M' or 'I' or 'V' ? "M" + added[1..] : added[..1];
        string combined = string.Concat(head, reference.AsSpan(hit.Hit.SubjectStart - 1, length));
        // RGI records the proposed coordinates whenever the added bases form whole codons, promoted or not.
        hit = hit with
        {
            PossibleStart = orf.Strand == '-' ? orf.Start : start,
            PossibleEnd = orf.Strand == '-' ? end + 1 : orf.End + 1, // RGI's + 1
        };
        if (combined != reference)
            return hit;

        nudged = true;
        return hit with
        {
            Hit = hit.Hit with { Category = RgiCategory.Perfect, Nudged = nudged },
            Note = "possible complete gene, missing n-terminus",
            PossibleDnaSequence = coding + orf.DnaSequence,
            PossibleProteinSequence = combined,
            MissedBases = bases,
        };
    }

    // "Reference contained within open reading frame": the gene is taken as the reference length back from the ORF's 3'
    // end on the forward strand, forward from the ORF start on the reverse strand.
    private static RgiContigHit TrimToReference(
        RgiContigHit hit, string reference, int geneLength, string contig, ref bool nudged)
    {
        var orf = hit.Orf;
        int start = orf.Strand == '-' ? orf.Start : orf.End - geneLength + 1;
        int end = orf.Strand == '-' ? orf.Start + geneLength - 1 : orf.End;
        string bases = ContigSlice(contig, start, end);
        string coding = orf.Strand == '-' ? DnaSequence.GetReverseComplementString(bases) : bases;
        string protein = string.Empty;
        var category = hit.Hit.Category;
        if (coding.Length % 3 == 0)
        {
            protein = TranslateBacterial(coding).Trim('*');
            if (protein == reference)
            {
                category = RgiCategory.Perfect;
                nudged = true;
            }
        }

        return hit with
        {
            Hit = hit.Hit with { Category = category, Nudged = nudged },
            Note = "possible complete gene, reference contained within open reading frame",
            PossibleStart = start,
            PossibleEnd = end,
            PossibleDnaSequence = coding,
            PossibleProteinSequence = protein,
        };
    }

    #endregion
}
