using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Metagenomics;

// The searches of amrfinder.cpp (AMRFinderPlus 4.2.22) run with the library's BLAST and profile-HMM implementations.
public static partial class MetagenomicsAnalyzer
{
    // seq.hpp blastp_fast: -comp_based_stats 0 -seg no -max_target_seqs 10000 -dbsize 10000 -evalue 1e-10 -word_size 5
    private const double AmrBlastEValue = 1e-10;
    private const long AmrBlastDatabaseSize = 10000;
    private const int AmrBlastMaxTargets = 10000;
    private const double AmrHmmSearchSpace = 10000; // hmmsearch -Z
    private const int AmrMaxProteinAmbiguities = 20; // fasta_check -ambig_max

    /// <summary>
    /// AMRFinderPlus (<c>--organism</c> through <see cref="FindAmrReport"/>): <c>blastp</c> and <c>hmmsearch</c> of the proteins and <c>tblastn</c> of the
    /// reference proteins against the contigs with the parameters of <c>amrfinder</c>, then the classification of
    /// <see cref="ClassifyAmrHits"/>.
    /// </summary>
    /// <param name="database">The AMRFinderPlus database.</param>
    /// <param name="proteins">Protein sequences (<c>-p</c>) or null. Dashes are ignored; proteins with more than 20 X are skipped.</param>
    /// <param name="contigs">Nucleotide sequences (<c>-n</c>) or null.</param>
    /// <param name="annotation">Locations of the proteins on the contigs (<c>-g</c>); required when both inputs are given.</param>
    /// <param name="options">Options.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentException">If no sequences are given, identifiers repeat, a sequence is invalid or the annotation
    /// is missing or incomplete.</exception>
    public static IReadOnlyList<AmrFinderHit> FindAmrElements(AmrFinderDatabase database,
        IReadOnlyList<(string Id, string Sequence)>? proteins, IReadOnlyList<(string Id, string Sequence)>? contigs = null,
        IReadOnlyList<AmrCodingSequence>? annotation = null, AmrFinderOptions? options = null)
        => FindAmrReport(database, proteins, contigs, annotation, options).Hits;

    /// <summary>
    /// <see cref="FindAmrElements"/> with the <c>--organism</c> searches: the susceptible proteins (slow <c>tblastn</c>), the nucleotide
    /// references (<c>blastn</c>, nucleotide point mutations) and, for Escherichia with <see cref="AmrFinderOptions.Plus"/>, the
    /// StxTyper; the result carries the <c>--mutation_all</c> table.
    /// </summary>
    /// <param name="database">The AMRFinderPlus database (with the organism tables when <see cref="AmrFinderOptions.Organism"/> is set).</param>
    /// <param name="proteins">Protein sequences (<c>-p</c>) or null.</param>
    /// <param name="contigs">Nucleotide sequences (<c>-n</c>) or null.</param>
    /// <param name="annotation">Locations of the proteins on the contigs (<c>-g</c>); required when both inputs are given.</param>
    /// <param name="options">Options.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentException">If no sequences are given, identifiers repeat, a sequence is invalid, the annotation is
    /// missing or incomplete, or the organism is unknown.</exception>
    public static AmrFinderReport FindAmrReport(AmrFinderDatabase database,
        IReadOnlyList<(string Id, string Sequence)>? proteins, IReadOnlyList<(string Id, string Sequence)>? contigs = null,
        IReadOnlyList<AmrCodingSequence>? annotation = null, AmrFinderOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(database);
        if (proteins is null && contigs is null)
            throw new ArgumentException("Protein or nucleotide sequences are needed.", nameof(proteins));
        if (proteins is not null && contigs is not null && annotation is null)
            throw new ArgumentException("Protein and nucleotide input together need the annotation of the proteins.", nameof(annotation));
        options ??= new AmrFinderOptions();
        ValidateAmrOptions(options);
        string? organism = ResolveAmrOrganism(options, database.Organisms);
        CheckIdentifiers(proteins, nameof(proteins));
        CheckIdentifiers(contigs, nameof(contigs));

        List<AmrAlignment>? proteinAlignments = null, translatedAlignments = null, nucleotideAlignments = null;
        List<AmrFinderHit>? stxTyperHits = null;
        List<AmrHmmHit>? hmmHits = null;
        if (proteins is not null)
        {
            var targets = proteins
                .Select(p => (p.Id, Sequence: SequenceCase.ToUpperAscii(p.Sequence).Replace("-", string.Empty, StringComparison.Ordinal)))
                .Where(p => p.Sequence.Count(c => c == 'X') <= AmrMaxProteinAmbiguities)
                .ToList();
            proteinAlignments = SearchAmrProteins(database, targets);
            hmmHits = SearchAmrHmms(database, targets);
        }

        if (contigs is not null)
        {
            translatedAlignments = SearchAmrContigs(database, contigs, options.TranslationTable);
            if (organism is not null)
            {
                var data = database.Organisms!;
                if (data.Susceptible.Any(r => r.Organism == organism))
                    translatedAlignments.AddRange(SearchAmrSusceptible(data, contigs, options.TranslationTable));
                if (data.Nucleotides.TryGetValue(organism, out var references))
                {
                    nucleotideAlignments = SearchAmrNucleotides(references, contigs);
                    if (organism == "Escherichia" && options.Plus)
                        stxTyperHits = FindStxTyperRows(contigs, data.StxProteins);
                }
            }
        }

        return ClassifyAmrReport(database, proteinAlignments, translatedAlignments, hmmHits, options,
            proteins is null ? null : annotation, contigs?.ToDictionary(c => c.Id, c => c.Sequence.Length, StringComparer.Ordinal),
            nucleotideAlignments, contigs, stxTyperHits);
    }

    private static void CheckIdentifiers(IReadOnlyList<(string Id, string Sequence)>? records, string parameter)
    {
        if (records is null)
            return;
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (id, sequence) in records)
        {
            if (string.IsNullOrEmpty(id) || sequence is null)
                throw new ArgumentException("Every record needs an identifier and a sequence.", parameter);
            if (!seen.Add(id))
                throw new ArgumentException($"Identifier '{id}' is duplicated.", parameter);
        }
    }

    // blastp -task blastp-fast, the target protein as query, AMRProt as database
    private static List<AmrAlignment> SearchAmrProteins(AmrFinderDatabase database, IReadOnlyList<(string Id, string Sequence)> targets)
    {
        var references = database.References;
        var index = new BlastProteinSearch.Database([.. references.Select(r => r.Sequence)]);
        var options = new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = BlastCompositionAdjustment.Mode.None,
            WordSize = 5,
            EffectiveDatabaseLength = AmrBlastDatabaseSize,
            MaxEValue = AmrBlastEValue,
            MaxTargetSequences = AmrBlastMaxTargets,
        };
        var perTarget = new List<AmrAlignment>[targets.Count];
        Parallel.For(0, targets.Count, t =>
        {
            var (id, sequence) = targets[t];
            perTarget[t] = [.. index.Search(sequence, options).Select(h => new AmrAlignment(
                references[h.SubjectIndex].Id, id, h.SubjectStart + 1, h.SubjectEnd + 1, references[h.SubjectIndex].Sequence.Length,
                h.QueryStart + 1, h.QueryEnd + 1, sequence.Length, h.AlignedSubject, h.AlignedQuery))];
        });
        return [.. perTarget.SelectMany(l => l)];
    }

    // tblastn -task tblastn-fast -window_size 15 -threshold 100, AMRProt as query, the contigs as -subject
    private static List<AmrAlignment> SearchAmrContigs(AmrFinderDatabase database, IReadOnlyList<(string Id, string Sequence)> contigs,
        int translationTable)
    {
        var references = database.References;
        var hits = BlastTranslatedSearch.Search([.. references.Select(r => r.Sequence)], [.. contigs.Select(c => c.Sequence)],
            new BlastTranslatedSearch.Options
            {
                MaxEValue = AmrBlastEValue,
                EffectiveDatabaseLength = AmrBlastDatabaseSize,
                MaxTargetSequences = AmrBlastMaxTargets,
                TwoHitWindow = 15,
                Threshold = 100,
                GeneticCodeTable = translationTable,
            });
        return [.. hits.Select(h => new AmrAlignment(references[h.QueryIndex].Id, contigs[h.SubjectIndex].Id, h.QueryStart + 1,
            h.QueryEnd + 1, references[h.QueryIndex].Sequence.Length, h.SubjectStart, h.SubjectEnd,
            contigs[h.SubjectIndex].Sequence.Length, h.AlignedQuery, h.AlignedSubject))];
    }

    // tblastn -subject <contigs> -query AMRProt-susceptible.fa with blastp_slow, -window_size 15 -threshold 100 (SB-3643, PD-4522)
    private static List<AmrAlignment> SearchAmrSusceptible(AmrOrganismData data, IReadOnlyList<(string Id, string Sequence)> contigs,
        int translationTable)
    {
        var references = data.SusceptibleProteins;
        var hits = BlastTranslatedSearch.Search([.. references.Select(r => r.Sequence)], [.. contigs.Select(c => c.Sequence)],
            new BlastTranslatedSearch.Options
            {
                MaxEValue = 1,
                EffectiveDatabaseLength = AmrBlastDatabaseSize,
                MaxTargetSequences = AmrBlastMaxTargets,
                TwoHitWindow = 15,
                Threshold = 100,
                WordSize = 3,
                GeneticCodeTable = translationTable,
            });
        return [.. hits.Select(h => new AmrAlignment(references[h.QueryIndex].Id, contigs[h.SubjectIndex].Id, h.QueryStart + 1,
            h.QueryEnd + 1, references[h.QueryIndex].Sequence.Length, h.SubjectStart, h.SubjectEnd,
            contigs[h.SubjectIndex].Sequence.Length, h.AlignedQuery, h.AlignedSubject))];
    }

    // hmmsearch --cut_tc -Z 10000 (tblout and domtblout print scores with one decimal)
    private static List<AmrHmmHit> SearchAmrHmms(AmrFinderDatabase database, IReadOnlyList<(string Id, string Sequence)> targets)
    {
        if (database.Hmms.Count == 0)
            throw new ArgumentException("Protein input needs the HMM library (AMR.LIB) of the database.", nameof(database));
        var records = targets.Select(t => (t.Id, t.Sequence)).ToList();
        var lengths = targets.ToDictionary(t => t.Id, t => t.Sequence.Length, StringComparer.Ordinal);
        var search = new Plan7ProfileHmm.HmmSearchOptions(Z: AmrHmmSearchSpace, Cutoff: Plan7ProfileHmm.ModelCutoff.Trusted);
        var perModel = new List<AmrHmmHit>[database.Hmms.Count];
        Parallel.For(0, database.Hmms.Count, m =>
        {
            var model = database.Hmms[m];
            var hits = new List<AmrHmmHit>();
            foreach (var hit in model.HmmSearch(records, search).Hits)
            {
                Plan7ProfileHmm.HmmSearchDomain? best = null;
                double bestDomain = double.NegativeInfinity;
                foreach (var domain in hit.Domains)
                {
                    bestDomain = Math.Max(bestDomain, domain.Hit.Envelope.BitScore);
                    if (domain.Reported && (best is null || domain.Hit.Envelope.BitScore >= best.Hit.Envelope.BitScore))
                        best = domain;
                }

                hits.Add(new AmrHmmHit(hit.Name, model.Accession, Printed(hit.Hit.BitScore), Printed(bestDomain), lengths[hit.Name],
                    best?.Hit.AlignmentStart ?? 0, best?.Hit.AlignmentEnd ?? 0));
            }

            perModel[m] = hits;
        });
        return [.. perModel.SelectMany(l => l)];

        static double Printed(double score) => Math.Round(score, 1, MidpointRounding.ToEven);
    }
}
