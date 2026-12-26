using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// The whole ResFinder 4.7.3 run (<c>run_resfinder.py</c>): acquired genes (and DisinFinder), point mutations, the
/// predicted phenotype (<c>phenotype2genotype</c>), the result file (JSON), <c>pheno_table.txt</c>, the species panel
/// table and the finder's text files.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    private const string ResFinderVersion = "4.7.3";

    /// <summary>Settings of <see cref="RunResFinder"/> (the flags of <c>run_resfinder.py</c>).</summary>
    public sealed record ResFinderRunOptions
    {
        /// <summary>Search the acquired resistance genes (<c>-acq</c>).</summary>
        public bool Acquired { get; init; } = true;

        /// <summary>Minimum identity (0–1) of a gene hit (<c>-t</c>; the command line's own default is 0.80, the web
        /// service's 0.90).</summary>
        public double IdentityThreshold { get; init; } = DefaultResistanceIdentityThreshold;

        /// <summary>Minimum coverage (0–1) of a gene (<c>-l</c>).</summary>
        public double CoverageThreshold { get; init; } = DefaultResistanceCoverageThreshold;

        /// <summary><c>--acq_overlap</c>.</summary>
        public int AllowedOverlap { get; init; } = DefaultResistanceAllowedOverlap;

        /// <summary>Species (<c>-s</c>), a name or one of ResFinder's abbreviations (<c>ecoli</c>); selects the
        /// phenotype panel. Null: every antibiotic is relevant and there is no panel table.</summary>
        public string? Species { get; init; }

        /// <summary>Sample name (the input file name), written in the tables.</summary>
        public string SampleName { get; init; } = "contigs.fa";

        /// <summary>PointFinder settings, used when a point-mutation database is given.</summary>
        public PointFinderOptions? PointFinder { get; init; }

        /// <summary>Put the alignments in the JSON file (<c>--output_aln</c>).</summary>
        public bool OutputAlignments { get; init; }

        /// <summary>Long third-generation reads (<c>--nanopore</c>).</summary>
        public bool Nanopore { get; init; }

        /// <summary>Version written for the databases in the JSON file.</summary>
        public string DatabaseVersion { get; init; } = "unknown";

        /// <summary>Run date of the JSON file; null: today (UTC).</summary>
        public DateOnly? RunDate { get; init; }
    }

    /// <summary>A gene of ResFinder's result (one <c>seq_regions</c> entry of the acquired or disinfectant search).</summary>
    /// <param name="Database">Database (gene file) the hit comes from.</param>
    /// <param name="ReferenceId">Header of the reference gene.</param>
    /// <param name="Gene">Gene name (header up to the first <c>_</c>).</param>
    /// <param name="PercentIdentity">0–100.</param>
    /// <param name="Coverage">0–100: coverage by this hit (for a split gene, of this piece).</param>
    /// <param name="AlignmentLength">Alignment columns.</param>
    /// <param name="ReferenceLength">Gene length.</param>
    public sealed record ResFinderGene(
        string Database, string ReferenceId, string Gene, double PercentIdentity, double Coverage, int AlignmentLength,
        int ReferenceLength)
    {
        /// <summary>"ResFinder" or "DisinFinder".</summary>
        public string Finder { get; init; } = ResFinderDb;

        /// <summary>Contig; null for read input.</summary>
        public string? ContigId { get; init; }

        /// <summary>1-based start on the gene.</summary>
        public int ReferenceStart { get; init; }

        /// <summary>1-based end on the gene (read input: one past the last column, as ResFinder).</summary>
        public int ReferenceEnd { get; init; }

        /// <summary>1-based start on the contig; 0 for read input.</summary>
        public int QueryStart { get; init; }

        /// <summary>1-based end on the contig; 0 for read input.</summary>
        public int QueryEnd { get; init; }

        /// <summary>Mean depth (read input).</summary>
        public double? Depth { get; init; }

        /// <summary>Combined length of a split gene; null otherwise.</summary>
        public int? SplitLength { get; init; }
    }

    /// <summary>Predicted phenotype for one antibiotic.</summary>
    /// <param name="Antibiotic">Antibiotic, lower case.</param>
    /// <param name="Classes">Its classes.</param>
    /// <param name="Resistant">A gene or mutation causing resistance was found.</param>
    /// <param name="Match">ResFinder's match grade of <c>pheno_table.txt</c> (0 none; 1 alignment length differs from
    /// the gene; 2 full length, identity below 100 %; 3 perfect gene or a mutation).</param>
    /// <param name="SpeciesRelevant">The antibiotic is in the species' panel (true without a panel).</param>
    /// <param name="Genes">Causing genes, <c>name (name_accession)</c>.</param>
    /// <param name="Variants">Causing variations (<see cref="PointFinderVariant.ReferenceId"/>).</param>
    public sealed record ResFinderPhenotype(
        string Antibiotic, IReadOnlyList<string> Classes, bool Resistant, int Match, bool SpeciesRelevant,
        IReadOnlyList<string> Genes, IReadOnlyList<string> Variants);

    /// <summary>The text files a finder writes.</summary>
    /// <param name="ResultsTab"><c>*_results_tab.txt</c>.</param>
    /// <param name="ResultsTable"><c>*_results_table.txt</c>.</param>
    /// <param name="Results"><c>*_results.txt</c> (tables and alignments).</param>
    /// <param name="ResistanceGeneSequences"><c>*_Resistance_gene_seq.fsa</c>.</param>
    /// <param name="HitInGenomeSequences"><c>*_Hit_in_genome_seq.fsa</c>.</param>
    public sealed record ResFinderTextFiles(
        string ResultsTab, string ResultsTable, string Results, string ResistanceGeneSequences,
        string HitInGenomeSequences);

    /// <summary>Everything a ResFinder run produces.</summary>
    /// <param name="Genes">Genes of the acquired and disinfectant searches.</param>
    /// <param name="PointMutations">PointFinder's result (its two text files included); null when not run.</param>
    /// <param name="Phenotypes">One entry per antibiotic of the phenotype tables.</param>
    /// <param name="ResultSummary">EUCAST abbreviations of the relevant resistances, joined by <c>_</c>.</param>
    /// <param name="Json">ResFinder's JSON result file.</param>
    /// <param name="PhenotypeTable"><c>pheno_table.txt</c>.</param>
    /// <param name="SpeciesPhenotypeTable"><c>pheno_table_&lt;species&gt;.txt</c>; null without a panel for the
    /// species.</param>
    /// <param name="ResFinderFiles">Text files of the acquired search; null when not run.</param>
    /// <param name="DisinFinderFiles">Text files of the disinfectant search; null when not run.</param>
    public sealed record ResFinderRunResult(
        IReadOnlyList<ResFinderGene> Genes,
        PointFinderResult? PointMutations,
        IReadOnlyList<ResFinderPhenotype> Phenotypes,
        string ResultSummary,
        string Json,
        string PhenotypeTable,
        string? SpeciesPhenotypeTable,
        ResFinderTextFiles? ResFinderFiles,
        ResFinderTextFiles? DisinFinderFiles);

    // A hit with what the text and result files print.
    private sealed record ResFinderHit(ResFinderGene Gene, string Key)
    {
        // results_to_str strings: the reference row, the match row and the query row.
        public string Subject { get; init; } = string.Empty;
        public string Homology { get; init; } = string.Empty;
        public string Query { get; init; } = string.Empty;

        // --output_aln strings (gene_align_*).
        public string AlignedSubject { get; init; } = string.Empty;
        public string AlignedHomology { get; init; } = string.Empty;
        public string AlignedQuery { get; init; } = string.Empty;
    }

    private sealed record ResFinderSearch(string Finder, List<(string Database, string Profile, List<ResFinderHit> Hits)> Databases);

    /// <summary>
    /// Runs ResFinder 4.7.3 on assembled contigs.
    /// </summary>
    /// <remarks>
    /// <para>Acquired (and disinfectant) genes: <c>blastn</c> and the <c>cgecore</c> hit selection per database, as
    /// <see cref="FindAntibioticResistanceGenes"/>. Point mutations: <see cref="FindPointMutations"/>. Phenotype: every
    /// gene (<c>gene_accession</c>; its first hit) and variation is looked up in the phenotype tables, required
    /// mutations applied, and every antibiotic of the tables reported.</para>
    /// <para>ResFinder behaviour kept: the gene list of <c>pheno_table.txt</c> never lists mutations; the match grade
    /// of a gene is that of its first hit; a species only selects a panel of exactly that name (its genus fallback
    /// does not work); the split-gene rows of one database are repeated in the text tables of the later ones. Where
    /// ResFinder's order depends on Python's hash seed (the phenotype column, the panel rows) the order of first
    /// appearance is used. Its random key suffixes are <c>;;2</c>, <c>;;3</c> …; the software execution record holds
    /// the settings, with an empty command line.</para>
    /// </remarks>
    /// <param name="contigs">Assembled contigs (id, nucleotide sequence).</param>
    /// <param name="database">ResFinder database (<see cref="ResFinderDatabase.Parse"/>).</param>
    /// <param name="options">Settings; null for the defaults.</param>
    /// <param name="pointMutations">PointFinder database of the species; null: no point mutations.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="contigs"/> or <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a threshold is outside [0, 1] or the overlap negative.</exception>
    /// <exception cref="InvalidOperationException">If a found gene has no row in the phenotype table (ResFinder stops
    /// too).</exception>
    public static ResFinderRunResult RunResFinder(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        ResFinderDatabase database,
        ResFinderRunOptions? options = null,
        PointFinderDatabase? pointMutations = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(database);
        options = ValidateResFinder(options);

        var queries = contigs.Where(c => !string.IsNullOrEmpty(c.Sequence)).ToList();
        return AssembleResFinder(database, options, pointMutations, reads: false,
            (finder, file) => SearchGeneFile(queries, finder, file, options),
            pointOptions => FindPointMutations(queries, pointMutations!, pointOptions));
    }

    /// <summary>
    /// Runs ResFinder 4.7.3 on sequencing reads: <see cref="RunResFinder"/> with every database and the PointFinder
    /// genes mapped by KMA (<see cref="FindAntibioticResistanceGenesInReads"/>,
    /// <see cref="FindPointMutationsInReads"/>).
    /// </summary>
    /// <param name="reads">Single-end reads, or the first reads of the pairs.</param>
    /// <param name="mates">The second reads of the pairs; null for single-end input.</param>
    /// <param name="database">ResFinder database (<see cref="ResFinderDatabase.Parse"/>).</param>
    /// <param name="options">Settings; null for the defaults.</param>
    /// <param name="pointMutations">PointFinder database of the species; null: no point mutations.</param>
    /// <param name="kmaTemplates">The species' KMA index, as in <see cref="FindPointMutationsInReads"/>.</param>
    public static ResFinderRunResult RunResFinderOnReads(
        IEnumerable<KmaRead> reads,
        IEnumerable<KmaRead>? mates,
        ResFinderDatabase database,
        ResFinderRunOptions? options = null,
        PointFinderDatabase? pointMutations = null,
        IEnumerable<(string Name, string Sequence)>? kmaTemplates = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(database);
        options = ValidateResFinder(options);

        var first = reads.ToList();
        var second = mates?.ToList();
        var kma = ResFinderKma(new KmaOptions { Nanopore = options.Nanopore });
        return AssembleResFinder(database, options, pointMutations, reads: true,
            (finder, file) => MapGeneFile(first, second, finder, file, options, kma),
            pointOptions => FindPointMutationsInReads(first, second, pointMutations!,
                pointOptions with { Nanopore = options.Nanopore || pointOptions.Nanopore }, kmaTemplates));
    }

    private static ResFinderRunOptions ValidateResFinder(ResFinderRunOptions? options)
    {
        options ??= new ResFinderRunOptions();
        if (!(options.IdentityThreshold >= 0.0 && options.IdentityThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(options), options.IdentityThreshold, "Identity threshold must be in [0, 1].");
        if (!(options.CoverageThreshold >= 0.0 && options.CoverageThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(options), options.CoverageThreshold, "Coverage threshold must be in [0, 1].");
        if (options.AllowedOverlap < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.AllowedOverlap, "Allowed overlap cannot be negative.");
        return options;
    }

    // Config.get_species.
    private static string? ResFinderSpeciesName(string? species)
    {
        if (species is null)
            return null;
        string lower = species.ToLowerInvariant();
        foreach (var line in ResFinderSpeciesAbbreviations.Split('\n'))
        {
            var columns = line.Trim().Split('|');
            if (columns[0] == lower)
                return columns[1];
        }

        return lower;
    }

    // One database file with blastn: the alignments as cgecore Blaster keeps them.
    private static List<ResFinderHit> SearchGeneFile(
        List<(string ContigId, string Sequence)> contigs, string finder, ResFinderGeneFile file, ResFinderRunOptions options)
    {
        var genes = file.Genes.Where(g => g.Sequence.Length > 0).ToList();
        var selected = SelectAcquiredHits(contigs, genes.Select(g => g.Sequence).ToList(), options.IdentityThreshold,
            options.CoverageThreshold, DefaultResistanceWordSize, options.AllowedOverlap);
        var hits = new List<ResFinderHit>();
        foreach (var (h, coverage, split) in selected)
        {
            var (header, sequence) = genes[h.Reference];
            string id = header.Split(' ', 2)[0].Split('\t', 2)[0];
            string subject = SequenceCase.ToUpperAscii(h.AlignedSubject);
            string query = SequenceCase.ToUpperAscii(h.AlignedQuery);
            string homology = string.Create(subject.Length, (subject, query), static (span, rows) =>
            {
                for (int i = 0; i < span.Length; i++)
                    span[i] = rows.subject[i] == rows.query[i] ? '|' : ' ';
            });
            if (h.Coverage != 1)
            {
                subject = PySlice(sequence, 0, h.SubjectStart - 1) + subject + PySlice(sequence, h.SubjectEnd);
                (query, homology) = ExtendQueryAlignment(h, sequence.Length, contigs[h.Contig].Sequence, query, homology);
            }

            var gene = new ResFinderGene(file.Database, id, id.Split('_')[0], h.Identities / (double)h.Length * 100,
                h.Coverage * 100, h.Length, sequence.Length)
            {
                Finder = finder,
                ContigId = contigs[h.Contig].ContigId,
                ReferenceStart = h.SubjectStart,
                ReferenceEnd = h.SubjectEnd,
                QueryStart = h.QueryStart,
                QueryEnd = h.QueryEnd,
                SplitLength = split ? (int)Math.Round(coverage * sequence.Length) : null,
            };
            hits.Add(new ResFinderHit(gene, hits.Count.ToString(CultureInfo.InvariantCulture))
            {
                Subject = subject, Homology = homology, Query = query,
                AlignedSubject = subject, AlignedHomology = homology, AlignedQuery = query,
            });
        }

        return hits;
    }

    // Blaster.get_query_align: the contig sequence next to a hit that does not span the whole gene.
    private static (string Query, string Homology) ExtendQueryAlignment(
        ResistanceHsp hit, int length, string contig, string query, string homology)
    {
        string Before(int missing) => new('-', Math.Max(0, missing));
        if (hit.SubjectStart != 1)
        {
            int missing = hit.SubjectStart - 1;
            if ((hit.QueryStart >= missing && !hit.Reverse) || (hit.Reverse && missing <= contig.Length - hit.QueryEnd))
            {
                query = (hit.Reverse
                    ? BlasterReverseComplement(PySlice(contig, hit.QueryEnd, hit.QueryEnd + missing))
                    : PySlice(contig, hit.QueryStart - missing - 1, hit.QueryStart - 1)) + query;
            }
            else if (hit.Reverse)
            {
                if (hit.QueryEnd == contig.Length)
                {
                    query = Before(missing) + query;
                }
                else
                {
                    string chars = BlasterReverseComplement(PySlice(contig, hit.QueryEnd));
                    query = Before(missing - chars.Length) + chars + query;
                }
            }
            else if (hit.QueryStart < 3)
            {
                query = Before(missing) + query;
            }
            else
            {
                string chars = PySlice(contig, 0, hit.QueryStart - 2);
                query = Before(missing - chars.Length) + chars + query;
            }

            homology = new string(' ', missing) + homology;
        }

        if (hit.SubjectEnd < length)
        {
            int missing = length - hit.SubjectEnd;
            if ((missing <= contig.Length - hit.QueryEnd && !hit.Reverse) || (hit.Reverse && hit.QueryStart >= missing))
            {
                query += hit.Reverse
                    ? BlasterReverseComplement(PySlice(contig, hit.QueryStart - missing - 1, hit.QueryStart - 1))
                    : PySlice(contig, hit.QueryEnd, hit.QueryEnd + missing);
            }
            else if (hit.Reverse)
            {
                if (hit.QueryStart < 3)
                {
                    query += Before(missing);
                }
                else
                {
                    string chars = BlasterReverseComplement(PySlice(contig, 0, hit.QueryStart - 2));
                    query += chars + Before(missing - chars.Length);
                }
            }
            else if (hit.QueryEnd == contig.Length)
            {
                query += Before(missing);
            }
            else
            {
                string chars = PySlice(contig, hit.QueryEnd);
                query += chars + Before(missing - chars.Length);
            }

            homology += new string(' ', missing);
        }

        return (query, homology);
    }

    // One database file with KMA: the hits of CGEFinder.kma, excluded ones marked by a leading '!' in the key.
    private static List<ResFinderHit> MapGeneFile(
        List<KmaRead> reads, List<KmaRead>? mates, string finder, ResFinderGeneFile file, ResFinderRunOptions options,
        KmaOptions kma)
    {
        var genes = file.Genes.Where(g => g.Sequence.Length > 0).ToList();
        var mapped = KmaMapReads(genes.Select(g => (g.Header, g.Sequence)), reads, mates, kma);
        return KmaFinder(mapped, options.IdentityThreshold, options.CoverageThreshold).Select(hit =>
        {
            string header = hit.Mapping.Template.Trim();
            int start = hit.Start, end = hit.End;
            var gene = new ResFinderGene(file.Database, header, header.Split('_')[0], hit.Identity, hit.Coverage,
                end - start, hit.Mapping.TemplateLength)
            {
                Finder = finder,
                ReferenceStart = start + 1,
                ReferenceEnd = end + 1,
                Depth = hit.Depth,
            };
            return new ResFinderHit(gene, hit.Excluded ? "!" + hit.Key : hit.Key)
            {
                Subject = hit.Subject,
                Homology = hit.Mapping.AlignmentMarkers[start..end],
                Query = hit.Query,
                AlignedSubject = hit.Mapping.AlignedTemplate,
                AlignedHomology = hit.Mapping.AlignmentMarkers,
                AlignedQuery = hit.Mapping.AlignedQuery,
            };
        }).ToList();
    }

    private static ResFinderRunResult AssembleResFinder(
        ResFinderDatabase database, ResFinderRunOptions options, PointFinderDatabase? pointDatabase, bool reads,
        Func<string, ResFinderGeneFile, List<ResFinderHit>> search, Func<PointFinderOptions, PointFinderResult> findPoints)
    {
        string? species = ResFinderSpeciesName(options.Species);
        var searches = new List<ResFinderSearch>();

        ResFinderSearch Run(string finder, List<(string Database, string Profile, List<(string Header, string Sequence)> Genes)> files)
        {
            var databases = files.Select(f => (f.Database, f.Profile,
                Hits: search(finder, new ResFinderGeneFile(f.Database, f.Profile, f.Genes)))).ToList();
            // KMA: a hit excluded in one database is excluded in all of them (results["excluded"] is keyed by hit).
            var excluded = databases.SelectMany(d => d.Hits).Where(h => h.Key.StartsWith('!'))
                .Select(h => h.Key[1..]).ToHashSet(StringComparer.Ordinal);
            return new ResFinderSearch(finder, databases
                .Select(d => (d.Database, d.Profile,
                    d.Hits.Where(h => !h.Key.StartsWith('!') && (!reads || !excluded.Contains(h.Key))).ToList()))
                .ToList());
        }

        if (options.Acquired)
            searches.Add(Run(ResFinderDb, database.Acquired));
        if (database.HasDisinfectants)
            searches.Add(Run(DisinFinderDb, database.Disinfectant));

        PointFinderResult? point = null;
        if (pointDatabase is not null && species != "other")
        {
            var pointOptions = options.PointFinder ?? new PointFinderOptions();
            if (pointOptions.Species.Length == 0 && species is not null)
                pointOptions = pointOptions with { Species = species.Replace(' ', '_') };
            point = findPoints(pointOptions);
        }

        var files = searches.ToDictionary(s => s.Finder, s => ResFinderResultText(
            s, s.Finder == ResFinderDb ? database.GenePhenotypes : database.DisinfectantPhenotypes));

        return ResFinderPhenotypes(database, options, species, pointDatabase, point, searches, reads,
            files.GetValueOrDefault(ResFinderDb), files.GetValueOrDefault(DisinFinderDb));
    }

    // standardize_results, Isolate.load_finder_results / calc_res_profile, load_res_profile and the phenotype tables.
    private static ResFinderRunResult ResFinderPhenotypes(
        ResFinderDatabase database, ResFinderRunOptions options, string? species, PointFinderDatabase? pointDatabase,
        PointFinderResult? point, List<ResFinderSearch> searches, bool reads, ResFinderTextFiles? acquiredFiles,
        ResFinderTextFiles? disinfectantFiles)
    {
        var databaseKeys = new Dictionary<string, string>(StringComparer.Ordinal);
        var databases = new JsonObject();
        void AddDatabase(string name)
        {
            string key = $"{name}-{options.DatabaseVersion}";
            databaseKeys[name] = key;
            databases[key] = new JsonObject
            {
                ["type"] = "database", ["key"] = key, ["database_name"] = name,
                ["database_version"] = options.DatabaseVersion, ["database_commit"] = "unknown",
            };
        }

        if (options.Acquired)
            AddDatabase(ResFinderDb);
        if (point is not null)
            AddDatabase(PointFinderDb);
        if (database.HasDisinfectants)
            AddDatabase(DisinFinderDb);

        var regions = new OrderedDictionary<string, JsonObject>(StringComparer.Ordinal);
        var regionPlaces = new Dictionary<string, (string?, int, int)>(StringComparer.Ordinal);
        var genes = new List<ResFinderGene>();
        var geneFeatures = new OrderedDictionary<string, ResFinderFeature>(StringComparer.Ordinal);

        foreach (var found in searches)
        {
            foreach (var hit in found.Databases.SelectMany(d => d.Hits))
            {
                var gene = hit.Gene;
                genes.Add(gene);
                string refId = PointFinderPhenotypeTable.RenamePromoter(gene.ReferenceId);
                var parts = refId.Split('_');
                if (parts.Length < 2)
                    throw new InvalidOperationException($"Gene header '{refId}' is not <gene>_<variant>_<accession>.");
                string accession = string.Join('_', parts.Skip(2));
                string key = $"{parts[0]};;{parts[1]};;{accession}";
                if (regions.TryGetValue(key, out var existing))
                {
                    if (gene.ContigId is null || regionPlaces[key] == (gene.ContigId, gene.QueryStart, gene.QueryEnd))
                    {
                        ((JsonArray)existing["ref_database"]!).Add((JsonNode)JsonValue.Create(databaseKeys[found.Finder]));
                        continue;
                    }

                    key = UniqueKey(key, regions.ContainsKey);
                }

                var region = ResFinderRegionJson(key, refId, databaseKeys[found.Finder], gene.PercentIdentity,
                    gene.Coverage, gene.AlignmentLength, gene.ReferenceLength, gene.ReferenceStart, gene.ReferenceEnd,
                    gene.ContigId, gene.QueryStart, gene.QueryEnd, gene.Depth);
                if (options.OutputAlignments)
                {
                    region["query_string"] = hit.AlignedQuery;
                    region["alignment_string"] = hit.AlignedHomology;
                    region["ref_string"] = hit.AlignedSubject;
                }

                regions[key] = region;
                regionPlaces[key] = (gene.ContigId, gene.QueryStart, gene.QueryEnd);

                // The isolate holds one feature per gene: its first region.
                string id = $"{parts[0]}_{accession}";
                if (!geneFeatures.ContainsKey(id))
                {
                    if (!database.Phenotypes.ContainsKey(id))
                        throw new InvalidOperationException($"Phenotype not found for sequence region: {refId}.");
                    geneFeatures[id] = new ResFinderFeature
                    {
                        Id = id,
                        RefId = database.IdWithVariant[id],
                        SeqRegion = gene.ContigId,
                        HitName = parts[0],
                        MatchCategory = MatchCategory(gene),
                    };
                }
            }
        }

        var variations = new OrderedDictionary<string, JsonObject>(StringComparer.Ordinal);
        if (point is not null)
        {
            var pointKeys = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var r in point.Regions)
            {
                string key = regions.ContainsKey(r.Key) ? UniqueKey(r.Key, regions.ContainsKey) : r.Key;
                pointKeys[r.Key] = key;
                regions[key] = ResFinderRegionJson(key, r.ReferenceId, databaseKeys[PointFinderDb], r.PercentIdentity,
                    r.Coverage, r.AlignmentLength, r.ReferenceLength, r.ReferenceStart, r.ReferenceEnd,
                    reads ? null : r.ContigId, r.QueryStart, r.QueryEnd, r.Depth);
            }

            foreach (var v in point.Variants)
            {
                int last = v.ReferenceId.LastIndexOf('_');
                int previous = v.ReferenceId.LastIndexOf('_', last - 1);
                string key = $"{v.ReferenceId[..previous]};;{v.ReferenceId[(previous + 1)..last]};;{v.ReferenceId[(last + 1)..]}";
                if (variations.ContainsKey(key))
                    key = UniqueKey(key, variations.ContainsKey);
                var entry = new JsonObject
                {
                    ["type"] = "seq_variation", ["key"] = key, ["ref_id"] = v.ReferenceId, ["seq_var"] = v.Name,
                    ["ref_codon"] = v.ReferenceCodon, ["var_codon"] = v.VariantCodon,
                    ["nuc_change"] = v.NucleotideChange, ["ref_start_pos"] = v.ReferenceStart,
                    ["ref_end_pos"] = v.ReferenceEnd, ["substitution"] = v.Type == "sub",
                    ["insertion"] = v.Type == "ins", ["deletion"] = v.Type == "del",
                    ["ref_database"] = databaseKeys[PointFinderDb], ["pmids"] = new JsonArray(),
                    ["notes"] = new JsonArray(), ["seq_regions"] = JsonStrings(v.RegionKeys.Select(k => pointKeys[k])),
                    ["phenotypes"] = new JsonArray(),
                };
                if (v.ReferenceCodon.Length == 3)
                    entry["codon_change"] = $"{v.ReferenceCodon}>{v.VariantCodon}";
                if (v.ReferenceAa is not null)
                    (entry["ref_aa"], entry["var_aa"]) = (v.ReferenceAa, v.VariantAa);
                variations[key] = entry;
            }
        }

        // PhenoDB: the gene tables, then the point table (antibiotics of antibiotic_classes.txt only).
        var classAntibiotics = new OrderedDictionary<string, List<string>>(StringComparer.Ordinal);
        foreach (var (antibioticClass, members) in database.ClassAntibiotics)
            classAntibiotics[antibioticClass] = [.. members];
        if (point is not null)
        {
            foreach (var name in pointDatabase!.Phenotypes.Antibiotics.Keys)
            {
                if (!database.AntibioticClasses.TryGetValue(name, out var ofClass))
                    continue;
                foreach (var antibioticClass in ofClass)
                {
                    if (!classAntibiotics.TryGetValue(antibioticClass, out var members))
                        classAntibiotics[antibioticClass] = members = new();
                    if (!members.Contains(name))
                        members.Add(name);
                }
            }
        }

        IReadOnlyList<ResFinderPhenotypeRow>? Rows(string id)
        {
            if (database.Phenotypes.TryGetValue(id, out var geneRows))
                return geneRows;
            return point is null ? null : pointDatabase!.Phenotypes.Find(id)?
                .Select(r => r with { Antibiotics = r.Antibiotics.Where(database.AntibioticClasses.ContainsKey).ToList() })
                .ToList();
        }

        var features = geneFeatures.Values.Concat(point?.Features ?? []).ToList();
        var profile = ResFinderProfile.Build(features, Rows, (options.PointFinder?.CorrectReferenceDefects).GetValueOrDefault());

        HashSet<string>? panel = null;
        var panels = database.Panels is null ? null : ParseResFinderPanels(database.Panels);
        if (species is not null && panels is not null && panels.TryGetValue(species, out var panelMembers))
            panel = new HashSet<string>(panelMembers, StringComparer.Ordinal);

        var abbreviations = ResFinderAbbreviations.Split('\n').Select(l => l.Trim().Split('|'))
            .ToDictionary(c => c[0], c => c[1], StringComparer.Ordinal);
        var phenotypes = new OrderedDictionary<string, ResFinderPhenotype>(StringComparer.Ordinal);
        var phenotypeJson = new JsonObject();
        var summary = new List<string>();
        var table = new StringBuilder(PhenotypeTableHeader(options.SampleName));

        foreach (var (antibioticClass, members) in classAntibiotics)
        {
            foreach (var name in members)
            {
                profile.Resistance.TryGetValue(name, out var evidence);
                var entries = evidence?.Entries.Values.SelectMany(e => e).ToList() ?? [];
                int match = entries.Select(e => e.IsGroup || e.Features[0].IsMutation ? 3 : e.Features[0].MatchCategory)
                    .DefaultIfEmpty(0).Max();
                var geneNames = entries.Where(e => !e.IsGroup && !e.Features[0].IsMutation)
                    .Select(e => e.Features[0]).DistinctBy(f => f.Id)
                    .Select(f => $"{f.HitName} ({f.Id})").ToList();
                table.Append(name).Append('\t').Append(antibioticClass)
                    .Append(evidence is null
                        ? "\tNo resistance\t0\t"
                        : $"\tResistant\t{match.ToString(CultureInfo.InvariantCulture)}\t{string.Join(", ", geneNames)}")
                    .Append('\n');

                if (phenotypes.ContainsKey(name))
                    continue;

                var classes = database.AntibioticClasses.GetValueOrDefault(name) ?? [antibioticClass];
                bool relevant = panel is null || panel.Contains(name);
                phenotypes[name] = new ResFinderPhenotype(name, classes, evidence is not null, match, relevant, geneNames,
                    entries.SelectMany(e => e.Features).Where(f => f.IsMutation).Select(f => f.Variant)
                        .Distinct(StringComparer.Ordinal).ToList());

                var phenotype = new JsonObject
                {
                    ["type"] = "phenotype", ["category"] = "amr", ["key"] = name, ["amr_classes"] = JsonStrings(classes),
                    ["amr_resistance"] = name, ["amr_resistant"] = evidence is not null,
                    ["amr_species_relevant"] = relevant, ["grade"] = 0, ["seq_regions"] = new JsonArray(),
                    ["seq_variations"] = new JsonArray(), ["ref_database"] = new JsonArray(),
                };
                foreach (var feature in entries.SelectMany(e => e.Features))
                    AddFeatureToPhenotype(phenotype, name, feature, Rows(feature.Id)![0], regions, variations, databaseKeys);
                phenotypeJson[name] = phenotype;

                if (evidence is not null && relevant)
                {
                    string capitalized = name.Length == 0 ? name : char.ToUpperInvariant(name[0]) + name[1..].ToLowerInvariant();
                    summary.Add(abbreviations.GetValueOrDefault(capitalized) ?? name);
                }
            }
        }

        AppendProfileWarnings(table, profile);
        string phenotypeTable = table.ToString();
        string resultSummary = string.Join("_", summary);

        var json = new JsonObject
        {
            ["type"] = "software_result",
            ["software_name"] = ResFinderDb,
            ["software_version"] = ResFinderVersion,
            ["software_commit"] = "unknown",
            ["run_date"] = (options.RunDate ?? DateOnly.FromDateTime(DateTime.UtcNow)).ToString("yyyy-MM-dd", CultureInfo.InvariantCulture),
            ["key"] = $"{ResFinderDb}-{ResFinderVersion}",
            ["databases"] = databases,
            ["seq_regions"] = new JsonObject(regions.Select(r => KeyValuePair.Create(r.Key, (JsonNode?)r.Value))),
            ["seq_variations"] = new JsonObject(variations.Select(v => KeyValuePair.Create(v.Key, (JsonNode?)v.Value))),
            ["phenotypes"] = phenotypeJson,
            ["software_executions"] = ResFinderExecutionJson(options, species, point is not null, database, reads),
            ["aln_hits"] = new JsonObject(),
            ["result_summary"] = resultSummary,
        };
        if (species is not null)
            json["provided_species"] = species;

        return new ResFinderRunResult(genes, point, phenotypes.Values.ToList(), resultSummary, json.ToJsonString(),
            phenotypeTable, SpeciesPanelTable(phenotypeTable, panels, species), acquiredFiles, disinfectantFiles);
    }

    // DBHit.match_category.
    private static int MatchCategory(ResFinderGene gene)
    {
        if (gene.AlignmentLength != gene.ReferenceLength)
            return 1;
        return gene.PercentIdentity < 100.0 ? 2 : 3;
    }

    // GeneResult.calc_gene_grade.
    private static int GeneGrade(double coverage, double identity)
    {
        if (coverage != 100.0)
            return 1;
        return identity == 100.0 ? 3 : 2;
    }

    private static string UniqueKey(string key, Func<string, bool> used)
    {
        int copy = 2;
        while (used($"{key};;{copy.ToString(CultureInfo.InvariantCulture)}"))
            copy++;
        return $"{key};;{copy.ToString(CultureInfo.InvariantCulture)}";
    }

    private static JsonArray JsonStrings(IEnumerable<string> values)
        => new(values.Select(v => (JsonNode?)JsonValue.Create(v)).ToArray());

    // GeneResult.
    private static JsonObject ResFinderRegionJson(
        string key, string refId, string databaseKey, double identity, double coverage, int alignmentLength,
        int referenceLength, int referenceStart, int referenceEnd, string? contig, int queryStart, int queryEnd,
        double? depth)
    {
        var parts = refId.Split('_');
        var region = new JsonObject
        {
            ["type"] = "seq_region", ["gene"] = true, ["key"] = key, ["ref_id"] = refId, ["name"] = parts[0],
            ["ref_database"] = JsonStrings([databaseKey]), ["identity"] = identity,
            ["alignment_length"] = alignmentLength, ["ref_seq_length"] = referenceLength,
            ["ref_start_pos"] = referenceStart, ["ref_end_pos"] = referenceEnd, ["coverage"] = coverage,
            ["grade"] = GeneGrade(coverage, identity),
            ["pmids"] = new JsonArray(), ["notes"] = new JsonArray(), ["phenotypes"] = new JsonArray(),
        };
        if (parts.Length > 1)
            region["ref_acc"] = string.Join('_', parts.Skip(2));
        if (contig is not null)
        {
            region["query_id"] = contig;
            region["query_start_pos"] = queryStart;
            region["query_end_pos"] = queryEnd;
        }

        if (depth is { } d)
            region["depth"] = d;
        return region;
    }

    // PhenotypeResult.add_feature.
    private static void AddFeatureToPhenotype(
        JsonObject phenotype, string antibiotic, ResFinderFeature feature, ResFinderPhenotypeRow row,
        OrderedDictionary<string, JsonObject> regions, OrderedDictionary<string, JsonObject> variations,
        Dictionary<string, string> databaseKeys)
    {
        string type = feature.IsMutation ? "seq_variations" : "seq_regions";
        var collection = feature.IsMutation ? variations : regions;
        var matching = collection.Where(e => (string)e.Value["ref_id"]! == feature.RefId).ToList();
        if (matching.Count == 0)
            throw new InvalidOperationException($"No result entry for the feature '{feature.RefId}' (ResFinder stops too).");

        var keys = (JsonArray)phenotype[type]!;
        foreach (var (key, entry) in matching)
        {
            AddOnceJson(keys, key);
            AddOnceJson((JsonArray)entry["phenotypes"]!, antibiotic);
            int grade = entry.TryGetPropertyValue("grade", out var g) ? (int)g! : 3;
            if (grade > (int)phenotype["grade"]!)
                phenotype["grade"] = grade;
        }

        // PubMed ids and notes go to the last matching entry only.
        var last = matching[^1].Value;
        foreach (var pmid in row.Pmids)
            AddOnceJson((JsonArray)last["pmids"]!, pmid);
        AddOnceJson((JsonArray)last["notes"]!, row.Notes);
        phenotype["ref_database"] = JsonStrings([databaseKeys[row.Database]]);
    }

    private static void AddOnceJson(JsonArray array, string value)
    {
        if (array.All(v => (string)v! != value))
            array.Add((JsonNode)JsonValue.Create(value));
    }

    private static JsonObject ResFinderExecutionJson(
        ResFinderRunOptions options, string? species, bool point, ResFinderDatabase database, bool reads)
    {
        var pointOptions = options.PointFinder ?? new PointFinderOptions();
        var parameters = new JsonObject
        {
            ["acquired"] = options.Acquired, ["point"] = point, ["disinf"] = database.HasDisinfectants,
            ["species"] = species, ["sample_name"] = options.SampleName, ["method"] = reads ? "kma" : "blast",
            ["rf_gene_id"] = options.IdentityThreshold, ["rf_gene_cov"] = options.CoverageThreshold,
            ["rf_overlap"] = options.AllowedOverlap, ["output_aln"] = options.OutputAlignments,
        };
        if (point)
        {
            parameters["pf_gene_id"] = pointOptions.IdentityThreshold;
            parameters["pf_gene_cov"] = pointOptions.CoverageThreshold;
            parameters["unknown_mut"] = pointOptions.IncludeUnknownMutations;
            parameters["ignore_indels"] = pointOptions.IgnoreIndels;
            parameters["ignore_stop_codons"] = pointOptions.IgnoreStopCodons;
        }

        // key = SHA-1 of the command line, which is empty here.
        const string key = "da39a3ee5e6b4b0d3255bfef95601890afd80709";
        return new JsonObject
        {
            [key] = new JsonObject
            {
                ["type"] = "software_exec", ["key"] = key, ["command"] = string.Empty, ["parameters"] = parameters,
            },
        };
    }

    private const string PhenotypeCaution =
        "# \n" +
        "# The phenotype 'No resistance' should be interpreted with\n" +
        "# caution, as it only means that nothing in the used\n" +
        "# database indicate resistance, but resistance could exist\n" +
        "# from 'unknown' or not yet implemented sources.\n" +
        "# \n" +
        "# The 'Match' column stores one of the integers 0, 1, 2, 3.\n" +
        "#      0: No match found\n";

    private const string PhenotypeColumns =
        "# If several hits causing the same resistance are found,\n" +
        "# the highest number will be stored in the 'Match' column.\n" +
        "\n" +
        "# Antimicrobial\tClass\tWGS-predicted phenotype\tMatch\tGenetic background\n";

    private static string PhenotypeTableHeader(string sample)
        => "# ResFinder phenotype results.\n# Sample: " + sample + "\n" + PhenotypeCaution +
           "#      1: Match < 100% ID AND match length < ref length\n" +
           "#      2: Match = 100% ID AND match length < ref length\n" +
           "#      3: Match = 100% ID AND match length = ref length\n" + PhenotypeColumns;

    private static void AppendProfileWarnings(StringBuilder table, ResFinderProfile profile)
    {
        void Feature(ResFinderFeature f)
            => table.Append(f.Id).Append('\t').Append(f.SeqRegion ?? "None").Append('\t')
                .Append(f.IsMutation ? "\t" : $"{ResFinderDb}\t{f.HitName}");

        if (profile.Missing.Count > 0)
        {
            table.Append("\n# WARNING: Missing features from phenotype database:\n# Feature_ID\tRegion\tDatabase\tHit\n");
            foreach (var feature in profile.Missing)
            {
                Feature(feature);
                table.Append('\n');
            }
        }

        if (profile.Unknown.Count > 0)
        {
            table.Append("\n# WARNING: Features with unknown phenotype \n# Feature_ID\tRegion\tDatabase\tHit\tClass\n");
            foreach (var feature in profile.Unknown)
            {
                Feature(feature);
                table.Append("\t\n");
            }
        }
    }

    // ResSumTable: the rows of the species' panel out of pheno_table.txt.
    private static string? SpeciesPanelTable(string phenotypeTable, Dictionary<string, List<string>>? panels, string? species)
    {
        if (species is null || panels is null || !panels.TryGetValue(species, out var members))
            return null;

        var rows = new Dictionary<string, string>(StringComparer.Ordinal);
        var missing = new List<string>();
        bool warnings = false;
        string sample = string.Empty;
        foreach (var line in phenotypeTable.Split('\n'))
        {
            if (line.StartsWith('#'))
            {
                if (warnings)
                    missing.Add(line);
                if (line.StartsWith("# Sample: ", StringComparison.Ordinal))
                {
                    sample = line[10..].Trim();
                }
                else if (line.StartsWith("# WARNING", StringComparison.Ordinal))
                {
                    warnings = true;
                    missing.Add(line);
                }

                continue;
            }

            if (line.Length == 0)
                continue;
            if (warnings)
                missing.Add(line);
            else
                rows[line.Split('\t')[0]] = line;
        }

        var output = new StringBuilder("# ResFinder phenotype results for " + species + ".\n# Sample: " + sample + "\n")
            .Append(PhenotypeCaution)
            .Append("#      1: Match < 100% ID AND match length < ref length\n")
            .Append("#      2: Match < 100% ID AND match length = ref length\n")
            .Append("#      3: Match = 100% ID AND match length = ref length\n")
            .Append(PhenotypeColumns);
        foreach (var name in members.Distinct(StringComparer.Ordinal))
            output.Append(rows.GetValueOrDefault(name) ?? name + "\tNA\tNA\tNA\tNot in database").Append('\n');
        if (missing.Count > 0)
            output.Append('\n').AppendJoin('\n', missing);
        return output.ToString();
    }
}
