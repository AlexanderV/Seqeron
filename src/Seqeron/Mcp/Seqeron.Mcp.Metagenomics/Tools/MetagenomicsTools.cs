using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Genomics.Phylogenetics;

namespace Seqeron.Mcp.Metagenomics.Tools;

/// <summary>
/// MCP tools for metagenomics analysis operations.
/// </summary>
[McpServerToolType]
public partial class MetagenomicsTools
{
    // Utility holder for static MCP tools; never instantiated (S1118).
    private MetagenomicsTools() { }

    #region MetagenomicsAnalyzer

    /// <summary>
    /// Classify metagenomic reads with the Kraken k-mer / LCA algorithm: collect each read's
    /// canonical k-mer hits, build the classification tree over the hit taxa weighted by k-mer
    /// count, and assign the leaf of the maximum-scoring root-to-leaf path (LCA-of-leaves on ties).
    /// Reads with no hits are assigned the root / unclassified taxon (Wood &amp; Salzberg 2014).
    /// </summary>
    [McpServerTool(Name = "classify_reads", Title = "Metagenomics — Classify Reads", ReadOnly = true)]
    [Description("Classify metagenomic reads with the Kraken k-mer/LCA algorithm against a canonical-k-mer→taxon-id database and a taxonomy tree. Returns the assigned taxon, RTL score, lineage and C/Q confidence per read.")]
    public static ClassifyReadsResult ClassifyReads(
        [Description("Reads to classify (id + nucleotide sequence).")] IReadOnlyList<ReadInput> reads,
        [Description("Flattened canonical-k-mer→taxon-id database. Keys must be canonical k-mers (lex-min of forward / reverse complement); values are taxon ids in the taxonomy tree.")] IReadOnlyList<KmerDatabaseEntry> kmerDatabase,
        [Description("Taxonomy tree nodes (id, name, rank, parent id); the root is self-parented.")] IReadOnlyList<TaxonNodeInput> taxonomy,
        [Description("k-mer length (default 31 per Kraken; 35 per Kraken 2 when minimizerLength is given).")] int? k = null,
        [Description("Confidence threshold in [0, 1] (Kraken 2 --confidence): the label moves up the tree until its clade holds ceil(threshold * non-ambiguous k-mers), else the read is unclassified. Default 0.")]
        double confidenceThreshold = 0,
        [Description("Paired-end reads: true when every read carries its second mate in mate2; both mates are classified as one fragment (no k-mer spans the junction). Default false.")]
        bool paired = false,
        [Description("Kraken 2 minimizer mode: minimizer length l (kraken2 default 31). The database entries are then minimizers, as built by build_kmer_database with the same k, minimizerLength and seed. Omit for exact canonical k-mers.")]
        int? minimizerLength = null,
        [Description("Minimizer mode: masked positions of the spaced seed (kraken2 --minimizer-spaces, default 7, at most minimizerLength/4).")]
        int minimizerSpaces = 7,
        [Description("Minimizer mode: explicit seed template of minimizerLength characters 1 (compared) / 0 (ignored), instead of minimizerSpaces.")]
        string? spacedSeedTemplate = null,
        [Description("Minimizer mode: kraken2 --minimum-hit-groups (default 2).")]
        int minimumHitGroups = 2)
    {
        CheckMinimizerParameters(minimizerLength, minimizerSpaces, spacedSeedTemplate);
        RejectUnused(minimizerLength is null && minimumHitGroups != 2, nameof(minimumHitGroups), "needs minimizerLength");

        if (minimizerLength is int l)
            return new ClassifyReadsResult(ClassifyWithMinimizers(reads, kmerDatabase, ToTaxonomyTree(taxonomy),
                MinimizerOptions(k, l, minimizerSpaces, spacedSeedTemplate), confidenceThreshold, paired, minimumHitGroups));

        var dict = ExactKmerDatabase(kmerDatabase, k ?? 31);
        var tree = ToTaxonomyTree(taxonomy);
        CheckMates(reads, paired);
        var classifications = (paired
            ? MetagenomicsAnalyzer.ClassifyReadPairs(
                reads.Select(r => (r.Id, r.Sequence, r.Mate2!)), dict, tree, k ?? 31, confidenceThreshold)
            : MetagenomicsAnalyzer.ClassifyReads(
                reads.Select(r => (r.Id, r.Sequence)), dict, tree, k ?? 31, confidenceThreshold)).ToList();
        return new ClassifyReadsResult(classifications);
    }

    private static void CheckMinimizerParameters(int? minimizerLength, int minimizerSpaces, string? spacedSeedTemplate)
    {
        RejectUnused(minimizerLength is null && minimizerSpaces != 7, nameof(minimizerSpaces), "needs minimizerLength");
        RejectUnused(minimizerLength is null && spacedSeedTemplate is not null, nameof(spacedSeedTemplate), "needs minimizerLength");
        RejectUnused(spacedSeedTemplate is not null && minimizerSpaces != 7, nameof(minimizerSpaces), "cannot be given with spacedSeedTemplate");
    }

    private static void CheckMates(IReadOnlyList<ReadInput> reads, bool paired)
    {
        if (reads.Any(r => (r.Mate2 is null) == paired))
            throw new ArgumentException("Every read must carry mate2 when paired is true, and none when it is false.", nameof(reads));
    }

    private static MetagenomicsAnalyzer.KrakenMinimizerOptions MinimizerOptions(
        int? k, int minimizerLength, int minimizerSpaces, string? spacedSeedTemplate) => new()
        {
            K = k ?? 35,
            L = minimizerLength,
            MinimizerSpaces = minimizerSpaces,
            SpacedSeedTemplate = spacedSeedTemplate,
        };

    private static List<MetagenomicsAnalyzer.TaxonomicClassification> ClassifyWithMinimizers(
        IReadOnlyList<ReadInput> reads,
        IReadOnlyList<KmerDatabaseEntry> entries,
        TaxonomyTree taxonomy,
        MetagenomicsAnalyzer.KrakenMinimizerOptions options,
        double confidenceThreshold,
        bool paired,
        int minimumHitGroups)
    {
        CheckMates(reads, paired);
        var database = MinimizerDatabase(entries, options);
        return (paired
            ? MetagenomicsAnalyzer.ClassifyReadPairs(reads.Select(r => (r.Id, r.Sequence, r.Mate2!)),
                database, taxonomy, confidenceThreshold, minimumHitGroups)
            : MetagenomicsAnalyzer.ClassifyReads(reads.Select(r => (r.Id, r.Sequence)),
                database, taxonomy, confidenceThreshold, minimumHitGroups)).ToList();
    }

    // A database whose keys have another length matches nothing: reject it instead of reporting no hit.
    private static void CheckKeyLength(IReadOnlyList<KmerDatabaseEntry> entries, int length, string parameter)
    {
        foreach (var entry in entries)
        {
            if (entry.Kmer?.Length != length)
                throw new ArgumentException(
                    $"Database key '{entry.Kmer}' does not have the {parameter} of {length} bases (kmerDatabase: a minimizer database needs minimizerLength; give the values it was built with).",
                    nameof(entries));
        }
    }

    private static Dictionary<string, int> ExactKmerDatabase(IReadOnlyList<KmerDatabaseEntry> entries, int k)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(k);
        CheckKeyLength(entries, k, "k");
        var database = new Dictionary<string, int>(entries.Count);
        foreach (var entry in entries)
            database[entry.Kmer] = entry.TaxonId;
        return database;
    }

    private static MetagenomicsAnalyzer.KrakenMinimizerDatabase MinimizerDatabase(
        IReadOnlyList<KmerDatabaseEntry> entries, MetagenomicsAnalyzer.KrakenMinimizerOptions options)
    {
        if (options.L is > 0 and <= 31) // other values are rejected by the database itself
            CheckKeyLength(entries, options.L, "minimizerLength");
        return new MetagenomicsAnalyzer.KrakenMinimizerDatabase(options, entries.ToDictionary(
            e => MetagenomicsAnalyzer.KrakenMinimizerDatabase.EncodeLmer(e.Kmer), e => e.TaxonId));
    }

    /// <summary>
    /// Build a Kraken canonical-k-mer→taxon-id database from labeled reference sequences:
    /// each shared k-mer is mapped to the lowest common ancestor of its owning taxa.
    /// </summary>
    [McpServerTool(Name = "build_kmer_database", Title = "Metagenomics — Build K-mer Database", ReadOnly = true)]
    [Description("Build a Kraken canonical-k-mer→taxon-id database from labeled reference sequences. Skips ambiguous nucleotides; a k-mer shared by several taxa maps to their lowest common ancestor in the taxonomy tree.")]
    public static BuildKmerDatabaseResult BuildKmerDatabase(
        [Description("Reference sequences (taxon id + nucleotide sequence).")] IReadOnlyList<ReferenceGenomeInput> referenceGenomes,
        [Description("Taxonomy tree nodes (id, name, rank, parent id); the root is self-parented.")] IReadOnlyList<TaxonNodeInput> taxonomy,
        [Description("k-mer length (default 31; 35 when minimizerLength is given).")] int? k = null,
        [Description("Kraken 2 minimizer mode: minimizer length l (kraken2 default 31). Entries are then minimizers written as l-mers (masked seed positions read as A). Omit for exact canonical k-mers.")]
        int? minimizerLength = null,
        [Description("Minimizer mode: masked positions of the spaced seed (kraken2 --minimizer-spaces, default 7, at most minimizerLength/4).")]
        int minimizerSpaces = 7,
        [Description("Minimizer mode: explicit seed template of minimizerLength characters 1 (compared) / 0 (ignored), instead of minimizerSpaces.")]
        string? spacedSeedTemplate = null)
    {
        CheckMinimizerParameters(minimizerLength, minimizerSpaces, spacedSeedTemplate);
        var tree = ToTaxonomyTree(taxonomy);
        var inputs = referenceGenomes.Select(g => (g.TaxonId, g.Sequence));
        if (minimizerLength is int l)
        {
            var minimizers = MetagenomicsAnalyzer.BuildKmerDatabase(
                inputs, tree, MinimizerOptions(k, l, minimizerSpaces, spacedSeedTemplate));
            var minimizerEntries = minimizers.Minimizers.Select(kv => new KmerDatabaseEntry(
                MetagenomicsAnalyzer.KrakenMinimizerDatabase.DecodeLmer(kv.Key, l), kv.Value)).ToList();
            return new BuildKmerDatabaseResult(minimizerEntries, minimizerEntries.Count);
        }

        var dict = MetagenomicsAnalyzer.BuildKmerDatabase(inputs, tree, k ?? 31);
        var entries = dict.Select(kv => new KmerDatabaseEntry(kv.Key, kv.Value)).ToList();
        return new BuildKmerDatabaseResult(entries, entries.Count);
    }

    /// <summary>
    /// Aggregate per-read classifications into a sample-level taxonomic profile
    /// (per-rank abundances, per-taxon clade counts and Shannon / Simpson diversity at species level).
    /// </summary>
    [McpServerTool(Name = "taxonomic_profile", Title = "Metagenomics — Taxonomic Profile", ReadOnly = true)]
    [Description("Aggregate per-read classifications into abundances at kingdom, phylum, class, order, family, genus and species level, per-taxon clade counts keyed by full lineage (MetaPhlAn-style, homonyms kept apart) plus Shannon/Simpson diversity (computed at species level). With taxonomy, clades are also keyed by taxon id, as in Kraken/Bracken reports.")]
    public static TaxonomicProfileResult TaxonomicProfile(
        [Description("Per-read classifications produced by classify_reads.")]
        IReadOnlyList<MetagenomicsAnalyzer.TaxonomicClassification> classifications,
        [Description("Optional taxonomy tree the reads were classified against; gives each clade its taxon id.")]
        IReadOnlyList<TaxonNodeInput>? taxonomy = null)
    {
        var profile = taxonomy is null
            ? MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications)
            : MetagenomicsAnalyzer.GenerateTaxonomicProfile(classifications, ToTaxonomyTree(taxonomy));
        return new TaxonomicProfileResult(
            KingdomAbundance: ToAbundanceList(profile.KingdomAbundance),
            PhylumAbundance: ToAbundanceList(profile.PhylumAbundance),
            GenusAbundance: ToAbundanceList(profile.GenusAbundance),
            SpeciesAbundance: ToAbundanceList(profile.SpeciesAbundance),
            ShannonDiversity: profile.ShannonDiversity,
            SimpsonDiversity: profile.SimpsonDiversity,
            TotalReads: profile.TotalReads,
            ClassifiedReads: profile.ClassifiedReads,
            ClassAbundance: ToAbundanceList(profile.ClassAbundance),
            OrderAbundance: ToAbundanceList(profile.OrderAbundance),
            FamilyAbundance: ToAbundanceList(profile.FamilyAbundance),
            Clades: profile.Clades);
    }

    /// <summary>
    /// Compute alpha-diversity metrics (Shannon, Simpson, inverse Simpson, Chao1,
    /// observed species, Pielou's evenness) for a single sample.
    /// </summary>
    [McpServerTool(Name = "alpha_diversity", Title = "Metagenomics — Alpha Diversity", ReadOnly = true)]
    [Description("Compute Shannon, Simpson, inverse Simpson, Chao1 (Chao 1984), observed species, and Pielou's evenness for a sample's abundance vector.")]
    public static MetagenomicsAnalyzer.AlphaDiversity AlphaDiversity(
        [Description("Per-species abundances. For Chao1, integer count data is required; otherwise Chao1 falls back to S_obs.")]
        IReadOnlyList<AbundanceItem> abundances,
        [Description("Use the bias-corrected Chao1 (scikit-bio default) instead of the classic estimator. Default false.")]
        bool biasCorrectedChao1 = false)
    {
        var dict = ToAbundanceDict(abundances);
        return MetagenomicsAnalyzer.CalculateAlphaDiversity(dict, biasCorrectedChao1);
    }

    /// <summary>
    /// Compute beta-diversity metrics (Bray–Curtis, Jaccard and, with a tree, UniFrac) between two samples.
    /// </summary>
    [McpServerTool(Name = "beta_diversity", Title = "Metagenomics — Beta Diversity", ReadOnly = true)]
    [Description("Compute Bray–Curtis dissimilarity and Jaccard distance plus shared/unique species counts between two samples; with a rooted Newick tree (treeNewick) also unweighted, weighted and normalized weighted UniFrac (scikit-bio definitions). Values that are not defined are null: brayCurtis when both samples are empty, the UniFrac fields without a tree.")]
    public static BetaDiversityResult BetaDiversity(
        [Description("Name/identifier of sample 1.")] string sample1Name,
        [Description("Sample 1 abundance vector (non-negative; unique names).")] IReadOnlyList<AbundanceItem> sample1,
        [Description("Name/identifier of sample 2.")] string sample2Name,
        [Description("Sample 2 abundance vector (non-negative; unique names).")] IReadOnlyList<AbundanceItem> sample2,
        [Description("Optional rooted Newick tree with a branch length on every non-root node, whose tip names include every species of both samples; enables UniFrac.")]
        string? treeNewick = null)
    {
        var first = ToAbundanceDict(sample1);
        var second = ToAbundanceDict(sample2);
        var r = string.IsNullOrWhiteSpace(treeNewick)
            ? MetagenomicsAnalyzer.CalculateBetaDiversity(sample1Name, first, sample2Name, second)
            : MetagenomicsAnalyzer.CalculateBetaDiversity(sample1Name, first, sample2Name, second,
                PhylogeneticAnalyzer.ParseNewick(treeNewick));

        static double? Defined(double value) => double.IsNaN(value) ? null : value;
        return new BetaDiversityResult(
            r.Sample1, r.Sample2, Defined(r.BrayCurtis), r.JaccardDistance, Defined(r.UniFracDistance),
            r.SharedSpecies, r.UniqueToSample1, r.UniqueToSample2,
            Defined(r.WeightedUniFracDistance), Defined(r.NormalizedWeightedUniFracDistance));
    }

    // The depths of a contig; empty (no coverage row) when allowed.
    private static IReadOnlyList<double> ContigDepths(ContigInput contig, bool required)
    {
        if (contig.Depths is { } depths)
            return depths;
        if (contig.Coverage is { } coverage)
            return new[] { coverage };
        return required
            ? throw new ArgumentException($"Contig '{contig.ContigId}' has no coverage or depths.")
            : Array.Empty<double>();
    }

    /// <summary>
    /// Bin contigs into MAGs with MetaBAT 2 and list the contigs left out of every bin.
    /// </summary>
    [McpServerTool(Name = "bin_contigs", Title = "Metagenomics — Bin Contigs (MAG)", ReadOnly = true)]
    [Description("Cluster contigs into metagenome-assembled genomes. algorithm metabat2 (default) or concoct (CONCOCT 1.1.0: k-mer composition + coverage, PCA, variational Bayesian Gaussian mixture; returns NoCoverage contigs as unbinned) or maxbin2 (MaxBin 2.2.7: seed contigs from single-copy marker-gene hits given in markerDomtblout, EM on tetranucleotide distance and per-sample abundance, recursive re-binning; per-bin abundance and marker completeness in maxBinBins; instead of markerDomtblout, markerHmm and markerProteins run the hmmsearch step here). MetaBAT 2 (Kang 2019; metabat2 2.15) chooses the number of bins itself from tetranucleotide frequencies and per-sample depths. Depths come from depthFile (jgi_summarize_bam_contig_depths output) or from each contig's depths / coverage. Also returns the contigs in no bin (unbinned), shorter than 1000 bp (tooShort) and rejected for their depth (lowDepth). completeness and contamination are null: they need marker genes (estimate_bin_quality). With kmerDatabase and taxonomy, predictedTaxonomy is filled by the BAT weighted-LCA vote over the Kraken classifications of the bin's contigs (a database built with minimizerLength needs the same k, minimizerLength and seed here); otherwise it is empty.")]
    public static BinContigsResult BinContigs(
        [Description("Contigs with sequences. Without depthFile each contig needs coverage (one sample) or depths (mean depth per sample; [] = composition only), optionally depthVariances (per sample; omitted = variance equals mean).")] IReadOnlyList<ContigInput> contigs,
        [Description("Minimum total bin length to be reported, in bp (metabat2 -s, default 200000).")] long minBinSize = 200_000,
        [Description("Minimum contig length for binning, >= 1500 (metabat2 -m, default 2500); contigs of 1000 bp up to it can only be recruited.")] int minContig = 2500,
        [Description("Random seed (default 1).")] int seed = 1,
        [Description("Content of a depth file (metabat2 -a); replaces the depths of the contigs. Contigs without a line are left out.")] string? depthFile = null,
        [Description("depthFile has only contigName and mean depths, no length/total/variance columns (metabat2 --cvExt).")] bool depthFileMeanOnly = false,
        [Description("Optional canonical-k-mer→taxon-id database (build_kmer_database) for predictedTaxonomy; needs taxonomy.")] IReadOnlyList<KmerDatabaseEntry>? kmerDatabase = null,
        [Description("Taxonomy tree nodes of kmerDatabase (id, name, rank, parent id); the root is self-parented.")] IReadOnlyList<TaxonNodeInput>? taxonomy = null,
        [Description("k-mer length of kmerDatabase (default 31; 35 when minimizerLength is given).")] int? k = null,
        [Description("BAT f: a taxon needs more than this fraction of the bin's vote weight, [0, 1) (default 0.3).")] double taxonomySupport = MetagenomicsAnalyzer.DefaultBinTaxonomySupport,
        [Description("Binner: metabat2 (default), concoct or maxbin2.")] string algorithm = "metabat2",
        [Description("concoct only: its options (defaults are those of the concoct command). The seed parameter sets options.seed (a different non-default options.seed is rejected); minBinSize and minContig are rejected.")] MetagenomicsAnalyzer.ConcoctOptions? concoct = null,
        [Description("maxbin2 only, required: the table of hmmsearch --domtblout --cut_tc of MaxBin's marker.hmm (or -E 1e-3 of bacar_marker.hmm) against the proteins FragGeneScan predicts, named <contig>_<start>_<end>_<+|->.")] string? markerDomtblout = null,
        [Description("maxbin2 only: its options (defaults are those of run_MaxBin.pl; markerCount 40 for bacar_marker.hmm). minBinSize, minContig and seed are rejected.")] MetagenomicsAnalyzer.MaxBinOptions? maxbin = null,
        [Description("maxbin2 only, instead of markerDomtblout: content of MaxBin's marker.hmm (or bacar_marker.hmm), HMMER3 ASCII; with markerProteins.")] string? markerHmm = null,
        [Description("maxbin2 only, with markerHmm: proteins predicted on the contigs (FragGeneScan in MaxBin), geneId <contig>_<start>_<end>_<+|->.")] IReadOnlyList<ProteinInput>? markerProteins = null,
        [Description("markerHmm only: true (default) = hmmsearch --cut_tc (marker.hmm, 107 genes); false = -E 1e-3 (bacar_marker.hmm; set maxbin.markerCount 40).")] bool markerTrustedCutoffs = true,
        [Description("kmerDatabase is a Kraken 2 minimizer database (build_kmer_database with minimizerLength): the minimizer length l.")] int? minimizerLength = null,
        [Description("Minimizer database: masked positions of the spaced seed (default 7).")] int minimizerSpaces = 7,
        [Description("Minimizer database: explicit seed template of minimizerLength characters 1 / 0, instead of minimizerSpaces.")] string? spacedSeedTemplate = null,
        [Description("Minimizer database: kraken2 --minimum-hit-groups (default 2).")] int minimumHitGroups = 2)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        if (kmerDatabase is null != taxonomy is null)
            throw new ArgumentException("Supply kmerDatabase and taxonomy together.", nameof(kmerDatabase));
        ArgumentOutOfRangeException.ThrowIfNegative(seed);

        if (algorithm is not ("metabat2" or "concoct" or "maxbin2"))
            throw new ArgumentException($"Unknown algorithm '{algorithm}' (metabat2, concoct or maxbin2).", nameof(algorithm));
        if (concoct is not null && algorithm != "concoct")
            throw new ArgumentException("concoct options need algorithm concoct.", nameof(concoct));
        bool search = markerHmm is not null || markerProteins is not null;
        if ((maxbin is not null || markerDomtblout is not null || search) && algorithm != "maxbin2")
            throw new ArgumentException("maxbin options, markerDomtblout, markerHmm and markerProteins need algorithm maxbin2.", nameof(maxbin));
        if (search && (markerHmm is null || markerProteins is null))
            throw new ArgumentException("markerHmm and markerProteins go together.", nameof(markerHmm));
        if (algorithm == "maxbin2" && (markerDomtblout is null) != search)
            throw new ArgumentException("algorithm maxbin2 needs either markerDomtblout or markerHmm with markerProteins.", nameof(markerDomtblout));
        if (!markerTrustedCutoffs && !search)
            throw new ArgumentException("markerTrustedCutoffs needs markerHmm.", nameof(markerTrustedCutoffs));
        if (minimizerLength is null ? spacedSeedTemplate is not null : kmerDatabase is null)
            throw new ArgumentException("The minimizer parameters need minimizerLength and kmerDatabase.", nameof(minimizerLength));
        CheckMinimizerParameters(minimizerLength, minimizerSpaces, spacedSeedTemplate);
        RejectUnused(minimizerLength is null && minimumHitGroups != 2, nameof(minimumHitGroups), "needs minimizerLength");
        RejectUnused(kmerDatabase is null && k is not null, nameof(k), "needs kmerDatabase");
        RejectUnused(kmerDatabase is null && taxonomySupport != MetagenomicsAnalyzer.DefaultBinTaxonomySupport,
            nameof(taxonomySupport), "needs kmerDatabase");
        RejectUnused(depthFile is null && depthFileMeanOnly, nameof(depthFileMeanOnly), "needs depthFile");
        RejectUnused(algorithm != "metabat2" && minBinSize != 200_000, nameof(minBinSize), "applies to algorithm metabat2 only");
        RejectUnused(algorithm != "metabat2" && minContig != 2500, nameof(minContig), "applies to algorithm metabat2 only");
        RejectUnused(algorithm == "maxbin2" && seed != 1, nameof(seed), "is not used by algorithm maxbin2");
        RejectUnused(concoct is not null && concoct.Seed != 1 && concoct.Seed != seed, nameof(concoct),
            "seed contradicts the seed parameter, which sets the seed");
        RejectUnused(algorithm != "metabat2" && depthFile is null && contigs.Any(c => c.DepthVariances is not null),
            nameof(contigs), "depthVariances apply to algorithm metabat2 only");
        RejectUnused(depthFile is null && contigs.Any(c => c.Coverage is not null && c.Depths is not null),
            nameof(contigs), "must give either coverage or depths for a contig, not both");

        IEnumerable<MetagenomicsAnalyzer.MetaBatContig> records;
        if (depthFile is null)
        {
            records = contigs.Select(c => new MetagenomicsAnalyzer.MetaBatContig(
                c.ContigId,
                c.Sequence,
                ContigDepths(c, required: algorithm != "concoct"),
                c.DepthVariances));
        }
        else
        {
            using var reader = new StringReader(depthFile);
            records = MetagenomicsAnalyzer.ToMetaBatContigs(
                contigs.Select(c => (c.ContigId, c.Sequence)),
                MetagenomicsAnalyzer.ParseMetaBatDepthTable(reader, depthFileMeanOnly));
        }

        IReadOnlyList<MetagenomicsAnalyzer.GenomeBin> found;
        IReadOnlyList<string> unbinned, tooShort, lowDepth = [];
        IReadOnlyList<MaxBinBinSummary>? maxBinBins = null;
        if (algorithm == "maxbin2")
        {
            var result = MetagenomicsAnalyzer.BinContigsMaxBin(
                records.Select(r => new MetagenomicsAnalyzer.MaxBinContig(r.ContigId, r.Sequence, r.MeanDepths)),
                search
                    ? FindMarkerHits(markerHmm!, markerProteins!, markerTrustedCutoffs)
                    : MetagenomicsAnalyzer.ParseHmmsearchDomtblout(markerDomtblout!),
                maxbin);
            (found, unbinned, tooShort) = (result.Bins.Select(b => b.Bin).ToList(), result.Unbinned, result.TooShort);
            maxBinBins = result.Bins
                .Select(b => new MaxBinBinSummary(b.Bin.BinId, b.Abundance, b.MarkerCompleteness, b.GenomeSize, b.GcPercent))
                .ToList();
        }
        else if (algorithm == "concoct")
        {
            var result = MetagenomicsAnalyzer.BinContigsConcoct(
                records.Select(r => new MetagenomicsAnalyzer.ConcoctContig(
                    r.ContigId, r.Sequence, r.MeanDepths.Count == 0 ? null : r.MeanDepths)),
                (concoct ?? new MetagenomicsAnalyzer.ConcoctOptions()) with { Seed = seed });
            (found, unbinned, tooShort) = (result.Bins, result.NoCoverage, result.TooShort);
        }
        else
        {
            var result = MetagenomicsAnalyzer.BinContigsMetaBat2WithUnbinned(records, new MetagenomicsAnalyzer.MetaBat2Options
            {
                MinContig = minContig,
                MinClusterSize = minBinSize,
                Seed = (uint)seed,
            });
            (found, unbinned, tooShort, lowDepth) = (result.Bins, result.Unbinned, result.TooShort, result.LowDepth);
        }

        var bins = found;
        if (kmerDatabase is not null)
        {
            var sequences = contigs.Select(c => (c.ContigId, c.Sequence));
            var tree = ToTaxonomyTree(taxonomy!);
            bins = (minimizerLength is int l
                ? MetagenomicsAnalyzer.AssignBinTaxonomy(bins, sequences,
                    MinimizerDatabase(kmerDatabase, MinimizerOptions(k, l, minimizerSpaces, spacedSeedTemplate)),
                    tree, taxonomySupport, minimumHitGroups)
                : MetagenomicsAnalyzer.AssignBinTaxonomy(bins, sequences,
                    ExactKmerDatabase(kmerDatabase, k ?? 31), tree, k ?? 31, taxonomySupport))
                .ToList();
        }

        return new BinContigsResult(bins, unbinned, tooShort, lowDepth, maxBinBins);
    }

    private static IReadOnlyList<MetagenomicsAnalyzer.MaxBinMarkerHit> FindMarkerHits(
        string markerHmm, IReadOnlyList<ProteinInput> proteins, bool trustedCutoffs)
    {
        using var reader = new StringReader(markerHmm);
        var markers = Plan7ProfileHmm.ParseAll(reader).ToList();
        if (markers.Count == 0)
            throw new ArgumentException("markerHmm holds no profile.", nameof(markerHmm));
        return MetagenomicsAnalyzer.FindMaxBinMarkerHits(
            proteins.Select(p => (p.GeneId, p.ProteinSequence)).ToList(), markers, trustedCutoffs);
    }

    /// <summary>
    /// Predict functional annotations for proteins: signature (motif) transfer against a function
    /// database, or best-hit transfer from a protein database search (KO / pathway / COG category).
    /// </summary>
    [McpServerTool(Name = "predict_functions", Title = "Metagenomics — Predict Functions", ReadOnly = true)]
    [Description("Transfer function/pathway/KO/COG annotations to proteins. Supply either functionDatabase (exact motif containment, ungapped BLOSUM62 statistics) or referenceProteins (blastp search with BLAST+ default settings: BLOSUM62 11/1, composition-based statistics 2, no SEG); the best hit (lowest E-value) is reported.")]
    public static PredictFunctionsResult PredictFunctions(
        [Description("Predicted proteins (gene id + amino-acid sequence).")] IReadOnlyList<ProteinInput> proteins,
        [Description("Motif database entries (motif + function/pathway/KO, optional COG category). Omit when referenceProteins is given.")] IReadOnlyList<FunctionDatabaseEntry>? functionDatabase = null,
        [Description("Reference proteins (id, sequence, function, pathway, ko, optional cogCategory) to search by alignment. Omit when functionDatabase is given.")] IReadOnlyList<MetagenomicsAnalyzer.FunctionalReference>? referenceProteins = null,
        [Description("Largest E-value reported by the referenceProteins search (default 10, as blastp).")] double maxEValue = MetagenomicsAnalyzer.DefaultFunctionalMaxEValue,
        [Description("referenceProteins: blastp -comp_based_stats 0-3 (default 2, conditional score matrix adjustment).")] int compositionBasedStatistics = 2,
        [Description("referenceProteins: mask low-complexity query segments when seeding (blastp -seg yes; default false).")] bool segFilterQuery = false)
    {
        if (functionDatabase is null == referenceProteins is null)
            throw new ArgumentException("Supply exactly one of functionDatabase or referenceProteins.", nameof(functionDatabase));

        bool motifs = referenceProteins is null;
        RejectUnused(motifs && maxEValue != MetagenomicsAnalyzer.DefaultFunctionalMaxEValue, nameof(maxEValue), "needs referenceProteins");
        RejectUnused(motifs && compositionBasedStatistics != 2, nameof(compositionBasedStatistics), "needs referenceProteins");
        RejectUnused(motifs && segFilterQuery, nameof(segFilterQuery), "needs referenceProteins");

        var inputs = proteins.Select(p => (p.GeneId, p.ProteinSequence));
        if (referenceProteins is not null)
        {
            return new PredictFunctionsResult(
                MetagenomicsAnalyzer.PredictFunctionsByAlignment(inputs, referenceProteins, maxEValue,
                    (BlastCompositionAdjustment.Mode)compositionBasedStatistics, segFilterQuery).ToList());
        }

        var dict = new Dictionary<string, (string Function, string Pathway, string Ko)>(functionDatabase!.Count);
        var categories = new Dictionary<string, string>();
        foreach (var e in functionDatabase)
        {
            if (!dict.TryAdd(e.Motif, (e.Function, e.Pathway, e.Ko)))
                throw new ArgumentException($"Duplicate motif '{e.Motif}' in the function database.", nameof(functionDatabase));
            if (!string.IsNullOrEmpty(e.CogCategory))
                categories[e.Motif] = e.CogCategory;
        }

        var annotations = MetagenomicsAnalyzer.PredictFunctions(inputs, dict, categories).ToList();
        return new PredictFunctionsResult(annotations);
    }

    /// <summary>
    /// Compute functional richness / Shannon functional diversity over a set of
    /// annotations and the per-pathway hit counts.
    /// </summary>
    [McpServerTool(Name = "functional_diversity", Title = "Metagenomics — Functional Diversity", ReadOnly = true)]
    [Description("Compute functional richness, Shannon functional diversity, and per-pathway hit counts from a set of functional annotations.")]
    public static FunctionalDiversityResult FunctionalDiversity(
        [Description("Functional annotations (e.g. from predict_functions).")]
        IReadOnlyList<MetagenomicsAnalyzer.FunctionalAnnotation> annotations)
    {
        var (richness, diversity, pathwayCounts) =
            MetagenomicsAnalyzer.CalculateFunctionalDiversity(annotations);

        var counts = pathwayCounts
            .Select(kv => new PathwayCountItem(kv.Key, kv.Value))
            .ToList();

        return new FunctionalDiversityResult(richness, diversity, counts);
    }

    /// <summary>
    /// Antibiotic-resistance detection: exact markers, ResFinder-style gene search, or CARD RGI protein
    /// homolog / variant / overexpression / rRNA models, depending on which database is supplied.
    /// </summary>
    [McpServerTool(Name = "find_resistance_genes", Title = "Metagenomics — Resistance Gene Search", ReadOnly = true)]
    [Description("Detect antibiotic-resistance genes. Supply exactly one of: resistanceDatabase (exact marker motifs in nucleotide genes, either strand); referenceGenes (ResFinder acquired-gene search of nucleotide contigs: blastn (megablast) alignment of both strands with E-value <= 10, identity/coverage thresholds, best hit per locus, split genes combined); proteinModels (CARD RGI protein homolog model on protein queries: blastp default search, every HSP classified Perfect / Strict (bit score >= model cut-off) / Loose, the best category per query reported); rgiModels (CARD RGI protein variant, overexpression, rRNA gene variant and homolog models: protein queries for the protein types, nucleotide contigs for rrna_gene_variant; optional --include_nudge).")]
    public static FindResistanceGenesResult FindResistanceGenes(
        [Description("Queries (gene/contig id + sequence): nucleotide, or protein with proteinModels.")] IReadOnlyList<GeneInput> genes,
        [Description("Exact marker entries (motif + name + antibiotic class).")] IReadOnlyList<ResistanceDatabaseEntry>? resistanceDatabase = null,
        [Description("Reference resistance genes (geneId, nucleotide sequence, name, antibioticClass), e.g. ResFinder.")] IReadOnlyList<ReferenceGeneEntry>? referenceGenes = null,
        [Description("CARD-style protein models (id, proteinSequence, name, antibioticClass, bitScoreCutoff).")] IReadOnlyList<MetagenomicsAnalyzer.ResistanceModel>? proteinModels = null,
        [Description("referenceGenes: minimum identity 0-1 (default 0.90).")] double identityThreshold = MetagenomicsAnalyzer.DefaultResistanceIdentityThreshold,
        [Description("referenceGenes: minimum reference coverage 0-1 (default 0.60).")] double coverageThreshold = MetagenomicsAnalyzer.DefaultResistanceCoverageThreshold,
        [Description("referenceGenes: exact seed length (default 28, megablast).")] int wordSize = MetagenomicsAnalyzer.DefaultResistanceWordSize,
        [Description("referenceGenes: overlap at which two hits compete (default 30, ResFinder acq_overlap).")] int allowedOverlap = MetagenomicsAnalyzer.DefaultResistanceAllowedOverlap,
        [Description("proteinModels and rgiModels: also report Loose hits.")] bool includeLoose = false,
        [Description("CARD models (modelType protein_homolog | protein_variant | protein_overexpression | rrna_gene_variant, id, sequence, name, antibioticClass, bitScoreCutoff, snps such as S83L). rrna_gene_variant cannot be mixed with protein types.")] IReadOnlyList<RgiModelEntry>? rgiModels = null,
        [Description("rgiModels: RGI --include_nudge (Loose hits with >= 95 % identity become Strict).")] bool includeNudge = false)
    {
        int databases = (resistanceDatabase is null ? 0 : 1) + (referenceGenes is null ? 0 : 1) + (proteinModels is null ? 0 : 1)
            + (rgiModels is null ? 0 : 1);
        if (databases != 1)
            throw new ArgumentException("Supply exactly one of resistanceDatabase, referenceGenes, proteinModels or rgiModels.", nameof(resistanceDatabase));

        bool search = referenceGenes is not null;
        RejectUnused(!search && identityThreshold != MetagenomicsAnalyzer.DefaultResistanceIdentityThreshold, nameof(identityThreshold), "needs referenceGenes");
        RejectUnused(!search && coverageThreshold != MetagenomicsAnalyzer.DefaultResistanceCoverageThreshold, nameof(coverageThreshold), "needs referenceGenes");
        RejectUnused(!search && wordSize != MetagenomicsAnalyzer.DefaultResistanceWordSize, nameof(wordSize), "needs referenceGenes");
        RejectUnused(!search && allowedOverlap != MetagenomicsAnalyzer.DefaultResistanceAllowedOverlap, nameof(allowedOverlap), "needs referenceGenes");
        RejectUnused(includeLoose && proteinModels is null && rgiModels is null, nameof(includeLoose), "needs proteinModels or rgiModels");
        RejectUnused(includeNudge && rgiModels is null, nameof(includeNudge), "needs rgiModels");

        var inputs = genes.Select(g => (g.GeneId, g.Sequence));
        IEnumerable<ResistanceGeneItem> items;
        if (referenceGenes is not null)
        {
            items = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(
                    inputs, referenceGenes.Select(r => (r.GeneId, r.Sequence, r.Name, r.AntibioticClass)),
                    identityThreshold, coverageThreshold, wordSize, allowedOverlap)
                .Select(h => new ResistanceGeneItem(h.ContigId, h.ResistanceGene, h.AntibioticClass, h.PercentIdentity,
                    h.Coverage, h.QueryStart, h.QueryEnd, h.ReferenceStart, h.ReferenceEnd, h.IsReverseStrand, h.ReferenceId));
        }
        else if (rgiModels is not null)
        {
            items = SearchRgiModels(inputs, rgiModels, includeLoose, includeNudge);
        }
        else if (proteinModels is not null)
        {
            items = MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(inputs, proteinModels, includeLoose)
                .Select(h => new ResistanceGeneItem(h.GeneId, h.ResistanceGene, h.AntibioticClass, h.PercentIdentity,
                    h.Coverage, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, ReferenceId: h.ModelId, Category: h.Category.ToString(), BitScore: h.BitScore, EValue: h.EValue));
        }
        else
        {
            var dict = new Dictionary<string, (string Name, string AntibioticClass)>(resistanceDatabase!.Count);
            foreach (var e in resistanceDatabase)
            {
                if (!dict.TryAdd(e.Motif, (e.Name, e.AntibioticClass)))
                    throw new ArgumentException($"Duplicate motif '{e.Motif}' in the resistance database.", nameof(resistanceDatabase));
            }

            items = MetagenomicsAnalyzer.FindResistanceGenes(inputs, dict)
                .Select(t => new ResistanceGeneItem(t.GeneId, t.ResistanceGene, t.AntibioticClass, t.Identity));
        }

        return new FindResistanceGenesResult(items.ToList());
    }

    private static MetagenomicsAnalyzer.RgiModelType ParseRgiModelType(string modelType) => modelType switch
    {
        "protein_homolog" => MetagenomicsAnalyzer.RgiModelType.ProteinHomolog,
        "protein_variant" => MetagenomicsAnalyzer.RgiModelType.ProteinVariant,
        "protein_overexpression" => MetagenomicsAnalyzer.RgiModelType.ProteinOverexpression,
        "rrna_gene_variant" => MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant,
        _ => throw new ArgumentException($"Unknown modelType '{modelType}'.", nameof(modelType)),
    };

    private static IEnumerable<ResistanceGeneItem> SearchRgiModels(
        IEnumerable<(string, string)> queries, IReadOnlyList<RgiModelEntry> rgiModels, bool includeLoose, bool includeNudge)
    {
        var models = ToRgiModels(rgiModels);

        var hits = models.Exists(m => m.ModelType == MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant)
            ? MetagenomicsAnalyzer.FindResistanceGenesByRrnaModels(queries, models, includeLoose, includeNudge)
            : MetagenomicsAnalyzer.FindResistanceGenesByProteinModels(queries, models, includeLoose, includeNudge);

        return hits.Select(h => ToRgiItem(h, rgiModels));
    }

    private static List<MetagenomicsAnalyzer.RgiModel> ToRgiModels(IReadOnlyList<RgiModelEntry> rgiModels) =>
        rgiModels.Select(e => new MetagenomicsAnalyzer.RgiModel(
            ParseRgiModelType(e.ModelType),
            e.Id, e.Sequence, e.Name, e.AntibioticClass, e.BitScoreCutoff)
        {
            Snps = e.Snps ?? [],
            DnaSequence = e.DnaSequence,
            IsPartial = e.IsPartial,
        }).ToList();

    private static ResistanceGeneItem ToRgiItem(
        MetagenomicsAnalyzer.RgiModelHit h, IReadOnlyList<RgiModelEntry> rgiModels) =>
        new(h.QueryId, h.ResistanceGene, h.AntibioticClass, h.PercentIdentity,
            h.Coverage, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd,
            ReverseStrand: h.ModelType == MetagenomicsAnalyzer.RgiModelType.RrnaGeneVariant ? h.IsReverseStrand : null,
            ReferenceId: h.ModelId, Category: h.Category.ToString(), BitScore: h.BitScore, EValue: h.EValue,
            ModelType: rgiModels.First(e => e.Id == h.ModelId).ModelType,
            Mutation: h.Mutation is { } m ? $"{m.Original}{m.ReferencePosition}{m.Change}" : null,
            Nudged: h.Nudged);

    /// <summary>
    /// Test for differential taxon abundance between two condition groups using
    /// Welch's t-test on per-sample abundances; flags hits with |log2FC| &gt; 1
    /// and p (raw, or Benjamini-Hochberg adjusted) &lt; threshold. Optionally
    /// normalises each sample first (total-sum scaling or centred log-ratio).
    /// </summary>
    [McpServerTool(Name = "differential_abundance", Title = "Metagenomics — Differential Abundance", ReadOnly = true)]
    [Description("Welch's t-test for differential taxon abundance between two condition groups. Reports log2 fold-change log2(mean2/mean1) (\"Infinity\"/\"-Infinity\" for a taxon absent from a condition), the Welch t-test p-value (R t.test), the Benjamini-Hochberg adjusted p-value, and a significance flag (p < threshold AND |log2FC| > 1). Optional per-sample transform: \"tss\" (relative abundance) or \"clr\" (base-2 centred log-ratio; foldChange is then the difference of the mean CLR values).")]
    public static DifferentialAbundanceResult DifferentialAbundance(
        [Description("Per-sample abundance vectors for condition 1.")] IReadOnlyList<AbundanceSample> condition1Samples,
        [Description("Per-sample abundance vectors for condition 2.")] IReadOnlyList<AbundanceSample> condition2Samples,
        [Description("p-value significance threshold (default 0.05).")] double pValueThreshold = 0.05,
        [Description("Judge significance on the Benjamini-Hochberg adjusted p-value instead of the raw one (default false).")] bool useAdjustedPValue = false,
        [Description("Alternative of the Welch test about condition 1 relative to condition 2: \"two-sided\" (default), \"greater\" (higher mean in condition 1) or \"less\".")] string alternative = "two-sided",
        [Description("Per-sample normalisation before testing: \"none\" (default), \"tss\" (total-sum scaling) or \"clr\" (centred log-ratio, log2).")] string transform = "none",
        [Description("Added to every abundance before the centred log-ratio (default 0.5).")] double pseudocount = 0.5)
    {
        var c1 = condition1Samples.Select(s => (IReadOnlyDictionary<string, double>)ToAbundanceDict(s.Items));
        var c2 = condition2Samples.Select(s => (IReadOnlyDictionary<string, double>)ToAbundanceDict(s.Items));
        var options = new MetagenomicsAnalyzer.DifferentialAbundanceOptions
        {
            Transform = transform switch
            {
                "none" => MetagenomicsAnalyzer.AbundanceTransform.None,
                "tss" => MetagenomicsAnalyzer.AbundanceTransform.TotalSumScaling,
                "clr" => MetagenomicsAnalyzer.AbundanceTransform.CentredLogRatio,
                _ => throw new ArgumentException($"Unknown transform '{transform}' (none, tss or clr).", nameof(transform))
            },
            Pseudocount = pseudocount,
            Alternative = ParseAlternative(alternative),
            PValueThreshold = pValueThreshold,
            UseAdjustedPValue = useAdjustedPValue
        };

        RejectUnused(transform != "clr" && pseudocount != 0.5, nameof(pseudocount), "needs transform clr");

        var items = MetagenomicsAnalyzer.AnalyzeDifferentialAbundance(c1, c2, options)
            .Select(t => new DifferentialAbundanceItem(t.Taxon, t.Log2FoldChange, t.PValue, t.Significant, t.AdjustedPValue))
            .ToList();
        return new DifferentialAbundanceResult(items);
    }

    /// <summary>
    /// ALDEx2 compositional differential abundance (Fernandes et al. 2014) from read counts.
    /// </summary>
    [McpServerTool(Name = "differential_abundance_aldex2", Title = "Metagenomics — Differential Abundance (ALDEx2)", ReadOnly = true)]
    [Description("ALDEx2 compositional differential abundance of two conditions from integer read counts: Monte-Carlo Dirichlet instances (counts + 0.5), log-ratio transform, expected Welch and Wilcoxon p-values with their Benjamini-Hochberg values, and effect sizes. Differences are condition 2 minus condition 1 (log2). Reproducible for a seed; a Monte-Carlo estimate of the R package's values.")]
    public static Aldex2Result DifferentialAbundanceAldex2(
        [Description("Read-count vectors of the samples of condition 1 (at least 2).")] IReadOnlyList<AbundanceSample> condition1Samples,
        [Description("Read-count vectors of the samples of condition 2 (at least 2).")] IReadOnlyList<AbundanceSample> condition2Samples,
        [Description("Monte-Carlo Dirichlet instances per sample (default 128).")] int monteCarloSamples = 128,
        [Description("Log-ratio denominator: \"all\" (default, CLR), \"iqlr\", \"zero\", \"lvha\" or \"median\".")] string denominator = "all",
        [Description("Paired design: sample i of condition 1 pairs with sample i of condition 2 (default false).")] bool paired = false,
        [Description("Scale uncertainty of ALDEx2's default scale model (gamma); omit for none. No denominator is then used (denominator and denominatorTaxa are rejected).")] double? gamma = null,
        [Description("Taxa forming the denominator, instead of denominator (a non-default denominator is then rejected).")] IReadOnlyList<string>? denominatorTaxa = null,
        [Description("Seed of the Monte-Carlo draws (default 1).")] int seed = 1)
    {
        var options = new MetagenomicsAnalyzer.Aldex2Options
        {
            MonteCarloSamples = monteCarloSamples,
            Seed = seed,
            Denominator = denominator switch
            {
                "all" => MetagenomicsAnalyzer.Aldex2Denominator.All,
                "iqlr" => MetagenomicsAnalyzer.Aldex2Denominator.InterQuartileLogRatio,
                "zero" => MetagenomicsAnalyzer.Aldex2Denominator.Zero,
                "lvha" => MetagenomicsAnalyzer.Aldex2Denominator.LowVarianceHighAbundance,
                "median" => MetagenomicsAnalyzer.Aldex2Denominator.Median,
                _ => throw new ArgumentException($"Unknown denominator '{denominator}' (all, iqlr, zero, lvha or median).", nameof(denominator))
            },
            DenominatorTaxa = denominatorTaxa is { Count: > 0 } ? denominatorTaxa : null,
            Paired = paired,
            Gamma = gamma
        };

        RejectUnused(gamma is not null && denominatorTaxa is { Count: > 0 }, nameof(denominatorTaxa), "cannot be given with gamma");
        RejectUnused(denominator != "all" && (gamma is not null || denominatorTaxa is { Count: > 0 }), nameof(denominator),
            "is not used with gamma or denominatorTaxa");

        var c1 = condition1Samples.Select(s => (IReadOnlyDictionary<string, double>)ToAbundanceDict(s.Items));
        var c2 = condition2Samples.Select(s => (IReadOnlyDictionary<string, double>)ToAbundanceDict(s.Items));
        var items = MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(c1, c2, options)
            .Select(t => new Aldex2Item(t.Taxon, t.MedianClr, t.MedianClrCondition1, t.MedianClrCondition2,
                t.DifferenceBetween, t.DifferenceWithin, t.Effect, t.EffectLow, t.EffectHigh, t.Overlap,
                t.WelchPValue, t.WelchAdjustedPValue, t.WilcoxonPValue, t.WilcoxonAdjustedPValue))
            .ToList();
        return new Aldex2Result(items);
    }

    #endregion

    #region PanGenomeAnalyzer

    /// <summary>
    /// Construct a pan-genome (core / accessory / unique partition + statistics
    /// + open vs closed classification, Tettelin et al. 2005) from a set of genomes.
    /// </summary>
    [McpServerTool(Name = "construct_pangenome", Title = "Pan-genome — Construct", ReadOnly = true)]
    [Description("Construct a pan-genome (core/accessory/unique partition, genome fluidity, open-vs-closed classification from the Heaps' law fit averaged over all genome orderings, Tettelin 2008 / micropan heaps(): open when alpha < 1, needs >= 3 genomes) from a set of genomes.")]
    public static PanGenomeResultDto ConstructPanGenome(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput> genomes,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("Fraction of genomes a cluster must appear in to be 'core' (default 0.99).")] double coreFraction = 0.99,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true)
    {
        var dict = ToGenomesDict(genomes);
        var result = PanGenomeAnalyzer.ConstructPanGenome(dict, identityThreshold, coreFraction,
            ParseSequenceType(sequenceType), emulateCdHitWordFilter, compareBothStrands);

        var genomeToGenes = result.GenomeToGenes
            .Select(kv => new GenomeToGenesItem(kv.Key, kv.Value.ToList()))
            .ToList();

        var statsDto = new PanGenomeStatisticsDto(
            result.Statistics.TotalGenomes,
            result.Statistics.TotalGenes,
            result.Statistics.CoreGeneCount,
            result.Statistics.AccessoryGeneCount,
            result.Statistics.UniqueGeneCount,
            result.Statistics.CoreFraction,
            result.Statistics.GenomeFluidity,
            result.Statistics.Type.ToString());

        return new PanGenomeResultDto(
            result.CoreGenes.ToList(),
            result.AccessoryGenes.ToList(),
            result.UniqueGenes.ToList(),
            genomeToGenes,
            statsDto);
    }

    /// <summary>
    /// Cluster genes from multiple genomes into ortholog groups with the CD-HIT greedy
    /// incremental model and CD-HIT's global identity (identities in its band alignment /
    /// shorter length); delegates to
    /// <see cref="PanGenomeAnalyzer.ClusterGenes(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, PanGenomeAnalyzer.GeneSequenceType, bool, bool)"/>.
    /// </summary>
    [McpServerTool(Name = "cluster_genes", Title = "Pan-genome — Cluster Genes", ReadOnly = true)]
    [Description("Cluster genes from multiple genomes into ortholog groups with the CD-HIT greedy incremental model (longest gene first; a gene joins the first representative whose CD-HIT global identity, identical residues in CD-HIT's band alignment / shorter length, reaches the threshold). Nucleotide genes are compared on both strands (cd-hit-est -r 1) unless compareBothStrands is false. Returns clusters with member gene/genome ids, matched strand per gene (geneStrands), average identity, and the representative (longest) sequence.")]
    public static ClusterGenesResult ClusterGenes(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput> genomes,
        [Description("Sequence-identity threshold for cluster membership (default 0.9).")] double identityThreshold = 0.9,
        [Description("Gene alphabet: 'auto' (default; nucleotide when every letter is A/C/G/T/U/N), 'nucleotide' (cd-hit-est scoring) or 'protein' (cd-hit scoring).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false: every representative is aligned).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true); false = given strand only (-r 0).")] bool compareBothStrands = true)
    {
        var type = ParseSequenceType(sequenceType);
        var dict = ToGenomesDict(genomes);
        var clusters = PanGenomeAnalyzer
            .ClusterGenes(dict, identityThreshold, type, emulateCdHitWordFilter, compareBothStrands)
            .ToList();
        return new ClusterGenesResult(clusters);
    }

    /// <summary>
    /// Build a per-genome gene presence/absence matrix from a set of clusters.
    /// </summary>
    [McpServerTool(Name = "gene_presence_absence_matrix", Title = "Pan-genome — Presence/Absence Matrix", ReadOnly = true)]
    [Description("Build a per-genome gene presence/absence matrix against a list of gene clusters. Each row carries flattened (cluster id → present) entries.")]
    public static PresenceAbsenceMatrixResult GenePresenceAbsenceMatrix(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput> genomes,
        [Description("Gene clusters (e.g. from cluster_genes).")]
        IReadOnlyList<PanGenomeAnalyzer.GeneCluster> clusters)
    {
        var dict = ToGenomesDict(genomes);
        var rows = PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(dict, clusters)
            .Select(r => new GenePresenceRowDto(
                r.GenomeId,
                r.GenePresence.Select(kv => new GenePresenceItem(kv.Key, kv.Value)).ToList(),
                r.TotalGenes,
                r.PresentGenes))
            .ToList();
        return new PresenceAbsenceMatrixResult(rows);
    }

    /// <summary>
    /// Fit Heaps' law to the pan-genome new-gene-discovery curve via permuted
    /// presence/absence orderings (Tettelin et al. 2008; micropan heaps()).
    /// </summary>
    [McpServerTool(Name = "fit_heaps_law", Title = "Pan-genome — Fit Heaps' Law", ReadOnly = true)]
    [Description("Fit Heaps' law n(N) = Intercept · N^(-Alpha) to the new-gene-discovery curve averaged over genome orderings (Tettelin 2008; micropan heaps). Pan-genome is open when Alpha < 1; Alpha = 1 (not open) when the data do not determine it (2 genomes or no new genes).")]
    public static HeapsLawFitDto FitHeapsLaw(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput>? genomes = null,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("0 (default): average over all genome orderings (exact, order-independent). > 0: sample that many orderings (micropan n.perm; 1 = the given genome order).")] int permutations = 0,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true,
        [Description("Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply.")]
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence = null)
    {
        var matrix = PresenceMatrix(genomes, presenceAbsence, identityThreshold,
            sequenceType, emulateCdHitWordFilter, compareBothStrands);
        var fit = PanGenomeAnalyzer.FitHeapsLaw(matrix, permutations);
        return new HeapsLawFitDto(fit.Intercept, fit.Alpha, fit.IsOpen);
    }

    /// <summary>
    /// Tettelin et al. 2005 exponential decay fits of the core genome and of the new genes;
    /// delegates to <see cref="PanGenomeAnalyzer.FitExponentialDecay(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double)"/>.
    /// </summary>
    [McpServerTool(Name = "fit_core_new_gene_decay", Title = "Pan-genome — Fit Core/New Gene Decay", ReadOnly = true)]
    [Description("Extrapolate the core genome and the new genes per added genome (Tettelin et al. 2005): F(n) = Amplitude·exp(−n/DecayConstant) + Asymptote fitted by least squares to the mean counts over all genome combinations (core: n = 1..G, needs >= 3 genomes; new genes: n = 2..G, needs >= 4). Asymptote is the core-genome size, or the new genes per genome tg(θ). Converged is false (parameters null) when the data have no finite exponential fit.")]
    public static ExponentialDecayModelDto FitCoreNewGeneDecay(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput>? genomes = null,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true,
        [Description("Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply.")]
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence = null)
    {
        var model = PanGenomeAnalyzer.FitExponentialDecay(PresenceMatrix(genomes, presenceAbsence, identityThreshold,
            sequenceType, emulateCdHitWordFilter, compareBothStrands));
        return new ExponentialDecayModelDto(ToDto(model.CoreGenes), ToDto(model.NewGenes));

        static double? Defined(double value) => double.IsFinite(value) ? value : null;

        static ExponentialDecayFitDto ToDto(PanGenomeAnalyzer.ExponentialDecayFit fit) => new(
            Defined(fit.Amplitude), Defined(fit.DecayConstant), Defined(fit.Asymptote),
            Defined(fit.AmplitudeStandardError), Defined(fit.DecayConstantStandardError),
            Defined(fit.AsymptoteStandardError), Defined(fit.RSquared),
            fit.Converged, fit.FirstGenomeCount, fit.MeanCurve);
    }

    /// <summary>
    /// Genome fluidity with its jackknife variance (Kislyuk et al. 2011); delegates to
    /// <see cref="PanGenomeAnalyzer.EstimateGenomeFluidity(IEnumerable{PanGenomeAnalyzer.GenePresenceRow})"/>.
    /// </summary>
    [McpServerTool(Name = "genome_fluidity", Title = "Pan-genome — Genome Fluidity", ReadOnly = true)]
    [Description("Genome fluidity (Kislyuk et al. 2011): mean over genome pairs of the unique gene families divided by all gene families of the pair, with the jackknife (leave-one-genome-out) variance and standard error (null with fewer than 3 genomes).")]
    public static GenomeFluidityDto GenomeFluidity(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput>? genomes = null,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true,
        [Description("Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply.")]
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence = null)
    {
        var estimate = PanGenomeAnalyzer.EstimateGenomeFluidity(PresenceMatrix(genomes, presenceAbsence, identityThreshold,
            sequenceType, emulateCdHitWordFilter, compareBothStrands));
        return new GenomeFluidityDto(estimate.Fluidity,
            double.IsFinite(estimate.Variance) ? estimate.Variance : null,
            double.IsFinite(estimate.StandardError) ? estimate.StandardError : null,
            estimate.GenomeCount);
    }

    /// <summary>
    /// Tettelin et al. 2008 pan-genome size power law; delegates to
    /// <see cref="PanGenomeAnalyzer.FitPanGenomePowerLaw(IEnumerable{PanGenomeAnalyzer.GenePresenceRow}, int)"/>.
    /// </summary>
    [McpServerTool(Name = "fit_pan_genome_power_law", Title = "Pan-genome — Fit Size Power Law", ReadOnly = true)]
    [Description("Fit the pan-genome size power law P(N) = Kappa · N^Gamma (Heaps' law; Tettelin et al. 2008) by least squares to the median pan-genome size of N = 1..G genomes over the genome combinations. Open when Gamma > 0 (any growth of the medians gives Gamma > 0; check fit_heaps_law Alpha too). Converged is false (values null) with fewer than 2 genomes or no genes.")]
    public static PanGenomePowerLawDto FitPanGenomePowerLaw(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput>? genomes = null,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("Largest number of genome combinations evaluated per N; above it that many random combinations are drawn (fixed seed, default 1000).")] int maxCombinations = 1000,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true,
        [Description("Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply.")]
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence = null)
    {
        var fit = PanGenomeAnalyzer.FitPanGenomePowerLaw(PresenceMatrix(genomes, presenceAbsence, identityThreshold,
            sequenceType, emulateCdHitWordFilter, compareBothStrands), maxCombinations);
        static double? Defined(double value) => double.IsFinite(value) ? value : null;
        return new PanGenomePowerLawDto(Defined(fit.Kappa), Defined(fit.Gamma), Defined(fit.KappaStandardError),
            Defined(fit.GammaStandardError), Defined(fit.RSquared), fit.IsOpen, fit.Converged, fit.MedianCurve);
    }

    /// <summary>
    /// micropan chao() pan-genome size; delegates to <see cref="PanGenomeAnalyzer.EstimatePanGenomeSizeChao"/>.
    /// </summary>
    [McpServerTool(Name = "chao_pan_genome_size", Title = "Pan-genome — Chao Size Estimate", ReadOnly = true)]
    [Description("Chao lower-bound estimate of the pan-genome size, round(S + y1²/(2·y2)) (micropan chao(); S = observed gene clusters, yk = clusters in exactly k genomes). Fails when no cluster is in exactly 2 genomes.")]
    public static ChaoPanGenomeSizeResult ChaoPanGenomeSize(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput>? genomes = null,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true,
        [Description("Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply.")]
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence = null)
        => new(PanGenomeAnalyzer.EstimatePanGenomeSizeChao(PresenceMatrix(genomes, presenceAbsence, identityThreshold,
            sequenceType, emulateCdHitWordFilter, compareBothStrands)));

    /// <summary>
    /// micropan binomixEstimate(); delegates to
    /// <see cref="PanGenomeAnalyzer.EstimateBinomialMixture(IReadOnlyDictionary{string, IReadOnlyList{ValueTuple{string, string}}}, double, IReadOnlyList{int}?, double)"/>.
    /// </summary>
    [McpServerTool(Name = "binomial_mixture_estimate", Title = "Pan-genome — Binomial Mixture Estimate", ReadOnly = true)]
    [Description("Binomial mixture estimates of pan- and core-genome size (micropan binomixEstimate(); Hogg 2007, Snipen 2009): one model per component count K with core size, pan size, BIC and components (detection probability, mixing proportion); best = smallest BIC (widen componentCounts if that is the largest K).")]
    public static BinomialMixtureResultDto BinomialMixtureEstimate(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput>? genomes = null,
        [Description("Sequence-identity threshold for ortholog clustering (default 0.9).")] double identityThreshold = 0.9,
        [Description("Component counts K to fit, each >= 2 (default 3, 4, 5).")] IReadOnlyList<int>? componentCounts = null,
        [Description("Detection probability of core genes, in (0, 1] (default 1).")] double coreDetectionProbability = 1.0,
        [Description("Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit).")] string sequenceType = "auto",
        [Description("Reproduce the CD-HIT program's short-word filter and candidate order (default false).")] bool emulateCdHitWordFilter = false,
        [Description("Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true).")] bool compareBothStrands = true,
        [Description("Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply.")]
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence = null)
    {
        var result = PanGenomeAnalyzer.EstimateBinomialMixture(
            PresenceMatrix(genomes, presenceAbsence, identityThreshold,
                sequenceType, emulateCdHitWordFilter, compareBothStrands),
            componentCounts, coreDetectionProbability);
        return new BinomialMixtureResultDto(result.Models, result.Best);
    }

    /// <summary>
    /// Filter clusters down to the "core" set: those whose occupancy fraction
    /// genomeCount / <paramref name="totalGenomes"/> is at least <paramref name="threshold"/>
    /// (Roary: present in at least 99% of samples; Page et al. 2015).
    /// </summary>
    [McpServerTool(Name = "core_gene_clusters", Title = "Pan-genome — Core Gene Clusters", ReadOnly = true)]
    [Description("Filter gene clusters down to the core set: those with genomeCount / totalGenomes >= threshold (Roary: present in at least 99% of samples).")]
    public static CoreGeneClustersResult CoreGeneClusters(
        [Description("All gene clusters.")]
        IReadOnlyList<PanGenomeAnalyzer.GeneCluster> clusters,
        [Description("Total number of genomes in the analysis.")] int totalGenomes,
        [Description("Core fraction threshold (default 0.99).")] double threshold = 0.99)
    {
        var core = PanGenomeAnalyzer.GetCoreGeneClusters(clusters, totalGenomes, threshold).ToList();
        return new CoreGeneClustersResult(core);
    }

    /// <summary>
    /// One genome's row of the core genome alignment of the supplied core clusters
    /// (per-cluster multiple alignment, concatenated; gaps for absent genes).
    /// </summary>
    [McpServerTool(Name = "core_genome_alignment", Title = "Pan-genome — Core Genome Alignment", ReadOnly = true)]
    [Description("Core genome alignment: each supplied core cluster is aligned (centre-star, BLASTN scores), rows are concatenated in cluster order, absent genes are gaps and paralog clusters are left out (Roary). Returns the row of genomeId in 'result', or, without genomeId, the rows of all genomes in 'rows'.")]
    public static CoreGenomeAlignmentResult CoreGenomeAlignment(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput> genomes,
        [Description("Core gene clusters (e.g. from core_gene_clusters).")]
        IReadOnlyList<PanGenomeAnalyzer.GeneCluster> coreClusters,
        [Description("Genome id to extract the alignment block for; omit for all genomes.")] string? genomeId = null)
    {
        var dict = ToGenomesDict(genomes);
        if (genomeId is null)
        {
            var rows = PanGenomeAnalyzer.CreateCoreGenomeAlignments(dict, coreClusters);
            return new CoreGenomeAlignmentResult(
                "", rows.Select(kv => new GenomeAlignmentRow(kv.Key, kv.Value)).ToList());
        }

        var alignment = PanGenomeAnalyzer.CreateCoreGenomeAlignment(dict, coreClusters, genomeId);
        return new CoreGenomeAlignmentResult(alignment);
    }

    /// <summary>
    /// Summarise accessory clusters (present in &gt;1 but &lt; all genomes) with
    /// genome membership and frequency.
    /// </summary>
    [McpServerTool(Name = "accessory_genes", Title = "Pan-genome — Accessory Genes", ReadOnly = true)]
    [Description("Summarise accessory clusters (present in >1 but not all genomes) with their genome membership and frequency = genomeCount / totalGenomes.")]
    public static AccessoryGenesResult AccessoryGenes(
        [Description("All gene clusters.")]
        IReadOnlyList<PanGenomeAnalyzer.GeneCluster> clusters,
        [Description("Total number of genomes in the analysis.")] int totalGenomes)
    {
        var items = PanGenomeAnalyzer.AnalyzeAccessoryGenes(clusters, totalGenomes)
            .Select(t => new AccessoryGeneItem(t.ClusterId, t.GenomesWithGene.ToList(), t.Frequency))
            .ToList();
        return new AccessoryGenesResult(items);
    }

    /// <summary>
    /// List, per genome, the cluster ids that occur only in that genome
    /// (singleton accessory genes).
    /// </summary>
    [McpServerTool(Name = "find_genome_specific_genes", Title = "Pan-genome — Genome-Specific Genes", ReadOnly = true)]
    [Description("For each genome, list the cluster ids that occur only in that genome (singleton accessory clusters).")]
    public static GenomeSpecificGenesResult FindGenomeSpecificGenes(
        [Description("Genomes (id + ordered list of genes).")] IReadOnlyList<GenomeInput> genomes,
        [Description("Gene clusters covering the supplied genomes.")]
        IReadOnlyList<PanGenomeAnalyzer.GeneCluster> clusters)
    {
        var dict = ToGenomesDict(genomes);
        var items = PanGenomeAnalyzer.FindGenomeSpecificGenes(dict, clusters)
            .Select(t => new GenomeSpecificGeneItem(t.GenomeId, t.UniqueGeneIds.ToList()))
            .ToList();
        return new GenomeSpecificGenesResult(items);
    }

    /// <summary>
    /// Pick phylogenetic-marker clusters from the core set: single-copy core clusters
    /// (present in all <paramref name="totalGenomes"/> genomes with exactly one gene per
    /// genome) that contain at least one parsimony-informative site, ranked by descending
    /// parsimony-informative-site count and capped at <paramref name="maxMarkers"/>
    /// (Ding et al. 2018, panX; Page et al. 2015, Roary).
    /// </summary>
    [McpServerTool(Name = "select_phylogenetic_markers", Title = "Pan-genome — Select Phylogenetic Markers", ReadOnly = true)]
    [Description("Pick phylogenetic markers: single-copy core clusters (present in all genomes with exactly one gene each) whose aligned members have >= 1 parsimony-informative site, ranked by descending parsimony-informative-site count, capped at maxMarkers.")]
    public static SelectPhylogeneticMarkersResult SelectPhylogeneticMarkers(
        [Description("Genomes (id + ordered list of genes), used to recover each cluster's member sequences.")]
        IReadOnlyList<GenomeInput> genomes,
        [Description("Core gene clusters to filter (e.g. from core_gene_clusters).")]
        IReadOnlyList<PanGenomeAnalyzer.GeneCluster> coreClusters,
        [Description("Total number of genomes in the analysis.")] int totalGenomes,
        [Description("Maximum number of markers to return (default 100).")] int maxMarkers = 100,
        [Description("Alphabet that defines the character states of the informative-site count: 'auto' (default; IQ-TREE's detection), 'nucleotide' or 'protein'.")] string sequenceType = "auto")
    {
        var dict = ToGenomesDict(genomes);
        var markers = PanGenomeAnalyzer.SelectPhylogeneticMarkers(
            dict, coreClusters, totalGenomes, maxMarkers, aligner: null, ParseSequenceType(sequenceType)).ToList();
        return new SelectPhylogeneticMarkersResult(markers);
    }

    /// <summary>
    /// Centre-star multiple alignment of gene or protein sequences and its parsimony-informative sites; delegates to
    /// <see cref="PanGenomeAnalyzer.AlignGeneSequences"/> and
    /// <see cref="PanGenomeAnalyzer.CountParsimonyInformativeSites(IReadOnlyList{string}, PanGenomeAnalyzer.GeneSequenceType)"/>.
    /// </summary>
    [McpServerTool(Name = "align_gene_sequences", Title = "Pan-genome — Align Gene Sequences", ReadOnly = true)]
    [Description("Centre-star multiple alignment of the members of a gene cluster (the aligner of core_genome_alignment and select_phylogenetic_markers): centre = longest sequence, pairwise global alignment with affine gaps and BLASTN scores (proteins are scored by identity, not BLOSUM). Returns equal-length rows in input order and the number of parsimony-informative columns. With alignedInput=true the sequences are already aligned and only the columns are counted.")]
    public static AlignGeneSequencesResult AlignGeneSequences(
        [Description("Sequences (gaps '-' and '.' are removed before aligning).")] IReadOnlyList<string> sequences,
        [Description("Alphabet of the informative-site count: 'auto' (default; IQ-TREE's detection), 'nucleotide' or 'protein'.")] string sequenceType = "auto",
        [Description("Sequences are already aligned (equal length): do not realign (default false).")] bool alignedInput = false)
    {
        if (sequences is null || sequences.Count == 0)
            throw new ArgumentException("At least one sequence is required", nameof(sequences));
        if (sequences.Any(s => s is null))
            throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (alignedInput && sequences.Any(s => s.Length != sequences[0].Length))
            throw new ArgumentException("Aligned sequences must have equal length", nameof(sequences));

        var type = ParseSequenceType(sequenceType);
        var rows = alignedInput ? sequences : PanGenomeAnalyzer.AlignGeneSequences(sequences);
        return new AlignGeneSequencesResult(rows, PanGenomeAnalyzer.CountParsimonyInformativeSites(rows, type));
    }

    #endregion

    #region Helpers

    // An argument that cannot affect the result is rejected instead of being ignored silently.
    private static void RejectUnused(bool given, string parameter, string requirement)
    {
        if (given)
            throw new ArgumentException($"{parameter} {requirement}.", parameter);
    }

    private static PanGenomeAnalyzer.GeneSequenceType ParseSequenceType(string? sequenceType)
        => sequenceType?.ToLowerInvariant() switch
        {
            "auto" => PanGenomeAnalyzer.GeneSequenceType.Auto,
            "nucleotide" => PanGenomeAnalyzer.GeneSequenceType.Nucleotide,
            "protein" => PanGenomeAnalyzer.GeneSequenceType.Protein,
            _ => throw new ArgumentException(
                $"Unknown sequenceType '{sequenceType}'; expected 'auto', 'nucleotide' or 'protein'.", nameof(sequenceType)),
        };

    // The presence/absence rows of the pan-genome estimators: supplied, or clustered from the genomes.
    private static IReadOnlyList<PanGenomeAnalyzer.GenePresenceRow> PresenceMatrix(
        IReadOnlyList<GenomeInput>? genomes,
        IReadOnlyList<PresenceAbsenceRowInput>? presenceAbsence,
        double identityThreshold,
        string sequenceType,
        bool emulateCdHitWordFilter,
        bool compareBothStrands)
    {
        var type = ParseSequenceType(sequenceType);
        if ((genomes is null) == (presenceAbsence is null))
            throw new ArgumentException("Give either genomes or presenceAbsence", nameof(genomes));

        if (presenceAbsence is not null)
        {
            const string needs = "needs genomes (presenceAbsence rows are already clustered)";
            RejectUnused(identityThreshold != 0.9, nameof(identityThreshold), needs);
            RejectUnused(type != PanGenomeAnalyzer.GeneSequenceType.Auto, nameof(sequenceType), needs);
            RejectUnused(emulateCdHitWordFilter, nameof(emulateCdHitWordFilter), needs);
            RejectUnused(!compareBothStrands, nameof(compareBothStrands), needs);

            if (presenceAbsence.Select(r => r.GenomeId).Distinct(StringComparer.Ordinal).Count() != presenceAbsence.Count)
                throw new ArgumentException("Genome ids of presenceAbsence must be unique", nameof(presenceAbsence));
            var rows = new List<PanGenomeAnalyzer.GenePresenceRow>(presenceAbsence.Count);
            foreach (var row in presenceAbsence)
            {
                var presence = new Dictionary<string, bool>(StringComparer.Ordinal);
                foreach (var item in row.GenePresence)
                {
                    if (!presence.TryAdd(item.ClusterId, item.Present))
                        throw new ArgumentException(
                            $"Cluster '{item.ClusterId}' is repeated in genome '{row.GenomeId}'.", nameof(presenceAbsence));
                }

                rows.Add(new PanGenomeAnalyzer.GenePresenceRow(
                    row.GenomeId, presence, presence.Count, presence.Count(kv => kv.Value)));
            }

            return rows;
        }

        return PanGenomeAnalyzer.ClusterPresenceAbsence(
            ToGenomesDict(genomes!), identityThreshold, type, emulateCdHitWordFilter, compareBothStrands);
    }

    private static Seqeron.Genomics.Metagenomics.TaxonomyTree ToTaxonomyTree(
        IReadOnlyList<TaxonNodeInput> nodes)
    {
        var taxa = nodes.Select(n =>
            new Seqeron.Genomics.Metagenomics.TaxonNode(n.Id, n.Name, n.Rank, n.ParentId));
        return new Seqeron.Genomics.Metagenomics.TaxonomyTree(taxa);
    }

    private static List<AbundanceItem> ToAbundanceList(IReadOnlyDictionary<string, double> dict)
    {
        var list = new List<AbundanceItem>(dict.Count);
        foreach (var kv in dict)
            list.Add(new AbundanceItem(kv.Key, kv.Value));
        return list;
    }

    private static Dictionary<string, double> ToAbundanceDict(IReadOnlyList<AbundanceItem> items)
    {
        var dict = new Dictionary<string, double>(items.Count);
        foreach (var item in items)
        {
            if (!dict.TryAdd(item.Name, item.Fraction))
                throw new ArgumentException($"Duplicate species name '{item.Name}' in an abundance vector.", nameof(items));
        }
        return dict;
    }

    private static Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>> ToGenomesDict(
        IReadOnlyList<GenomeInput> genomes)
    {
        var dict = new Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>(genomes.Count);
        foreach (var g in genomes)
        {
            var genes = g.Genes.Select(x => (x.GeneId, x.Sequence)).ToList();
            dict[g.GenomeId] = genes;
        }
        return dict;
    }

    #endregion
}
