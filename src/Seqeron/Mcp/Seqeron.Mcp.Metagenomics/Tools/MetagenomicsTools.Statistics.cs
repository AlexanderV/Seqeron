using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// Pathway enrichment, rank tests and Bracken re-estimation: bindings only, the computation is MetagenomicsAnalyzer's.
public partial class MetagenomicsTools
{
    /// <summary>Hypergeometric over-representation analysis of a gene set over caller-supplied pathways.</summary>
    [McpServerTool(Name = "find_pathway_enrichment", Title = "Metagenomics — Pathway Enrichment", ReadOnly = true)]
    [Description("Hypergeometric over-representation analysis of a query gene set over pathways: per pathway P(X >= overlap), the adjusted p-value (R p.adjust method, default BH) and the Storey q-value (qvalue). Pathways without a query gene are not tested (adjustedPValue and qValue 1) unless correctOverAllPathways. qValue is null when qvalue cannot estimate pi0.")]
    public static PathwayEnrichmentResult FindPathwayEnrichment(
        [Description("Query gene ids (compared case-sensitively).")] IReadOnlyList<string> queryGenes,
        [Description("Pathways (pathway id + member gene ids; unique ids).")] IReadOnlyList<PathwayInput> pathways,
        [Description("Background gene universe; omitted or empty = the union of all pathway members.")] IReadOnlyList<string>? backgroundGenes = null,
        [Description("Smallest pathway size (within the background) reported (default 0; clusterProfiler uses 10).")] int minPathwaySize = 0,
        [Description("Largest pathway size reported (default unlimited; clusterProfiler uses 500).")] int maxPathwaySize = int.MaxValue,
        [Description("Intersect a supplied background with the annotated genes, as clusterProfiler enricher (default false).")] bool restrictBackgroundToAnnotated = false,
        [Description("Correct over every reported pathway, also those without a query gene, as GOATOOLS (default false).")] bool correctOverAllPathways = false,
        [Description("Adjustment, R p.adjust names: \"BH\" (default), \"bonferroni\", \"holm\", \"hochberg\", \"hommel\", \"BY\" or \"none\".")] string pAdjustMethod = "BH",
        [Description("pi0 of the q-values: \"fixed\" (lambda = 0.05, clusterProfiler; default), \"smoother\" (qvalue default) or \"bootstrap\".")] string pi0Method = "fixed")
    {
        var database = ToPathwayDatabase(pathways);

        var options = new MetagenomicsAnalyzer.PathwayEnrichmentOptions(
            minPathwaySize, maxPathwaySize, restrictBackgroundToAnnotated, correctOverAllPathways)
        {
            PAdjustMethod = ParsePAdjust(pAdjustMethod),
            Pi0Method = pi0Method.ToLowerInvariant() switch
            {
                "fixed" => MetagenomicsAnalyzer.PathwayPi0Method.FixedLambda,
                "smoother" => MetagenomicsAnalyzer.PathwayPi0Method.Smoother,
                "bootstrap" => MetagenomicsAnalyzer.PathwayPi0Method.Bootstrap,
                _ => throw new ArgumentException($"Unknown pi0Method '{pi0Method}'.", nameof(pi0Method))
            }
        };

        var items = MetagenomicsAnalyzer.FindPathwayEnrichment(queryGenes, database, backgroundGenes, options)
            .Select(r => new PathwayEnrichmentItem(r.Pathway, r.Overlap, r.PathwaySize, r.QuerySize, r.BackgroundSize,
                r.PValue, r.AdjustedPValue, double.IsNaN(r.QValue) ? null : r.QValue))
            .ToList();
        return new PathwayEnrichmentResult(items);
    }

    /// <summary>GOseq: pathway over-representation corrected for gene-length (selection) bias.</summary>
    [McpServerTool(Name = "find_length_biased_pathway_enrichment", Title = "Metagenomics — Length-Bias Corrected Pathway Enrichment (GOseq)", ReadOnly = true)]
    [Description("GOseq (Young et al. 2010) pathway over-representation correcting for gene-length (or other) selection bias, as the R package goseq: monotone spline probability weighting function over the gene universe, then Wallenius noncentral hypergeometric (default), weighted resampling or plain hypergeometric test per pathway. Returns over- and under-representation p-values and the adjusted over-representation p-value (default BH).")]
    public static LengthBiasedEnrichmentResult FindLengthBiasedPathwayEnrichment(
        [Description("Selected genes of interest (e.g. differentially abundant); ids absent from geneLengths are ignored.")] IReadOnlyList<string> selectedGenes,
        [Description("Pathways (pathway id + member gene ids; unique ids).")] IReadOnlyList<PathwayInput> pathways,
        [Description("The whole assayed gene universe with each gene's length or other bias value (null when unknown); unique ids.")] IReadOnlyList<GeneLengthInput> geneLengths,
        [Description("\"wallenius\" (default), \"sampling\" or \"hypergeometric\" (ignores length).")] string method = "wallenius",
        [Description("Keep genes without any pathway in the null population (goseq use_genes_without_cat, default false).")] bool useGenesWithoutCategory = false,
        [Description("Random gene sets for \"sampling\" (default 2000).")] int replicates = 2000,
        [Description("Seed for \"sampling\" (default 1).")] int seed = 1,
        [Description("Adjustment, R p.adjust names: \"BH\" (default), \"bonferroni\", \"holm\", \"hochberg\", \"hommel\", \"BY\" or \"none\".")] string pAdjustMethod = "BH")
    {
        var lengths = new Dictionary<string, double>(geneLengths.Count, StringComparer.Ordinal);
        foreach (var gene in geneLengths)
        {
            if (!lengths.TryAdd(gene.Gene, gene.Length ?? double.NaN))
                throw new ArgumentException($"Duplicate gene '{gene.Gene}'.", nameof(geneLengths));
        }

        var options = new MetagenomicsAnalyzer.LengthBiasOptions
        {
            Method = method.ToLowerInvariant() switch
            {
                "wallenius" => MetagenomicsAnalyzer.LengthBiasMethod.Wallenius,
                "sampling" => MetagenomicsAnalyzer.LengthBiasMethod.Sampling,
                "hypergeometric" => MetagenomicsAnalyzer.LengthBiasMethod.Hypergeometric,
                _ => throw new ArgumentException($"Unknown method '{method}'.", nameof(method))
            },
            UseGenesWithoutCategory = useGenesWithoutCategory,
            Replicates = replicates,
            Seed = seed,
            PAdjustMethod = ParsePAdjust(pAdjustMethod)
        };

        bool sampling = options.Method == MetagenomicsAnalyzer.LengthBiasMethod.Sampling;
        RejectUnused(!sampling && replicates != 2000, nameof(replicates), "needs method sampling");
        RejectUnused(!sampling && seed != 1, nameof(seed), "needs method sampling");

        var items = MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased(selectedGenes, ToPathwayDatabase(pathways), lengths, options)
            .Select(r => new LengthBiasedEnrichmentItem(r.Pathway, r.Overlap, r.PathwaySize, r.QuerySize, r.BackgroundSize,
                r.PValue, r.UnderRepresentedPValue, r.AdjustedPValue))
            .ToList();
        return new LengthBiasedEnrichmentResult(items);
    }

    private static Dictionary<string, IReadOnlyCollection<string>> ToPathwayDatabase(IReadOnlyList<PathwayInput> pathways)
    {
        var database = new Dictionary<string, IReadOnlyCollection<string>>(pathways.Count);
        foreach (var pathway in pathways)
        {
            if (!database.TryAdd(pathway.PathwayId, pathway.Genes))
                throw new ArgumentException($"Duplicate pathway id '{pathway.PathwayId}'.", nameof(pathways));
        }
        return database;
    }

    private static PAdjustMethod ParsePAdjust(string pAdjustMethod) => pAdjustMethod.ToUpperInvariant() switch
    {
        "BH" or "FDR" => PAdjustMethod.BenjaminiHochberg,
        "BY" => PAdjustMethod.BenjaminiYekutieli,
        "BONFERRONI" => PAdjustMethod.Bonferroni,
        "HOLM" => PAdjustMethod.Holm,
        "HOCHBERG" => PAdjustMethod.Hochberg,
        "HOMMEL" => PAdjustMethod.Hommel,
        "NONE" => PAdjustMethod.None,
        _ => throw new ArgumentException($"Unknown pAdjustMethod '{pAdjustMethod}'.", nameof(pAdjustMethod))
    };

    /// <summary>Mann-Whitney U (Wilcoxon rank-sum) test of two samples.</summary>
    [McpServerTool(Name = "mann_whitney_u", Title = "Metagenomics — Mann-Whitney U Test", ReadOnly = true)]
    [Description("Mann-Whitney U (Wilcoxon rank-sum) test of two independent samples, as scipy.stats.mannwhitneyu: U1, U2, normal score z (|z| for two-sided, signed for one-sided) and p-value.")]
    public static MetagenomicsAnalyzer.MannWhitneyResult MannWhitneyU(
        [Description("First sample (non-empty).")] IReadOnlyList<double> group1,
        [Description("Second sample (non-empty).")] IReadOnlyList<double> group2,
        [Description("\"two-sided\" (default), \"greater\" (group1 tends to be larger) or \"less\".")] string alternative = "two-sided",
        [Description("\"auto\" (default: exact when a sample has at most 8 values and there are no ties), \"exact\" or \"asymptotic\".")] string method = "auto",
        [Description("Continuity correction of the normal approximation (default true).")] bool useContinuityCorrection = true)
        => MetagenomicsAnalyzer.MannWhitneyU(group1, group2, ParseAlternative(alternative), useContinuityCorrection,
            ParseRankTestMethod(method));

    /// <summary>Per-taxon Mann-Whitney U test between two groups of samples with BH adjustment.</summary>
    [McpServerTool(Name = "find_significant_taxa", Title = "Metagenomics — Significant Taxa", ReadOnly = true)]
    [Description("Per-taxon Mann-Whitney U test between two sample groups (taxon absent from a sample = 0): U (larger of U1, U2), z, p-value, Benjamini-Hochberg adjusted p-value and a significance flag, ordered by p-value.")]
    public static FindSignificantTaxaResult FindSignificantTaxa(
        [Description("Per-sample abundance vectors.")] IReadOnlyList<AbundanceSample> profiles,
        [Description("Group (1 or 2) of each profile, same order.")] IReadOnlyList<int> groups,
        [Description("Significance threshold (default 0.05).")] double pThreshold = 0.05,
        [Description("\"two-sided\" (default), \"greater\" (more abundant in group 1) or \"less\".")] string alternative = "two-sided",
        [Description("\"auto\" (default), \"exact\" or \"asymptotic\".")] string method = "auto",
        [Description("Continuity correction of the normal approximation (default true).")] bool useContinuityCorrection = true,
        [Description("Judge significance on the adjusted p-value instead of the raw one (default false).")] bool useAdjustedPValue = false)
    {
        var maps = profiles.Select(s => (IReadOnlyDictionary<string, double>)ToAbundanceDict(s.Items)).ToList();
        var items = MetagenomicsAnalyzer.FindSignificantTaxa(maps, groups, ParseAlternative(alternative), pThreshold,
                useContinuityCorrection, ParseRankTestMethod(method), useAdjustedPValue)
            .ToList();
        return new FindSignificantTaxaResult(items);
    }

    /// <summary>Bracken k-mer distribution of a database (<c>bracken-build</c>).</summary>
    [McpServerTool(Name = "build_bracken_distribution", Title = "Metagenomics — Build Bracken K-mer Distribution", ReadOnly = true)]
    [Description("Build the Bracken k-mer distribution of a Kraken database (bracken-build): every read-length window of every reference genome is classified as Kraken would classify that read; per (classified taxon, genome taxon) the number of windows and the genome's total.")]
    public static BrackenDistributionResult BuildBrackenDistribution(
        [Description("The database's reference sequences (taxon id + nucleotide sequence).")] IReadOnlyList<ReferenceGenomeInput> referenceGenomes,
        [Description("Canonical-k-mer→taxon-id database built from them (build_kmer_database).")] IReadOnlyList<KmerDatabaseEntry> kmerDatabase,
        [Description("Taxonomy tree nodes (id, name, rank, parent id); the root is self-parented.")] IReadOnlyList<TaxonNodeInput> taxonomy,
        [Description("k-mer length of the database (default 31).")] int k = 31,
        [Description("Read length of the samples to be re-estimated, >= k (default 100).")] int readLength = 100)
    {
        var database = new Dictionary<string, int>(kmerDatabase.Count);
        foreach (var entry in kmerDatabase)
            database[entry.Kmer] = entry.TaxonId;
        var entries = MetagenomicsAnalyzer.BuildBrackenKmerDistribution(
            referenceGenomes.Select(g => (g.TaxonId, g.Sequence)), database, ToTaxonomyTree(taxonomy), k, readLength);
        return new BrackenDistributionResult(entries);
    }

    /// <summary>Bracken abundance re-estimation (<c>est_abundance.py</c>).</summary>
    [McpServerTool(Name = "estimate_bracken_abundance", Title = "Metagenomics — Bracken Abundance Re-estimation", ReadOnly = true)]
    [Description("Bracken (est_abundance.py) re-estimation: reads Kraken left above the target level are redistributed to the taxa below by Bayes' rule over the database's k-mer distribution. Supply exactly one of kmerDistribution (from build_bracken_distribution) or kmerDistributionText (the content of a database<L>mers.kmer_distrib file).")]
    public static MetagenomicsAnalyzer.BrackenResult EstimateBrackenAbundance(
        [Description("Reads Kraken assigned directly to each taxon (not clade counts); unique taxon ids.")] IReadOnlyList<TaxonReadCount> directReads,
        [Description("Taxonomy tree nodes (id, name, rank, parent id); the root is self-parented.")] IReadOnlyList<TaxonNodeInput> taxonomy,
        [Description("K-mer distribution records.")] IReadOnlyList<MetagenomicsAnalyzer.BrackenKmerDistributionEntry>? kmerDistribution = null,
        [Description("Content of a Bracken kmer_distrib file (header line included).")] string? kmerDistributionText = null,
        [Description("Level code D, K, P, C, O, F, G, S, optionally with a sub-level number such as S1 (default S); \"auto\" = deepest level with at least threshold reads (bracken -e).")] string level = "S",
        [Description("Minimum clade reads of a taxon at the level (default 10).")] long threshold = 10)
    {
        if (kmerDistribution is null == kmerDistributionText is null)
            throw new ArgumentException("Supply exactly one of kmerDistribution or kmerDistributionText.", nameof(kmerDistribution));
        var reads = new Dictionary<int, long>(directReads.Count);
        foreach (var r in directReads)
        {
            if (!reads.TryAdd(r.TaxonId, r.Reads))
                throw new ArgumentException($"Duplicate taxon id {r.TaxonId}.", nameof(directReads));
        }

        IEnumerable<MetagenomicsAnalyzer.BrackenKmerDistributionEntry> distribution = kmerDistribution
            ?? MetagenomicsAnalyzer.ParseBrackenKmerDistribution(new StringReader(kmerDistributionText!));
        return MetagenomicsAnalyzer.EstimateBrackenAbundance(reads, ToTaxonomyTree(taxonomy), distribution,
            string.Equals(level, "auto", StringComparison.OrdinalIgnoreCase) ? null : level, threshold);
    }

    private static TestAlternative ParseAlternative(string alternative) => alternative.ToLowerInvariant() switch
    {
        "two-sided" => TestAlternative.TwoSided,
        "less" => TestAlternative.Less,
        "greater" => TestAlternative.Greater,
        _ => throw new ArgumentException($"Unknown alternative '{alternative}': use \"two-sided\", \"less\" or \"greater\".", nameof(alternative))
    };

    private static StatisticsHelper.RankTestMethod ParseRankTestMethod(string method) => method.ToLowerInvariant() switch
    {
        "auto" => StatisticsHelper.RankTestMethod.Auto,
        "exact" => StatisticsHelper.RankTestMethod.Exact,
        "asymptotic" => StatisticsHelper.RankTestMethod.Asymptotic,
        _ => throw new ArgumentException($"Unknown method '{method}': use \"auto\", \"exact\" or \"asymptotic\".", nameof(method))
    };
}
