using System.Text.Json;
using Seqeron.Mcp.Tests.Contracts;
using NUnit.Framework;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// Real-server (stdio) contract of the epigenetics tools of Seqeron.Mcp.Annotation (batch B15,
/// <c>EpigeneticsAnalyzer*</c> / <c>EpigeneticAge</c> and the AIMER wrappers): the server process starts, lists the
/// documented tools and inputs, and every documented example returns a result that conforms to the documented
/// <c>outputSchema</c>. Tools of other batches that share the server are not part of this fixture.
/// </summary>
[TestFixture]
public sealed class StdioServerContractTests : StdioServerContractTestsBase
{
    private static readonly HashSet<string> EpigeneticsTools = new(StringComparer.Ordinal)
    {
        "aimer_bin_extension", "aimer_get_amr", "aimer_get_bin", "align_bisulfite_read_pairs", "align_bisulfite_reads",
        "annotate_dmrs", "annotate_histone_modifications", "binarize_chromatin_reads", "binarize_read_counts",
        "bisulfite_mbias", "bmiq_calibrate", "call_hmmratac", "call_peaks", "chromatin_browser_bed",
        "chromatin_neighborhood_enrichment", "chromatin_overlap_enrichment", "compare_bedgraphs",
        "compare_chromatin_models", "convert_gene_table", "cpg_observed_expected", "epigenetic_age",
        "dnam_telomere_length", "grimage", "grimage_acceleration", "dunedin_pace", "zhang_epigenetic_age",
        "epigenetic_age_cohort", "eval_chromatin_subset", "find_accessible_regions", "find_cpg_islands",
        "find_cpg_sites", "find_dmrs", "find_methylation_sites", "fisher_exact_test", "get_methylation_context",
        "horvath_anti_transform", "hybrid_impute_clock_matrix", "impute_knn", "learn_chromatin_model", "load_chromatin_binary_files",
        "merge_chromatin_binary", "merge_methylation_strands", "filter_methylation_by_coverage", "normalize_methylation_coverage", "methylation_from_bisulfite",
        "methylation_from_bisulfite_read_pairs", "methylation_from_bisulfite_reads", "methylation_profile",
        "parse_alignment_reads", "phenotypic_age", "predict_chromatin_state", "predict_imprinted_genes",
        "predict_imprinted_genes_from_allele_counts", "predict_roadmap_chromatin_state", "prune_chromatin_states",
        "refine_peak_summits", "reorder_chromatin_model",
        "filter_duplicate_reads", "random_sample_reads", "predict_fragment_size", "pileup_reads", "bedgraph_operate",
        "combine_bedgraph_replicates", "differential_peaks", "call_variants_in_peaks", "deduplicate_bisulfite_alignments", "filter_non_converted_reads", "bismark_bedgraph", "nome_filtering", "bismark_cytosine_report", "bismark_methylation_calls", "bismark_methylation_extractor_files", "format_bismark_sam", "bismark_alignment_report", "bismark_nucleotide_coverage", "convert_bismark_genome", "bismark_summary_report", "add_md_tags", "segment_chromatin_states", "simulate_bisulfite_conversion",
    };

    protected override string ServerAssemblyName => "Seqeron.Mcp.Annotation";

    protected override string DocsFolder => "annotation";

    protected override bool IncludesTool(string name) => EpigeneticsTools.Contains(name);

    [Test]
    public async Task EvalChromatinSubset_StateWithoutBins_IsNullInNormalizedNotASerializationError()
    {
        // ChromHMM EvalSubset divides each confusion row by its sum: state 2 has no bin, so its row is 0/0 (NaN in the jar, printed as U+FFFD by Java DecimalFormat).
        var r = await CallAsync("eval_chromatin_subset", new
        {
            model = TwoMarkThreeStateModel,
            sequences = new[] { new { bins = new[] { new[] { 1, 1 }, new[] { 1, 0 }, new[] { 0, 1 }, new[] { 0, 0 } }, states = new[] { 1, 1, 3, 3 } } },
            includeMarks = "10",
        });

        var normalized = r.GetProperty("normalized");
        Assert.Multiple(() =>
        {
            Assert.That(normalized[1].EnumerateArray().Select(v => v.ValueKind), Is.All.EqualTo(JsonValueKind.Null));
            Assert.That(normalized[0].EnumerateArray().Sum(v => v.GetDouble()), Is.EqualTo(1.0).Within(1e-12));
            Assert.That(r.GetProperty("text").GetString(), Does.Contain("E2\t\uFFFD\t\uFFFD\t\uFFFD"));
        });
    }

    private const string TwoMarkThreeStateModel = "3\t2\tE\t-1.0\t1\nprobinit\t1\t0.5\nprobinit\t2\t0.3\nprobinit\t3\t0.2\n"
        + "transitionprobs\t1\t1\t0.8\ntransitionprobs\t1\t2\t0.1\ntransitionprobs\t1\t3\t0.1\n"
        + "transitionprobs\t2\t1\t0.1\ntransitionprobs\t2\t2\t0.8\ntransitionprobs\t2\t3\t0.1\n"
        + "transitionprobs\t3\t1\t0.1\ntransitionprobs\t3\t2\t0.1\ntransitionprobs\t3\t3\t0.8\n"
        + "emissionprobs\t1\t0\tm1\t0\t0.1\nemissionprobs\t1\t0\tm1\t1\t0.9\nemissionprobs\t1\t1\tm2\t0\t0.1\nemissionprobs\t1\t1\tm2\t1\t0.9\n"
        + "emissionprobs\t2\t0\tm1\t0\t0.1\nemissionprobs\t2\t0\tm1\t1\t0.9\nemissionprobs\t2\t1\tm2\t0\t0.2\nemissionprobs\t2\t1\tm2\t1\t0.8\n"
        + "emissionprobs\t3\t0\tm1\t0\t0.9\nemissionprobs\t3\t0\tm1\t1\t0.1\nemissionprobs\t3\t1\tm2\t0\t0.9\nemissionprobs\t3\t1\tm2\t1\t0.1\n";
}
