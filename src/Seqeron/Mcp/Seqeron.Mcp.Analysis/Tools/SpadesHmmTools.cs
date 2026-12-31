using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Mcp.Analysis.Tools;

/// <summary>One record of <c>gene_clusters.fasta</c>.</summary>
public record SpadesGeneClusterItem(string Name, string Sequence, int Cluster, int Candidate, int Domains, string Gfa);

/// <summary>One accepted domain alignment: broken scaffold, model and nucleotide range.</summary>
public record SpadesDomainMatchItem(string Contig, string Model, int Start, int End);

/// <summary>Result of <c>assemble_spades_hmm</c>.</summary>
public record SpadesHmmToolResult(
    string[] Contigs, string[] Scaffolds, SpadesGeneClusterItem[] GeneClusters, string HmmStatistics, string DomainGraphDot, SpadesDomainMatchItem[] Matches);

public partial class AnalysisTools
{
    [McpServerTool(Name = "assemble_spades_hmm", Title = "Assembly — SPAdes HMM-guided (--custom-hmms / --corona / --bio) Gene Clusters", ReadOnly = true)]
    [Description("Assemble reads as SPAdes 3.15.5 and order protein domains found in the assembly into gene clusters, as `spades.py --custom-hmms`, `--corona` (coronaSPAdes) and `--bio` (biosyntheticSPAdes) do: the final scaffolds, broken at gaps, are searched in six frames with the HMMER3 profiles (--cut_ga, Z = 3 x broken scaffolds), the hits become a domain graph (edges from the scaffolds and from short assembly-graph paths) and every path through it is written out. Returns contigs, scaffolds, the records of gene_clusters.fasta, hmm_statistics.txt, domain_graph.dot, the bgc_in_gfa subgraph of every cluster record and the domain matches. The library ships no HMMs: pass the profiles of your choice (for example the files of a SPAdes installation). In memory and single-threaded: for small to medium datasets.")]
    public static SpadesHmmToolResult AssembleSpadesHmm(
        [Description("Reads of one library: consecutive mates (read 2i, read 2i + 1) when insertSize is given, unpaired reads otherwise.")] string[] reads,
        [Description("Text of the HMMER3 ASCII profiles (amino-acid or DNA, calibrated; several profiles each ending with //). Models without a GA line report every hit of score >= 0. May be empty when proteinQueries or dnaQueries is given.")] string? hmmText = null,
        [Description("Library insert size of the paired reads (only checked; SPAdes estimates it). Omitted = unpaired reads.")] double? insertSize = null,
        [Description("custom (default, --custom-hmms), corona (--corona: rnaSPAdes-viral assembly, --rnaviral) or bio (--bio: metaSPAdes assembly; component_size_part 1, copy numbers from coverage, orderings start at tips).")] string hmmMode = "custom",
        [Description("Assembly mode for hmmMode custom: default, sc, isolate, meta, plasmid, metaplasmid, metaviral, rnaviral or rna. Not with corona or bio.")] string? assemblyMode = null,
        [Description("Strictly increasing odd k sizes (each >= 3); omitted = the choice of spades.py for the mode.")] int[]? kSizes = null,
        [Description("spades.py --careful (not in meta, rnaviral or rna modes).")] bool careful = false,
        [Description("Protein query sequences in FASTA (a --custom-hmms .aa file): each record becomes a single-sequence model (BLOSUM62, gap open 0.1, extend 0.4).")] string? proteinQueries = null,
        [Description("DNA query sequences in FASTA (a --custom-hmms .fa / .fna file): each record becomes a single-sequence DNA model (DNA1) searched on both strands.")] string? dnaQueries = null)
    {
        if (reads is null || reads.Length == 0)
            throw new ArgumentException("At least one read is required", nameof(reads));
        if (string.IsNullOrWhiteSpace(hmmText) && string.IsNullOrWhiteSpace(proteinQueries) && string.IsNullOrWhiteSpace(dnaQueries))
            throw new ArgumentException("Profile text cannot be null or empty", nameof(hmmText));
        if (insertSize is { } size && (!double.IsFinite(size) || size <= 0 || reads.Length % 2 != 0))
            throw new ArgumentException("insertSize must be positive and paired reads must come as consecutive mates", nameof(insertSize));

        var kind = hmmMode?.Trim().ToUpperInvariant();
        if (kind is not ("CUSTOM" or "CORONA" or "BIO"))
            throw new ArgumentException("hmmMode must be 'custom', 'corona' or 'bio'", nameof(hmmMode));
        if (kind != "CUSTOM" && assemblyMode is not null)
            throw new ArgumentException("assemblyMode applies to hmmMode custom only", nameof(assemblyMode));
        var mode = kind switch
        {
            "CORONA" => SpadesAssemblyMode.RnaViral,
            "BIO" => SpadesAssemblyMode.Meta,
            _ => ParseHmmAssemblyMode(assemblyMode),
        };
        var libraries = insertSize is { } insert ? new List<SpadesPairedLibrary> { new(insert) } : new List<SpadesPairedLibrary>();

        try
        {
            var matcher = BuildSpadesMatcher(hmmText, proteinQueries, dnaQueries);
            var result = SequenceAssembler.AssembleDeBruijnSpadesHmm(reads, libraries, matcher, kSizes, mode,
                kind == "BIO" ? SpadesDomainOptions.Bio : SpadesDomainOptions.Default, careful);
            var domains = result.Domains;
            return new SpadesHmmToolResult(
                result.Assembly.Contigs.Select(c => c.Sequence).ToArray(),
                result.Assembly.Scaffolds.Select(c => c.Sequence).ToArray(),
                domains.GeneClusters.Select(c => new SpadesGeneClusterItem(c.Name, c.Sequence, c.Cluster, c.Candidate, c.Domains, c.Gfa)).ToArray(),
                domains.HmmStatistics, domains.DomainGraphDot,
                domains.Matches.Select(m => new SpadesDomainMatchItem(m.Contig, m.Model, m.Start, m.End)).ToArray());
        }
        catch (Exception e) when (e is FormatException or InvalidOperationException or NotSupportedException)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }
    }

    private static Plan7SpadesDomainMatcher BuildSpadesMatcher(string? hmmText, string? proteinQueries, string? dnaQueries)
    {
        var profiles = new List<Plan7ProfileHmm>();
        if (!string.IsNullOrWhiteSpace(hmmText))
        {
            using var reader = new StringReader(hmmText);
            profiles.AddRange(Plan7ProfileHmm.ParseAll(reader, allowNucleotide: true));
        }

        if (!string.IsNullOrWhiteSpace(proteinQueries))
            profiles.AddRange(Plan7SpadesDomainMatcher.BuildQueryProfiles(proteinQueries, nucleotide: false));
        if (!string.IsNullOrWhiteSpace(dnaQueries))
            profiles.AddRange(Plan7SpadesDomainMatcher.BuildQueryProfiles(dnaQueries, nucleotide: true));
        return new Plan7SpadesDomainMatcher(profiles);
    }

    private static SpadesAssemblyMode ParseHmmAssemblyMode(string? mode) => mode?.Trim().ToUpperInvariant() switch
    {
        null or "" or "DEFAULT" => SpadesAssemblyMode.Default,
        "SC" => SpadesAssemblyMode.SingleCell,
        "ISOLATE" => SpadesAssemblyMode.Isolate,
        "META" => SpadesAssemblyMode.Meta,
        "PLASMID" => SpadesAssemblyMode.Plasmid,
        "METAPLASMID" => SpadesAssemblyMode.MetaPlasmid,
        "METAVIRAL" => SpadesAssemblyMode.MetaViral,
        "RNAVIRAL" => SpadesAssemblyMode.RnaViral,
        "RNA" => SpadesAssemblyMode.Rna,
        _ => throw new ArgumentException("assemblyMode must be default, sc, isolate, meta, plasmid, metaplasmid, metaviral, rnaviral or rna", nameof(mode)),
    };
}
