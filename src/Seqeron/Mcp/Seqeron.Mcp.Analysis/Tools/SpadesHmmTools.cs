using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Alignment.Tools;
using static Seqeron.Mcp.Alignment.Tools.SpadesInputs;

namespace Seqeron.Mcp.Analysis.Tools;

/// <summary>One record of <c>gene_clusters.fasta</c>.</summary>
public record SpadesGeneClusterItem(string Name, string Sequence, int Cluster, int Candidate, int Domains, string Gfa);

/// <summary>One accepted domain alignment: broken scaffold, model and nucleotide range.</summary>
public record SpadesDomainMatchItem(string Contig, string Model, int Start, int End);

/// <summary>One file of the <c>spades.py</c> output directory (<c>outputFiles</c>).</summary>
public record SpadesHmmFileItem(string Name, string Content);

/// <summary>Result of <c>assemble_spades_hmm</c>.</summary>
public record SpadesHmmToolResult(
    string[] Contigs, string[] Scaffolds, SpadesGeneClusterItem[] GeneClusters, string HmmStatistics, string DomainGraphDot, SpadesDomainMatchItem[] Matches,
    [property: System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)] SpadesHmmFileItem[]? Files = null);

public partial class AnalysisTools
{
    [McpServerTool(Name = "assemble_spades_hmm", Title = "Assembly — SPAdes HMM-guided (--custom-hmms / --corona / --bio) Gene Clusters", ReadOnly = true)]
    [Description("Assemble reads as SPAdes 3.15.5 and order protein domains found in the assembly into gene clusters, as `spades.py --custom-hmms`, `--corona` (coronaSPAdes) and `--bio` (biosyntheticSPAdes) do: the final scaffolds, broken at gaps, are searched in six frames with the HMMER3 profiles (--cut_ga, Z = 3 x broken scaffolds), the hits become a domain graph (edges from the scaffolds and from short assembly-graph paths) and every path through it is written out. Returns contigs, scaffolds, the records of gene_clusters.fasta, hmm_statistics.txt, domain_graph.dot, the bgc_in_gfa subgraph of every cluster record and the domain matches. The library ships no HMMs: pass the profiles of your choice (for example the files of a SPAdes installation). In memory and single-threaded: for small to medium datasets.")]
    public static SpadesHmmToolResult AssembleSpadesHmm(
        [Description("Reads of one library: consecutive mates (read 2i, read 2i + 1) when insertSize is given (an even number of reads, as spades.py), unpaired reads otherwise.")] string[] reads,
        [Description("Text of the HMMER3 ASCII profiles (amino-acid or DNA, calibrated; several profiles each ending with //). Models without a GA line report every hit of score >= 0. May be empty when proteinQueries or dnaQueries is given.")] string? hmmText = null,
        [Description("Library insert size of the paired reads (only checked; SPAdes estimates it). Omitted = unpaired reads.")] double? insertSize = null,
        [Description("custom (default, --custom-hmms), corona (--corona: rnaSPAdes-viral assembly, --rnaviral) or bio (--bio: metaSPAdes assembly; component_size_part 1, copy numbers from coverage, orderings start at tips).")] string hmmMode = "custom",
        [Description("Assembly mode for hmmMode custom: default, sc, isolate, meta, plasmid, metaplasmid, metaviral, rnaviral or rna. Not with corona or bio.")] string? assemblyMode = null,
        [Description("Strictly increasing odd k sizes (each >= 3); omitted = the choice of spades.py for the mode.")] int[]? kSizes = null,
        [Description("spades.py --careful (not in isolate, meta, metaplasmid, metaviral, rnaviral or rna modes): the careful configuration and then the mismatch corrector on contigs and scaffolds; the domain search, gene clusters, statistics and graph are those of the uncorrected assembly, as in spades.py.")] bool careful = false,
        [Description("Protein query sequences in FASTA (a --custom-hmms .aa file): each record becomes a single-sequence model (BLOSUM62, gap open 0.1, extend 0.4).")] string? proteinQueries = null,
        [Description("DNA query sequences in FASTA (a --custom-hmms .fa / .fna file): each record becomes a single-sequence DNA model (DNA1) searched on both strands.")] string? dnaQueries = null,
        [Description("Read libraries over reads, instead of insertSize: {insertSize, insertSizeDeviation?, orientation? (fr default|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of all reads), type? (paired-end default|hq-mate-pairs|mate-pairs|single, with readIndices = its reads), separateSingleReads?}; reads of no library are unpaired (-s).")] SpadesLibraryInput[]? libraries = null,
        [Description("spades.py --cov-cutoff: off (default, omitted), auto or a positive coverage value (not in meta, rnaviral or rna modes).")] string? coverageCutoff = null,
        [Description("Contig and long-read libraries {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger, tslr, path-extend-contigs, fl-rna in rna mode)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger / --fl-rna and the tslr / path-extend-contigs libraries of a --dataset YAML file (contigs = the sequences, also for long reads). Not accepted without reads.")] SpadesContigLibraryInput[]? contigLibraries = null,
        [Description("spades.py --mismatch-correction: the corrector without the careful configuration (true), or --careful's configuration alone (false); omitted = as careful.")] bool? mismatchCorrection = null,
        [Description("Also return the spades.py output directory (default false): 'files' [{name, content}]: raw_contigs.fasta, raw_scaffolds.fasta, raw_scaffolds.paths, contigs.paths, scaffolds.fasta (the gene clusters, as spades.py names them in this mode), hmm_statistics.txt, domain_graph.dot, before_rr.fasta, assembly_graph.fastg, assembly_graph_with_scaffolds.gfa, assembly_graph_after_simplification.gfa (meta / bio: first_pe_contigs.fasta and strain_graph.gfa; rna: the transcript files keep their names) and bgc_in_gfa/<cluster>_<candidate>.gfa.")] bool outputFiles = false,
        [Description("spades.py --assembly-graph: the text of a GFA 1 file. The graph is loaded instead of constructed and simplified from the reads (which only give pair information): segments need sequences (raw coverage KC:i), links one common odd overlap k such as 55M; kSizes omitted = that k. With hmmMode bio / assemblyMode meta only one paired library.")] string? assemblyGraph = null,
        [Description("spades.py --read-cov-threshold (default 0 = off): the graph is built only from the reads whose median (k+1)-mer multiplicity is at least this.")] int readCovThreshold = 0)
    {
        RequireItems(reads);
        RequireItems(libraries);
        RequireItems(contigLibraries);
        if (reads is null || reads.Length == 0)
            throw new ArgumentException("At least one read is required", nameof(reads));
        if (string.IsNullOrWhiteSpace(hmmText) && string.IsNullOrWhiteSpace(proteinQueries) && string.IsNullOrWhiteSpace(dnaQueries))
            throw new ArgumentException("Profile text cannot be null or empty", nameof(hmmText));
        if (insertSize is not null && libraries is not null)
            throw new ArgumentException("Give insertSize (one library of consecutive mates) or libraries, not both", nameof(libraries));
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
        List<SpadesPairedLibrary> libs = libraries?.Select(l => ToSpadesLibrary(l, nameof(libraries))).ToList() ?? new();
        if (insertSize is { } insert)
            libs.Add(new SpadesPairedLibrary(insert));
        var cutoff = ParseCoverageCutoff(coverageCutoff);
        var contigs = ToContigLibraries(contigLibraries);

        try
        {
            var matcher = BuildSpadesMatcher(hmmText, proteinQueries, dnaQueries);
            var result = SequenceAssembler.AssembleDeBruijnSpadesHmm(reads, libs, matcher, kSizes, mode,
                kind == "BIO" ? SpadesDomainOptions.Bio : SpadesDomainOptions.Default, careful, cutoff, contigs, mismatchCorrection, outputFiles, assemblyGraph,
                SpadesSimplificationOptions.ForMode(mode, careful) with { ReadCoverageThreshold = readCovThreshold });
            var domains = result.Domains;
            return new SpadesHmmToolResult(
                result.Assembly.Contigs.Select(c => c.Sequence).ToArray(),
                result.Assembly.Scaffolds.Select(c => c.Sequence).ToArray(),
                domains.GeneClusters.Select(c => new SpadesGeneClusterItem(c.Name, c.Sequence, c.Cluster, c.Candidate, c.Domains, c.Gfa)).ToArray(),
                domains.HmmStatistics, domains.DomainGraphDot,
                domains.Matches.Select(m => new SpadesDomainMatchItem(m.Contig, m.Model, m.Start, m.End)).ToArray(),
                result.Files?.Files.Select(f => new SpadesHmmFileItem(f.Key, f.Value)).ToArray());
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
