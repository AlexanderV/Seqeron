using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>A read that is already aligned: the chromosome it lies on and the alignment (forward-reference start, strand, optional CIGAR) for bismark_methylation_calls.</summary>
public record BismarkPlacedReadDto(string Chromosome, BisulfiteReadDto Read, string? Name = null);

/// <summary>The XM:Z string of a single-end read; null unless the read aligned uniquely (Status = Unique).</summary>
public record BismarkReadCallDto(string Name, string Status, string? MethylationCall);

/// <summary>The XM:Z strings of both mates of a pair; null unless the pair aligned uniquely (Status = Unique).</summary>
public record BismarkPairCallDto(string Name, string Status, string? Mate1, string? Mate2);

/// <summary>Result of bismark_methylation_calls: Reads for single-end input (reads or placed reads), Pairs for paired-end input.</summary>
public record BismarkMethylationCallsResult(IReadOnlyList<BismarkReadCallDto>? Reads, IReadOnlyList<BismarkPairCallDto>? Pairs);

/// <summary>The aggregated calls of one cytosine in an extractor context file (1-based position).</summary>
public record BismarkCytosineCallsDto(string Chromosome, int Position, int Methylated, int Unmethylated);

/// <summary>One context file of the methylation extractor (CpG_context_*, CHG_context_*, CHH_context_*) as aggregated per-cytosine calls.</summary>
public record BismarkCallFileDto(string Name, IReadOnlyList<BismarkCytosineCallsDto> Calls);

/// <summary>Result of bismark_methylation_extractor_files: the context files in the order the extractor hands them to bismark2bedGraph (CpG, CHG, CHH; empty contexts omitted).</summary>
public record BismarkExtractorFilesResult(IReadOnlyList<BismarkCallFileDto> Files);

/// <summary>Result of add_md_tags: the SAM lines with the MD:Z tag of every mapped record.</summary>
public record AddMdTagsResult(IReadOnlyList<string> Lines);

/// <summary>MCP tools for the Bismark stages around the methylation extractor and for samtools calmd; every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    /// <summary>Bismark methylation_call: the XM:Z strings.</summary>
    [McpServerTool(Name = "bismark_methylation_calls", Title = "Epigenetics — Bismark XM:Z methylation call strings", ReadOnly = true)]
    [Description("The XM:Z methylation call string Bismark writes into the SAM line of an aligned read: one character per read base in forward-reference orientation, Z/z (CpG), X/x (CHG), H/h (CHH) for a methylated / unmethylated cytosine and '.' for every other base (and for a cytosine position that carries another base than C/T). Give exactly one input: reads (unaligned single-end reads, aligned like align_bisulfite_reads), pairs (unaligned pairs, aligned like align_bisulfite_read_pairs; returns the strings of both mates) or placedReads (reads that are already aligned: chromosome, 0-based start on the forward strand, strand, optional CIGAR). Reads that do not align uniquely get a null string and their status. The strings feed filter_non_converted_reads.")]
    public static BismarkMethylationCallsResult BismarkMethylationCalls(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Unaligned single-end reads (name, sequence, optional Phred+33 qualities)")] IReadOnlyList<BisulfiteReadInputDto>? reads = null,
        [Description("Unaligned read pairs (name, mate 1 and mate 2 sequences, optional qualities)")] IReadOnlyList<BisulfitePairInputDto>? pairs = null,
        [Description("Reads that are already aligned (chromosome, read with 0-based StartPosition on the forward strand, ReverseStrand, ComplementaryStrand, optional CIGAR)")] IReadOnlyList<BismarkPlacedReadDto>? placedReads = null,
        [Description("Library of the alignment (reads / pairs): Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Bismark --local (reads / pairs)")] bool local = false,
        [Description("Bismark --phred64-quals (reads / pairs)")] bool phred64 = false,
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local (reads / pairs)")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local (reads / pairs)")] double? scoreMinSlope = null)
    {
        int given = (reads is null ? 0 : 1) + (pairs is null ? 0 : 1) + (placedReads is null ? 0 : 1);
        if (given != 1)
            throw new ArgumentException("Give exactly one of reads, pairs or placedReads", nameof(reads));
        var genome = ToGenome(chromosomes);
        if (placedReads is not null)
        {
            var placed = new List<BismarkReadCallDto>(placedReads.Count);
            for (int i = 0; i < placedReads.Count; i++)
            {
                var p = placedReads[i] ?? throw new ArgumentException("A placed read must not be null", nameof(placedReads));
                if (!chromosomes.Any(c => c.Name == p.Chromosome))
                    throw new ArgumentException($"Unknown chromosome '{p.Chromosome}'", nameof(placedReads));
                placed.Add(new BismarkReadCallDto(p.Name ?? $"read{i + 1}", nameof(EpigeneticsAnalyzer.BisulfiteAlignmentStatus.Unique),
                    EpigeneticsAnalyzer.BismarkMethylationCalls(genome.GetChromosome(p.Chromosome), ToRead(p.Read))));
            }

            return new BismarkMethylationCallsResult(placed, null);
        }

        var options = ToAlignmentOptions(library, scoreMinIntercept, scoreMinSlope, local, phred64, null, 0, 15, 2, 5, 3, 5, 3);
        if (reads is not null)
        {
            var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, ToReadInputs(reads), options);
            var calls = EpigeneticsAnalyzer.BismarkMethylationCalls(genome, alignments);
            return new BismarkMethylationCallsResult(
                alignments.Select((a, i) => new BismarkReadCallDto(a.ReadName, a.Status.ToString(), calls[i])).ToList(), null);
        }

        var pairAlignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, ToPairInputs(pairs!), options);
        var pairCalls = EpigeneticsAnalyzer.BismarkMethylationCalls(genome, pairAlignments);
        return new BismarkMethylationCallsResult(null,
            pairAlignments.Select((a, i) => new BismarkPairCallDto(a.PairName, a.Status.ToString(), pairCalls[i]?.Mate1, pairCalls[i]?.Mate2)).ToList());
    }

    /// <summary>The context files of bismark_methylation_extractor.</summary>
    [McpServerTool(Name = "bismark_methylation_extractor_files", Title = "Epigenetics — Bismark methylation extractor context files", ReadOnly = true)]
    [Description("Builds the context files of bismark_methylation_extractor (CpG_context_<sample>.txt, CHG_context_<sample>.txt, CHH_context_<sample>.txt, in the order the extractor hands them to bismark2bedGraph) from per-chromosome methylation sites such as the output of methylation_from_bisulfite_reads: every site gives one aggregated call row (chromosome, 1-based position = 0-based site position + 1, methylated = round(level x coverage), unmethylated = coverage - methylated). Contexts without sites are omitted; other site types are ignored. Pass the files as callFiles to bismark_bedgraph.")]
    public static BismarkExtractorFilesResult BismarkMethylationExtractorFiles(
        [Description("Methylation sites per chromosome (0-based positions)")] IReadOnlyList<ChromosomeMethylationSitesDto> chromosomes,
        [Description("Sample part of the file names")] string sample = "sample")
    {
        ArgumentNullException.ThrowIfNull(chromosomes);
        ArgumentNullException.ThrowIfNull(sample);
        var sites = new Dictionary<string, IReadOnlyList<EpigeneticsAnalyzer.MethylationSite>>(StringComparer.Ordinal);
        foreach (var c in chromosomes)
        {
            if (c is null || string.IsNullOrEmpty(c.Chromosome) || c.Sites is null)
                throw new ArgumentException("A chromosome needs a name and its sites", nameof(chromosomes));
            if (!sites.TryAdd(c.Chromosome, c.Sites.Select(FromDto).ToList()))
                throw new ArgumentException($"Duplicate chromosome '{c.Chromosome}'", nameof(chromosomes));
        }

        return new BismarkExtractorFilesResult(EpigeneticsAnalyzer.ToBismarkCallFiles(sample, sites)
            .Select(f => new BismarkCallFileDto(f.Name, f.Calls.Select(k => new BismarkCytosineCallsDto(k.Chromosome, k.Position, k.Methylated, k.Unmethylated)).ToList())).ToList());
    }

    /// <summary>samtools calmd.</summary>
    [McpServerTool(Name = "add_md_tags", Title = "Epigenetics — samtools calmd (MD:Z tags)", ReadOnly = true)]
    [Description("samtools calmd: the MD:Z tag of every mapped SAM record computed from the reference (htslib bam_fillmd1_core): matches are counted between the read base and the upper-cased reference base ('=' in the read always matches, N never does), a mismatch writes the count so far and the reference base, a deletion writes the count, '^' and the deleted bases; insertions and soft clips are skipped. An existing MD tag is replaced (the tag is appended as the last field), NM is not touched; header lines, unmapped records and records with CIGAR * pass unchanged. A mapped record whose reference is not given is an error.")]
    public static AddMdTagsResult AddMdTags(
        [Description("SAM lines (header lines allowed)")] IReadOnlyList<string> samLines,
        [Description("Reference sequences (name as in RNAME, sequence of the whole reference)")] IReadOnlyList<ReferenceSequenceDto> references)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        ArgumentNullException.ThrowIfNull(references);
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var r in references)
        {
            if (r is null || string.IsNullOrEmpty(r.Name) || r.Sequence is null)
                throw new ArgumentException("A reference needs a name and a sequence.", nameof(references));
            if (!map.TryAdd(r.Name, r.Sequence))
                throw new ArgumentException($"Duplicate reference name '{r.Name}'.", nameof(references));
        }

        return new AddMdTagsResult(EpigeneticsAnalyzer.AddMdTags(samLines, map));
    }
}
