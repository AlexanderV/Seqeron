using System.ComponentModel;
using ModelContextProtocol.Server;
using static Seqeron.Mcp.Alignment.Tools.SpadesInputs;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>One transcript of <c>assemble_spades_rna</c>.</summary>
public record SpadesTranscriptDto(string Name, string Sequence, int Gene, int Isoform, double Coverage);

/// <summary>Result of <c>assemble_spades_rna</c>: transcripts.fasta, its soft- and hard-filtered variants and the k values used.</summary>
public record SpadesRnaResultDto(SpadesTranscriptDto[] Transcripts, SpadesTranscriptDto[] SoftFilteredTranscripts, SpadesTranscriptDto[] HardFilteredTranscripts, int[] KSizes,
    [property: System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)] SpadesOutputFileDto[]? Files = null);

public partial class AlignmentTools
{
    [McpServerTool(Name = "assemble_spades_rna", Title = "Assembly — rnaSPAdes (spades.py --rna) Transcripts and Isoforms", ReadOnly = true)]
    [Description("De novo transcriptome assembly of RNA-Seq reads as rnaSPAdes of SPAdes 3.15.5 (`spades.py --rna`): returns transcripts.fasta, soft_filtered_transcripts.fasta and hard_filtered_transcripts.fasta with the SPAdes record names NODE_i_length_L_cov_C_gG_iI (gene G: transcripts sharing an edge longer than 300 bases; isoform I). Stages: k from the read length (about one third and one half of it, e.g. 33 and 49 for 100 bp), poly-A/T removers, the RNA graph simplification, gap closing, mismatch correction, pair info and isoform-resolving multi-path repeat resolution; BayesHammer does not run. Verified record for record (names, sequences, strand, order) against the real program run with one thread. In memory and single-threaded: meant for small to medium datasets. As rnaSPAdes, a dataset whose repeat resolution does not run (a paired library without an insert-size estimate: no edge of 500 bases or no properly mapped pair) or whose paths the filtration removes has no transcripts (before_rr.fasta is in outputFiles). Fails like spades.py when a k stage has no (k+1)-mer or a library has no A/C/G/T.")]
    public static SpadesRnaResultDto AssembleSpadesRna(
        [Description("Reads of all libraries. Paired library: consecutive mates (read 2i, read 2i + 1) unless libraries gives readIndices (consecutive mates need an even number of reads, as spades.py). Every read is cut to its longest stretch of A/C/G/T.")] string[] reads,
        [Description("Paired-end libraries {insertSize, insertSizeDeviation?, orientation? (fr default|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list), type? (paired-end; single with readIndices)}; insertSize is only checked (SPAdes estimates it). Omitted or empty = all reads are unpaired (spades.py -s). Mate-pair libraries are refused, as by spades.py --rna.")] SpadesLibraryInput[]? libraries = null,
        [Description("Strictly increasing odd k sizes (each >= 3); omitted = the rnaSPAdes choice from the read length.")] int[]? kSizes = null,
        [Description("spades.py --ss: none (default), fr (first read in the transcript orientation) or rf (first read antisense): splits edges by strand coverage and orients every transcript.")] string? strandSpecificity = null,
        [Description("spades.py --cov-cutoff: off (default, omitted), auto or a positive coverage value.")] string? coverageCutoff = null,
        [Description("Further sequences {contigs, type (trusted-contigs default; untrusted-contigs, pacbio, nanopore, fl-rna)}: --trusted-contigs, --untrusted-contigs, --pacbio, --nanopore, --fl-rna (full-length transcripts, also added to the output).")] SpadesContigLibraryInput[]? contigLibraries = null,
        [Description("Also return the files spades.py --rna writes (default false): 'files' [{name, content}]: transcripts.fasta, transcripts.paths, soft_filtered_transcripts.fasta, hard_filtered_transcripts.fasta, before_rr.fasta, assembly_graph.fastg, assembly_graph_with_scaffolds.gfa and assembly_graph_after_simplification.gfa; with strandSpecificity they are those of spades.py --ss.")] bool outputFiles = false,
        [Description("spades.py --read-cov-threshold (default 0 = off): the graph is built only from the reads whose median (k+1)-mer multiplicity is at least this.")] int readCovThreshold = 0)
    {
        RequireItems(reads);
        RequireItems(libraries);
        RequireItems(contigLibraries);
        var strand = strandSpecificity?.Trim().ToLowerInvariant() switch
        {
            null or "" or "none" => SpadesStrandSpecificity.None,
            "fr" => SpadesStrandSpecificity.Forward,
            "rf" => SpadesStrandSpecificity.Reverse,
            _ => throw new ArgumentException("strandSpecificity must be none, fr or rf.", nameof(strandSpecificity))
        };
        var libs = libraries?.Select(l => ToSpadesLibrary(l, nameof(libraries))).ToList();
        SpadesRnaResult r;
        try
        {
            r = SequenceAssembler.AssembleDeBruijnSpadesRna(reads ?? Array.Empty<string>(), libs, kSizes, strand, ParseCoverageCutoff(coverageCutoff), ToContigLibraries(contigLibraries), outputFiles, readCovThreshold);
        }
        catch (NotSupportedException e)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }
        catch (InvalidOperationException e)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }

        static SpadesTranscriptDto[] Map(IReadOnlyList<SpadesTranscript> list)
            => list.Select(t => new SpadesTranscriptDto(t.Name, t.Sequence, t.Gene, t.Isoform, t.Coverage)).ToArray();
        return new SpadesRnaResultDto(Map(r.Transcripts), Map(r.SoftFilteredTranscripts), Map(r.HardFilteredTranscripts), r.KSizes.ToArray(),
            r.Files?.Files.Select(f => new SpadesOutputFileDto(f.Key, f.Value)).ToArray());
    }
}
