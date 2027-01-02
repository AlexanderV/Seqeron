using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using static Seqeron.Mcp.Alignment.Tools.SpadesInputs;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>Result of <c>correct_spades_contigs</c>: the corrected sequences in input order and the indices of those that changed.</summary>
public record SpadesCorrectedContigsDto(string[] Contigs, int[] Changed);

public partial class AlignmentTools
{
    [McpServerTool(Name = "correct_spades_contigs", Title = "Assembly — SPAdes Mismatch Corrector (spades.py --careful / --mismatch-correction)", ReadOnly = true)]
    [Description("Correct substitutions and short indels of contigs or scaffolds with the reads, as the mismatch corrector of SPAdes 3.15.5 (spades-corrector-core, run by spades.py --careful / --mismatch-correction): every library is aligned to the contigs with the bwa mem port (pairs paired, other reads single-end), and every contig is rebuilt by per-base majority votes and, at polymorphic positions, read-pair linked votes. Sequences from any assembler are accepted. spades.py corrects with the input reads of all paired-end, high-quality mate-pair and single-read libraries; mate-pair (mp) libraries and merged reads are not used. In memory: for small to medium datasets.")]
    public static SpadesCorrectedContigsDto CorrectSpadesContigs(
        [Description("The sequences to correct, in order (e.g. contigs.fasta or scaffolds.fasta).")] string[] contigs,
        [Description("The reads of all libraries (as sequenced; not reverse-complemented).")] string[] reads,
        [Description("Read libraries over reads {insertSize (> 0; only checked, bwa estimates it), insertSizeDeviation?, orientation? (fr default|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of all reads), type? (paired-end default|hq-mate-pairs|mate-pairs|single, with readIndices = its reads), separateSingleReads?, mergedReadIndices?}; reads of no library are the unpaired reads (-s). Omitted = all reads are unpaired.")] SpadesLibraryInput[]? libraries = null,
        [Description("spades.py -t (default 16): sets the bwa mem batch size (10,000,000 bases per thread) and so the reads of one insert-size estimate; the computation itself is not parallelised by it.")] int threads = 16)
    {
        RequireItems(contigs);
        RequireItems(reads);
        RequireItems(libraries);
        if (contigs is null || contigs.Length == 0)
            throw new ArgumentException("At least one contig is required.", nameof(contigs));
        if (contigs.Any(c => c is null))
            throw new ArgumentException("A contig must not be null.", nameof(contigs));
        if (reads is null || reads.Length == 0)
            throw new ArgumentException("At least one read is required.", nameof(reads));
        if (threads < 1)
            throw new ArgumentOutOfRangeException(nameof(threads), threads, "threads must be at least 1.");
        var libs = libraries?.Select(l => ToSpadesLibrary(l, nameof(libraries))).ToList();
        var corrected = SequenceAssembler.CorrectSpadesContigMismatches(contigs, reads, libs, threads);
        return new SpadesCorrectedContigsDto(corrected.ToArray(), Enumerable.Range(0, contigs.Length).Where(i => !string.Equals(contigs[i], corrected[i], StringComparison.Ordinal)).ToArray());
    }
}
