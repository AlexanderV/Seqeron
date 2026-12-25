using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// Resistance detection from sequencing reads (ResFinder / PointFinder over KMA): bindings only.
public partial class MetagenomicsTools
{
    /// <summary>Acquired resistance genes in sequencing reads, as ResFinder 4.7.3 with read input (KMA).</summary>
    [McpServerTool(Name = "find_resistance_genes_in_reads", Title = "Metagenomics — Resistance Genes from Reads (ResFinder/KMA)", ReadOnly = true)]
    [Description("Detect acquired antibiotic-resistance genes directly in sequencing reads with the ResFinder 4.7.3 read method: every antibiotic class of referenceGenes is one KMA database, reads are mapped as by KMA 1.4.14 (-e 1.0 -apm p -cge -1t1; nanopore: -ont -md 5), and genes whose template coverage and identity reach the thresholds are reported with KMA's depth, alignment and consensus.")]
    public static FindResistanceGenesInReadsResult FindResistanceGenesInReads(
        [Description("Single-end reads, or the first reads of the pairs (sequence + FASTQ qualities; omit qualities for FASTA).")] IReadOnlyList<SequencingReadInput> reads,
        [Description("Reference resistance genes (geneId = FASTA header, nucleotide sequence, name, antibioticClass), e.g. ResFinder, class by class in file order.")] IReadOnlyList<ReferenceGeneEntry> referenceGenes,
        [Description("Second reads of the pairs, in the same order (omit for single-end).")] IReadOnlyList<SequencingReadInput>? mates = null,
        [Description("Minimum template identity 0-1 (ResFinder -t; default 0.90).")] double identityThreshold = MetagenomicsAnalyzer.DefaultResistanceIdentityThreshold,
        [Description("Minimum template coverage 0-1 (ResFinder -l; default 0.60).")] double coverageThreshold = MetagenomicsAnalyzer.DefaultResistanceCoverageThreshold,
        [Description("Long third-generation reads (ResFinder --nanopore).")] bool nanopore = false,
        [Description("Correct two KMA 1.4.14 read-pair defects; default false = identical to KMA.")] bool correctReferenceDefects = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(referenceGenes);

        var hits = MetagenomicsAnalyzer.FindAntibioticResistanceGenesInReads(
            ToReads(reads), mates is null ? null : ToReads(mates),
            referenceGenes.Select(r => (r.GeneId, r.Sequence, r.Name, r.AntibioticClass)),
            identityThreshold, coverageThreshold,
            new MetagenomicsAnalyzer.KmaOptions { Nanopore = nanopore, CorrectReferenceDefects = correctReferenceDefects });

        return new FindResistanceGenesInReadsResult(hits.Select(h => new ReadResistanceItem(
            h.ResistanceGene, h.AntibioticClass, h.ReferenceId, h.PercentIdentity, h.Coverage, h.Depth, h.ReferenceLength,
            h.ReferenceStart, h.ReferenceEnd, h.AlignmentLength, h.Gaps, h.Mapping!.Score, h.Mapping.QValue, h.Mapping.PValue,
            h.Mapping.Consensus)).ToList());
    }

    /// <summary>PointFinder as run by ResFinder 4.7.3 on sequencing reads (KMA).</summary>
    [McpServerTool(Name = "find_point_mutations_in_reads", Title = "Metagenomics — Resistance Point Mutations from Reads (PointFinder/KMA)", ReadOnly = true)]
    [Description("Detect chromosomal point mutations that confer antibiotic resistance directly in sequencing reads with PointFinder (ResFinder 4.7.3, read input): the reads are mapped to one species database as by KMA 1.4.14, the mutations are read from the alignment of each gene's consensus, and the resistance per antibiotic is derived. Returns the genes found (with depth), the variations, the phenotypes and ResFinder's two text reports.")]
    public static FindPointMutationsInReadsResult FindPointMutationsInReads(
        [Description("Single-end reads, or the first reads of the pairs (sequence + FASTQ qualities; omit qualities for FASTA).")] IReadOnlyList<SequencingReadInput> reads,
        [Description("One species database as file contents.")] PointFinderDatabaseInput database,
        [Description("Second reads of the pairs, in the same order (omit for single-end).")] IReadOnlyList<SequencingReadInput>? mates = null,
        [Description("Minimum template identity 0-1 (ResFinder -t_p; default 0.80).")] double identityThreshold = MetagenomicsAnalyzer.DefaultPointFinderIdentityThreshold,
        [Description("Minimum template coverage 0-1; applied only with correctReferenceDefects, as ResFinder ignores it for reads.")] double coverageThreshold = MetagenomicsAnalyzer.DefaultPointFinderCoverageThreshold,
        [Description("Report mutations the database does not list as well (ResFinder -u).")] bool includeUnknownMutations = false,
        [Description("Ignore indels (ResFinder --ignore_indels).")] bool ignoreIndels = false,
        [Description("Keep comparing after a premature stop codon (ResFinder --ignore_stop_codons).")] bool ignoreStopCodons = false,
        [Description("Report only these genes of genes.txt (default all).")] IReadOnlyList<string>? genes = null,
        [Description("Species name printed in the text report (default empty).")] string species = "",
        [Description("Long third-generation reads (ResFinder --nanopore).")] bool nanopore = false,
        [Description("Correct the ResFinder and KMA defects (see the options of MetagenomicsAnalyzer.FindPointMutationsInReads); default false = identical to ResFinder.")] bool correctReferenceDefects = false,
        [Description("Content of every *.fsa file of the species directory in file-name order, to reproduce the KMA index of the database's INSTALL.py (which includes the combined <species>.fsa). Omitted: the genes of genes.txt in file-name order.")] IReadOnlyList<string>? templateFasta = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(database);

        RejectUnused(!correctReferenceDefects && coverageThreshold != MetagenomicsAnalyzer.DefaultPointFinderCoverageThreshold,
            nameof(coverageThreshold), "is applied only with correctReferenceDefects (ResFinder ignores it for reads)");

        var result = MetagenomicsAnalyzer.FindPointMutationsInReads(
            ToReads(reads), mates is null ? null : ToReads(mates), ParsePointFinder(database),
            new MetagenomicsAnalyzer.PointFinderOptions
            {
                IdentityThreshold = identityThreshold,
                CoverageThreshold = coverageThreshold,
                IncludeUnknownMutations = includeUnknownMutations,
                IgnoreIndels = ignoreIndels,
                IgnoreStopCodons = ignoreStopCodons,
                Genes = genes,
                Species = species,
                Nanopore = nanopore,
                CorrectReferenceDefects = correctReferenceDefects,
            },
            templateFasta is null ? null : templateFasta.SelectMany(FastaRecords).ToList());

        return new FindPointMutationsInReadsResult(
            result.Regions.Select(r => new PointFinderReadRegionItem(r.Gene, r.ReferenceId, r.PercentIdentity, r.Coverage,
                r.Depth ?? 0, r.AlignmentLength, r.ReferenceLength, r.ReferenceStart, r.ReferenceEnd)).ToList(),
            ToVariants(result), ToPhenotypes(result), result.Results, result.Table);
    }

    private static IEnumerable<MetagenomicsAnalyzer.KmaRead> ToReads(IReadOnlyList<SequencingReadInput> reads)
        => reads.Select(r => new MetagenomicsAnalyzer.KmaRead(r.Sequence, r.Qualities));

    // Whole header lines, which KMA uses as template names.
    private static IEnumerable<(string Name, string Sequence)> FastaRecords(string fasta)
    {
        string? name = null;
        var sequence = new System.Text.StringBuilder();
        foreach (string raw in fasta.Split('\n'))
        {
            string line = raw.Trim();
            if (line.StartsWith('>'))
            {
                if (name is not null)
                    yield return (name, sequence.ToString());
                name = line[1..];
                sequence.Clear();
            }
            else
            {
                sequence.Append(line);
            }
        }

        if (name is not null)
            yield return (name, sequence.ToString());
    }
}
