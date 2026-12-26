using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

public partial class MetagenomicsTools
{
    /// <summary>
    /// CARD RGI on contigs (<c>rgi main -t contig</c>): Prodigal ORF calling, protein models on the ORF proteins with
    /// the Strict-to-Perfect nudge, rRNA gene variant models on the contigs.
    /// </summary>
    [McpServerTool(Name = "find_resistance_genes_in_contigs", Title = "Metagenomics — Resistance Genes in Contigs", ReadOnly = true)]
    [Description("CARD RGI on nucleotide contigs (rgi main -t contig): open reading frames are called with the Prodigal procedure (single-genome mode when every contig has at least 20000 nt, else metagenomic mode, or with lowQuality), their proteins are searched against the CARD protein models (homolog, variant, overexpression; Perfect / Strict / Loose; Strict homolog hits of 100 % identity are nudged to Perfect as in RGI), and rrna_gene_variant models are searched on the contigs. The metagenomic mode uses the library's own pre-trained models, not Prodigal's GPL-licensed ones, so its gene calls can differ from Prodigal's. When no ORF is found on any contig nothing is reported.")]
    public static FindResistanceGenesInContigsResult FindResistanceGenesInContigs(
        [Description("Contigs (geneId = contig name, nucleotide sequence).")] IReadOnlyList<GeneInput> contigs,
        [Description("CARD models (modelType protein_homolog | protein_variant | protein_overexpression | rrna_gene_variant, id, sequence, name, antibioticClass, bitScoreCutoff, snps). Optional dnaSequence (the model's reference CDS) and isPartial are used by the nudge that trims an ORF longer than the reference.")] IReadOnlyList<RgiModelEntry> rgiModels,
        [Description("RGI --low_quality: call ORFs in metagenomic mode (default false).")] bool lowQuality = false,
        [Description("RGI --include_loose (default false).")] bool includeLoose = false,
        [Description("RGI --include_nudge: Loose hits with >= 95 % identity become Strict (default false).")] bool includeNudge = false)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(rgiModels);

        var analysis = MetagenomicsAnalyzer.FindResistanceGenesInContigs(
            contigs.Select(c => (c.GeneId, c.Sequence)), ToRgiModels(rgiModels),
            new MetagenomicsAnalyzer.RgiContigOptions
            {
                LowQuality = lowQuality,
                IncludeLoose = includeLoose,
                IncludeNudge = includeNudge,
            });

        var hits = analysis.ProteinHits
            .Select(h => new ContigResistanceHit(
                ToRgiItem(h.Hit, rgiModels), h.Orf.ContigId, h.ReportedStart, h.ReportedEnd, h.Orf.Strand.ToString(),
                h.Note, h.PossibleStart, h.PossibleEnd, h.PossibleProteinSequence, h.MissedBases))
            .Concat(analysis.RrnaHits.Select(h => new ContigResistanceHit(ToRgiItem(h, rgiModels), h.QueryId)))
            .ToList();

        var orfs = analysis.Orfs
            .Select(o => new ContigOrfItem(o.OrfId, o.ContigId, o.Start, o.End, o.Strand.ToString(), o.Partial, o.ProteinSequence))
            .ToList();

        return new FindResistanceGenesInContigsResult(analysis.Metagenomic, orfs, hits);
    }
}
