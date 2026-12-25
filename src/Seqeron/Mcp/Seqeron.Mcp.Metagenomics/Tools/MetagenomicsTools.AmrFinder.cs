using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// NCBI AMRFinderPlus: bindings only, the computation is MetagenomicsAnalyzer's.
public partial class MetagenomicsTools
{
    /// <summary>AMRFinderPlus: resistance, stress and virulence genes of proteins and/or contigs, with point mutations for an organism.</summary>
    [McpServerTool(Name = "find_amr_elements", Title = "Metagenomics — AMR Elements (AMRFinderPlus)", ReadOnly = true)]
    [Description("Detect antimicrobial resistance, stress and virulence genes as NCBI AMRFinderPlus 4.2 does: blastp and hmmsearch of proteins and/or tblastn of contigs against a caller-supplied AMRFinderPlus database, classified with the curated per-family identity and coverage cut-offs, HMM trusted cut-offs and family hierarchy (methods ALLELE, EXACT, BLAST, PARTIAL, PARTIAL_CONTIG_END, INTERNAL_STOP, FRAMESHIFT, HMM). With an organism (amrfinder --organism), point mutations of proteins and nucleotides (methods POINTP, POINTX, POINTN), susceptible proteins that are broken or divergent, and the suppression of the proteins common to the taxonomy group are added; mutationAll also returns the table of all point mutations. Returns the report rows and the amrfinder tab-separated report.")]
    public static FindAmrElementsResult FindAmrElements(
        [Description("Local directory of an AMRFinderPlus database with fam.tsv, AMRProt.fa and (for protein input) AMR.LIB.")] string databaseDirectory,
        [Description("Proteins (id + amino acid sequence), as amrfinder -p.")] IReadOnlyList<GeneInput>? proteins = null,
        [Description("Assembled contigs (id + nucleotide sequence), as amrfinder -n.")] IReadOnlyList<GeneInput>? contigs = null,
        [Description("Protein locations on the contigs (GFF coordinates); required when proteins and contigs are both given.")] IReadOnlyList<MetagenomicsAnalyzer.AmrCodingSequence>? annotation = null,
        [Description("Also report the \"plus\" elements (amrfinder --plus).")] bool plus = false,
        [Description("Minimum identity 0-1 replacing every curated cut-off (amrfinder --ident_min); omit for curated cut-offs.")] double? minIdentity = null,
        [Description("Minimum reference coverage 0-0.9 of a partial hit (amrfinder --coverage_min; default 0.5).")] double minPartialCoverage = 0.5,
        [Description("Report all equally good matches (amrfinder --report_all_equal).")] bool reportAllEqual = false,
        [Description("NCBI genetic code of the translated search (amrfinder --translation_table; default 11).")] int translationTable = 11,
        [Description("Taxonomy group of the point-mutation, susceptibility and suppression tables (amrfinder --organism; see taxgroup.tsv); omit for none.")] string? organism = null,
        [Description("The organism is an NCBI GPipe organism name (amrfinder --gpipe_org).")] bool gpipeOrganism = false,
        [Description("Also report the proteins common to the taxonomy group (amrfinder --report_common; needs organism and plus).")] bool reportCommon = false,
        [Description("Also return the table of all point mutations of the organism (amrfinder --mutation_all).")] bool mutationAll = false)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(databaseDirectory);
        if (!Directory.Exists(databaseDirectory))
            throw new ArgumentException($"Database directory '{databaseDirectory}' does not exist.", nameof(databaseDirectory));

        var database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(
            ReadDatabaseFile(databaseDirectory, "fam.tsv"), ReadDatabaseFile(databaseDirectory, "AMRProt.fa"),
            proteins is null ? null : ReadDatabaseFile(databaseDirectory, "AMR.LIB"),
            string.IsNullOrWhiteSpace(organism) ? null : MetagenomicsAnalyzer.AmrOrganismData.ReadDirectory(databaseDirectory));
        var report = MetagenomicsAnalyzer.FindAmrReport(
            database,
            proteins?.Select(p => (p.GeneId, p.Sequence)).ToList(),
            contigs?.Select(c => (c.GeneId, c.Sequence)).ToList(),
            annotation,
            new MetagenomicsAnalyzer.AmrFinderOptions
            {
                Plus = plus,
                MinIdentity = minIdentity,
                MinPartialCoverage = minPartialCoverage,
                ReportAllEqual = reportAllEqual,
                TranslationTable = translationTable,
                Organism = organism,
                GpipeOrganism = gpipeOrganism,
                ReportCommon = reportCommon,
                MutationAll = mutationAll,
            });
        bool withContigs = contigs is not null || annotation is not null;
        return new FindAmrElementsResult(report.Hits, MetagenomicsAnalyzer.ToAmrFinderTsv(report.Hits, withContigs),
            mutationAll ? MetagenomicsAnalyzer.ToAmrFinderTsv(report.AllMutations, withContigs) : null);
    }

    private static string ReadDatabaseFile(string databaseDirectory, string name)
    {
        string path = Path.Combine(databaseDirectory, name);
        return File.Exists(path)
            ? File.ReadAllText(path)
            : throw new ArgumentException($"The database directory has no {name}.", nameof(databaseDirectory));
    }
}
