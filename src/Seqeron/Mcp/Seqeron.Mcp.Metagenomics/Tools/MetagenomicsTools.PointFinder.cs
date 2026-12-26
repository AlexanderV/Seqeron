using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// Chromosomal point-mutation resistance (PointFinder): bindings only, the computation is MetagenomicsAnalyzer's.
public partial class MetagenomicsTools
{
    /// <summary>PointFinder as run by ResFinder 4.7.3: point mutations conferring resistance in assembled contigs.</summary>
    [McpServerTool(Name = "find_point_mutations", Title = "Metagenomics — Resistance Point Mutations (PointFinder)", ReadOnly = true)]
    [Description("Detect chromosomal point mutations that confer antibiotic resistance with PointFinder (ResFinder 4.7.3, assembled contigs). Supply one species database of the PointFinder database (genes.txt, phenotypes.txt, one .fsa per gene, optional RNA_genes.txt and ResFinder antibiotic_classes.txt). Each gene is searched with blastn (megablast, both strands), partial hits are joined, and the hit is compared with the reference codon by codon (substitutions, in-frame insertions and deletions, frameshifts, premature stop codons) or nucleotide by nucleotide (RNA genes, promoter regions). Returns the genes found, every listed variation (all with includeUnknownMutations), the predicted resistance per antibiotic and ResFinder's two text reports, which hold the unknown-mutation report.")]
    public static FindPointMutationsResult FindPointMutations(
        [Description("Assembled contigs (id + nucleotide sequence).")] IReadOnlyList<GeneInput> contigs,
        [Description("One species database as file contents.")] PointFinderDatabaseInput database,
        [Description("Minimum identity 0-1 of a hit (ResFinder -t_p; default 0.80).")] double identityThreshold = MetagenomicsAnalyzer.DefaultPointFinderIdentityThreshold,
        [Description("Minimum coverage 0-1 of a gene by its joined hits (ResFinder -l_p; default here 0.60, the command line applies 0.01 when not given).")] double coverageThreshold = MetagenomicsAnalyzer.DefaultPointFinderCoverageThreshold,
        [Description("Report mutations the database does not list as well (ResFinder -u).")] bool includeUnknownMutations = false,
        [Description("Ignore indels (ResFinder --ignore_indels).")] bool ignoreIndels = false,
        [Description("Keep comparing after a premature stop codon (ResFinder --ignore_stop_codons).")] bool ignoreStopCodons = false,
        [Description("Search only these genes of genes.txt (default all).")] IReadOnlyList<string>? genes = null,
        [Description("Species name printed in the text report (default empty).")] string species = "",
        [Description("Correct three ResFinder 4.7.3 defects (see the options of MetagenomicsAnalyzer.FindPointMutations); default false = identical to ResFinder.")] bool correctReferenceDefects = false)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(database);

        var parsed = ParsePointFinder(database);

        var result = MetagenomicsAnalyzer.FindPointMutations(
            contigs.Select(c => (c.GeneId, c.Sequence)), parsed,
            new MetagenomicsAnalyzer.PointFinderOptions
            {
                IdentityThreshold = identityThreshold,
                CoverageThreshold = coverageThreshold,
                IncludeUnknownMutations = includeUnknownMutations,
                IgnoreIndels = ignoreIndels,
                IgnoreStopCodons = ignoreStopCodons,
                Genes = genes,
                Species = species,
                CorrectReferenceDefects = correctReferenceDefects,
            });

        return new FindPointMutationsResult(
            result.Regions.Select(r => new PointFinderRegionItem(r.Gene, r.ReferenceId, r.ContigId, r.PercentIdentity,
                r.Coverage, r.AlignmentLength, r.ReferenceLength, r.ReferenceStart, r.ReferenceEnd, r.QueryStart, r.QueryEnd)).ToList(),
            ToVariants(result),
            ToPhenotypes(result),
            result.Results,
            result.Table);
    }

    private static MetagenomicsAnalyzer.PointFinderDatabase ParsePointFinder(PointFinderDatabaseInput database)
    {
        var format = database.TableFormat switch
        {
            "phenotypes" => MetagenomicsAnalyzer.PointFinderTableFormat.Phenotypes,
            "resistens-overview" => MetagenomicsAnalyzer.PointFinderTableFormat.ResistensOverview,
            _ => throw new ArgumentException($"Unknown tableFormat '{database.TableFormat}' (phenotypes or resistens-overview).", nameof(database)),
        };

        var fasta = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var entry in database.GeneFasta)
        {
            if (!fasta.TryAdd(entry.Gene, entry.Fasta))
                throw new ArgumentException($"Duplicate reference file for gene '{entry.Gene}'.", nameof(database));
        }

        return MetagenomicsAnalyzer.PointFinderDatabase.Parse(
            database.GenesTxt, database.MutationTable, fasta, database.RnaGenesTxt, database.AntibioticClassesTxt, format);
    }

    private static List<PointFinderVariantItem> ToVariants(MetagenomicsAnalyzer.PointFinderResult result)
        => result.Variants.Select(v => new PointFinderVariantItem(v.Gene, v.ReferenceId, v.Name, v.Type, v.ReferenceStart,
            v.ReferenceEnd, v.ReferenceCodon, v.VariantCodon, v.NucleotideChange, v.ReferenceAa, v.VariantAa, v.IsKnown)).ToList();

    private static List<PointFinderPhenotypeItem> ToPhenotypes(MetagenomicsAnalyzer.PointFinderResult result)
        => result.Phenotypes.Select(p => new PointFinderPhenotypeItem(p.Antibiotic, p.Classes, p.Resistant, p.Variants, p.Pmids)).ToList();
}
