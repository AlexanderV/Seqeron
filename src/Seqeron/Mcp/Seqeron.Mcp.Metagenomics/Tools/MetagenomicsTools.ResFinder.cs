using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// The whole ResFinder run (genes, point mutations, phenotype, result files): bindings only, the computation is
// MetagenomicsAnalyzer's.
public partial class MetagenomicsTools
{
    /// <summary>ResFinder 4.7.3 on assembled contigs, with predicted phenotypes and result files.</summary>
    [McpServerTool(Name = "run_resfinder", Title = "Metagenomics — ResFinder Run (Genes, Mutations, Phenotype)", ReadOnly = true)]
    [Description("Run the whole ResFinder 4.7.3 analysis on assembled contigs: acquired resistance genes (blastn, one database per antibiotic class) and optionally DisinFinder genes, optionally PointFinder chromosomal point mutations, and from both the predicted resistance per antibiotic. Returns the genes, variations and phenotypes, the species panel, ResFinder's JSON result, pheno_table.txt and its text files. Databases are supplied as file contents.")]
    public static RunResFinderResult RunResFinder(
        [Description("Assembled contigs (id + nucleotide sequence).")] IReadOnlyList<GeneInput> contigs,
        [Description("The ResFinder database (resfinder_db) as file contents.")] ResFinderDatabaseInput database,
        [Description("PointFinder species database: also report point mutations (ResFinder -c).")] PointFinderDatabaseInput? pointDatabase = null,
        [Description("Species, a name or ResFinder abbreviation such as ecoli (-s); selects the phenotype panel.")] string? species = null,
        [Description("Search acquired resistance genes (-acq).")] bool acquired = true,
        [Description("Minimum identity 0-1 of a gene (-t; default 0.90, the command line's own default is 0.80).")] double identityThreshold = MetagenomicsAnalyzer.DefaultResistanceIdentityThreshold,
        [Description("Minimum coverage 0-1 of a gene (-l; default 0.60).")] double coverageThreshold = MetagenomicsAnalyzer.DefaultResistanceCoverageThreshold,
        [Description("Allowed overlap of two genes on a contig in bp (--acq_overlap; default 30).")] int allowedOverlap = MetagenomicsAnalyzer.DefaultResistanceAllowedOverlap,
        [Description("Minimum identity 0-1 of a PointFinder gene (-t_p; default 0.80).")] double pointIdentityThreshold = MetagenomicsAnalyzer.DefaultPointFinderIdentityThreshold,
        [Description("Minimum coverage 0-1 of a PointFinder gene (-l_p; default here 0.60, the command line applies 0.01 when not given).")] double pointCoverageThreshold = MetagenomicsAnalyzer.DefaultPointFinderCoverageThreshold,
        [Description("Report point mutations the database does not list as well (-u).")] bool includeUnknownMutations = false,
        [Description("Sample name written in the tables.")] string sampleName = "contigs.fa",
        [Description("Put the alignments in the JSON result (--output_aln).")] bool outputAlignments = false)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(database);

        CheckPointParameters(pointDatabase, pointIdentityThreshold, pointCoverageThreshold, includeUnknownMutations);

        var result = MetagenomicsAnalyzer.RunResFinder(
            contigs.Select(c => (c.GeneId, c.Sequence)), ParseResFinder(database),
            ResFinderOptions(species, acquired, identityThreshold, coverageThreshold, allowedOverlap,
                pointIdentityThreshold, pointCoverageThreshold, includeUnknownMutations, sampleName, outputAlignments, false),
            pointDatabase is null ? null : ParsePointFinder(pointDatabase));
        return ToResFinderResult(result);
    }

    /// <summary>ResFinder 4.7.3 on sequencing reads, with predicted phenotypes and result files.</summary>
    [McpServerTool(Name = "run_resfinder_on_reads", Title = "Metagenomics — ResFinder Run from Reads (KMA)", ReadOnly = true)]
    [Description("Run the whole ResFinder 4.7.3 analysis directly on sequencing reads: the reads are mapped as by KMA 1.4.14 to every ResFinder database (and DisinFinder, PointFinder), then the predicted resistance per antibiotic is derived. Returns the same results as run_resfinder.")]
    public static RunResFinderResult RunResFinderOnReads(
        [Description("Single-end reads, or the first reads of the pairs (sequence + FASTQ qualities; omit qualities for FASTA).")] IReadOnlyList<SequencingReadInput> reads,
        [Description("The ResFinder database (resfinder_db) as file contents.")] ResFinderDatabaseInput database,
        [Description("Second reads of the pairs, in the same order (omit for single-end).")] IReadOnlyList<SequencingReadInput>? mates = null,
        [Description("PointFinder species database: also report point mutations (ResFinder -c).")] PointFinderDatabaseInput? pointDatabase = null,
        [Description("Species, a name or ResFinder abbreviation such as ecoli (-s); selects the phenotype panel.")] string? species = null,
        [Description("Search acquired resistance genes (-acq).")] bool acquired = true,
        [Description("Minimum identity 0-1 of a gene (-t; default 0.90).")] double identityThreshold = MetagenomicsAnalyzer.DefaultResistanceIdentityThreshold,
        [Description("Minimum coverage 0-1 of a gene (-l; default 0.60).")] double coverageThreshold = MetagenomicsAnalyzer.DefaultResistanceCoverageThreshold,
        [Description("Minimum identity 0-1 of a PointFinder gene (-t_p; default 0.80).")] double pointIdentityThreshold = MetagenomicsAnalyzer.DefaultPointFinderIdentityThreshold,
        [Description("Minimum coverage 0-1 of a PointFinder gene (-l_p; ResFinder ignores it for reads).")] double pointCoverageThreshold = MetagenomicsAnalyzer.DefaultPointFinderCoverageThreshold,
        [Description("Report point mutations the database does not list as well (-u).")] bool includeUnknownMutations = false,
        [Description("Sample name written in the tables.")] string sampleName = "reads.fq",
        [Description("Put the alignments in the JSON result (--output_aln).")] bool outputAlignments = false,
        [Description("Long third-generation reads (--nanopore).")] bool nanopore = false,
        [Description("Content of every *.fsa file of the PointFinder species directory in file-name order, to reproduce its KMA index (see find_point_mutations_in_reads).")] IReadOnlyList<string>? templateFasta = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(database);

        CheckPointParameters(pointDatabase, pointIdentityThreshold, pointCoverageThreshold, includeUnknownMutations);
        RejectUnused(pointDatabase is null && templateFasta is not null, nameof(templateFasta), "needs pointDatabase");

        var result = MetagenomicsAnalyzer.RunResFinderOnReads(
            ToReads(reads), mates is null ? null : ToReads(mates), ParseResFinder(database),
            ResFinderOptions(species, acquired, identityThreshold, coverageThreshold,
                MetagenomicsAnalyzer.DefaultResistanceAllowedOverlap, pointIdentityThreshold, pointCoverageThreshold,
                includeUnknownMutations, sampleName, outputAlignments, nanopore),
            pointDatabase is null ? null : ParsePointFinder(pointDatabase),
            templateFasta is null ? null : templateFasta.SelectMany(FastaRecords).ToList());
        return ToResFinderResult(result);
    }

    private static void CheckPointParameters(PointFinderDatabaseInput? pointDatabase, double identityThreshold,
        double coverageThreshold, bool includeUnknownMutations)
    {
        if (pointDatabase is not null)
            return;
        RejectUnused(identityThreshold != MetagenomicsAnalyzer.DefaultPointFinderIdentityThreshold, "pointIdentityThreshold", "needs pointDatabase");
        RejectUnused(coverageThreshold != MetagenomicsAnalyzer.DefaultPointFinderCoverageThreshold, "pointCoverageThreshold", "needs pointDatabase");
        RejectUnused(includeUnknownMutations, nameof(includeUnknownMutations), "needs pointDatabase");
    }

    private static MetagenomicsAnalyzer.ResFinderRunOptions ResFinderOptions(
        string? species, bool acquired, double identityThreshold, double coverageThreshold, int allowedOverlap,
        double pointIdentityThreshold, double pointCoverageThreshold, bool includeUnknownMutations, string sampleName,
        bool outputAlignments, bool nanopore) => new()
        {
            Species = species,
            Acquired = acquired,
            IdentityThreshold = identityThreshold,
            CoverageThreshold = coverageThreshold,
            AllowedOverlap = allowedOverlap,
            SampleName = sampleName,
            OutputAlignments = outputAlignments,
            Nanopore = nanopore,
            PointFinder = new MetagenomicsAnalyzer.PointFinderOptions
            {
                IdentityThreshold = pointIdentityThreshold,
                CoverageThreshold = pointCoverageThreshold,
                IncludeUnknownMutations = includeUnknownMutations,
            },
        };

    private static Dictionary<string, string> ResFinderFasta(IReadOnlyList<ResFinderDatabaseFasta> files)
    {
        ArgumentNullException.ThrowIfNull(files);
        var fasta = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var file in files)
        {
            if (!fasta.TryAdd(file.Database, file.Fasta))
                throw new ArgumentException($"Duplicate gene file for database '{file.Database}'.", nameof(files));
        }

        return fasta;
    }

    private static MetagenomicsAnalyzer.ResFinderDatabase ParseResFinder(ResFinderDatabaseInput database)
        => MetagenomicsAnalyzer.ResFinderDatabase.Parse(
            ResFinderFasta(database.DatabaseFasta), database.PhenotypesTxt, database.AntibioticClassesTxt,
            database.ConfigTxt, database.PhenotypePanelsTxt,
            database.Disinfectant is not { } disinfectant
                ? null
                : new(ResFinderFasta(disinfectant.DatabaseFasta), disinfectant.PhenotypesTxt, disinfectant.ClassesTxt,
                    disinfectant.ConfigTxt));

    private static ResFinderFilesItem? ToFiles(MetagenomicsAnalyzer.ResFinderTextFiles? files)
        => files is null
            ? null
            : new(files.ResultsTab, files.ResultsTable, files.Results, files.ResistanceGeneSequences, files.HitInGenomeSequences);

    private static RunResFinderResult ToResFinderResult(MetagenomicsAnalyzer.ResFinderRunResult r) => new(
        r.Genes.Select(g => new ResFinderGeneItem(g.Finder, g.Database, g.ReferenceId, g.Gene, g.PercentIdentity, g.Coverage,
            g.AlignmentLength, g.ReferenceLength, g.ReferenceStart, g.ReferenceEnd, g.ContigId, g.QueryStart, g.QueryEnd,
            g.Depth, g.SplitLength)).ToList(),
        r.PointMutations is null ? [] : ToVariants(r.PointMutations),
        r.Phenotypes.Select(p => new ResFinderPhenotypeItem(p.Antibiotic, p.Classes, p.Resistant, p.Match,
            p.SpeciesRelevant, p.Genes, p.Variants)).ToList(),
        r.ResultSummary, r.Json, r.PhenotypeTable, r.SpeciesPhenotypeTable, ToFiles(r.ResFinderFiles),
        ToFiles(r.DisinFinderFiles), r.PointMutations?.Results, r.PointMutations?.Table);
}
