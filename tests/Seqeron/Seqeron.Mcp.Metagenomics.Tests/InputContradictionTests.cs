using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// An argument that cannot affect the result is rejected, naming the parameter, instead of being ignored silently.
// The inputs are otherwise empty or minimal: the checks come before the computation. amrfinder warns for
// --mutation_all without --organism (amrfinder.cpp, PD-3437); an MCP result has no warning channel.
[TestFixture]
public class InputContradictionTests
{
    private static readonly SequencingReadInput[] Reads = [new("ACGTACGTAC")];

    private static void Rejects(string parameter, TestDelegate call) =>
        Assert.That(Assert.Throws<ArgumentException>(call)!.ParamName, Is.EqualTo(parameter));

    [TestCase("0")]
    [TestCase("1")]
    [TestCase("2")]
    [TestCase("kma,bwa")]
    public void FindResistanceAllelesInReads_AlignerNotByName_Throws(string aligner) =>
        Rejects("aligner", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", sam: "@HD\n", aligner: aligner));

    [Test]
    public void FindResistanceAllelesInReads_UnusedInputs_Throw()
    {
        const string sam = "@HD\n";
        Assert.Multiple(() =>
        {
            Rejects("mates", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", sam: sam, mates: Reads, aligner: "bwa"));
            Rejects("referenceFasta", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", sam: sam, referenceFasta: ">a\nACGT\n", aligner: "bwa"));
            Rejects("threads", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", sam: sam, aligner: "bwa", threads: 2));
            Rejects("threads", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", Reads, referenceFasta: ">a\nACGT\n", threads: 2));
            Rejects("kmaRes", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", Reads, referenceFasta: ">a\nACGT\n", kmaRes: ""));
            Rejects("kmaFsa", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", sam: sam, aligner: "bowtie2", kmaFsa: ""));
            Rejects("kmaVcf", () => MetagenomicsTools.FindResistanceAllelesInReads("{}", sam: sam, aligner: "BWA", kmaVcf: ""));
        });
    }

    [Test]
    public void RunResFinder_PointSettingsWithoutPointDatabase_Throw()
    {
        var database = new ResFinderDatabaseInput([], "", "", "", "");
        GeneInput[] contigs = [];
        Assert.Multiple(() =>
        {
            Rejects("templateFasta", () => MetagenomicsTools.RunResFinderOnReads(Reads, database, templateFasta: [">a\nACGT\n"]));
            Rejects("pointIdentityThreshold", () => MetagenomicsTools.RunResFinder(contigs, database, pointIdentityThreshold: 0.9));
            Rejects("pointCoverageThreshold", () => MetagenomicsTools.RunResFinderOnReads(Reads, database, pointCoverageThreshold: 0.9));
            Rejects("includeUnknownMutations", () => MetagenomicsTools.RunResFinder(contigs, database, includeUnknownMutations: true));
        });
    }

    [Test]
    public void FindPointMutationsInReads_CoverageThresholdWithoutCorrection_Throws() =>
        Rejects("coverageThreshold", () => MetagenomicsTools.FindPointMutationsInReads(
            Reads, FindPointMutationsTests.Database(), coverageThreshold: 0.9));

    [Test]
    public void FindAmrElements_SettingsWithoutTheirInput_Throw()
    {
        string directory = Path.GetTempPath();
        GeneInput[] proteins = [new("p", "MKV")];
        Assert.Multiple(() =>
        {
            Rejects("gpipeOrganism", () => MetagenomicsTools.FindAmrElements(directory, proteins, gpipeOrganism: true));
            Rejects("mutationAll", () => MetagenomicsTools.FindAmrElements(directory, proteins, mutationAll: true));
            Rejects("translationTable", () => MetagenomicsTools.FindAmrElements(directory, proteins, translationTable: 4));
        });
    }

    [Test]
    public void FindResistanceGenes_SettingsOfAnotherDatabase_Throw()
    {
        GeneInput[] genes = [new("g", "ACGT")];
        ResistanceDatabaseEntry[] markers = [new("ACG", "n", "c")];
        Assert.Multiple(() =>
        {
            Rejects("identityThreshold", () => MetagenomicsTools.FindResistanceGenes(genes, markers, identityThreshold: 0.8));
            Rejects("coverageThreshold", () => MetagenomicsTools.FindResistanceGenes(genes, markers, coverageThreshold: 0.8));
            Rejects("wordSize", () => MetagenomicsTools.FindResistanceGenes(genes, markers, wordSize: 11));
            Rejects("allowedOverlap", () => MetagenomicsTools.FindResistanceGenes(genes, markers, allowedOverlap: 0));
            Rejects("includeLoose", () => MetagenomicsTools.FindResistanceGenes(genes, markers, includeLoose: true));
            Rejects("includeNudge", () => MetagenomicsTools.FindResistanceGenes(genes, proteinModels: [], includeNudge: true));
        });
    }

    [Test]
    public void KmerTools_MinimizerSettingsWithoutMinimizerLength_Throw()
    {
        Assert.Multiple(() =>
        {
            Rejects("minimizerSpaces", () => MetagenomicsTools.ClassifyReads([], [], [], minimizerSpaces: 3));
            Rejects("spacedSeedTemplate", () => MetagenomicsTools.ClassifyReads([], [], [], spacedSeedTemplate: "1111"));
            Rejects("minimumHitGroups", () => MetagenomicsTools.ClassifyReads([], [], [], minimumHitGroups: 3));
            Rejects("minimizerSpaces", () => MetagenomicsTools.ClassifyReads([], [], [], minimizerLength: 8, minimizerSpaces: 1, spacedSeedTemplate: "11111111"));
            Rejects("minimizerSpaces", () => MetagenomicsTools.BuildKmerDatabase([], [], minimizerSpaces: 3));
            Rejects("spacedSeedTemplate", () => MetagenomicsTools.BuildKmerDatabase([], [], spacedSeedTemplate: "1111"));
        });
    }

    [Test]
    public void BinContigs_UnusedSettings_Throw()
    {
        ContigInput[] contigs = [new("c", "ACGT", Coverage: 1)];
        const string table = "";
        Assert.Multiple(() =>
        {
            Rejects("k", () => MetagenomicsTools.BinContigs(contigs, k: 21));
            Rejects("taxonomySupport", () => MetagenomicsTools.BinContigs(contigs, taxonomySupport: 0.5));
            Rejects("minimizerSpaces", () => MetagenomicsTools.BinContigs(contigs, minimizerSpaces: 3));
            Rejects("minimumHitGroups", () => MetagenomicsTools.BinContigs(contigs, minimumHitGroups: 3));
            Rejects("depthFileMeanOnly", () => MetagenomicsTools.BinContigs(contigs, depthFileMeanOnly: true));
            Rejects("minBinSize", () => MetagenomicsTools.BinContigs(contigs, algorithm: "concoct", minBinSize: 1));
            Rejects("minContig", () => MetagenomicsTools.BinContigs(contigs, algorithm: "maxbin2", markerDomtblout: table, minContig: 1500));
            Rejects("seed", () => MetagenomicsTools.BinContigs(contigs, algorithm: "maxbin2", markerDomtblout: table, seed: 2));
            Rejects("concoct", () => MetagenomicsTools.BinContigs(contigs, algorithm: "concoct",
                concoct: new MetagenomicsAnalyzer.ConcoctOptions { Seed = 5 }));
            Rejects("contigs", () => MetagenomicsTools.BinContigs([new("c", "ACGT", DepthVariances: [1], Depths: [1])], algorithm: "concoct"));
            Rejects("contigs", () => MetagenomicsTools.BinContigs([new("c", "ACGT", Coverage: 1, Depths: [1])]));
        });
    }

    [Test]
    public void StatisticsTools_UnusedSettings_Throw()
    {
        Assert.Multiple(() =>
        {
            Rejects("maxEValue", () => MetagenomicsTools.PredictFunctions([], [], maxEValue: 1));
            Rejects("compositionBasedStatistics", () => MetagenomicsTools.PredictFunctions([], [], compositionBasedStatistics: 0));
            Rejects("segFilterQuery", () => MetagenomicsTools.PredictFunctions([], [], segFilterQuery: true));
            Rejects("pseudocount", () => MetagenomicsTools.DifferentialAbundance([], [], pseudocount: 1));
            Rejects("denominatorTaxa", () => MetagenomicsTools.DifferentialAbundanceAldex2([], [], gamma: 0.5, denominatorTaxa: ["a"]));
            Rejects("denominator", () => MetagenomicsTools.DifferentialAbundanceAldex2([], [], denominator: "iqlr", gamma: 0.5));
            Rejects("denominator", () => MetagenomicsTools.DifferentialAbundanceAldex2([], [], denominator: "iqlr", denominatorTaxa: ["a"]));
            Rejects("replicates", () => MetagenomicsTools.FindLengthBiasedPathwayEnrichment([], [], [], replicates: 10));
            Rejects("seed", () => MetagenomicsTools.FindLengthBiasedPathwayEnrichment([], [], [], method: "hypergeometric", seed: 2));
        });
    }

    [Test]
    public void PanGenomeEstimators_ClusteringSettingsWithPresenceAbsence_Throw()
    {
        PresenceAbsenceRowInput[] rows = [];
        Assert.Multiple(() =>
        {
            Rejects("identityThreshold", () => MetagenomicsTools.FitHeapsLaw(presenceAbsence: rows, identityThreshold: 0.8));
            Rejects("sequenceType", () => MetagenomicsTools.GenomeFluidity(presenceAbsence: rows, sequenceType: "protein"));
            Rejects("emulateCdHitWordFilter", () => MetagenomicsTools.ChaoPanGenomeSize(presenceAbsence: rows, emulateCdHitWordFilter: true));
            Rejects("compareBothStrands", () => MetagenomicsTools.FitCoreNewGeneDecay(presenceAbsence: rows, compareBothStrands: false));
        });
    }

    [Test]
    public void EstimateBinQuality_SettingsOfTheOtherInput_Throw()
    {
        MarkerCountItem[] counts = [new("a", 1)];
        const string taxonFile = "# [Taxon Marker File]\ng__X\t1\tUID7\tg__X\t12\t[{'a'}]\n";
        Assert.Multiple(() =>
        {
            Rejects("markerSet", () => MetagenomicsTools.EstimateBinQuality(markerCounts: counts, markerSet: "archaea", markerSets: [["a"]]));
            Rejects("markerSet", () => MetagenomicsTools.EstimateBinQuality([new("g", "MKV")], markerSet: "archaea", hmmProfiles: []));
            Rejects("mergeAdjacentGenes", () => MetagenomicsTools.EstimateBinQuality(markerCounts: counts, mergeAdjacentGenes: false));
            Rejects("aaiStrainThreshold", () => MetagenomicsTools.EstimateBinQuality(markerCounts: counts, aaiStrainThreshold: 0.8));
            Rejects("checkmBinId", () => MetagenomicsTools.EstimateBinQuality(markerCounts: counts, checkmMarkerFile: taxonFile, checkmBinId: "b"));
            Rejects("checkmSelectedMarkerSets", () => MetagenomicsTools.EstimateBinQuality(markerCounts: counts, checkmMarkerFile: taxonFile, checkmSelectedMarkerSets: ""));
        });
    }
}
