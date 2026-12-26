using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindPointMutations (PointFinder). Values: ResFinder 4.7.3 (PyPI) with BLAST+ 2.12.0 on this
// database and contig (tools/review/oracles/B17/pointfinder_fixture.py, scenario "substitutions", with -u).
[TestFixture]
public class FindPointMutationsTests
{
    private const string Classes = "Beta-lactam\tUnknown Beta-lactam\tAmpicillin\tCefotaxime\nQuinolone\tUnknown Quinolone\tCiprofloxacin\tNalidixic acid\nMacrolide\tUnknown Macrolide\tErythromycin\n";

    internal static PointFinderDatabaseInput Database(string tableFormat = "phenotypes") => new(
        "geneA\nrnaB\ngeneC-promoter-size-40bp\n",
        "#Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired mutation\t% abundance mutation required\ngeneA_1_FIX001.1\tAA\tSER-12\t12\tTCG\tS\tL,W\tQuinolone\tNalidixic acid,Ciprofloxacin\t111,222\tTarget modification\t\t\t\ngeneA_1_FIX001.1\tAA\tASP-13\t13\tGAC\tD\tG\tQuinolone\tNalidixic acid\t333\tTarget modification\t\t\t\ngeneA_1_FIX001.1\tAA\tTHR-15\t15\tACC\tT\tI\tBeta-lactam\tAmpicillin\t444\tTarget modification\t\tgeneA_1_FIX001.1_D13G\t\ngeneA_1_FIX001.1\tAA\tGLU-18\t18\tGAA\tE\tK\tMacrolide\tErythromycin\t555\tTarget modification\t\t\t\nrnaB_1_FIX002.1\tNUC\tA-100\t100\tA\tA\tG\tMacrolide\tErythromycin\t666\tTarget modification\t\t\t\ngeneC-promoter-size-40bp_1_FIX003.1\tNUC\tC--12\t-12\tC\tC\tT\tBeta-lactam\tAmpicillin,Cefotaxime\t777\tEnzymatic degradation\t\t\t\ngeneC-promoter-size-40bp_1_FIX003.1\tAA\tLYS-2\t2\tAAA\tK\tR\tBeta-lactam\tAmpicillin\t888\tTarget modification\t\t\t\n#Stop codons\tAA\t\t\t\t\t\t\t\t\t\t\t\t\ngeneA_1_FIX001.1\tAA\tASN-1\t1\tN\tN\t*\tQuinolone\tRifampicin\t-\tTarget modification\t\t\t\n# Indels\t\t\t\t\t\t\t\t\t\t\t\t\t\ngeneA_1_FIX001.1\tAA\t\t19\t-\tins\tIA\tQuinolone\tNalidixic acid\t999\tTarget modification\t\t\t\ngeneA_1_FIX001.1\tNUC\t\t23\t-\tdel\tCAC\tQuinolone\tNalidixic acid\t123\tTarget modification\t\t\t\n",
        [
            new("geneA", ">geneA_1_FIX001.1\nATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGG\n"),
            new("rnaB", ">rnaB_1_FIX002.1\nAAGAAATACAAGGCGGGCGGGACACCGGGGTATATTAATGTCAGCACCGACGTCATATAGGATACTTTGCTATGAGACGCGTTCCTAGATCGCCGAGTTATGTATTAGACAGGTTCAGGCATACGGGACACAAAATACCGGGCAATGCTAATTGCAGTATCTGATCAGAGTATCGCAAGTCAGTTAGGAGGAGTATTTCGATCTTCAAAGCCCGTTTACGATCAGCTAGCAATGGTAGTT\n"),
            new("geneC-promoter-size-40bp", ">geneC-promoter_1_FIX003.1\nTACCTAGGGGTTCAACCAAAGGAGATTCCTACATGTCACCATGAAAACCGCGTACATCGCGAAACAGCGTCAGATCTCGTTCGTGAAATCGCACTTCTCGCGTCAGCTGGAAGAACGTCTGGGTCTGATCGAAGTGCAGGCGCCGATCCTGTCGCGTGTGGGTGACGGTACCCAGGACAACCTGTCGGGTGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGACGCGCAGTTCGAAGTGGTG\n"),
        ],
        "rnaB\n", Classes, tableFormat);

    internal static readonly GeneInput[] Contigs = [new("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGCTGGACAAAACCCTGTGGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")];

    [Test]
    public void FindPointMutations_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindPointMutations(Contigs, Database("nope")));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.FindPointMutations(null!, Database()));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.FindPointMutations(Contigs, null!));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindPointMutations(Contigs, Database() with
        {
            GeneFasta = [new("geneA", "x"), new("geneA", "y")],
        }));
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsTools.FindPointMutations(Contigs, Database(), identityThreshold: 1.5));
    }

    [Test]
    public void FindPointMutations_Binding_InvokesSuccessfully()
    {
        var r = MetagenomicsTools.FindPointMutations(Contigs, Database(), includeUnknownMutations: true, species: "fixture");

        Assert.Multiple(() =>
        {
            Assert.That(r.Variants.Select(v => $"{v.ReferenceId} {v.Name} {v.Position}-{v.EndPosition} {v.Known}").Order(StringComparer.Ordinal),
                Is.EqualTo(new[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12 True", "geneA;;1;;FIX001.1_17_w p.V17W 17-17 False" }));
            Assert.That(r.Regions.Select(g => $"{g.ReferenceId} {g.ContigId} {g.ContigStart}-{g.ContigEnd} {g.Identity:F4} {g.Coverage:F1}"),
                Is.EqualTo(new[] { "geneA_1_FIX001.1 c1 61-270 98.0952 100.0" }));
            Assert.That(r.Phenotypes.Where(p => p.Resistant).Select(p => p.Antibiotic).Order(StringComparer.Ordinal),
                Is.EqualTo(new[] { "ciprofloxacin", "nalidixic acid" }));
            Assert.That(r.Results.TrimEnd('\n'), Is.EqualTo("Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\ngeneA p.V17W\tGTG -> TGG\tV -> W\tUnknown\t-"));
            Assert.That(r.Table.TrimEnd('\n'), Is.EqualTo("Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> TGG\tV -> W"));
        });
    }

    [Test]
    public void FindPointMutations_DefaultRun_ReportsListedMutationsOnly()
    {
        var r = MetagenomicsTools.FindPointMutations(Contigs, Database());
        Assert.That(r.Variants.Select(v => v.Name), Is.EqualTo(new[] { "p.S12L" }));
    }
}
