using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// PointFinder chromosomal point-mutation detection (META-RESIST-001, B17 WP19). Every expected value is the output of
/// ResFinder 4.7.3 (PyPI; cgecore 2.0.1, BLAST+ 2.12.0) run on the database and contigs below, produced by
/// tools/review/oracles/B17/pointfinder_fixture.py (random databases and contigs: pointfinder_oracle.py).
/// geneA has 70 codons (S12, D13, T15, E18 listed; D13G is required for T15I; an insertion and a deletion are listed;
/// a stop-codon row names Rifampicin), rnaB is an RNA gene (r.100A>G listed), geneC-promoter-size-40bp has a 40 bp
/// promoter (n.-12C>T listed).
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_PointFinder_Tests
{
    private const string Classes = "Beta-lactam\tUnknown Beta-lactam\tAmpicillin\tCefotaxime\n" +
        "Quinolone\tUnknown Quinolone\tCiprofloxacin\tNalidixic acid\n" +
        "Macrolide\tUnknown Macrolide\tErythromycin\n";

    private const string GenesTxt = "geneA\nrnaB\ngeneC-promoter-size-40bp\n";
    private const string RnaGenesTxt = "rnaB\n";

    private const string Phenotypes =
        "#Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired mutation\t% abundance mutation required\n" +
        "geneA_1_FIX001.1\tAA\tSER-12\t12\tTCG\tS\tL,W\tQuinolone\tNalidixic acid,Ciprofloxacin\t111,222\tTarget modification\t\t\t\n" +
        "geneA_1_FIX001.1\tAA\tASP-13\t13\tGAC\tD\tG\tQuinolone\tNalidixic acid\t333\tTarget modification\t\t\t\n" +
        "geneA_1_FIX001.1\tAA\tTHR-15\t15\tACC\tT\tI\tBeta-lactam\tAmpicillin\t444\tTarget modification\t\tgeneA_1_FIX001.1_D13G\t\n" +
        "geneA_1_FIX001.1\tAA\tGLU-18\t18\tGAA\tE\tK\tMacrolide\tErythromycin\t555\tTarget modification\t\t\t\n" +
        "rnaB_1_FIX002.1\tNUC\tA-100\t100\tA\tA\tG\tMacrolide\tErythromycin\t666\tTarget modification\t\t\t\n" +
        "geneC-promoter-size-40bp_1_FIX003.1\tNUC\tC--12\t-12\tC\tC\tT\tBeta-lactam\tAmpicillin,Cefotaxime\t777\tEnzymatic degradation\t\t\t\n" +
        "geneC-promoter-size-40bp_1_FIX003.1\tAA\tLYS-2\t2\tAAA\tK\tR\tBeta-lactam\tAmpicillin\t888\tTarget modification\t\t\t\n" +
        "#Stop codons\tAA\t\t\t\t\t\t\t\t\t\t\t\t\n" +
        "geneA_1_FIX001.1\tAA\tASN-1\t1\tN\tN\t*\tQuinolone\tRifampicin\t-\tTarget modification\t\t\t\n" +
        "# Indels\t\t\t\t\t\t\t\t\t\t\t\t\t\n" +
        "geneA_1_FIX001.1\tAA\t\t19\t-\tins\tIA\tQuinolone\tNalidixic acid\t999\tTarget modification\t\t\t\n" +
        "geneA_1_FIX001.1\tNUC\t\t23\t-\tdel\tCAC\tQuinolone\tNalidixic acid\t123\tTarget modification\t\t\t\n";

    private const string LegacyTable =
        "#Gene_ID\tGene_name\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tResistance\tPMID\tMechanism\tNotes\tRequired_mut\n" +
        "geneA\tgeneA\t12\tTCG\tS\tL,W\tNalidixic acid,Ciprofloxacin\t111,222\tTarget modification\t\t\n" +
        "geneA\tgeneA\t13\tGAC\tD\tG\tNalidixic acid\t333\tTarget modification\t\t\n" +
        "geneA\tgeneA\t15\tACC\tT\tI\tAmpicillin\t444\tTarget modification\t\tgeneA_1_FIX001.1_D13G\n" +
        "geneA\tgeneA\t18\tGAA\tE\tK\tErythromycin\t555\tTarget modification\t\t\n" +
        "rnaB\trnaB\t100\tA\tA\tG\tErythromycin\t666\tTarget modification\t\t\n" +
        "geneC-promoter-size-40bp\tgeneC-promoter-size-40bp\t-12\tC\tC\tT\tAmpicillin,Cefotaxime\t777\tEnzymatic degradation\t\t\n" +
        "geneC-promoter-size-40bp\tgeneC-promoter-size-40bp\t2\tAAA\tK\tR\tAmpicillin\t888\tTarget modification\t\t\n" +
        "#Stop codons\n" +
        "geneA\tgeneA\t1\tN\tN\t*\tRifampicin\t-\tTarget modification\t\t\n" +
        "# Indels\n" +
        "geneA\tgeneA\t19\t-\tins\tIA\tNalidixic acid\t999\tTarget modification\t\t\n" +
        "geneA\tgeneA\t23\t-\tdel\tCAC\tNalidixic acid\t123\tTarget modification\t\t\n";

    private static readonly Dictionary<string, string> Fasta = new()
    {
        ["geneA"] = ">geneA_1_FIX001.1\nATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGG\n",
        ["rnaB"] = ">rnaB_1_FIX002.1\nAAGAAATACAAGGCGGGCGGGACACCGGGGTATATTAATGTCAGCACCGACGTCATATAGGATACTTTGCTATGAGACGCGTTCCTAGATCGCCGAGTTATGTATTAGACAGGTTCAGGCATACGGGACACAAAATACCGGGCAATGCTAATTGCAGTATCTGATCAGAGTATCGCAAGTCAGTTAGGAGGAGTATTTCGATCTTCAAAGCCCGTTTACGATCAGCTAGCAATGGTAGTT\n",
        ["geneC-promoter-size-40bp"] = ">geneC-promoter_1_FIX003.1\nTACCTAGGGGTTCAACCAAAGGAGATTCCTACATGTCACCATGAAAACCGCGTACATCGCGAAACAGCGTCAGATCTCGTTCGTGAAATCGCACTTCTCGCGTCAGCTGGAAGAACGTCTGGGTCTGATCGAAGTGCAGGCGCCGATCCTGTCGCGTGTGGGTGACGGTACCCAGGACAACCTGTCGGGTGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGACGCGCAGTTCGAAGTGGTG\n",
    };


    private static readonly Dictionary<string, (string Results, string Table)> Expected = new()
    {
        ["genes_geneA/default"] = ("Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111", "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA\nMapping methode: blast\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n"),
        ["genes_geneA/unknown"] = ("Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\ngeneA p.V17W\tGTG -> TGG\tV -> W\tUnknown\t-", "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA\nMapping methode: blast\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> TGG\tV -> W\n"),
    };

    internal static PointFinderDatabase Database(PointFinderTableFormat format = PointFinderTableFormat.Phenotypes)
        => PointFinderDatabase.Parse(GenesTxt, format == PointFinderTableFormat.Phenotypes ? Phenotypes : LegacyTable,
            Fasta, RnaGenesTxt, Classes, format);

    private static readonly Dictionary<string, (string, string)[]> Contigs = new()
    {
        ["substitutions"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGCTGGACAAAACCCTGTGGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["required_present"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGGTAAAATCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["required_missing"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAATCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["inframe_deletion"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["frameshift"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["insertion"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCGCCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["premature_stop"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTAAGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["rna"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATAAGAAATACAAGGCGGGCGGGACACCGGGGTATATTAATGTCAGCACCGACGTCATATAGGATACTTTGCTATGAGACGCGTTCCTAGATCGCCGAGTTGTGTATTAGACAGGTTCAGGCATACGGGACACAAAATACCGGGCAATGCTATTGCAGTATCTGATCAGAGTATCGCAAGTCAGTTAGGAGGAGTATTTCGATCTTCAAAGCCCGTTTACGATCAGCTAGCAATGGTAGTTACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["promoter"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATTACCTAGGGGTTCAACCAAAGGAGATTCTTACATGTCACCATAGGAACCGCGTACATCGCGAAACAGCGTCAGATCTCGTTCGTGAAATCGCACTTCTCGCGTCAGCTGGAAGAACGTCTGGGTCTGATCGAAGTGCAGGCGCCGATCCTGTCGCGTGTGGGTGACGGTACCCAGGACAACCTGTCGGGTGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGACGCGCAGTTCGAAGTGGTGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["reverse_strand"] = [("c1", "CAGTCAACCGCCACACATTCTATACGCTGTCGCTGCTATGACGATAGGAGGTGCAGGAGTCCATTTCATGTGCGCGTAGATGGTCTGCAGTTCACGTTTACCGTCGTTCACCGAGAACGGGCACCAGTGGTAGGTGATCTGCGCCAGACGCATTTCTTTGTTACCGTCGGTCGACAGCACGAAGTAGCACGCCCACGGGTTCTGGTGACCACGGATTTCCACCAGGGTTTTGTCCAGCATGTTACGGATCGCCTGCAGCACGGTTTTCATATATTTGCCACGTGTCACTTGCAGAGTTAGATCCAATCATGGCTACTATACTGAGATCGA")],
        ["split_hit"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGCTGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATG"), ("c2", "CCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["low_coverage"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
        ["wild_type"] = [("c1", "TCGATCTCAGTATAGTAGCCATGATTGGATCTAACTCTGCAAGTGACACGTGGCAAATATATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGACTCCTGCACCTCCTATCGTCATAGCAGCGACAGCGTATAGAATGTGTGGCGGTTGACTG")],
    };

    private static PointFinderResult Run(string scenario, bool unknown, PointFinderTableFormat format = PointFinderTableFormat.Phenotypes,
        PointFinderOptions? options = null)
        => FindPointMutations(Contigs[scenario], Database(format),
            (options ?? new PointFinderOptions()) with { IncludeUnknownMutations = unknown, Species = format == PointFinderTableFormat.Phenotypes ? "fixture" : "fixture_legacy" });

    private static string[] Variants(PointFinderResult r) => r.Variants
        .Select(v => $"{v.ReferenceId} {v.Name} {v.ReferenceStart}-{v.ReferenceEnd}").Order(StringComparer.Ordinal).ToArray();

    private static string[] Resistant(PointFinderResult r) => r.Phenotypes
        .Where(p => p.Resistant).Select(p => p.Antibiotic).Order(StringComparer.Ordinal).ToArray();

    private static IEnumerable<TestCaseData> Cases()
    {
        yield return new TestCaseData("substitutions", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12" }, new string[] { "ciprofloxacin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.0952 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_substitutions_default");
        yield return new TestCaseData("substitutions", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12", "geneA;;1;;FIX001.1_17_w p.V17W 17-17" }, new string[] { "ciprofloxacin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.0952 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\ngeneA p.V17W\tGTG -> TGG\tV -> W\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> TGG\tV -> W\n").SetName("Current_substitutions_unknown");
        yield return new TestCaseData("required_present", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_13_g p.D13G 13-13", "geneA;;1;;FIX001.1_15_i p.T15I 15-15" }, new string[] { "ampicillin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.5714 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tNalidixic Acid\t333\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tNalidixic Acid\t333\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_required_present_default");
        yield return new TestCaseData("required_present", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_13_g p.D13G 13-13", "geneA;;1;;FIX001.1_15_i p.T15I 15-15" }, new string[] { "ampicillin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.5714 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tNalidixic Acid\t333\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tNalidixic Acid\t333\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_required_present_unknown");
        yield return new TestCaseData("required_missing", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_15_i p.T15I 15-15" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.5238 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_required_missing_default");
        yield return new TestCaseData("required_missing", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_15_i p.T15I 15-15" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.5238 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_required_missing_unknown");
        yield return new TestCaseData("inframe_deletion", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_23_cac p.H22del 22-23" }, new string[] { "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-267 1-210 98.5714 98.5714" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tNalidixic Acid\t123",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tNalidixic Acid\t123\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_inframe_deletion_default");
        yield return new TestCaseData("inframe_deletion", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_23_cac p.H22del 22-23" }, new string[] { "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-267 1-210 98.5714 98.5714" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tNalidixic Acid\t123",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tNalidixic Acid\t123\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_inframe_deletion_unknown");
        yield return new TestCaseData("frameshift", false, PointFinderTableFormat.Phenotypes, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-269 1-210 99.5238 99.5238" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.V54* - Premature stop codon\tGTG -> TGA\tV -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.V54* - Premature stop codon\tGTG -> TGA\tV -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_frameshift_default");
        yield return new TestCaseData("frameshift", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_28_a p.C28A 28-28", "geneA;;1;;FIX001.1_28_g p.A27A - Frameshift 27-28", "geneA;;1;;FIX001.1_29_t p.Y29T 29-29", "geneA;;1;;FIX001.1_30_s p.F30S 30-30", "geneA;;1;;FIX001.1_31_c p.V31C 31-31", "geneA;;1;;FIX001.1_32_c p.L32C 32-32", "geneA;;1;;FIX001.1_33_r p.S33R 33-33", "geneA;;1;;FIX001.1_34_p p.T34P 34-34", "geneA;;1;;FIX001.1_35_t p.D35T 35-35", "geneA;;1;;FIX001.1_36_v p.G36V 36-36", "geneA;;1;;FIX001.1_37_t p.N37T 37-37", "geneA;;1;;FIX001.1_39_k p.E39K 39-39", "geneA;;1;;FIX001.1_40_c p.M40C 40-40", "geneA;;1;;FIX001.1_41_v p.R41V 41-41", "geneA;;1;;FIX001.1_42_w p.L42W 42-42", "geneA;;1;;FIX001.1_43_r p.A43R 43-43", "geneA;;1;;FIX001.1_44_r p.Q44R 44-44", "geneA;;1;;FIX001.1_45_s p.I45S 45-45", "geneA;;1;;FIX001.1_46_p p.T46P 46-46", "geneA;;1;;FIX001.1_47_t p.Y47T 47-47", "geneA;;1;;FIX001.1_48_t p.H48T 48-48", "geneA;;1;;FIX001.1_49_g p.W49G 49-49", "geneA;;1;;FIX001.1_50_a p.C50A 50-50", "geneA;;1;;FIX001.1_51_r p.P51R 51-51", "geneA;;1;;FIX001.1_52_s p.F52S 52-52", "geneA;;1;;FIX001.1_53_r p.S53R 53-53", "geneA;;1;;FIX001.1_54_* p.V54* - Premature stop codon 54-54" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-269 1-210 99.5238 99.5238" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.A27A - Frameshift\tGCG -> GC-T\tA -> A\tUnknown\t-\ngeneA p.C28A\tTGC -> GCT\tC -> A\tUnknown\t-\ngeneA p.Y29T\tTAC -> ACT\tY -> T\tUnknown\t-\ngeneA p.F30S\tTTC -> TCG\tF -> S\tUnknown\t-\ngeneA p.V31C\tGTG -> TGC\tV -> C\tUnknown\t-\ngeneA p.L32C\tCTG -> TGT\tL -> C\tUnknown\t-\ngeneA p.S33R\tTCG -> CGA\tS -> R\tUnknown\t-\ngeneA p.T34P\tACC -> CCG\tT -> P\tUnknown\t-\ngeneA p.D35T\tGAC -> ACG\tD -> T\tUnknown\t-\ngeneA p.G36V\tGGT -> GTA\tG -> V\tUnknown\t-\ngeneA p.N37T\tAAC -> ACA\tN -> T\tUnknown\t-\ngeneA p.E39K\tGAA -> AAA\tE -> K\tUnknown\t-\ngeneA p.M40C\tATG -> TGC\tM -> C\tUnknown\t-\ngeneA p.R41V\tCGT -> GTC\tR -> V\tUnknown\t-\ngeneA p.L42W\tCTG -> TGG\tL -> W\tUnknown\t-\ngeneA p.A43R\tGCG -> CGC\tA -> R\tUnknown\t-\ngeneA p.Q44R\tCAG -> AGA\tQ -> R\tUnknown\t-\ngeneA p.I45S\tATC -> TCA\tI -> S\tUnknown\t-\ngeneA p.T46P\tACC -> CCT\tT -> P\tUnknown\t-\ngeneA p.Y47T\tTAC -> ACC\tY -> T\tUnknown\t-\ngeneA p.H48T\tCAC -> ACT\tH -> T\tUnknown\t-\ngeneA p.W49G\tTGG -> GGT\tW -> G\tUnknown\t-\ngeneA p.C50A\tTGC -> GCC\tC -> A\tUnknown\t-\ngeneA p.P51R\tCCG -> CGT\tP -> R\tUnknown\t-\ngeneA p.F52S\tTTC -> TCT\tF -> S\tUnknown\t-\ngeneA p.S53R\tTCG -> CGG\tS -> R\tUnknown\t-\ngeneA p.V54* - Premature stop codon\tGTG -> TGA\tV -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.V54* - Premature stop codon\tGTG -> TGA\tV -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.A27A - Frameshift\tGCG -> GC-T\tA -> A\ngeneA p.C28A\tTGC -> GCT\tC -> A\ngeneA p.Y29T\tTAC -> ACT\tY -> T\ngeneA p.F30S\tTTC -> TCG\tF -> S\ngeneA p.V31C\tGTG -> TGC\tV -> C\ngeneA p.L32C\tCTG -> TGT\tL -> C\ngeneA p.S33R\tTCG -> CGA\tS -> R\ngeneA p.T34P\tACC -> CCG\tT -> P\ngeneA p.D35T\tGAC -> ACG\tD -> T\ngeneA p.G36V\tGGT -> GTA\tG -> V\ngeneA p.N37T\tAAC -> ACA\tN -> T\ngeneA p.E39K\tGAA -> AAA\tE -> K\ngeneA p.M40C\tATG -> TGC\tM -> C\ngeneA p.R41V\tCGT -> GTC\tR -> V\ngeneA p.L42W\tCTG -> TGG\tL -> W\ngeneA p.A43R\tGCG -> CGC\tA -> R\ngeneA p.Q44R\tCAG -> AGA\tQ -> R\ngeneA p.I45S\tATC -> TCA\tI -> S\ngeneA p.T46P\tACC -> CCT\tT -> P\ngeneA p.Y47T\tTAC -> ACC\tY -> T\ngeneA p.H48T\tCAC -> ACT\tH -> T\ngeneA p.W49G\tTGG -> GGT\tW -> G\ngeneA p.C50A\tTGC -> GCC\tC -> A\ngeneA p.P51R\tCCG -> CGT\tP -> R\ngeneA p.F52S\tTTC -> TCT\tF -> S\ngeneA p.S53R\tTCG -> CGG\tS -> R\n").SetName("Current_frameshift_unknown");
        yield return new TestCaseData("insertion", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_20_cgc p.I19_I19delinsIA 19-20" }, new string[] { "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-273 1-210 98.5915 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.I19_I19delinsIA\tAT---C -> ATCGCC\tI -> IA\tNalidixic Acid\t999",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.I19_I19delinsIA\tAT---C -> ATCGCC\tI -> IA\tNalidixic Acid\t999\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_insertion_default");
        yield return new TestCaseData("insertion", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_20_cgc p.I19_I19delinsIA 19-20" }, new string[] { "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-273 1-210 98.5915 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.I19_I19delinsIA\tAT---C -> ATCGCC\tI -> IA\tNalidixic Acid\t999",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.I19_I19delinsIA\tAT---C -> ATCGCC\tI -> IA\tNalidixic Acid\t999\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_insertion_unknown");
        yield return new TestCaseData("premature_stop", false, PointFinderTableFormat.Phenotypes, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.0476 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_premature_stop_default");
        yield return new TestCaseData("premature_stop", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_30_* p.F30* - Premature stop codon 30-30" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.0476 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_premature_stop_unknown");
        yield return new TestCaseData("rna", false, PointFinderTableFormat.Phenotypes, new string[] { "rnaB;;1;;FIX002.1_100_g r.100A>G 100-100" }, new string[] { "erythromycin" }, new string[] { "rnaB_1_FIX002.1 c1 61-299 1-240 99.1667 99.5833" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tRNA mutations\tErythromycin\t666",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nNo hit found\n\nrnaB\nMutation\tNucleotide change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tErythromycin\t666\n\ngeneC-promoter\nNo hit found\n").SetName("Current_rna_default");
        yield return new TestCaseData("rna", true, PointFinderTableFormat.Phenotypes, new string[] { "rnaB;;1;;FIX002.1_100_g r.100A>G 100-100", "rnaB;;1;;FIX002.1_150_a r.150delA 150-150" }, new string[] { "erythromycin" }, new string[] { "rnaB_1_FIX002.1 c1 61-299 1-240 99.1667 99.5833" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tRNA mutations\tErythromycin\t666\nrnaB r.150delA\tdel -> A\tRNA mutations\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nNo hit found\n\nrnaB\nMutation\tNucleotide change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tErythromycin\t666\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\nrnaB\nMutation\tNucleotide change\nrnaB r.150delA\tdel -> A\n").SetName("Current_rna_unknown");
        yield return new TestCaseData("promoter", false, PointFinderTableFormat.Phenotypes, new string[] { "geneC-promoter;;1;;FIX003.1_-12_t n.-12C>T -12--12" }, new string[] { "ampicillin", "cefotaxime" }, new string[] { "geneC-promoter_1_FIX003.1 c1 61-310 1-250 98.4000 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneC-promoter n.-12C>T\tC -> T\tPromoter mutations\tAmpicillin, Cefotaxime\t777",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nNo hit found\n\nrnaB\nNo hit found\n\ngeneC-promoter\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneC-promoter n.-12C>T\tC -> T\tPromoter mutations\tAmpicillin, Cefotaxime\t777\n").SetName("Current_promoter_default");
        yield return new TestCaseData("promoter", true, PointFinderTableFormat.Phenotypes, new string[] { "geneC-promoter;;1;;FIX003.1_-12_t n.-12C>T -12--12", "geneC-promoter;;1;;FIX003.1_1_i p.M1I 1-1", "geneC-promoter;;1;;FIX003.1_2_g p.K2G 2-2" }, new string[] { "ampicillin", "cefotaxime" }, new string[] { "geneC-promoter_1_FIX003.1 c1 61-310 1-250 98.4000 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneC-promoter n.-12C>T\tC -> T\tPromoter mutations\tAmpicillin, Cefotaxime\t777\ngeneC-promoter p.M1I\tATG -> ATA\tM -> I\tUnknown\t-\ngeneC-promoter p.K2G\tAAA -> GGA\tK -> G\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nNo hit found\n\nrnaB\nNo hit found\n\ngeneC-promoter\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneC-promoter n.-12C>T\tC -> T\tPromoter mutations\tAmpicillin, Cefotaxime\t777\n\n\nUnknown Mutations \n\ngeneC-promoter\nMutation\tNucleotide change\tAmino acid change\ngeneC-promoter p.M1I\tATG -> ATA\tM -> I\ngeneC-promoter p.K2G\tAAA -> GGA\tK -> G\n").SetName("Current_promoter_unknown");
        yield return new TestCaseData("reverse_strand", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12" }, new string[] { "ciprofloxacin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.0476 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_reverse_strand_default");
        yield return new TestCaseData("reverse_strand", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12" }, new string[] { "ciprofloxacin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.0476 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_reverse_strand_unknown");
        yield return new TestCaseData("split_hit", false, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12" }, new string[] { "ciprofloxacin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-180 1-120 98.3333 57.1429", "geneA_1_FIX001.1 c2 1-110 101-210 100.0000 52.3810" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_split_hit_default");
        yield return new TestCaseData("split_hit", true, PointFinderTableFormat.Phenotypes, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12" }, new string[] { "ciprofloxacin", "nalidixic acid" }, new string[] { "geneA_1_FIX001.1 c1 61-180 1-120 98.3333 57.1429", "geneA_1_FIX001.1 c2 1-110 101-210 100.0000 52.3810" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Current_split_hit_unknown");
        yield return new TestCaseData("low_coverage", false, PointFinderTableFormat.Phenotypes, Array.Empty<string>(), Array.Empty<string>(), Array.Empty<string>(),
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nGene found with coverage, 0.285714, below minimum coverage threshold: 0.6\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_low_coverage_default");
        yield return new TestCaseData("low_coverage", true, PointFinderTableFormat.Phenotypes, Array.Empty<string>(), Array.Empty<string>(), Array.Empty<string>(),
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nGene found with coverage, 0.285714, below minimum coverage threshold: 0.6\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n").SetName("Current_low_coverage_unknown");
        yield return new TestCaseData("wild_type", false, PointFinderTableFormat.Phenotypes, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 100.0000 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nNo mutations found in geneA\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Current_wild_type_default");
        yield return new TestCaseData("wild_type", true, PointFinderTableFormat.Phenotypes, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 100.0000 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nNo mutations found in geneA\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n").SetName("Current_wild_type_unknown");
        yield return new TestCaseData("substitutions", false, PointFinderTableFormat.ResistensOverview, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.0952 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tN, A, L, I, D, I, X, I, C,  , A, C, I, D, ,, C, I, P, R, O, F, L, O, X, A, C, I, N\t1, 1, 1",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tN, A, L, I, D, I, X, I, C,  , A, C, I, D, ,, C, I, P, R, O, F, L, O, X, A, C, I, N\t1, 1, 1\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Legacy_substitutions_default");
        yield return new TestCaseData("substitutions", true, PointFinderTableFormat.ResistensOverview, new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12", "geneA;;1;;FIX001.1_17_w p.V17W 17-17" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.0952 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tN, A, L, I, D, I, X, I, C,  , A, C, I, D, ,, C, I, P, R, O, F, L, O, X, A, C, I, N\t1, 1, 1\ngeneA p.V17W\tGTG -> TGG\tV -> W\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tN, A, L, I, D, I, X, I, C,  , A, C, I, D, ,, C, I, P, R, O, F, L, O, X, A, C, I, N\t1, 1, 1\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> TGG\tV -> W\n").SetName("Legacy_substitutions_unknown");
        yield return new TestCaseData("required_present", false, PointFinderTableFormat.ResistensOverview, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.5714 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t3, 3, 3\ngeneA p.T15I\tACC -> ATC\tT -> I\tA, M, P, I, C, I, L, L, I, N\t4, 4, 4",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t3, 3, 3\ngeneA p.T15I\tACC -> ATC\tT -> I\tA, M, P, I, C, I, L, L, I, N\t4, 4, 4\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Legacy_required_present_default");
        yield return new TestCaseData("required_present", true, PointFinderTableFormat.ResistensOverview, new string[] { "geneA;;1;;FIX001.1_13_g p.D13G 13-13", "geneA;;1;;FIX001.1_15_i p.T15I 15-15" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 98.5714 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t3, 3, 3\ngeneA p.T15I\tACC -> ATC\tT -> I\tA, M, P, I, C, I, L, L, I, N\t4, 4, 4",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t3, 3, 3\ngeneA p.T15I\tACC -> ATC\tT -> I\tA, M, P, I, C, I, L, L, I, N\t4, 4, 4\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Legacy_required_present_unknown");
        yield return new TestCaseData("premature_stop", false, PointFinderTableFormat.ResistensOverview, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.0476 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Legacy_premature_stop_default");
        yield return new TestCaseData("premature_stop", true, PointFinderTableFormat.ResistensOverview, new string[] { "geneA;;1;;FIX001.1_30_* p.F30* - Premature stop codon 30-30" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-270 1-210 99.0476 100.0000" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Legacy_premature_stop_unknown");
        yield return new TestCaseData("inframe_deletion", false, PointFinderTableFormat.ResistensOverview, Array.Empty<string>(), Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-267 1-210 98.5714 98.5714" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t1, 2, 3",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t1, 2, 3\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Legacy_inframe_deletion_default");
        yield return new TestCaseData("inframe_deletion", true, PointFinderTableFormat.ResistensOverview, new string[] { "geneA;;1;;FIX001.1_23_cac p.H22del 22-23" }, Array.Empty<string>(), new string[] { "geneA_1_FIX001.1 c1 61-267 1-210 98.5714 98.5714" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t1, 2, 3",
            "Chromosomal point mutations - Results\nSpecies: fixture_legacy\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: blast\n\n\nKnown Mutations\n\nexcluded\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.H22del\tCAC -> ---\tH -> del\tN, A, L, I, D, I, X, I, C,  , A, C, I, D\t1, 2, 3\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nNo unknown mutations found in geneA\n").SetName("Legacy_inframe_deletion_unknown");
    }

    [TestCaseSource(nameof(Cases))]
    public void FindPointMutations_MatchesResFinder(string scenario, bool unknown, PointFinderTableFormat format,
        string[] variants, string[] resistant, string[] regions, string results, string table)
    {
        var r = Run(scenario, unknown, format);
        Assert.Multiple(() =>
        {
            Assert.That(r.Regions.Select(g => $"{g.ReferenceId} {g.ContigId} {g.QueryStart}-{g.QueryEnd} {g.ReferenceStart}-{g.ReferenceEnd} {g.PercentIdentity:F4} {g.Coverage:F4}")
                .Order(StringComparer.Ordinal), Is.EqualTo(regions.Order(StringComparer.Ordinal)), "seq_regions");
            Assert.That(Variants(r), Is.EqualTo(variants), "seq_variations");
            Assert.That(Resistant(r), Is.EqualTo(resistant), "resistant antibiotics");
            Assert.That(r.Results.TrimEnd('\n'), Is.EqualTo(results.TrimEnd('\n')), "PointFinder_results.txt");
            Assert.That(r.Table.TrimEnd('\n'), Is.EqualTo(table.TrimEnd('\n')), "PointFinder_table.txt");
        });
    }

    [TestCase(false)]
    [TestCase(true)]
    public void Genes_SearchesOnlyThose_TextMatchesResFinder(bool unknown)
    {
        // ResFinder 4.7.3 -g: both text files are written, then it stops (KeyError 'excluded'); no "excluded" heading.
        var expected = Expected[unknown ? "genes_geneA/unknown" : "genes_geneA/default"];
        var r = Run("substitutions", unknown, options: new PointFinderOptions { Genes = ["geneA"] });
        Assert.Multiple(() =>
        {
            Assert.That(r.Results.TrimEnd('\n'), Is.EqualTo(expected.Results.TrimEnd('\n')));
            Assert.That(r.Table.TrimEnd('\n'), Is.EqualTo(expected.Table.TrimEnd('\n')));
        });
    }

    [Test]
    public void CorrectReferenceDefects_ListsStopCodonDrugByName()
    {
        // ResFinder joins the characters of the drug string (R, I, F, A, ...): the Premature_stop cases above.
        var r = Run("premature_stop", true, options: new PointFinderOptions { CorrectReferenceDefects = true });
        Assert.That(r.Results, Does.Contain("geneA p.F30* - Premature stop codon\tTTC -> TAA\tF -> *\tRifampicin\t-"));
        Assert.That(Run("premature_stop", true).Results, Does.Contain("\tR, I, F, A, M, P, I, C, I, N\t"));
    }

    [Test]
    public void Genes_UnknownGene_Throws()
        => Assert.Throws<ArgumentException>(() => Run("substitutions", false, options: new PointFinderOptions { Genes = ["nope"] }));

    [TestCase(-0.1, 0.6)]
    [TestCase(1.1, 0.6)]
    [TestCase(0.8, -0.1)]
    [TestCase(0.8, 1.1)]
    public void Thresholds_OutOfRange_Throw(double identity, double coverage)
        => Assert.Throws<ArgumentOutOfRangeException>(() => Run("substitutions", false,
            options: new PointFinderOptions { IdentityThreshold = identity, CoverageThreshold = coverage }));

    [Test]
    public void FindPointMutations_NullArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => FindPointMutations(null!, Database()));
        Assert.Throws<ArgumentNullException>(() => FindPointMutations(Contigs["wild_type"], null!));
    }

    [Test]
    public void Parse_GeneWithoutSequence_Throws()
        => Assert.Throws<ArgumentException>(() => PointFinderDatabase.Parse(GenesTxt, Phenotypes, new Dictionary<string, string>(), RnaGenesTxt));

    [Test]
    public void Parse_UnreadableMutationRow_Throws()
        => Assert.Throws<FormatException>(() => PointFinderDatabase.Parse(GenesTxt, "#h\ngeneA_1_FIX001.1\tAA\tX\tnot-a-number\n", Fasta, RnaGenesTxt));

    [Test]
    public void Parse_ExposesGenesAndRnaGenes()
    {
        var database = Database();
        Assert.That(database.Genes, Is.EqualTo(new[] { "geneA", "rnaB", "geneC-promoter-size-40bp" }));
        Assert.That(database.RnaGenes, Is.EqualTo(new[] { "rnaB" }));
    }

    [Test]
    public void IgnoreStopCodonsAndIgnoreIndels_ChangeTheComparison()
    {
        var withStop = Run("premature_stop", true).Variants.Select(v => v.Name).ToArray();
        var ignored = Run("premature_stop", true, options: new PointFinderOptions { IgnoreStopCodons = true }).Variants.Select(v => v.Name).ToArray();
        Assert.That(withStop, Is.EqualTo(new[] { "p.F30* - Premature stop codon" }));
        Assert.That(ignored.Length, Is.GreaterThanOrEqualTo(1));
        Assert.That(Run("insertion", true, options: new PointFinderOptions { IgnoreIndels = true }).Variants, Is.Empty);
    }
}
