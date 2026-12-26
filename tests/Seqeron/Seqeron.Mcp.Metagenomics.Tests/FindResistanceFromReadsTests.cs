using System.Globalization;
using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindAntibioticResistanceGenesInReads / FindPointMutationsInReads. Values: ResFinder 4.7.3
// with read input and kma 1.4.14 (tools/review/oracles/B17/kma_fixture.py, scenario "substitutions", single-end, with -u).
[TestFixture]
public class FindResistanceFromReadsTests
{
    private static readonly ReferenceGeneEntry[] Genes =
    [
        new("qnrX_1_FIX010", "ATGTAGCGCAGGATTTACCCGTGTCTACTCGTGCATAAGGCAGGCGTGGCCAGAGTGCTGCCATGACTGGTATCCAACGACTAAGGGGTCACTTGGTCTTCTGACTCGGCAAATGTATACCCAATTCGTGGAAATTAGTCAAGTTAACCAGTTTCGCATCTACCATTCGCTTATTGCCTGACGTCGATATGGGGTATTTATCACGTTAGGTTGAAGCTAAATGCTTGCGACGGCCGTCCTCGAAGGGATCTGACGTCAACTAAAAGTACCTTGCATTCATTAACGACGAACTACCACTAA", "qnrX", "quinolone"),
        new("qnrX_2_FIX011", "ATGTAGCGCAGGATTTACCCTTGTCTACTCGTGCATAAGGCAGGCGTGGCCAGAGTGCTGCCATGACTGGAATCCAACGACTAAGGGGTCACTTGGTCTTCTGACTCGGCAAATGTATACCCAATTCGTGGAAATTAGTCAAGTTAACCATTTTCGCATCTACCATTCGCTTATTGCCTGACGTCGATATGGGGTATTTAACACGTTAGGTTGAAGCTAAATGCTTGCGACGGCCGTCCTCGAAGGGATCTGACGTCAACAAAAAGTACCTTGCATTCATTAACGACGAACTACCACTAA", "qnrX", "quinolone"),
        new("ermY_1_FIX020", "ATGGTAACTACCTTTGTTAAGCGCTTCTGAAAGGCAACTTATTTTCGCACGGTGTCGTCCGGCACGAGCGCCAGCGGTAGGCCCTCTTTTGAGGGCTGTGATGGTCGAGCCAAGTGGATGCAGGGAAGAGCTTTGCACCGCTATGGTACAACAGAACTTTCATAGGACAAGTCATGCCCATGAATTGCTTAACTTCATAGATCATTATCCGGATAGCTGCAGCTGGCACTACCCCACTAG", "ermY", "macrolide"),
    ];

    private static readonly string[] AcquiredContigs = ["TAGCAGGCCATCCGTTCCCCGGTCGCTGAGTTCGGTAAAGTCTCGAACGGCAATTCACGTGCCAGCGAAGTCTGTCGACTCTCGTGCGGACATCACGCCGCTTGATGCTAAACTTGTATGCCCTGAGCAATGGGAAGCAGACATGGGCTCATGTAGCGCAGGATTTACCCGTGTCTACTCGTGCATAAGGAAGGCGTGGCCAGAGTGCTGCCATGACTGGTATCCAACGACTAAGGGGTCACTTGGTCTTCTGACTCGGCAAATGTATACCCAATTCGTGGAAATTAGTCAAGTTAACCAGTTTCGCATCTACCATTCGCTTATTGCCTGACGTCGATATGGGGTATTTATCACGTTAGGTTGAAGCTAAATGCTTGCGACGGCCGTCCTCGAAGGGATCTGACGTCAACTAAAAGTACCTTGCATTCATTAACGACGAACTACCACTAAGACCCGGTCCCAAATACTTTTACAGGAGCACTCCAGCTGTTTCTTATCCACCCCTCGCGGCACAAACTGTGTAAAGTTGTATAACATCACTCGGGGCAGTCTCAACTAGTGCCTTGGGGGAGATACCCGTCCATTAGTTTAGTAGAGTCC", "TCGAGGAAGTAAATTAACGCCTTAATCTCAGAGCAGATTGGATTGAATTGCAAAGTTTATATACCCTTGATGCACGCGATGTGATCTAACTTACCCGAGCATTCTATGTGACTCATGTGAGGCCGCCGAACTATCCGGTGCCCTCCGTCGATGGTAACTACCTTTGTTAAGCGCTTCTGAAAGGCAACTTATTTTCGCACGGTGTCGTCCGGCACGAGCGCCAGCGGTAGGCCCTCTTTTGAGGGCTGTGATGGTCGAGCCAAGTGGATGCAGGGAAGAGCTTTGCACCGCTATGGTACAACAGAACTTTCATAGGACAAGTCATGCCCATGAATTGCTTTCGATTTGTGATTGAGTGCCGTCGCGGAAAATTCGGTTGTTCGTATTCATCTACCTCCTGCTGATCGCGCAGGATTAACGGTATGGCCCCTCCTGACCCAAGCACCTCCTGAAGACAATCCGGCTTGGGACCGTGGGAGTGGCCAAATCC"];

    // 100 bp every 9 bp, every second read reverse complemented, all qualities 'I'.
    private static List<SequencingReadInput> Tile(params string[] sources)
    {
        var reads = new List<SequencingReadInput>();
        foreach (var source in sources)
        {
            for (int i = 0, start = 0; start + 100 <= source.Length; i++, start += 9)
            {
                string read = source.Substring(start, 100);
                if (i % 2 == 1)
                    read = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(read);
                reads.Add(new SequencingReadInput(read, new string('I', read.Length)));
            }
        }

        return reads;
    }

    private static string Line(string id, double identity, double coverage, double depth, int start, int end)
        => string.Create(CultureInfo.InvariantCulture, $"{id} {identity:F2} {coverage:F2} {depth:F2} {start}-{end}");

    [Test]
    public void FindResistanceGenesInReads_Binding_EqualsResFinder()
    {
        var r = MetagenomicsTools.FindResistanceGenesInReads(Tile(AcquiredContigs), Genes, identityThreshold: 0.75);

        Assert.That(r.Hits.Select(h => Line(h.ReferenceId, 100 * h.Identity, 100 * h.Coverage, h.Depth, h.ReferenceStart, h.ReferenceEnd)),
            Is.EquivalentTo(new[] { "qnrX_1_FIX010 99.67 100.00 10.13 1-301", "ermY_1_FIX020 83.33 89.17 7.01 1-215" }));
    }

    [Test]
    public void FindPointMutationsInReads_Binding_EqualsResFinder()
    {
        var r = MetagenomicsTools.FindPointMutationsInReads(Tile(FindPointMutationsTests.Contigs[0].Sequence),
            FindPointMutationsTests.Database(), includeUnknownMutations: true, species: "fixture");

        Assert.Multiple(() =>
        {
            Assert.That(r.Regions.Select(g => Line(g.ReferenceId, g.Identity, g.Coverage, g.Depth, g.ReferenceStart, g.ReferenceEnd)),
                Is.EqualTo(new[] { "geneA_1_FIX001.1 98.10 100.00 9.43 1-211" }));
            Assert.That(r.Variants.Select(v => $"{v.ReferenceId} {v.Name} {v.Position}-{v.EndPosition}"),
                Is.EquivalentTo(new[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12", "geneA;;1;;FIX001.1_17_w p.V17W 17-17" }));
            Assert.That(r.Phenotypes.Where(p => p.Resistant).Select(p => p.Antibiotic), Is.EquivalentTo(new[] { "ciprofloxacin", "nalidixic acid" }));
            Assert.That(r.Results, Is.EqualTo("Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\ngeneA p.V17W\tGTG -> TGG\tV -> W\tUnknown\t-"));
            Assert.That(r.Table, Is.EqualTo("Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> TGG\tV -> W\n"));
        });
    }

    [Test]
    public void FindResistanceFromReads_InvalidArguments_Throw()
    {
        var reads = Tile(AcquiredContigs[0]);
        Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.FindResistanceGenesInReads(null!, Genes));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.FindResistanceGenesInReads(reads, null!));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindResistanceGenesInReads(reads, Genes, mates: []));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.FindPointMutationsInReads(reads, null!));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindPointMutationsInReads(reads,
            FindPointMutationsTests.Database("nope")));
    }
}
