using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.RunResFinder / RunResFinderOnReads. Values: ResFinder 4.7.3 (PyPI), see
// tools/review/oracles/B17/resfinder_run_fixture.py (two classes holding genes 98 % identical).
[TestFixture]
public class RunResFinderTests
{
    private static ResFinderDatabaseInput Database() => new(
        [new("aminoglycoside", ">aac(9)-T_1_FIXA01\nCCTACTACTCTCACCCCTTGCAAGAAATGGTTCAGCTTCAAACAATCGAGATATTAAGACACGGTGTTAACAATACAATAGTCAGCAAAATAGTGTAAACTCGCCTTGAACAACTCGACGGTTCTCAAAACCACCACCAATTATCGCCAAGGTCTTGGGGTAGTAAGCGCCGTAGCTGAAAAAACTAGATTTCTGGATAG\n"), new("quinolone", ">qnrT_1_FIXQ01\nCCTACTACTCTCACCCCTTGCAAGAAATGGATCAGCTTCAAACAATCGAGATATTAAGACACGGTGTTAACAATACAATAATCAGCAAAATAGTGTAAACTCGCCTTGAACAACTCGACGGTTCTCAAAAACACCACCAATTATCGCCAAGGTCTTGGGGTAGTAAGCGCCGTAGCTGAACAAACTAGATTTCTGGATAG\n"), new("beta-lactam", ">blaT_1_FIXB01\nTCGCAGCGCTATATTGCTTTCCAGACCAAGCTACGTTTCGCACTGTATAGCGTGGAGTAAGCGGCCAGTACACTTCCATTGAGTGTTCATGCCCCGAGTACGGGTTGGTGTTGGGTGTTGGAGTGCCCTCAAGCCTGATGCGTCATCAAGGCGTTGAAAGGATAGAGAGTGGTGTGGGCGGTAGAAGAAATCTATATCCTGTAGCAAAAGCCGGACCAGTCCCGCAAATAATGCGGATGC\n")],
        "Gene_accession no.\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired_gene\naac(9)-T_1_FIXA01\tAminoglycoside\tGentamicin, Tobramycin\t1001\tEnzymatic modification\tnote A\t\nqnrT_1_FIXQ01\tQuinolone\tCiprofloxacin\t2002, 2003\tTarget protection\t\t\nblaT_1_FIXB01\tBeta-lactam\tAmpicillin, Unknown Beta-lactam\t3003\tEnzymatic inactivation\tnote B\t\n",
        "Aminoglycoside\tUnknown Aminoglycoside\tGentamicin\tTobramycin\nBeta-lactam\tUnknown Beta-lactam\tAmpicillin\tCefotaxime\nQuinolone\tUnknown Quinolone\tCiprofloxacin\tNalidixic acid\nMacrolide\tUnknown Macrolide\tErythromycin\n",
        "# db\nbeta-lactam\tBeta-lactam\tx\naminoglycoside\tAminoglycoside\tx\nquinolone\tQuinolone\tx\n",
        "# panels\n:Panel:escherichia coli\nampicillin\nciprofloxacin\ngentamicin\nnalidixic acid\ncolistin\n");

    private const string Contig =
        "TGAGAGTTTGCCAGTGCACCAAGTCCCGGACGTCGCCGCTCCTACTACTCTCACCCCTTGCAAGAAATGGTTCAGCTTCAAACAATCGAGATATTAAGACACGGTGTTAACAATACAATAGTCAGCAAAATAGTGTAAACTCGCCTTGAACAACTCGACGGTTCTCAAAACCACCACCAATTATCGCCAAGGTCTTGGGGTAGTAAGCGCCGTAGCTGAAAAAACTAGATTTCTGGATAGTGATGAAATGCAGATGCGAACGCTGAGTGTATGTCGGTCA";

    private static readonly string[] Resistant = ["ciprofloxacin", "gentamicin", "nalidixic acid", "tobramycin"];

    [Test]
    public void RunResFinder_Schema_ValidatesCorrectly()
    {
        GeneInput[] contigs = [new("c1", Contig)];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.RunResFinder(null!, Database()));
            Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.RunResFinder(contigs, null!));
            Assert.Throws<ArgumentNullException>(() => MetagenomicsTools.RunResFinderOnReads(null!, Database()));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.RunResFinder(contigs, Database() with
            {
                DatabaseFasta = [new("quinolone", "x"), new("quinolone", "y")],
            }));
            Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsTools.RunResFinder(contigs, Database(), identityThreshold: 1.5));
        });
    }

    [Test]
    public void RunResFinder_GenesAndPointMutation_PredictsPhenotype()
    {
        var r = MetagenomicsTools.RunResFinder(
            [new("c1", Contig), .. FindPointMutationsTests.Contigs.Select(c => new GeneInput("c3", c.Sequence))],
            Database(), FindPointMutationsTests.Database(), species: "ecoli");

        Assert.Multiple(() =>
        {
            Assert.That(r.Genes.Select(g => $"{g.Database} {g.Gene} {g.Identity:F0} {g.Coverage:F0} {g.ContigStart}-{g.ContigEnd}"),
                Is.EqualTo(new[] { "aminoglycoside aac(9)-T 100 100 41-240", "quinolone qnrT 98 100 41-240" }));
            Assert.That(r.Variants.Select(v => v.Name), Is.EqualTo(new[] { "p.S12L" }));
            Assert.That(r.Phenotypes.Where(p => p.Resistant).Select(p => p.Antibiotic).Order(StringComparer.Ordinal), Is.EqualTo(Resistant));
            Assert.That(r.Phenotypes.Single(p => p.Antibiotic == "ciprofloxacin").Genes, Is.EqualTo(new[] { "qnrT (qnrT_FIXQ01)" }));
            Assert.That(r.PhenotypeTable, Does.Contain("nalidixic acid\tquinolone\tResistant\t3\t\n"));
            Assert.That(r.SpeciesPhenotypeTable, Does.Contain("colistin\tNA\tNA\tNA\tNot in database"));
            Assert.That(r.ResFinderFiles!.ResultsTab, Does.Contain("aac(9)-T\t100.00\t200/200\t100.0\t1..200\tc1\t41..240"));
            Assert.That(r.Json, Does.Contain("\"software_name\":\"ResFinder\""));
            Assert.That(r.PointFinderResults, Does.Contain("geneA p.S12L"));
            Assert.That(r.DisinFinderFiles, Is.Null);
        });
    }

    [Test]
    public void RunResFinderOnReads_AcquiredGenes_PredictsPhenotype()
    {
        // 100 bp reads every 4 bp of the contig.
        var reads = Enumerable.Range(0, ((Contig.Length - 100) / 4) + 1)
            .Select(i => new SequencingReadInput(Contig.Substring(i * 4, 100), new string('I', 100))).ToList();

        var r = MetagenomicsTools.RunResFinderOnReads(reads, Database());

        Assert.Multiple(() =>
        {
            Assert.That(r.Genes.Select(g => $"{g.Gene} {g.Identity:F0} {g.Coverage:F0}"),
                Is.EqualTo(new[] { "aac(9)-T 100 100", "qnrT 98 100" }));
            Assert.That(r.Genes.All(g => g.ContigId is null && g.Depth > 0), Is.True);
            Assert.That(r.Phenotypes.Where(p => p.Resistant).Select(p => p.Antibiotic).Order(StringComparer.Ordinal),
                Is.EqualTo(new[] { "ciprofloxacin", "gentamicin", "tobramycin" }));
            Assert.That(r.PointFinderResults, Is.Null);
        });
    }
}
