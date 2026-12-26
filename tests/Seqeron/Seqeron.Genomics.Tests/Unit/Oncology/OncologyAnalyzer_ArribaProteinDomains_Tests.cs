// ONCO-FUSION-003 — retained protein domains of a fusion (review campaign 2026-09, B23, WP13 / A1-31).
// Expected values come from EXECUTING the original Arriba v2.5.1 functions load_protein_domains and annotate_retained_protein_domains (suhrig/arriba 02bfd7d,
// source/annotate_protein_domains.cpp; driver domreal13.cpp) on real entries of database/protein_domains_hg38_GRCh38_v2.5.1.gff3 (Arriba: MIT License; domains obtained from Pfam, CC0,
// Finn RD et al. 2016, Nucleic Acids Res 44:D279-D285). Data: TestData/Oncology/arriba_protein_domains_pfam_oracle.tsv.gz.
// Random overlapping domains with special names are covered by OncologyAnalyzer_FusionTranscripts_Tests (domain column of the synthetic oracle).

using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaProteinDomains_Tests
{
    private static readonly Lazy<(FusionGeneAnnotation Genes, FusionProteinDomainAnnotation Domains, List<string[]> Cases)> Pfam = new(() =>
    {
        Dictionary<string, List<string>> s = OncologyAnalyzer_FusionTranscripts_Tests.ReadSections("arriba_protein_domains_pfam_oracle.tsv.gz");
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf(s["genes"]));
        return (genes, LoadProteinDomains(s["domains"], genes), s["cases"].Select(l => l.Split('\t')).ToList());
    });

    private static string Annotate(string gene5, long position5, bool downstream5, string gene3, long position3, bool downstream3)
    {
        FusionGene a = Pfam.Value.Genes.FindGene(gene5)!, b = Pfam.Value.Genes.FindGene(gene3)!;
        return AnnotateRetainedProteinDomains(Pfam.Value.Domains, a, At(a, position5, downstream5), b, At(b, position3, downstream3));
    }

    private static FusionGenomicBreakpoint At(FusionGene gene, long position, bool downstream) =>
        new(gene.Chromosome, position, downstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);

    [Test]
    public void AnnotateRetainedProteinDomains_RealPfamEntriesEqualExecutedArriba()
    {
        List<string> mismatches = Pfam.Value.Cases
            .Select(c => (Expected: c, Actual: Annotate(c[0], long.Parse(c[1]), c[2] == "1", c[3], long.Parse(c[4]), c[5] == "1")))
            .Where(x => x.Actual != x.Expected[6]).Select(x => $"{string.Join(' ', x.Expected)} <> {x.Actual}").ToList();
        Assert.Multiple(() =>
        {
            Assert.That(Pfam.Value.Domains.Domains, Has.Count.EqualTo(170));
            Assert.That(Pfam.Value.Domains.SkippedRecords, Is.Zero);
            Assert.That(Pfam.Value.Cases, Has.Count.EqualTo(900));
            Assert.That(Pfam.Value.Cases.Count(c => c[6] != "."), Is.GreaterThan(850), "the oracle must not be trivial");
            Assert.That(mismatches, Is.Empty);
        });
    }

    // EML4-ALK E13;A20 and E6;A20 (GRCh38); executed Arriba on the Ensembl 116 models.
    [TestCase(42295516L, "HELP_motif(100%),WD_domain__G-beta_repeat(25%)|Protein_kinase_domain(100%)")]
    [TestCase(42264731L, "|Protein_kinase_domain(100%)")]
    public void AnnotateRetainedProteinDomains_Eml4Alk(long eml4Breakpoint, string expected) =>
        Assert.That(Annotate("EML4", eml4Breakpoint, true, "ALK", 29223528, true), Is.EqualTo(expected));

    [Test]
    public void GetRetainedProteinDomains_ReportsKinaseDomainOfTheThreePrimePartner()
    {
        FusionGene alk = Pfam.Value.Genes.FindGene("ENSG00000171094.19")!;
        IReadOnlyList<RetainedProteinDomain> retained = GetRetainedProteinDomains(Pfam.Value.Domains, alk, At(alk, 29223528, true), isFivePrimePartner: false);
        Assert.That(retained, Is.EqualTo(new[] { new RetainedProteinDomain("Protein_kinase_domain", 100) }));
        Assert.That(GetRetainedProteinDomains(Pfam.Value.Domains, alk, At(alk, 29223528, true), isFivePrimePartner: true), Is.Empty, "antisense as 5' partner");
    }

    [Test]
    public void AnnotateRetainedProteinDomains_AntisensePartnersGiveDot() =>
        Assert.That(Annotate("EML4", 42295516, false, "ALK", 29223528, false), Is.EqualTo("."));

    private static string Gene(string type) => $"1\ts\t{type}\t1001\t2000\t.\t+\t{(type == "CDS" ? "0" : ".")}\tgene_id \"ENSG7.3\"; transcript_id \"T\"; gene_name \"G\";";

    [Test]
    public void LoadProteinDomains_AttributesNamesAndSkippedRecords()
    {
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf([Gene("exon"), Gene("CDS")]));
        string Domain(string contig, string attributes) => $"{contig}\tpfam\tprotein_domain\t1101\t1200\t0\t+\t.\t{attributes}";
        FusionProteinDomainAnnotation domains = LoadProteinDomains(
        [
            "# comment", Domain("chr1", "Name=Zinc finger%2C C2H2 type;gene_id=ENSG7.9;gene_name=other"), Domain("1", "Name=a|b;gene_id=unknown;gene_name=G"),
            Domain("1", "Name=no gene;gene_id=unknown;gene_name=unknown"), Domain("2", "Name=no contig;gene_id=ENSG7;gene_name=G"), Domain("1", "gene_id=ENSG7;gene_name=G"), Domain("1", "Name=no symbol;gene_id=ENSG7"),
        ], genes);
        Assert.Multiple(() =>
        {
            Assert.That(domains.Domains.Select(d => (d.Name, d.Gene.GeneName, d.Start, d.End, d.Length)), Is.EqualTo(new[] { ("Zinc_finger__C2H2_type", "G", 1101L, 1200L, 100L), ("a_b", "G", 1101L, 1200L, 100L) }));
            Assert.That(domains.SkippedRecords, Is.EqualTo(4));
        });
    }

    // A3-16: load_protein_domains reads the text of the line. The first "gene_name=" counts, also at the end of another name; %FF is no UTF-8, %2 at the end is no code; "Name=" may be empty.
    // The results are those of the executed load_protein_domains ("harness18 domains"), except for the two intervals that GFF3 does not allow: Arriba keeps them. The whole program with irregular files is compared in OncologyAnalyzer_ArribaOutput_Tests (cases 5000000 and higher).
    [TestCase("1", 1101, 1200, "Name=D;gene_id=ENSG7;ref_gene_name=G;gene_name=other", "D")]
    [TestCase("1", 1101, 1200, "Name=D;ref_gene_id=ENSG7;gene_id=other;gene_name=other", "D")]
    [TestCase("1", 1101, 1200, "signature_Name=S;Name=D;gene_id=ENSG7;gene_name=G", "S")]
    [TestCase("1", 1101, 1200, "note;;x;Name=D;Name=E;gene_id=ENSG7;gene_name=G", "D")]
    [TestCase("1", 1101, 1200, "Name=a%FFb%c3%A9%2;gene_id=ENSG7;gene_name=G", "a_b__%2")]
    [TestCase("1", 1101, 1200, "Name=%2541;gene_id=ENSG7;gene_name=G", "%41")]
    [TestCase("1", 1101, 1200, "Name=D%41;gene_id=ENSG7;gene_name=G", "DA")]
    [TestCase("1", 1101, 1200, "Name=;gene_id=ENSG7;gene_name=", "")]
    [TestCase("1", 1200, 1200, "Name=D;gene_id=;gene_name=G", "D")]
    [TestCase("1", 0, 1200, "Name=D;gene_id=ENSG7;gene_name=G", null)]
    [TestCase("1", 1201, 1200, "Name=D;gene_id=ENSG7;gene_name=G", null)]
    [TestCase("1", 1101, 1200, "name=D;gene_id=ENSG7;gene_name=G", null)]
    [TestCase("", 1101, 1200, "Name=D;gene_id=ENSG7;gene_name=G", null)]
    public void LoadProteinDomains_Line_IsReadAsText(string contig, int start, int end, string attributes, string? name)
    {
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf([Gene("exon"), Gene("CDS")]));
        FusionProteinDomainAnnotation domains = LoadProteinDomains(["", $"{contig}\tpfam\tprotein_domain\t{start}\t{end}\t0\t+\t.\t{attributes}\r"], genes);
        Assert.That(domains.Domains.Select(d => (d.Name, d.Start, d.End)), Is.EqualTo(name is null ? [] : new[] { (name, (long)start, (long)end) }));
        Assert.That(domains.SkippedRecords, Is.EqualTo(name is null ? 1 : 0));
    }

    [Test]
    public void LoadProteinDomains_Records_FirstAttributeWithTheEndingCounts()
    {
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf([Gene("exon"), Gene("CDS")]));
        IEnumerable<GffParser.GffRecord> records = GffParser.ParseGff3(["1\tpfam\tprotein_domain\t1101\t1200\t0\t+\t.\tName=D%2CE;ref_gene_id=ENSG7;gene_id=other;ref_gene_name=other"]);
        Assert.That(LoadProteinDomains(records, genes).Domains.Select(d => (d.Name, d.Gene.GeneName)), Is.EqualTo(new[] { ("D_E", "G") }));
    }

    [Test]
    public void GetRetainedProteinDomains_BreakpointBaseIsRetainedAndPercentageIsTruncated()
    {
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf([Gene("exon"), Gene("CDS")]));
        FusionGene gene = genes.Genes.Single();
        FusionProteinDomainAnnotation domains = LoadProteinDomains(["1\tp\td\t1101\t1300\t0\t+\t.\tName=D;gene_id=ENSG7;gene_name=G"], genes);
        string At5(long p) => string.Join(',', GetRetainedProteinDomains(domains, gene, At(gene, p, true), true));
        string At3(long p) => string.Join(',', GetRetainedProteinDomains(domains, gene, At(gene, p, false), false));
        Assert.That(new[] { At5(1100), At5(1101), At5(1102), At5(1299), At5(1300), At3(1101), At3(1102), At3(1300), At3(1301) },
            Is.EqualTo(new[] { "", "D(0%)", "D(1%)", "D(99%)", "D(100%)", "D(100%)", "D(99%)", "D(0%)", "" }));
    }

    [Test]
    public void GetRetainedProteinDomains_NonCodingGeneHasNoDomains()
    {
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf([Gene("exon")]));
        FusionGene gene = genes.Genes.Single();
        FusionProteinDomainAnnotation domains = LoadProteinDomains(["1\tp\td\t1101\t1300\t0\t+\t.\tName=D;gene_id=ENSG7;gene_name=G"], genes);
        Assert.That(GetRetainedProteinDomains(domains, gene, At(gene, 1300, true), true), Is.Empty);
    }

    /// <summary>
    /// annotate_retained_protein_domains (v2.5.1) reports nothing if <c>predicted_strands_ambiguous || predicted_strand != gene-&gt;strand</c>, and takes the retained side from the direction of the breakpoint. The overload
    /// without strand derives it from that side, so it needs the matching role of the partner.
    /// </summary>
    [TestCase(FusionTranscribedStrand.Forward, true, "D(50%)")]
    [TestCase(FusionTranscribedStrand.Forward, false, "D(50%)")]
    [TestCase(FusionTranscribedStrand.Reverse, true, "")]
    [TestCase(FusionTranscribedStrand.Reverse, false, "")]
    [TestCase(FusionTranscribedStrand.Unknown, true, "")]
    [TestCase(FusionTranscribedStrand.Unknown, false, "")]
    public void GetRetainedProteinDomains_TranscribedStrand_DecidesTheSense(FusionTranscribedStrand strand, bool downstream, string expected)
    {
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(OncologyAnalyzer_FusionTranscripts_Tests.ParseGtf([Gene("exon"), Gene("CDS")]));
        FusionGene gene = genes.Genes.Single();
        FusionProteinDomainAnnotation domains = LoadProteinDomains(["1\tp\td\t1101\t1300\t0\t+\t.\tName=D;gene_id=ENSG7;gene_name=G"], genes);
        FusionGenomicBreakpoint at = At(gene, downstream ? 1200 : 1201, downstream);
        Assert.Multiple(() =>
        {
            Assert.That(string.Join(',', GetRetainedProteinDomains(domains, gene, at, strand)), Is.EqualTo(expected));
            Assert.That(string.Join(',', GetRetainedProteinDomains(domains, gene, at, isFivePrimePartner: downstream)), Is.EqualTo("D(50%)"));
            Assert.That(GetRetainedProteinDomains(domains, gene, at, isFivePrimePartner: !downstream), Is.Empty);
        });
    }

    [Test]
    public void AnnotateRetainedProteinDomains_TranscribedStrands_EqualTheColumn()
    {
        FusionGene eml4 = Pfam.Value.Genes.FindGene("EML4")!, alk = Pfam.Value.Genes.FindGene("ALK")!; // forward and reverse strand
        string Column(FusionTranscribedStrand strand5, FusionTranscribedStrand strand3) =>
            AnnotateRetainedProteinDomains(Pfam.Value.Domains, eml4, At(eml4, 42295516, true), strand5, alk, At(alk, 29223528, true), strand3);
        Assert.Multiple(() =>
        {
            Assert.That(Column(FusionTranscribedStrand.Forward, FusionTranscribedStrand.Reverse), Is.EqualTo("HELP_motif(100%),WD_domain__G-beta_repeat(25%)|Protein_kinase_domain(100%)"));
            Assert.That(Column(FusionTranscribedStrand.Forward, FusionTranscribedStrand.Forward), Is.EqualTo("HELP_motif(100%),WD_domain__G-beta_repeat(25%)|"));
            Assert.That(Column(FusionTranscribedStrand.Reverse, FusionTranscribedStrand.Reverse), Is.EqualTo("|Protein_kinase_domain(100%)"));
            Assert.That(Column(FusionTranscribedStrand.Unknown, FusionTranscribedStrand.Unknown), Is.EqualTo("."));
        });
    }

    [Test]
    public void ProteinDomains_InvalidArguments()
    {
        FusionGene eml4 = Pfam.Value.Genes.FindGene("EML4")!;
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => LoadProteinDomains((IEnumerable<GffParser.GffRecord>)null!, Pfam.Value.Genes));
            Assert.Throws<ArgumentNullException>(() => LoadProteinDomains(Array.Empty<string>(), null!));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(null!, eml4, At(eml4, 42295516, true), true));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(Pfam.Value.Domains, null!, At(eml4, 42295516, true), true));
            Assert.Throws<ArgumentException>(() => GetRetainedProteinDomains(Pfam.Value.Domains, eml4, new FusionGenomicBreakpoint("3", 42295516, BreakpointDirection.Downstream), true));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(null!, eml4, At(eml4, 42295516, true), FusionTranscribedStrand.Forward));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(Pfam.Value.Domains, null!, At(eml4, 42295516, true), FusionTranscribedStrand.Forward));
            Assert.Throws<ArgumentException>(() => GetRetainedProteinDomains(Pfam.Value.Domains, eml4, new FusionGenomicBreakpoint("3", 42295516, BreakpointDirection.Downstream), FusionTranscribedStrand.Unknown));
        });
    }
}
