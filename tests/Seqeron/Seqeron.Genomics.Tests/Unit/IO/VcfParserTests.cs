namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Tests for the VCF format parser.
/// </summary>
[TestFixture]
public class VcfParserTests
{
    #region Test Data

    private const string SimpleVcf = @"##fileformat=VCFv4.3
##INFO=<ID=DP,Number=1,Type=Integer,Description=""Total Depth"">
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=""Read Depth"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1	Sample2
chr1	100	rs123	A	G	99	PASS	DP=50	GT:DP	0/1:25	1/1:30
chr1	200	.	C	T	50	.	DP=30	GT:DP	0/0:15	0/1:20
chr2	300	rs456	G	A,C	80	PASS	DP=40	GT:DP	1/2:20	0/1:25";

    private const string VcfWithIndels = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	AT	99	PASS	.
chr1	200	.	ATG	A	99	PASS	.
chr1	300	.	A	G	99	PASS	.";

    private const string VcfWithFilters = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.
chr1	200	.	C	T	20	LowQual	.
chr1	300	.	G	A	10	LowQual;LowCov	.";

    #endregion

    #region Basic Parsing Tests

    [Test]
    public void Parse_SimpleVcf_ReturnsCorrectRecords()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();

        Assert.That(records, Has.Count.EqualTo(3));
        Assert.Multiple(() =>
        {
            // Record 0: chr1 100 rs123 A G 99 PASS DP=50
            Assert.That(records[0].Chrom, Is.EqualTo("chr1"));
            Assert.That(records[0].Pos, Is.EqualTo(100));
            Assert.That(records[0].Id, Is.EqualTo("rs123"));
            Assert.That(records[0].Ref, Is.EqualTo("A"));
            Assert.That(records[0].Alt, Is.EqualTo(new[] { "G" }));
            Assert.That(records[0].Qual, Is.EqualTo(99.0));
            Assert.That(records[0].Filter, Is.EqualTo(new[] { "PASS" }));

            // Record 1: chr1 200 . C T 50 . DP=30
            Assert.That(records[1].Chrom, Is.EqualTo("chr1"));
            Assert.That(records[1].Pos, Is.EqualTo(200));
            Assert.That(records[1].Id, Is.EqualTo("."));
            Assert.That(records[1].Ref, Is.EqualTo("C"));
            Assert.That(records[1].Alt, Is.EqualTo(new[] { "T" }));
            Assert.That(records[1].Qual, Is.EqualTo(50.0));
            Assert.That(records[1].Filter, Is.Empty);

            // Record 2: chr2 300 rs456 G A,C 80 PASS DP=40
            Assert.That(records[2].Chrom, Is.EqualTo("chr2"));
            Assert.That(records[2].Pos, Is.EqualTo(300));
            Assert.That(records[2].Id, Is.EqualTo("rs456"));
            Assert.That(records[2].Ref, Is.EqualTo("G"));
            Assert.That(records[2].Alt, Is.EqualTo(new[] { "A", "C" }));
            Assert.That(records[2].Qual, Is.EqualTo(80.0));
            Assert.That(records[2].Filter, Is.EqualTo(new[] { "PASS" }));
        });
    }

    [Test]
    public void Parse_EmptyContent_ReturnsEmpty()
    {
        var records = VcfParser.Parse("").ToList();
        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_NullContent_ReturnsEmpty()
    {
        var records = VcfParser.Parse((string)null!).ToList();
        Assert.That(records, Is.Empty);
    }

    [Test]
    public void Parse_SkipsMetadataLines()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();

        // SimpleVcf has 4 ## metadata lines + 1 #CHROM header → none become records
        Assert.That(records, Has.Count.EqualTo(3));
        Assert.That(records.All(r => !r.Chrom.Contains('#')), Is.True, "No metadata content in records");
    }

    [Test]
    public void Parse_MultipleAlternates_ParsedCorrectly()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var multiAlt = records.First(r => r.Alt.Length > 1);

        Assert.That(multiAlt.Alt, Is.EqualTo(new[] { "A", "C" }));
    }

    #endregion

    #region Header Parsing Tests

    [Test]
    public void ParseWithHeader_ReturnsHeaderAndRecords()
    {
        var (header, records) = VcfParser.ParseWithHeader(SimpleVcf);

        Assert.That(header.FileFormat, Is.EqualTo("VCFv4.3"));
        Assert.That(header.InfoFields.Count, Is.EqualTo(1));
        Assert.That(header.FormatFields.Count, Is.EqualTo(2));
        Assert.That(records.Count(), Is.EqualTo(3));
    }

    [Test]
    public void ParseWithHeader_SampleNames_Parsed()
    {
        var (header, _) = VcfParser.ParseWithHeader(SimpleVcf);

        Assert.That(header.SampleNames, Is.EqualTo(new[] { "Sample1", "Sample2" }));
    }

    [Test]
    public void ParseWithHeader_InfoFields_Parsed()
    {
        var (header, _) = VcfParser.ParseWithHeader(SimpleVcf);
        var dpInfo = header.InfoFields.FirstOrDefault(i => i.Id == "DP");

        Assert.That(dpInfo.Type, Is.EqualTo("Integer"));
        Assert.That(dpInfo.Description, Is.EqualTo("Total Depth"));
    }

    #endregion

    #region Variant Classification Tests

    [Test]
    public void ClassifyVariant_SNP_ReturnsSnp()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var snp = records.First(r => r.Ref.Length == 1 && r.Alt[0].Length == 1);

        Assert.That(VcfParser.ClassifyVariant(snp), Is.EqualTo(VcfParser.VariantType.SNP));
    }

    [Test]
    public void ClassifyVariant_Insertion_ReturnsInsertion()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var insertion = records.First(r => r.Ref == "A" && r.Alt[0] == "AT");

        Assert.That(VcfParser.ClassifyVariant(insertion), Is.EqualTo(VcfParser.VariantType.Insertion));
    }

    [Test]
    public void ClassifyVariant_Deletion_ReturnsDeletion()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var deletion = records.First(r => r.Ref == "ATG" && r.Alt[0] == "A");

        Assert.That(VcfParser.ClassifyVariant(deletion), Is.EqualTo(VcfParser.VariantType.Deletion));
    }

    [Test]
    public void IsSNP_ForSnp_ReturnsTrue()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var snp = records.First(r => r.Ref == "A" && r.Alt[0] == "G");

        Assert.That(VcfParser.IsSNP(snp), Is.True);
    }

    [Test]
    public void IsIndel_ForInsertion_ReturnsTrue()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var insertion = records.First(r => r.Alt[0] == "AT");

        Assert.That(VcfParser.IsIndel(insertion), Is.True);
    }

    [Test]
    public void GetVariantLength_Insertion_ReturnsCorrectLength()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var insertion = records.First(r => r.Alt[0] == "AT");

        Assert.That(VcfParser.GetVariantLength(insertion), Is.EqualTo(1)); // AT - A = 1
    }

    [Test]
    public void GetVariantLength_Deletion_ReturnsCorrectLength()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var deletion = records.First(r => r.Ref == "ATG");

        Assert.That(VcfParser.GetVariantLength(deletion), Is.EqualTo(2)); // ATG - A = 2
    }

    [Test]
    public void ClassifyVariant_MNP_ReturnsMnp()
    {
        // MNP: Multi-nucleotide polymorphism - ref and alt same length > 1
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	AT	GC	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(records, Has.Count.EqualTo(1));
        Assert.That(VcfParser.ClassifyVariant(records[0]), Is.EqualTo(VcfParser.VariantType.MNP));
    }

    [Test]
    public void ClassifyVariant_Symbolic_ReturnsSymbolic()
    {
        // Symbolic alleles: structural variants like <DEL>, <INS>, <DUP>
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	<DEL>	99	PASS	.
chr1	200	.	A	<INS>	99	PASS	.
chr1	300	.	A	<DUP>	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(records, Has.Count.EqualTo(3));
        Assert.Multiple(() =>
        {
            Assert.That(VcfParser.ClassifyVariant(records[0]), Is.EqualTo(VcfParser.VariantType.Symbolic));
            Assert.That(VcfParser.ClassifyVariant(records[1]), Is.EqualTo(VcfParser.VariantType.Symbolic));
            Assert.That(VcfParser.ClassifyVariant(records[2]), Is.EqualTo(VcfParser.VariantType.Symbolic));
        });
    }

    [Test]
    public void ClassifyVariant_Complex_ReturnsComplex()
    {
        // Complex: both ref and alt lengths differ but don't fit insertion/deletion pattern
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	ATG	CT	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(records, Has.Count.EqualTo(1));
        Assert.That(VcfParser.ClassifyVariant(records[0]), Is.EqualTo(VcfParser.VariantType.Complex));
    }

    [Test]
    public void ClassifyVariant_BreakendSymbolic_ReturnsSymbolic()
    {
        // Per VCF 4.3 spec (Danecek 2011 Fig 1): 4 breakend forms:
        //   ]p]t  [p[t  t[p[  t]p]
        // Cases starting with brackets AND cases starting with bases
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	]chr2:500]A	99	PASS	.
chr1	200	.	A	A[chr2:500[	99	PASS	.
chr1	300	.	A	[chr2:500[A	99	PASS	.
chr1	400	.	A	A]chr2:500]	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(records, Has.Count.EqualTo(4));
        Assert.Multiple(() =>
        {
            Assert.That(VcfParser.ClassifyVariant(records[0]), Is.EqualTo(VcfParser.VariantType.Symbolic), "]p]t form");
            Assert.That(VcfParser.ClassifyVariant(records[1]), Is.EqualTo(VcfParser.VariantType.Symbolic), "t[p[ form");
            Assert.That(VcfParser.ClassifyVariant(records[2]), Is.EqualTo(VcfParser.VariantType.Symbolic), "[p[t form");
            Assert.That(VcfParser.ClassifyVariant(records[3]), Is.EqualTo(VcfParser.VariantType.Symbolic), "t]p] form");
        });
    }

    #endregion

    #region Filtering Tests

    [Test]
    public void FilterByChrom_ReturnsMatchingChromosome()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var chr1 = VcfParser.FilterByChrom(records, "chr1").ToList();

        Assert.That(chr1, Has.Count.EqualTo(2));
        Assert.That(chr1.All(r => r.Chrom == "chr1"), Is.True);
    }

    [Test]
    public void FilterByRegion_ReturnsVariantsInRegion()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var inRegion = VcfParser.FilterByRegion(records, "chr1", 50, 150).ToList();

        Assert.That(inRegion, Has.Count.EqualTo(1));
        Assert.That(inRegion[0].Pos, Is.EqualTo(100));
    }

    [Test]
    public void FilterByQuality_FiltersLowQuality()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var highQual = VcfParser.FilterByQuality(records, minQuality: 60).ToList();

        Assert.That(highQual, Has.Count.EqualTo(2));
        Assert.That(highQual.All(r => r.Qual >= 60), Is.True);
    }

    [Test]
    public void FilterPassing_ReturnsOnlyPassing()
    {
        var records = VcfParser.Parse(VcfWithFilters).ToList();
        var passing = VcfParser.FilterPassing(records).ToList();

        Assert.That(passing, Has.Count.EqualTo(1));
        Assert.That(passing[0].Filter[0], Is.EqualTo("PASS").IgnoreCase);
    }

    [Test]
    public void FilterSNPs_ReturnsOnlySNPs()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var snps = VcfParser.FilterSNPs(records).ToList();

        Assert.That(snps, Has.Count.EqualTo(1));
        Assert.That(VcfParser.IsSNP(snps[0]), Is.True);
    }

    [Test]
    public void FilterIndels_ReturnsOnlyIndels()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var indels = VcfParser.FilterIndels(records).ToList();

        Assert.That(indels, Has.Count.EqualTo(2));
        Assert.That(indels.All(r => VcfParser.IsIndel(r)), Is.True);
    }

    [Test]
    public void FilterByInfo_FiltersCorrectly()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var filtered = VcfParser.FilterByInfo(records, "DP", v => int.Parse(v) >= 40).ToList();

        Assert.That(filtered, Has.Count.EqualTo(2));
        Assert.That(filtered.All(r => int.Parse(r.Info["DP"]) >= 40), Is.True);
    }

    #endregion

    #region Genotype Analysis Tests

    [Test]
    public void GetGenotype_ReturnsGenotype()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var gt = VcfParser.GetGenotype(records[0], 0);

        Assert.That(gt, Is.EqualTo("0/1"));
    }

    [Test]
    public void IsHomRef_ForHomRef_ReturnsTrue()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        // Sample1 at position 200 is 0/0
        var record = records[1];

        Assert.That(VcfParser.IsHomRef(record, 0), Is.True);
    }

    [Test]
    public void IsHomAlt_ForHomAlt_ReturnsTrue()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        // Sample2 at position 100 is 1/1
        var record = records[0];

        Assert.That(VcfParser.IsHomAlt(record, 1), Is.True);
    }

    [Test]
    public void IsHet_ForHet_ReturnsTrue()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        // Sample1 at position 100 is 0/1
        var record = records[0];

        Assert.That(VcfParser.IsHet(record, 0), Is.True);
    }

    [Test]
    public void GetReadDepth_ReturnsDepth()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var dp = VcfParser.GetReadDepth(records[0], 0);

        Assert.That(dp, Is.EqualTo(25));
    }

    [Test]
    public void GetAlleleDepth_ReturnsDepths()
    {
        // Evidence: VCF 4.3 spec - AD field contains allele depths as comma-separated integers
        // Test with a VCF that has AD field
        const string vcfWithAd = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=""Allelic depths"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	.	A	G	99	PASS	.	GT:AD	0/1:15,10";

        var records = VcfParser.Parse(vcfWithAd).ToList();
        var ad = VcfParser.GetAlleleDepth(records[0], 0);

        Assert.That(ad, Is.Not.Null, "AD field should be parsed");
        Assert.That(ad, Has.Length.EqualTo(2), "Should have 2 allele depths (REF and ALT)");
        Assert.That(ad![0], Is.EqualTo(15), "REF depth should be 15");
        Assert.That(ad[1], Is.EqualTo(10), "ALT depth should be 10");
    }

    [Test]
    public void IsHomRef_PhasedGenotype_ReturnsTrue()
    {
        // Test phased genotype notation (| instead of /)
        const string vcf = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	.	A	G	99	PASS	.	GT	0|0";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(VcfParser.IsHomRef(records[0], 0), Is.True);
    }

    [Test]
    public void IsHomAlt_PhasedGenotype_ReturnsTrue()
    {
        // Test phased genotype notation for homozygous alternate
        const string vcf = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	.	A	G	99	PASS	.	GT	1|1";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(VcfParser.IsHomAlt(records[0], 0), Is.True);
    }

    [Test]
    public void IsHet_PhasedGenotype_ReturnsTrue()
    {
        // Test phased heterozygous genotype
        const string vcf = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	.	A	G	99	PASS	.	GT	0|1";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(VcfParser.IsHet(records[0], 0), Is.True);
    }

    [Test]
    public void IsHomAlt_MultiAllelic_DetectsCorrectly()
    {
        // Test homozygous for second alternate allele (2/2)
        const string vcf = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	.	A	G,T	99	PASS	.	GT	2/2";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(VcfParser.IsHomAlt(records[0], 0), Is.True);
    }

    [Test]
    public void IsHet_MultiAllelicBothAlternate_ReturnsTrue()
    {
        // Test heterozygous with both alleles being alternates (1/2)
        var records = VcfParser.Parse(SimpleVcf).ToList();
        // Third record has multi-allelic site with 1/2 genotype
        var multiAllelicRecord = records[2];

        Assert.That(VcfParser.IsHet(multiAllelicRecord, 0), Is.True);
    }

    [Test]
    public void GetGenotype_MissingSample_ReturnsNull()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var gt = VcfParser.GetGenotype(records[0], 99); // Non-existent sample index

        Assert.That(gt, Is.Null);
    }

    [Test]
    public void IsHomRef_NoSamples_ReturnsFalse()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList(); // VCF without samples

        Assert.That(VcfParser.IsHomRef(records[0], 0), Is.False);
    }

    #endregion

    #region Statistics Tests

    [Test]
    public void CalculateStatistics_ReturnsCorrectCounts()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        var stats = VcfParser.CalculateStatistics(records);

        Assert.That(stats.TotalVariants, Is.EqualTo(3));
        Assert.That(stats.SnpCount, Is.EqualTo(1));
        Assert.That(stats.IndelCount, Is.EqualTo(2));
    }

    [Test]
    public void CalculateStatistics_PassingCount_Correct()
    {
        var records = VcfParser.Parse(VcfWithFilters).ToList();
        var stats = VcfParser.CalculateStatistics(records);

        Assert.That(stats.PassingCount, Is.EqualTo(1));
    }

    [Test]
    public void CalculateStatistics_ChromosomeCounts_Correct()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var stats = VcfParser.CalculateStatistics(records);

        Assert.That(stats.ChromosomeCounts["chr1"], Is.EqualTo(2));
        Assert.That(stats.ChromosomeCounts["chr2"], Is.EqualTo(1));
    }

    [Test]
    public void CalculateTiTvRatio_ReturnsRatio()
    {
        // Per Danecek 2011: transitions = purine↔purine (A↔G) or pyrimidine↔pyrimidine (C↔T)
        // Transversions = purine↔pyrimidine (A↔C, A↔T, G↔C, G↔T)
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.
chr1	200	.	C	T	99	PASS	.
chr1	300	.	A	T	99	PASS	.
chr1	400	.	G	C	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();
        var titv = VcfParser.CalculateTiTvRatio(records);

        // 2 transitions (A>G, C>T) / 2 transversions (A>T, G>C) = 1.0
        Assert.That(titv, Is.EqualTo(1.0).Within(0.01));
    }

    [Test]
    public void CalculateTiTvRatio_MultiAllelic_CountsAllSnpAlts()
    {
        // Per VCF spec: ALT is "comma separated list of alternate non-reference alleles" (Danecek 2011)
        // Ti/Tv should iterate all ALT alleles, not just the first
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G,T	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();
        var titv = VcfParser.CalculateTiTvRatio(records);

        // A→G = transition, A→T = transversion → ratio = 1/1 = 1.0
        Assert.That(titv, Is.EqualTo(1.0).Within(0.01));
    }

    #endregion

    #region Info Field Helpers Tests

    [Test]
    public void GetInfoValue_ReturnsValue()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var dp = VcfParser.GetInfoValue(records[0], "DP");

        Assert.That(dp, Is.EqualTo("50"));
    }

    [Test]
    public void GetInfoValue_NonexistentKey_ReturnsNull()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var value = VcfParser.GetInfoValue(records[0], "NONEXISTENT");

        Assert.That(value, Is.Null);
    }

    [Test]
    public void GetInfoInt_ReturnsInteger()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        var dp = VcfParser.GetInfoInt(records[0], "DP");

        Assert.That(dp, Is.EqualTo(50));
    }

    [Test]
    public void GetInfoDouble_ReturnsDouble()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	AF=0.5";

        var records = VcfParser.Parse(vcf).ToList();
        var af = VcfParser.GetInfoDouble(records[0], "AF");

        Assert.That(af, Is.EqualTo(0.5).Within(0.001));
    }

    [Test]
    public void HasInfoFlag_ForExistingFlag_ReturnsTrue()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	DB";

        var records = VcfParser.Parse(vcf).ToList();
        Assert.That(VcfParser.HasInfoFlag(records[0], "DB"), Is.True);
    }

    #endregion

    #region Writing Tests

    [Test]
    public void WriteToStream_ProducesValidVcf()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        using var writer = new StringWriter();

        VcfParser.WriteToStream(writer, records);
        var lines = writer.ToString().Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(l => l.TrimEnd('\r')).ToArray();

        Assert.That(lines[0], Is.EqualTo("##fileformat=VCFv4.3"));
        Assert.That(lines[1], Is.EqualTo("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"));
        Assert.That(lines[2], Is.EqualTo("chr1\t100\t.\tA\tAT\t99\tPASS\t."));
        Assert.That(lines[3], Is.EqualTo("chr1\t200\t.\tATG\tA\t99\tPASS\t."));
        Assert.That(lines[4], Is.EqualTo("chr1\t300\t.\tA\tG\t99\tPASS\t."));
    }

    [Test]
    public void WriteAndRead_Roundtrip_PreservesData()
    {
        var original = VcfParser.Parse(VcfWithIndels).ToList();
        using var writer = new StringWriter();

        VcfParser.WriteToStream(writer, original);
        var output = writer.ToString();

        var parsed = VcfParser.Parse(output).ToList();

        Assert.That(parsed.Count, Is.EqualTo(original.Count));
        for (int i = 0; i < original.Count; i++)
        {
            Assert.That(parsed[i].Chrom, Is.EqualTo(original[i].Chrom), $"Record {i} Chrom");
            Assert.That(parsed[i].Pos, Is.EqualTo(original[i].Pos), $"Record {i} Pos");
            Assert.That(parsed[i].Ref, Is.EqualTo(original[i].Ref), $"Record {i} Ref");
            Assert.That(parsed[i].Alt, Is.EqualTo(original[i].Alt), $"Record {i} Alt");
            Assert.That(parsed[i].Filter, Is.EqualTo(original[i].Filter), $"Record {i} Filter");
        }
    }

    #endregion

    #region Edge Cases

    [Test]
    public void Parse_MissingQuality_QualIsNull()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	.	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();
        Assert.That(records[0].Qual, Is.Null);
    }

    [Test]
    public void Parse_MissingId_IdIsDot()
    {
        var records = VcfParser.Parse(VcfWithIndels).ToList();
        Assert.That(records[0].Id, Is.EqualTo("."));
    }

    [Test]
    public void Parse_EmptyFilter_FilterIsEmpty()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	.	.";

        var records = VcfParser.Parse(vcf).ToList();
        Assert.That(records[0].Filter, Is.Empty);
    }

    [Test]
    public void Parse_MultipleFilters_AllParsed()
    {
        var records = VcfParser.Parse(VcfWithFilters).ToList();
        var multiFilter = records.First(r => r.Filter.Length > 1);

        Assert.That(multiFilter.Filter, Is.EqualTo(new[] { "LowQual", "LowCov" }));
    }

    [Test]
    public void Parse_MalformedLine_Skips()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	abc	.	A	G	99	PASS	.
chr1	100	.	A	G	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();
        Assert.That(records, Has.Count.EqualTo(1));
    }

    #endregion

    #region File I/O Tests

    [Test]
    public void ParseFile_NonexistentFile_Throws()
    {
        // B20 F75: a missing file is an error (Biopython / pysam raise), not an empty result.
        Assert.Throws<FileNotFoundException>(() => VcfParser.ParseFile("nonexistent.vcf").ToList());
    }

    [Test]
    public void ParseFile_ValidFile_ParsesRecords()
    {
        var tempFile = Path.GetTempFileName();
        try
        {
            File.WriteAllText(tempFile, SimpleVcf);
            var records = VcfParser.ParseFile(tempFile).ToList();

            Assert.That(records, Has.Count.EqualTo(3));
        }
        finally
        {
            File.Delete(tempFile);
        }
    }

    [Test]
    public void ParseFileWithHeader_ValidFile_ReturnsHeaderAndRecords()
    {
        var tempFile = Path.GetTempFileName();
        try
        {
            File.WriteAllText(tempFile, SimpleVcf);
            var (header, records) = VcfParser.ParseFileWithHeader(tempFile);

            Assert.That(header.FileFormat, Is.EqualTo("VCFv4.3"));
            Assert.That(records.Count(), Is.EqualTo(3));
        }
        finally
        {
            File.Delete(tempFile);
        }
    }

    #endregion

    #region Reference Data Validation Tests - 1000 Genomes Project & ClinVar

    /// <summary>
    /// Validates VCF parsing against 1000 Genomes Project format.
    /// Source: 1000 Genomes Project Phase 3 (https://www.internationalgenome.org/)
    /// 
    /// This test uses the format and structure from 1000 Genomes VCF files,
    /// with rs IDs that are real dbSNP identifiers.
    /// </summary>
    [Test]
    public void Parse_1000GenomesFormat_CommonSNPs_ParsedCorrectly()
    {
        // Real SNP rs IDs from 1000 Genomes Phase 3 data
        // rs1805007: MC1R gene, associated with red hair
        // rs12913832: HERC2/OCA2, associated with blue eyes
        // rs7412, rs429358: APOE variants
        const string genomes1000Vcf = @"##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=""Allele Frequency"">
##INFO=<ID=AC,Number=A,Type=Integer,Description=""Allele Count"">
##INFO=<ID=AN,Number=1,Type=Integer,Description=""Total Alleles"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
16	89919709	rs1805007	C	T	100	PASS	AF=0.0133;AC=67;AN=5008
15	28365618	rs12913832	A	G	100	PASS	AF=0.218;AC=1093;AN=5008
19	45411941	rs429358	T	C	100	PASS	AF=0.153;AC=767;AN=5008
19	45412079	rs7412	C	T	100	PASS	AF=0.077;AC=386;AN=5008";

        var records = VcfParser.Parse(genomes1000Vcf).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(4), "Should parse 4 variants");

            // rs1805007 - MC1R variant (red hair)
            var mc1r = records.First(r => r.Id == "rs1805007");
            Assert.That(mc1r.Chrom, Is.EqualTo("16"), "MC1R is on chr16");
            Assert.That(mc1r.Pos, Is.EqualTo(89919709), "MC1R position in GRCh37");
            Assert.That(mc1r.Ref, Is.EqualTo("C"));
            Assert.That(mc1r.Alt[0], Is.EqualTo("T"));

            // rs12913832 - Blue eyes variant
            var eyes = records.First(r => r.Id == "rs12913832");
            Assert.That(eyes.Chrom, Is.EqualTo("15"), "HERC2 is on chr15");
            Assert.That(eyes.Ref, Is.EqualTo("A"));
            Assert.That(eyes.Alt[0], Is.EqualTo("G"));

            // APOE variants - rs429358 and rs7412 define APOE alleles
            var apoe1 = records.First(r => r.Id == "rs429358");
            var apoe2 = records.First(r => r.Id == "rs7412");
            Assert.That(apoe1.Chrom, Is.EqualTo("19"), "APOE is on chr19");
            Assert.That(apoe2.Chrom, Is.EqualTo("19"));
            Assert.That(apoe2.Pos - apoe1.Pos, Is.EqualTo(138),
                "rs7412 is 138 bp downstream of rs429358");
        });
    }

    /// <summary>
    /// Validates VCF parsing with ClinVar pathogenic variant format.
    /// Source: ClinVar database (https://www.ncbi.nlm.nih.gov/clinvar/)
    /// 
    /// Tests use real ClinVar variant IDs and structures.
    /// </summary>
    [Test]
    public void Parse_ClinVarFormat_PathogenicVariants_ParsedCorrectly()
    {
        // Real ClinVar pathogenic variants (simplified format)
        // BRCA1: c.5266dupC (5382insC) - founder mutation
        // CFTR: F508del - most common CF mutation
        const string clinvarVcf = @"##fileformat=VCFv4.3
##INFO=<ID=CLNSIG,Number=.,Type=String,Description=""Clinical significance"">
##INFO=<ID=CLNDN,Number=.,Type=String,Description=""Disease name"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
17	43057051	rs80357906	G	GA	.	.	CLNSIG=Pathogenic;CLNDN=Breast-ovarian_cancer
7	117559590	rs113993960	ATCT	A	.	.	CLNSIG=Pathogenic;CLNDN=Cystic_fibrosis";

        var records = VcfParser.Parse(clinvarVcf).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(2));

            // BRCA1 5382insC - insertion
            var brca1 = records.First(r => r.Id == "rs80357906");
            Assert.That(brca1.Chrom, Is.EqualTo("17"), "BRCA1 is on chr17");
            Assert.That(brca1.Ref, Is.EqualTo("G"));
            Assert.That(brca1.Alt[0], Is.EqualTo("GA"), "Insertion of A");
            Assert.That(VcfParser.ClassifyVariant(brca1), Is.EqualTo(VcfParser.VariantType.Insertion));
            Assert.That(VcfParser.GetVariantLength(brca1), Is.EqualTo(1), "1 bp insertion");

            // CFTR F508del - deletion of 3 bp (TCT = Phe codon)
            var cftr = records.First(r => r.Id == "rs113993960");
            Assert.That(cftr.Chrom, Is.EqualTo("7"), "CFTR is on chr7");
            Assert.That(cftr.Ref, Is.EqualTo("ATCT"));
            Assert.That(cftr.Alt[0], Is.EqualTo("A"), "Deletion of TCT");
            Assert.That(VcfParser.ClassifyVariant(cftr), Is.EqualTo(VcfParser.VariantType.Deletion));
            Assert.That(VcfParser.GetVariantLength(cftr), Is.EqualTo(3), "3 bp deletion (F508del)");
        });
    }

    /// <summary>
    /// Validates multi-allelic variant parsing from 1000 Genomes.
    /// Source: 1000 Genomes Project VCF specification
    /// </summary>
    [Test]
    public void Parse_1000GenomesMultiAllelic_ParsedCorrectly()
    {
        // Multi-allelic site example (common in 1000 Genomes)
        const string multiAllelicVcf = @"##fileformat=VCFv4.2
##INFO=<ID=AF,Number=A,Type=Float,Description=""Allele Frequency"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	10177	rs367896724	A	AC,AT	100	PASS	AF=0.425,0.003";

        var records = VcfParser.Parse(multiAllelicVcf).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1));
            var variant = records[0];

            Assert.That(variant.Alt, Has.Length.EqualTo(2), "Two alternate alleles");
            Assert.That(variant.Alt[0], Is.EqualTo("AC"), "First alt: insertion of C");
            Assert.That(variant.Alt[1], Is.EqualTo("AT"), "Second alt: insertion of T");

            // Both are insertions
            Assert.That(VcfParser.ClassifyVariant(variant), Is.EqualTo(VcfParser.VariantType.Insertion));
        });
    }

    /// <summary>
    /// Validates VCF 4.3 specification compliance.
    /// Source: SAMtools hts-specs VCF v4.3 specification
    /// https://samtools.github.io/hts-specs/VCFv4.3.pdf
    /// 
    /// Key specifications tested:
    /// - POS is 1-based
    /// - REF and ALT alleles use IUPAC nucleotide codes
    /// - Missing values represented by "."
    /// </summary>
    [Test]
    public void Parse_VcfSpecification_1BasedCoordinates()
    {
        // VCF uses 1-based coordinates (unlike BED which is 0-based)
        // Source: VCF 4.3 specification, Section 1.4.1
        const string vcfOneBased = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	1	.	A	G	.	.	.";

        var records = VcfParser.Parse(vcfOneBased).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records[0].Pos, Is.EqualTo(1),
                "VCF POS=1 means the first base of the chromosome (1-based)");
            Assert.That(records[0].Id, Is.EqualTo("."), "Missing ID represented as '.'");
        });
    }

    /// <summary>
    /// Validates structural variant notation from VCF 4.3 specification.
    /// Source: VCF 4.3 specification, Section 5
    /// </summary>
    [Test]
    public void Parse_VcfSpecification_StructuralVariants()
    {
        // Structural variant notation per VCF 4.3 spec
        const string svVcf = @"##fileformat=VCFv4.3
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=""Type of structural variant"">
##INFO=<ID=END,Number=1,Type=Integer,Description=""End position"">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=""Difference in length"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
1	1000	.	N	<DEL>	.	.	SVTYPE=DEL;END=2000;SVLEN=-1000
1	3000	.	N	<DUP>	.	.	SVTYPE=DUP;END=4000;SVLEN=1000
1	5000	.	N	<INV>	.	.	SVTYPE=INV;END=6000";

        var records = VcfParser.Parse(svVcf).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(3));

            // All should be classified as Symbolic variants
            Assert.That(VcfParser.ClassifyVariant(records[0]), Is.EqualTo(VcfParser.VariantType.Symbolic));
            Assert.That(VcfParser.ClassifyVariant(records[1]), Is.EqualTo(VcfParser.VariantType.Symbolic));
            Assert.That(VcfParser.ClassifyVariant(records[2]), Is.EqualTo(VcfParser.VariantType.Symbolic));

            // Verify ALT notation
            Assert.That(records[0].Alt[0], Is.EqualTo("<DEL>"), "Deletion SV");
            Assert.That(records[1].Alt[0], Is.EqualTo("<DUP>"), "Duplication SV");
            Assert.That(records[2].Alt[0], Is.EqualTo("<INV>"), "Inversion SV");
        });
    }

    #endregion

    #region Mutation-Killing Tests — GetAlleleDepth/GetReadDepth Guard Clauses

    /// <summary>
    /// Kills survived ||→&amp;&amp; mutation on VcfParser.GetAlleleDepth line 568:
    /// <c>if (record.Samples == null || sampleIndex &gt;= record.Samples.Count)</c>
    /// With null Samples: || short-circuits to return null.
    /// With &amp;&amp;: evaluates record.Samples.Count → NullReferenceException.
    /// </summary>
    [Test]
    public void GetAlleleDepth_NullSamples_ReturnsNull()
    {
        // VCF without FORMAT/sample columns → Samples is null
        const string vcfNoSamples = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.";

        var records = VcfParser.Parse(vcfNoSamples).ToList();
        var result = VcfParser.GetAlleleDepth(records[0], 0);

        Assert.That(result, Is.Null,
            "Null Samples should return null without exception (kills ||→&& mutation)");
    }

    /// <summary>
    /// Kills survived &gt;=→&gt; boundary mutation on sampleIndex check.
    /// With sampleIndex == Samples.Count: &gt;= returns true (null).
    /// With &gt; mutation: returns false → IndexOutOfRangeException.
    /// </summary>
    [Test]
    public void GetAlleleDepth_SampleIndexEqualToCount_ReturnsNull()
    {
        // VCF with 1 sample → Samples.Count = 1 → index 1 is out of bounds
        const string vcfOneSample = @"##fileformat=VCFv4.3
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=""Allelic depths"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1
chr1	100	.	A	G	99	PASS	.	AD	15,10";

        var records = VcfParser.Parse(vcfOneSample).ToList();

        // sampleIndex == Samples.Count (1 == 1)
        var result = VcfParser.GetAlleleDepth(records[0], 1);

        Assert.That(result, Is.Null,
            "sampleIndex == Count should return null (kills >=→> boundary mutation)");
    }

    /// <summary>
    /// Same ||→&amp;&amp; mutation kill for GetReadDepth (parallel guard at line 585).
    /// </summary>
    [Test]
    public void GetReadDepth_NullSamples_ReturnsNull()
    {
        const string vcfNoSamples = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.";

        var records = VcfParser.Parse(vcfNoSamples).ToList();
        var result = VcfParser.GetReadDepth(records[0], 0);

        Assert.That(result, Is.Null,
            "Null Samples should return null without exception");
    }

    /// <summary>
    /// Boundary test for GetReadDepth: sampleIndex == Samples.Count.
    /// </summary>
    [Test]
    public void GetReadDepth_SampleIndexEqualToCount_ReturnsNull()
    {
        var records = VcfParser.Parse(SimpleVcf).ToList();
        // SimpleVcf has 2 samples → index 2 == Count
        var result = VcfParser.GetReadDepth(records[0], 2);

        Assert.That(result, Is.Null,
            "sampleIndex == Count should return null (kills >=→> mutation)");
    }

    #endregion

    #region VCF Spec Compliance Tests

    /// <summary>
    /// Per VCF 4.3 spec: "." in genotype = missing allele.
    /// Missing alleles should not determine zygosity.
    /// Source: Wikipedia VCF — Genotype Notation: ". indicates missing data"
    /// Source: Danecek 2011 — "Missing values are represented with a dot."
    /// </summary>
    [Test]
    public void IsHet_MissingAllele_ReturnsFalse()
    {
        const string vcf = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample1	Sample2	Sample3
chr1	100	.	A	G	99	PASS	.	GT	0/.	./.	.";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(VcfParser.IsHet(records[0], 0), Is.False,
                "0/. has missing allele — cannot determine zygosity");
            Assert.That(VcfParser.IsHet(records[0], 1), Is.False,
                "./. both alleles missing — cannot determine zygosity");
            Assert.That(VcfParser.IsHet(records[0], 2), Is.False,
                ". haploid missing — cannot determine zygosity");
        });
    }

    /// <summary>
    /// Per VCF 4.3 spec: FILTER "." means "no filtering has been applied"
    /// (not the same as PASS, which means "passed all filters").
    /// Source: GATK docs — "If the FILTER value is '.', then no filtering
    /// has been applied to the records."
    /// Source: Wikipedia — FILTER: "PASS if passed all filters"
    /// </summary>
    [Test]
    public void FilterPassing_ExcludesUnfilteredDotRecords()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.
chr1	200	.	C	T	50	.	.
chr1	300	.	G	A	80	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();
        var passing = VcfParser.FilterPassing(records).ToList();

        Assert.That(passing, Has.Count.EqualTo(2), "Only PASS records, not '.' (unfiltered)");
        Assert.That(passing.All(r => r.Filter.Length == 1 && r.Filter[0] == "PASS"), Is.True);
    }

    /// <summary>
    /// Per VCF 4.3 spec: "*" represents "allele missing due to upstream deletion"
    /// (spanning/overlapping deletion placeholder). Should be classified as Symbolic.
    /// Source: VCF 4.3 specification, Section 5.4
    /// </summary>
    [Test]
    public void ClassifyVariant_SpanningDeletionStar_ReturnsSymbolic()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	*	99	PASS	.";

        var records = VcfParser.Parse(vcf).ToList();

        Assert.That(records, Has.Count.EqualTo(1));
        Assert.That(VcfParser.ClassifyVariant(records[0]), Is.EqualTo(VcfParser.VariantType.Symbolic),
            "* (spanning deletion) should be Symbolic per VCF 4.3 spec");
    }

    /// <summary>
    /// Per VCF spec: PassingCount in statistics should only count PASS records,
    /// not "." (unfiltered) records.
    /// </summary>
    [Test]
    public void CalculateStatistics_PassingCount_ExcludesUnfiltered()
    {
        const string vcf = @"##fileformat=VCFv4.3
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	100	.	A	G	99	PASS	.
chr1	200	.	C	T	50	.	.
chr1	300	.	G	A	80	LowQual	.";

        var records = VcfParser.Parse(vcf).ToList();
        var stats = VcfParser.CalculateStatistics(records);

        Assert.That(stats.PassingCount, Is.EqualTo(1),
            "Only PASS counts as passing; '.' = unfiltered, 'LowQual' = failed");
    }

    #endregion

    #region Could Tests

    [Test]
    public void Parse_LargeFile_PerformsEfficiently()
    {
        var sb = new System.Text.StringBuilder();
        sb.AppendLine("##fileformat=VCFv4.3");
        sb.AppendLine("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        for (int i = 1; i <= 10_000; i++)
            sb.AppendLine($"chr1\t{i}\t.\tA\tG\t99\tPASS\t.");

        var records = VcfParser.Parse(sb.ToString()).ToList();

        Assert.That(records, Has.Count.EqualTo(10_000));
    }

    [Test]
    public void CalculateAlleleFrequency_ReturnsFrequency()
    {
        // 3 diploid samples: 0/1 + 1/1 + 0/0 → 3 alt alleles out of 6 total → 0.5
        const string vcf = @"##fileformat=VCFv4.3
##FORMAT=<ID=GT,Number=1,Type=String,Description=""Genotype"">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
chr1	100	.	A	G	99	PASS	.	GT	0/1	1/1	0/0";

        var records = VcfParser.Parse(vcf).ToList();
        var af = VcfParser.CalculateAlleleFrequency(records);

        // (0+1 + 1+1 + 0+0) = 3 alt / 6 total = 0.5
        Assert.That(af, Is.EqualTo(0.5).Within(0.001));
    }

    #endregion

    #region Writer: no byte-order mark

    [Test]
    public void WriteToFile_NoByteOrderMark_FirstBytesAreFileformat()
    {
        // Oracle: pysam 0.24.1 (htslib) raises "is it VCF/BCF format?" on a BOM-prefixed file and reads the same file without BOM.
        var (_, records) = VcfParser.ParseWithHeader(SimpleVcf);
        string path = Path.Combine(Path.GetTempPath(), $"vcf-nobom-{Guid.NewGuid():N}.vcf");
        try
        {
            VcfParser.WriteToFile(path, records);
            var bytes = File.ReadAllBytes(path);
            Assert.That(bytes.Take(3), Is.Not.EqualTo(new byte[] { 0xEF, 0xBB, 0xBF }));
            Assert.That(System.Text.Encoding.ASCII.GetString(bytes, 0, 13), Is.EqualTo("##fileformat="));
        }
        finally { File.Delete(path); }
    }

    #endregion
}
