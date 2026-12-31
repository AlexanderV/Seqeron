using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// B15 audit R3-A3.5 (F135) / R3-A3.9 (F137-F140): MCP binding of macs3 callvar (--fermi off|auto|on). The algorithm is locked against macs3 3.1.0 in <c>EpigeneticsAnalyzer_CallVariants_Tests</c>;
/// here a 30-read library with one allele-biased SNV (24 C, 6 A reference reads, control all reference) is checked against the row macs3 3.1.0 wrote for it
/// (<c>macs3 callvar -b peak.bed -t t.bam -c c.bam --fermi off</c>), and the binding for delegation, MD computation from references and argument errors.
/// </summary>
[TestFixture]
public class CallVariantsInPeaksToolTests
{
    private const string Reference = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGG";

    private const string ExpectedRow =
        "chr1\t41\t.\tA\tC\t797\t.\tM=heter_AS;MT=SNV;DPT=30;DPC=30;DP1T=24C;DP2T=6A;DP1C=0C;DP2C=30A;SB=24,6,0,0;DBIC=356.85;BICHOMOMAJOR=663.15;BICHOMOMINOR=442.10;BICHETERNOAS=88.20;BICHETERAS=85.26;AR=0.80\tGT:DP:GQ:PL\t0/1:60:797:797,0,1277";

    private static string Sam(string prefix, bool mutate)
    {
        var alt = new Dictionary<char, char> { ['A'] = 'C', ['C'] = 'G', ['G'] = 'T', ['T'] = 'A' };
        var lines = new List<string> { "@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:80" };
        for (int i = 0, s = 11; s < 41; i++, s++)
        {
            var seq = Reference.Substring(s, 30).ToCharArray();
            if (mutate && i % 5 != 0)
                seq[40 - s] = alt[seq[40 - s]];
            lines.Add($"{prefix}{i}\t0\tchr1\t{s + 1}\t60\t30M\t*\t0\t0\t{new string(seq)}\t{new string('I', 30)}");
        }

        return string.Join('\n', lines) + "\n";
    }

    private static readonly ReferenceSequenceDto[] References = [new("chr1", Reference)];

    [Test]
    public void CallVariantsInPeaks_FromReferences_MatchesMacs3Row()
    {
        var result = AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), Sam("c", false), References, fileDate: "20261226");
        Assert.Multiple(() =>
        {
            Assert.That(result.Variants, Has.Count.EqualTo(1));
            var v = result.Variants[0];
            Assert.That((v.Chromosome, v.Position, v.ReferenceAllele, v.AlternateAllele, v.Quality, v.Model, v.MutationType, v.Genotype, v.Depth),
                Is.EqualTo(("chr1", 40, "A", "C", 797, "heter_AS", "SNV", "0/1", 60)));
            Assert.That((v.Top1Allele, v.Top1Treatment, v.Top2Allele, v.Top2Treatment, v.Top2Control), Is.EqualTo(("C", 24, "A", 6, 30)));
            Assert.That((v.PhredLikelihood00, v.PhredLikelihood01, v.PhredLikelihood11), Is.EqualTo((797, 0, 1277)));
            Assert.That(v.AlleleRatio, Is.EqualTo(0.80).Within(1e-6));
            Assert.That(result.Vcf, Does.Contain("##source=MACS_V3.1.0"));
            Assert.That(result.Vcf, Does.Contain("##fileDate=20261226"));
            Assert.That(result.Vcf, Does.Contain("##contig=<ID=chr1,length=80,assembly=NA>"));
            Assert.That(result.Vcf.TrimEnd('\n').Split('\n')[^1], Is.EqualTo(ExpectedRow));
        });
    }

    [Test]
    public void CallVariantsInPeaks_Fermi_MatchesMacs3_OnTheSameLibrary()
    {
        // macs3 3.1.0 on the same alignments: --fermi off and --fermi auto write ExpectedRow (no indel, allele ratio 0.80 < 0.85 is not reference-biased);
        // --fermi on --fermi-overlap 20 / 25 write it from the assembled unitigs; --fermi on with the default overlap 30 finds no unitig in 30 bp reads and fails with a TypeError
        string peak = "chr1\t5\t75\n";
        foreach (var (mode, overlap) in new[] { ("off", 30), ("auto", 30), ("on", 20), ("on", 25) })
        {
            var result = AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, fermi: mode, fermiOverlap: overlap, includeVcfHeader: false);
            Assert.That(result.Vcf, Is.EqualTo(ExpectedRow + "\n"), mode + overlap);
        }

        Assert.Throws<InvalidOperationException>(() => AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, fermi: "on"));
    }

    [Test]
    public void CallVariantsInPeaks_WithoutHeader_IsTheRowOnly_AndOptionsApply()
    {
        string peak = "chr1\t5\t75\n";
        var rowOnly = AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, includeVcfHeader: false);
        Assert.That(rowOnly.Vcf, Is.EqualTo(ExpectedRow + "\n"));
        // -g above the genotype quality 797 drops the heterozygous call
        Assert.That(AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, minHeterozygousGenotypeQuality: 797.9).Variants, Has.Count.EqualTo(1),
            "-g is truncated to an integer: 797.9 -> 797");
        Assert.That(AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, minHeterozygousGenotypeQuality: 798).Variants, Is.Empty);
        // macs3 3.1.0 on the same alignments: --max-ar 0.7 gives quality 37 for the call, -Q 41 (all bases are Q40) gives no call, -D 0 keeps nothing
        Assert.That(AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, maxAlleleRatio: 0.7).Variants.Single().Quality, Is.EqualTo(37));
        Assert.That(AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, minBaseQuality: 41).Variants, Is.Empty);
        Assert.That(AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), Sam("c", false), References, maxDuplicates: 0).Variants, Is.Empty);
        // without control the control columns are empty
        var noControl = AnnotationTools.CallVariantsInPeaks(peak, Sam("t", true), null, References);
        Assert.That(noControl.Variants.Select(v => v.DepthControl), Is.All.EqualTo(0));
    }

    [Test]
    public void CallVariantsInPeaks_ReadsWithoutMdTags_SkipThePeak()
    {
        // macs3 swallows the exception of a read without an MD tag and calls nothing for that peak
        var result = AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), Sam("c", false));
        Assert.That(result.Variants, Is.Empty);
    }

    [Test]
    public void CallVariantsInPeaks_DocumentedExample_MatchesMacs3Row()
    {
        // 16 reads (25M, starts 6..21) of a 60 bp reference, base 25 changed G>T in all of them; macs3 3.1.0 callvar --fermi off wrote this row
        const string reference = "TTTCCTCATGCAATTCAAAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACG";
        var lines = new List<string> { "@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:60" };
        var alt = new Dictionary<char, char> { ['A'] = 'C', ['C'] = 'G', ['G'] = 'T', ['T'] = 'A' };
        for (int i = 0, s = 5; s <= 20; i++, s++)
        {
            var seq = reference.Substring(s, 25).ToCharArray();
            seq[24 - s] = alt[seq[24 - s]];
            lines.Add($"r{i}\t0\tchr1\t{s + 1}\t60\t25M\t*\t0\t0\t{new string(seq)}\t{new string('I', 25)}");
        }

        var result = AnnotationTools.CallVariantsInPeaks("chr1\t0\t55\n", string.Join('\n', lines) + "\n", null, [new("chr1", reference)], includeVcfHeader: false);
        Assert.That(result.Vcf, Is.EqualTo("chr1\t25\t.\tG\tT\t3\t.\tM=homo;MT=SNV;DPT=16;DPC=0;DP1T=16T;DP2T=0G;DP1C=0T;DP2C=0G;SB=16,0,0,0;DBIC=7.19;BICHOMOMAJOR=0.00;BICHOMOMINOR=294.73;BICHETERNOAS=24.96;BICHETERAS=7.19;AR=1.00\tGT:DP:GQ:PL\t1/1:16:3:639,3,0\n"));
        Assert.That(result.Variants.Single().Genotype, Is.EqualTo("1/1"));
    }

    [Test]
    public void CallVariantsInPeaks_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CallVariantsInPeaks(null!, Sam("t", true)));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), fermi: "maybe"));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), fermi: null!));
        Assert.Throws<FormatException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\n", Sam("t", true)));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), null, [new("chr1", Reference), new("chr1", Reference)]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), null, [new("", Reference)]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), null, [new("chrX", Reference)]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", Sam("t", true), null, References, minAlternativeAlleleCount: -1));
    }

    [Test]
    public void CallVariantsInPeaks_BinaryBamInput_GivesTheSameRowsAsSamText()
    {
        string t = Sam("t", true), c = Sam("c", false);
        var fromText = AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", t, c, References, fileDate: "20261226");
        var fromBam = AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", references: References, fileDate: "20261226",
            treatmentBamBase64: Convert.ToBase64String(Seqeron.Genomics.IO.BamWriter.FromSamText(t)),
            controlBamBase64: Convert.ToBase64String(Seqeron.Genomics.IO.BamWriter.FromSamText(c)));
        Assert.That(fromBam.Variants, Is.EqualTo(fromText.Variants));
        Assert.That(fromBam.Vcf, Is.EqualTo(fromText.Vcf));
        Assert.That(fromBam.Variants, Is.Not.Empty);

        string bam = Convert.ToBase64String(Seqeron.Genomics.IO.BamWriter.FromSamText(t));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", references: References));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", t, references: References, treatmentBamBase64: bam));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallVariantsInPeaks("chr1\t5\t75\n", references: References, treatmentBamBase64: bam, controlSam: c, controlBamBase64: bam));
    }
}
