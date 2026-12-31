// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R3-A3.5) — `macs3 callvar --fermi off` and the MD tags of `samtools calmd`.
// Oracle: TestData/Epigenetics/macs3_callvar_oracle.jsonl.gz (generator macs3_callvar_simulate.py) — the VCF rows `macs3 callvar` 3.1.0 (PyPI) wrote for simulated
// treatment / control alignments (BAM + BAI built with samtools sort / calmd; the C# input is `samtools view -h` of the same BAM) with 78 option / edge combinations,
// plus the MD:Z tags `samtools calmd` wrote for simulated reads on references with lower case, N and IUPAC letters.
// Sources: MACS3 3.1.0 Commands/callvar_cmd.py, IO/BAM.py, Signal/{ReadAlignment,RACollection,PosReadsInfo,VariantStat,PeakVariants}.py; htslib bam_md.c.

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_CallVariants_Tests
{
    private sealed record Case(string Id, string Kind, string[] Args, string? Peaks, string? Treatment, string? Control, string Status, string Vcf, string? Header,
        string? Reference, string? Sam, string? Md);

    private static readonly Lazy<(Dictionary<string, string> Files, List<Case> Cases)> Data = new(Load);

    private static (Dictionary<string, string>, List<Case>) Load()
    {
        using var stream = typeof(EpigeneticsAnalyzer_CallVariants_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_callvar_oracle.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var files = new Dictionary<string, string>();
        var cases = new List<Case>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            using var doc = JsonDocument.Parse(line);
            var root = doc.RootElement;
            if (root.TryGetProperty("file", out var file))
            {
                files[file.GetString()!] = root.GetProperty("text").GetString()!;
                continue;
            }

            string? Str(string name) => root.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;
            cases.Add(new Case(
                Str("id")!, Str("kind")!,
                root.TryGetProperty("args", out var a) ? a.EnumerateArray().Select(x => x.GetString()!).ToArray() : [],
                Str("peaks"), Str("treatment"), Str("control"), Str("status") ?? "ok", Str("vcf") ?? string.Empty, Str("header"), Str("reference"), Str("sam"), Str("md")));
        }

        return (files, cases);
    }

    private static string File(string name) => Data.Value.Files[name];

    private static IEnumerable<Case> CallvarCases(Func<string, bool> filter) =>
        Data.Value.Cases.Where(c => c.Kind == "callvar" && filter(c.Id));

    private static EpigeneticsAnalyzer.CallVariantsOptions Options(string[] args)
    {
        var o = new EpigeneticsAnalyzer.CallVariantsOptions { Fermi = EpigeneticsAnalyzer.CallVariantsFermiMode.Off };
        for (int i = 0; i < args.Length; i += 2)
        {
            string value = args[i + 1];
            double d = double.Parse(value, CultureInfo.InvariantCulture);
            o = args[i] switch
            {
                "-Q" => o with { MinBaseQuality = (int)d },
                "-D" => o with { MaxDuplicates = (int)d },
                "-g" => o with { MinHeterozygousGenotypeQuality = d },
                "-G" => o with { MinHomozygousGenotypeQuality = d },
                "--top2alleles-mratio" => o with { Top2AllelesMinRatio = d },
                "--altallele-count" => o with { MinAlternativeAlleleCount = (int)d },
                "--max-ar" => o with { MaxAlleleRatio = d },
                _ => throw new InvalidOperationException(args[i]),
            };
        }

        return o;
    }

    private static string Run(Case c)
    {
        var variants = EpigeneticsAnalyzer.CallVariantsInPeaks(
            File(c.Peaks!), File(c.Treatment!), c.Control == null ? null : File(c.Control), Options(c.Args));
        return EpigeneticsAnalyzer.FormatVariantsAsVcf(variants, includeHeader: false).TrimEnd('\n');
    }

    private static void AssertMatches(IEnumerable<Case> cases, int expectedCount)
    {
        var list = cases.ToList();
        Assert.That(list, Has.Count.EqualTo(expectedCount));
        foreach (var c in list)
        {
            if (c.Status == "error")
            {
                Assert.Throws<FormatException>(() => Run(c), c.Id);
                continue;
            }

            Assert.That(Run(c), Is.EqualTo(c.Vcf), c.Id);
        }
    }

    // ------------------------------------------------------------ binary BAM input (audit R6-A1)

    [Test]
    public void BinaryBamInput_MatchesMacs3_OnEveryOkCase()
    {
        // The oracle text of a case is `samtools view -h` of the BAM macs3 callvar read. Written back as a BAM by BamWriter (byte-equal to samtools' content) and
        // passed as bytes, the same VCF rows must come out (callvar -t x.bam -c y.bam).
        var cases = CallvarCases(_ => true).Where(c => c.Status == "ok").ToList();
        Assert.That(cases, Has.Count.GreaterThanOrEqualTo(70));
        foreach (var c in cases)
        {
            byte[] treatment = Seqeron.Genomics.IO.BamWriter.FromSamText(File(c.Treatment!));
            byte[]? control = c.Control == null ? null : Seqeron.Genomics.IO.BamWriter.FromSamText(File(c.Control));
            var variants = EpigeneticsAnalyzer.CallVariantsInPeaks(File(c.Peaks!), treatment, control, Options(c.Args));
            Assert.That(EpigeneticsAnalyzer.FormatVariantsAsVcf(variants, includeHeader: false).TrimEnd('\n'), Is.EqualTo(c.Vcf), c.Id);
        }
    }

    // ------------------------------------------------------------ datasets with the default options

    [Test]
    public void Defaults_MatchMacs3_EveryDatasetProfile()
    {
        // d01 plain, d02 odd read lengths, d03 no control, d04/d05 allele-biased with duplicates, d06 noisy, d07 soft/hard clips, d08 reads across the peak ends, d10 N operations
        var cases = CallvarCases(id => id.EndsWith("_defaults", StringComparison.Ordinal)).ToList();
        Assert.That(cases.Count(c => c.Status == "ok"), Is.EqualTo(10));
        AssertMatches(cases.Where(c => c.Status == "ok"), 10);
        Assert.That(cases.Sum(c => c.Vcf.Split('\n', StringSplitOptions.RemoveEmptyEntries).Length), Is.EqualTo(178));
    }

    [Test]
    public void Reads_WithAnNOperation_MakeMacs3FailLikeThis()
    {
        // macs3 dies with IndexError (the reference rebuilt from CIGAR + MD is shorter than the peak); the method reports a FormatException
        var c = CallvarCases(id => id == "d09_defaults").Single();
        Assert.That(c.Status, Is.EqualTo("error"));
        Assert.Throws<FormatException>(() => Run(c));
    }

    [Test]
    public void Reads_WithAnNOperation_ThatDoNotShortenThePeakReference_AreCalledLikeMacs3()
    {
        var c = CallvarCases(id => id == "d10_defaults").Single();
        Assert.That(File(c.Treatment!).Split('\n').Count(l => l.Split('\t').ElementAtOrDefault(5)?.Contains('N') == true), Is.GreaterThan(0));
        Assert.That(Run(c), Is.EqualTo(c.Vcf));
    }

    // ------------------------------------------------------------ options

    [Test]
    public void Options_MatchMacs3_BaseQualityDuplicatesQualityCutoffsRatiosCounts()
    {
        // -Q 10/30, -D 0/2/3, -g/-G (also fractional), --top2alleles-mratio, --altallele-count, --max-ar on three datasets
        AssertMatches(CallvarCases(id => id.Split('_')[0] is "d01" or "d03" or "d05" && !id.EndsWith("_defaults", StringComparison.Ordinal) && !id.Contains("gqfraction", StringComparison.Ordinal)), 39);
    }

    [Test]
    public void GenotypeQualityCutoffs_AreTruncatedToIntegers()
    {
        // -g 171.99 keeps a heterozygous call of quality 171: macs3 passes the float to a C int
        var cases = CallvarCases(id => id.Contains("gqfraction", StringComparison.Ordinal)).ToList();
        AssertMatches(cases, 3);
        Assert.That(cases.Select(c => c.Vcf).Distinct().Count(), Is.GreaterThan(1));
    }

    // ------------------------------------------------------------ edge cases

    [Test]
    public void ReadFilters_MatchMacs3_FlagsMapqPairing()
    {
        AssertMatches(CallvarCases(id => id.StartsWith("edge_flag_", StringComparison.Ordinal) || id.StartsWith("edge_mapq_", StringComparison.Ordinal)), 10);
    }

    [Test]
    public void ReadsThatCannotBeParsed_SkipTheirPeaksLikeMacs3()
    {
        // MD tag missing, SEQ '*': the exception of __fw_binary_parse is swallowed per peak by macs3; QUAL '*', lower case and IUPAC bases are fine
        var cases = CallvarCases(id => id.StartsWith("edge_md_", StringComparison.Ordinal) || id is "edge_seq_star" or "edge_qual_star" or "edge_lowercase_seq" or "edge_n_r_bases").ToList();
        AssertMatches(cases, 7);
        Assert.That(cases.Single(c => c.Id == "edge_md_missing_mid").Vcf, Is.Empty);
        Assert.That(cases.Single(c => c.Id == "edge_md_missing_last").Vcf, Is.Not.Empty);
    }

    [Test]
    public void Peaks_OnMissingChromosomesBeyondTheEndOrRepeated_MatchMacs3()
    {
        AssertMatches(CallvarCases(id => id is "edge_extra_peaks" or "edge_no_control" or "control_header_lacks_chromosome"), 3);
    }

    [Test]
    public void SeveralChromosomes_AreTheConcatenationOfTheChromosomeRuns()
    {
        // macs3 3.1.0 on a BAM block holding several chromosomes mixes reads of the neighbours in (182 rows here against 24); the oracle is the per-chromosome run
        var record = Data.Value.Cases.Single(c => c.Id == "multi_chromosome_single_block_macs3_defect");
        Assert.That(record.Kind, Is.EqualTo("record"));
        AssertMatches(CallvarCases(id => id == "multi_chromosome"), 1);
    }

    // ------------------------------------------------------------ MD tags and reference input

    [Test]
    public void AddMdTags_MatchSamtoolsCalmd_ClipsDeletionsSkipsLowerCaseNAndIupacReference()
    {
        var cases = Data.Value.Cases.Where(c => c.Kind == "md").ToList();
        Assert.That(cases, Has.Count.EqualTo(3));
        foreach (var c in cases)
        {
            var reference = ParseFasta(File(c.Reference!));
            var lines = EpigeneticsAnalyzer.AddMdTags(File(c.Sam!).Split('\n'), reference);
            var actual = lines.Where(l => l.Length > 0 && l[0] != '@')
                .Select(l => l.Split('\t')).Select(f => f[0] + "\t" + f.Single(x => x.StartsWith("MD:Z:", StringComparison.Ordinal)))
                .OrderBy(x => x, StringComparer.Ordinal);
            var expected = c.Md!.Split('\n').OrderBy(x => x, StringComparer.Ordinal);
            Assert.That(actual, Is.EqualTo(expected), c.Id);
        }
    }

    [Test]
    public void CallVariants_WithTheReference_RecomputesTheMdTags()
    {
        var c = CallvarCases(id => id == "d01_defaults").Single();
        string strip(string sam) => string.Join('\n', sam.Split('\n').Select(l => string.Join('\t', l.Split('\t').Where(x => !x.StartsWith("MD:Z:", StringComparison.Ordinal)))));
        var variants = EpigeneticsAnalyzer.CallVariantsInPeaks(
            File(c.Peaks!), strip(File(c.Treatment!)), strip(File(c.Control!)), null, ParseFasta(File("d01.fa")));
        Assert.That(EpigeneticsAnalyzer.FormatVariantsAsVcf(variants, includeHeader: false).TrimEnd('\n'), Is.EqualTo(c.Vcf));
        Assert.That(variants, Is.Not.Empty);
    }

    [Test]
    public void AddMdTags_LongS_U017F_IsNotIupacS()   // R6-A8: ToUpperInvariant('\u017f') == 'S' made a read 'S' match a reference 'U+017F'
    {
        var reference = new Dictionary<string, string> { ["c"] = "ACG\u017f" };
        var sam = new[] { "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGS\tIIII" };
        Assert.That(EpigeneticsAnalyzer.AddMdTags(sam, reference)[0], Does.EndWith("MD:Z:3\u017f0"));
        Assert.That(EpigeneticsAnalyzer.AddMdTags(sam, new Dictionary<string, string> { ["c"] = "ACGS" })[0], Does.EndWith("MD:Z:4"));
    }

    [Test]
    public void AddMdTags_UnknownReference_Throws()
    {
        var sam = new[] { "r\t0\tchrX\t1\t60\t4M\t*\t0\t0\tACGT\tIIII" };
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AddMdTags(sam, new Dictionary<string, string> { ["chr1"] = "ACGTACGT" }));
    }

    [Test]
    public void AddMdTags_LeavesHeaderUnmappedAndCigarlessRecordsAlone()
    {
        var reference = new Dictionary<string, string> { ["c"] = "ACGTACGT" };
        string[] sam = ["@HD\tVN:1.6", "u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", "m\t0\tc\t1\t60\t*\t*\t0\t0\tACGT\tIIII", "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGA\tIIII\tMD:Z:9"];
        var result = EpigeneticsAnalyzer.AddMdTags(sam, reference);
        Assert.That(result[0], Is.EqualTo(sam[0]));
        Assert.That(result[1], Is.EqualTo(sam[1]));
        Assert.That(result[2], Is.EqualTo(sam[2]));
        Assert.That(result[3], Does.EndWith("\tMD:Z:3T0"));
        Assert.That(result[3], Does.Not.Contain("MD:Z:9"));
    }

    // ------------------------------------------------------------ VCF text

    [Test]
    public void FormatVariantsAsVcf_Header_MatchesMacs3()
    {
        var c = CallvarCases(id => id == "d01_defaults").Single();
        var variants = EpigeneticsAnalyzer.CallVariantsInPeaks(File(c.Peaks!), File(c.Treatment!), File(c.Control!));
        var headerLines = c.Header!.Split('\n');
        string date = headerLines.Single(l => l.StartsWith("##fileDate=", StringComparison.Ordinal))["##fileDate=".Length..];
        string args = headerLines.Single(l => l.StartsWith("##Program_Args=", StringComparison.Ordinal))["##Program_Args=".Length..];
        var contigs = EpigeneticsAnalyzer.ReadSamReferences(File(c.Treatment!).Split('\n'));
        string text = EpigeneticsAnalyzer.FormatVariantsAsVcf(variants, contigs, date, args);
        Assert.That(text.Split('\n').Where(l => l.StartsWith('#')), Is.EqualTo(headerLines));
        Assert.That(text.Split('\n').Where(l => l.Length > 0 && l[0] != '#'), Is.EqualTo(c.Vcf.Split('\n')));
    }

    [Test]
    public void FormatVariantsAsVcf_RoundsHalfToEven_LikePythonPercentFormat()
    {
        // AR 0.625 and 0.875 are exact in binary: Python '%.2f' gives 0.62 and 0.88, the .NET formatter 0.63 and 0.88
        var v = new EpigeneticsAnalyzer.PeakVariant("c", 4, "A", "C", 10, ".", "heter_noAS", "SNV", "A", "C", 5, 0, 5, 3, 0, 0, 1, 1, 1, 1,
            0.125f, 0.375f, 0.625f, 0.875f, 1.5f, 0.625f, "0/1", 5, 10, 0, 20);
        string row = EpigeneticsAnalyzer.FormatVariantsAsVcf([v], includeHeader: false).TrimEnd('\n');
        Assert.That(row, Does.Contain("DBIC=0.12;BICHOMOMAJOR=0.38;BICHOMOMINOR=0.62;BICHETERNOAS=0.88;BICHETERAS=1.50;AR=0.62"));
        Assert.That(row, Does.StartWith("c\t5\t.\tA\tC\t10\t."));
        Assert.That(row, Does.EndWith("GT:DP:GQ:PL\t0/1:5:10:10,0,20"));
    }

    // ------------------------------------------------------------ input validation

    [Test]
    public void ParseCallVariantPeaks_ReadsThreeColumnsAndRejectsShortRows()
    {
        var peaks = EpigeneticsAnalyzer.ParseCallVariantPeaks("chr1\t5\t50\nchr2 7 70 name x\n\n");
        Assert.That(peaks, Has.Count.EqualTo(2));
        Assert.That(peaks[1], Is.EqualTo(new EpigeneticsAnalyzer.PeakRegion("chr2", 7, 70, "name")));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseCallVariantPeaks("chr1\t5\n"));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseCallVariantPeaks("chr1\ta\t5\n"));
    }

    [Test]
    public void CallVariantsInPeaks_InvalidInput_Throws()
    {
        string header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100\n";
        var peak = new[] { new EpigeneticsAnalyzer.PeakRegion("c", 0, 50, string.Empty) };
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks((IEnumerable<EpigeneticsAnalyzer.PeakRegion>)null!, [], null));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks(peak, (header + "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT").Split('\n')));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks(peak, (header + "r\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4").Split('\n')));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks(peak, (header + "r\t0\tc\t1\t60\t4Q\t*\t0\t0\tACGT\tIIII\tMD:Z:4").Split('\n')));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks(
            peak, (header + "r\t0\tc\t9\t60\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\nr2\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4").Split('\n')));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks(
            peak, header.Split('\n'), null, new EpigeneticsAnalyzer.CallVariantsOptions { MinAlternativeAlleleCount = -1 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallVariantsInPeaks(
            peak, (header + "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4").Split('\n'), "@SQ\tSN:other\tLN:10\n".Split('\n')));
    }

    [Test]
    public void CallVariantsInPeaks_NoReadsInThePeak_GivesNoVariants()
    {
        string sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\nr\t0\tc\t901\t60\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\n";
        Assert.That(EpigeneticsAnalyzer.CallVariantsInPeaks("c\t0\t100\n", sam), Is.Empty);
    }

    private static Dictionary<string, string> ParseFasta(string text)
    {
        var result = new Dictionary<string, string>();
        string? name = null;
        var sb = new System.Text.StringBuilder();
        foreach (var line in text.Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name != null)
                    result[name] = sb.ToString();
                name = line[1..].Trim();
                sb.Clear();
            }
            else
            {
                sb.Append(line.Trim());
            }
        }

        if (name != null)
            result[name] = sb.ToString();
        return result;
    }
}
