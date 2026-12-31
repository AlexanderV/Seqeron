// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R6-A1) — binary BAM input of the MACS3 and ChromHMM commands and the BAM output of `bismark --bam`.
// Oracle: TestData/Bam/macs3_bam_input_oracle.jsonl.gz (generator tools/review/oracles/B15/macs3_bam_input_oracle.py) — macs3 3.1.0 (PyPI) `callpeak -f BAM | BAMPE`,
// `filterdup --keep-dup all` and `hmmratac -f BAMPE` on BAM files made by samtools 1.19.2 from simulated SAM files (flags 4/256/512/1024/2048, gapped / clipped /
// N CIGARs on reverse reads, reference names ending in .fa, records without sequence, unmapped records ahead of the mapped ones); the callvar oracle
// (macs3_callvar_oracle.jsonl.gz, macs3 callvar on BAM) with each SAM text written as a BAM by BamWriter; and samtools for the Bismark BAM.
// Sources: MACS3 3.1.0 IO/Parser.py (BAMParser.tsize, _bam_load_fwtrack, _bam_load_petrack), Commands/hmmratac_cmd.py; Bismark v0.24.2 `bismark` (samtools view -bSh).

using System.Globalization;
using System.IO.Compression;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_BamInput_Tests
{
    private sealed record Case(string Name, string Format, string Args, byte[] Treatment, byte[]? Control, string TagSize, string D, string T, string C, string NarrowPeak, string Ends);

    private static readonly Lazy<IReadOnlyList<Case>> Corpus = new(() =>
        OracleData.ReadRows("macs3_bam_input_oracle.jsonl").Select(r => new Case(
            r.GetProperty("name").GetString()!, r.GetProperty("format").GetString()!, r.GetProperty("args").GetString()!,
            Convert.FromBase64String(r.GetProperty("bam_t").GetString()!),
            r.GetProperty("bam_c").ValueKind == System.Text.Json.JsonValueKind.Null ? null : Convert.FromBase64String(r.GetProperty("bam_c").GetString()!),
            r.GetProperty("tsize").GetString()!, r.GetProperty("d").GetString()!, r.GetProperty("t").GetString()!, r.GetProperty("c").GetString()!,
            r.GetProperty("narrowPeak").GetString()!, r.GetProperty("ends").GetString()!)).ToList(), LazyThreadSafetyMode.ExecutionAndPublication);

    public static IEnumerable<string> CallpeakCases() => Corpus.Value.Where(c => c.Name != "hmmratac_bampe").Select(c => c.Name);

    private static Case Get(string name) => Corpus.Value.Single(c => c.Name == name);

    private static string F(double v) => v.ToString("G6", CultureInfo.InvariantCulture);

    private static EpigeneticsAnalyzer.ParsedReads Parse(string format, byte[] bam) =>
        format == "BAMPE" ? EpigeneticsAnalyzer.ParseBamFragments(bam) : EpigeneticsAnalyzer.ParseBamReads(bam);

    // The 5' ends as `macs3 filterdup` writes them: chrom:position:strand (+ -> start, - -> end), fragments chrom:left:right; sorted ordinally.
    private static string FivePrimeEnds(EpigeneticsAnalyzer.ParsedReads parsed) => string.Join(';', parsed.Reads
        .Select(r => parsed.PairedEnd ? $"{r.Chromosome}:{r.Start}:{r.End}" : $"{r.Chromosome}:{(r.ReverseStrand ? r.End : r.Start)}:{(r.ReverseStrand ? '-' : '+')}")
        .OrderBy(x => x, StringComparer.Ordinal));

    [Test]
    public void Corpus_HasTheSevenCallpeakCasesAndTheHmmRatacCase() =>
        Assert.That(Corpus.Value.Select(c => c.Name), Is.EqualTo(new[]
        {
            "bam_se_cigars_flags", "bam_se_no_control", "bam_se_fa_names", "bam_se_junk_first_records", "bam_se_noseq", "bampe_flags", "bampe_fa_names", "hmmratac_bampe",
        }));

    [TestCaseSource(nameof(CallpeakCases))]
    public void ParseBam_MatchesMacs3_FivePrimeEnds_TagSize_Peaks(string name)
    {
        var c = Get(name);
        bool paired = c.Format == "BAMPE";
        var treatment = Parse(c.Format, c.Treatment);
        var control = c.Control is null ? null : Parse(c.Format, c.Control);
        var tokens = c.Args.Split(' ');
        var options = new EpigeneticsAnalyzer.PeakCallingOptions
        {
            EffectiveGenomeSize = double.Parse(tokens[1], CultureInfo.InvariantCulture),
            NoModel = tokens.Contains("--nomodel"),
            ExtensionSize = tokens.Contains("--extsize") ? int.Parse(tokens[Array.IndexOf(tokens, "--extsize") + 1], CultureInfo.InvariantCulture)
                : new EpigeneticsAnalyzer.PeakCallingOptions().ExtensionSize,
        };
        var result = EpigeneticsAnalyzer.CallPeaks(treatment, control, options);
        string narrow = string.Join(';', result.Peaks.Select(p => string.Join(',',
            p.Chromosome, p.Start, p.End, "x_peak_" + p.PeakId, (int)(10 * (double)p.QValueScore), ".",
            F(p.FoldEnrichment), F(p.PValueScore), F(p.QValueScore), p.Summit - p.Start)));

        Assert.Multiple(() =>
        {
            Assert.That(treatment.PairedEnd, Is.EqualTo(paired), "layout");
            Assert.That(FivePrimeEnds(treatment), Is.EqualTo(c.Ends), "5' ends of the treatment file (filterdup)");
            Assert.That(narrow, Is.EqualTo(c.NarrowPeak), "narrowPeak");
            Assert.That(result.TagSize, Is.EqualTo(int.Parse(c.TagSize == "-" ? c.D : c.TagSize, CultureInfo.InvariantCulture)), "tag size");
            Assert.That((int)result.FragmentSize, Is.EqualTo(int.Parse(c.D, CultureInfo.InvariantCulture)), "d");
            Assert.That(result.TreatmentTotal, Is.EqualTo(int.Parse(c.T, CultureInfo.InvariantCulture)), "treatment tags");
            Assert.That(result.ControlTotal, Is.EqualTo(int.Parse(c.C, CultureInfo.InvariantCulture)), "control tags");
        });
    }

    [Test]
    public void ParseBamReads_KeepsTheFaSuffix_UnlikeTheSamTextParser()
    {
        var c = Get("bam_se_fa_names");
        var fromBam = EpigeneticsAnalyzer.ParseBamReads(c.Treatment);
        var fromSamText = EpigeneticsAnalyzer.ParseSamReads(BamReader.Read(c.Treatment).ToSamLines());
        Assert.That(fromBam.Reads.Select(r => r.Chromosome).Distinct(), Is.EquivalentTo(new[] { "chr1.fa", "chr2.fa" }));
        Assert.That(fromSamText.Reads.Select(r => r.Chromosome).Distinct(), Is.EquivalentTo(new[] { "chr1", "chr2" }));
        Assert.That(fromBam.Reads.Select(r => (r.Start, r.End, r.ReverseStrand)), Is.EqualTo(fromSamText.Reads.Select(r => (r.Start, r.End, r.ReverseStrand))));
    }

    [Test]
    public void ParseBamReads_TagSizeIsTheMeanLSeqOfTheFirstTenRecords_KeptOrNot()
    {
        // 10 unmapped / secondary records of 50 bases come first, then 36-base reads: macs3 reports 50 (BAMParser.tsize reads l_seq of the first 10 records).
        var c = Get("bam_se_junk_first_records");
        Assert.That(EpigeneticsAnalyzer.ParseBamReads(c.Treatment).TagSize, Is.EqualTo(50));
        // the SAM text parser takes the first 10 positive lengths of kept reads: 36
        Assert.That(EpigeneticsAnalyzer.ParseSamReads(BamReader.Read(c.Treatment).ToSamLines()).TagSize, Is.EqualTo(36));
    }

    [Test]
    public void ParseBamFragments_EqualsTheSamTextRuleOnTheSamLinesOfTheFile()
    {
        foreach (var name in new[] { "bampe_flags", "bampe_fa_names" })
        {
            var c = Get(name);
            var fromBam = EpigeneticsAnalyzer.ParseBamFragments(c.Treatment);
            var fromText = EpigeneticsAnalyzer.ParseSamFragments(BamReader.Read(c.Treatment).ToSamLines());
            Assert.That(fromBam.Reads, Is.EqualTo(fromText.Reads), name);
            Assert.That(fromBam.TagSize, Is.EqualTo(fromText.TagSize), name);
        }
    }

    [Test]
    public void CallHmmRatac_OnBampeFile_EqualsMacs3HmmratacBampe()
    {
        // macs3 hmmratac -f BAMPE -l 3 -u 30 on the BAM of the fragments of the BEDPE oracle (dataset A of macs3_hmmratac_oracle: the same 14 accessible regions).
        var c = Get("hmmratac_bampe");
        var options = new EpigeneticsAnalyzer.HmmRatacOptions { LowerCutoff = 3, UpperCutoff = 30 };
        var result = EpigeneticsAnalyzer.CallHmmRatac(EpigeneticsAnalyzer.ParseBamFragments(c.Treatment), options);
        Assert.That(result.ToNarrowPeak().TrimEnd('\n').Replace('\t', ',').Replace('\n', ';'), Is.EqualTo(c.NarrowPeak));
    }
}
