// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R3-A2) — the remaining `macs3 callpeak -f` text formats: ELAND, ELANDMULTI, ELANDEXPORT,
// BOWTIE, and the BAMPE paired-end rule on SAM text.
// Oracle: TestData/Epigenetics/macs3_callpeak_formats_oracle.tsv.gz (generator macs3_callpeak_formats_simulate.py) — macs3 3.1.0 (PyPI)
// `callpeak -f FORMAT` narrowPeak files, tag sizes and the `filterdup --keep-dup all` 5' ends of the treatment file (BAMPE: the same SAM text
// converted by samtools to BAM). ELANDMULTI: MACS3 3.1.0 cannot parse the format (TypeError on every line with 4 or more fields), the oracle runs
// its `-f BED` parser on the file the documented format denotes (generator header).
// Sources: MACS3 3.1.0 IO/Parser.py (ELANDResultParser, ELANDMultiParser, ELANDExportParser, BowtieParser, _bam_load_petrack), MACS2 2.2.9.1 Parser.pyx.

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using ReadInterval = EpigeneticsAnalyzer.ReadInterval;

[TestFixture]
public class EpigeneticsAnalyzer_PeakCallingFormats_Tests
{
    private static string F(double v) => v.ToString("G6", CultureInfo.InvariantCulture);
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static List<string[]> Rows()
    {
        using var stream = typeof(EpigeneticsAnalyzer_PeakCallingFormats_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.macs3_callpeak_formats_oracle.tsv.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (!line.StartsWith('#')) rows.Add(line.Split('\t'));
        }
        return rows;
    }

    private static string Unescape(string text)
    {
        var sb = new System.Text.StringBuilder(text.Length);
        bool escaped = false;
        foreach (char ch in text)
        {
            if (escaped)
            {
                sb.Append(ch switch { 't' => '\t', 'n' => '\n', _ => ch });
                escaped = false;
            }
            else if (ch == '\\')
                escaped = true;
            else
                sb.Append(ch);
        }
        return sb.ToString();
    }

    private static EpigeneticsAnalyzer.ParsedReads Parse(string format, string text) => format switch
    {
        "ELAND" => EpigeneticsAnalyzer.ParseElandReads(text),
        "ELANDMULTI" => EpigeneticsAnalyzer.ParseElandMultiReads(text),
        "ELANDEXPORT" => EpigeneticsAnalyzer.ParseElandExportReads(text),
        "BOWTIE" => EpigeneticsAnalyzer.ParseBowtieReads(text),
        "BAMPE" => EpigeneticsAnalyzer.ParseSamFragments(text),
        _ => throw new InvalidOperationException(format),
    };

    // The 5' ends as `macs3 filterdup` writes them: chrom:position:strand (+ -> start, - -> end), fragments chrom:left:right; sorted ordinally.
    private static string FivePrimeEnds(EpigeneticsAnalyzer.ParsedReads parsed) => string.Join(';', parsed.Reads
        .Select(r => parsed.PairedEnd ? $"{r.Chromosome}:{r.Start}:{r.End}" : $"{r.Chromosome}:{(r.ReverseStrand ? r.End : r.Start)}:{(r.ReverseStrand ? '-' : '+')}")
        .OrderBy(x => x, StringComparer.Ordinal));

    [Test]
    public void Formats_MatchMacs3_FivePrimeEnds_Peaks_AndTagSize()
    {
        var rows = Rows();
        Assert.That(rows.Select(r => r[0]), Is.EqualTo(new[]
        {
            "eland_fa_suffix", "eland_plain_names", "elandexport", "bowtie", "elandmulti_fa_suffix", "elandmulti_plain", "bampe_flags", "bampe_fa_names",
        }));
        foreach (var row in rows)
        {
            string format = row[1];
            bool paired = format == "BAMPE";
            var treatment = Parse(format, Unescape(row[3]));
            var control = row[4] == "-" ? null : Parse(format, Unescape(row[4]));
            var tokens = row[2].Split(' ');
            var options = new EpigeneticsAnalyzer.PeakCallingOptions
            {
                EffectiveGenomeSize = double.Parse(tokens[1], CultureInfo.InvariantCulture),
                NoModel = tokens.Contains("--nomodel"),
                ExtensionSize = tokens.Contains("--extsize") ? I(tokens[Array.IndexOf(tokens, "--extsize") + 1]) : new EpigeneticsAnalyzer.PeakCallingOptions().ExtensionSize,
            };
            var result = EpigeneticsAnalyzer.CallPeaks(treatment, control, options);
            var info = row[5].Split(';').Select(x => x.Split('=')).ToDictionary(x => x[0], x => x[1]);

            Assert.Multiple(() =>
            {
                Assert.That(treatment.PairedEnd, Is.EqualTo(paired), $"{row[0]}: layout");
                Assert.That(FivePrimeEnds(treatment), Is.EqualTo(row[7]), $"{row[0]}: 5' ends of the treatment file (filterdup)");
                string narrow = string.Join(';', result.Peaks.Select(p => string.Join(',',
                    p.Chromosome, p.Start, p.End, "x_peak_" + p.PeakId, (int)(10 * (double)p.QValueScore), ".",
                    F(p.FoldEnrichment), F(p.PValueScore), F(p.QValueScore), p.Summit - p.Start)));
                Assert.That(narrow, Is.EqualTo(row[6]), $"{row[0]}: narrowPeak");
                Assert.That(result.TagSize, Is.EqualTo(I(info["tsize"] == "-" ? info["d"] : info["tsize"])), $"{row[0]}: tag size");
                Assert.That((int)result.FragmentSize, Is.EqualTo(I(info["d"])), $"{row[0]}: d");
                Assert.That(result.TreatmentTotal, Is.EqualTo(I(info["t"])), $"{row[0]}: treatment tags");
                Assert.That(result.ControlTotal, Is.EqualTo(I(info["c"])), $"{row[0]}: control tags");
            });
        }
    }

    private const string Seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGT"; // 36

    [Test]
    public void ParseEland_UniqueCodes_StrandsAndSuffix()
    {
        // U0/U1/U2 kept; NM, QC, R0 and short lines skipped; F -> position - 1; R -> position + length - 1; ".fa" cut at its last occurrence
        string text = "# header\n# more\n"
            + $"a\t{Seq}\tU0\t1\t0\t0\tchr1.fa\t100\tF\tN\n"
            + $"b\t{Seq}\tU1\t0\t1\t0\tchr1.fa\t200\tR\tN\n"
            + $"c\t{Seq}\tU2\t0\t0\t1\tchr2\t300\tF\n"
            + $"d\t{Seq}\tNM\t0\t0\t0\n"
            + $"e\t{Seq}\tR0\t0\t0\t0\tchr1.fa\t400\tF\tN\n"
            + $"f\t{Seq}\tU0\t1\t0\t0\tchr3.fa.fa\t0\tF\tN\n"      // position 0 -> 5' end -1: no alignment
            + $"g\tACGT\tQC\t0\t0\t0\n\n";
        var parsed = EpigeneticsAnalyzer.ParseElandReads(text);
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[]
            {
                new ReadInterval("chr1", 99, 135), new ReadInterval("chr1", 199, 235, true), new ReadInterval("chr2", 299, 335),
            }));
            Assert.That(parsed.TagSize, Is.EqualTo((36 * 6 + 4) / 7), "tsize(): the first 10 lines whose sequence field is not all digits, aligned or not");
            Assert.That(parsed.PairedEnd, Is.False);
        });
    }

    [Test]
    public void ParseEland_TagSizeSkipsDigitSequenceFields_AndErrorsAreFormatExceptions()
    {
        // a count in the sequence column (an ELAND "no sequence" line) is not a tag length
        var parsed = EpigeneticsAnalyzer.ParseElandReads($"x\t12345\tNM\n{Seq}\n".Replace(Seq + "\n", "") + $"a\t{Seq}\tU0\t1\t0\t0\tchr1\t10\tF\n");
        Assert.That(parsed.TagSize, Is.EqualTo(36));
        Assert.Multiple(() =>
        {
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandReads($"a\t{Seq}\tU0\t1\t0\t0\tchr1\t10\tX\n"), "strand other than F/R");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandReads($"a\t{Seq}\tU0\t1\t0\t0\tchr1\t10\n"), "no strand field");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandReads("# only\n"), "no alignment");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandReads($"a\t{Seq}\tNM\n"), "no unique alignment");
            Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.ParseElandReads((IEnumerable<string>)null!));
        });
    }

    [Test]
    public void ParseElandMulti_UniqueHitsOnly_DocumentedFormat()
    {
        // x:y:z summing to > 1 or lacking a hit field are skipped; the single hit is chrom.fa:positionSTRANDmismatches
        string text = "# eland multi\n"
            + $"a\t{Seq}\t1:0:0\tchr1.fa:163022R1\n"
            + $"b\t{Seq}\t0:1:0\tchr2.fa:170128F2\n"
            + $"c\t{Seq}\t0:0:1\tchr3:77F0\n"
            + $"d\t{Seq}\t2:0:0\tchr1.fa:5F0,chr1.fa:50R1\n"
            + $"e\t{Seq}\tNM\n"
            + $"f\t{Seq}\t0:0:0\t\n";
        var parsed = EpigeneticsAnalyzer.ParseElandMultiReads(text);
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[]
            {
                new ReadInterval("chr1", 163022 + 36 - 1 - 36, 163022 + 36 - 1, true), new ReadInterval("chr2", 170127, 170127 + 36), new ReadInterval("chr3", 76, 112),
            }));
            Assert.That(parsed.TagSize, Is.EqualTo(36));
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandMultiReads($"a\t{Seq}\tNM\tchr1:5F0\n"), "non-integer hit count");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandMultiReads($"a\t{Seq}\t1:0:0\tchr1:5X0\n"), "strand");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandMultiReads($"a\t{Seq}\t1:0:0\tchr1\n"), "hit without a position");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandMultiReads($"a\t{Seq}\t2:0:0\tchr1:5F0\n"), "no unique hit");
        });
    }

    [Test]
    public void ParseElandExport_AlignmentColumns()
    {
        string head = "M\t1\t1\t1\t1\t1\t0\t1\t";
        string text = "# x\n"
            + head + Seq + "\t" + new string('B', 36) + "\tchr1\tctg\t500\tF\tN\n"
            + head + Seq + "\t" + new string('B', 36) + "\tchr2.fa\tctg\t900\tR\tN\n"      // chromosome used verbatim (no suffix cut)
            + head + Seq + "\t" + new string('B', 36) + "\tNM\t\t\t\t\t\t\t\n"             // no alignment (position empty)
            + head + "ACGT\tBBBB\tQC\n";                                                      // 11 columns
        var parsed = EpigeneticsAnalyzer.ParseElandExportReads(text);
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[] { new ReadInterval("chr1", 499, 535), new ReadInterval("chr2.fa", 900 + 36 - 1 - 36, 900 + 36 - 1, true) }));
            Assert.That(parsed.TagSize, Is.EqualTo(36), "tag length only from lines with a position");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandExportReads(head + Seq + "\tB\tchr1\tctg\t500\n"), "no strand column");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseElandExportReads(head + Seq + "\tB\tchr1\tctg\t500\tX\n"), "strand");
        });
    }

    [Test]
    public void ParseBowtie_OffsetsStrandsAndAtoiPositions()
    {
        // + : 5' end = 0-based offset; - : offset + read length; atoi: a non-numeric offset reads as 0
        string text = $"a\t+\tchr1\t100\t{Seq}\tIII\t0\t\n"
            + $"b\t-\tchr1\t200\t{Seq}\tIII\t0\t\n"
            + $"c\t+\tchr1.fa\t300\tACGT\tIII\t0\t\n"       // .fa cut (MACS3 3.1.0 aborts with TypeError here: strand test inside `except ValueError`)
            + $"d\t+\tchr2\tx\t{Seq}\tIII\t0\t\n";
        var parsed = EpigeneticsAnalyzer.ParseBowtieReads(text);
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[]
            {
                new ReadInterval("chr1", 100, 136), new ReadInterval("chr1", 200, 236, true), new ReadInterval("chr1", 300, 304), new ReadInterval("chr2", 0, 36),
            }));
            Assert.That(parsed.TagSize, Is.EqualTo((36 + 36 + 4 + 36) / 4), "tsize(): every line counts (fewer than 10 lines: MACS3 3.1.0 aborts instead)");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBowtieReads($"a\t*\tchr1\t1\t{Seq}\n"), "strand");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBowtieReads("a\t+\tchr1\n"), "fewer than 5 fields");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBowtieReads(""), "no alignment");
        });
    }

    private static string Sam(string name, int flag, string reference, int pos, string mateReference, int matePos, int tlen) =>
        $"{name}\t{flag}\t{reference}\t{pos}\t60\t36M\t{mateReference}\t{matePos}\t{tlen}\t{Seq}\t*\n";

    [Test]
    public void ParseSamFragments_Bampe_FlagFilterAndFragmentSpan()
    {
        string text = "@HD\tVN:1.6\n@SQ\tSN:chr1.fa\tLN:1000\n"
            + Sam("a", 99, "chr1.fa", 101, "=", 251, 186)      // first mate forward: kept, [100, 286)
            + Sam("a", 147, "chr1.fa", 251, "=", 101, -186)    // second mate: skipped
            + Sam("b", 83, "chr1.fa", 701, "=", 501, -236)     // first mate reverse (left mate is the other one): min(POS, PNEXT), |TLEN|
            + Sam("b", 163, "chr1.fa", 501, "=", 701, 236)
            + Sam("c", 65, "chr1.fa", 11, "=", 111, 136)        // not a proper pair
            + Sam("d", 75, "chr1.fa", 11, "=", 111, 136)        // mate unmapped (flag 8) though 2 is set
            + Sam("e", 355, "chr1.fa", 11, "=", 111, 136)       // secondary (256)
            + Sam("f", 2051, "chr1.fa", 11, "=", 111, 136)      // supplementary (2048)
            + Sam("g", 77, "*", 0, "*", 0, 0)                    // unmapped
            + Sam("h", 1123, "chr2", 901, "=", 951, 86);        // duplicate flag (1024) does not filter
        var parsed = EpigeneticsAnalyzer.ParseSamFragments(text);
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[]
            {
                new ReadInterval("chr1.fa", 100, 286), new ReadInterval("chr1.fa", 500, 736), new ReadInterval("chr2", 900, 986),
            }), "reference names are not cut at .fa (BAM reference names)");
            Assert.That(parsed.TagSize, Is.EqualTo((int)(float)((186 + 236 + 86) / 3.0)));
            Assert.That(parsed.PairedEnd, Is.True);
        });
    }

    [Test]
    public void ParseSamFragments_RecordsWithoutAFragment_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamFragments(Sam("a", 0, "chr1", 11, "*", 0, 0)), "single-end read: PNEXT 0 and TLEN 0 (MACS3 stores the interval (-1, -1))");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamFragments(Sam("a", 99, "chr1", 11, "=", 11, 0)), "TLEN 0");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamFragments("a\t99\tchr1\t11\t60\t36M\t=\t51\n"), "fewer than 9 fields");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamFragments(Sam("a", 2, "chr1", 11, "=", 51, 76).Replace("\t2\t", "\tx\t")), "FLAG");
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamFragments("@HD\tVN:1.6\n" + Sam("a", 147, "chr1", 11, "=", 51, -76)), "no fragment kept");
        });
    }
}
