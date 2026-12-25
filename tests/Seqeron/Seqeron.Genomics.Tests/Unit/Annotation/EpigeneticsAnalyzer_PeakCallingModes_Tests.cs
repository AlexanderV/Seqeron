// EPIGEN-CHROM-001 (campaign review 2026-09, B15, audit R2-A3) — the remaining `macs3 callpeak` modes of CallPeaks:
// --call-summits, --broad (+ --broad-cutoff), --cutoff-analysis, --down-sample --seed, and the BED / BEDPE / SAM parsers.
// Oracles: TestData/Epigenetics/macs3_callpeak_modes_oracle.tsv.gz (generator macs3_callpeak_modes_simulate.py) and
// macs3_callpeak_parsers_oracle.tsv.gz (macs3_callpeak_parsers_simulate.py) — macs3 3.1.0 (PyPI) `callpeak` on simulated reads,
// narrowPeak / broadPeak / gappedPeak / cutoff_analysis files compared field by field.
// Sources: MACS3 3.1.0 CallPeakUnit.py (__close_peak_with_subpeaks, call_broadpeaks, __pre_computes), SignalProcessing.py (maxima,
// enforce_peakyness), PeakIO.py (writers), FixWidthTrack.py / PairedEndTrack.py (sample_percent), Parser.py (BED/BEDPE/SAM parsers).

using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using PeakCallingOptions = EpigeneticsAnalyzer.PeakCallingOptions;
using PeakCallingResult = EpigeneticsAnalyzer.PeakCallingResult;
using ReadInterval = EpigeneticsAnalyzer.ReadInterval;

[TestFixture]
public class EpigeneticsAnalyzer_PeakCallingModes_Tests
{
    private static string F(double v) => v.ToString("G6", CultureInfo.InvariantCulture);
    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static List<string[]> Rows(string resource)
    {
        using var stream = typeof(EpigeneticsAnalyzer_PeakCallingModes_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.Epigenetics.{resource}")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (!line.StartsWith('#')) rows.Add(line.Split('\t'));
        }
        return rows;
    }

    private static List<ReadInterval>? Reads(string field) =>
        field == "-" ? null : field.Split(';').Select(r => r.Split(',')).Select(f => new ReadInterval(f[0], I(f[1]), I(f[2]), f[3] == "1")).ToList();

    private static PeakCallingOptions Options(string args, bool paired)
    {
        var o = new PeakCallingOptions { PairedEnd = paired };
        var tokens = new Queue<string>(args.Split(' ', StringSplitOptions.RemoveEmptyEntries));
        while (tokens.TryDequeue(out var token))
        {
            switch (token)
            {
                case "-g": o = o with { EffectiveGenomeSize = D(tokens.Dequeue()) }; break;
                case "--nomodel": o = o with { NoModel = true }; break;
                case "--extsize": o = o with { ExtensionSize = I(tokens.Dequeue()) }; break;
                case "--nolambda": o = o with { NoLambda = true }; break;
                case "-p": o = o with { PValueCutoff = D(tokens.Dequeue()) }; break;
                case "-q": o = o with { QValueCutoff = D(tokens.Dequeue()) }; break;
                case "--min-length": o = o with { MinLength = I(tokens.Dequeue()) }; break;
                case "--max-gap": o = o with { MaxGap = I(tokens.Dequeue()) }; break;
                case "--fe-cutoff": o = o with { FoldEnrichmentCutoff = D(tokens.Dequeue()) }; break;
                case "-m": o = o with { ModelFoldLower = I(tokens.Dequeue()), ModelFoldUpper = I(tokens.Dequeue()) }; break;
                case "--keep-dup": o = o with { KeepDuplicates = null }; tokens.Dequeue(); break;
                case "--call-summits": o = o with { CallSummits = true }; break;
                case "--broad": o = o with { Broad = true }; break;
                case "--broad-cutoff": o = o with { BroadCutoff = D(tokens.Dequeue()) }; break;
                case "--cutoff-analysis": o = o with { CutoffAnalysis = true }; break;
                case "--down-sample": o = o with { DownSample = true }; break;
                case "--seed": o = o with { Seed = I(tokens.Dequeue()) }; break;
                default: throw new InvalidOperationException(token);
            }
        }
        return o;
    }

    // narrowPeak as MACS3 writes it: chrom,start,end,name,score,.,fc,pscore,qscore,summit offset (%.6g, int(10 x score column)).
    private static string NarrowPeakLines(PeakCallingResult result, PeakCallingOptions o) => string.Join(';', result.Peaks.Select(p => string.Join(',',
        p.Chromosome, p.Start, p.End, "x_peak_" + p.PeakId, (int)(10 * (double)(o.PValueCutoff is null ? p.QValueScore : p.PValueScore)), ".",
        F(p.FoldEnrichment), F(p.PValueScore), F(p.QValueScore), p.Summit - p.Start)));

    private static string BroadPeakLines(PeakCallingResult result, PeakCallingOptions o) => string.Join(';', result.BroadPeaks.Select(b => string.Join(',',
        b.Chromosome, b.Start, b.End, "x_peak_" + b.PeakNumber, (int)(10 * (double)(o.PValueCutoff is null ? b.QValueScore : b.PValueScore)), ".",
        F(b.FoldEnrichment), F(b.PValueScore), F(b.QValueScore))));

    private static string GappedPeakLines(PeakCallingResult result, PeakCallingOptions o) => string.Join(';', result.BroadPeaks.Select(b => string.Join('|',
        b.Chromosome, b.Start, b.End, "x_peak_" + b.PeakNumber, (int)(10 * (double)(o.PValueCutoff is null ? b.QValueScore : b.PValueScore)), ".", 0, 0, 0,
        b.BlockSizes.Count, string.Join(',', b.BlockSizes), string.Join(',', b.BlockStarts), F(b.FoldEnrichment), F(b.PValueScore), F(b.QValueScore))));

    private static IEnumerable<string[]> Cases(string prefix) => Rows("macs3_callpeak_modes_oracle.tsv.gz").Where(r => r[0].StartsWith(prefix, StringComparison.Ordinal));

    private static PeakCallingResult Run(string[] row, out PeakCallingOptions options)
    {
        options = Options(row[1], row[2] == "1");
        return EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options);
    }

    private static Dictionary<string, string> Info(string[] row) => row[5].Split(';').Select(x => x.Split('=')).ToDictionary(x => x[0], x => x[1]);

    [Test]
    public void CallSummits_MatchesMacs3_NarrowPeakFile()
    {
        var rows = Cases("cs_").ToList();
        Assert.That(rows, Has.Count.EqualTo(10));
        int subpeaks = 0, regions = 0;
        foreach (var row in rows)
        {
            var result = Run(row, out var options);
            Assert.That(options.CallSummits, Is.True);
            Assert.That(NarrowPeakLines(result, options), Is.EqualTo(row[6]), $"{row[0]}: narrowPeak (names a, b, … and summits)");
            Assert.That(result.BroadPeaks, Is.Empty);
            Assert.That(result.TreatmentTotal, Is.EqualTo(I(Info(row)["t"])), $"{row[0]}: treatment tags");
            subpeaks += result.Peaks.Count(p => p.SubpeakLetters.Length > 0);
            regions += result.Peaks.Select(p => p.PeakNumber).Distinct().Count();
        }

        // the corpus exercises the splitting: 46 sub-peaks (a, b, …) among the called regions
        Assert.That(subpeaks, Is.EqualTo(46));
        Assert.That(regions, Is.GreaterThan(150));
    }

    [Test]
    public void CallSummits_OnlyMultiSummitRegionsAreLettered_AndShareStartEnd()
    {
        var row = Cases("cs_se_control").Single();
        var result = Run(row, out _);
        foreach (var region in result.Peaks.GroupBy(p => p.PeakNumber))
        {
            var members = region.ToList();
            Assert.That(members.Select(p => (p.Start, p.End)).Distinct().Count(), Is.EqualTo(1));
            Assert.That(members.Select(p => p.SubpeakLetters), members.Count == 1 ? Is.EqualTo(new[] { "" }) : Is.EqualTo(Enumerable.Range(0, members.Count).Select(i => ((char)('a' + i)).ToString())));
            Assert.That(members.Select(p => p.Summit), Is.Ordered.Ascending);
        }
        Assert.That(result.Peaks.Any(p => p.PeakId.EndsWith('b')), Is.True);
    }

    [Test]
    public void Broad_MatchesMacs3_BroadPeakAndGappedPeakFiles()
    {
        var rows = Cases("br_").ToList();
        Assert.That(rows, Has.Count.EqualTo(7));
        int regions = 0, withStrong = 0;
        foreach (var row in rows)
        {
            var result = Run(row, out var options);
            Assert.That(result.Peaks, Is.Empty, $"{row[0]}: no narrow peaks in broad mode");
            Assert.That(BroadPeakLines(result, options), Is.EqualTo(row[7]), $"{row[0]}: broadPeak");
            Assert.That(GappedPeakLines(result, options), Is.EqualTo(row[8]), $"{row[0]}: gappedPeak");
            regions += result.BroadPeaks.Count;
            withStrong += result.BroadPeaks.Count(b => b.BlockSizes.Count > 2);
        }
        Assert.That(regions, Is.GreaterThan(80));
        Assert.That(withStrong, Is.GreaterThan(5), "multi-block (linked strong regions) cases are exercised");
    }

    [Test]
    public void Broad_ThickRangeAndBlocks_FollowMacs3()
    {
        var result = Run(Cases("br_se_control").Single(), out _);
        foreach (var b in result.BroadPeaks)
        {
            Assert.That(b.BlockSizes.Count, Is.EqualTo(b.BlockStarts.Count));
            Assert.That(b.BlockStarts[0], Is.EqualTo(0).Or.Positive);
            // the blocks end at the region end: the last block starts at (end - start - size)
            Assert.That(b.BlockStarts[^1] + b.BlockSizes[^1], Is.EqualTo(b.End - b.Start), $"{b.Chromosome}:{b.Start}");
        }
    }

    [Test]
    public void CutoffAnalysis_MatchesMacs3_Table()
    {
        var rows = Cases("ca_").ToList();
        Assert.That(rows, Has.Count.EqualTo(4));
        int total = 0;
        foreach (var row in rows)
        {
            var result = Run(row, out var options);
            var expected = row[9].Split(';').Select(l => l.Split(',')).Where(f => f[0] != "pscore").ToList();
            Assert.That(result.CutoffAnalysis, Has.Count.EqualTo(expected.Count), $"{row[0]}: rows");
            for (int i = 0; i < expected.Count; i++)
            {
                var r = result.CutoffAnalysis[i];
                Assert.Multiple(() =>
                {
                    Assert.That(r.PValueScore, Is.EqualTo(D(expected[i][0])).Within(0.0051), $"{row[0]}[{i}] pscore");
                    Assert.That((double)r.QValueScore, Is.EqualTo(D(expected[i][1])).Within(0.0051), $"{row[0]}[{i}] qscore");
                    Assert.That(r.PeakCount, Is.EqualTo(long.Parse(expected[i][2], CultureInfo.InvariantCulture)), $"{row[0]}[{i}] npeaks");
                    Assert.That(r.TotalLength, Is.EqualTo(long.Parse(expected[i][3], CultureInfo.InvariantCulture)), $"{row[0]}[{i}] lpeaks");
                    Assert.That(r.AverageLength, Is.EqualTo(D(expected[i][4])).Within(0.0051), $"{row[0]}[{i}] avelpeak");
                });
            }
            // cut-offs are listed from the highest, only when a region is called, and never change the peaks
            Assert.That(result.CutoffAnalysis.Select(r => r.PValueScore), Is.Ordered.Descending);
            Assert.That(result.Peaks.Count + result.BroadPeaks.Count, Is.GreaterThan(0));
            total += expected.Count;
        }
        Assert.That(total, Is.GreaterThan(70));
    }

    [Test]
    public void CutoffAnalysis_DoesNotChangeThePeaksOfTheNarrowCall_ButItsLowestQScore()
    {
        var row = Cases("ca_se_nocontrol").Single();
        var withAnalysis = Run(row, out var options);
        var without = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options with { CutoffAnalysis = false });
        Assert.That(NarrowPeakLines(withAnalysis, options), Is.EqualTo(row[6]));
        Assert.That(without.CutoffAnalysis, Is.Empty);
        Assert.That(withAnalysis.Peaks, Has.Count.EqualTo(without.Peaks.Count));
    }

    [Test]
    public void DownSample_MatchesMacs3_PeaksAndKeptCount()
    {
        var rows = Cases("ds_").ToList();
        Assert.That(rows, Has.Count.EqualTo(6));
        foreach (var row in rows)
        {
            var result = Run(row, out var options);
            var info = Info(row);
            Assert.That(NarrowPeakLines(result, options), Is.EqualTo(row[6]), $"{row[0]}: narrowPeak after random sampling");
            Assert.That(result.TreatmentTotal, Is.EqualTo(I(info["t"])), $"{row[0]}: tags after filtering (before sampling)");
            Assert.That(result.ControlTotal, Is.EqualTo(I(info["c"])), $"{row[0]}: control tags after filtering");
            // "N tags from treatment/control are kept"
            Assert.That(new[] { result.UsedTreatmentTotal, result.UsedControlTotal }, Does.Contain((long)I(info["kept"])), $"{row[0]}: kept");
            Assert.That(result.UsedTreatmentTotal != result.TreatmentTotal || result.UsedControlTotal != result.ControlTotal || row[0] == "ds_pe_control_larger", Is.True, row[0]);
        }
    }

    [Test]
    public void DownSample_SameSeed_Reproducible_DifferentSeed_Differs()
    {
        var row = Cases("ds_se_treat_larger").Single();
        var options = Options(row[1], false);
        var a = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options);
        var b = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options);
        var c = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, Reads(row[4]), options with { Seed = 8 });
        Assert.That(b.Peaks, Is.EqualTo(a.Peaks));
        Assert.That(c.UsedTreatmentTotal, Is.EqualTo(a.UsedTreatmentTotal));
        Assert.That(NarrowPeakLines(c, options), Is.Not.EqualTo(NarrowPeakLines(a, options)));
    }

    [Test]
    public void DownSample_WithoutControl_ChangesNothing()
    {
        var row = Cases("cs_se_nocontrol").Single();
        var options = Options(row[1], false);
        var plain = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, null, options);
        var sampled = EpigeneticsAnalyzer.CallPeaks(Reads(row[3])!, null, options with { DownSample = true, Seed = 1 });
        Assert.That(sampled.Peaks, Is.EqualTo(plain.Peaks));
    }

    [Test]
    public void ModeOptions_Invalid_Throw()
    {
        var one = new[] { new ReadInterval("chr1", 0, 36) };
        var nomodel = new PeakCallingOptions { NoModel = true };
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(one, null, nomodel with { Broad = true, CallSummits = true }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.CallPeaks(one, null, nomodel with { BroadCutoff = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.CallPeaks(one, null, nomodel with { Seed = -1 }));
    }

    // ---- parsers: `macs3 callpeak -f BED | SAM | BEDPE` and the BAM reader (same flag filter and 5' rule) on the same alignment text ----

    [Test]
    public void Parsers_MatchMacs3_PeaksAndTagSize()
    {
        var rows = Rows("macs3_callpeak_parsers_oracle.tsv.gz");
        Assert.That(rows, Has.Count.EqualTo(6));
        foreach (var row in rows)
        {
            string fmt = row[1];
            Func<string, EpigeneticsAnalyzer.ParsedReads> parse = fmt switch
            {
                "BED" => EpigeneticsAnalyzer.ParseBedReads,
                "BEDPE" => EpigeneticsAnalyzer.ParseBedpeFragments,
                _ => EpigeneticsAnalyzer.ParseSamReads,
            };
            var treatment = parse(Unescape(row[3]));
            var control = row[4] == "-" ? null : parse(Unescape(row[4]));
            var options = Options(row[2], fmt == "BEDPE");
            var result = EpigeneticsAnalyzer.CallPeaks(treatment, control, options);
            var info = Info(row);

            Assert.Multiple(() =>
            {
                Assert.That(NarrowPeakLines(result, options), Is.EqualTo(row[6]), $"{row[0]}: narrowPeak");
                if (info["tsize"] != "-")
                    Assert.That(result.TagSize, Is.EqualTo(I(info["tsize"])), $"{row[0]}: tag size");
                Assert.That((int)result.FragmentSize, Is.EqualTo(I(info["d"])), $"{row[0]}: d");
                Assert.That(result.TreatmentTotal, Is.EqualTo(I(info["t"])), $"{row[0]}: treatment tags");
                Assert.That(result.ControlTotal, Is.EqualTo(I(info["c"])), $"{row[0]}: control tags");
            });
        }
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

    [Test]
    public void ParseBed_StrandsHeaderAndTagSize()
    {
        // MACS3 BEDParser: track/browser/# lines skipped at the top; + (or no strand) -> 5' end = start; - -> 5' end = end
        var parsed = EpigeneticsAnalyzer.ParseBedReads(
            "track name=x\nbrowser position chr1:1-10\n# note\nchr1\t100\t136\tr1\t0\t+\nchr1\t200\t240\tr2\t0\t-\nchr2\t5\t45\n\n");
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[]
            {
                new ReadInterval("chr1", 100, 136), new ReadInterval("chr1", 200, 240, true), new ReadInterval("chr2", 5, 45),
            }));
            Assert.That(parsed.TagSize, Is.EqualTo((36 + 40 + 40) / 3), "mean of the first up-to-10 lengths, truncated (int(s / n))");
            Assert.That(parsed.PairedEnd, Is.False);
        });
    }

    [Test]
    public void ParseBed_MalformedLines_Throw()
    {
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedReads("chr1\t5\n"));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedReads("chr1\tx\t5\n"));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedReads("chr1\t1\t50\tn\t0\t?\n"));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedReads("chr1\t50\t50\n"));
        Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedReads("# only a comment\n"));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.ParseBedReads((string)null!));
    }

    [Test]
    public void ParseBedpe_MeanFragmentLength_AndErrors()
    {
        var parsed = EpigeneticsAnalyzer.ParseBedpeFragments("# header\nchr1\t10\t110\nchr1\t20\t170\tignored\n");
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[] { new ReadInterval("chr1", 10, 110), new ReadInterval("chr1", 20, 170) }));
            Assert.That(parsed.TagSize, Is.EqualTo(125));
            Assert.That(parsed.PairedEnd, Is.True);
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedpeFragments("chr1\t30\t30\n"));
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseBedpeFragments("chr1\t30\n"));
        });
    }

    [Test]
    public void ParseSam_FlagsCigarAndReferenceSuffix()
    {
        // SAMParser.fw_parse_line: flags 4|256|512|2048 and improperly paired / mate-unmapped / second-of-pair reads are dropped;
        // a reverse read's 5' end is POS-1 + the M D N X = lengths of the CIGAR; the tag length is len(SEQ).
        string seq36 = new('A', 36);
        string sam = string.Join('\n',
            "@HD\tVN:1.6", "@SQ\tSN:chr1.fa\tLN:1000",
            $"a\t0\tchr1.fa\t101\t60\t36M\t*\t0\t0\t{seq36}\t*",
            $"b\t16\tchr1.fa\t201\t60\t10M3D10M5N16M\t*\t0\t0\t{seq36}\t*",
            $"c\t4\t*\t0\t0\t*\t*\t0\t0\t{seq36}\t*",
            $"d\t256\tchr1.fa\t301\t60\t36M\t*\t0\t0\t{seq36}\t*",
            $"e\t99\tchr1.fa\t401\t60\t36M\t=\t500\t140\t{seq36}\t*",
            $"f\t147\tchr1.fa\t501\t60\t36M\t=\t401\t-140\t{seq36}\t*",
            $"g\t65\tchr1.fa\t601\t60\t36M\t=\t700\t100\t{seq36}\t*",
            $"h\t16\tchr1.fa\t701\t60\t4S20M2I10X\t*\t0\t0\t{seq36}\t*",
            "");
        var parsed = EpigeneticsAnalyzer.ParseSamReads(sam);
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Reads, Is.EqualTo(new[]
            {
                new ReadInterval("chr1", 100, 136),
                new ReadInterval("chr1", 200 + 10 + 3 + 10 + 5 + 16 - 36, 200 + 10 + 3 + 10 + 5 + 16, true), // 5' end = 244
                new ReadInterval("chr1", 400, 436),                                                           // flag 99: first of a proper pair
                new ReadInterval("chr1", 700 + 20 + 10 - 36, 700 + 20 + 10, true),                           // M + X count, I and S do not
            }));
            Assert.That(parsed.TagSize, Is.EqualTo(36));
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamReads("a\t0\tchr1\t5\n"));
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamReads("@HD\tVN:1.6\n"));
        });
    }

    // Audit R3-A9 D1/D5: the 5' end of a reverse read comes from the canonical Core.Cigar (grammar of SAMv1 §1.4); a malformed CIGAR is
    // rejected instead of being scanned leniently. MACS3's SAM parser reads only the mapping fields, so a record that the strict SAMv1
    // reader (SequenceIO) refuses for its SEQ/QUAL (here a 1-base SEQ under a 36M CIGAR) is accepted: the call sites keep their own
    // field extraction and share only the CIGAR kernel.
    [Test]
    public void ParseSamReads_UsesCanonicalCigar_AndKeepsTheLenientMappingFieldRead()
    {
        const string reverse = "q\t16\tchr1\t101\t60\t10M2D26M\t*\t0\t0\tA\tI\n";
        Assert.Multiple(() =>
        {
            Assert.That(EpigeneticsAnalyzer.ParseSamReads(reverse).Reads.Single(), Is.EqualTo(new ReadInterval("chr1", 137, 138, true)));
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamReads(reverse.Replace("10M2D26M", "10M2Q26M")));
            Assert.Throws<FormatException>(() => EpigeneticsAnalyzer.ParseSamReads(reverse.Replace("10M2D26M", "10M2D26")));
            Assert.Throws<FormatException>(() => Seqeron.Genomics.IO.SequenceIO.ParseSamString(reverse).ToList());
        });
    }

    [Test]
    public void CallPeaks_ParsedReads_UsesFormatAndTagSize_AndRejectsMixedLayout()
    {
        var bed = EpigeneticsAnalyzer.ParseBedReads(string.Join('\n', Enumerable.Range(0, 40).Select(i => $"chr1\t{1000 + i}\t{1036 + i}\t.\t0\t+")));
        var bedpe = EpigeneticsAnalyzer.ParseBedpeFragments("chr1\t10\t210\n");
        var result = EpigeneticsAnalyzer.CallPeaks(bed, null, new PeakCallingOptions { NoModel = true, ExtensionSize = 100, EffectiveGenomeSize = 3000 });
        Assert.That(result.TagSize, Is.EqualTo(36));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CallPeaks(bed, bedpe));
    }
}
