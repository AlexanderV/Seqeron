// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit R2-A5.3) — the Bismark aligner options beyond the end-to-end defaults: --local (single-end and paired-end),
// --non_bs_mm (XA/XB), --ambig_bam, the --un / --ambiguous read routing and --phred64-quals.
// Oracles (TestData/Epigenetics), all `bismark` v0.24.2 + bowtie2 2.5.2 on the genome of bismark_aligner_genome.fa:
//   bismark_local_oracle.tsv / bismark_local_calls_oracle.tsv            — `bismark --bowtie2 --local` on the 300 single-end reads (nd, d, pb) and the methylation extractor on its SAM;
//   bismark_pairs_local_oracle.tsv / bismark_pairs_local_calls_oracle.tsv — `bismark --bowtie2 --local -1 -2` on the 359 read pairs.
//   bismark_options_oracle.tsv — `--un` routing, `--non_bs_mm` XA/XB, the `--ambig_bam` records (samtools view of the BAM) and a `--phred64-quals` run, single-end and paired.
// Source: Krueger & Andrews (2011) Bioinformatics 27:1571 (Bismark); Langmead & Salzberg (2012) Nat Methods 9:357 (Bowtie 2).

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteAlignmentOptions = EpigeneticsAnalyzer.BisulfiteAlignmentOptions;
using BisulfiteAlignmentStatus = EpigeneticsAnalyzer.BisulfiteAlignmentStatus;
using BisulfiteGenome = EpigeneticsAnalyzer.BisulfiteGenome;
using BisulfiteLibrary = EpigeneticsAnalyzer.BisulfiteLibrary;
using BisulfitePairInput = EpigeneticsAnalyzer.BisulfitePairInput;
using BisulfiteReadInput = EpigeneticsAnalyzer.BisulfiteReadInput;

[TestFixture]
public class EpigeneticsAnalyzer_BisulfiteAlignmentOptions_Tests
{
    private static string Resource(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_BisulfiteAlignmentOptions_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static List<string[]> Rows(string name) =>
        Resource(name).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).ToList();


    private static readonly Lazy<BisulfiteGenome> _genomeLazy = new(BuildGenome, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static BisulfiteGenome Genome() => _genomeLazy.Value;

    private static BisulfiteGenome BuildGenome()
    {
        var chromosomes = new List<KeyValuePair<string, string>>();
        string? name = null;
        var sb = new System.Text.StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) chromosomes.Add(new(name, sb.ToString()));
                name = line[1..].Trim();
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }
        chromosomes.Add(new(name!, sb.ToString()));
        return new BisulfiteGenome(chromosomes);
    }

    private static readonly Lazy<IReadOnlyList<BisulfiteReadInput>> _readsLazy = new(BuildReads, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static IReadOnlyList<BisulfiteReadInput> Reads() => _readsLazy.Value;

    private static IReadOnlyList<BisulfiteReadInput> BuildReads()
    {
        var lines = Resource("bismark_aligner_reads.fq").Split('\n');
        var reads = new List<BisulfiteReadInput>();
        for (int i = 0; i + 3 < lines.Length; i += 4)
            reads.Add(new BisulfiteReadInput(lines[i][1..], lines[i + 1], lines[i + 3]));
        return reads;
    }

    private static readonly Lazy<IReadOnlyList<BisulfitePairInput>> _pairsLazy = new(BuildPairs, System.Threading.LazyThreadSafetyMode.ExecutionAndPublication);
    private static IReadOnlyList<BisulfitePairInput> Pairs() => _pairsLazy.Value;

    private static IReadOnlyList<BisulfitePairInput> BuildPairs()
    {
        var l1 = Resource("bismark_pairs_reads_1.fq").Split('\n');
        var l2 = Resource("bismark_pairs_reads_2.fq").Split('\n');
        var pairs = new List<BisulfitePairInput>();
        for (int i = 0; i + 3 < l1.Length; i += 4)
            pairs.Add(new BisulfitePairInput(l1[i][1..], l1[i + 1], l2[i + 1], l1[i + 3], l2[i + 3]));
        return pairs;
    }

    private static BisulfiteLibrary Library(string mode) => mode switch
    {
        "nd" => BisulfiteLibrary.NonDirectional,
        "pb" => BisulfiteLibrary.Pbat,
        _ => BisulfiteLibrary.Directional,
    };

    private static string StatusName(BisulfiteAlignmentStatus s) => s switch
    {
        BisulfiteAlignmentStatus.Unique => "unique",
        BisulfiteAlignmentStatus.Ambiguous => "ambiguous",
        BisulfiteAlignmentStatus.Unaligned => "unaligned",
        _ => "nocontext",
    };

    // --- --local, single-end ---------------------------------------------------------------------------------------------------------

    [TestCase("nd", 210, 44, 42, 4)]
    [TestCase("d", 144, 31, 122, 3)]
    [TestCase("pb", 91, 16, 192, 1)]
    public void Local_SingleEnd_EqualsBismarkLocalMode(string mode, int unique, int ambiguous, int unaligned, int noContext)
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), new BisulfiteAlignmentOptions { Library = Library(mode), Local = true });
        var rows = Rows("bismark_local_oracle.tsv").Where(r => r[0] == mode).ToList();
        Assert.That(rows, Has.Count.EqualTo(300));

        var mismatches = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var o = rows[i];
            var a = alignments[i];
            if (o[2] == "nocontext")
            {
                if (a.Status != BisulfiteAlignmentStatus.ContextUnavailable) mismatches.Add($"{o[1]}: expected nocontext, got {StatusName(a.Status)}");
                continue;
            }
            string actual = a.Status == BisulfiteAlignmentStatus.Unique
                ? $"unique|{a.Chromosome}|{a.Position + 1}|{a.Strand}|{a.Cigar}|{a.Score}|{a.SecondBestScore?.ToString() ?? "NA"}|{a.Mapq}"
                : StatusName(a.Status);
            string expected = o[2] == "unique" ? $"unique|{o[3]}|{o[4]}|{o[5]}|{o[6]}|{o[7]}|{o[8]}|{o[9]}" : o[2];
            if (actual != expected) mismatches.Add($"{o[1]}: expected {expected}, got {actual}");
        }
        Assert.That(mismatches, Is.Empty, mismatches.Count + " differences:\n" + string.Join("\n", mismatches.Take(12)));

        var report = EpigeneticsAnalyzer.SummarizeBisulfiteAlignments(alignments);
        Assert.That((report.UniqueBest - report.ContextUnavailable, report.Ambiguous, report.Unaligned, report.ContextUnavailable), Is.EqualTo((unique, ambiguous, unaligned, noContext)));
    }

    [Test]
    public void Local_SingleEnd_CorpusHasSoftClipsAndTheLocalMapqTable()
    {
        var unique = Rows("bismark_local_oracle.tsv").Where(r => r[0] == "nd" && r[2] == "unique").ToList();
        Assert.Multiple(() =>
        {
            Assert.That(unique.Count(r => r[6].Contains('S')), Is.GreaterThanOrEqualTo(15), "soft-clipped local alignments");
            Assert.That(unique.Count(r => r[8] != "NA"), Is.GreaterThanOrEqualTo(30), "reads with a second-best score");
            Assert.That(unique.Select(r => r[9]).Distinct().Count(), Is.GreaterThanOrEqualTo(15), "distinct local MAPQ values");
        });
    }

    [TestCase("nd")]
    [TestCase("d")]
    [TestCase("pb")]
    public void Local_SingleEnd_CallsEqualBismarkMethylationExtractor(string mode)
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), new BisulfiteAlignmentOptions { Library = Library(mode), Local = true });
        AssertCalls(EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(Genome(), alignments), "bismark_local_calls_oracle.tsv", mode);
    }

    private static void AssertCalls(IReadOnlyDictionary<string, IReadOnlyList<EpigeneticsAnalyzer.MethylationSite>> sites, string oracle, string mode)
    {
        var expected = Rows(oracle).Where(r => r[0] == mode)
            .ToDictionary(r => (r[1], int.Parse(r[2], CultureInfo.InvariantCulture), r[3]), r => $"{r[4]}:{r[5]}");
        var actual = new Dictionary<(string, int, string), string>();
        foreach (var (chromosome, list) in sites)
        {
            foreach (var s in list)
                actual[(chromosome, s.Position + 1, s.Type.ToString())] = $"{(int)Math.Round(s.MethylationLevel * s.Coverage)}:{s.Coverage}";
        }
        var wrong = expected.Where(kv => !actual.TryGetValue(kv.Key, out var v) || v != kv.Value).Select(kv => $"{kv.Key}: expected {kv.Value}, got {(actual.TryGetValue(kv.Key, out var v2) ? v2 : "none")}").ToList();
        var extra = actual.Keys.Where(k => !expected.ContainsKey(k)).Select(k => $"{k}: unexpected {actual[k]}").ToList();
        Assert.That(wrong.Concat(extra), Is.Empty, $"{wrong.Count} wrong, {extra.Count} extra:\n" + string.Join("\n", wrong.Concat(extra).Take(12)));
        Assert.That(expected.Values.Sum(v => int.Parse(v.Split(':')[1], CultureInfo.InvariantCulture)), Is.GreaterThan(300), "calls compared");
    }

    // --- --local, paired-end ---------------------------------------------------------------------------------------------------------

    [TestCase("nd", 271, 30, 48, 10)]
    [TestCase("d", 191, 22, 141, 5)]
    [TestCase("pb", 97, 8, 249, 5)]
    public void Local_PairedEnd_EqualsBismarkLocalMode(string mode, int unique, int ambiguous, int unaligned, int noContext)
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), new BisulfiteAlignmentOptions { Library = Library(mode), Local = true });
        var rows = Rows("bismark_pairs_local_oracle.tsv").Where(r => r[0] == mode).ToList();
        Assert.That(rows, Has.Count.EqualTo(359));

        var mismatches = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var o = rows[i];
            var a = alignments[i];
            if (o[2] == "nocontext")
            {
                if (a.Status != BisulfiteAlignmentStatus.ContextUnavailable) mismatches.Add($"{o[1]}: expected nocontext, got {StatusName(a.Status)}");
                continue;
            }
            string actual = a.Status == BisulfiteAlignmentStatus.Unique
                ? $"unique|{a.Chromosome}|{a.Position1 + 1}|{a.Position2 + 1}|{a.Strand}|{a.Cigar1}|{a.Cigar2}|{a.Score1}|{a.Score2}|{a.SecondBestScoreSum?.ToString() ?? "NA"}|{a.Mapq}"
                : StatusName(a.Status);
            string expected = o[2] == "unique" ? $"unique|{o[3]}|{o[4]}|{o[5]}|{o[6]}|{o[7]}|{o[8]}|{o[9]}|{o[10]}|{o[12]}|{o[13]}" : o[2];
            if (actual != expected) mismatches.Add($"{o[1]}: expected {expected}, got {actual}");
        }
        Assert.That(mismatches, Is.Empty, mismatches.Count + " differences:\n" + string.Join("\n", mismatches.Take(12)));

        var report = EpigeneticsAnalyzer.SummarizeBisulfitePairAlignments(alignments);
        Assert.That((report.UniqueBest - report.ContextUnavailable, report.Ambiguous, report.Unaligned, report.ContextUnavailable), Is.EqualTo((unique, ambiguous, unaligned, noContext)));
    }

    [TestCase("nd")]
    [TestCase("d")]
    [TestCase("pb")]
    public void Local_PairedEnd_CallsEqualBismarkMethylationExtractor(string mode)
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), new BisulfiteAlignmentOptions { Library = Library(mode), Local = true });
        AssertCalls(EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairAlignments(Genome(), alignments), "bismark_pairs_local_calls_oracle.tsv", mode);
    }

    // --- --non_bs_mm, --ambig_bam, --un / --ambiguous, --phred64-quals --------------------------------------------------------------

    private static List<string[]> Options(string kind) => Rows("bismark_options_oracle.tsv").Where(r => r[0] == kind).ToList();

    [Test]
    public void NonBsMm_SingleEnd_EqualsBismarkXaTag()
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var expected = Options("xa_se").ToDictionary(r => r[1], r => int.Parse(r[2], CultureInfo.InvariantCulture));
        var unique = alignments.Where(a => a.Status == BisulfiteAlignmentStatus.Unique).ToList();
        Assert.That(unique.Select(a => a.ReadName), Is.EquivalentTo(expected.Keys));
        var wrong = unique.Where(a => a.NonBisulfiteMismatches != expected[a.ReadName]).Select(a => $"{a.ReadName}: expected {expected[a.ReadName]}, got {a.NonBisulfiteMismatches}").ToList();
        Assert.That(wrong, Is.Empty, string.Join("\n", wrong.Take(10)));
        Assert.That(expected.Values.Distinct().Count(), Is.GreaterThanOrEqualTo(4), "several mismatch counts, gapped reads included");
        Assert.That(alignments.Where(a => a.Status != BisulfiteAlignmentStatus.Unique && a.Status != BisulfiteAlignmentStatus.ContextUnavailable).All(a => a.NonBisulfiteMismatches is null));
    }

    [Test]
    public void NonBsMm_PairedEnd_EqualsBismarkXaXbTags()
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var expected = Options("xa_pe").ToDictionary(r => r[1], r => (int.Parse(r[2], CultureInfo.InvariantCulture), int.Parse(r[3], CultureInfo.InvariantCulture)));
        var unique = alignments.Where(a => a.Status == BisulfiteAlignmentStatus.Unique).ToList();
        Assert.That(unique.Select(a => a.PairName), Is.EquivalentTo(expected.Keys));
        var wrong = unique.Where(a => (a.NonBisulfiteMismatches1, a.NonBisulfiteMismatches2) != (expected[a.PairName].Item1, expected[a.PairName].Item2))
            .Select(a => $"{a.PairName}: expected {expected[a.PairName]}, got ({a.NonBisulfiteMismatches1}, {a.NonBisulfiteMismatches2})").ToList();
        Assert.That(wrong, Is.Empty, string.Join("\n", wrong.Take(10)));
    }

    [Test]
    public void NonBsMm_LocalMode_IsNotAvailable()
    {
        var a = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads().Take(20), new BisulfiteAlignmentOptions { Local = true });
        Assert.That(a.All(x => x.NonBisulfiteMismatches is null), "Bismark: --non_bs_mm is only available for end-to-end alignments");
    }

    [Test]
    public void AmbigBam_SingleEnd_RecordsEqualBismark()
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var expected = Options("ambig_se");
        var actual = alignments.Where(a => a.FirstAmbiguousAlignment is not null).ToList();
        Assert.That(actual.Select(a => a.ReadName), Is.EqualTo(expected.Select(r => r[1])));
        for (int i = 0; i < expected.Count; i++)
        {
            var o = expected[i];
            var r = actual[i].FirstAmbiguousAlignment!;
            Assert.That(actual[i].Status, Is.EqualTo(BisulfiteAlignmentStatus.Ambiguous));
            Assert.That(r.Mate2, Is.Null);
            Assert.That(
                $"{r.Mate1.Flag}|{r.Chromosome}|{r.Mate1.Position + 1}|{r.Mate1.Mapq}|{r.Mate1.Cigar}|{r.Mate1.TemplateLength}|{r.Mate1.Sequence}|{r.Mate1.Qualities}|{r.Mate1.Score}|{r.Mate1.SecondBestScore?.ToString() ?? "NA"}",
                Is.EqualTo(string.Join('|', o.Skip(2))), o[1]);
        }
        Assert.That(expected.Count, Is.GreaterThanOrEqualTo(30));
        Assert.That(alignments.Count(a => a.Status == BisulfiteAlignmentStatus.Ambiguous), Is.GreaterThan(expected.Count), "reads that tie across positions are not written to the ambiguous BAM");
    }

    [Test]
    public void AmbigBam_PairedEnd_RecordsEqualBismark()
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var expected = Options("ambig_pe");
        var actual = alignments.Where(a => a.FirstAmbiguousAlignment is not null).ToList();
        Assert.That(actual.Select(a => a.PairName), Is.EqualTo(expected.Where(r => r[2] == "1").Select(r => r[1])));
        var lines = new List<string>();
        foreach (var a in actual)
        {
            var r = a.FirstAmbiguousAlignment!;
            foreach (var m in new[] { r.Mate1, r.Mate2! })
                lines.Add($"{m.Flag}|{r.Chromosome}|{m.Position + 1}|{m.Mapq}|{m.Cigar}|{m.TemplateLength}|{m.Sequence}|{m.Qualities}|{m.Score}|{m.SecondBestScore?.ToString() ?? "NA"}");
        }
        Assert.That(lines, Is.EqualTo(expected.Select(r => string.Join('|', r.Skip(3)))));
    }

    [TestCase(true, true)]
    [TestCase(true, false)]
    [TestCase(false, true)]
    public void Routing_SingleEnd_EqualsBismarkUnFile(bool unmapped, bool ambiguous)
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), Reads(), new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var routing = EpigeneticsAnalyzer.RouteBisulfiteAlignments(alignments, unmapped, ambiguous);
        if (unmapped && !ambiguous)
        {
            // The oracle run had --un only: the unmapped file holds the unaligned and the ambiguous reads.
            Assert.That(routing.Unmapped.Select(i => alignments[i].ReadName), Is.EquivalentTo(Options("unmapped_se").Select(r => r[1])));
            Assert.That(routing.Ambiguous, Is.Empty);
        }
        else if (unmapped)
        {
            Assert.That(routing.Unmapped.Select(i => alignments[i].Status).Distinct(), Is.EqualTo(new[] { BisulfiteAlignmentStatus.Unaligned }));
            Assert.That(routing.Ambiguous.Select(i => alignments[i].Status).Distinct(), Is.EqualTo(new[] { BisulfiteAlignmentStatus.Ambiguous }));
        }
        else
        {
            Assert.That(routing.Unmapped, Is.Empty);
            Assert.That(routing.Ambiguous, Has.Count.EqualTo(alignments.Count(a => a.Status == BisulfiteAlignmentStatus.Ambiguous)));
        }
    }

    [Test]
    public void Routing_PairedEnd_EqualsBismarkUnFiles()
    {
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), Pairs(), new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional });
        var routing = EpigeneticsAnalyzer.RouteBisulfitePairAlignments(alignments, unmapped: true, ambiguous: false);
        Assert.That(routing.Unmapped.Select(i => alignments[i].PairName), Is.EquivalentTo(Options("unmapped_pe").Select(r => r[1])));
    }

    // Phred+64 qualities: the quality characters of the corpus shifted by 31 (Phred+33 -> Phred+64).
    private static string To64(string q) => new(q.Select(c => (char)(c + 31)).ToArray());

    [Test]
    public void Phred64_SingleEnd_EqualsBismarkPhred64Quals()
    {
        var reads = Reads().Select(r => r with { Qualities = To64(r.Qualities!) }).ToList();
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), reads,
            new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional, QualityEncoding = EpigeneticsAnalyzer.BisulfiteQualityEncoding.Phred64 });
        var rows = Options("p64_se");
        Assert.That(rows, Has.Count.EqualTo(300));
        var mismatches = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var o = rows[i];
            var a = alignments[i];
            if (o[2] == "nocontext")
            {
                if (a.Status != BisulfiteAlignmentStatus.ContextUnavailable)
                    mismatches.Add(o[1]);
                continue;
            }
            string actual = a.Status == BisulfiteAlignmentStatus.Unique
                ? $"unique|{a.Chromosome}|{a.Position + 1}|{a.Strand}|{a.Cigar}|{a.Score}|{a.SecondBestScore?.ToString() ?? "NA"}|{a.Mapq}" : StatusName(a.Status);
            string expected = o[2] == "unique" ? string.Join('|', o.Skip(2)) : o[2];
            if (actual != expected) mismatches.Add($"{o[1]}: expected {expected}, got {actual}");
        }
        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(10)));

        // The converted qualities reach the output reads as Phred+33: forward-orientation reads carry the input qualities, reverse ones the reversed string.
        var first = alignments.First(a => a.Status == BisulfiteAlignmentStatus.Unique);
        string original = Reads().First(r => r.Name == first.ReadName).Qualities!;
        Assert.That(first.Read!.Value.Qualities, Is.EqualTo(original).Or.EqualTo(new string(original.Reverse().ToArray())));
    }

    [Test]
    public void Phred64_PairedEnd_EqualsBismarkPhred64Quals()
    {
        var pairs = Pairs().Select(p => p with { Qualities1 = To64(p.Qualities1!), Qualities2 = To64(p.Qualities2!) }).ToList();
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), pairs,
            new BisulfiteAlignmentOptions { Library = BisulfiteLibrary.NonDirectional, QualityEncoding = EpigeneticsAnalyzer.BisulfiteQualityEncoding.Phred64 });
        var rows = Options("p64_pe");
        Assert.That(rows, Has.Count.EqualTo(359));
        var mismatches = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var o = rows[i];
            var a = alignments[i];
            if (o[2] == "nocontext")
            {
                if (a.Status != BisulfiteAlignmentStatus.ContextUnavailable)
                    mismatches.Add(o[1]);
                continue;
            }
            string actual = a.Status == BisulfiteAlignmentStatus.Unique
                ? $"unique|{a.Chromosome}|{a.Position1 + 1}|{a.Position2 + 1}|{a.Strand}|{a.Cigar1}|{a.Cigar2}|{a.Score1}|{a.Score2}|{a.SecondBestScoreSum?.ToString() ?? "NA"}|{a.Mapq}" : StatusName(a.Status);
            string expected = o[2] == "unique" ? $"unique|{o[3]}|{o[4]}|{o[5]}|{o[6]}|{o[7]}|{o[8]}|{o[9]}|{o[10]}|{o[12]}|{o[13]}" : o[2];
            if (actual != expected) mismatches.Add($"{o[1]}: expected {expected}, got {actual}");
        }
        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(10)));
    }

    [Test]
    public void Phred64_QualityBelowTheOffset_Throws()
    {
        var read = new BisulfiteReadInput("r", "ACGTACGTACGTACGTACGTACGTACGT", new string('5', 28));
        // R5-A9.2: the conversion is QualityScoreAnalyzer.ConvertEncoding, whose ArgumentOutOfRangeException (an ArgumentException) is what surfaces.
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), [read],
            new BisulfiteAlignmentOptions { QualityEncoding = EpigeneticsAnalyzer.BisulfiteQualityEncoding.Phred64 }));
    }

    // --- option validation ---------------------------------------------------------------------------------------------------------

    [Test]
    public void ScoreMin_FunctionTypeMustMatchTheMode()
    {
        var read = new BisulfiteReadInput("r", "ACGTACGTACGTACGTACGTACGTACGT");
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), [read], new BisulfiteAlignmentOptions { ScoreMin = new Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction('G', 20, 8) }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), [read], new BisulfiteAlignmentOptions { Local = true, ScoreMin = new Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction('L', 0, -0.2) }));
            Assert.DoesNotThrow(() => EpigeneticsAnalyzer.AlignBisulfiteReads(Genome(), [read], new BisulfiteAlignmentOptions { Local = true, ScoreMin = new Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction('G', 20, 8) }));
        });
    }

    [Test]
    public void PairedOptions_FragmentLimitsAreValidatedAndEnforced()
    {
        var pair = Pairs()[0];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), [pair], new BisulfiteAlignmentOptions { MaxFragmentLength = 2000 }), "-X must stay below the spacer");
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), [pair], new BisulfiteAlignmentOptions { MinFragmentLength = 600 }));
            Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.AlignBisulfiteReadPairs(Genome(), [pair], new BisulfiteAlignmentOptions { MinFragmentLength = -1 }));
            Assert.Catch<ArgumentException>(() => new BisulfiteGenome([new KeyValuePair<string, string>("a", "ACGT"), new KeyValuePair<string, string>("b", "ACGT")], 0));
        });
    }
}
