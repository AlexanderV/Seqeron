// ONCO-FUSION-001 — from SAM records to the final list of events (review campaign 2026-09, B23, WP18 / A2-1).
// The expected values of the replay and of the worked example come from EXECUTING the whole program Arriba v2.5.1 (suhrig/arriba 02bfd7d, source/, unmodified, htslib 1.22.1, hat-trie 0.6.0) on SAM, GTF and FastA
// files. Data: TestData/Oncology/arriba_pipeline_oracle.txt.gz (harness18.cpp, run18.sh, select18.py next to it), read by ArribaPipelineOracle.cs. The table of the contig patterns is printed by the same harness.
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaPipeline_Tests
{
    // ------------------------------------------------------------------------------------------------ the executed original

    private static readonly Lazy<string[]> OracleLines = new(() =>
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaPipeline_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology.arriba_pipeline_oracle.txt.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        return reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries);
    });

    private static readonly Lazy<List<ArribaFindFusionsOracle.CaseResult>> OracleCases = new(() => ArribaPipelineOracle.Replay(OracleLines.Value).ToList());

    /// <summary>
    /// Only the command line, the genome and the lines of the input files are read from the oracle. Compared are, after reading, the counts of mapped and viral reads, names, coverage track and every alignment of the
    /// chimeric fragments; at the end the count of every stage, strandedness, fragment length, dummy genes, the filter of every fragment, and all fields and read lists of every event in the order of fusions_t.
    /// </summary>
    [Test]
    public void FromSamRecordsToTheLastFilter_EqualsArriba()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OracleCases.Value.SelectMany(c => c.Differences).Take(20), Is.Empty);
            Assert.That(OracleCases.Value, Has.Count.EqualTo(30));
            Assert.That(OracleCases.Value.SelectMany(c => c.Comparisons).GroupBy(c => c.Key).ToDictionary(g => g.Key, g => g.Sum(c => c.Value)), Is.EquivalentTo(new Dictionary<string, int>
            {
                ["COV"] = 598, ["DUMMY"] = 922, ["ERROR"] = 46, ["FRAG"] = 69318, ["FRAGS"] = 4, ["FUS"] = 42147, ["LENGTH"] = 29, ["LIST"] = 33823, ["MAPPED"] = 27, ["NAMES"] = 468,
                ["PAR"] = 162, ["READS"] = 27, ["RESULT"] = 54, ["STAGE"] = 2012, ["STRANDED"] = 25, ["VIRAL"] = 234, ["WARNINGS"] = 54
            }));
        });
    }

    [Test]
    public void PipelineOracle_CoversTheKindsOfInput()
    {
        IEnumerable<string> filters = Enum.GetValues<ArribaFilter>().Select(GetArribaFilterName);
        string[] onlyRecover = ["internal_tandem_duplication", "known_fusions", "spliced", "many_spliced", "genomic_support", "isoforms"]; // these do not discard anything
        Assert.That(OracleCases.Value.SelectMany(c => c.Effects).ToHashSet(), Is.SupersetOf(new[]
        {
            "single-end", "paired-end", "split read", "discordant mates", "tandem duplication", "multimapper", "fragment length", "strandedness no", "strandedness yes", "strandedness reverse", "confidence 0",
            "confidence 1", "confidence 2", "input CHIM", "input BLACK", "input KNOWN", "input SV", "input REPEAT", "error: could not find sequence of contig", "error: no normal reads found",
            "error: no split reads or discordant mates found", "read filter long_gap"
        }.Concat(filters.Except(onlyRecover).Except(["long_gap"]).Select(f => "event filter " + f))));
    }

    // ------------------------------------------------------------------------------------------------ the example of docs/algorithms/Oncology/Fusion_Gene_Detection.md

    /// <summary>The next number of a linear congruential generator.</summary>
    private static uint Next(ref uint x)
    {
        x = unchecked(x * 1103515245 + 12345);
        return x >> 16;
    }

    private static string RandomSequence(uint seed, int length)
    {
        var bases = new char[length];
        for (int i = 0; i < length; i++)
        {
            bases[i] = "ACGT"[(int)(Next(ref seed) & 3)];
        }

        return new string(bases);
    }

    /// <summary>The input: exon 2 of gene A on chr1 is joined to exon 2 of gene B on chr2; 20 read pairs cross the junction, 2 have a mate in each gene, 40 come from the normal transcripts.</summary>
    private static ((string, string)[] Assembly, string Gtf, string Sam) Example()
    {
        string[] g = ["", RandomSequence(1, 3000), RandomSequence(2, 3000)];
        string gtf = string.Concat(from c in new[] { 1, 2 }
                                   from start in c == 1 ? new[] { 501, 1001, 1501 } : [1801, 2201, 2601]
                                   let n = "AB"[c - 1]
                                   select $"chr{c}\tx\texon\t{start}\t{start + 199}\t.\t+\t.\tgene_id \"{n}\"; transcript_id \"{n}1\"; gene_name \"{n}\";\n");

        var sam = new List<string> { "@HD\tVN:1.4", "@SQ\tSN:chr1\tLN:3000", "@SQ\tSN:chr2\tLN:3000" };
        string Bases(int c, int start, int n) => g[c].Substring(start - 1, n);
        void Add(string name, int flag, int c, int start, string cigar, string sequence, string tags = "") => sam.Add($"{name}\t{flag}\tchr{c}\t{start}\t255\t{cigar}\t*\t0\t0\t{sequence}\t*{tags}");
        for (int a = 15; a < 27; a++) // the first mate crosses the junction: a bases of A, 50 - a of B
        {
            Add($"s{a}", 99, 2, 2201, $"{a}S{50 - a}M", Bases(1, 1201 - a, a) + Bases(2, 2201, 50 - a), $"\tSA:Z:chr1,{1201 - a},+,{a}M{50 - a}S,255,0;");
            Add($"s{a}", 147, 2, 2300 + a, "50M", Bases(2, 2300 + a, 50));
            Add($"s{a}", 2147, 1, 1201 - a, $"{a}M{50 - a}H", Bases(1, 1201 - a, a));
        }

        for (int a = 20; a < 28; a++) // the second mate crosses it
        {
            Add($"t{a}", 99, 1, 1020 + a, "50M", Bases(1, 1020 + a, 50));
            Add($"t{a}", 147, 1, 1201 - a, $"{a}M{50 - a}S", Bases(1, 1201 - a, a) + Bases(2, 2201, 50 - a), $"\tSA:Z:chr2,2201,-,{a}S{50 - a}M,255,0;");
            Add($"t{a}", 2195, 2, 2201, $"{a}H{50 - a}M", Bases(2, 2201, 50 - a));
        }

        foreach (int i in new[] { 1, 9 }) // one mate in each gene
        {
            Add($"d{i}", 97, 1, 1120 + i, "50M", Bases(1, 1120 + i, 50));
            Add($"d{i}", 145, 2, 2230 + i, "50M", Bases(2, 2230 + i, 50));
        }

        foreach (int i in Enumerable.Range(0, 40)) // the normal transcripts
        {
            (int c, int start) = (1 + i / 20, (i < 20 ? 1001 : 2201) + 3 * (i % 20));
            Add($"n{c}{i % 20}", 99, c, start, "50M", Bases(c, start, 50));
            Add($"n{c}{i % 20}", 147, c, start + 79, "50M", Bases(c, start + 79, 50));
        }

        return ([("chr1", g[1]), ("chr2", g[2])], gtf, string.Join('\n', sam));
    }

    /// <summary>Arriba has run on the same files (case 1000000 of the oracle); the numbers are those of its output.</summary>
    [Test]
    public void WorkedExample_FusionOfTwoGenes()
    {
        ((string, string)[] assembly, string gtf, string sam) = Example();
        ILookup<string, string> oracle = ArribaPipelineOracle.ByKind(OracleLines.Value.SkipWhile(l => l != "CASE 1000000"));
        Assert.Multiple(() =>
        {
            Assert.That(assembly.Select(c => $"{c.Item1} {c.Item2}"), Is.EqualTo(oracle["CONTIG"]));
            Assert.That(gtf.TrimEnd('\n').Split('\n'), Is.EqualTo(oracle["GTF"]));
            Assert.That(sam.Split('\n'), Is.EqualTo(oracle["SAM"]));
        });

        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF));
        ArribaRun run = RunArriba(assembly, genes, SequenceIO.ReadSam(new StringReader(sam)));

        ArribaFusionEvent fusion = run.Remaining.Single();
        Assert.Multiple(() =>
        {
            Assert.That((fusion.Gene1.Name, fusion.Gene2.Name), Is.EqualTo(("A", "B")));
            Assert.That((run.Reads.ContigNames[fusion.Contig1], fusion.Breakpoint1 + 1, run.Reads.ContigNames[fusion.Contig2], fusion.Breakpoint2 + 1), Is.EqualTo(("chr1", 1200, "chr2", 2201)));
            Assert.That((fusion.SplitReads1, fusion.SplitReads2, fusion.DiscordantMates), Is.EqualTo((8, 12, 2)));
            Assert.That((fusion.Spliced1, fusion.Spliced2, fusion.TranscriptStartsInGene1, fusion.Confidence), Is.EqualTo((true, true, true, ArribaConfidence.High)));
            Assert.That(fusion.EValue, Is.EqualTo(0.00161296222f));
            Assert.That(run.Discarded.Select(f => (f.Breakpoint1 + 1, f.Breakpoint2 + 1, f.Filter)),
                Is.EqualTo(new[] { (1178, 2239, ArribaFilter.RelativeSupport), (1170, 2231, ArribaFilter.RelativeSupport) }));
            Assert.That(run.Stages.Select(s => $"{s.Name} {s.Count}"), Is.EqualTo(oracle["STAGE"]));
            Assert.That(run.Reads.MappedReads, Is.EqualTo(124));
        });
    }

    /// <summary>The two entry points are the same run.</summary>
    [Test]
    public void RunArriba_FromFragments_EqualsRunFromRecords()
    {
        ((string Name, string Sequence)[] assembly, string gtf, string sam) = Example();
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF));
        Dictionary<int, string> sequences = assembly.Select((c, i) => (c.Sequence, i)).ToDictionary(c => c.i, c => c.Sequence);
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(genes, assembly.Select(c => c.Name).ToArray(), sequences);
        ArribaChimericReads reads = ReadArribaChimericAlignments(annotation, sequences, SequenceIO.ReadSam(new StringReader(sam)));

        ArribaRun run = RunArriba(reads, annotation, sequences), other = RunArriba(assembly, genes, SequenceIO.ReadSam(new StringReader(sam)));

        Assert.Multiple(() =>
        {
            Assert.That(run.Stages, Is.EqualTo(other.Stages));
            Assert.That(run.Events.Select(e => (e.Breakpoint1, e.Breakpoint2, e.Filter, e.EValue)), Is.EqualTo(other.Events.Select(e => (e.Breakpoint1, e.Breakpoint2, e.Filter, e.EValue))));
            Assert.That(Assert.Throws<ArgumentException>(() => RunArriba(reads, annotation, sequences))!.Message, Does.Contain("earlier run")); // the stages have written into the fragments
        });
    }

    // ------------------------------------------------------------------------------------------------ is_interesting_contig

    // printed by harness18.cpp ("from18 match"), which calls the function of common.hpp
    [TestCase("1", "1", true)]
    [TestCase("10", "1", false)]
    [TestCase("chr1", "1", true)]
    [TestCase("1", "chr1", true)]
    [TestCase("chrM", "MT", true)]
    [TestCase("MT", "chrM", true)]
    [TestCase("M", "MT", true)]
    [TestCase("NC_001526.4", "AC_* NC_*", true)]
    [TestCase("NT_1", "AC_* NC_*", false)]
    [TestCase("X", "1 2\tX", true)]
    [TestCase("HLA*A", "HLA*", true)]
    [TestCase("aXbYc", "a*b*c", true)]
    [TestCase("aXbY", "a*b*c", false)]
    [TestCase("ab1", "*1", true)]
    [TestCase("abab", "*ab", false)] // the first "ab" counts, and it is not the end
    [TestCase("abc", "*b*", true)]
    [TestCase("", "*", true)]
    [TestCase("1", "", false)]
    [TestCase("", "1", false)]
    [TestCase("ab", "a**b", true)]
    [TestCase("ba", "a*", false)]
    [TestCase("1", "chr*", true)]
    public void IsArribaContigMatch_EqualsArriba(string contig, string patterns, bool expected)
    {
        Assert.That(IsArribaContigMatch(contig, patterns), Is.EqualTo(expected));
        Assert.That(IsArribaContigMatch(contig, patterns.Replace(' ', ',')), Is.EqualTo(expected)); // -i 1,2,X
    }

    [Test]
    public void IsArribaContigMatch_RandomPatterns_EqualArriba()
    {
        uint x = 1;
        int hits = 0;
        ulong hash = 14695981039346656037;
        int R(uint n) => (int)((Next(ref x) & 0x7FFF) % n);
        string Text(int length, string letters) => string.Concat(Enumerable.Range(0, length).Select(_ => letters[R((uint)letters.Length)]));
        for (int i = 0; i < 100000; i++)
        {
            string contig = Text(R(6), "ab");
            bool match = IsArribaContigMatch(contig, Text(1 + R(8), "aabb** "));
            hits += match ? 1 : 0;
            hash = unchecked((hash ^ (match ? '1' : '0')) * 1099511628211);
        }

        Assert.That((hits, hash), Is.EqualTo((26616, 1876348309467241037UL)));
    }

    // ------------------------------------------------------------------------------------------------ names and options

    /// <summary>The names in common.hpp, in the order of their numbers.</summary>
    [Test]
    public void GetArribaFilterName_EqualsArriba()
    {
        Assert.That(Enum.GetValues<ArribaFilter>().Order().Select(GetArribaFilterName), Is.EqualTo(
            ("|duplicates|inconsistently_clipped|homopolymer|read_through|same_gene|small_insert_size|long_gap|hairpin|multimappers|mismatches|mismappers|relative_support|intronic|non_coding_neighbors|"
            + "intragenic_exonic|internal_tandem_duplication|min_support|known_fusions|spliced|blacklist|end_to_end|in_vitro|merge_adjacent|select_best|marginal_read_through|short_anchor|no_coverage|many_spliced|"
            + "no_genomic_support|uninteresting_contigs|viral_contigs|top_expressed_viral_contigs|low_coverage_viral_contigs|genomic_support|isoforms|low_entropy|homologs").Split('|')));
        Assert.Throws<ArgumentOutOfRangeException>(() => GetArribaFilterName((ArribaFilter)99));
    }

    /// <summary>options.cpp, get_default_options.</summary>
    [Test]
    public void ArribaOptions_Defaults()
    {
        var o = new ArribaOptions();
        Assert.Multiple(() =>
        {
            Assert.That((o.InterestingContigs, o.ViralContigs), Is.EqualTo(("1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y AC_* NC_*", "AC_* NC_*")));
            Assert.That((o.TopViralContigs, o.ViralContigMinCoveredFraction, o.FragmentLength, o.MinReadThroughDistance, o.HomopolymerLength), Is.EqualTo((5, 0.05f, 200, 10000, 6)));
            Assert.That((o.MismatchPValueCutoff, o.MaxKmerContent, o.MaxItdLength, o.MinItdSupport, o.MinItdAlleleFraction, o.SubsamplingThreshold), Is.EqualTo((0.01f, 0.6f, 100, 10, 0.07f, 300)));
            Assert.That((o.MaxGenomicBreakpointDistance, o.ExonicFraction, o.MinSupport, o.EValueCutoff, o.HighExpressionQuantile), Is.EqualTo((100000, 0.33f, 2, 0.3f, 0.998f)));
            Assert.That((o.MinSplicedEvents, o.MinAnchorLength, o.MaxHomologIdentity, o.MaxMismapperFraction, o.ExternalDuplicateMarking), Is.EqualTo((4, 23, 0.3f, 0.8f, false)));
            Assert.That(o.Strandedness, Is.Null);
            Assert.That(o.DisabledFilters, Is.Empty);
            Assert.That(new[] { o.Blacklist, o.KnownFusions, o.StructuralVariants }, Is.All.Null);
        });
    }

    private static IEnumerable<TestCaseData> OptionsOutOfRange()
    {
        foreach (float f in new[] { -0.1f, 1.1f, float.NaN })
        {
            yield return new TestCaseData(new ArribaOptions { ViralContigMinCoveredFraction = f }, "ViralContigMinCoveredFraction");
            yield return new TestCaseData(new ArribaOptions { MismatchPValueCutoff = f }, "MismatchPValueCutoff");
            yield return new TestCaseData(new ArribaOptions { MaxKmerContent = f }, "MaxKmerContent");
            yield return new TestCaseData(new ArribaOptions { MinItdAlleleFraction = f }, "MinItdAlleleFraction");
            yield return new TestCaseData(new ArribaOptions { ExonicFraction = f }, "ExonicFraction");
            yield return new TestCaseData(new ArribaOptions { HighExpressionQuantile = f }, "HighExpressionQuantile");
            yield return new TestCaseData(new ArribaOptions { MaxHomologIdentity = f }, "MaxHomologIdentity");
            yield return new TestCaseData(new ArribaOptions { MaxMismapperFraction = f }, "MaxMismapperFraction");
        }

        yield return new TestCaseData(new ArribaOptions { EValueCutoff = -1 }, "EValueCutoff");
        yield return new TestCaseData(new ArribaOptions { TopViralContigs = 0 }, "TopViralContigs");
        yield return new TestCaseData(new ArribaOptions { FragmentLength = 0 }, "FragmentLength");
        yield return new TestCaseData(new ArribaOptions { MinReadThroughDistance = -1 }, "MinReadThroughDistance");
        yield return new TestCaseData(new ArribaOptions { HomopolymerLength = 1 }, "HomopolymerLength");
        yield return new TestCaseData(new ArribaOptions { MaxItdLength = 0 }, "MaxItdLength");
        yield return new TestCaseData(new ArribaOptions { MinItdSupport = 0 }, "MinItdSupport");
        yield return new TestCaseData(new ArribaOptions { SubsamplingThreshold = 0 }, "SubsamplingThreshold");
        yield return new TestCaseData(new ArribaOptions { SubsamplingThreshold = 32768 }, "SubsamplingThreshold");
        yield return new TestCaseData(new ArribaOptions { MaxGenomicBreakpointDistance = -1 }, "MaxGenomicBreakpointDistance");
        yield return new TestCaseData(new ArribaOptions { MinSupport = -1 }, "MinSupport");
        yield return new TestCaseData(new ArribaOptions { MinSplicedEvents = -1 }, "MinSplicedEvents");
        yield return new TestCaseData(new ArribaOptions { MinAnchorLength = -1 }, "MinAnchorLength");
        yield return new TestCaseData(new ArribaOptions { Strandedness = (ArribaStrandedness)9 }, "Strandedness");
    }

    /// <summary>The ranges that options.cpp accepts.</summary>
    [TestCaseSource(nameof(OptionsOutOfRange))]
    public void RunArriba_OptionOutOfRange_Throws(ArribaOptions options, string name)
    {
        ((string, string)[] assembly, string gtf, string sam) = Example();
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => RunArriba(assembly, genes, SequenceIO.ReadSam(new StringReader(sam)), options: options))!.ParamName, Is.EqualTo(name));
    }

    // ------------------------------------------------------------------------------------------------ records that Arriba refuses or ignores

    private static readonly string Genome = string.Concat(Enumerable.Range(0, 400).Select(i => "ACGT"[i * i / 7 % 4]));

    private static readonly SequenceIO.SamHeader Header = SequenceIO.ReadSam(new StringReader("@SQ\tSN:chr1\tLN:400\n@SQ\tSN:chr2\tLN:400")).Header;

    private static SequenceIO.SamRecord Record(string name, int flag, string contig, int position, string cigar, string? sequence = null) => new(name, flag, contig, position, 255, cigar, sequence ?? Genome[..30], "*");

    /// <summary>Two mates on different contigs.</summary>
    private static readonly SequenceIO.SamRecord[] Pair = [Record("pair", 65, "chr1", 100, "30M"), Record("pair", 129, "chr2", 200, "30M")];

    private static ArribaChimericReads Read(IEnumerable<SequenceIO.SamRecord> records, IEnumerable<SequenceIO.SamRecord>? chimeric = null, string gtf = "", Dictionary<int, string>? assembly = null)
    {
        assembly ??= new Dictionary<int, string> { [0] = Genome, [1] = Genome };
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF)), ["1", "2"], assembly);
        return ReadArribaChimericAlignments(annotation, assembly, (Header, records), chimeric is null ? null : (Header, chimeric));
    }

    [Test]
    public void ReadArribaChimericAlignments_DiscordantPair()
    {
        ArribaChimericReads reads = Read(Pair);
        Assert.Multiple(() =>
        {
            Assert.That(reads.Fragments.Single().Name, Is.EqualTo("pair,1"));
            Assert.That(reads.Fragments[0].Alignments.Select(a => (a.Contig, a.Start, a.End, a.ForwardStrand, a.IsFirstInPair)), Is.EqualTo(new[] { (0, 99, 128, true, true), (1, 199, 228, true, false) }));
            Assert.That((reads.MappedReads, reads.MalformedCount, reads.MissingHitIndexCount), Is.EqualTo((2UL, 0, 0)));
            Assert.That(reads.ContigNames, Is.EqualTo(new[] { "chr1", "chr2" }));
            Assert.That(reads.Contigs, Is.EqualTo(new[] { "1", "2" }));
        });
    }

    /// <summary><c>bam_endpos</c> of htslib: a record that covers no base of the contig counts as one base long.</summary>
    [Test]
    public void ReadArribaChimericAlignments_RecordWithoutAlignedBase_EndsWhereItStarts()
    {
        ArribaAlignment mate = Read([Pair[0] with { Cigar = "30S" }, Pair[1]]).Fragments[0].Alignments[0];
        Assert.That((mate.Start, mate.End), Is.EqualTo((99, 99)));
    }

    /// <summary>htslib marks a record as unmapped when it has no contig, a contig that the header lacks, no position or no CIGAR string.</summary>
    [Test]
    public void ReadArribaChimericAlignments_RecordsThatHtslibMarksAsUnmapped_AreIgnored()
    {
        SequenceIO.SamRecord[] unmapped =
        [
            Record("a", 0, "chr9", 100, "30M"), Record("b", 0, "*", 100, "30M"), Record("c", 0, "chr1", 0, "30M"), Record("d", 0, "chr1", 100, "*"), Record("e", 4, "chr1", 100, "30M"), Record("f", 73, "chr1", 100, "30M")
        ];
        Assert.That(Read([.. unmapped, .. Pair]).MappedReads, Is.EqualTo(2));
        Assert.That(Read(Pair, [.. unmapped[..5], .. Pair]).FragmentsPerFile, Is.EqualTo(new[] { 1, 1 })); // with -c the main file gives no discordant mates
    }

    [Test]
    public void ReadArribaChimericAlignments_InputWithoutReads_Throws()
    {
        static string Message(TestDelegate run) => Assert.Throws<ArgumentException>(run)!.Message;
        SequenceIO.SamRecord[] proper = [Record("n", 99, "chr1", 100, "30M"), Record("n", 147, "chr1", 200, "30M")];
        Assert.Multiple(() =>
        {
            Assert.That(Message(() => Read([])), Does.Contain("No read is mapped"));
            Assert.That(Message(() => Read(proper)), Does.Contain("no split reads"));
            Assert.That(Message(() => Read(proper, [])), Does.Contain("no split reads"));
            Assert.That(Message(() => Read(Pair, assembly: new Dictionary<int, string> { [0] = Genome })), Does.Contain("sequence of the contig 2 is missing"));
        });
    }

    [Test]
    public void ReadArribaChimericAlignments_MalformedRecord_Throws()
    {
        static string Message(TestDelegate run) => Assert.Throws<ArgumentException>(run)!.Message;
        const string Gene = "chr1\tx\texon\t50\t90\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";";
        Assert.Multiple(() =>
        {
            Assert.That(Message(() => Read([Pair[0] with { Sequence = "*" }, Pair[1]])), Does.Contain("pair,1 has no sequence"));
            Assert.That(Message(() => Read([Pair[0] with { Cigar = "29M" }, Pair[1]])), Does.Contain("different lengths"));
            Assert.That(Message(() => Read([Record("i", 0, "chr1", 80, "100N20M10S"), .. Pair], gtf: Gene)), Does.Contain("i,1 starts with an intron"));
        });
    }

    [Test]
    public void ReadArribaChimericAlignments_MissingHeaderOrRecords_Throws()
    {
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(BuildFusionGeneAnnotation([]), ["1", "2"]);
        var assembly = new Dictionary<int, string> { [0] = Genome, [1] = Genome };
        Assert.Multiple(() =>
        {
            Assert.That(Assert.Throws<ArgumentException>(() => ReadArribaChimericAlignments(annotation, assembly, (Header, null!)))!.ParamName, Is.EqualTo("alignments"));
            Assert.That(Assert.Throws<ArgumentException>(() => ReadArribaChimericAlignments(annotation, assembly, (Header, Pair), (null!, Pair)))!.ParamName, Is.EqualTo("chimericAlignments"));
            Assert.Throws<ArgumentNullException>(() => ReadArribaChimericAlignments(null!, assembly, (Header, Pair)));
            Assert.Throws<ArgumentNullException>(() => ReadArribaChimericAlignments(annotation, null!, (Header, Pair)));
        });
    }

    [Test]
    public void RunArriba_FragmentsOfAnotherAnnotation_Throws()
    {
        ArribaChimericReads reads = Read(Pair);
        ArribaGeneAnnotation other = BuildArribaGeneAnnotation(BuildFusionGeneAnnotation([]), ["2", "1"]);
        Assert.That(Assert.Throws<ArgumentException>(() => RunArriba(reads, other, new Dictionary<int, string> { [0] = Genome, [1] = Genome }))!.Message, Does.Contain("another annotation"));
    }
}
