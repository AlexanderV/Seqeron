// ASSEMBLY-DBG-001 F5100- - spades.py --ss with output files, --meta with a further library of any kind, merged reads (--merged / --pe<#>-m),
//   assembly_graph_after_simplification.gfa, --large-genome, the output directory of the HMM modes, the mismatch corrector.
// Sources (ablab/spades v3.15.5, read as text): spades_pipeline/{options_parser.py,support.py,options_storage.py,stages/spades_stage.py}, spades.py get_output_files,
//   projects/spades/{pipeline,pair_info_count,domain_graph}.cpp, common/stages/{construction,genomic_info_filler,ss_edge_split}.cpp, common/io/dataset_support/read_converter.cpp,
//   common/io/reads/binary_streams.cpp (BinaryUnmergingPairedStream), projects/corrector/dataset_processor.cpp, projects/hammer/hammer_tools.cpp.
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_r43_completeness_real.py -> TestData/Assembly/spades_f5100_completeness_real.jsonl.gz.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (F5100); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text.Json;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesCompleteness_F5100_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f5100_completeness_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"RealSpades_{n}"));

    private static JsonElement Row(string name) => Rows.Single(r => r.GetProperty("name").GetString() == name);

    private static List<string> Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var a) ? a.EnumerateArray().Select(x => x.GetString()!).ToList() : new List<string>();

    private sealed record Input(
        List<string> Reads, SpadesPairedLibrary Library, SpadesAssemblyMode Mode, int[]? KSizes, bool Careful, bool DisableRr, SpadesStrandSpecificity Strand,
        List<SpadesContigLibrary>? Contigs);

    private static Input Parse(JsonElement row)
    {
        var flags = Strings(row, "flags");
        string Value(string flag) => flags[flags.IndexOf(flag) + 1];
        var mode = flags.Contains("--rna") ? SpadesAssemblyMode.Rna
            : flags.Contains("--meta") || flags.Contains("--bio") ? SpadesAssemblyMode.Meta
            : flags.Contains("--corona") ? SpadesAssemblyMode.RnaViral
            : flags.Contains("--sc") ? SpadesAssemblyMode.SingleCell
            : flags.Contains("--plasmid") ? SpadesAssemblyMode.Plasmid
            : flags.Contains("--metaplasmid") ? SpadesAssemblyMode.MetaPlasmid
            : flags.Contains("--large-genome") ? SpadesAssemblyMode.LargeGenome
            : SpadesAssemblyMode.Default;
        var strand = !flags.Contains("--ss") ? SpadesStrandSpecificity.None : Value("--ss") == "rf" ? SpadesStrandSpecificity.Reverse : SpadesStrandSpecificity.Forward;
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var reads = new List<string>();
        for (int i = 0; i < r1.Count; i++) { reads.Add(r1[i]); reads.Add(r2[i]); }
        var single = Enumerable.Range(reads.Count, Strings(row, "single").Count).ToList();
        reads.AddRange(Strings(row, "single"));
        var merged = Enumerable.Range(reads.Count, Strings(row, "merged").Count).ToList();
        reads.AddRange(Strings(row, "merged"));
        var library = new SpadesPairedLibrary(300, 25)
        {
            Pairs = Enumerable.Range(0, r1.Count).Select(i => (2 * i, 2 * i + 1)).ToList(),
            SingleReadIndices = single.Count > 0 ? single : null,
            MergedReadIndices = merged.Count > 0 ? merged : null,
        };
        List<SpadesContigLibrary>? contigs = null;
        if (row.TryGetProperty("contigs", out var c))
        {
            var type = c.GetProperty("kind").GetString() switch
            {
                "trusted-contigs" => SpadesContigLibraryType.Trusted,
                "untrusted-contigs" => SpadesContigLibraryType.Untrusted,
                _ => SpadesContigLibraryType.Sanger,
            };
            contigs = new() { new SpadesContigLibrary(Strings(c, "sequences"), type) };
        }

        return new Input(reads, library, mode, flags.Contains("-k") ? Value("-k").Split(',').Select(int.Parse).ToArray() : null,
            flags.Contains("--careful"), flags.Contains("--disable-rr"), strand, contigs);
    }

    // domain_graph.dot vertex names are "{pathId}_{frame}_{n}[_rc]": path ids are the process-local counters of each program
    private static string Normalised(string file, string text)
        => file != "domain_graph.dot" ? text : string.Join('\n', Regex.Replace(text, "\\b\\d+_([012]_\\d+)", "P_$1").Split('\n').OrderBy(x => x, StringComparer.Ordinal));

    private static void AssertFiles(JsonElement row, IReadOnlyDictionary<string, string> actual)
    {
        var expected = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        Assert.That(actual.Keys.OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(expected.Keys.OrderBy(x => x, StringComparer.Ordinal)), "files");
        Assert.Multiple(() =>
        {
            foreach (var (file, text) in expected)
                Assert.That(Normalised(file, actual[file]), Is.EqualTo(Normalised(file, text)), file);
        });
    }

    private static IReadOnlyDictionary<string, string> Run(JsonElement row)
    {
        var input = Parse(row);
        if (row.TryGetProperty("models", out var models))
        {
            var matcher = Plan7SpadesDomainMatcher.FromTexts(new List<string> { models.GetString()! });
            var options = Strings(row, "flags").Contains("--bio") ? SpadesDomainOptions.Bio : SpadesDomainOptions.Default;
            return AssembleDeBruijnSpadesHmm(input.Reads, new[] { input.Library }, matcher, input.KSizes, input.Mode, options, input.Careful, outputFiles: true).Files!.Files;
        }

        if (row.TryGetProperty("q_r1", out _))
        {
            var r1 = Strings(row, "r1");
            var r2 = Strings(row, "r2");
            var single = Strings(row, "single");
            return AssembleDeBruijnSpadesCorrectedPaired(r1, Strings(row, "q_r1"), r2, Strings(row, "q_r2"), input.KSizes, new SpadesPairedLibrary(300, 25),
                single, Strings(row, "q_single"), careful: input.Careful, mode: input.Mode, outputFiles: true,
                mergedReads: Strings(row, "merged"), mergedQualities: Strings(row, "q_merged")).SpadesFiles!.Files;
        }

        var options2 = input.Strand == SpadesStrandSpecificity.None ? null : SpadesSimplificationOptions.ForMode(input.Mode) with { StrandSpecificity = input.Strand };
        return AssembleDeBruijnSpades(input.Reads, input.KSizes, careful: input.Careful, options: options2, pairedLibrary: input.Library, mode: input.Mode,
            disableRepeatResolution: input.DisableRr, contigLibraries: input.Contigs, outputFiles: true).SpadesFiles!.Files;
    }

    [TestCaseSource(nameof(Cases))]
    public void OutputFiles_EqualRealSpades(string name) => AssertFiles(Row(name), Run(Row(name)));

    [TestCase("rna_ssrf_1")]
    [TestCase("rna_ssfr_2")]
    public void RnaEntry_WithStrandAndOutputFiles_EqualsRealSpades(string name)
    {
        var row = Row(name);
        var input = Parse(row);
        var result = AssembleDeBruijnSpadesRna(input.Reads, new[] { input.Library }, input.KSizes, input.Strand, outputFiles: true);
        AssertFiles(row, result.Files!.Files);
        Assert.That(AssembleDeBruijnSpadesRna(input.Reads, new[] { input.Library }, input.KSizes, input.Strand).Files, Is.Null);
    }

    [Test]
    public void Meta_RefusesASecondFurtherLibrary_AsSpadesCore()
    {
        // MetaCompatibleLibraries: lib_count() > 2 -> "Sorry, current version of metaSPAdes can work either with single library (paired-end only) or ..."
        var input = Parse(Row("meta_trusted"));
        var two = new List<SpadesContigLibrary> { input.Contigs![0], new(input.Contigs[0].Contigs, SpadesContigLibraryType.Untrusted) };
        Assert.Throws<ArgumentException>(() => AssembleDeBruijnSpades(input.Reads, input.KSizes, pairedLibrary: input.Library, mode: SpadesAssemblyMode.Meta, contigLibraries: two));
    }

    [Test]
    public void MergedReads_DoNotCountInTheEstimatedReadLength()
    {
        var reads = new List<string> { new('A', 100), new('C', 100), new('G', 180) };
        var library = new SpadesPairedLibrary(300) { Pairs = new[] { (0, 1) }, MergedReadIndices = new[] { 2 } };
        Assert.Multiple(() =>
        {
            Assert.That(SpadesEstimatedReadLength(reads, new[] { library }), Is.EqualTo(100));
            Assert.That(SpadesRnaReadLength(reads, new[] { library }), Is.EqualTo(100));
            Assert.That(SpadesEstimatedReadLength(reads, new[] { library with { MergedReadIndices = null, SingleReadIndices = new[] { 2 } } }), Is.EqualTo(180));
        });
    }

    [Test]
    public void MergedReads_LibraryValidation()
    {
        var reads = new List<string> { new('A', 100), new('C', 100), new('G', 180) };
        var library = new SpadesPairedLibrary(300) { Pairs = new[] { (0, 1) }, MergedReadIndices = new[] { 2 } };
        void Assemble(SpadesPairedLibrary l) => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: l);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Assemble(library with { Pairs = null }), "explicit pairs");
            Assert.Throws<ArgumentException>(() => Assemble(library with { Pairs = Array.Empty<(int, int)>() }), "merged reads only (spades-core: failed to determine read length)");
            // --hqmp has no -m on the command line, but a dataset-YAML hq-mate-pairs library takes "merged reads" (F5900, real row merged_hqmp); alone they are refused
            Assert.Throws<ArgumentException>(() => Assemble(library with { Type = SpadesLibraryType.HighQualityMatePairs, Pairs = Array.Empty<(int, int)>() }), "hq-mate-pairs of merged reads only");
            Assert.Throws<ArgumentException>(() => Assemble(library with { MergedReadIndices = new[] { 1 } }), "a mate");
            Assert.Throws<ArgumentOutOfRangeException>(() => Assemble(library with { MergedReadIndices = new[] { 3 } }));
        });
    }

    [Test]
    public void Corrector_DoesNotAlignMergedReads()
    {
        // dataset_processor.cpp aligns paired_begin / interlaced_begin / single_begin only
        var random = new Random(5);
        var genome = new string(Enumerable.Range(0, 600).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var variant = genome.ToCharArray();
        variant[300] = variant[300] == 'A' ? 'C' : 'A';
        var reads = new List<string>();
        for (int p = 0; p + 100 <= genome.Length; p += 10) reads.Add(genome.Substring(p, 100));
        var single = Enumerable.Range(0, reads.Count).ToList();
        for (int p = 210; p <= 290; p++) reads.Add(new string(variant, p, 100));
        var merged = Enumerable.Range(single.Count, reads.Count - single.Count).ToList();
        var library = new SpadesPairedLibrary(300) { Pairs = Array.Empty<(int, int)>(), SingleReadIndices = single, MergedReadIndices = merged };
        var draft = new[] { genome };
        var onlyVariant = new SpadesPairedLibrary(300) { Pairs = Array.Empty<(int, int)>(), SingleReadIndices = merged };
        Assert.Multiple(() =>
        {
            Assert.That(CorrectSpadesContigMismatches(draft, reads, new[] { library })[0], Is.EqualTo(genome), "merged reads do not vote");
            Assert.That(CorrectSpadesContigMismatches(new[] { new string(variant) }, reads, new[] { library })[0], Is.EqualTo(genome), "only the single reads vote");
            Assert.That(CorrectSpadesContigMismatches(draft, reads, new[] { onlyVariant })[0], Is.EqualTo(new string(variant)), "the same reads as single reads do vote");
        });
    }

    [Test]
    public void BayesHammer_KeepsMergedReadsApart()
    {
        var row = Row("hammer_default_1");
        var merged = Strings(row, "merged");
        var result = CorrectReadsBayesHammerLibraries(new[]
        {
            new BayesHammerLibrary(Strings(row, "r1"), Strings(row, "q_r1"), Strings(row, "r2"), Strings(row, "q_r2")) { MergedReads = merged, MergedQualities = Strings(row, "q_merged") },
        })[0];
        Assert.Multiple(() =>
        {
            Assert.That(result.MergedReads, Is.Not.Empty.And.Count.LessThanOrEqualTo(merged.Count));
            Assert.That(result.GetAllReads(), Has.Count.EqualTo(result.LeftReads.Count + result.RightReads.Count + result.SingleReads.Count + result.MergedReads.Count));
        });
    }
}
