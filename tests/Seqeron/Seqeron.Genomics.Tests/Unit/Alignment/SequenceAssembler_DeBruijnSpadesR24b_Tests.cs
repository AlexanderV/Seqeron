// ASSEMBLY-DBG-001 R24b (F2220-F2223) - SPAdes repeat resolution with single reads (spades.py -s) and reads with N, real spades.py 3.15.5 (apt) as oracle.
//  F2220: AssembleDeBruijnSpades / AssembleDeBruijnSpadesPathExtend without a paired library return contigs.fasta / scaffolds.fasta of spades.py -s (single-read PathExtend); no silent empty result.
//  F2221: every read is cut to its longest A/C/G/T stretch (io::LongestValidWrap).   F2222: the cut lengths enter the insert size and the paired index (PairedRead::distance).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R24b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src/common (modules/alignment/{long_read_mapper.cpp,sequence_mapper.hpp}, modules/path_extend/{extension_chooser.hpp,path_extenders.cpp},
//         io/reads/longest_valid_wrapper.hpp, paired_info/is_counter.hpp, io/reads/paired_read.hpp) and projects/spades/{pair_info_count,repeat_resolving}.cpp, read as text.
// Oracle: tools/review/oracles/B10/spades_single_real.py.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR24b_Tests
{
    private static List<string> CanonicalSorted(IEnumerable<string> seqs)
        => seqs.Select(s => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static string[] Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var a) && a.ValueKind == JsonValueKind.Array ? a.EnumerateArray().Select(x => x.GetString()!).ToArray() : Array.Empty<string>();

    /// <summary>The port's call for one spades.py command line: BayesHammer unless --only-assembler, then contigs.fasta / scaffolds.fasta.</summary>
    private static SpadesPathExtendResult Run(JsonElement row)
    {
        IReadOnlyList<string> reads = Strings(row, "reads");
        var libraries = new List<SpadesPairedLibrary>();
        var left = Strings(row, "r1");
        if (left.Length > 0)
        {
            var right = Strings(row, "r2");
            int n = left.Length;
            reads = left.Concat(right).Concat(reads).ToList();
            bool hq = row.TryGetProperty("hq", out _);       // --hqmp1-1 --hqmp1-2 --hqmp1-rf -s
            libraries.Add(new SpadesPairedLibrary(row.GetProperty("ins").GetDouble(), 10, hq ? SpadesLibraryOrientation.ReverseForward : SpadesLibraryOrientation.ForwardReverse,
                Enumerable.Range(0, n).Select(i => (i, n + i)).ToList(), hq ? SpadesLibraryType.HighQualityMatePairs : SpadesLibraryType.PairedEnd));
        }

        if (row.GetProperty("hammer").GetBoolean())
            reads = CorrectReadsBayesHammer(reads, Strings(row, "quals")).GetAllReads();

        var mode = row.GetProperty("mode").GetString() switch { "isolate" => SpadesAssemblyMode.Isolate, "sc" => SpadesAssemblyMode.SingleCell, _ => SpadesAssemblyMode.Default };
        int[]? ks = row.GetProperty("k").ValueKind == JsonValueKind.Null ? null : row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
        if (ks != null)
            ks = SpadesDriverKSizes(ks, SpadesEstimatedReadLength(reads, libraries), mode == SpadesAssemblyMode.SingleCell).ToArray();
        return AssembleDeBruijnSpadesPathExtend(reads, ks, libraries, careful: row.GetProperty("careful").GetBoolean(), mode: mode);
    }

    private static List<int> Mismatches(List<JsonElement> rows)
    {
        var bad = new System.Collections.Concurrent.ConcurrentBag<int>();
        Parallel.ForEach(rows, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, row =>
        {
            var got = Run(row);
            bool equal = CanonicalSorted(got.Contigs.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(Strings(row, "contigs")));
            if (row.GetProperty("scaffolds").ValueKind != JsonValueKind.Null)
                equal &= CanonicalSorted(got.Scaffolds.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(Strings(row, "scaffolds")));
            if (!equal) bad.Add(row.GetProperty("seed").GetInt32());
        });
        return bad.OrderBy(x => x).ToList();
    }

    [Test]
    public void SingleReadRepeatResolution_RealBinaryRows_ContigsAndScaffoldsEqual()
    {
        var rows = R11.ResourceRows("spades_r24b_single_real.jsonl");
        Assert.That(rows.Count(r => Strings(r, "r1").Length == 0), Is.GreaterThanOrEqualTo(180), "corpus guard: single-read-only rows");
        Assert.That(rows.Count(r => r.GetProperty("hammer").GetBoolean()), Is.GreaterThanOrEqualTo(40), "corpus guard: rows without --only-assembler");
        Assert.That(rows.Count(r => Strings(r, "r1").Length > 0), Is.GreaterThanOrEqualTo(20), "corpus guard: -1 -2 -s rows");
        Assert.That(rows.Count(r => r.TryGetProperty("hq", out _)), Is.GreaterThanOrEqualTo(30), "corpus guard: --hqmp with -s rows (two libraries: single-read and mate-pair extenders)");

        // seed 1197 (two haplotypes) differed until R27a: MismatchCorrection now scans the strand of an edge pair that the reference meets first (lower vertex id)
        Assert.That(Mismatches(rows), Is.Empty);
    }

    [Test]
    public void ReadsWithN_RealBinaryRows_ContigsAndScaffoldsEqual()
    {
        var rows = R11.ResourceRows("spades_r24b_nread_real.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100), "corpus guard");
        Assert.That(rows.Count(r => Strings(r, "r1").Length > 0), Is.GreaterThanOrEqualTo(40), "corpus guard: paired rows");

        Assert.That(Mismatches(rows), Is.Empty);
    }

    // ------------------------------------------------------------------ hand-checked rules

    private static string Random(int seed, int n)
    {
        var r = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[r.Next(4)]).ToArray());
    }

    private static List<string> Tiled(string genome, int length, int step)
    {
        var reads = new List<string>();
        for (int i = 0; i + length <= genome.Length; i += step) reads.Add(genome.Substring(i, length));
        reads.Add(genome[^length..]);
        return reads;
    }

    [Test]
    public void SingleReads_SpanningARepeat_ResolveIt_AndDisableRepeatResolutionKeepsTheGraphEdges()
    {
        // two copies of a 40-base repeat, 100-base reads every 2 bases: every copy is spanned by reads, k = 21
        string repeat = Random(1, 40);
        string genome = Random(2, 200) + repeat + Random(3, 200) + repeat + Random(4, 200);
        var reads = Tiled(genome, 100, 2);

        var contigs = AssembleDeBruijnSpades(reads, new[] { 21 }).Contigs;
        var edges = AssembleDeBruijnSpades(reads, new[] { 21 }, disableRepeatResolution: true).Contigs;

        Assert.That(CanonicalSorted(contigs), Is.EqualTo(CanonicalSorted(new[] { genome })));
        Assert.That(edges, Has.Count.GreaterThan(1), "before_rr.fasta: the graph edges around the repeat");
    }

    [Test]
    public void SingleReads_WithoutRepeat_ReturnTheContig_NotAnEmptyResult()
    {
        string genome = Random(5, 300);
        var result = AssembleDeBruijnSpadesPathExtend(Tiled(genome, 60, 3), new[] { 21 }, Array.Empty<SpadesPairedLibrary>());

        Assert.That(CanonicalSorted(result.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(new[] { genome })));
        Assert.That(CanonicalSorted(result.Scaffolds.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(new[] { genome })));
    }

    [Test]
    public void PairedLibraryWithoutInsertSizeAndNoSingleReads_ReturnsBeforeRepeatResolution()
    {
        // both mates are the same strand: after the fr orientation they lie on the two strands, no insert size; RepeatResolution does not run
        string genome = Random(6, 400);
        var reads = Tiled(genome, 60, 3).SelectMany(r => new[] { r, r }).ToList();
        var result = AssembleDeBruijnSpadesPathExtend(reads, new[] { 21 }, new[] { new SpadesPairedLibrary(500) }, coverageBound: 0, meanCoverage: 0);
        var edges = AssembleDeBruijnSpades(reads, new[] { 21 }, coverageBound: 0, meanCoverage: 0, pairedLibrary: new SpadesPairedLibrary(500), disableRepeatResolution: true);

        Assert.That(result.Scaffolds, Is.Empty);
        Assert.That(edges.Contigs, Is.Not.Empty);
        Assert.That(CanonicalSorted(result.Contigs.Select(c => c.Sequence)), Is.EqualTo(CanonicalSorted(edges.Contigs)));
    }

    [Test]
    public void MatePairsOnly_TheMatesAreAlsoSingleReads_AndTheGenomeIsAssembled()
    {
        string genome = Random(9, 300);
        var reads = Tiled(genome, 60, 3);
        if (reads.Count % 2 != 0) reads.RemoveAt(0);
        var library = new SpadesPairedLibrary(200, 20, SpadesLibraryOrientation.ForwardReverse, null, SpadesLibraryType.HighQualityMatePairs);

        // R27a: spades.py accepts --hqmp1-* alone (HasOnlyMP); the real-binary rows are in SequenceAssembler_DeBruijnSpadesR27a_Tests
        Assert.That(CanonicalSorted(AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: library).Contigs), Is.EqualTo(CanonicalSorted(new[] { genome })));
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: library, disableRepeatResolution: true).Contigs, Is.Not.Empty);
    }

    [TestCase("ACGTNACGTACGN", "ACGTACG")]
    [TestCase("ACGNACG", "ACG")]                // equal lengths: the first stretch
    [TestCase("TTNACGRACGTACG.AC", "ACGTACG")]  // every other symbol ends a stretch
    [TestCase("acgtnNac", "ACGT")]
    [TestCase("NNNN", "")]
    [TestCase("", "")]
    public void LongestValidRead_IsTheLongestAcgtStretch(string read, string expected)
        => Assert.That(SpadesLongestValidRead(read), Is.EqualTo(expected));

    [Test]
    public void ReadsWithN_AssembleLikeTheirLongestStretches()
    {
        string genome = Random(7, 300);
        var reads = Tiled(genome, 60, 3);
        var withN = reads.Select(r => r + "N" + Random(8, 20)).ToList();

        Assert.That(AssembleDeBruijnSpades(withN, new[] { 21 }).Contigs, Is.EqualTo(AssembleDeBruijnSpades(reads, new[] { 21 }).Contigs));
    }
}
