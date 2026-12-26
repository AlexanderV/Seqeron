// ASSEMBLY-DBG-001 R27a (F2500-F2509) - the mismatch corrector of spades.py --careful, real spades.py 3.15.5 (apt) / spades-corrector-core + bwa 0.7.17 as oracle.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R27a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src/projects/corrector/{dataset_processor,contig_processor,interesting_pos_processor}.cpp, positional_read.hpp, variants_table.hpp,
//         common/io/sam/{sam_reader,read}.{hpp,cpp}, spades_pipeline/stages/correction_stage.py, configs/corrector/corrector.info, read as text.
// Oracle: tools/review/oracles/B10/spades_careful_real.py.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Throws = NUnit.Framework.Throws;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR27a_Tests
{
    private static List<string> CanonicalSorted(IEnumerable<string> seqs)
        => seqs.Select(s => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s)).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static string[] Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var a) && a.ValueKind == JsonValueKind.Array ? a.EnumerateArray().Select(x => x.GetString()!).ToArray() : Array.Empty<string>();

    private static SpadesPairedLibrary[] Pairs(int n, SpadesPairedLibrary library)
        => n == 0 ? Array.Empty<SpadesPairedLibrary>() : new[] { library with { Pairs = Enumerable.Range(0, n).Select(i => (i, n + i)).ToList() } };

    [Test]
    public void Corrector_RealSpadesCorrectorCoreRows_CorrectedContigsEqual()
    {
        var rows = R11.ResourceRows("spades_r27a_corrector_real.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(80), "corpus guard");
        int changed = 0, unpaired = 0;
        foreach (var row in rows)
        {
            var left = Strings(row, "left");
            var contigs = Strings(row, "contigs");
            var expected = Strings(row, "expected");
            var reads = left.Concat(Strings(row, "right")).Concat(Strings(row, "single")).ToList();

            var got = CorrectSpadesContigMismatches(contigs, reads, Pairs(left.Length, new SpadesPairedLibrary(300)), threads: 1);

            Assert.That(got.ToArray(), Is.EqualTo(expected), $"seed {row.GetProperty("seed").GetInt32()}");
            if (!contigs.SequenceEqual(expected)) changed++;
            if (left.Length == 0) unpaired++;
        }

        Assert.That(changed, Is.GreaterThanOrEqualTo(70), "corpus guard: rows the reference changes");
        Assert.That(unpaired, Is.GreaterThanOrEqualTo(5), "corpus guard: single-read libraries");
    }

    [Test]
    public void Careful_RealSpadesRows_FinalContigsAndScaffoldsEqual()
    {
        var rows = R11.ResourceRows("spades_r27a_careful_real.jsonl");
        Assert.That(rows.Count(r => !Strings(r, "contigs").SequenceEqual(Strings(r, "core_contigs"))), Is.GreaterThanOrEqualTo(10), "corpus guard: rows changed by the corrector");
        var bad = new System.Collections.Concurrent.ConcurrentBag<int>();
        Parallel.ForEach(rows, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, row =>
        {
            IReadOnlyList<string> reads = Strings(row, "reads");
            var left = Strings(row, "r1");
            var libraries = new List<SpadesPairedLibrary>();
            if (left.Length > 0)
            {
                reads = left.Concat(Strings(row, "r2")).Concat(reads).ToList();
                libraries.AddRange(Pairs(left.Length, new SpadesPairedLibrary(row.GetProperty("ins").GetDouble(), 10)));
            }

            if (row.GetProperty("hammer").GetBoolean())
                reads = CorrectReadsBayesHammer(reads, Strings(row, "quals")).GetAllReads();
            var mode = row.GetProperty("mode").GetString() == "sc" ? SpadesAssemblyMode.SingleCell : SpadesAssemblyMode.Default;
            int[]? ks = row.GetProperty("k").ValueKind == JsonValueKind.Null ? null : row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
            if (ks != null)
                ks = SpadesDriverKSizes(ks, SpadesEstimatedReadLength(reads, libraries), mode == SpadesAssemblyMode.SingleCell).ToArray();

            var paths = AssembleDeBruijnSpadesPathExtend(reads, ks, libraries, careful: true, mode: mode);
            var scaffolds = CorrectSpadesContigMismatches(paths.Scaffolds.Select(c => c.Sequence).ToList(), reads, libraries);
            var contigs = AssembleDeBruijnSpades(reads, ks, careful: true, pairedLibrary: libraries.Count > 0 ? libraries[0] : null, mode: mode).Contigs;

            bool equal = contigs.SequenceEqual(CanonicalSorted(Strings(row, "contigs")));
            if (row.GetProperty("scaffolds").ValueKind != JsonValueKind.Null)
                equal &= CanonicalSorted(scaffolds).SequenceEqual(CanonicalSorted(Strings(row, "scaffolds")));
            if (!equal) bad.Add(row.GetProperty("seed").GetInt32());
        });

        Assert.That(bad.OrderBy(x => x).ToArray(), Is.Empty);
    }

    [Test]
    public void MatePairOnlyDatasets_AndSeveralSingleReadLibraries_RealSpadesRows_ContigsAndScaffoldsEqual()
    {
        var rows = R11.ResourceRows("spades_r27a_libs_real.jsonl");
        Assert.That(rows.Count(r => r.GetProperty("kind").GetString()!.Contains("hqmp")), Is.GreaterThanOrEqualTo(25), "corpus guard: mate-pair-only datasets");
        Assert.That(rows.Count(r => r.GetProperty("kind").GetString() is "s" or "pes"), Is.GreaterThanOrEqualTo(18), "corpus guard: --s1 --s2 datasets");
        var bad = new System.Collections.Concurrent.ConcurrentBag<int>();
        Parallel.ForEach(rows, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, row =>
        {
            var reads = new List<string>();
            var libraries = new List<SpadesPairedLibrary>();
            foreach (var l in row.GetProperty("libs").EnumerateArray())
            {
                string type = l.GetProperty("type").GetString()!;
                int start = reads.Count;
                if (type == "s")
                {
                    var own = Strings(l, "reads");
                    reads.AddRange(own);
                    libraries.Add(SpadesPairedLibrary.Unpaired(Enumerable.Range(start, own.Length).ToList()));
                    continue;
                }

                var left = Strings(l, "r1");
                reads.AddRange(left);
                reads.AddRange(Strings(l, "r2"));
                libraries.Add(new SpadesPairedLibrary(l.GetProperty("ins").GetDouble(), 10, type == "pe" ? SpadesLibraryOrientation.ForwardReverse : SpadesLibraryOrientation.ReverseForward,
                    Enumerable.Range(0, left.Length).Select(i => (start + i, start + left.Length + i)).ToList(),
                    type == "pe" ? SpadesLibraryType.PairedEnd : type == "mp" ? SpadesLibraryType.MatePairs : SpadesLibraryType.HighQualityMatePairs));
            }

            int[]? ks = row.GetProperty("k").ValueKind == JsonValueKind.Null ? null : row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
            var got = AssembleDeBruijnSpadesPathExtend(reads, ks, libraries);
            bool equal = CanonicalSorted(got.Contigs.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(Strings(row, "contigs")));
            if (row.GetProperty("scaffolds").ValueKind != JsonValueKind.Null)
                equal &= CanonicalSorted(got.Scaffolds.Select(c => c.Sequence)).SequenceEqual(CanonicalSorted(Strings(row, "scaffolds")));
            if (!equal) bad.Add(row.GetProperty("seed").GetInt32());
        });

        Assert.That(bad.OrderBy(x => x).ToArray(), Is.Empty);
    }

    [Test]
    public void SingleReadLibrary_Validation()
    {
        var reads = Tiled(Random(14, 300), 60, 3);
        Assert.That(SpadesPairedLibrary.Unpaired(new[] { 0 }).Type, Is.EqualTo(SpadesLibraryType.SingleReads));
        Assert.That(() => SpadesPairedLibrary.Unpaired(null!), Throws.ArgumentNullException);
        Assert.That(() => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: SpadesPairedLibrary.Unpaired(new[] { reads.Count })),
            Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => AssembleDeBruijnSpades(reads, new[] { 21 }, pairedLibrary: new SpadesPairedLibrary(200), additionalPairedLibraries: new[] { SpadesPairedLibrary.Unpaired(new[] { 0 }) }),
            Throws.ArgumentException, "implicit pairs next to a single-read library");
    }

    [Test]
    public void MismatchCorrection_ScansTheStrandTheReferenceMeetsFirst_TwoCloseSnps()
    {
        // row 1197 of the single-read corpus (two haplotypes): two SNPs closer than k on one edge; FindMismatches corrects the first one of the scanned strand and skips k positions.
        // spades.py 3.15.5 --only-assembler -k 31: before_rr.fasta holds ...ATAGGTACTTACTTGCTGAACC... (the other strand would give ...ATAGGTACATACTTACTGAACC...)
        var row = R11.ResourceRows("spades_r24b_single_real.jsonl").Single(r => r.GetProperty("seed").GetInt32() == 1197);
        var contigs = AssembleDeBruijnSpades(Strings(row, "reads"), new[] { 31 }, disableRepeatResolution: true).Contigs;

        Assert.That(contigs.Count(c => c.Contains("ATAGGTACTTACTTGCTGAACC") || c.Contains(R11.Rc("ATAGGTACTTACTTGCTGAACC"))), Is.EqualTo(1));
    }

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
    public void Corrector_SubstitutionInsertionAndDeletionInAContig_AreRepairedFromTheReads()
    {
        string genome = Random(11, 600);
        var reads = Tiled(genome, 100, 3);
        var broken = new System.Text.StringBuilder(genome);
        broken[150] = genome[150] == 'A' ? 'C' : 'A';   // substitution
        broken.Remove(300, 2);                          // deletion in the contig: the reads carry an insertion
        broken.Insert(420, "ACGT");                     // insertion in the contig: the reads carry a deletion

        var got = CorrectSpadesContigMismatches(new[] { broken.ToString(), "" }, reads);

        Assert.That(got, Is.EqualTo(new[] { genome, "" }));
    }

    [Test]
    public void Corrector_WithoutAlignedReads_KeepsTheContig_AndValidatesArguments()
    {
        string contig = Random(12, 200);
        Assert.That(CorrectSpadesContigMismatches(new[] { contig }, new[] { Random(13, 100) }), Is.EqualTo(new[] { contig }));
        Assert.That(CorrectSpadesContigMismatches(Array.Empty<string>(), Array.Empty<string>()), Is.Empty);
        Assert.That(() => CorrectSpadesContigMismatches(null!, Array.Empty<string>()), Throws.ArgumentNullException);
        Assert.That(() => CorrectSpadesContigMismatches(new[] { contig }, Array.Empty<string>(), threads: 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => AssembleDeBruijnSpades(Tiled(contig, 60, 3), new[] { 21 }, mode: SpadesAssemblyMode.Isolate, mismatchCorrection: true),
            Throws.ArgumentException);
    }

    [Test]
    public void Insertions_IterationOrder_IsTheLibstdcxxUnorderedMapOrder()
    {
        // the order printed by g++ (libstdc++ std::unordered_map<std::string, int>) for these insertions: 30 distinct keys, so two rehashes (13 -> 29 -> 59)
        var map = new CorrectorInsertions();
        foreach (string s in "A C G T AA AC GT TTT ACG CCA GAG TAT A CGT AAAA GGGG TG CAT ACGTACGTACGT N TA C GA CT AG TC GC CG AT TT CC GG".Split(' ')) map.Add(s, 1);

        Assert.That(string.Join(' ', map.Entries.Select(e => $"{e.Sequence}:{e.Count}")),
            Is.EqualTo("GAG:1 ACG:1 TC:1 AA:1 CGT:1 T:1 CCA:1 G:1 TAT:1 AAAA:1 AC:1 AG:1 C:2 GGGG:1 GG:1 N:1 ACGTACGTACGT:1 TG:1 GA:1 CC:1 TTT:1 CAT:1 TA:1 GT:1 CT:1 GC:1 CG:1 AT:1 A:2 TT:1"));
    }
}
