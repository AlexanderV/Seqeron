// ASSEMBLY-DBG-001 R26a (F2400-F2449) - SPAdes long-read and untrusted-contig libraries (--pacbio, --nanopore, --sanger, --untrusted-contigs), real spades 3.15.5 as oracle.
//  Ported: sensitive_aligner::GAligner (BWA-mem hits, chaining, graph gap filler, gap descriptions), GapStorage / HybridGapCloser / MultiGapJoiner / CompressAllVertices with the reference vertex id order
//  (k-mer index minimal perfect hash, XXH3_128bits), ConsensusCore PoaConsensus, the LongReadsExtensionChooser extender and the long-read scaffolding extender (check_sink off).
// Source: ablab/spades tag v3.15.5 assembler/{src/common/modules/alignment/{pacbio/*,gap_info.hpp,bwa_index.cpp}, src/projects/spades/{hybrid_aligning.cpp,hybrid_gap_closer.hpp}, ext/src/ConsensusCore/Poa/*,
//         ext/include/{boomphf/BooPHF.h,xxh/xxhash.h}, src/common/utils/kmer_mph/kmer_index.hpp, src/common/modules/path_extend/{pipeline/extenders_logic.cpp,path_extenders.cpp}}, read as text.
// Oracles: the real spades 3.15.5 binary (tools/review/oracles/B10/spades_longlib_real.py untrusted, spades_longreads_real.py; corpus spades_r26a_corpus.py: before_rr, contigs, scaffolds); libxxhash 0.8.2.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R26a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md

using System.Text;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;
using R19a = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR19a_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR26a_Tests
{
    private static string Canonical(string s) => string.CompareOrdinal(s, R11.Rc(s)) <= 0 ? s : R11.Rc(s);

    private static List<string> CanonicalSorted(IEnumerable<string> seqs) => seqs.Select(Canonical).OrderBy(x => x, StringComparer.Ordinal).ToList();

    /// <summary>A long read of a row: genome[start, start + length) with the edits ["s", pos, base] / ["d", pos] / ["i", pos, base], reverse-complemented for strand 1.</summary>
    private static string LongRead(string genome, JsonElement spec)
    {
        string segment = genome.Substring(spec[0].GetInt32(), spec[1].GetInt32());
        var sb = new StringBuilder();
        int last = 0;
        foreach (var edit in spec[3].EnumerateArray())
        {
            int position = edit[1].GetInt32();
            sb.Append(segment, last, position - last);
            switch (edit[0].GetString())
            {
                case "s": sb.Append(edit[2].GetString()); last = position + 1; break;
                case "d": last = position + 1; break;
                default: sb.Append(edit[2].GetString()); last = position; break;
            }
        }

        sb.Append(segment, last, segment.Length - last);
        return spec[2].GetInt32() == 1 ? R11.Rc(sb.ToString()) : sb.ToString();
    }

    private static List<SpadesContigLibrary> Libraries(JsonElement row)
    {
        string genome = row.GetProperty("genome").GetString()!;
        var libraries = new List<SpadesContigLibrary>();
        if (row.TryGetProperty("longLibs", out var longs))
        {
            foreach (var l in longs.EnumerateArray())
                libraries.Add(new SpadesContigLibrary(l.GetProperty("reads").EnumerateArray().Select(x => LongRead(genome, x)).ToList(),
                    Enum.Parse<SpadesContigLibraryType>(l.GetProperty("type").GetString()!)));
        }

        if (row.GetProperty("contigIn").GetArrayLength() > 0 || (row.TryGetProperty("contigSeqs", out var seqs) && seqs.ValueKind == JsonValueKind.Array))
        {
            var type = row.GetProperty("flavour").GetString() == "trusted" ? SpadesContigLibraryType.Trusted : SpadesContigLibraryType.Untrusted;
            libraries.Add(new SpadesContigLibrary(R19a.Contigs(row), type));
        }

        return libraries;
    }

    private static SpadesAssemblyMode Mode(JsonElement row)
    {
        string extra = row.TryGetProperty("extra", out var e) ? e.GetString()! : "";
        if (extra.Contains("--sc")) return SpadesAssemblyMode.SingleCell;
        return extra.Contains("--isolate") ? SpadesAssemblyMode.Isolate : SpadesAssemblyMode.Default;
    }

    [Test]
    public void GAlignerLibraries_RealBinaryRows_BeforeRrContigsAndScaffoldsEqual()
    {
        int rows = 0, changedByLibraries = 0, sc = 0, isolate = 0;
        var types = new HashSet<SpadesContigLibraryType>();
        foreach (var row in R11.ResourceRows("spades_r26a_galigner_real.jsonl"))
        {
            string id = $"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("source").GetString()})";
            var mode = Mode(row);
            var libraries = Libraries(row);
            var res = AssembleDeBruijnSpadesPathExtend(R19a.Reads(row), R11.Ks(row), R19a.Libs(row), mode: mode, contigLibraries: libraries);
            List<string> Want(string name) => CanonicalSorted(row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!));
            var beforeRr = CanonicalSorted(res.Distances.PairInfo.Edges.Where(e => e.Id <= e.Conjugate).Select(e => e.Sequence));
            Assert.Multiple(() =>
            {
                Assert.That(beforeRr, Is.EqualTo(Want("beforeRr")), id + " before_rr");
                Assert.That(CanonicalSorted(res.Contigs.Select(p => p.Sequence)), Is.EqualTo(Want("contigs")), id + " contigs");
                Assert.That(CanonicalSorted(res.Scaffolds.Select(p => p.Sequence)), Is.EqualTo(Want("scaffolds")), id + " scaffolds");
            });

            var without = AssembleDeBruijnSpadesPathExtend(R19a.Reads(row), R11.Ks(row), R19a.Libs(row), mode: mode);
            if (!CanonicalSorted(without.Scaffolds.Select(p => p.Sequence)).SequenceEqual(Want("scaffolds"))) changedByLibraries++;
            foreach (var l in libraries) types.Add(l.Type);
            if (mode == SpadesAssemblyMode.SingleCell) sc++;
            if (mode == SpadesAssemblyMode.Isolate) isolate++;
            rows++;
        }

        // --fl-rna (B10 R34c) exists only with --rna, so it cannot occur in this corpus: its real row (spades.py --rna) is in the R34c corpus and is verified the same way
        foreach (var row in SequenceAssembler_SpadesRna_R34c_Tests.FullLengthRnaRows())
        {
            SequenceAssembler_SpadesRna_R34c_Tests.AssertEqualsRealRnaSpades(row);
            types.Add(SpadesContigLibraryType.FlRna);
        }

        // tslr and path-extend-contigs (B10 P30) are dataset-YAML libraries: their real rows are in the P30 corpus
        foreach (var (name, type) in new[] { ("gap_tslr", SpadesContigLibraryType.Tslr), ("repeat_path", SpadesContigLibraryType.PathExtendContigs) })
        {
            new SequenceAssembler_SpadesYamlLibs_F5900_Tests().YamlLibraries_EqualRealSpades(name);
            types.Add(type);
        }

        Assert.Multiple(() =>
        {
            Assert.That(rows, Is.EqualTo(27));
            Assert.That(types, Is.EquivalentTo(Enum.GetValues<SpadesContigLibraryType>()), "every library kind occurs");
            Assert.That(sc, Is.GreaterThanOrEqualTo(2));
            Assert.That(isolate, Is.GreaterThanOrEqualTo(1));
            Assert.That(changedByLibraries, Is.GreaterThanOrEqualTo(18), "the libraries decide the result");
        });
    }

    // ------------------------------------------------------------------ partial-order alignment (PoaGraph.cpp)
    [Test]
    public void PoaConsensus_HandDerivedCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SpadesPoa.Consensus(new[] { "ACGTTGCA" }), Is.EqualTo("ACGTTGCA"), "one sequence: its chain");
            Assert.That(SpadesPoa.Consensus(new[] { "ACGT", "AGGT", "ACGT" }), Is.EqualTo("ACGT"), "two of three reads win");
            // two reads, one mismatch: both branches score 2*1 - 2 - 0.0001; the first predecessor (the vertex of the first read) keeps the tie
            Assert.That(SpadesPoa.Consensus(new[] { "ACGTA", "ACCTA" }), Is.EqualTo("ACGTA"));
            // the tail of one of two reads only adds negative scores after the shared prefix
            Assert.That(SpadesPoa.Consensus(new[] { "AAAA", "AAAACC" }), Is.EqualTo("AAAA"));
            Assert.That(() => SpadesPoa.Consensus(new[] { "ACGT", "" }), NUnit.Framework.Throws.InvalidOperationException, "InvalidInputError of PoaConsensus");
        });
    }

    // ------------------------------------------------------------------ inputs
    [Test]
    public void FixingWrapper_NonNucleotidesBecomeTheNucleotideOfTheirPositionModulo4()
    {
        var graphType = typeof(SequenceAssembler).GetNestedType("SpadesGraph", System.Reflection.BindingFlags.NonPublic)!;
        var fix = graphType.GetMethod("FixLongRead", System.Reflection.BindingFlags.NonPublic | System.Reflection.BindingFlags.Static)!;
        Assert.That(fix.Invoke(null, new object[] { "NNNNNacgtn" }), Is.EqualTo("ACGTAACGTC"));
    }

    [Test]
    public void LongLibrariesWithoutReads_AreRefusedAsBySpadesPy()
    {
        var long1 = new[] { new SpadesContigLibrary(new[] { "ACGTACGTACGTACGTACGTACGTACGT" }, SpadesContigLibraryType.PacBio) };
        Assert.That(() => AssembleDeBruijnSpadesPairInfo(Array.Empty<string>(), new[] { 21 }, Array.Empty<SpadesPairedLibrary>(), contigLibraries: long1),
            NUnit.Framework.Throws.ArgumentException.With.Message.Contains("unpaired, paired-end, or high-quality mate-pairs"));
    }

    [Test]
    public void SingleEndReadsWithPacBio_ALibraryOfReadsShorterThanKChangesNothing()
    {
        // BWAReadMapper::MapSequence is not called for a read shorter than k: no path, no gap
        var random = new Random(7);
        string genome = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 120).Select(i => genome.Substring(i * 500 / 119, 100)).ToList();
        var shortLib = new[] { new SpadesContigLibrary(new[] { genome[..15] }, SpadesContigLibraryType.PacBio) };
        var with = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, Array.Empty<SpadesPairedLibrary>(), contigLibraries: shortLib);
        var without = AssembleDeBruijnSpadesPairInfo(reads, new[] { 21 }, Array.Empty<SpadesPairedLibrary>());
        Assert.That(with.ContigLibraries, Has.Count.EqualTo(1));
        Assert.That(with.ContigLibraries[0].Type, Is.EqualTo(SpadesContigLibraryType.PacBio));
        Assert.That(with.ContigLibraries[0].Paths, Is.Empty);
        Assert.That(with.Edges.Select(e => e.Sequence), Is.EqualTo(without.Edges.Select(e => e.Sequence)));
    }
}
