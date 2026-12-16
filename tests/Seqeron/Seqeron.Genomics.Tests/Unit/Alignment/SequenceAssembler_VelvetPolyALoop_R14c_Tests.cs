// B10 R14c (F1190, the root cause of the open defect F1068): the real velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8) reads slowToFastMapping[finish - 1] in cleanUpRedundancy without
// the `finish != 0` guard of later sources. A slow-path node that is empty at the front (finish 0 - an earlier bubble merge emptied it, typical beside the A^k self-loop node) therefore reads
// index -1, the glibc chunk header of the calloc'ed array (817 for MAXREADLENGTH 100, proven with a gdb read watchpoint on the real binary), slowLength > fastLength, and the SLOW_TO_FAST remap
// runs where the guarded text runs FAST_TO_SLOW. Oracle: tools/review/oracles/B10/velvet_polyA_loop_real_oracle.py (real binaries; frozen velvet_polyA_loop_real_oracle.jsonl.gz: the 6-read repro
// of the audit and 50 edited variants, 40 of them on which the previous port disagreed with the real velvetg).

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetPolyALoop_R14c_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }));

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(c => Canon(c.ToUpperInvariant())).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<System.Text.Json.JsonElement> Rows() => OracleData.ReadRows("velvet_polyA_loop_real_oracle.jsonl");

    private static List<string> Strings(System.Text.Json.JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static IReadOnlyList<string> Run(IReadOnlyList<string> reads, int k, bool binary = true)
        => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, null, cleanGraph: true, coverageCutoff: 0, autoCoverageCutoff: false, minContigLength: 0, coverageMask: 0,
            emulatePackagedVelvetgUnguardedRead: binary);

    [Test]
    public void Corpus_HasTheDocumentedShape()
    {
        var rows = Rows();
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(51));
            Assert.That(rows[0].GetProperty("name").GetString(), Is.EqualTo("repro_F1068"));
            Assert.That(rows.Select(r => r.GetProperty("name").GetString()).Distinct().Count(), Is.EqualTo(51));
        });
    }

    /// <summary>F1190: the contigs equal the real velvetg's on all 51 assemblies (the repro and 40 variants on which the guarded port differed).</summary>
    [Test]
    public void Contigs_EqualRealVelvetg_OnReadsThatStartWithAPolyAStretch()
    {
        foreach (var r in Rows())
        {
            var reads = Strings(r.GetProperty("reads"));
            int k = r.GetProperty("k").GetInt32();
            Assert.That(CanonSorted(Run(reads, k)), Is.EqualTo(Strings(r.GetProperty("contigs"))), r.GetProperty("name").GetString());
        }
    }

    /// <summary>The audit repro (6 reads, k = 17): the real velvetg returns one 78-bp contig (a chimera of two read tails); the guarded port returned 64 + 59 bp.</summary>
    [Test]
    public void AuditRepro_GivesTheRealSingleChimericContig()
    {
        var row = Rows().Single(r => r.GetProperty("name").GetString() == "repro_F1068");
        var contigs = Run(Strings(row.GetProperty("reads")), 17);
        Assert.Multiple(() =>
        {
            Assert.That(contigs, Has.Count.EqualTo(1));
            Assert.That(contigs[0], Has.Length.EqualTo(78));
            Assert.That(CanonSorted(contigs), Is.EqualTo(new[] { Canon("AAAAAAAAAAAAAAAAATGTTGGAGAGGAACTGCGAACGAAATGGGCTAGGCAAATGCTCACTGACGCGTACTGCGCT") }));
        });
    }

    /// <summary>Default (the published guarded text): the audit repro gives the two contigs the guarded text builds (64 + 59 bp), not the packaged binary's chimera.</summary>
    [Test]
    public void AuditRepro_WithoutTheOptIn_IsThePublishedTextsResult()
    {
        var row = Rows().Single(r => r.GetProperty("name").GetString() == "repro_F1068");
        var contigs = Run(Strings(row.GetProperty("reads")), 17, binary: false);
        Assert.That(contigs.Select(c => c.Length).OrderBy(x => x), Is.EqualTo(new[] { 59, 64 }));
    }

    /// <summary>The value read at index -1 of the mapping array: the glibc chunk-size field (request + 8 bytes rounded to 16, at least 32, plus PREV_INUSE); 817 for Velvet's default MAXREADLENGTH 100.</summary>
    [TestCase(100, 817L)]
    [TestCase(50, 417L)]
    [TestCase(1000, 8017L)]
    [TestCase(0, 33L)]
    public void MappingArrayChunkHeader_IsTheGlibcChunkSizeField(int maxReadLength, long expected)
        => Assert.That(SequenceAssembler.VelvetCorrectedGraph.MappingArrayChunkHeader(maxReadLength), Is.EqualTo(expected));

    /// <summary>Any value above MAXREADLENGTH takes the same branch, so the header never has to be exact for the contigs; it must exceed every path length.</summary>
    [TestCase(100)]
    [TestCase(200)]
    [TestCase(5000)]
    [TestCase(20000)]
    public void MappingArrayChunkHeader_ExceedsEveryPathLength(int maxReadLength)
        => Assert.That(SequenceAssembler.VelvetCorrectedGraph.MappingArrayChunkHeader(maxReadLength), Is.GreaterThan(maxReadLength));

    // ---- fuzz: random poly-A started read sets (invariants of the Velvet pipeline; the real binary is not needed) ----

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void Fuzz_PolyAStartedReadSets_AreDeterministicAndWellFormed(int seed)
    {
        var rng = new Random(seed);
        for (int round = 0; round < 40; round++)
        {
            int k = new[] { 13, 15, 17, 19 }[rng.Next(4)];
            string tail1 = RandomDna(rng, 80), tail2 = RandomDna(rng, 80);
            var reads = new List<string>();
            for (int i = rng.Next(4, 8); i > 0; i--)
            {
                string tail = rng.Next(2) == 0 ? tail1 : tail2;
                int cut = rng.Next(0, 10);
                string read = new string('A', k - 2 + rng.Next(0, 4)) + tail[cut..(cut + k + rng.Next(5, 25))];
                if (rng.Next(4) == 0)
                {
                    int p = rng.Next(k, read.Length);
                    read = read[..p] + "ACGT"[rng.Next(4)] + read[(p + 1)..];
                }

                reads.Add(rng.Next(3) == 0 ? Rc(read) : read);
            }

            var forward = CanonSorted(Run(reads, k));
            Assert.That(CanonSorted(Run(reads, k)), Is.EqualTo(forward), "deterministic");
            Assert.That(forward.All(c => c.All(ch => ch is 'A' or 'C' or 'G' or 'T')), Is.True, $"seed {seed} round {round}");
            Assert.That(forward.All(c => c.Length >= 2 * k - 1), Is.True, "velvetg's default minimum contig: at least k k-mers");
        }
    }

    private static string RandomDna(Random rng, int length) => new(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
}
