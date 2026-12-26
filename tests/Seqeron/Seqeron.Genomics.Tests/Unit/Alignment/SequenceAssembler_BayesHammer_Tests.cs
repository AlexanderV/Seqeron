// ASSEMBLY-DBG-001 R8-WP3 (F750-F754) - SPAdes BayesHammer read error correction (k-mer statistics, Hamming components, Bayesian subclustering,
// solid k-mer expansion, best-first read correction, pair / unpaired bookkeeping).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R8-WP3 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src/projects/hammer/{main.cpp,kmer_data.cpp,kmer_data.hpp,kmer_stat.hpp,valid_kmer_generator.hpp,hamcluster.cpp,
//         kmer_cluster.cpp,expander.cpp,read_corrector.cpp,hammer_tools.cpp,config_struct_hammer.cpp}, common/adt/concurrent_dsu.{hpp,cpp}, common/io/reads/{read.hpp,
//         ireadstream.hpp,read_processor.hpp}, common/pipeline/library.hpp, configs/hammer/config.info, src/spades_pipeline/{stages/error_correction_stage.py,options_parser.py}
//         (read as text).
// Oracle: tools/review/oracles/B10/bayeshammer_oracle.py (independent transcription: 143 cases, single / paired / mixed libraries, every option, 2 iterations, error rows).

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BayesHammer_Tests
{
    private static List<JsonElement> ResourceRows(string name) => OracleData.ReadRows(name);

    private static (List<string> Reads, List<string?> Quals) Side(JsonElement list)
    {
        var reads = new List<string>();
        var quals = new List<string?>();
        foreach (var r in list.EnumerateArray())
        {
            reads.Add(r[0].GetString()!);
            quals.Add(r[1].ValueKind == JsonValueKind.Null ? null : r[1].GetString());
        }

        return (reads, quals);
    }

    private static BayesHammerOptions Options(JsonElement o)
    {
        var d = new BayesHammerOptions();
        return d with
        {
            QualityOffset = o.TryGetProperty("qvoffset", out var v) ? v.GetInt32() : null,
            TrimQuality = o.TryGetProperty("trim_quality", out v) ? v.GetInt32() : d.TrimQuality,
            FilterSingletons = o.TryGetProperty("filter_singletons", out v) ? v.GetBoolean() : d.FilterSingletons,
            // the transcription counts singletons exactly; the reference filter is checked against the real binary (R34d)
            SingletonFilter = BayesHammerSingletonFilter.Exact,
            SingletonThreshold = o.TryGetProperty("singleton_threshold", out v) ? v.GetDouble() : d.SingletonThreshold,
            NonSingletonThreshold = o.TryGetProperty("nonsingleton_threshold", out v) ? v.GetDouble() : d.NonSingletonThreshold,
            UseHammingDistance = o.TryGetProperty("use_hamming_dist", out v) ? v.GetBoolean() : d.UseHammingDistance,
            HammerMode = o.TryGetProperty("hammer_mode", out v) ? v.GetBoolean() : d.HammerMode,
            InitialRefine = o.TryGetProperty("initial_refine", out v) ? v.GetBoolean() : d.InitialRefine,
            UseCorrectThreshold = o.TryGetProperty("use_threshold", out v) ? v.GetBoolean() : d.UseCorrectThreshold,
            CorrectThreshold = o.TryGetProperty("threshold", out v) ? v.GetDouble() : d.CorrectThreshold,
            ExpandMaxIterations = o.TryGetProperty("expand_max_iterations", out v) ? v.GetInt32() : d.ExpandMaxIterations,
            MaxIterations = o.TryGetProperty("max_iterations", out v) ? v.GetInt32() : d.MaxIterations,
            DefaultQuality = o.TryGetProperty("default_quality", out v) ? v.GetInt32() : d.DefaultQuality,
        };
    }

    private static BayesHammerResult Run(JsonElement c)
    {
        var lib = c.GetProperty("lib");
        var (l, lq) = Side(lib.GetProperty("left"));
        var (r, rq) = Side(lib.GetProperty("right"));
        var (s, sq) = Side(lib.GetProperty("single"));
        return CorrectReadsBayesHammer(l, lq, r, rq, s, sq, Options(c.GetProperty("opts")));
    }

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    [Test]
    public void Oracle_Rows_AreIdentical()
    {
        var rows = ResourceRows("bayeshammer_oracle.jsonl");
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(120));
        int changed = 0, dropped = 0, errors = 0, paired = 0;
        foreach (var c in rows)
        {
            string id = c.GetProperty("id").GetString()!;
            var expect = c.GetProperty("expect");
            if (expect.TryGetProperty("error", out _))
            {
                Assert.Throws<ArgumentException>(() => Run(c), id);
                errors++;
                continue;
            }

            var got = Run(c);
            Assert.That(got.LeftReads, Is.EqualTo(Strings(expect.GetProperty("left"))), id + " left");
            Assert.That(got.RightReads, Is.EqualTo(Strings(expect.GetProperty("right"))), id + " right");
            Assert.That(got.SingleReads, Is.EqualTo(Strings(expect.GetProperty("single"))), id + " single");
            var st = expect.GetProperty("stats");
            var s = got.Statistics;
            Assert.That(s.IndexedKmers, Is.EqualTo(st.GetProperty("index_kmers").GetInt32()), id + " index");
            Assert.That(s.SolidKmers, Is.EqualTo(st.GetProperty("solid_kmers").GetInt32()), id + " solid");
            Assert.That(s.NonReadCenters, Is.EqualTo(st.GetProperty("new_kmers").GetInt32()), id + " new");
            Assert.That(s.ExpansionIterations, Is.EqualTo(st.GetProperty("expand_iterations").GetInt32()), id + " expand");
            Assert.That(s.ChangedReads, Is.EqualTo(st.GetProperty("changed_reads").GetInt64()), id + " changedReads");
            Assert.That(s.ChangedNucleotides, Is.EqualTo(st.GetProperty("changed_nucleotides").GetInt64()), id + " changedNt");
            Assert.That(s.UncorrectedNucleotides, Is.EqualTo(st.GetProperty("uncorrected_nucleotides").GetInt64()), id + " uncorrected");
            Assert.That(s.TotalNucleotides, Is.EqualTo(st.GetProperty("total_nucleotides").GetInt64()), id + " total");
            Assert.That(s.Iterations, Is.EqualTo(st.GetProperty("iterations").GetInt32()), id + " iterations");
            var lib = c.GetProperty("lib");
            int total = lib.GetProperty("left").GetArrayLength() * 2 + lib.GetProperty("single").GetArrayLength();
            if (s.ChangedReads > 0) changed++;
            if (got.LeftReads.Count * 2 + got.SingleReads.Count < total) dropped++;
            if (lib.GetProperty("left").GetArrayLength() > 0) paired++;
        }

        Assert.That(changed, Is.GreaterThan(80), "the corrector must fire in most rows");
        Assert.That(dropped, Is.GreaterThan(30), "reads without a solid k-mer must be dropped in many rows");
        Assert.That(paired, Is.GreaterThan(40));
        Assert.That(errors, Is.EqualTo(1));
    }

    [Test]
    public void Defaults_AreConfigInfo()
    {
        var o = new BayesHammerOptions();
        Assert.Multiple(() =>
        {
            Assert.That(o.TrimQuality, Is.EqualTo(4));
            Assert.That(o.SingletonThreshold, Is.EqualTo(0.995));
            Assert.That(o.NonSingletonThreshold, Is.EqualTo(0.9));
            Assert.That(o.CorrectThreshold, Is.EqualTo(0.98));
            Assert.That(o.UseCorrectThreshold, Is.True);
            Assert.That(o.InitialRefine, Is.True);
            Assert.That(o.HammerMode, Is.False);
            Assert.That(o.UseHammingDistance, Is.False);
            Assert.That(o.FilterSingletons, Is.False);
            Assert.That(o.ExpandMaxIterations, Is.EqualTo(25));
            Assert.That(o.MaxIterations, Is.EqualTo(1));
            Assert.That(o.QualityOffset, Is.Null);
        });
    }

    private static string RandomGenome(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Q(string read, params int[] lowAt)
    {
        var a = Enumerable.Repeat('I', read.Length).ToArray();
        foreach (int i in lowAt) a[i] = '+';
        return new string(a);
    }

    [Test]
    public void SingleSubstitution_InDeepCoverage_IsCorrectedToTheGenome()
    {
        string genome = RandomGenome(7, 120);
        var reads = new List<string>();
        var quals = new List<string?>();
        for (int rep = 0; rep < 12; rep++)
            for (int p = 0; p + 60 <= genome.Length; p += 10)
            {
                reads.Add(genome.Substring(p, 60));
                quals.Add(Q(reads[^1]));
            }

        string bad = genome.Substring(20, 60);
        char[] arr = bad.ToCharArray();
        arr[30] = arr[30] == 'A' ? 'C' : 'A';
        reads.Add(new string(arr));
        quals.Add(Q(reads[^1], 30));
        var res = CorrectReadsBayesHammer(reads, quals, new BayesHammerOptions { QualityOffset = 33 });
        Assert.Multiple(() =>
        {
            Assert.That(res.SingleReads, Has.Count.EqualTo(reads.Count));
            Assert.That(res.SingleReads[^1], Is.EqualTo(bad), "the substitution is repaired");
            Assert.That(res.Statistics.ChangedReads, Is.EqualTo(1));
            Assert.That(res.Statistics.ChangedNucleotides, Is.EqualTo(1));
            Assert.That(res.SingleReads.Take(reads.Count - 1), Is.EqualTo(reads.Take(reads.Count - 1)), "error-free reads are unchanged");
        });
    }

    [Test]
    public void ReadWithoutSolidKmer_AndShortRead_AreDropped()
    {
        string genome = RandomGenome(11, 100);
        var reads = new List<string>();
        for (int rep = 0; rep < 10; rep++)
            reads.Add(genome.Substring(0, 60));
        reads.Add(RandomGenome(99, 60));
        reads.Add("ACGTACGTAC");
        // a unique read of high quality is itself solid (singleton k-mers above 0.995); the junk read has Phred 5 (error probability 0.32 per base)
        var quals = reads.Select(r => (string?)new string(r.Length == 60 && r != genome.Substring(0, 60) ? '&' : 'I', r.Length)).ToList();
        var res = CorrectReadsBayesHammer(reads, quals, new BayesHammerOptions { QualityOffset = 33 });
        Assert.That(res.SingleReads, Has.Count.EqualTo(10));
        Assert.That(res.SingleReads, Is.All.EqualTo(genome.Substring(0, 60)));
    }

    [Test]
    public void Pair_WithOneDroppedMate_MovesTheSurvivorToSingles()
    {
        string genome = RandomGenome(5, 90);
        var left = new List<string>();
        var right = new List<string>();
        for (int i = 0; i < 12; i++)
        {
            left.Add(genome.Substring(0, 60));
            right.Add(genome.Substring(30, 60));
        }

        left.Add(genome.Substring(10, 60));
        right.Add(RandomGenome(321, 60));
        var lq = left.Select(r => (string?)new string('I', r.Length)).ToList();
        var rq = right.Select((r, i) => (string?)new string(i == 12 ? '&' : 'I', r.Length)).ToList();
        var res = CorrectReadsBayesHammer(left, lq, right, rq, null, null, new BayesHammerOptions { QualityOffset = 33 });
        Assert.Multiple(() =>
        {
            Assert.That(res.LeftReads, Has.Count.EqualTo(12));
            Assert.That(res.RightReads, Has.Count.EqualTo(12));
            Assert.That(res.PairIndices, Is.EqualTo(Enumerable.Range(0, 12)));
            Assert.That(res.SingleReads, Is.EqualTo(new[] { genome.Substring(10, 60) }));
            Assert.That(res.GetAllReads(), Has.Count.EqualTo(25));
        });
    }

    [Test]
    public void TrimmedEnds_AreRemoved_AndNonAcgtIsN()
    {
        string genome = RandomGenome(3, 80);
        string core = genome.Substring(0, 50);
        var reads = new List<string>();
        var quals = new List<string?>();
        for (int i = 0; i < 10; i++)
        {
            reads.Add("N" + core.ToLowerInvariant() + "N");
            quals.Add("#" + new string('I', 50) + "#");
        }

        reads.Add("N" + core + "NNN");
        quals.Add("#" + new string('I', 50) + "###");

        var res = CorrectReadsBayesHammer(reads, quals, new BayesHammerOptions { QualityOffset = 33 });
        // Read::trimLeftRight (checked with spades.py 3.15.5 --only-error-correction: "ltrim=1", and "ltrim=1 rtrim=3" for the last read):
        // after a left trim of one base a bad tail of one base stays, a bad tail of three bases is trimmed; lower case is folded
        Assert.That(res.SingleReads.Take(10), Is.All.EqualTo(core + "N"));
        Assert.That(res.SingleReads[10], Is.EqualTo(core));
        Assert.That(res.PaddedSingleReads.Take(10), Is.All.EqualTo("N" + core + "N"));
        Assert.That(res.PaddedSingleReads[10], Is.EqualTo("N" + core + "NNN"));
        Assert.That(res.PaddedSingleQualities[10], Is.EqualTo("#" + new string('I', 50) + "###"));
    }

    [Test]
    public void Validation()
    {
        Assert.Throws<ArgumentNullException>(() => CorrectReadsBayesHammer(null!));
        Assert.Throws<ArgumentException>(() => CorrectReadsBayesHammer(new[] { "ACGT" }, new string?[] { "IIII", "IIII" }));
        Assert.Throws<ArgumentException>(() => CorrectReadsBayesHammer(new[] { "ACGT" }, new string?[] { "III" }));
        Assert.Throws<ArgumentException>(() => CorrectReadsBayesHammer(new[] { "ACGT" }, new string?[] { "IIII" }, new BayesHammerOptions { QualityOffset = 74 }));
        Assert.Throws<ArgumentException>(() => CorrectReadsBayesHammer(new[] { "ACGT" }, new string?[] { "BBBB" }), "offset not determinable");
        Assert.Throws<ArgumentException>(() => CorrectReadsBayesHammer(new[] { "AC" }, new string?[] { "II" }, new BayesHammerOptions { DefaultQuality = 100 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsBayesHammer(new[] { "AC" }, null, new BayesHammerOptions { MaxIterations = 0 }));
        Assert.Throws<ArgumentException>(() => CorrectReadsBayesHammer(new[] { "ACGT" }, null, new[] { "ACGT", "A" }, null));
        var empty = CorrectReadsBayesHammer(Array.Empty<string>());
        Assert.That(empty.GetAllReads(), Is.Empty);
        Assert.That(empty.Statistics.Iterations, Is.EqualTo(1));
    }

    [Test]
    public void OffsetDetection_Phred64()
    {
        string genome = RandomGenome(21, 70);
        var reads = Enumerable.Repeat(genome.Substring(0, 50), 8).ToList();
        var q = Enumerable.Repeat(new string('h', 50), 8).Cast<string?>().ToList();
        var res = CorrectReadsBayesHammer(reads, q);
        Assert.That(res.SingleReads, Has.Count.EqualTo(8));
    }

    [Test]
    public void AssembleDeBruijnSpadesCorrected_EqualsAssemblyOfCorrectedReads()
    {
        string genome = RandomGenome(42, 300);
        var reads = new List<string>();
        var quals = new List<string?>();
        var rng = new Random(1);
        for (int i = 0; i < 160; i++)
        {
            int p = rng.Next(0, genome.Length - 70);
            string r = genome.Substring(p, 70);
            var low = new List<int>();
            if (i % 9 == 0)
            {
                int e = rng.Next(5, 65);
                char[] a = r.ToCharArray();
                a[e] = a[e] == 'G' ? 'T' : 'G';
                r = new string(a);
                low.Add(e);
            }

            reads.Add(r);
            quals.Add(Q(r, low.ToArray()));
        }

        var k = new[] { 21, 33 };
        var viaHelper = AssembleDeBruijnSpadesCorrected(reads, quals, k, new BayesHammerOptions { QualityOffset = 33 });
        var corrected = CorrectReadsBayesHammer(reads, quals, new BayesHammerOptions { QualityOffset = 33 });
        var direct = AssembleDeBruijnSpades(corrected.GetAllReads(), k);
        Assert.That(viaHelper.Contigs, Is.EqualTo(direct.Contigs));
        Assert.That(corrected.Statistics.ChangedReads, Is.GreaterThan(0));
    }
}
