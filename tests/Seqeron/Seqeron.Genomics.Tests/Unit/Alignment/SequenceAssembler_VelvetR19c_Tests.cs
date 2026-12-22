// B10 R19c (F1640-F1669): the Velvet read categories and velvetg options against the REAL velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; CATEGORIES = 2): -long, -longPaired, -reference (also the
// command-line order of the files), the read file formats (-fasta.gz, -fastq, -raw, -fmtAuto with gzip and bzip2), -sam / -bam input, the bzip2 fork flush of the packaged velveth, and the velvetg options
// (-long_mult_cutoff, -long_cov_cutoff, -min_pair_count, -cov_cutoff, -exp_cov, -ins_length[2][_sd], -ins_length_long[_sd], -min_contig_lgth, -coverage_mask). R20d (F1990-F1993): every one of the 770 rows is now equal
// (a late -reference stops velveth, the Runner's -sam pairs, the arc order after Graph2).
// Oracle: tools/review/oracles/B10/velvet_r19c_real_oracle.py; frozen corpora velvet_r19c_{long,longpaired,reference,formats,sam,latequirk,forkflush}_real_oracle.jsonl (110 rows each). Every row is a complete velveth + velvetg run: the Sequences file
// (formats, forkflush, sam byte for byte, the others by SHA-256), stats.txt (byte for byte), LastGraph and Graph2 (SHA-256) and contigs.fa (strand-canonical).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetR19c_Tests
{
    private static List<JsonElement> Rows(string feature) => OracleData.ReadRows($"velvet_r19c_{feature}_real_oracle.jsonl");

    private static List<string> Differing(string feature) =>
        Rows(feature).Where(r => VelvetR19cRunner.Diff(r).Count > 0).Select(r => r.GetProperty("name").GetString()!).ToList();

    private static string Describe(string feature) =>
        string.Join("; ", Rows(feature).Select(r => (Name: r.GetProperty("name").GetString(), Diff: VelvetR19cRunner.Diff(r))).Where(x => x.Diff.Count > 0).Select(x => x.Name + ": " + string.Join(",", x.Diff)));

    [Test]
    public void Corpora_HaveTheDocumentedShape()
    {
        Assert.Multiple(() =>
        {
            foreach (var feature in new[] { "long", "longpaired", "reference", "formats", "sam", "latequirk", "forkflush" })
                Assert.That(Rows(feature), Has.Count.EqualTo(110), feature);
            var all = new[] { "long", "longpaired", "reference", "formats", "latequirk" }.SelectMany(Rows).ToList();
            Assert.That(all.Select(r => r.GetProperty("vg").GetProperty("long_mult")).Where(v => v.ValueKind == JsonValueKind.Number).Select(v => v.GetInt32()).Distinct().Count(), Is.GreaterThanOrEqualTo(6), "-long_mult_cutoff values");
            Assert.That(all.Select(r => r.GetProperty("vg").GetProperty("min_pair")).Where(v => v.ValueKind == JsonValueKind.Number).Select(v => v.GetInt32()).Distinct().Count(), Is.GreaterThanOrEqualTo(6), "-min_pair_count values");
            Assert.That(Rows("longpaired").Count(r => r.GetProperty("vg").GetProperty("ins_long").ValueKind == JsonValueKind.Number), Is.GreaterThanOrEqualTo(60), "-ins_length_long given");
            Assert.That(Rows("longpaired").Count(r => r.GetProperty("vg").GetProperty("ins_long").ValueKind == JsonValueKind.Null), Is.GreaterThanOrEqualTo(15), "-ins_length_long estimated");
            Assert.That(Rows("long").Count(r => r.GetProperty("vg").GetProperty("long_cov").ValueKind == JsonValueKind.Number), Is.GreaterThanOrEqualTo(30), "-long_cov_cutoff");
            Assert.That(Rows("formats").SelectMany(r => r.GetProperty("files").EnumerateArray()).Select(f => f.GetProperty("fmt").GetString()).Distinct().Count(), Is.GreaterThanOrEqualTo(7), "read file formats");
            Assert.That(Rows("formats").SelectMany(r => r.GetProperty("files").EnumerateArray()).Count(f => f.GetProperty("fmt").GetString() == "auto:bz2"), Is.GreaterThanOrEqualTo(30), "bzip2 files");
            Assert.That(Rows("formats").Count(r => r.GetProperty("files").EnumerateArray().Any(f => f.GetProperty("mate").ValueKind == JsonValueKind.String)), Is.GreaterThanOrEqualTo(5), "-separate");
            Assert.That(Rows("long").Concat(Rows("longpaired")).Count(r => r.GetProperty("k").GetInt32() % 2 == 0), Is.GreaterThanOrEqualTo(20), "even hash lengths (velveth decrements)");
            Assert.That(Rows("forkflush").Count(r => r.GetProperty("velvetg_exit").GetInt32() != 0), Is.GreaterThanOrEqualTo(5), "velvetg refuses the duplicated buffer tail");
        });
    }

    /// <summary>F1640: -long reads (passage markers, Rock Band, -long_mult_cutoff 0-6, -long_cov_cutoff, numeric and auto -exp_cov / -cov_cutoff, -min_pair_count, -min_contig_lgth, -coverage_mask, even k) equal real velvetg in stats.txt, LastGraph, Graph2 and contigs on all 110 rows, whatever the order of the -short and -long files.</summary>
    [Test]
    public void LongReads_EqualRealVelvetg() => Assert.That(Describe("long"), Is.Empty);

    /// <summary>F1641: -longPaired reads with -ins_length_long / -ins_length_long_sd given or estimated, with -shortPaired / -short libraries, equal real velvetg on all 110 rows (stats.txt arc counters of palindromic arcs included, F1653).</summary>
    [Test]
    public void LongPairedReads_EqualRealVelvetg() => Assert.That(Describe("longpaired"), Is.Empty);

    /// <summary>F1642 / F1992: -reference (exact, partial, reverse strand, two sequences, diverged) with short, paired and long reads, the reference first or last on the command line: all 110 rows equal (row reference21, two overlapping reference sequences, needed the arc order that exportGraph leaves behind).</summary>
    [Test]
    public void References_EqualRealVelvetg() => Assert.That(Describe("reference"), Is.Empty);

    /// <summary>F1643-F1645: -fasta / -fasta.gz / -fastq / -fastq.gz / -raw / -raw.gz / -fmtAuto (plain, gzip, bzip2), -separate, two libraries, every category, any file order with the reference first or last: Sequences file byte for byte and the velvetg outputs on all 110 rows.</summary>
    [Test]
    public void ReadFileFormats_EqualRealVelvet() => Assert.That(Describe("formats"), Is.Empty);

    /// <summary>F1650: a bzip2 -fmtAuto file opened behind a Sequences file of any length (1 to 120 reads, FastA / FastQ / raw): the packaged velveth writes the last (bytes mod 4096) bytes of its buffer twice; 102 rows equal, the 8 rows whose duplicated tail starts inside a header line are refused by velvetg ("Irregular sequence file") and by the port.</summary>
    [Test]
    public void Bzip2ForkFlush_EqualRealVelvet() => Assert.That(Describe("forkflush"), Is.Empty);

    /// <summary>F1646 / F1991: -sam / -bam input with a -reference: reads, categories, M lines and the velvetg result equal on all 110 rows (the 9 formerly open paired rows were a defect of this test's pair indices, which must skip the reference sequences).</summary>
    [Test]
    public void SamBamReads_EqualRealVelvet() => Assert.That(Describe("sam"), Is.Empty);

    /// <summary>F1652 / F1990: a -reference file that follows another read: velveth stops hashing at it (exit 0, "Reference sequence placed after a non-reference read!"), the sequences from there on have no ROADMAP block and no pre-graph node, velvetg only threads them through the graph: all 110 rows equal.</summary>
    [Test]
    public void ReferenceBehindAnotherRead_EqualsRealVelvet() => Assert.That(Describe("latequirk"), Is.Empty);

    /// <summary>F1654 / F1510 (default flipped in R21a): on the 20 single-library -long rows with an odd k the default route of ResolveRepeatsWithLongReads (the node graph) equals real velvetg on all of them (the retired unitig-string route did on none; with the F954 corpus: 30/30 vs 2/30).</summary>
    [Test]
    public void RockBandDefaultRoute_EqualsRealVelvetg()
    {
        var routes = Rows("long").Select(VelvetR19cRunner.RockBandRoutes).Where(x => x is not null).Select(x => x!.Value).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(routes, Has.Count.EqualTo(20));
            Assert.That(routes.Count(x => x.DefaultRoute), Is.EqualTo(20));
            Assert.That(routes.Count(x => x.NodeRoute), Is.EqualTo(20));
        });
    }

    /// <summary>F1655: even hash lengths: velveth decrements an even k (run.c); the Roadmaps header of the real run names the decremented k and the port with velvethHashLength equals the real velvetg on every even-k row.</summary>
    [Test]
    public void EvenHashLength_IsDecremented_AsRealVelveth()
    {
        var even = Rows("long").Concat(Rows("longpaired")).Where(r => r.GetProperty("k").GetInt32() % 2 == 0).ToList();
        Assert.That(even, Has.Count.GreaterThanOrEqualTo(20));
        Assert.That(even.All(r => VelvetR19cRunner.Diff(r).Count == 0), Is.True);
    }

    [Test]
    public void ReadFiles_AcceptTheCategoriesLongLongPairedReference()
    {
        static byte[] Fa(params string[] s) => System.Text.Encoding.ASCII.GetBytes(string.Concat(s.Select((x, i) => $">r{i}\n{x}\n")));
        var set = VelvetReadFiles.Read([
            new VelvetReadFile(Fa("ACGTACGTAC"), VelvetReadFormat.Fasta, 6),
            new VelvetReadFile(Fa("AAAA", "CCCC"), VelvetReadFormat.Fasta, 0),
            new VelvetReadFile(Fa("GGGG", "TTTT", "ACAC", "GTGT"), VelvetReadFormat.Fasta, 5),
            new VelvetReadFile(Fa("ACGT"), VelvetReadFormat.Fasta, 4)]);
        Assert.Multiple(() =>
        {
            Assert.That(set.Categories, Is.EqualTo(new[] { 6, 0, 0, 5, 5, 5, 5, 4 }));
            Assert.That(set.Pairs, Is.EqualTo(new[] { (3, 4), (5, 6) }));
            Assert.That(set.SequencesFileText(), Does.StartWith(">r0\t1\t6\nACGTACGTAC\n>r0\t2\t0\n"));
            Assert.Throws<ArgumentOutOfRangeException>(() => VelvetReadFiles.Read([new VelvetReadFile(Fa("A"), VelvetReadFormat.Fasta, 7)]));
            Assert.Throws<ArgumentException>(() => VelvetReadFiles.Read([new VelvetReadFile(Fa("A"), VelvetReadFormat.Fasta, 4, Fa("A"))]), "-separate belongs to a paired category");
        });
    }

    [TestCase("QlpoMTFBWSZTWYGwLYsAAAAEACAAIAAhGEaC7kinChIQNgWxYA==", 1, "559aead08264d5795d3909718cdd05abd49572e84fe55590eef31a88a08fdffd")]
    [TestCase("QlpoOTFBWSZTWSsLz2cAAANWAcAAACAogQQAAIAACCAAMQZMQJJqZNpngkayBYQCIoNVtEae0nwu5IpwoSBWF57O", 1574, "af4029c69bd5c1d18d79da19fcf8b23ed7339d166fc7ea5abccc5465c3199144")]
    public void Bzip2_DecodesStreamsOfTheRealBzip2(string base64, int length, string sha256)
    {
        byte[] plain = VelvetBzip2.Decompress(Convert.FromBase64String(base64));
        Assert.That(plain, Has.Length.EqualTo(length));
        Assert.That(Sha(plain), Is.EqualTo(sha256));
    }

    [Test]
    public void Bzip2_DecodesEveryBzip2FileOfTheCorpora_AndRefusesDamage()
    {
        int decoded = 0;
        foreach (var f in new[] { "formats", "forkflush" }.SelectMany(Rows).SelectMany(r => r.GetProperty("files").EnumerateArray()).Where(f => f.GetProperty("fmt").GetString() == "auto:bz2"))
        {
            byte[] bytes = Convert.FromBase64String(f.GetProperty("b64").GetString()!);
            byte[] plain = VelvetBzip2.Decompress(bytes);
            Assert.That(plain[0], Is.EqualTo((byte)'>'));
            decoded++;
            if (decoded > 3)
                continue;
            var twice = bytes.Concat(bytes).ToArray();
            Assert.That(VelvetBzip2.Decompress(twice), Has.Length.EqualTo(2 * plain.Length), "concatenated streams are decoded one after the other (bunzip2)");
            var damaged = (byte[])bytes.Clone();
            damaged[damaged.Length / 2] ^= 0x55;
            Assert.Throws<InvalidDataException>(() => VelvetBzip2.Decompress(damaged));
            Assert.Throws<InvalidDataException>(() => VelvetBzip2.Decompress(bytes[..(bytes.Length - 6)]));
        }

        Assert.That(decoded, Is.GreaterThanOrEqualTo(40));
        Assert.Throws<InvalidDataException>(() => VelvetBzip2.Decompress([1, 2, 3, 4, 5]));
    }

    [Test]
    public void ReadOrder_IsValidated_AndALateReferenceIsOnlyASequence()
    {
        var reads = new List<string>();
        var rng = new Random(11);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        for (int i = 0; i < 200; i++)
            reads.Add(genome.Substring(rng.Next(0, 360), 40));
        var plain = new VelvetRunReport();
        var late = new VelvetRunReport();
        var a = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, null, cleanGraph: true, report: plain);
        var order = Enumerable.Repeat(VelvetReadKind.Short, reads.Count).Append(VelvetReadKind.LateReference).ToList();
        var b = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, null, cleanGraph: true, report: late, readOrder: order);
        Assert.Multiple(() =>
        {
            Assert.That(b, Is.EqualTo(a));
            Assert.That(late.ReadCount, Is.EqualTo(plain.ReadCount + 1));
            Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, null, readOrder: [VelvetReadKind.Short]), "one entry per read");
            Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads.Take(2).ToList(), [], 21, null, references: ["ACGTACGTACGTACGTACGTACGTACGT"],
                readOrder: [VelvetReadKind.Short, VelvetReadKind.Reference, VelvetReadKind.Short]), "the references come first");
        });
    }

    /// <summary>F1990: the sequences behind a late -reference are not hashed but still threaded through the graph (the real run: 384 short reads hashed, the reference stops velveth, 16 long reads behind it still count as long reads of the node).</summary>
    [Test]
    public void LateReference_StopsTheHashing_ButTheReadsBehindItAreThreaded()
    {
        var reads = new List<string>();
        var rng = new Random(5);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        for (int i = 0; i < 160; i++)
            reads.Add(genome.Substring(rng.Next(0, 360), 40));
        var longs = new List<string> { genome.Substring(20, 300) };
        var order = Enumerable.Repeat(VelvetReadKind.Short, reads.Count).Append(VelvetReadKind.LateReference).Append(VelvetReadKind.Long).ToList();
        var report = new VelvetRunReport { ExportFiles = true };
        var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, null, cleanGraph: true, longReads: longs, report: report, readOrder: order);
        var hashedOnly = new VelvetRunReport { ExportFiles = true };
        var reference = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, null, cleanGraph: true, report: hashedOnly);
        Assert.Multiple(() =>
        {
            Assert.That(contigs, Is.EqualTo(reference), "the long read behind the late reference adds no k-mer to the graph");
            Assert.That(report.ReadCount, Is.EqualTo(reads.Count + 2));
            Assert.That(SumColumn(report.StatsText!, 9), Is.GreaterThanOrEqualTo(1), "long_nb: the long read is threaded onto the nodes");
            Assert.That(SumColumn(hashedOnly.StatsText!, 9), Is.EqualTo(0));
        });
    }

    /// <summary>F1993: a read of library 2 without a mate (-short2, the lone last read of an odd -shortPaired2 run) belongs to library 2 through its category: its coverage and the stats.txt counts are library 2's.</summary>
    [Test]
    public void UnpairedReadOfLibrary2_CountsForLibrary2()
    {
        var rng = new Random(9);
        string genome = new(Enumerable.Range(0, 500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 120).Select(_ => genome.Substring(rng.Next(0, 460), 40)).ToList();
        var lib1 = Enumerable.Range(0, 20).Select(i => (2 * i, 2 * i + 1)).ToList();
        var lib2 = Enumerable.Range(20, 20).Select(i => (2 * i, 2 * i + 1)).ToList();
        var unpaired = Enumerable.Range(80, 40).ToList();
        string Stats(IReadOnlyList<int>? extra)
        {
            var report = new VelvetRunReport { ExportFiles = true };
            SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(lib1, 200, 20), new PebbleLibrary(lib2, 300, 30, UnpairedReads: extra)], 21, 20, cleanGraph: true, report: report);
            return report.StatsText!;
        }

        string without = Stats(null), with = Stats(unpaired);
        Assert.Multiple(() =>
        {
            Assert.That(SumColumn(with, 11), Is.GreaterThan(SumColumn(without, 11)), "short2_nb counts the 40 unpaired reads");
            Assert.That(SumColumn(with, 10), Is.LessThan(SumColumn(without, 10)), "and short1_nb no longer does");
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(lib1, 200, 20, UnpairedReads: [999])], 21, 20));
        });
    }

    private static int SumColumn(string statsText, int column) => statsText.Split('\n').Skip(1).Where(l => l.Length > 0).Sum(l => (int)double.Parse(l.Split('\t')[column], System.Globalization.CultureInfo.InvariantCulture));

    private static string Sha(byte[] data) => Convert.ToHexStringLower(System.Security.Cryptography.SHA256.HashData(data));
}
