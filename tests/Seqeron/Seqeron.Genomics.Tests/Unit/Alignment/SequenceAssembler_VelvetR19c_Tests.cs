// B10 R19c (F1640-F1669): the Velvet read categories and velvetg options against the REAL velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; CATEGORIES = 2): -long, -longPaired, -reference (also the
// command-line order of the files), the read file formats (-fasta.gz, -fastq, -raw, -fmtAuto with gzip and bzip2), -sam / -bam input, the bzip2 fork flush of the packaged velveth, and the velvetg options
// (-long_mult_cutoff, -long_cov_cutoff, -min_pair_count, -cov_cutoff, -exp_cov, -ins_length[2][_sd], -ins_length_long[_sd], -min_contig_lgth, -coverage_mask).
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

    /// <summary>The 9 -shortPaired -sam / -bam rows (of 64 paired ones) whose Pebble result differs from real velvetg (the 46 single-read rows are all equal): open, frozen as expected differences.</summary>
    private static readonly string[] OpenSamRows = ["sam7", "sam19", "sam30", "sam33", "sam45", "sam50", "sam53", "sam63", "sam84"];

    /// <summary>The 5 of 110 rows with a -reference behind another read AND a read behind it that velvetg handles like the real one (the reference is a sequence without k-mers there); the other 105 are open.</summary>
    private static readonly string[] EqualLateReferenceRows = ["latequirk27", "latequirk39", "latequirk53", "latequirk76", "latequirk90"];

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

    /// <summary>F1642: -reference (exact, partial, reverse strand, two sequences, diverged) with short, paired and long reads, the reference first or last on the command line: 109 of 110 rows equal; the one open row differs in the text of one node.</summary>
    [Test]
    public void References_EqualRealVelvetg_ExceptOneOpenRow() => Assert.That(Differing("reference"), Is.EqualTo(new[] { "reference21" }));

    /// <summary>F1643-F1645: -fasta / -fasta.gz / -fastq / -fastq.gz / -raw / -raw.gz / -fmtAuto (plain, gzip, bzip2), -separate, two libraries, every category, any file order with the reference first or last: Sequences file byte for byte and the velvetg outputs on all 110 rows.</summary>
    [Test]
    public void ReadFileFormats_EqualRealVelvet() => Assert.That(Describe("formats"), Is.Empty);

    /// <summary>F1650: a bzip2 -fmtAuto file opened behind a Sequences file of any length (1 to 120 reads, FastA / FastQ / raw): the packaged velveth writes the last (bytes mod 4096) bytes of its buffer twice; 102 rows equal, the 8 rows whose duplicated tail starts inside a header line are refused by velvetg ("Irregular sequence file") and by the port.</summary>
    [Test]
    public void Bzip2ForkFlush_EqualRealVelvet() => Assert.That(Describe("forkflush"), Is.Empty);

    /// <summary>F1646: -sam / -bam input with a -reference: reads, categories and M lines equal on all 110 rows; the velvetg result equals real on the 46 single-read rows and 55 of 64 paired ones; the 9 others are open.</summary>
    [Test]
    public void SamBamReads_EqualRealVelvet_ExceptNineOpenPairedRows()
    {
        Assert.That(Differing("sam"), Is.EqualTo(OpenSamRows));
        Assert.That(Rows("sam").Where(r => !r.GetProperty("paired").GetBoolean()).All(r => VelvetR19cRunner.Diff(r).Count == 0), Is.True);
    }

    /// <summary>F1652: a -reference file that follows another read (velveth hashes no roadmap for it or for the reads behind it): the port models it as a sequence without k-mers, which is exact for 5 of 110 rows; 105 differ (open, frozen).</summary>
    [Test]
    public void ReferenceBehindAnotherRead_IsAnOpenDifference() => Assert.That(Rows("latequirk").Select(r => r.GetProperty("name").GetString()!).Except(Differing("latequirk")), Is.EqualTo(EqualLateReferenceRows));

    /// <summary>F1654: evidence for the Rock Band default (not flipped): on the 20 single-library -long rows with an odd k the node route equals real velvetg on all of them, the default unitig-string route on none (with the F954 corpus: 30/30 vs 2/30).</summary>
    [Test]
    public void RockBandRoutes_NodeRouteEqualsRealVelvetg_StringRouteDoesNot()
    {
        var routes = Rows("long").Select(VelvetR19cRunner.RockBandRoutes).Where(x => x is not null).Select(x => x!.Value).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(routes, Has.Count.EqualTo(20));
            Assert.That(routes.Count(x => x.NodeRoute), Is.EqualTo(20));
            Assert.That(routes.Count(x => x.StringRoute), Is.LessThanOrEqualTo(2));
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

    private static string Sha(byte[] data) => Convert.ToHexStringLower(System.Security.Cryptography.SHA256.HashData(data));
}
