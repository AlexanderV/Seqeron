// ASSEMBLY-DBG-001 (abyss-pe aligners) - bwa index / aln / samse / sampe, FASTA / FASTQ / BAM input, the @PG line of bwa mem.
// Oracle: the real bwa 0.7.17-r1188 (tools/review/oracles/B10/bwa_aln_real_oracle.py); index files, .sai bytes and every SAM line are compared unchanged.

using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class BwaAln_Tests
{
    private static readonly string[] IndexExtensions = ["amb", "ann", "bwt", "pac", "sa"];

    private static BwaAlnOptions Parse(IReadOnlyList<string> a)
    {
        var o = new BwaAlnOptions();
        var rest = new Queue<string>(a);
        int I() => int.Parse(rest.Dequeue(), CultureInfo.InvariantCulture);
        while (rest.TryDequeue(out string? name))
        {
            switch (name)
            {
                case "-n":
                    string v = rest.Dequeue();
                    o = v.Contains('.') ? o with { MissingProbability = double.Parse(v, CultureInfo.InvariantCulture), MaxDifferences = null } : o with { MaxDifferences = int.Parse(v, CultureInfo.InvariantCulture) };
                    break;
                case "-o": o = o with { MaxGapOpens = I() }; break;
                case "-e": o = o with { MaxGapExtensions = I() }; break;
                case "-i": o = o with { IndelEndSkip = I() }; break;
                case "-d": o = o with { MaxDeletionOccurrences = I() }; break;
                case "-l": o = o with { SeedLength = I() }; break;
                case "-k": o = o with { MaxSeedDifferences = I() }; break;
                case "-m": o = o with { MaxEntries = I() }; break;
                case "-t": o = o with { Threads = I() }; break;
                case "-M": o = o with { MismatchPenalty = I() }; break;
                case "-O": o = o with { GapOpenPenalty = I() }; break;
                case "-E": o = o with { GapExtensionPenalty = I() }; break;
                case "-R": o = o with { MaxTop2 = I() }; break;
                case "-q": o = o with { TrimQuality = I() }; break;
                case "-L": o = o with { LogGapPenalty = true }; break;
                case "-N": o = o with { NonIterative = true, MaxTop2 = null }; break;
                case "-I": o = o with { Illumina13Qualities = true }; break;
                case "-Y": o = o with { CasavaFilter = true }; break;
                case "-B": o = o with { BarcodeLength = I() }; break;
            }
        }

        return o;
    }

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static void Run(JsonElement row, string directory, Dictionary<string, int> features)
    {
        string P(string name) => Path.Combine(directory, name);
        var files = row.GetProperty("files");
        foreach (var f in files.EnumerateObject()) File.WriteAllBytes(P(f.Name), Convert.FromBase64String(f.Value.GetString()!));
        byte[] Real(string name) => Convert.FromBase64String(files.GetProperty(name).GetString()!);

        var built = BwaMemIndex.FromFasta(P("ref.fa"));
        built.Save(P("ours"));
        foreach (string e in IndexExtensions) Assert.That(File.ReadAllBytes(P($"ours.{e}")), Is.EqualTo(Real($"ref.fa.{e}")), $"seed {row.GetProperty("seed")}: .{e}");
        bool load = row.GetProperty("load").GetBoolean();
        var index = load ? BwaMemIndex.Load(P("ref.fa")) : built;
        if (load)
        {
            index.Save(P("again"));
            foreach (string e in IndexExtensions) Assert.That(File.ReadAllBytes(P($"again.{e}")), Is.EqualTo(Real($"ref.fa.{e}")), $"loaded .{e}");
        }

        var args = Strings(row, "aln");
        var options = Parse(args);
        bool pe = row.GetProperty("pe").GetBoolean(), bam = args.Contains("-b");
        var reads = new List<IReadOnlyList<BwaMemRead>>();
        var sais = new List<BwaSai>();
        for (int e = 1; e <= (pe ? 2 : 1); e++)
        {
            var which = !pe ? BwaBamReads.None : e == 1 ? BwaBamReads.First : BwaBamReads.Second;
            var o = bam ? options with { Bam = which } : options;
            var r = bam ? BwaMemIndex.ReadBamReads(P("in.bam"), which) : BwaMemIndex.ReadReads(P($"r{e}.fq"));
            var sai = index.AlignAln(r, o);
            using var written = new MemoryStream();
            sai.Write(written);
            Assert.That(written.ToArray(), Is.EqualTo(Real($"r{e}.sai")), $"seed {row.GetProperty("seed")} {string.Join(' ', args)}: .sai {e}");
            using var real = File.OpenRead(P($"r{e}.sai"));
            var read = BwaSai.Read(real);
            using var rewritten = new MemoryStream();
            read.Write(rewritten);
            Assert.That(rewritten.ToArray(), Is.EqualTo(Real($"r{e}.sai")), "read + write of the real .sai");
            reads.Add(r);
            sais.Add(read);
        }

        var s = Strings(row, "sam");
        string? Value(string key) => s.IndexOf(key) is var i and >= 0 ? s[i + 1] : null;
        int? Number(string key) => Value(key) is { } v ? int.Parse(v, CultureInfo.InvariantCulture) : null;
        string? rg = Value("-r");
        var lines = index.AlnSamHeader(rg, row.GetProperty("cl").GetString()).ToList();
        if (!pe)
        {
            var o = new BwaSamseOptions { ReadGroupLine = rg };
            if (Number("-n") is { } n) o = o with { MaxHits = n };
            lines.AddRange(index.Samse(sais[0], reads[0], o).Select(x => x.ToSamLine()));
        }
        else
        {
            var o = new BwaSampeOptions { ReadGroupLine = rg, SmithWaterman = !s.Contains("-s"), DisableInsertSizeEstimate = s.Contains("-A") };
            if (Number("-a") is { } a) o = o with { MaxInsertSize = a };
            if (Number("-o") is { } oo) o = o with { MaxOccurrences = oo };
            if (Number("-n") is { } n) o = o with { MaxHits = n };
            if (Number("-N") is { } nn) o = o with { MaxHitsDiscordant = nn };
            if (Value("-c") is { } c) o = o with { ChimericPrior = double.Parse(c, CultureInfo.InvariantCulture) };
            var result = index.Sampe(sais[0], reads[0], sais[1], reads[1], o);
            foreach (var (first, second) in result.Pairs)
            {
                lines.Add(first.ToSamLine());
                lines.Add(second.ToSamLine());
            }
        }

        var want = System.Text.Encoding.UTF8.GetString(Real("out.sam")).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        Assert.That(lines, Is.EqualTo(want), $"seed {row.GetProperty("seed")} {string.Join(' ', args)} {string.Join(' ', s)}");

        void Count(string key, bool hit) => features[key] = features.GetValueOrDefault(key) + (hit ? 1 : 0);
        Count("se", !pe);
        Count("pe", pe);
        Count("bam", bam);
        foreach (string line in want.Where(l => l[0] != '@'))
        {
            Count("records", true);
            Count("XA", line.Contains("\tXA:Z:", StringComparison.Ordinal));
            Count("XN", line.Contains("\tXN:i:", StringComparison.Ordinal));
            Count("XC", line.Contains("\tXC:i:", StringComparison.Ordinal));
            Count("BC", line.Contains("\tBC:Z:", StringComparison.Ordinal));
            Count("RG", line.Contains("\tRG:Z:", StringComparison.Ordinal));
            Count("mateSW", line.Contains("\tXT:A:M", StringComparison.Ordinal));
            var cigar = line.Split('\t')[5];
            Count("gapped", cigar.Contains('I') || cigar.Contains('D'));
        }
    }

    [Test]
    public void IndexAlnSamseSampe_MatchRealBwaByteForByte()
    {
        var features = new Dictionary<string, int>(StringComparer.Ordinal);
        string directory = Directory.CreateTempSubdirectory("bwa-aln-").FullName;
        int compared = 0;
        try
        {
            int row = 0;
            foreach (var r in OracleData.ReadRows("bwa_aln_r33c.jsonl.gz"))
            {
                string sub = Directory.CreateDirectory(Path.Combine(directory, (row++).ToString(CultureInfo.InvariantCulture))).FullName;
                if (r.GetProperty("error").ValueKind != JsonValueKind.Null) continue; // bwa itself fails (mates dropped by -Y / -B)
                Run(r, sub, features);
                compared++;
            }
        }
        finally
        {
            Directory.Delete(directory, true);
        }

        TestContext.Out.WriteLine(string.Join(", ", features.Select(f => $"{f.Key}={f.Value}")));
        Assert.That(compared, Is.GreaterThanOrEqualTo(45));
        Assert.That(new[] { "se", "pe", "bam", "XA", "XN", "XC", "BC", "RG", "mateSW", "gapped" }.Where(k => features.GetValueOrDefault(k) == 0), Is.Empty);
        Assert.That(features["records"], Is.GreaterThanOrEqualTo(3000));
    }

    [Test]
    public void AlignAlnSamse_WritesTheOptionalFieldsOfBwa_AndCanOmitThem()
    {
        // real `bwa aln | bwa samse` 0.7.17 on the 93 bp reference of the oracle notes: XT:A:U NM:i:0 X0:i:1 X1:i:0 XM:i:0 XO:i:0 XG:i:0 MD:Z:37
        const string reference = "ACGTACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGACCAGTTAACGGATGCATGCCCGGGTTTAAACGATCGATCGTAGCTAGCTAGG";
        const string read = "ACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGA";
        var index = new BwaMemIndex(["c1"], [reference]);
        var reads = new List<BwaMemRead> { new("r1", read, new string('I', read.Length)) };
        var sai = index.AlignAln(reads);
        Assert.That(index.Samse(sai, reads)[0].ToSamLine(), Is.EqualTo(
            $"r1\t0\tc1\t5\t37\t37M\t*\t0\t0\t{read}\t{new string('I', 37)}\tXT:A:U\tNM:i:0\tX0:i:1\tX1:i:0\tXM:i:0\tXO:i:0\tXG:i:0\tMD:Z:37"));
        Assert.That(index.Samse(sai, reads, new BwaSamseOptions { OmitOptionalFields = true })[0].Tags, Is.Empty);
        Assert.That(index.AlnSamHeader(), Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:93", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" }));
        Assert.That(index.SamHeader(new BwaMemSamOptions { CommandLine = "bwa mem r.fa q.fq" }),
            Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:93", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188\tCL:bwa mem r.fa q.fq" }));
        Assert.That(index.SamHeader(new BwaMemSamOptions { OmitProgramLine = true }), Is.EqualTo(new[] { "@SQ\tSN:c1\tLN:93" }));
    }

    [Test]
    public void ReadReads_ReadsFastaAndGzipFastq_AndRefusesOtherFiles()
    {
        string directory = Directory.CreateTempSubdirectory("bwa-reads-").FullName;
        try
        {
            string fasta = Path.Combine(directory, "a.fa");
            File.WriteAllText(fasta, ">r1/1 the comment\nACgt\nNN\n");
            Assert.That(BwaMemIndex.ReadReads(fasta), Is.EqualTo(new[] { new BwaMemRead("r1/1", "ACgtNN", null, "the comment") }));
            string fastq = Path.Combine(directory, "a.fq.gz");
            using (var file = File.Create(fastq))
            using (var gzip = new System.IO.Compression.GZipStream(file, System.IO.Compression.CompressionLevel.Optimal))
                gzip.Write("@q\nAC\n+\n@I\n"u8);
            Assert.That(BwaMemIndex.ReadReads(fastq), Is.EqualTo(new[] { new BwaMemRead("q", "AC", "@I") }));
            string other = Path.Combine(directory, "a.txt");
            File.WriteAllText(other, "ACGT\n");
            Assert.Throws<InvalidDataException>(() => BwaMemIndex.ReadReads(other));
            Assert.Throws<InvalidDataException>(() => BwaMemIndex.ReadBamReads(other));
        }
        finally
        {
            Directory.Delete(directory, true);
        }
    }

    [Test]
    public void Sampe_RefusesPairsWithDifferentNamesOrCounts_AndForeignSai()
    {
        var index = new BwaMemIndex(["c"], ["ACGGTCAGTTCAGGATCCATGACGATGACCAGTAGGACCAGTTAACGGATGCATG"]);
        var one = new List<BwaMemRead> { new("a", "ACGGTCAGTTCAGGATCC") };
        var two = new List<BwaMemRead> { new("b", "ACGGTCAGTTCAGGATCC") };
        var sai = index.AlignAln(one);
        Assert.Throws<ArgumentException>(() => index.Sampe(sai, one, index.AlignAln(two), two));
        Assert.Throws<ArgumentException>(() => index.Samse(sai, [.. one, .. two]));
        var foreign = sai with { Hits = [[new BwaAlnHit(0, 0, 0, 0, 0, 500, 600, 0)]] };
        Assert.Throws<ArgumentException>(() => index.Samse(foreign, one));
        Assert.Throws<InvalidDataException>(() => BwaSai.Read(new MemoryStream("SAI\u0002"u8.ToArray())));
        Assert.Throws<ArgumentException>(() => index.AlignAln(one, new BwaAlnOptions { SeedLength = 0 }));
    }
}
