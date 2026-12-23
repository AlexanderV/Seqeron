using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;
using BigBedWriteOptions = Seqeron.Genomics.IO.BigBedWriteOptions; // the bedToBigBed options; Seqeron.Genomics.Infrastructure has the Biopython alignment writer ones

#pragma warning disable S2699 // every test asserts through Fuzz (type of the exception, completion)

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Mutation fuzzing of the B20 readers and validators (checklist docs/checklists/03_FUZZING.md, FileIO area):
/// valid seed documents are bit-flipped, truncated, spliced and duplicated (fixed seeds, reproducible). Each
/// reader is enumerated completely and may raise only its documented exception types, must finish (a hang fails
/// the test), and <c>Validate</c> / <c>TryParse</c> surfaces must not throw at all.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("IO")]
public class B20IoFuzzTests
{
    private static readonly TimeSpan Limit = TimeSpan.FromSeconds(60);

    private const string Vcf =
        "##fileformat=VCFv4.4\n##contig=<ID=chr1,length=10000>\n##contig=<ID=chr2,length=5000>\n" +
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n" +
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n" +
        "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"len\">\n" +
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n##FILTER=<ID=q10,Description=\"Low\">\n" +
        "##ALT=<ID=DEL,Description=\"Deletion\">\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n" +
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n" +
        "chr1\t100\trs1\tA\tG,T\t30.5\tPASS\tDP=200;AF=0.5,.\tGT:AD\t0|1:3,4,5\t./.:.\n" +
        "chr1\t400\t.\tACGT\t<DEL>\t.\tq10\tEND=500;SVLEN=100\tGT\t1\t0/0/1\n" +
        "chr2\t7\t.\tC\t.\t.\t.\t.\tGT:AD\t0/0:40000\t.\n";

    private const string Gff =
        "##gff-version 3\n##sequence-region c1 1 1000\nc1\tsrc\tgene\t10\t500\t.\t+\t.\tID=g1;Name=a%3Bb\n" +
        "c1\tsrc\tmRNA\t10\t500\t.\t+\t.\tID=t1;Parent=g1\nc1\tsrc\tCDS\t10\t90\t1.5\t+\t0\tID=c1;Parent=t1\n" +
        "c1\tsrc\tmatch\t20\t60\t.\t+\t.\tTarget=q 1 41 +;Gap=M20 D1 M20\n###\n##FASTA\n>c1\nACGTACGT\n";

    private const string Bed =
        "track name=x\nchr1\t10\t500\tn\t900\t+\t20\t400\t255,0,0\t3\t10,20,30,\t0,100,460,\nchr2\t0\t0\n";

    private const string Fastq = "@r1 d\nACGTN\n+r1 d\nII!#5\n@r2\nAC\nGT\n+\nII\nII\n";

    private const string Fasta = ">a desc\nACGTACGT\nACGT\n;comment\n>b\n\n>c\nNNRY\n";

    private const string GenBank =
        "LOCUS       X                         20 bp    DNA     linear   BCT 01-JAN-2020\n" +
        "DEFINITION  test.\nACCESSION   X1\nVERSION     X1.1\nKEYWORDS    .\nSOURCE      s\n  ORGANISM  s\n            Bacteria.\n" +
        "REFERENCE   1  (bases 1 to 20)\n  AUTHORS   A,B.\n  TITLE     t\n  JOURNAL   j\n" +
        "FEATURES             Location/Qualifiers\n     source          1..20\n                     /organism=\"s\"\n" +
        "     CDS             complement(join(<1..5,8..>12))\n                     /codon_start=1\n                     /note=\"a\"\"b\n                     c\"\n" +
        "ORIGIN\n        1 acgtacgtac gtacgtacgt\n//\n";

    private const string Embl =
        "ID   X1; SV 1; linear; genomic DNA; STD; PRO; 20 BP.\nXX\nAC   X1;\nXX\nDT   01-JAN-2020 (Rel. 1, Created)\nDE   test\nXX\n" +
        "KW   .\nXX\nOS   s\nOC   Bacteria.\nXX\nRN   [1]\nRP   1-20\nRA   A B.;\nRT   \"t\";\nRL   j.\nXX\n" +
        "FH   Key             Location/Qualifiers\nFT   source          1..20\nFT                   /organism=\"s\"\n" +
        "FT   CDS             join(1..5,complement(8..12),J00001.1:1..3)\nXX\nSQ   Sequence 20 BP; 5 A; 5 C; 5 G; 5 T; 0 other;\n" +
        "     acgtacgtac gtacgtacgt                                                    20\n//\n";

    // ── mutation engine ──────────────────────────────────────────────────────────────────

    private static byte[] Mutate(byte[] seed, Random random)
    {
        var data = new List<byte>(seed);
        int edits = 1 + random.Next(4);
        for (int e = 0; e < edits && data.Count > 0; e++)
        {
            int at = random.Next(data.Count);
            int length = Math.Min(data.Count - at, 1 + random.Next(16));
            switch (random.Next(7))
            {
                case 0: data[at] ^= (byte)(1 << random.Next(8)); break;
                case 1: data[at] = (byte)random.Next(256); break;
                case 2: data.RemoveRange(at, length); break;
                case 3: data.RemoveRange(at, data.Count - at); break;
                case 4: data.InsertRange(at, data.GetRange(at, length)); break;
                case 5: data[at] = "\t\n\r;:=,<>()./\"%#|0-9*@+"u8[random.Next(23)]; break;
                default:
                    var extreme = new byte[] { 0, 0xFF, 0x7F, 0x80, 0xFF, 0xFF, 0xFF, 0x7F };
                    for (int i = 0; i < 4 && at + i < data.Count; i++)
                        data[at + i] = extreme[random.Next(extreme.Length)];
                    break;
            }
        }

        return data.ToArray();
    }

    /// <summary>Runs <paramref name="read"/> over <paramref name="iterations"/> mutants of <paramref name="seed"/>.</summary>
    private static void Fuzz(byte[] seed, int iterations, int rngSeed, Action<byte[]> read, params Type[] allowed)
    {
        var random = new Random(rngSeed);
        string? failure = null;
        int iteration = 0;
        var work = Task.Run(() =>
        {
            for (; iteration < iterations && failure == null; iteration++)
            {
                var mutant = Mutate(seed, random);
                try
                {
                    read(mutant);
                }
                catch (Exception e) when (allowed.Any(t => t.IsInstanceOfType(e)))
                {
                }
                catch (Exception e)
                {
                    failure = $"iteration {iteration} (seed {rngSeed}): {e.GetType().Name}: {e.Message}\n" +
                              $"{e.StackTrace}\ninput(base64)={Convert.ToBase64String(mutant)}";
                }
            }
        });

        Assert.That(work.Wait(Limit), Is.True, $"reader did not finish at iteration {iteration} (seed {rngSeed})");
        Assert.That(failure, Is.Null);
    }

    private static void FuzzText(string seed, int iterations, int rngSeed, Action<string> read, params Type[] allowed) =>
        Fuzz(Encoding.UTF8.GetBytes(seed), iterations, rngSeed, bytes => read(Encoding.UTF8.GetString(bytes)), allowed);

    // ── text readers ─────────────────────────────────────────────────────────────────────

    [Test]
    public void VcfValidate_NeverThrows() =>
        FuzzText(Vcf, 3000, 101, text => _ = VcfParser.Validate(text));

    [Test]
    public void VcfParse_AndDerivedQueries_NeverThrow() =>
        FuzzText(Vcf, 3000, 102, text =>
        {
            var (header, records) = VcfParser.ParseWithHeader(text);
            var list = records.ToList();
            _ = VcfParser.CalculateStatistics(list);
            _ = VcfParser.CalculateTiTvRatio(list);
            _ = VcfParser.FilterByRegion(list, "chr1", 1, 1000, VcfParser.VcfRegionOverlap.Variant).ToList();
            foreach (var record in list)
            {
                _ = VcfParser.GetRecordEnd(record);
                for (int i = 0; i < record.Alt.Length; i++)
                    _ = (VcfParser.ClassifyVariant(record, i), VcfParser.GetVariantLength(record, i));
                for (int s = 0; s < (record.Samples?.Count ?? 0); s++)
                    _ = (VcfParser.IsHet(record, s), VcfParser.GetAlleleDepth(record, s), VcfParser.GetReadDepth(record, s));
            }

            VcfParser.WriteToStream(TextWriter.Null, list, header);
        });

    [Test]
    public void GffParse_AndModels_NeverThrow() =>
        FuzzText(Gff, 3000, 103, text =>
        {
            var records = GffParser.Parse(text).ToList();
            _ = GffParser.BuildGeneModels(records).ToList();
            foreach (var record in records)
                _ = (GffParser.GetTarget(record), GffParser.GetGap(record), GffParser.GetGapBlocks(record));
        });

    [Test]
    public void GffParseDocument_ThrowsOnlyArgumentException() =>
        FuzzText(Gff, 3000, 115, text => _ = GffParser.ParseDocument(text), typeof(ArgumentException));

    [Test]
    public void BedParse_NeverThrows() =>
        FuzzText(Bed, 3000, 104, text =>
        {
            var records = BedParser.Parse(text).ToList();
            _ = BedParser.MergeOverlapping(records).ToList();
            _ = records.Select(r => r.HasBlocks ? BedParser.ExpandBlocks(r).Count() : 0).ToList();
        });

    [Test]
    public void FastqParse_ThrowsOnlyFormatException() =>
        FuzzText(Fastq, 4000, 105, text => _ = FastqParser.Parse(text).ToList(), typeof(FormatException));

    [Test]
    public void FastaParse_ThrowsOnlyArgumentException() =>
        FuzzText(Fasta, 3000, 106, text =>
        {
            _ = FastaParser.Parse(text, SequenceAlphabet.IupacNucleotide).ToList();
            _ = FastaParser.Parse(text).ToList();
        }, typeof(ArgumentException));

    [Test]
    public void GenBankParse_AndFeatureUse_NeverThrows() =>
        FuzzText(GenBank, 3000, 107, text =>
        {
            foreach (var record in GenBankParser.Parse(text))
            {
                foreach (var feature in record.Features)
                    _ = GenBankParser.ExtractSequence(record, feature.Location);
                _ = GenBankParser.ToGenBankString(record);
            }
        });

    [Test]
    public void EmblParse_AndConversion_NeverThrows() =>
        FuzzText(Embl, 3000, 108, text =>
        {
            foreach (var record in EmblParser.Parse(text))
            {
                foreach (var feature in record.Features)
                    _ = EmblParser.ExtractSequence(record, feature.Location);
                _ = GenBankParser.ToGenBankString(EmblParser.ToGenBank(record));
            }
        });

    [Test]
    public void LocationParsers_NeverThrow() =>
        FuzzText("complement(join(<1..5,J00001.1:8..>12,14^15,order(16.20,complement(22))))", 20000, 109, text =>
        {
            _ = FeatureLocationHelper.TryParseLocation(text, out var segments);
            _ = GenBankParser.ParseLocation(text);
            _ = EmblParser.ParseLocation(text);
            Assert.That(segments, Is.Not.Null);
        });

    [Test]
    public void CigarTryParse_NeverThrows_AndAcceptsOnlyItsOwnSpelling() =>
        FuzzText("5H3S10M2I1D4N6=1X2P268435455M7S", 20000, 110, text =>
        {
            if (!Cigar.TryParse(text, out var operations, out var error))
            {
                Assert.That(error, Is.Not.Null);
                Assert.That(() => Cigar.Parse(text), NUnit.Framework.Throws.TypeOf<FormatException>());
                return;
            }

            foreach (var op in operations)
                Assert.That(op.Length, Is.InRange(0, Cigar.MaxOperationLength));
            _ = (Cigar.HasValidClipping(operations), Cigar.QueryLength(operations), Cigar.ReferenceLength(operations));
            var spelled = operations.Count == 0 ? "*" : string.Concat(operations);
            Assert.That(Cigar.Parse(spelled), Is.EqualTo(operations));
        });

    [Test]
    public void SamAndAlignmentReaders_ThrowOnlyFormatException()
    {
        const string sam = "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\nr\t99\tc\t7\t30\t4M1S\t=\t37\t39\tACGTA\tIIIII\tNM:i:1\tZZ:B:c,1,2\n";
        FuzzText(sam, 3000, 111, text => _ = SequenceIO.ParseSamString(text).Select(r => r.Tags.Select(t => t.GetValue()).ToList()).ToList(),
            typeof(FormatException));
        FuzzText("CLUSTAL W (1.83)\n\na   ACGT-ACGT 8\nb   ACGTTACGT 9\n    **** ****\n", 2000, 112,
            text => _ = SequenceIO.ParseClustal(new StringReader(text)).ToList(), typeof(FormatException));
        FuzzText(" 2 8\nalpha     ACGT\nbeta      ACGA\n\nACGT\nTTTT\n", 2000, 113,
            text => _ = SequenceIO.ParsePhylip(new StringReader(text)).ToList(), typeof(FormatException));
    }

    [Test]
    public void AutoSqlParse_ThrowsOnlyFormatException() =>
        FuzzText("table t \"c\"\n(\nstring chrom; \"c\"\nuint chromStart; \"s\"\nint[blockCount] blockSizes; \"b\"\n" +
                 "enum(a,b) kind; \"k\"\nobject point[2] pts; \"p\"\n)\nobject point \"p\"\n(\nint x; \"x\"\n)\n", 5000, 114,
            text => _ = AutoSqlDefinition.ParseAll(text), typeof(FormatException));

    // ── binary readers ───────────────────────────────────────────────────────────────────

    private string _directory = null!;

    [OneTimeSetUp]
    public void CreateDirectory() => _directory = Directory.CreateTempSubdirectory("seqeron-fuzz-").FullName;

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    private string File_(string name) => Path.Combine(_directory, name);

    private static byte[] Bgzf(byte[] data)
    {
        var output = new MemoryStream();
        using (var writer = new BgzfWriter(output, leaveOpen: true))
            writer.Write(data);
        return output.ToArray();
    }

    private static byte[] Bcf()
    {
        var (header, records) = VcfParser.ParseWithHeader(Vcf);
        var output = new MemoryStream();
        using (var writer = new BcfWriter(output, header, leaveOpen: true))
        {
            foreach (var record in records)
                writer.Write(record);
        }

        return output.ToArray();
    }

    [Test]
    public void BgzfReader_ThrowsOnlyInvalidData()
    {
        var seed = Bgzf(Encoding.ASCII.GetBytes(Vcf));
        Fuzz(seed, 4000, 201, bytes =>
        {
            using var reader = new BgzfReader(new MemoryStream(bytes));
            var buffer = new byte[512];
            while (reader.Read(buffer) > 0)
            {
            }
        }, typeof(InvalidDataException));
    }

    [Test]
    public void BcfReader_ThrowsOnlyInvalidData() =>
        Fuzz(Bcf(), 6000, 202, bytes =>
        {
            using var reader = new BcfReader(new MemoryStream(bytes));
            _ = reader.ReadRecords().ToList();
        }, typeof(InvalidDataException));

    [Test]
    public void CompressedPathReaders_OfMutatedGzip_ThrowOnlyDocumentedTypes()
    {
        var gzip = new MemoryStream();
        using (var z = new GZipStream(gzip, CompressionLevel.Optimal, leaveOpen: true))
            z.Write(Encoding.ASCII.GetBytes(Fastq));
        var path = File_("mutant.fastq.gz");
        Fuzz(gzip.ToArray(), 600, 203, bytes =>
        {
            File.WriteAllBytes(path, bytes);
            _ = FastqParser.ParseFile(path).ToList();
        }, typeof(InvalidDataException), typeof(FormatException));
    }

    [Test]
    public void TabixIndexAndReader_ThrowOnlyDocumentedTypes()
    {
        var data = File_("seed.bed.gz");
        File.WriteAllBytes(data, Bgzf("chr1\t10\t50\ta\nchr1\t20000\t50000\tb\nchr2\t1\t2\tc\n"u8.ToArray()));
        foreach (bool csi in new[] { false, true })
        {
            var index = TabixIndexWriter.Build(data, TabixConfig.Bed, csi);
            byte[] plain;
            using (var reader = BgzfReader.Open(index))
            {
                var all = new MemoryStream();
                reader.CopyTo(all);
                plain = all.ToArray();
            }

            var mutated = File_("mutant.idx");
            Fuzz(plain, 1500, 204, bytes =>
            {
                File.WriteAllBytes(mutated, Bgzf(bytes));
                using var tabix = TabixReader.Open(data, mutated);
                foreach (var name in tabix.SequenceNames)
                    _ = tabix.Query(name, 1, 100000).Take(100).ToList();
            }, typeof(InvalidDataException), typeof(NotSupportedException));
        }
    }

    [TestCase(false)]
    [TestCase(true)]
    public void BigBedReader_ThrowsOnlyInvalidData(bool compress)
    {
        var items = Enumerable.Range(0, 40).Select(i => new BigBedItem(i < 20 ? "chr1" : "chr2", i % 20 * 100, i % 20 * 100 + 150,
            $"n{i}\t5\t+"));
        var sizes = new Dictionary<string, long> { ["chr1"] = 5000, ["chr2"] = 5000 };
        var output = new MemoryStream();
        BigBedWriter.Write(output, items, sizes, new BigBedWriteOptions
        {
            Compress = compress,
            BlockSize = 4,
            ItemsPerSlot = 4,
            ExtraIndexFields = ["name"]
        });
        Fuzz(output.ToArray(), 3000, 205, bytes =>
        {
            using var reader = new BigBedReader(new MemoryStream(bytes));
            _ = reader.ReadItems().Take(1000).ToList();
            _ = reader.Query("chr1", 0, 5000).Take(1000).ToList();
            _ = reader.ReadTotalSummary();
            _ = reader.Summarize("chr1", 0, 5000, 10);
            if (reader.GetIndexedFields().Contains("name"))
                _ = reader.QueryByName("n3");
        }, typeof(InvalidDataException), typeof(ArgumentException));
    }
}
