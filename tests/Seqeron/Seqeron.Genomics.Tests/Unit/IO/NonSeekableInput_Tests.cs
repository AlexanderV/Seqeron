using System.Diagnostics;
using System.IO.Compression;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

// Every path reader reads a pipe or FIFO (/dev/stdin, process substitution) as it reads a file, plain or compressed,
// and the VCF file readers stream (audit items A4-1, A4-2).
[TestFixture]
[Category("PARSE-VCF-001")]
public class NonSeekableInput_Tests
{
    private const int Records = 4000; // text above 65280 bytes: at least two BGZF blocks

    private string _directory = null!;

    [OneTimeSetUp]
    public void Create() => _directory = Directory.CreateTempSubdirectory("seqeron-fifo-").FullName;

    [OneTimeTearDown]
    public void Remove() => Directory.Delete(_directory, recursive: true);

    private static string Lines(Func<int, string> line, string header = "") =>
        header + string.Concat(Enumerable.Range(1, Records).Select(line));

    private const string VcfHeaderText =
        "##fileformat=VCFv4.3\n##contig=<ID=1,length=100000000>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    private static readonly string Vcf = Lines(i => $"1\t{i * 10}\trs{i * 7919}\tA\tG\t{i % 90}\tPASS\tDP={i % 50}\n", VcfHeaderText);

    private static string Join<T>(IEnumerable<T> items, Func<T, string> text) => string.Join('\n', items.Select(text));

    private static string VcfText(IEnumerable<VcfParser.VcfRecord> records) =>
        Join(records, r => $"{r.Chrom} {r.Pos} {r.Id} {r.Ref} {string.Join(',', r.Alt)} {r.Qual} {r.Info["DP"]}");

    // Each reader returns everything it read, as text.
    private static readonly Dictionary<string, (string Text, Func<string, string> Read)> Readers = new()
    {
        ["vcf"] = (Vcf, p => VcfText(VcfParser.ParseFile(p))),
        ["vcfHeader"] = (Vcf, p =>
        {
            var (header, records) = VcfParser.ParseFileWithHeader(p);
            return header.FileFormat + header.InfoFields.Count + "\n" + VcfText(records);
        }),
        ["vcfValidate"] = (Vcf, p => Join(VcfParser.ValidateFile(p), d => d.ToString())),
        ["fasta"] = (Lines(i => $">s{i} d\nACGTACGTAGCATCGATCGA\n"), p => Join(FastaParser.ParseFile(p), e => e.Id + e.Sequence.Sequence)),
        ["fastaAlphabet"] = (Lines(i => $">s{i}\nACGTNNNNRYACGTACGTAC\n"),
            p => Join(FastaParser.ParseFile(p, SequenceAlphabet.IupacNucleotide), e => e.Id + e.Sequence)),
        ["fastaAsync"] = (Lines(i => $">s{i}\nACGTACGTAGCATCGATCGA\n"), p => Task.Run(async () =>
        {
            var text = new StringBuilder();
            await foreach (var e in FastaParser.ParseFileAsync(p))
                text.Append(e.Id).Append(e.Sequence.Sequence).Append('\n');
            return text.ToString();
        }).GetAwaiter().GetResult()),
        // Auto detection needs two passes: the last read alone shows that the file is Phred+64.
        ["fastqAuto"] = (Lines(i => $"@r{i}\nACGTACGTAC\n+\n{(i == Records ? "hhhhhhhhhh" : "ffffffffff")}\n"),
            p => Join(FastqParser.ParseFile(p), r => r.Id + string.Join(',', r.QualityScores))),
        ["fastqPhred33"] = (Lines(i => $"@r{i}\nACGTACGTAC\n+\nIIIII#IIII\n"),
            p => Join(FastqParser.ParseFile(p, QualityEncoding.Phred33), r => r.Id + string.Join(',', r.QualityScores))),
        ["gff"] = (Lines(i => $"1\tsrc\tgene\t{i}\t{i + 5}\t.\t+\t.\tID=g{i}\n", "##gff-version 3\n"),
            p => Join(GffParser.ParseFile(p), r => $"{r.Seqid} {r.Start} {r.End}")),
        ["bed"] = (Lines(i => $"chr1\t{i}\t{i + 5}\tf{i}\n"), p => Join(BedParser.ParseFile(p), r => $"{r.Chrom} {r.ChromStart} {r.Name}")),
        ["genbank"] = (Lines(i => $"LOCUS       s{i}   4 bp    DNA     linear   UNK 01-JAN-2000\nORIGIN\n        1 acgt\n//\n"),
            p => Join(GenBankParser.ParseFile(p), r => r.Locus + r.Sequence)),
        ["embl"] = (Lines(i => $"ID   s{i}; SV 1; linear; DNA; STD; UNC; 4 BP.\nSQ   Sequence 4 BP;\n     acgt                                                                      4\n//\n"),
            p => Join(EmblParser.ParseFile(p), r => r.Accession + r.Sequence)),
    };

    private static IEnumerable<string> ReaderNames() => Readers.Keys;

    private string Fresh(string name)
    {
        string directory = Path.Combine(_directory, Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(directory);
        return Path.Combine(directory, name);
    }

    private string Save(string name, byte[] bytes)
    {
        string path = Fresh(name);
        File.WriteAllBytes(path, bytes);
        return path;
    }

    private bool MakeFifo(string path)
    {
        try
        {
            using var mkfifo = Process.Start(new ProcessStartInfo("mkfifo") { ArgumentList = { path } })!;
            mkfifo.WaitForExit();
            return mkfifo.ExitCode == 0;
        }
        catch (System.ComponentModel.Win32Exception)
        {
            return false; // no mkfifo on this system
        }
    }

    // Assume is not allowed inside Assert.Multiple, so each test that needs a FIFO asks first.
    private void RequireFifos() => Assume.That(MakeFifo(Fresh("probe")), "this system cannot create a FIFO");

    // Runs a reader on a FIFO that another thread writes the bytes to.
    private T Fifo<T>(byte[] bytes, Func<string, T> read, string name = "input")
    {
        string path = Fresh(name);
        Assert.That(MakeFifo(path), Is.True, "mkfifo");

        var writer = Task.Run(() =>
        {
            try
            {
                using var output = new FileStream(path, FileMode.Open, FileAccess.Write);
                output.Write(bytes);
            }
            catch (IOException)
            {
                // the reader stopped early (a damaged input)
            }
        });
        try
        {
            return read(path);
        }
        finally
        {
            Assert.That(writer.Wait(TimeSpan.FromSeconds(30)), Is.True, "the FIFO was not read");
        }
    }

    private static byte[] Gzip(byte[] content)
    {
        var output = new MemoryStream();
        using (var gzip = new GZipStream(output, CompressionLevel.Optimal, leaveOpen: true))
            gzip.Write(content);
        return output.ToArray();
    }

    private static byte[] Bgzf(byte[] content)
    {
        var output = new MemoryStream();
        using (var writer = new BgzfWriter(output, leaveOpen: true))
            writer.Write(content);
        return output.ToArray();
    }

    [TestCaseSource(nameof(ReaderNames))]
    public void PathReader_ReadsAFifoAsItReadsAFile(string reader)
    {
        RequireFifos();
        var (text, read) = Readers[reader];
        var plain = Encoding.ASCII.GetBytes(text);
        string expected = read(Save("plain.txt", plain));
        Assert.That(expected, reader == "vcfValidate" ? Is.Empty : Has.Length.GreaterThan(Records));

        Assert.Multiple(() =>
        {
            Assert.That(Fifo(plain, read), Is.EqualTo(expected), "plain");
            Assert.That(Fifo(Gzip(plain), read), Is.EqualTo(expected), "gzip");
            Assert.That(Fifo(Bgzf(plain), read), Is.EqualTo(expected), "BGZF");
            Assert.That(Fifo([.. Gzip(plain[..1000]), .. Gzip(plain[1000..])], read), Is.EqualTo(expected), "two gzip members");
        });
    }

    [TestCaseSource(nameof(ReaderNames))]
    public void PathReader_RejectsTruncatedInputFromAFifo(string reader)
    {
        RequireFifos();
        var (text, read) = Readers[reader];
        var plain = Encoding.ASCII.GetBytes(text);
        byte[] gzip = Gzip(plain), bgzf = Bgzf(plain);
        (string Name, byte[] Bytes)[] damaged =
        [
            ("gzip without its trailer", gzip[..^8]),
            ("gzip cut", gzip[..(gzip.Length / 2)]),
            ("gzip trailing data", [.. gzip, .. "junk"u8]),
            ("BGZF without the marker", bgzf[..^28]),
            ("BGZF cut", bgzf[..(bgzf.Length / 2)]),
        ];

        Assert.Multiple(() =>
        {
            foreach (var (name, bytes) in damaged)
                Assert.That(() => Fifo(bytes, read), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), name);
        });
    }

    [TestCase(false)]
    [TestCase(true)]
    public void Bcf_FromAFifo(bool bgzf)
    {
        RequireFifos();
        var (header, records) = VcfParser.ParseWithHeader(Vcf);
        var raw = new MemoryStream();
        using (var writer = new BcfWriter(raw, header, leaveOpen: true))
        {
            foreach (var record in records)
                writer.Write(record);
        }

        var bytes = bgzf ? Bgzf(raw.ToArray()) : raw.ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(Fifo(bytes, Readers["vcf"].Read), Is.EqualTo(Readers["vcf"].Read(Save("a.vcf", Encoding.ASCII.GetBytes(Vcf)))));
            Assert.That(Fifo(bytes, p => VcfParser.ParseFileWithHeader(p).Records.Count()), Is.EqualTo(Records));
            Assert.That(Fifo(bytes, p => VcfParser.ValidateFile(p)), Is.Empty);
            Assert.That(Fifo(bytes, p =>
            {
                using var reader = BcfReader.Open(p);
                return reader.ReadRecords().Count();
            }), Is.EqualTo(Records));
        });
    }

    [Test]
    public void BigBedInput_ReadsACompressedFifo()
    {
        RequireFifos();
        var bed = Encoding.ASCII.GetBytes("chr1\t0\t10\nchr1\t20\t30\n");

        Assert.Multiple(() =>
        {
            Assert.That(Fifo(Gzip(bed), p => BigBedWriter.ReadBedItems(p).Count(), "a.bed.gz"), Is.EqualTo(2));
            Assert.That(Fifo(Bgzf(bed), p => BigBedWriter.ReadBedItems(p).Count(), "b.bed.gz"), Is.EqualTo(2));
        });
    }

    [Test]
    public void VcfRecords_OfAFifo_AreEnumeratedOnce()
    {
        RequireFifos();
        var bytes = Encoding.ASCII.GetBytes(VcfHeaderText + "1\t5\t.\tA\tC\t.\t.\tDP=1\n");

        Fifo(bytes, path =>
        {
            var records = VcfParser.ParseFile(path);
            Assert.That(records.Count(), Is.EqualTo(1));
            Assert.That(() => records.Count(), NUnit.Framework.Throws.InstanceOf<InvalidOperationException>());
            return true;
        });
    }

    [Test]
    public void VcfRecords_AreStreamedFromAFileThatIsReadAnew()
    {
        string path = Save("a.vcf", Encoding.ASCII.GetBytes(Vcf));
        var records = VcfParser.ParseFile(path);
        var (header, withHeader) = VcfParser.ParseFileWithHeader(path);

        Assert.That(records.Count(), Is.EqualTo(Records));
        File.AppendAllText(path, "1\t999999\t.\tA\tC\t.\t.\tDP=1\n");
        Assert.Multiple(() =>
        {
            Assert.That(header.InfoFields, Has.Count.EqualTo(1));
            Assert.That(records.Count(), Is.EqualTo(Records + 1), "not a list made by the call");
            Assert.That(withHeader.Count(), Is.EqualTo(Records + 1));
            Assert.That(withHeader.Last().Pos, Is.EqualTo(999999));
        });
    }

    [Test]
    public void VcfFileReaders_RaiseOpenErrorsAtTheCallAndTruncationDuringEnumeration()
    {
        var gzip = Gzip(Encoding.ASCII.GetBytes(Vcf));
        string truncated = Save("cut.vcf.gz", gzip[..^4]);
        string noMarker = Save("nomarker.vcf.gz", Bgzf(Encoding.ASCII.GetBytes(Vcf))[..^28]);
        string badBcf = Save("bad.bcf", [.. "BCF"u8, 2, 1, 0, 0, 0, 0]);
        string missing = Fresh("missing.vcf");

        Assert.Multiple(() =>
        {
            foreach (Func<string, object> call in new Func<string, object>[]
            {
                p => VcfParser.ParseFile(p),
                p => VcfParser.ParseFileWithHeader(p),
            })
            {
                Assert.That(() => call(missing), NUnit.Framework.Throws.InstanceOf<FileNotFoundException>());
                Assert.That(() => call(noMarker), NUnit.Framework.Throws.InstanceOf<InvalidDataException>());
                Assert.That(() => call(badBcf), NUnit.Framework.Throws.InstanceOf<InvalidDataException>());
            }

            var records = VcfParser.ParseFile(truncated);
            var (header, rest) = VcfParser.ParseFileWithHeader(truncated);
            Assert.That(header.FileFormat, Is.EqualTo("VCFv4.3"));
            Assert.That(() => records.First(), NUnit.Framework.Throws.Nothing);
            Assert.That(() => records.Count(), NUnit.Framework.Throws.InstanceOf<InvalidDataException>());
            Assert.That(() => rest.Count(), NUnit.Framework.Throws.InstanceOf<InvalidDataException>());
        });
    }

    // ValidateFile keeps only the variants at or after the current position and brings the others back when a
    // record is out of order; Validate(string) keeps them all. vcf-validator 0.10.2 rules: variants are compared
    // after trimming shared bases.
    [Test]
    public void ValidateFile_FindsDuplicateVariantsAsValidateDoes()
    {
        const string header = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        static string Line(string chrom, int position, string reference, string alt) =>
            $"{chrom}\t{position}\t.\t{reference}\t{alt}\t.\t.\t.\n";

        string content = header +
            Line("1", 10, "AAC", "AAG") +  // trimmed: 12 C>G
            Line("1", 11, "A", "T") +
            Line("1", 12, "C", "G") +      // repeats the first, behind its POS
            Line("1", 40, "A", "T") +
            Line("1", 11, "A", "T") +      // out of order: repeats a variant that had been set aside
            Line("1", 40, "A", "T") +
            Line("1", 12, "C", "G") +
            Line("2", 11, "A", "T") +      // another CHROM starts afresh
            Line("2", 50, "A", "T") +
            Line("2", 50, "A", "T");

        var fromText = VcfParser.Validate(content);
        var fromFile = VcfParser.ValidateFile(Save("dup.vcf", Encoding.ASCII.GetBytes(content)));

        Assert.Multiple(() =>
        {
            Assert.That(fromText.Where(d => d.Kind == VcfParser.VcfDiagnosticKind.DuplicateVariant).Select(d => d.Line),
                Is.EqualTo(new[] { 5, 7, 8, 9, 12 }));
            Assert.That(fromFile, Is.EqualTo(fromText));
        });
    }

    // Lines longer than the read buffer, and CR LF split between two reads of it.
    [Test]
    public void ValidateFile_LongLinesAndSeparatorsAcrossBuffers()
    {
        const string header = "##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        Assert.Multiple(() =>
        {
            foreach (int length in new[] { 65534, 65535, 65536, 65537, 200_000 })
            {
                string content = "##fileformat=VCFv4.3\n##x=" + new string('a', length - 4 - "##fileformat=VCFv4.3\n".Length) +
                    "\r\n" + header[header.IndexOf('#', 2)..] + "1\t5\t.\tA\tC\t.\t.\t.\r";
                var diagnostics = VcfParser.ValidateFile(Save("long.vcf", Encoding.ASCII.GetBytes(content)));

                Assert.That(diagnostics, Is.EqualTo(VcfParser.Validate(content)), $"{length}");
                Assert.That(diagnostics.Single().Kind, Is.EqualTo(VcfParser.VcfDiagnosticKind.InvalidLineSeparator), $"{length}");
            }
        });
    }

    // A UTF-32 byte order mark is recognised behind the peeked bytes, as StreamReader recognises it in a file.
    [Test]
    public void ByteOrderMarks_AreRecognised()
    {
        RequireFifos();
        const string text = VcfHeaderText + "1\t5\t.\tA\tC\t.\t.\tDP=1\n";
        Assert.Multiple(() =>
        {
            foreach (var encoding in new Encoding[] { new UTF8Encoding(true), Encoding.Unicode, Encoding.BigEndianUnicode, Encoding.UTF32 })
            {
                byte[] bytes = [.. encoding.GetPreamble(), .. encoding.GetBytes(text)];
                string path = Save("bom.vcf", bytes);
                Assert.That(VcfParser.ParseFile(path).Single().Pos, Is.EqualTo(5), encoding.WebName);
                Assert.That(VcfParser.ValidateFile(path).Single().Kind, Is.EqualTo(VcfParser.VcfDiagnosticKind.ByteOrderMark), encoding.WebName);
                Assert.That(Fifo(bytes, p => VcfParser.ParseFile(p).Single().Pos), Is.EqualTo(5), encoding.WebName);
            }
        });
    }
}
