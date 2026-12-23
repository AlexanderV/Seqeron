using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic relations of the B20 path readers: the result does not depend on how the same text is stored
/// (plain, gzip, concatenated gzip members, BGZF, whatever the file name) or on its line terminator, and reverse
/// complementing a location complements what it extracts.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("IO")]
public class B20IoMetamorphicTests
{
    private string _directory = null!;

    [OneTimeSetUp]
    public void CreateDirectory() => _directory = Directory.CreateTempSubdirectory("seqeron-meta-").FullName;

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    private static string Large(string header, Func<int, string> record, int count)
    {
        // Larger than one BGZF block, so records straddle block and member boundaries.
        var text = new StringBuilder(header);
        for (int i = 0; i < count; i++)
            text.Append(record(i));
        return text.ToString();
    }

    private static byte[] Gzip(ReadOnlySpan<byte> data)
    {
        var output = new MemoryStream();
        using (var zip = new GZipStream(output, CompressionLevel.Fastest, leaveOpen: true))
            zip.Write(data);
        return output.ToArray();
    }

    private IEnumerable<(string Storage, string Path)> Storages(string text)
    {
        var directory = Directory.CreateDirectory(Path.Combine(_directory, Guid.NewGuid().ToString("N"))).FullName;
        var bytes = Encoding.UTF8.GetBytes(text);
        string Save(string name, byte[] content)
        {
            var path = Path.Combine(directory, name);
            File.WriteAllBytes(path, content);
            return path;
        }

        yield return ("gzip", Save("g.gz", Gzip(bytes)));
        yield return ("gzip members", Save("m.gz", [.. Gzip(bytes.AsSpan(0, bytes.Length / 3)), .. Gzip(bytes.AsSpan(bytes.Length / 3))]));
        var bgzf = new MemoryStream();
        using (var writer = new BgzfWriter(bgzf, leaveOpen: true))
            writer.Write(bytes);
        yield return ("BGZF without extension", Save("b.data", bgzf.ToArray()));
        yield return ("CRLF", Save("c.txt", Encoding.UTF8.GetBytes(text.Replace("\n", "\r\n"))));
    }

    private void AssertStorageInvariant(string text, Func<string, IEnumerable<string>> read)
    {
        var plain = Path.Combine(_directory, Guid.NewGuid().ToString("N"));
        File.WriteAllText(plain, text);
        var expected = read(plain).ToList();
        Assert.That(expected, Is.Not.Empty);
        foreach (var (storage, path) in Storages(text))
            Assert.That(read(path).ToList(), Is.EqualTo(expected), storage);
    }

    [Test]
    public void Fasta_IsStorageInvariant() => AssertStorageInvariant(
        Large("", i => $">s{i} d\nACGTACGTAC\nGGGTTTAAAC\n", 4000),
        path => FastaParser.ParseFile(path).Select(e => $"{e.Header}|{e.Sequence.Sequence}"));

    [Test]
    public void Fastq_IsStorageInvariant() => AssertStorageInvariant(
        Large("", i => $"@r{i}\nACGTACGTAC\n+\nIIIII#####\n", 4000),
        path => FastqParser.ParseFile(path).Select(r => $"{r.Id}|{r.Sequence}|{string.Join(' ', r.QualityScores)}"));

    [Test]
    public void Bed_IsStorageInvariant() => AssertStorageInvariant(
        Large("#h\n", i => $"chr1\t{i}\t{i + 50}\tn{i}\t{i % 1000}\t+\n", 5000),
        path => BedParser.ParseFile(path).Select(r => r.ToString()));

    [Test]
    public void Gff_IsStorageInvariant() => AssertStorageInvariant(
        Large("##gff-version 3\n", i => $"c\ts\tgene\t{i + 1}\t{i + 50}\t.\t+\t.\tID=g{i};Note=a%3Bb\n", 3000),
        path => GffParser.ParseFile(path).Select(r => $"{r.Start}|{r.End}|{r.Attributes["ID"]}|{r.Attributes["Note"]}"));

    [Test]
    public void Vcf_RecordsAndDiagnostics_AreStorageInvariant()
    {
        var text = Large(
            "##fileformat=VCFv4.3\n##contig=<ID=c>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n" +
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            i => $"c\t{i + 1}\t.\tA\t{(i % 1000 == 999 ? "Q" : "G")}\t50\tPASS\tDP={i}\n", 4000);
        AssertStorageInvariant(text, path => VcfParser.ParseFile(path).Select(r => $"{r.Pos}|{r.Ref}|{r.Alt[0]}|{r.Info["DP"]}"));
        AssertStorageInvariant(text, path => VcfParser.ValidateFile(path).Select(d => d.ToString()));
    }

    [Test]
    public void GenBankAndEmbl_AreStorageInvariant()
    {
        const string sequence = "acgtacgtacgtacgtacgt";
        AssertStorageInvariant(
            Large("", i => $"LOCUS       X{i}   20 bp    DNA     linear   BCT 01-JAN-2020\nFEATURES             Location/Qualifiers\n" +
                           $"     CDS             complement(join(1..5,8..12))\nORIGIN\n        1 {sequence}\n//\n", 400),
            path => GenBankParser.ParseFile(path).Select(r => $"{r.Locus}|{r.Sequence}|{r.Features[0].Location.RawLocation}"));
        AssertStorageInvariant(
            Large("", i => $"ID   X{i}; SV 1; linear; genomic DNA; STD; PRO; 20 BP.\nFT   CDS             join(1..5,8..12)\n" +
                           $"SQ   Sequence 20 BP;\n     {sequence}   20\n//\n", 400),
            path => EmblParser.ParseFile(path).Select(r => $"{r.Accession}|{r.Sequence}|{r.Features[0].Location.RawLocation}"));
    }

    [Test]
    public void ComplementOfALocation_ExtractsTheReverseComplement()
    {
        var random = new Random(20);
        for (int round = 0; round < 500; round++)
        {
            var sequence = new string(Enumerable.Range(0, 60).Select(_ => "ACGTN"[random.Next(5)]).ToArray());
            int a = random.Next(1, 20), b = random.Next(a, 30), c = random.Next(31, 40), d = random.Next(c, 61);
            var location = $"join({a}..{b},{c}..{d})";
            var forward = FeatureLocationHelper.ExtractSequence(sequence, GenBankParser.ParseLocation(location));
            var reverse = FeatureLocationHelper.ExtractSequence(sequence, GenBankParser.ParseLocation($"complement({location})"));
            var split = FeatureLocationHelper.ExtractSequence(sequence, GenBankParser.ParseLocation($"join(complement({c}..{d}),complement({a}..{b}))"));
            Assert.That(reverse, Is.EqualTo(DnaSequence.GetReverseComplementString(forward)), location);
            Assert.That(split, Is.EqualTo(reverse), location);
        }
    }
}
