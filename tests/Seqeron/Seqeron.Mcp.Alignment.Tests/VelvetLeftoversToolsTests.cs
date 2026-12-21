using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R16-WP15 (F1482, F1483): the MCP wrapper of the Pebble run reads <c>velveth</c> read files (<c>readFiles</c>) and exposes the fixed buffers of the packaged <c>readSAMFile</c> / <c>readBAMFile</c>
/// (<c>emulatePackagedFixedBuffers</c>); the bindings delegate to the core (oracles: real velveth 1.2.10, velvet_read_formats_real_oracle.py and velvet_sam_limits_real_oracle.py).
/// </summary>
[TestFixture]
public class VelvetLeftoversToolsTests
{
    private static string Genome(int seed, int length)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    private static (List<string> Reads, string Fasta) PairedFasta(string genome)
    {
        var reads = new List<string>();
        var fasta = new StringBuilder();
        for (int p = 0; p + 200 <= genome.Length; p += 7)
        {
            string a = genome.Substring(p, 40), b = Rc(genome.Substring(p + 160, 40));
            fasta.Append($">p{p}/1\n{a}\n>p{p}/2\n{b}\n");
            reads.Add(a);
            reads.Add(b);
        }

        return (reads, fasta.ToString());
    }

    [Test]
    public void ReadFiles_Binding_DelegatesToCore()
    {
        string genome = Genome(21, 500);
        var (reads, fasta) = PairedFasta(genome);
        var viaFile = AlignmentTools.ResolveRepeatsWithReadPairs([], 17, 200, 20, null, cleanGraph: true,
            readFiles: [new VelvetReadFileDto(Convert.ToBase64String(Encoding.ASCII.GetBytes(fasta)), "fasta", 1)]);
        var pairs = Enumerable.Range(0, reads.Count / 2).Select(i => new ReadPairDto(reads[2 * i], reads[2 * i + 1])).ToArray();
        var viaPairs = AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 17, 200, 20, null, cleanGraph: true);
        Assert.That(viaFile.Contigs, Is.EqualTo(viaPairs.Contigs));
        Assert.That(viaFile.ContigCount, Is.GreaterThan(0));
    }

    [Test]
    public void ReadFiles_SeparateGzipAndAuto_GiveTheSameContigs()
    {
        string genome = Genome(22, 500);
        var (reads, _) = PairedFasta(genome);
        string left = string.Concat(Enumerable.Range(0, reads.Count / 2).Select(i => $">l{i}\n{reads[2 * i]}\n"));
        string right = string.Concat(Enumerable.Range(0, reads.Count / 2).Select(i => $">r{i}\n{reads[2 * i + 1]}\n"));
        string interleaved = string.Concat(Enumerable.Range(0, reads.Count).Select(i => $">x{i}\n{reads[i]}\n"));
        string B(string s) => Convert.ToBase64String(Encoding.ASCII.GetBytes(s));
        var separate = AlignmentTools.ResolveRepeatsWithReadPairs([], 17, 200, 20, null, cleanGraph: true, readFiles: [new VelvetReadFileDto(B(left), "fasta", 1, B(right))]);
        var inter = AlignmentTools.ResolveRepeatsWithReadPairs([], 17, 200, 20, null, cleanGraph: true, readFiles: [new VelvetReadFileDto(B(interleaved), "auto", 1)]);
        Assert.That(separate.Contigs, Is.EqualTo(inter.Contigs));
    }

    [Test]
    public void ReadFiles_InvalidInput_IsRefused()
    {
        string b = Convert.ToBase64String(Encoding.ASCII.GetBytes(">a\nACGTACGTACGTACGTACGT\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, readFiles: [new VelvetReadFileDto(b, "sff", 0)]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, readFiles: [new VelvetReadFileDto(b, "fasta", 2)]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([new ReadPairDto("ACGTACGTACGTACG", "ACGTACGTACGTACG")], 15, readFiles: [new VelvetReadFileDto(b, "fasta", 0)]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, velvetNodeGraph: false, readFiles: [new VelvetReadFileDto(b, "fasta", 0)]));
        Assert.Throws<FormatException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, readFiles: [new VelvetReadFileDto(Convert.ToBase64String(Encoding.ASCII.GetBytes("ACGT\n")), "fasta", 0)]));
    }

    [Test]
    public void FixedBuffers_Binding_ThrowsOnALongSamLine_AndOnlyWhenAsked()
    {
        string genome = Genome(23, 3000);
        string seq = genome.Substring(100, 2600);
        string[] sam = ["@HD\tVN:1.6", "@SQ\tSN:chr1\tLN:3000", $"r0\t0\tchr1\t101\t60\t2600M\t*\t0\t0\t{seq}\t{new string('I', 2600)}"];
        Assert.Throws<InvalidOperationException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, cleanGraph: true, references: [genome], samLines: sam, referenceNames: ["chr1"], emulatePackagedFixedBuffers: true));
        var result = AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, cleanGraph: true, references: [genome], samLines: sam, referenceNames: ["chr1"]);
        Assert.That(result.ContigCount, Is.GreaterThan(0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([new ReadPairDto("ACGTACGTACGTACG", "ACGTACGTACGTACG")], 15, emulatePackagedFixedBuffers: true));
    }
}
